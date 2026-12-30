from dataclasses import dataclass
import logging
import tempfile
from pathlib import Path

import graph_tool as gt
from drugstone.settings import DEFAULTS
from drugstone.util.property_calulations import calculate_properties_id_based
from tasks.task_hook import TaskHook
from tasks.util.conda_runner import resolve_conda_executable, run_conda_tool
from tasks.util.module_parser import parse_module
from tasks.util.ppi_network import (as_clean_strings, extract_ppi_edges, load_ppi_graph, match_seeds_in_network, normalize_dataset,
                                    normalize_id_space, write_ppi_inputs, graph_value_to_json, parse_finite_float,)

# Matches tasks/environments/diamond/environment.yml copied from nf-core/diseasemodulediscovery
CONDA_ENV_NAME = "modulediscovery_python_dependencies"
TOOL_EXECUTABLE = "python"
DIAMOND_SCRIPT = Path(__file__).resolve().parent / "util" / "DIAMOnD.py"
TOOL_TIMEOUT_SECONDS = 25 * 60
UPPER_ADDED_NODES_CAP = 1000
UPPER_ALPHA_CAP = 100
logger = logging.getLogger(__name__)


# structured data class to hold the prepared inputs for the vendored DIAMOnD.py script
@dataclass(frozen=True)
class PreparedInputs:
    seeds_file: Path
    network_file: Path
    graph: gt.Graph
    reviewed: bool


def _validate_parameters(
    n: object,
    alpha: object,
) -> tuple[int, int]:
    """Validate DIAMOnD parameters strictly before launching the CLI script."""
    # Parameter domains per Ghiassian et al. (2015) PLOS Comput Biol 11(4):e1004120 & nf-core/diseasemodulediscovery:
    # n (added nodes) in [1, UPPER_ADDED_NODES_CAP], alpha (integer seed weight) in [1, UPPER_ALPHA_CAP]
    if isinstance(n, bool) or not isinstance(n, int) or n <= 0 or n > UPPER_ADDED_NODES_CAP:
        raise ValueError(f"Invalid parameter 'n': expected an integer in [1, {UPPER_ADDED_NODES_CAP}], got {n!r}.")
    if isinstance(alpha, bool) or not isinstance(alpha, int) or alpha <= 0 or alpha > UPPER_ALPHA_CAP:
        raise ValueError(f"Invalid parameter 'alpha': expected an integer in [1, {UPPER_ALPHA_CAP}], got {alpha!r}.")

    return n, alpha


def _count_reachable_candidates(
    edges: list[tuple[str, str]],
    valid_seeds: set[str],
) -> int:
    """Count non-seed proteins reachable from valid_seeds in the undirected PPI graph."""
    adjacency: dict[str, set[str]] = {}
    for u, v in edges:
        adjacency.setdefault(u, set()).add(v)
        adjacency.setdefault(v, set()).add(u)

    visited = set(valid_seeds)
    queue = list(valid_seeds)
    while queue:
        current = queue.pop()
        for neighbor in adjacency.get(current, ()):
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append(neighbor)

    return len(visited - valid_seeds)


def _prepare_inputs(
    task_hook: TaskHook,
    work_dir: Path,
    seeds: list[object],
    ppi_dataset: dict[str, object],
    pdi_dataset: dict[str, object],
    n: int,
) -> PreparedInputs:
    """Create the headerless CSV network and seed files expected by DIAMOnD.py."""
    task_hook.set_progress(0.1, "Loading active network")
    config = task_hook.parameters.get("config") or {}

    # --- 1. Select the network and seeds with their identifier space ---
    requested_id_space = normalize_id_space(config.get("identifier") or "symbol")
    reviewed = bool(config.get("reviewed", False))
    custom_edges = bool(task_hook.parameters.get("custom_edges", False))
    no_default_edges = bool(task_hook.parameters.get("exclude_drugstone_ppi_edges", False))
    custom_nodes = task_hook.parameters.get("network_nodes") or False

    input_network = task_hook.parameters.get("input_network") or {}
    input_edges = (input_network.get("edges") or []) if custom_edges else []

    # --- 2. Extract the seeds, edges and custom nodes from the parameters ---
    cleaned_seeds = set(as_clean_strings(seeds))
    graph_edges = [{"from": str(edge["from"]).strip(), "to": str(edge["to"]).strip()}
                   for edge in input_edges if edge.get("from") and edge.get("to")]
    graph_custom_nodes = as_clean_strings(custom_nodes) if custom_nodes else None

    # --- 3. Load the specified PPI graph (DIAMOnD is identifier-agnostic across symbol, uniprot, entrez, ensg) ---
    g = load_ppi_graph(
        task_hook.data_directory,
        requested_id_space,
        ppi_dataset,
        pdi_dataset,
        reviewed,
        seed_ids=cleaned_seeds,
        custom_edges=custom_edges,
        exclude_drugstone_ppi_edges=no_default_edges,
        input_edges=graph_edges,
        custom_nodes=graph_custom_nodes,
    )

    # --- 4. Serialize PPI edges and match valid seeds against the active network ---
    task_hook.set_progress(0.2, "Serializing network for DIAMOnD")
    edges, network_node_ids = extract_ppi_edges(g)
    valid_seeds, _ = match_seeds_in_network(seeds, network_node_ids)
    # DIAMOnD.py crashes with KeyError('nix') if its frontier empties before adding n nodes (e.g. seeds in tiny disconnected components)
    reachable_candidates = _count_reachable_candidates(edges, valid_seeds)
    if reachable_candidates < n:
        raise ValueError(f"Requested n={n} added nodes exceeds the {reachable_candidates} reachable non-seed proteins connected to the seeds.")

    # --- 5. Write temporary tool input files (headerless CSV matching nf-core graph_tool_parser.py:save_diamond) ---
    task_hook.set_progress(0.3, "Writing tool input files")
    seeds_file, network_file = write_ppi_inputs(
        work_dir,
        edges,
        valid_seeds,
        tool_name="DIAMOnD",
        network_filename="network.csv",
        delimiter=",",
        include_header=False,
    )

    return PreparedInputs(
        seeds_file=seeds_file,
        network_file=network_file,
        graph=g,
        reviewed=reviewed,
    )


def _parse_output(
    network_file: Path,
    output_file: Path,
    seeds_file: Path,
) -> dict:
    """Use module_parser to induce the DIAMOnD module subgraph and map rank/p_hyper to Drugst.One's schema."""
    if not output_file.is_file():
        raise FileNotFoundError(f"DIAMOnD output file not found: {output_file}")
    if not seeds_file.is_file():
        raise FileNotFoundError(f"DIAMOnD seed file not found: {seeds_file}")

    # parse_module loads network.csv, applies filter_diamond() to keep seeds + added nodes and attach 'rank' and 'p_hyper',
    # then marks seeds via 'is_seed'.
    graph = parse_module(file_in=network_file, tool="diamond", module=output_file, seeds_path=seeds_file)
    vertex_properties = graph.vertex_properties
    missing_properties = {"name", "is_seed"}.difference(vertex_properties)
    if missing_properties:
        raise ValueError(f"Parsed DIAMOnD graph is missing required vertex properties: {sorted(missing_properties)}")

    names = vertex_properties["name"]
    is_seed_property = vertex_properties["is_seed"]
    vertices = list(graph.vertices())
    node_ids = [str(names[vertex]) for vertex in vertices]
    if any(not node_id for node_id in node_ids):
        raise ValueError("Parsed DIAMOnD graph contains a node without an identifier.")
    if len(node_ids) != len(set(node_ids)):
        raise ValueError("Parsed DIAMOnD graph contains duplicate node identifiers.")

    is_seed = {node_id: bool(is_seed_property[vertex]) for node_id, vertex in zip(node_ids, vertices)}
    node_attributes: dict[str, object] = {
        "node_types": {node_id: "protein" for node_id in node_ids},
        "is_seed": is_seed,
    }

    # DIAMOnD emits two per-node metrics for every newly added protein (not for seed proteins):
    #   - rank (stored as 'diamond_rank' in properties so it does not trigger prot-table's Pathway Enrichment 'properties.rank' column):
    #     1-based agglomeration iteration order in which DIAMOnD added the protein to the disease module (1 = first added).
    #   - p_hyper:
    #     hypergeometric connectivity p-value at the iteration the protein was added, measuring how unlikely it is by chance
    #     for a node of degree k to have kb connections to the current module (lower p_hyper = stronger statistical significance).
    # Note: graph-tool zero-initializes vertex properties for seed vertices (rank=0, p_hyper=0.0), so we only attach
    # diamond_rank, p_hyper, and scores for non-seed nodes with rank > 0.
    rank_map = vertex_properties["rank"] if "rank" in vertex_properties else None
    p_hyper_map = vertex_properties["p_hyper"] if "p_hyper" in vertex_properties else None
    diamond_properties: dict[str, dict[str, object]] = {node_id: {} for node_id in node_ids}
    scores: dict[str, float] = {}

    for node_id, vertex in zip(node_ids, vertices):
        if is_seed[node_id]:
            continue
        rank_value = graph_value_to_json(rank_map[vertex]) if rank_map is not None else None
        if isinstance(rank_value, int) and rank_value > 0:
            diamond_properties[node_id]["diamond_rank"] = rank_value
        elif rank_map is not None:
            continue
        if p_hyper_map is not None:
            parsed_p_hyper = parse_finite_float(graph_value_to_json(p_hyper_map[vertex]))
            if parsed_p_hyper is not None:
                diamond_properties[node_id]["p_hyper"] = parsed_p_hyper
                # Expose p_hyper as standard Drugst.One score so result_view() attaches it to node["score"] for table display
                scores[node_id] = parsed_p_hyper

    if scores:
        node_attributes["scores"] = scores

    edges = [{"from": str(names[edge.source()]), "to": str(names[edge.target()])} for edge in graph.edges()]
    return {
        "network": {"nodes": node_ids, "edges": edges},
        "target_nodes": [node_id for node_id in node_ids if not is_seed[node_id]],
        "node_attributes": node_attributes,
        "properties": diamond_properties,
    }


def diamond(task_hook: TaskHook):
    """
    This implementation of DIAMOnD follows the nf-core/diseasemodulediscovery pipeline (https://github.com/nf-core/diseasemodulediscovery).
    It executes the vendored DIAMOnD.py script (from https://github.com/dinaghiassian/DIAMOnD, commit 2437974, MIT license)
    inside the dedicated Conda environment defined in tasks/environments/diamond/environment.yml.
    """
    # the following positional arguments are expected by DIAMOnD.py (order matters):
    # [1] network_file : delimiter-separated edgelist without a non-comment header (first 2 columns = interaction)
    # [2] seed_file    : newline-separated seed identifiers (first column used)
    # [3] n            : desired number of added DIAMOnD genes (positive int, default: 200)
    # [4] alpha        : integer seed weight (positive int, default: 1)
    # [5] outfile_name : path to output TSV (#rank, DIAMOnD_node, p_hyper)

    # [2] input seed list
    # Type: list of str (written to a temporary newline-separated seed file)
    seeds = list(task_hook.parameters.get("seeds") or [])

    # [3] n (number of added DIAMOnD nodes)
    # Type: int
    # Semantics: number of iterations / new proteins iteratively added to the disease module
    # Example: 200
    # Reasonable default: 200 (matches DIAMOnD.py & nf-core/diseasemodulediscovery diamond_n)
    # Acceptable values: integer in [1, UPPER_ADDED_NODES_CAP] (capped at 1000 in Drugst.One)
    n = task_hook.parameters.get("n", 200)

    # [4] alpha (seed weight)
    # Type: int
    # Semantics: integer weight assigned to seed nodes when computing connectivity significance (alpha=1 gives uniform weight)
    # Example: 1
    # Reasonable default: 1 (matches DIAMOnD.py & nf-core/diseasemodulediscovery diamond_alpha)
    # Acceptable values: integer in [1, UPPER_ALPHA_CAP]
    alpha = task_hook.parameters.get("alpha", 1)

    # these parameters are specified and validated by the frontend, but additional backend validation runs here before launching
    n, alpha = _validate_parameters(n, alpha)

    if not DIAMOND_SCRIPT.is_file():
        raise FileNotFoundError(f"Vendored DIAMOnD script not found: {DIAMOND_SCRIPT}")

    # the dataset selection of the user (falls back to central DEFAULTS in drugstone/settings)
    ppi_dataset = normalize_dataset(task_hook.parameters.get("ppi_dataset"), DEFAULTS.get("ppi"))
    pdi_dataset = normalize_dataset(task_hook.parameters.get("pdi_dataset"), DEFAULTS.get("pdi"))
    config = task_hook.parameters.get("config") or {}
    calculate_properties = bool(config.get("calculate_properties", False))

    conda = resolve_conda_executable()
    task_hook.set_progress(0.05, "Preparing DIAMOnD inputs")

    with tempfile.TemporaryDirectory(prefix="diamond-") as temp_dir:
        work_dir = Path(temp_dir)
        prepared = _prepare_inputs(task_hook, work_dir, seeds, ppi_dataset, pdi_dataset, n)

        task_hook.set_progress(0.4, "Running DIAMOnD")
        output_file = work_dir / f"diamond_first_{n}_added_nodes_weight_{alpha}.txt"
        run_conda_tool(
            CONDA_ENV_NAME,
            TOOL_EXECUTABLE,
            [
                str(DIAMOND_SCRIPT),
                str(prepared.network_file), # [1] input network CSV
                str(prepared.seeds_file), # [2] input seed file
                str(n), # [3] number of added nodes
                str(alpha), # [4] seed weight
                str(output_file), # [5] output TSV file
            ],
            cwd=work_dir,
            timeout_seconds=TOOL_TIMEOUT_SECONDS,
            expected_output=output_file,
            conda_executable=conda,
        )

        task_hook.set_progress(0.9, "Parsing DIAMOnD results")
        results = _parse_output(prepared.network_file, output_file, prepared.seeds_file)
        # calculate network properties and merge DIAMOnD rank/p_hyper outputs for frontend availability (pruning, table, etc.)
        properties = calculate_properties_id_based(results["network"]["nodes"], prepared.graph, results["network"]["edges"], calculate_properties)
        for node_id, diamond_node_props in results.get("properties", {}).items():
            properties.setdefault(node_id, {}).update(diamond_node_props)
        results["properties"] = properties

        # omit "parameters" here (matching multi_steiner.py) as DIAMOnD has no auto-generated seed and views.py attaches DB parameters
        results.update({
            "gene_interaction_dataset": ppi_dataset,
            "drug_interaction_dataset": pdi_dataset,
        })
        task_hook.set_results(results)
