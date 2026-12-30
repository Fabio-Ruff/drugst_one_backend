from dataclasses import dataclass
import logging
import random
import tempfile
from pathlib import Path

import graph_tool as gt
from drugstone.settings import DEFAULTS
from drugstone.util.property_calulations import calculate_properties_id_based
from tasks.task_hook import TaskHook
from tasks.util.conda_runner import resolve_conda_executable, run_conda_tool
from tasks.util.module_parser import parse_module
from tasks.util.ppi_network import (as_clean_strings, extract_ppi_edges, load_ppi_graph, match_seeds_in_network, normalize_dataset,
                                    normalize_id_space, write_ppi_inputs, validate_unit_float, graph_value_to_json, parse_finite_float,)

CONDA_ENV_NAME = "robust"
TOOL_EXECUTABLE = "robust-pcst"
TOOL_TIMEOUT_SECONDS = 25 * 60
UPPER_TREE_REQUEST_CAP = 100
MAX_PYTHONHASHSEED = 2**32 - 1
# TODO: check properties again
_ROBUST_PROPERTY_NAMES = ("significance", "nrOfOccurrences", "connected_components_id", "trees",)
logger = logging.getLogger(__name__)

# structured data class to hold the prepared inputs for the robust-pcst tool
@dataclass(frozen=True)
class PreparedInputs:
    seeds_file: Path
    network_file: Path
    graph: gt.Graph
    reviewed: bool

def _validate_parameters(
    alpha: object,
    beta: object,
    num_trees: object,
    tau: object,
    seed: object = None,
) -> tuple[float, float, int, float, int | None]:
    """Validate ROBUST parameters strictly before launching the CLI tool."""
    # Parameter domains per Bernett et al. (2022) Bioinformatics 38(6):1600-1606 & bionetslab/robust:
    # alpha in [0, 1], beta in [0, 1], num_trees in [1, UPPER_TREE_REQUEST_CAP], tau in (0, 1], seed in [0, 2**32 - 1]
    validated_alpha = validate_unit_float("alpha", alpha, min_inclusive=True)
    validated_beta = validate_unit_float("beta", beta, min_inclusive=True)
    if isinstance(num_trees, bool) or not isinstance(num_trees, int) or num_trees <= 0 or num_trees > UPPER_TREE_REQUEST_CAP:
        raise ValueError(f"Invalid parameter 'num_trees': expected an integer in [1, {UPPER_TREE_REQUEST_CAP}], got {num_trees!r}.")
    validated_tau = validate_unit_float("tau", tau, min_inclusive=False)
    if seed is not None and (isinstance(seed, bool) or not isinstance(seed, int) or seed < 0 or seed > MAX_PYTHONHASHSEED):
        raise ValueError(f"Invalid parameter 'seed': expected an integer in [0, {MAX_PYTHONHASHSEED}], got {seed!r}.")

    return validated_alpha, validated_beta, num_trees, validated_tau, seed

def _prepare_inputs(
    task_hook: TaskHook,
    work_dir: Path,
    seeds: list[object],
    ppi_dataset: dict[str, object],
    pdi_dataset: dict[str, object],
) -> PreparedInputs:
    """Create the seed and network files expected by robust-pcst."""
    task_hook.set_progress(0.1, "Loading active network")
    config = task_hook.parameters.get("config") or {}

    # --- 1. Select the the network and seeds with their identifier space ---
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

    # --- 3. Load the specified ppi graph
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

    # --- 4. Serialize PPI edges and match valid seeds against the active network
    task_hook.set_progress(0.2, "Serializing network for robust-pcst")
    # explicitly check for protein-protein edges and skip any other edge types (e.g., drug-target edges) via extract_ppi_edges()
    edges, network_node_ids = extract_ppi_edges(g)
    # this could be skipped as seeds are never translated across namespaces but is left as an explicit sanity check
    valid_seeds, _ = match_seeds_in_network(seeds, network_node_ids)

    # --- 5. Write temporary tool input files (implementation followed keypathwayminer_task.py, with PPI edge network filtering)
    task_hook.set_progress(0.3, "Writing tool input files")
    seeds_file, network_file = write_ppi_inputs(work_dir, edges, valid_seeds, tool_name=TOOL_EXECUTABLE)

    return PreparedInputs(
        seeds_file=seeds_file,
        network_file=network_file,
        graph=g,
        reviewed=reviewed,
    )

def _parse_output(output_file: Path, seeds_file: Path) -> dict:
    """Uses the module parser utility, then converts its GraphML result to DrugstOne's schema."""
    if not output_file.is_file():
        raise FileNotFoundError(f"ROBUST output file not found: {output_file}")
    if not seeds_file.is_file():
        raise FileNotFoundError(f"ROBUST seed file not found: {seeds_file}")

    graph = parse_module(file_in=output_file, tool="robust", module=output_file, seeds_path=seeds_file)
    vertex_properties = graph.vertex_properties
    missing_properties = {"name", "is_seed"}.difference(vertex_properties)
    if missing_properties:
        raise ValueError(f"Parsed ROBUST GraphML is missing required vertex properties: {sorted(missing_properties)}")

    names = vertex_properties["name"]
    is_seed_property = vertex_properties["is_seed"]
    vertices = list(graph.vertices())
    node_ids = [str(names[vertex]) for vertex in vertices]
    if any(not node_id for node_id in node_ids):
        raise ValueError("Parsed ROBUST GraphML contains a node without an identifier.")
    if len(node_ids) != len(set(node_ids)):
        raise ValueError("Parsed ROBUST GraphML contains duplicate node identifiers.")

    is_seed = {node_id: bool(is_seed_property[vertex]) for node_id, vertex in zip(node_ids, vertices)}
    node_attributes: dict[str, object] = {
        "node_types": {node_id: "protein" for node_id in node_ids},
        "is_seed": is_seed,
    }
    # Store ROBUST vertex properties under result["properties"] so result_view() merges them onto each node's properties dict for frontend availability
    robust_properties: dict[str, dict[str, object]] = {node_id: {} for node_id in node_ids}
    for property_name in _ROBUST_PROPERTY_NAMES:
        if property_name in vertex_properties:
            property_map = vertex_properties[property_name]
            for node_id, vertex in zip(node_ids, vertices):
                value = graph_value_to_json(property_map[vertex])
                if value is None:
                    continue
                if property_name == "trees" and isinstance(value, list):
                    value = ", ".join(str(item) for item in value)
                robust_properties[node_id][property_name] = value

    # Expose ROBUST significance as standard Drugst.One scores so result_view() attaches it to node["score"] for ranking and display in the protein table
    if "significance" in vertex_properties:
        significance_map = vertex_properties["significance"]
        scores: dict[str, float] = {}
        for node_id, vertex in zip(node_ids, vertices):
            parsed_score = parse_finite_float(graph_value_to_json(significance_map[vertex]))
            if parsed_score is not None:
                scores[node_id] = parsed_score
        node_attributes["scores"] = scores

    edges = [{"from": str(names[edge.source()]), "to": str(names[edge.target()])} for edge in graph.edges()]
    return {
        "network": {"nodes": node_ids, "edges": edges},
        "target_nodes": [node_id for node_id in node_ids if not is_seed[node_id]],
        "node_attributes": node_attributes,
        "properties": robust_properties,
    }

def robust(task_hook: TaskHook):
    """
    This implementation of robust follows the implementation of the nf-core/diseasemodulediscovery pipeline. (https://github.com/nf-core/diseasemodulediscovery)
    (this leverages the tagged release of the robust tool, which is loaded via bioconda and tagged 1.0.0 version: https://github.com/bioconda/bioconda-recipes/blob/master/recipes/robust-pcst/meta.yaml)
    The robust python tool has its dependencies installed in a dedicated Conda environment inside the Docker container.
    """
    # the following parameters are available for the tool according to https://github.com/bionetslab/robust
    ## All are positional arguments (-> order matters)

    """
    [1] file providing the network in the form of an edgelist (tab-separated table, columns 1 & 2 will be used)
    TODO: assuming robust also skips the header line unconditionally, but dedicately check this in the debug suite before reusing bias-aware utils
    [2] file with the seed genes (if table contains more than one column they must be tab-separated; the first column will be used only)
    [3] path to output file
    [4] initial fraction (alpha) -> fraction assumed to be between 0 and 1, default: 0.25
    [5] reduction factor (beta)
    [6] number of steiner trees to be computed -> number of steiner trees to be computed
    [7] threshold (theta)
    """

    # [1] input network file
    # Type: string path to a file
    # Semantics: path to the input network file (edgelist with tab separated columns 1&2)
    # Example: /path/to/network.tsv
    # Reasonable default: internally handled path!
    # Acceptable values: valid file paths with valid file format (edgelist)
    # this writes the netwwork to a temporary file using shared utils with robust-bias-aware (same input/output format)
    

    # [2] input seed file
    # Type: string path to a file
    # Semantics: file with a list of input seed genes (delimiter: newline-separated)
    # Example: /path/to/seeds.txt
    # Reasonable default: internally handled path!
    # Acceptable values: valid file paths with valid file format (newline-separated list of gene/protein identifiers)
    seeds = list(task_hook.parameters.get("seeds") or [])

    # [3] output file
    # Type: string path to a file
    # Semantics: path to the output file where the results will be saved
    # Example: /path/to/output.graphml
    # Reasonable default: internally handled path!
    # Acceptable values: supported output file types: .graphml, .csv, others (that are supported by networkx.write_edgelist())
    # TODO check that the robust vertex properties match robust-pcst before reusing code
        #- .graphml: A .graphml file is written that contains the following vertex properties: isSeed, significance, nrOfOccurrences, connected_components_id, trees
        #- .csv: A .csv file which contains a vertex table with #occurrences, %occurrences, terminal (isSeed)
        #- everything else: An edge list
    # output file is created in a temporary directory, thhen parsed and returned to the frontend via task_hook.set_results()

    # [4] initial fraction (alpha)
    # Type: float
    # Semantics: initial fraction for ROBUST
    # Example: --alpha 0.25
    # Reasonable default: 0.25
    # Acceptable values: expected range=[0,1]
    alpha = task_hook.parameters.get("alpha", 0.25)

    # [5] reduction factor (beta)
    # Type: float
    # Semantics: reduction factor for ROBUST
    # Example: --beta 0.90
    # Reasonable default: 0.90
    # Acceptable values: expected range=[0,1]
    beta = task_hook.parameters.get("beta", 0.90)

    # [6] number of steiner trees to be computed
    # Type: int
    # Semantics: number of Steiner trees for ROBUST (to solve the prize-collecting steiner tree problem for)
    # Example: --n 30
    # Reasonable default: 30
    # Acceptable values: integer > 0 (capped at UPPER_TREE_REQUEST_CAP in Drugst.One)
    num_trees = task_hook.parameters.get("num_trees", 30)

    # [7] threshold (tau)
    # Type: float
    # Semantics: threshold value for ROBUST (fraction of Steiner trees in which a node must appear to be considered robust)
    # Example: --tau 0.1
    # Reasonable default: 0.1
    # Acceptable values: (0, 1]
    tau = task_hook.parameters.get("tau", 0.1)

    # seed : int, optional (default: None)
    # Type: int (optional)
    # Semantics: The seed for the robust algorithm (passed via PYTHONHASHSEED to the subprocess). If None, a random seed is generated
    # Example: 42
    # Reasonable default: None (auto-generated via random.randint(1, 10000))
    # Acceptable values: integer in [0, 4294967295] (CPython PYTHONHASHSEED range), or None
    seed = task_hook.parameters.get("seed", None)
    # If seed is not set, generate a random seed
    if seed is None:
        seed = random.randint(1, 10000)

    # these parameters are specified and validated by the frontend, but additional backend validation at task endpoint with the above valid ranges
    alpha, beta, num_trees, tau, seed = _validate_parameters(alpha, beta, num_trees, tau, seed)
    task_hook.parameters["seed"] = seed

    # the dataset selection of the user what the user targets (falls back to central DEFAULTS in drugstone/settings)
    ppi_dataset = normalize_dataset(task_hook.parameters.get("ppi_dataset"), DEFAULTS.get("ppi"))
    pdi_dataset = normalize_dataset(task_hook.parameters.get("pdi_dataset"), DEFAULTS.get("pdi"))
    config = task_hook.parameters.get("config") or {}
    calculate_properties = bool(config.get("calculate_properties", False))

    conda = resolve_conda_executable()
    task_hook.set_progress(0.05, "Preparing robust-pcst inputs")

    with tempfile.TemporaryDirectory(prefix="robust-") as temp_dir:
        work_dir = Path(temp_dir)
        # write out the selected network and seeds into temporary files
        prepared = _prepare_inputs(task_hook, work_dir, seeds, ppi_dataset, pdi_dataset)

        task_hook.set_progress(0.4, "Running the robust-pcst tool")
        output_file = work_dir / "robust.graphml"
        run_conda_tool(
            CONDA_ENV_NAME,
            TOOL_EXECUTABLE,
            [
                str(prepared.network_file), # [1] input network file
                str(prepared.seeds_file), # [2] input seed file
                str(output_file), # [3] output file
                str(alpha), # [4] initial fraction (alpha)
                str(beta), # [5] reduction factor (beta)
                str(num_trees), # [6] number of steiner trees to be computed
                str(tau), # [7] threshold (tau)
            ],
            cwd=work_dir,
            timeout_seconds=TOOL_TIMEOUT_SECONDS,
            expected_output=output_file,
            conda_executable=conda,
            env={"PYTHONHASHSEED": str(seed)}, # enforces deterministic randomization in the robust tool
        )

        task_hook.set_progress(0.9, "Parsing robust-pcst results")
        results = _parse_output(output_file, prepared.seeds_file)
        # calculate network properties and merge ROBUST outputs for frontend availability (pruning, table, etc...); no ENSG retranslation needed since robust-pcst works directly in requested_id_space
        properties = calculate_properties_id_based(results["network"]["nodes"], prepared.graph, results["network"]["edges"], calculate_properties)
        for node_id, robust_node_props in results.get("properties", {}).items():
            properties.setdefault(node_id, {}).update(robust_node_props)
        results["properties"] = properties

        # attach task_hook.parameters (mirroring clustering tasks) so runtime-generated values like seed are returned by drugstone/views.py:result_view()
        results.update({
            "parameters": task_hook.parameters,
            "gene_interaction_dataset": ppi_dataset,
            "drug_interaction_dataset": pdi_dataset,
        })
        task_hook.set_results(results)
