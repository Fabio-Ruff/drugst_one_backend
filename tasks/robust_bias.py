import logging
import shutil
import subprocess
import tempfile
import os
import sys
from pathlib import Path

import graph_tool as gt
from drugstone.settings import DEFAULTS
from drugstone.util.query_db import query_proteins_by_identifier
from tasks.task_hook import TaskHook
from tasks.util.custom_network import add_edges, filter_proteins, remove_ppi_edges
from tasks.util.read_graph_tool_graph import read_graph_tool_graph


CONDA_ENV_NAME = "robust_bias_aware"
TOOL_EXECUTABLE = "robust-bias-aware"
TOOL_TIMEOUT_SECONDS = 25 * 60
logger = logging.getLogger(__name__)

_ROBUST_NAMESPACE_BY_ID_SPACE = {
    "symbol": "GENE_SYMBOL",
    "uniprot": "UNIPROT",
    "entrez": "ENTREZ",
    # ROBUST does not accept Ensembl gene identifiers.
    "ensg": "GENE_SYMBOL",
}
_ID_SPACE_BY_ROBUST_NAMESPACE = {
    "GENE_SYMBOL": "symbol",
    "UNIPROT": "uniprot",
    "ENTREZ": "entrez",
}


def _normalize_id_space(id_space: object) -> str:
    if not isinstance(id_space, str):
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")

    normalized = id_space.strip().lower()
    if normalized == "gene_symbol":
        normalized = "symbol"
    if normalized not in _ROBUST_NAMESPACE_BY_ID_SPACE:
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")
    return normalized


def _map_identifier(id_space: object) -> str:
    """Return the ROBUST namespace corresponding to a frontend identifier space."""
    return _ROBUST_NAMESPACE_BY_ID_SPACE[_normalize_id_space(id_space)]


def _map_ids_to_graph_namespace(
    ids: list[object],
    id_space: str,
    reviewed: bool,
) -> dict[str, set[str]]:
    """Map frontend IDs to the IDs used by the selected graph."""
    clean_ids = {str(value).strip() for value in ids if value}
    if id_space != "ensg":
        return {value.casefold(): {value} for value in clean_ids}
    if not clean_ids:
        return {}

    records, _ = query_proteins_by_identifier(clean_ids, id_space, reviewed)
    mapped: dict[str, set[str]] = {}
    for record in records:
        graph_ids = record.get("symbol") or []
        if not isinstance(graph_ids, (list, tuple, set)):
            graph_ids = [graph_ids]
        source_ids = record.get(id_space) or []
        if not isinstance(source_ids, (list, tuple, set)):
            source_ids = [source_ids]
        for source_id in source_ids:
            if source_id:
                mapped.setdefault(str(source_id).casefold(), set()).update(
                    str(graph_id).strip()
                    for graph_id in graph_ids
                    if graph_id and str(graph_id).strip()
                )
    return mapped


def _prepare_inputs(
    task_hook: TaskHook,
    work_dir: Path,
    seeds: list[object],
) -> tuple[Path, Path, str]:
    """Create the seed and network files expected by robust-bias-aware."""
    requested_id_space = _normalize_id_space(
        task_hook.parameters.get("config", {}).get("identifier", "symbol")
    )
    namespace = _map_identifier(requested_id_space)
    # Ensembl IDs are not supported by ROBUST and the precomputed graphs use symbols.
    graph_id_space = _ID_SPACE_BY_ROBUST_NAMESPACE[namespace]

    # write the network to a file (implementation following keypathwayminer_task.py)
    # frontend dataset selection which specifies mapping to local .gt graph file
    reviewed = task_hook.parameters.get("config", {}).get("reviewed", False)
    ppi_dataset = task_hook.parameters.get("ppi_dataset")
    if not ppi_dataset:
        ppi_dataset = {"name": DEFAULTS.get("ppi", "NeDRex"), "licenced": False}
    pdi_dataset = task_hook.parameters.get("pdi_dataset")
    if not pdi_dataset:
        pdi_dataset = {"name": DEFAULTS.get("pdi", "NeDRex"), "licenced": False}

    filename = f"{graph_id_space}_{ppi_dataset['name']}-{pdi_dataset['name']}"
    if ppi_dataset.get("licenced") or pdi_dataset.get("licenced"):
        filename += "_licenced"
    if reviewed:
        filename += "_reviewed"
    file_path = os.path.join(task_hook.data_directory, filename + ".gt")

    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Network file not found: {file_path}")

    # Map identifiers before loading the graph: ENSG seeds map to graph symbols.
    custom_edges = task_hook.parameters.get("custom_edges", False)
    no_default_edges = task_hook.parameters.get("exclude_drugstone_ppi_edges", False)
    custom_nodes = task_hook.parameters.get("network_nodes", False)
    input_edges = (
        task_hook.parameters.get("input_network", {}).get("edges", [])
        if custom_edges
        else []
    )
    ids_to_map = list(seeds)
    if custom_nodes:
        ids_to_map.extend(custom_nodes)
    for edge in input_edges:
        ids_to_map.extend([edge["from"], edge["to"]])
    ids_by_input = _map_ids_to_graph_namespace(
        ids_to_map, requested_id_space, reviewed
    )

    def graph_ids_for(values: list[object]) -> set[str]:
        graph_ids = set()
        for value in values:
            clean_value = str(value).strip()
            graph_ids.update(ids_by_input.get(clean_value.casefold(), set()))
        return graph_ids

    graph_seed_candidates = graph_ids_for(seeds)
    # Read graph, target='protein' strips drug nodes and keeps only the PPI network.
    g, _, _ = read_graph_tool_graph(
        file_path, graph_seed_candidates, graph_id_space, sys.maxsize, target="protein"
    )

    if custom_edges:
        if no_default_edges:
            g = remove_ppi_edges(g)
        mapped_edges = []
        for edge in input_edges:
            sources = graph_ids_for([edge["from"]])
            targets = graph_ids_for([edge["to"]])
            mapped_edges.extend(
                {"from": source, "to": target}
                for source in sources
                for target in targets
            )
        g = add_edges(g, mapped_edges)

    if custom_nodes:
        mapped_nodes = graph_ids_for(list(custom_nodes))
        g, _, _ = filter_proteins(g, mapped_nodes, [], graph_seed_candidates)

    # --- 2. Serialize graph to 2-column TSV edge list
    task_hook.set_progress(0.2, "Serializing network for robust-bias-aware")

    node_attr = "internal_id"
    protein_nodes = {
        str(g.vertex_properties[node_attr][vertex])
        for vertex in g.vertices()
        if g.vertex_properties["type"][vertex] == "protein"
        and g.vertex_properties[node_attr][vertex]
    }
    edges_seen = set()
    network_lines = []

    for e in g.edges():
        if g.edge_properties["type"][e] != "protein-protein":
            continue
        u = str(g.vertex_properties[node_attr][e.source()])
        v = str(g.vertex_properties[node_attr][e.target()])
        if not u or not v or u == v or u not in protein_nodes or v not in protein_nodes:
            continue
        edge_key = (min(u, v), max(u, v))
        if edge_key not in edges_seen:
            edges_seen.add(edge_key)
            network_lines.append(f"{u}\t{v}\n")

    network_tsv = "".join(network_lines)
    network_node_ids = {node_id for edge in edges_seen for node_id in edge}
    network_nodes_by_folded_id = {
        node_id.casefold(): node_id for node_id in network_node_ids
    }
    valid_seeds = set()
    missing_seeds = []
    for seed in seeds:
        clean_seed = str(seed).strip()
        mapped_ids = ids_by_input.get(clean_seed.casefold(), set())
        matching_ids = {
            network_nodes_by_folded_id[node_id.casefold()]
            for node_id in mapped_ids
            if node_id.casefold() in network_nodes_by_folded_id
        }
        if matching_ids:
            valid_seeds.update(matching_ids)
        else:
            missing_seeds.append(clean_seed)
    if missing_seeds:
        logger.warning(
            "Skipping seeds not present in the selected PPI network: %s",
            missing_seeds,
        )
    if not network_lines:
        raise RuntimeError("No edges found in the active network to send to robust-bias-aware.")
    if not valid_seeds:
        raise ValueError("No supplied seeds are present in the selected PPI network.")

    seeds_file = work_dir / "seeds.txt"
    seeds_file.write_text(
        "".join(f"{seed}\n" for seed in sorted(valid_seeds)),
        encoding="utf-8",
    )

    network_file = work_dir / "network.tsv"
    network_file.write_text(network_tsv, encoding="utf-8")

    return seeds_file, network_file, namespace


def read_seeds(path):
    """
    Loads a list of seeds from a file containing one line per seed gene.
    """
    with open(path, "r") as file:
        seeds = [line.strip() for line in file.readlines() if line.strip()]
    return seeds

def _parse_output(output_file: Path) -> dict:
    """Convert the tool's GraphML output to the DrugstOne result format."""
    raise NotImplementedError(
        "Fill in GraphML parsing and DrugstOne result construction."
    )


def robust_bias(task_hook: TaskHook):
    """
    This implementation of robust-bias-aware follows the implementation of the nf-core/diseasemodulediscovery pipeline. (https://github.com/nf-core/diseasemodulediscovery)
    (this leverages the tagged release of the robust-bias-aware tool, which is loaded via bioconda and tagged 0.0.1 version: https://github.com/bioconda/bioconda-recipes/blob/master/recipes/robust-bias-aware/meta.yaml)
    The robust-bias-aware python tool has its dependencies installed in a dedicated Conda environment inside the Docker container.
    """
    # the following parameters are available for the tool according to https://github.com/bionetslab/robust_bias_aware
    ## Positional required arguments:
    
    # Type: string path to a file
    # Semantics: file with a list of input seed genes (delimiter: newline-separated)
    # Example: /path/to/covid-19-seeds.txt
    # Reasonable default: internally handled path!
    # Acceptable values: valid file paths with valid file format (newline-separated list of gene/protein identifiers)
    seeds = list(task_hook.parameters.get("seeds", []))

    # Type: string path to a file
    # Semantics: path to the output file where the results will be saved
    # Example: /path/to/output.graphml
    # Reasonable default: internally handled path!
    # Acceptable values: supported output file types: .graphml, .csv, others
        #- .graphml: A .graphml file is written that contains the following vertex properties: isSeed, significance, nrOfOccurrences, connected_components_id, trees
        #- .csv: A .csv file which contains a vertex table with #occurrences, %occurrences, terminal (isSeed) 
        #- everything else: An edge list
    # output file is created in a temporary directory and passed to the tool, then parsed and returned to the frontend via task_hook.set_results()

    #TODO: after implementation of basic features with defaults, clarify if these options should also be available to user frontend
    ## Optional arguments:

    # --network NETWORK
    # Type: str or file
    # Semantics: specify path to graph or identifier of networks shipped with ROBUST
    # Example: --network BioGRID
    # Reasonable default: default: 'BioGRID'
    # Acceptable values: network identifier strings: ('BioGRID', 'APID', 'STRING') and files: (.graphml, .txt, .csv, .tsv)
        # A valid .graphml file
        # or a two-column edgelist -> File types and corresponding delimiters are as follows:
            # 1. '.txt' file should be space-separated
            # 2. '.tsv' file should be tab-separated
            # 3. '.csv' file should be comma-separated
    # TODO: as Drugstone offers more PPI datasets (+ NeDRex, IID, IntAct, OmniPath) usage of a text file is preferred 

    # --alpha ALPHA
    # Type: float
    # Semantics: initial fraction for ROBUST
    # Example: --alpha 0.25
    # Reasonable default: 0.25
    # Acceptable values: expected range=[0,1]
    alpha = task_hook.parameters.get("alpha", 0.25)

    # --beta BETA
    # Type: float
    # Semantics: reduction factor for ROBUST
    # Example: --beta 0.90
    # Reasonable default: 0.90
    # Acceptable values: expected range=[0,1]
    beta = task_hook.parameters.get("beta", 0.90)

    # --n N
    # Type: int
    # Semantics: number of Steiner trees for ROBUST (to solve the prize-collecting steiner tree problem for)
    # Example: --n 30
    # Reasonable default: 30
    # Acceptable values: integer > 0
    num_trees = task_hook.parameters.get("num_trees", 30)

    # --tau TAU
    # Type: float
    # Semantics: threshold value for ROBUST (fraction of Steiner trees in which a node must appear to be considered robust)
    # Example: --tau 0.1
    # Reasonable default: 0.1
    # Acceptable values: (0, 1]
    tau = task_hook.parameters.get("tau", 0.1)

    # --namespace NAMESPACE
    # Type: str
    # Semantics: gene/ protein identifier options for study bias data
    # Example: --namespace GENE_SYMBOL
    # Reasonable default: GENE_SYMBOL
    # Acceptable values: ENTREZ, GENE_SYMBOL, UNIPROT
    # namespace passed to tool is determined by the id_space frontend parameter and PPI dataset namespace availability

    # --study_bias_scores STUDY_BIAS_SCORES
    # Type: str or file
    # Semantics: specify edge weight function used by ROBUST
    # Example: --study_bias_scores BAIT_USAGE
    # Reasonable default: BAIT_USAGE
    # Acceptable values: NONE or None, BAIT_USAGE, STUDY_ATTENTION (NONE or None leads to running ROBUST with uniform edge costs)
    #   or a valid two-column CSV file: comma delimiter, first column is the gene or protein name (column datatype: string) and the second column is the study bias score (column datatype: int)
    study_bias_scores = task_hook.parameters.get("study_bias_scores", "BAIT_USAGE")

    # --gamma GAMMA
    # Type: float
    # Semantics: hyper-parameter gamma used by bias-aware edge weights
    # Example: --gamma 0.5
    # Reasonable default: 1.00
    # Acceptable values: [0,1]
    # This hyperparameter regulates to what extent the study bias data is being leveraged when running ROBUST
        # (gamma=0) disables study bias correction, (gamma=1) means that the study bias data is being fully leveraged
    gamma = task_hook.parameters.get("gamma", 1.0)

    # TODO: for now assumed that these are either passed by frontend or configured in source, check before pushing!

    # Type: int.
    # Semantics: Number of threads used for running the analysis (if using gt with OpenMP support)
    # Example: 1.
    # Reasonable default: 1.
    # Note: We probably do not want to expose this parameter to the user.
    num_threads = task_hook.parameters.get("num_threads", 1)
    if gt.openmp_enabled():
            gt.openmp_set_num_threads(num_threads)

    # the analyis tab that is opened specifies what the user targets
    search_target = task_hook.parameters.get("target", "drug-target")

    conda = shutil.which("conda")
    if conda is None:
        raise RuntimeError("Conda is not available on the task worker PATH, check Docker configuration.")

    task_hook.set_progress(0.1, "Preparing robust-bias-aware inputs")

    with tempfile.TemporaryDirectory(prefix="robust-bias-") as temp_dir:
        work_dir = Path(temp_dir)

        # load the selected network and seeds (including namespace mapping) into temporary files
        seeds_file, network_file, namespace = _prepare_inputs(task_hook, work_dir, seeds)
        output_file = work_dir / "robust-bias.graphml"

        task_hook.set_progress(0.3, "Running the robust-bias-aware tool")
        command = [
            conda, "run", "--no-capture-output", "-n", CONDA_ENV_NAME,
            TOOL_EXECUTABLE,
            "--seeds", str(seeds_file),
            "--outfile", str(output_file),
            "--network", str(network_file),
            "--alpha", str(alpha),
            "--beta", str(beta),
            "--n", str(num_trees),
            "--tau", str(tau),
            "--namespace", str(namespace),
            "--study_bias_scores", str(study_bias_scores),
            "--gamma", str(gamma)
        ]

        result = subprocess.run(
            command,
            cwd=work_dir,
            check=False,
            capture_output=True,
            text=True,
            timeout=TOOL_TIMEOUT_SECONDS,
        )

        if result.returncode:
            raise RuntimeError(
                "robust-bias-aware failed "
                f"(exit {result.returncode}): {result.stderr.strip()}"
            )

        if not output_file.is_file():
            raise RuntimeError(
                f"robust-bias-aware completed without producing {output_file.name}."
            )

        task_hook.set_progress(0.9, "Parsing robust-bias-aware results")
        task_hook.set_results(_parse_output(output_file))
