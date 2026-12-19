from dataclasses import dataclass, field
import logging
import math
import random
import tempfile
from pathlib import Path

import graph_tool as gt
from drugstone.settings import DEFAULTS
from drugstone.util.property_calulations import calculate_properties_id_based
from drugstone.util.query_db import query_proteins_by_identifier
from tasks.task_hook import TaskHook
from tasks.util.conda_runner import resolve_conda_executable, run_conda_tool
from tasks.util.custom_network import filter_proteins
from tasks.util.module_parser import parse_module
from tasks.util.ppi_network import (as_clean_strings, extract_ppi_edges, load_ppi_graph, match_seeds_in_network, normalize_dataset, normalize_id_space, write_ppi_inputs,)


CONDA_ENV_NAME = "robust_bias_aware"
TOOL_EXECUTABLE = "robust-bias-aware"
TOOL_TIMEOUT_SECONDS = 25 * 60
UPPER_TREE_REQUEST_CAP = 500
MAX_PYTHONHASHSEED = 2**32 - 1
ALLOWED_STUDY_BIAS_SCORES = ("None", "BAIT_USAGE", "STUDY_ATTENTION")
_ROBUST_PROPERTY_NAMES = ("significance", "nrOfOccurrences", "connected_components_id", "trees",)
logger = logging.getLogger(__name__)

# lookup dictionary from allowed drugstone id_space to robust-bias-aware namespace
# ROBUST does not accept Ensembl gene identifiers -> maps to GENE_SYMBOL, which is also used for graph namespace
_ROBUST_NAMESPACE = {
    "symbol": "GENE_SYMBOL",
    "uniprot": "UNIPROT",
    "entrez": "ENTREZ",
    "ensg": "GENE_SYMBOL",
}

# structured data class to hold the prepared inputs for the robust-bias-aware tool
@dataclass(frozen=True)
class PreparedInputs:
    seeds_file: Path
    network_file: Path
    namespace: str
    graph: gt.Graph
    requested_id_space: str
    reviewed: bool
    preferred_ensg_by_symbol: dict[str, set[str]] = field(default_factory=dict)


def _validate_unit_float(
    name: str,
    value: object,
    *,
    min_inclusive: bool = True,
) -> float:
    """Validate that a parameter is a finite float in [0, 1] or (0, 1]."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"Invalid parameter '{name}': expected a number, got {value!r}.")
    numeric = float(value)
    lower_ok = numeric >= 0.0 if min_inclusive else numeric > 0.0
    if not math.isfinite(numeric) or not lower_ok or numeric > 1.0:
        interval = "[0, 1]" if min_inclusive else "(0, 1]"
        raise ValueError(f"Invalid parameter '{name}': expected a finite number in {interval}, got {value!r}.")
    
    return numeric


def _validate_parameters(
    alpha: object,
    beta: object,
    num_trees: object,
    tau: object,
    study_bias_scores: object,
    gamma: object,
    seed: object = None,
) -> tuple[float, float, int, float, str, float, int | None]:
    """Validate ROBUST-bias-aware parameters strictly before launching the CLI tool."""
    validated_alpha = _validate_unit_float("alpha", alpha, min_inclusive=True)
    validated_beta = _validate_unit_float("beta", beta, min_inclusive=True)
    if isinstance(num_trees, bool) or not isinstance(num_trees, int) or num_trees <= 0 or num_trees > UPPER_TREE_REQUEST_CAP:
        raise ValueError(f"Invalid parameter 'num_trees': expected an integer in [1, {UPPER_TREE_REQUEST_CAP}], got {num_trees!r}.")
    validated_tau = _validate_unit_float("tau", tau, min_inclusive=False)
    if not isinstance(study_bias_scores, str):
        raise ValueError(f"Invalid parameter 'study_bias_scores': expected one of {', '.join(ALLOWED_STUDY_BIAS_SCORES)}, got {study_bias_scores!r}.")
    validated_study_bias = study_bias_scores.strip()
    # against tool README does not accept "NONE" as a valid value, but accepts "None" -> fallback
    if validated_study_bias.lower() == "none":
        validated_study_bias = "None"
    if validated_study_bias not in ALLOWED_STUDY_BIAS_SCORES:
        raise ValueError(f"Invalid parameter 'study_bias_scores': {study_bias_scores!r}. Expected one of {', '.join(ALLOWED_STUDY_BIAS_SCORES)} (custom CSV file paths are not supported).")
    validated_gamma = _validate_unit_float("gamma", gamma, min_inclusive=True)
    if seed is not None and (isinstance(seed, bool) or not isinstance(seed, int) or seed < 0 or seed > MAX_PYTHONHASHSEED):
        raise ValueError(f"Invalid parameter 'seed': expected an integer in [0, {MAX_PYTHONHASHSEED}], got {seed!r}.")

    return validated_alpha, validated_beta, num_trees, validated_tau, validated_study_bias, validated_gamma, seed


# this maps only if necessary in prepare_inputs() for "ensg" and builds forward and backwards mapping
def _map_ensg_to_symbols(
    ensg_ids: list[object],
    reviewed: bool,
) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """Map Ensembl gene identifiers to gene symbols and record reverse ENSG preferences."""
    clean_ids = as_clean_strings(ensg_ids)
    if not clean_ids:
        return {}, {}

    # the uppercase is required as the underlying drugstone/util/query_db.py compares Ensembl IDs directly to passed set with uppercased values)!
    uppercase_ids = {value.upper() for value in clean_ids}
    # this creates a lookup table for ENSEMBL gene identifiers to the graph namespace (e.g., symbols) -> follows first_neighbour.py
    records, _ = query_proteins_by_identifier(uppercase_ids, "ensg", reviewed)

    symbols_by_ensg: dict[str, set[str]] = {}
    for record in records:
        graph_ids = as_clean_strings(record.get("symbol"))
        for source_id in as_clean_strings(record.get("ensg")):
            symbols_by_ensg.setdefault(source_id.casefold(), set()).update(graph_ids)

    # this remembers the original user-provided Ensembl IDs for later retranslation of the ROBUST output back to Ensembl IDs
    preferred_ensg_by_symbol: dict[str, set[str]] = {}
    for clean_value in clean_ids:
        for graph_id in symbols_by_ensg.get(clean_value.casefold(), set()):
            preferred_ensg_by_symbol.setdefault(graph_id.casefold(), set()).add(clean_value.upper())

    return symbols_by_ensg, preferred_ensg_by_symbol


def _filter_to_ensg_mapped_symbols(g: gt.Graph, reviewed: bool) -> gt.Graph:
    """Keep only symbol-space protein vertices that have an ENSG mapping."""
    graph_symbols_by_folded_id: dict[str, set[str]] = {}
    for vertex in g.vertices():
        if g.vertex_properties["type"][vertex] != "protein":
            continue
        symbol = str(g.vertex_properties["internal_id"][vertex]).strip()
        if symbol:
            graph_symbols_by_folded_id.setdefault(symbol.casefold(), set()).add(symbol)

    graph_symbols = {
        symbol
        for symbols in graph_symbols_by_folded_id.values()
        for symbol in symbols
    }
    if not graph_symbols:
        return g

    records, _ = query_proteins_by_identifier(graph_symbols, "symbol", reviewed)
    mapped_symbol_ids: set[str] = set()
    for record in records:
        if not as_clean_strings(record.get("ensg")):
            continue
        for symbol in as_clean_strings(record.get("symbol")):
            mapped_symbol_ids.update(graph_symbols_by_folded_id.get(symbol.casefold(), set()))

    if len(mapped_symbol_ids) < len(graph_symbols):
        unmapped_count = len(graph_symbols) - len(mapped_symbol_ids)
        logger.info("Filtering %d symbol nodes without an ENSG mapping.", unmapped_count) # debug
        g, _, _ = filter_proteins(g, mapped_symbol_ids, [], set())

    return g


def _prepare_inputs(
    task_hook: TaskHook,
    work_dir: Path,
    seeds: list[object],
    ppi_dataset: dict[str, object],
    pdi_dataset: dict[str, object],
) -> PreparedInputs:
    """Create the seed and network files expected by robust-bias-aware."""
    task_hook.set_progress(0.1, "Loading active network")
    config = task_hook.parameters.get("config") or {}

    # --- 1. Select the identifier namespace of the current network and map to available tool namespaces (ROBUST only accepts symbols, entrez, uniprot)
    requested_id_space = normalize_id_space(config.get("identifier") or "symbol")
    namespace = _ROBUST_NAMESPACE[requested_id_space]
    # Ensembl IDs are not supported by ROBUST namespaces (symbol, entrez, uniprot), so we map Ensembl IDs to symbols before loading the graph
    graph_id_space = "symbol" if requested_id_space == "ensg" else requested_id_space
    reviewed = bool(config.get("reviewed", False))

    custom_edges = bool(task_hook.parameters.get("custom_edges", False))
    no_default_edges = bool(task_hook.parameters.get("exclude_drugstone_ppi_edges", False))
    custom_nodes = task_hook.parameters.get("network_nodes") or False
    input_network = task_hook.parameters.get("input_network") or {}
    input_edges = (input_network.get("edges") or []) if custom_edges else []

    # --- 2. Resolve seeds, custom edges, and custom nodes into graph_id_space.
    # Keeps "ensg" translation in an explicit logical branch so symbol/uniprot/entrez stay separated
    if requested_id_space == "ensg":
        ids_to_map: list[object] = list(seeds)
        if custom_nodes:
            ids_to_map.extend(custom_nodes)
        for edge in input_edges:
            ids_to_map.extend([edge["from"], edge["to"]])
        # for ensemble, also include unselected nodes already in input_network so retranslation (prefers their existing IDs...)
        for node in input_network.get("nodes") or []:
            if isinstance(node, dict) and node.get("id"):
                ids_to_map.append(node["id"])

        # all ENSEMBLE/ENSG seeds and custom nodes/edges are mapped to the default symbol graph namespace before loading the graph
        symbols_by_ensg, preferred_ensg_by_symbol = _map_ensg_to_symbols(ids_to_map, reviewed)

        def _symbols_for(values: list[object]) -> set[str]:
            mapped: set[str] = set()
            for clean_value in as_clean_strings(values):
                mapped.update(symbols_by_ensg.get(clean_value.casefold(), set()))
            return mapped

        graph_seed_candidates = _symbols_for(seeds)
        graph_edges = [{"from": source, "to": target} for edge in input_edges
                       for source in _symbols_for([edge["from"]]) for target in _symbols_for([edge["to"]])]
        graph_custom_nodes = list(_symbols_for(list(custom_nodes))) if custom_nodes else None
    else:
        symbols_by_ensg = None
        preferred_ensg_by_symbol = {}
        graph_seed_candidates = set(as_clean_strings(seeds))
        graph_edges = [{"from": str(edge["from"]).strip(), "to": str(edge["to"]).strip()}
                       for edge in input_edges if edge.get("from") and edge.get("to")]
        graph_custom_nodes = as_clean_strings(custom_nodes) if custom_nodes else None

    # --- 3. Load the graph and apply custom filters before excluding symbols without ENSG mappings.
    g = load_ppi_graph(
        task_hook.data_directory,
        graph_id_space,
        ppi_dataset,
        pdi_dataset,
        reviewed,
        seed_ids=graph_seed_candidates,
        custom_edges=custom_edges,
        exclude_drugstone_ppi_edges=no_default_edges,
        input_edges=graph_edges,
        custom_nodes=graph_custom_nodes,
    )
    # this filters out any symbol-space protein nodes that do not have an ENSG mapping (if requested_id_space == "ensg") so that the tool input files only contain valid seeds and network nodes
    if requested_id_space == "ensg":
        g = _filter_to_ensg_mapped_symbols(g, reviewed)

    # --- 4. Serialize PPI edges and match valid seeds against the active network
    task_hook.set_progress(0.2, "Serializing network for robust-bias-aware")
    # explicitly check for protein-protein edges and skip any other edge types (e.g., drug-target edges) via extract_ppi_edges()
    edges, network_node_ids = extract_ppi_edges(g)
    valid_seeds, _ = match_seeds_in_network(seeds, network_node_ids, mapped_by_input=symbols_by_ensg)

    # --- 5. Write temporary tool input files (implementation followed keypathwayminer_task.py, with PPI edge network filtering)
    task_hook.set_progress(0.3, "Writing tool input files")
    seeds_file, network_file = write_ppi_inputs(work_dir, edges, valid_seeds, tool_name=TOOL_EXECUTABLE)

    return PreparedInputs(
        seeds_file=seeds_file,
        network_file=network_file,
        namespace=namespace,
        graph=g,
        requested_id_space=requested_id_space,
        reviewed=reviewed,
        preferred_ensg_by_symbol=preferred_ensg_by_symbol,
    )


def _graph_value_to_json(value: object) -> object:
    """Convert graph-tool property values into JSON-compatible Python values."""
    if value is None or isinstance(value, (str, int, float, bool)):
        if isinstance(value, float) and not math.isfinite(value):
            return None
        return value
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, (list, tuple)):
        return [_graph_value_to_json(item) for item in value]
    if hasattr(value, "tolist"):
        return _graph_value_to_json(value.tolist())
    if hasattr(value, "item"):
        return _graph_value_to_json(value.item())
    raise TypeError(f"Unsupported GraphML property value: {type(value).__name__}")


def _parse_finite_float(value: object) -> float | None:
    """Parse a scalar property value as a finite float, returning None for missing/NaN/NA values."""
    if value is None or isinstance(value, bool):
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    
    return numeric if math.isfinite(numeric) else None


def _parse_output(output_file: Path, seeds_file: Path) -> dict:
    """Uses the module parser utility, then converts its GraphML result to DrugstOne's schema."""
    if not output_file.is_file():
        raise FileNotFoundError(f"ROBUST output file not found: {output_file}")
    if not seeds_file.is_file():
        raise FileNotFoundError(f"ROBUST seed file not found: {seeds_file}")

    graph = parse_module(file_in=output_file, tool="robust_bias_aware", module=output_file, seeds_path=seeds_file)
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
                value = _graph_value_to_json(property_map[vertex])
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
            parsed_score = _parse_finite_float(_graph_value_to_json(significance_map[vertex]))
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


def _translate_results_to_ensg(
    results: dict,
    reviewed: bool,
    preferred_ensg_by_symbol: dict[str, set[str]],
    original_seeds: list[object],
) -> dict:
    """Retranslate symbol-space ROBUST results back into Ensembl (ensg) identifiers."""
    original_ensg_seeds = set(as_clean_strings(original_seeds, upper=True))
    symbol_nodes: list[str] = results["network"]["nodes"]
    unmapped_symbols = {node_id for node_id in symbol_nodes if node_id.casefold() not in preferred_ensg_by_symbol}

    db_ensg_by_symbol: dict[str, set[str]] = {}
    if unmapped_symbols:
        records, _ = query_proteins_by_identifier(unmapped_symbols, "symbol", reviewed)
        for record in records:
            clean_ensg_ids = set(as_clean_strings(record.get("ensg"), upper=True))
            if not clean_ensg_ids:
                continue
            for symbol in as_clean_strings(record.get("symbol")):
                db_ensg_by_symbol.setdefault(symbol.casefold(), set()).update(clean_ensg_ids)

    ensg_by_symbol: dict[str, list[str]] = {}
    missing_symbols: list[str] = []
    for symbol in symbol_nodes:
        folded = symbol.casefold()
        if folded in preferred_ensg_by_symbol:
            ensg_by_symbol[symbol] = sorted(preferred_ensg_by_symbol[folded])
        elif folded in db_ensg_by_symbol:
            # pick a single deterministic Ensembl ID for newly discovered symbols to match drugstone's one-node-per-identifier convention
            ensg_by_symbol[symbol] = [sorted(db_ensg_by_symbol[folded])[0]]
        else:
            missing_symbols.append(symbol)
    if missing_symbols:
        logger.warning("Skipping ROBUST output symbols without an Ensembl mapping: %s", missing_symbols)

    old_node_attributes = results.get("node_attributes", {})
    old_is_seed = old_node_attributes.get("is_seed", {})
    old_scores = old_node_attributes.get("scores")
    old_properties = results.get("properties", {})

    translated_nodes: list[str] = []
    seen_nodes: set[str] = set()
    translated_is_seed: dict[str, bool] = {}
    translated_scores: dict[str, float] = {}
    translated_properties: dict[str, dict[str, object]] = {}
    
    for symbol in symbol_nodes:
        mapped_ensgs = ensg_by_symbol.get(symbol)
        if not mapped_ensgs:
            continue
        symbol_is_seed = bool(old_is_seed.get(symbol, False))
        symbol_score = old_scores.get(symbol) if isinstance(old_scores, dict) else None
        symbol_props = dict(old_properties.get(symbol, {}))
        for ensg_id in mapped_ensgs:
            ensg_is_seed = symbol_is_seed and (not original_ensg_seeds or ensg_id in original_ensg_seeds)
            if ensg_id not in seen_nodes:
                seen_nodes.add(ensg_id)
                translated_nodes.append(ensg_id)
                translated_is_seed[ensg_id] = ensg_is_seed
                translated_properties[ensg_id] = dict(symbol_props)
                if symbol_score is not None:
                    translated_scores[ensg_id] = symbol_score
            else:
                translated_is_seed[ensg_id] = translated_is_seed[ensg_id] or ensg_is_seed
                if symbol_score is not None:
                    previous_score = translated_scores.get(ensg_id)
                    if previous_score is None or symbol_score > previous_score:
                        translated_scores[ensg_id] = symbol_score
                        translated_properties[ensg_id] = dict(symbol_props)

    edges_seen: set[tuple[str, str]] = set()
    translated_edges: list[dict[str, str]] = []
    for edge in results["network"]["edges"]:
        sources = ensg_by_symbol.get(edge["from"], [])
        targets = ensg_by_symbol.get(edge["to"], [])
        for source in sources:
            for target in targets:
                if source == target:
                    continue
                edge_key = (min(source, target), max(source, target))
                if edge_key not in edges_seen:
                    edges_seen.add(edge_key)
                    translated_edges.append({"from": source, "to": target})

    translated_node_attributes: dict[str, object] = {
        "node_types": {node_id: "protein" for node_id in translated_nodes},
        "is_seed": translated_is_seed,
    }
    if isinstance(old_scores, dict):
        translated_node_attributes["scores"] = translated_scores
    return {
        "network": {"nodes": translated_nodes, "edges": translated_edges},
        "target_nodes": [node_id for node_id in translated_nodes if not translated_is_seed[node_id]],
        "node_attributes": translated_node_attributes,
        "properties": translated_properties,
    }


def robust_bias_aware(task_hook: TaskHook):
    """
    This implementation of robust-bias-aware follows the implementation of the nf-core/diseasemodulediscovery pipeline. (https://github.com/nf-core/diseasemodulediscovery)
    (this leverages the tagged release of the robust-bias-aware tool, which is loaded via bioconda and tagged 0.0.1 version: https://github.com/bioconda/bioconda-recipes/blob/master/recipes/robust-bias-aware/meta.yaml)
    The robust-bias-aware python tool has its dependencies installed in a dedicated Conda environment inside the Docker container.
    """
    # the following parameters are available for the tool according to https://github.com/bionetslab/robust_bias_aware
    ## Required arguments:

    # Type: string path to a file
    # Semantics: file with a list of input seed genes (delimiter: newline-separated)
    # Example: /path/to/covid-19-seeds.txt
    # Reasonable default: internally handled path!
    # Acceptable values: valid file paths with valid file format (newline-separated list of gene/protein identifiers)
    seeds = list(task_hook.parameters.get("seeds") or [])

    # Type: string path to a file
    # Semantics: path to the output file where the results will be saved
    # Example: /path/to/output.graphml
    # Reasonable default: internally handled path!
    # Acceptable values: supported output file types: .graphml, .csv, others
        #- .graphml: A .graphml file is written that contains the following vertex properties: isSeed, significance, nrOfOccurrences, connected_components_id, trees
        #- .csv: A .csv file which contains a vertex table with #occurrences, %occurrences, terminal (isSeed)
        #- everything else: An edge list
    # output file is created in a temporary directory and passed to the tool, then parsed and returned to the frontend via task_hook.set_results()

    # these options should also be available to user frontend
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
    # as Drugstone offers more PPI datasets (+ NeDRex, IID, IntAct, OmniPath) usage of a text file is preferred

    # seed : int, optional (default: None)
    # Type: int (optional)
    # Semantics: The seed for the robust-bias-aware algorithm (passed via PYTHONHASHSEED to the subprocess). If None, a random seed is generated
    # Example: 42
    # Reasonable default: None (auto-generated via random.randint(1, 10000))
    # Acceptable values: integer in [0, 4294967295] (CPython PYTHONHASHSEED range), or None
    seed = task_hook.parameters.get("seed", None)
    # If seed is not set, generate a random seed.
    if seed is None:
        seed = random.randint(1, 10000)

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
    # Acceptable values: integer > 0 (capped at UPPER_TREE_REQUEST_CAP in Drugst.One)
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
    # Acceptable values: None, BAIT_USAGE, STUDY_ATTENTION (NONE or None leads to running ROBUST with uniform edge costs)
    # fixed NONE as an option as this is an illegal argument according to debug suite (and therefore defaults to BAIT_USAGE)
    # /opt/conda/envs/robust_bias_aware/lib/python3.12/site-packages/robust/main.py:88: UserWarning: Illegal value NONE for parameter \"study_bias_scores\".\n==> Setting parameter \"study_bias_scores\" to \"BAIT_USAGE\"\n warnings.warn(f'Illegal value {study_bias_scores} for parameter \"study_bias_scores\".\\n'\n"
    #   [outdated for Drugst.One backend: custom two-column CSV file paths are intentionally rejected by _validate_parameters()]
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

    # these parameters are specified and validated by the frontend, but additional backend validation at task endpoint with the above valid ranges
    alpha, beta, num_trees, tau, study_bias_scores, gamma, seed = _validate_parameters(alpha, beta, num_trees, tau, study_bias_scores, gamma, seed)
    task_hook.parameters["seed"] = seed
    # Type: int.
    # Semantics: Number of threads used for running the analysis (if using gt with OpenMP support)
    # Example: 1.
    # Reasonable default: 1.
    # Note: We probably do not want to expose this parameter to the user.
    # excluded for now as the robust-bias-aware tool does not support multithreading and the graph-tool library is compiled without OpenMP support in the Docker container

    # the dataset selection of the user what the user targets (falls back to central DEFAULTS in drugstone/settings)
    ppi_dataset = normalize_dataset(task_hook.parameters.get("ppi_dataset"), DEFAULTS.get("ppi"))
    pdi_dataset = normalize_dataset(task_hook.parameters.get("pdi_dataset"), DEFAULTS.get("pdi"))
    config = task_hook.parameters.get("config") or {}
    calculate_properties = bool(config.get("calculate_properties", False))

    conda = resolve_conda_executable()
    task_hook.set_progress(0.05, "Preparing robust-bias-aware inputs")

    with tempfile.TemporaryDirectory(prefix="robust-bias-") as temp_dir:
        work_dir = Path(temp_dir)
        # write out the selected network and seeds (including namespace mapping) into temporary files
        prepared = _prepare_inputs(task_hook, work_dir, seeds, ppi_dataset, pdi_dataset)

        task_hook.set_progress(0.4, "Running the robust-bias-aware tool")
        output_file = work_dir / "robust-bias.graphml"
        run_conda_tool(
            CONDA_ENV_NAME,
            TOOL_EXECUTABLE,
            [
                "--seeds", str(prepared.seeds_file),
                "--outfile", str(output_file),
                "--network", str(prepared.network_file),
                "--alpha", str(alpha),
                "--beta", str(beta),
                "--n", str(num_trees),
                "--tau", str(tau),
                "--namespace", str(prepared.namespace),
                "--study_bias_scores", str(study_bias_scores),
                "--gamma", str(gamma),
            ],
            cwd=work_dir,
            timeout_seconds=TOOL_TIMEOUT_SECONDS,
            expected_output=output_file,
            conda_executable=conda,
            env={"PYTHONHASHSEED": str(seed)}, # enforces deterministic randomization in the robust-bias-aware tool
        )

        task_hook.set_progress(0.9, "Parsing robust-bias-aware results")
        results = _parse_output(output_file, prepared.seeds_file)
        # before retranslation of Ensembl IDs, this calculates properties and merges ROBUST outputs for frontend availability (pruning, table, etc...)
        properties = calculate_properties_id_based(results["network"]["nodes"], prepared.graph, results["network"]["edges"], calculate_properties)
        for node_id, robust_node_props in results.get("properties", {}).items():
            properties.setdefault(node_id, {}).update(robust_node_props)
        results["properties"] = properties

        if prepared.requested_id_space == "ensg":
            results = _translate_results_to_ensg(results, prepared.reviewed, prepared.preferred_ensg_by_symbol, seeds)
        # attach task_hook.parameters (mirroring clustering tasks) so runtime-generated values like seed are returned by drugstone/views.py:result_view()
        results.update({
            "parameters": task_hook.parameters,
            "gene_interaction_dataset": ppi_dataset,
            "drug_interaction_dataset": pdi_dataset,
        })
        task_hook.set_results(results)
