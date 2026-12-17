import logging
import math
import shutil
import subprocess
import tempfile
import os
import sys
from pathlib import Path

import graph_tool as gt
from drugstone.settings import DEFAULTS
from drugstone.util.property_calulations import calculate_properties_id_based
from drugstone.util.query_db import query_proteins_by_identifier
from tasks.task_hook import TaskHook
from tasks.util.custom_network import add_edges, filter_proteins, remove_ppi_edges
from tasks.util.read_graph_tool_graph import read_graph_tool_graph
from tasks.util.module_parser import parse_module


CONDA_ENV_NAME = "robust_bias_aware"
TOOL_EXECUTABLE = "robust-bias-aware"
TOOL_TIMEOUT_SECONDS = 25 * 60
UPPER_TREE_REQUEST_CAP = 500
ALLOWED_STUDY_BIAS_SCORES = ("NONE", "BAIT_USAGE", "STUDY_ATTENTION")
_ROBUST_PROPERTY_NAMES = (
    "significance",
    "nrOfOccurrences",
    "connected_components_id",
    "trees",
)
logger = logging.getLogger(__name__)

_ROBUST_NAMESPACE_BY_ID_SPACE = {
    "symbol": "GENE_SYMBOL",
    "uniprot": "UNIPROT",
    "entrez": "ENTREZ",
    # ROBUST does not accept Ensembl gene identifiers -> maps to GENE_SYMBOL, which is also used for graph namespace
    "ensg": "GENE_SYMBOL",
    # now frontend passed values are already normalized in backend_tasks.py (via via identifier_map = {'ensembl': 'ensg', 'ncbigene': 'entrez'})
    # but this is kept here for any direct backend calls (e.g. mock tests) that may use the original frontend values
    "ensembl": "GENE_SYMBOL",
    "ncbigene": "ENTREZ"
}
_ID_SPACE_BY_ROBUST_NAMESPACE = {
    "GENE_SYMBOL": "symbol",
    "UNIPROT": "uniprot",
    "ENTREZ": "entrez",
}


def _normalize_id_space(id_space: object) -> str:
    """Normalize the frontend identifiers to a common vocabulary that can be used for further mappings"""
    # follows nf-core namespace mapping and is extended with Drugstone front-end values
    if not isinstance(id_space, str):
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")

    normalized = id_space.strip().lower()
    if normalized == "gene_symbol": # frontend does not use this, but keep for redundancy as used inside repo
        normalized = "symbol"
    # now frontend passed values are already normalized in backend_tasks.py (via via identifier_map = {'ensembl': 'ensg', 'ncbigene': 'entrez'})
    # but this is kept here for any direct backend calls (e.g. mock tests) that may use the original frontend values
    elif normalized == "ensembl":
        normalized = "ensg"
    elif normalized == "ncbigene":
        normalized = "entrez"
    
    # throw an error if there is not a recognized namespace in the task identifier
    if normalized not in _ROBUST_NAMESPACE_BY_ID_SPACE:
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")
    return normalized


def _map_identifier(normalized_id_space: str) -> str:
    """Return the ROBUST namespace for an already-normalized identifier space."""
    return _ROBUST_NAMESPACE_BY_ID_SPACE[normalized_id_space]


def _normalize_dataset(
    dataset: object, 
    default_name: str
) -> dict[str, object]:
    """Normalize the frontend dataset selection (with default values and false license)."""
    if not dataset:
        return {"name": default_name, "licenced": False}
    if isinstance(dataset, str):
        return {"name": dataset, "licenced": False}
    if isinstance(dataset, dict):
        return dataset
    raise ValueError(f"Unsupported dataset configuration: {dataset!r}")


def _validate_unit_float(
    name: str,
    value: object,
    *,
    min_inclusive: bool = True,
) -> float:
    """Validate that a parameter is a finite float in [0, 1] or (0, 1]."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(
            f"Invalid parameter '{name}': expected a number, got {value!r}."
        )
    numeric = float(value)
    lower_ok = numeric >= 0.0 if min_inclusive else numeric > 0.0
    if not math.isfinite(numeric) or not lower_ok or numeric > 1.0:
        interval = "[0, 1]" if min_inclusive else "(0, 1]"
        raise ValueError(
            f"Invalid parameter '{name}': expected a finite number in {interval}, got {value!r}."
        )
    return numeric


def _validate_parameters(
    alpha: object,
    beta: object,
    num_trees: object,
    tau: object,
    study_bias_scores: object,
    gamma: object,
) -> tuple[float, float, int, float, str, float]:
    """Validate ROBUST-bias-aware parameters strictly before launching the CLI tool."""
    validated_alpha = _validate_unit_float("alpha", alpha, min_inclusive=True)
    validated_beta = _validate_unit_float("beta", beta, min_inclusive=True)
    if (
        isinstance(num_trees, bool)
        or not isinstance(num_trees, int)
        or num_trees <= 0
        or num_trees > UPPER_TREE_REQUEST_CAP
    ):
        raise ValueError(
            f"Invalid parameter 'num_trees': expected an integer in [1, {UPPER_TREE_REQUEST_CAP}], "
            f"got {num_trees!r}."
        )
    validated_tau = _validate_unit_float("tau", tau, min_inclusive=False)
    if not isinstance(study_bias_scores, str):
        raise ValueError(
            "Invalid parameter 'study_bias_scores': expected one of "
            f"{', '.join(ALLOWED_STUDY_BIAS_SCORES)}, got {study_bias_scores!r}."
        )
    validated_study_bias = study_bias_scores.strip()
    if validated_study_bias not in ALLOWED_STUDY_BIAS_SCORES:
        raise ValueError(
            f"Invalid parameter 'study_bias_scores': {study_bias_scores!r}. "
            f"Expected one of {', '.join(ALLOWED_STUDY_BIAS_SCORES)} "
            "(custom CSV file paths are not supported)."
        )
    validated_gamma = _validate_unit_float("gamma", gamma, min_inclusive=True)
    return (
        validated_alpha,
        validated_beta,
        num_trees,
        validated_tau,
        validated_study_bias,
        validated_gamma,
    )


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

    # the uppercase is required as the underlying drugstone/util/query_db.py compares Ensembl IDs directly to passed set with uppercased values)!
    uppercase_ids = {value.upper() for value in clean_ids}
    # this creates a lookup table for ENSEMBL gene identifiers to the graph namespace (e.g., symbols) -> follows first_neighbour.py
    records, _ = query_proteins_by_identifier(uppercase_ids, id_space, reviewed)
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
    ppi_dataset: dict[str, object],
    pdi_dataset: dict[str, object],
) -> tuple[Path, Path, str, gt.Graph, str, bool, dict[str, set[str]]]:
    """Create the seed and network files expected by robust-bias-aware."""

    task_hook.set_progress(0.1, "Loading active network")
    config = task_hook.parameters.get("config") or {}
    # --- 1 select the identifier namespace of the current network and map to available tool namespaces (ROBUST only accepts symbols, entrez, uniprot)
    requested_id_space = _normalize_id_space(config.get("identifier") or "symbol")
    namespace = _map_identifier(requested_id_space)
    # Ensembl IDs are not supported by ROBUST namespaces (symbol, entrez, uniprot), so we map Ensembl IDs to symbols before loading the graph
    graph_id_space = _ID_SPACE_BY_ROBUST_NAMESPACE[namespace]

    # --- 2 load graph from frontend dataset selection which specifies mapping to local .gt graph file
    reviewed = bool(config.get("reviewed", False))
    # loads the precomputed graph file withe the ROBUST mapped identifier namespace (requires translation and retranslation of IDs)
    filename = f"{graph_id_space}_{ppi_dataset['name']}-{pdi_dataset['name']}"
    if ppi_dataset.get("licenced") or pdi_dataset.get("licenced"):
        filename += "_licenced"
    if reviewed:
        filename += "_reviewed"
    file_path = os.path.join(task_hook.data_directory, filename + ".gt")

    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Network file not found: {file_path}")
    
    # --- 3 Select seeds and active network nodes plus mapping of identifiers before loading the graph: ENSG seeds map to graph symbols
    custom_edges = bool(task_hook.parameters.get("custom_edges", False))
    no_default_edges = bool(task_hook.parameters.get("exclude_drugstone_ppi_edges", False))
    custom_nodes = task_hook.parameters.get("network_nodes") or False
    input_network = task_hook.parameters.get("input_network") or {}
    input_edges = (
        input_network.get("edges") or []
        if custom_edges
        else []
    )
    ids_to_map = list(seeds)
    if custom_nodes:
        ids_to_map.extend(custom_nodes)
    for edge in input_edges:
        ids_to_map.extend([edge["from"], edge["to"]])
    # for ensemble, also include unselected nodes already in input_network so retranslation (prefers their existing IDs...)
    if requested_id_space == "ensg":
        for node in input_network.get("nodes") or []:
            if isinstance(node, dict):
                node_id = node.get("id")
                if node_id:
                    ids_to_map.append(node_id)
    # all ENSEMBLE/ENSG seeds and custom nodes/edges are mapped to the default symbol graph namespace before loading the graph
    ids_by_input = _map_ids_to_graph_namespace(ids_to_map, requested_id_space, reviewed)
    # this remembers the original user-provided Ensembl IDs for later retranslation of the ROBUST output back to Ensembl IDs
    preferred_ensg_by_symbol: dict[str, set[str]] = {}
    if requested_id_space == "ensg":
        for value in ids_to_map:
            clean_value = str(value).strip()
            if not clean_value:
                continue
            for graph_id in ids_by_input.get(clean_value.casefold(), set()):
                preferred_ensg_by_symbol.setdefault(graph_id.casefold(), set()).add(
                    clean_value.upper()
                )

    def graph_ids_for(values: list[object]) -> set[str]:
        graph_ids = set()
        for value in values:
            clean_value = str(value).strip()
            graph_ids.update(ids_by_input.get(clean_value.casefold(), set()))
        return graph_ids

    graph_seed_candidates = graph_ids_for(seeds)
    # read graph, target='protein' strips drug nodes and keeps only the PPI network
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

    task_hook.set_progress(0.2, "Serializing network for robust-bias-aware")
    # --- 4. Serialize graph to 2-column TSV edge list
    node_attr = "internal_id"
    protein_nodes = {
        str(g.vertex_properties[node_attr][vertex])
        for vertex in g.vertices()
        if g.vertex_properties["type"][vertex] == "protein"
        and g.vertex_properties[node_attr][vertex]
    }
    edges_seen = set()
    network_lines = []

    # explicitly check for protein-protein edges and skip any other edge types (e.g., drug-target edges) to ensure that the network is a PPI network
    # this is in constrast to keypathwayminer_task.py which uses both edges, but custom_network.py also uses this e-type check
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

    task_hook.set_progress(0.3, "Writing tool input files")
    # --- 5 write the network to a file (implementation followed keypathwayminer_task.py, with PPI edge network filtering)
    seeds_file = work_dir / "seeds.txt"
    seeds_file.write_text(
        "".join(f"{seed}\n" for seed in sorted(valid_seeds)),
        encoding="utf-8",
    )
    network_file = work_dir / "network.tsv"
    network_file.write_text(network_tsv, encoding="utf-8")

    return (
        seeds_file,
        network_file,
        namespace,
        g,
        requested_id_space,
        reviewed,
        preferred_ensg_by_symbol,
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
    """Uses the module parser utility, then convert its GraphML result to DrugstOne's schema."""
    if not output_file.is_file():
        raise FileNotFoundError(f"ROBUST output file not found: {output_file}")
    if not seeds_file.is_file():
        raise FileNotFoundError(f"ROBUST seed file not found: {seeds_file}")

    parsed_output = output_file.with_name(f"{output_file.stem}-parsed.graphml")
    parse_module(
        file_in=output_file,
        tool="robust_bias_aware",
        module=output_file,
        seeds_path=seeds_file,
        output=str(parsed_output),
    )
    graph = gt.load_graph(str(parsed_output))
    vertex_properties = graph.vertex_properties
    missing_properties = {"name", "is_seed"}.difference(vertex_properties)
    if missing_properties:
        raise ValueError(
            "Parsed ROBUST GraphML is missing required vertex properties: "
            f"{sorted(missing_properties)}"
        )

    names = vertex_properties["name"]
    is_seed_property = vertex_properties["is_seed"]
    vertices = list(graph.vertices())
    node_ids = [str(names[vertex]) for vertex in vertices]
    if any(not node_id for node_id in node_ids):
        raise ValueError("Parsed ROBUST GraphML contains a node without an identifier.")
    if len(node_ids) != len(set(node_ids)):
        raise ValueError("Parsed ROBUST GraphML contains duplicate node identifiers.")

    is_seed = {
        node_id: bool(is_seed_property[vertex])
        for node_id, vertex in zip(node_ids, vertices)
    }
    node_attributes: dict[str, object] = {
        "node_types": {node_id: "protein" for node_id in node_ids},
        "is_seed": is_seed,
    }
    # Store ROBUST vertex properties under result["properties"] so result_view()merges them onto each node's properties dict for frontend availability
    robust_properties: dict[str, dict[str, object]] = {
        node_id: {} for node_id in node_ids
    }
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
            parsed_score = _parse_finite_float(
                _graph_value_to_json(significance_map[vertex])
            )
            if parsed_score is not None:
                scores[node_id] = parsed_score
        node_attributes["scores"] = scores

    edges = [
        {
            "from": str(names[edge.source()]),
            "to": str(names[edge.target()]),
        }
        for edge in graph.edges()
    ]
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
    original_ensg_seeds = {
        str(seed).strip().upper() for seed in original_seeds if seed and str(seed).strip()
    }
    symbol_nodes: list[str] = results["network"]["nodes"]
    unmapped_symbols = {
        node_id
        for node_id in symbol_nodes
        if node_id.casefold() not in preferred_ensg_by_symbol
    }

    db_ensg_by_symbol: dict[str, set[str]] = {}
    if unmapped_symbols:
        records, _ = query_proteins_by_identifier(unmapped_symbols, "symbol", reviewed)
        for record in records:
            symbols = record.get("symbol") or []
            if not isinstance(symbols, (list, tuple, set)):
                symbols = [symbols]
            ensg_ids = record.get("ensg") or []
            if not isinstance(ensg_ids, (list, tuple, set)):
                ensg_ids = [ensg_ids]
            clean_ensg_ids = {
                str(ensg_id).strip().upper()
                for ensg_id in ensg_ids
                if ensg_id and str(ensg_id).strip()
            }
            if not clean_ensg_ids:
                continue
            for symbol in symbols:
                if symbol and str(symbol).strip():
                    db_ensg_by_symbol.setdefault(str(symbol).strip().casefold(), set()).update(
                        clean_ensg_ids
                    )

    ensg_by_symbol: dict[str, list[str]] = {}
    missing_symbols: list[str] = []
    for symbol in symbol_nodes:
        folded = symbol.casefold()
        if folded in preferred_ensg_by_symbol:
            ensg_by_symbol[symbol] = sorted(preferred_ensg_by_symbol[folded])
        elif folded in db_ensg_by_symbol:
            # pick a single deterministic Ensembl ID for newly discovered symbols to match Drugst.One's one-node-per-identifier convention.
            ensg_by_symbol[symbol] = [sorted(db_ensg_by_symbol[folded])[0]]
        else:
            missing_symbols.append(symbol)

    if missing_symbols:
        logger.warning(
            "Skipping ROBUST output symbols without an Ensembl mapping: %s",
            missing_symbols,
        )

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
            ensg_is_seed = symbol_is_seed and (
                not original_ensg_seeds or ensg_id in original_ensg_seeds
            )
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
        "target_nodes": [
            node_id for node_id in translated_nodes if not translated_is_seed[node_id]
        ],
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

    # these parameters are specified and validated by the frontend, but additional backend validation at task endpoint with the above valid ranges
    (
        alpha,
        beta,
        num_trees,
        tau,
        study_bias_scores,
        gamma,
    ) = _validate_parameters(
        alpha=alpha,
        beta=beta,
        num_trees=num_trees,
        tau=tau,
        study_bias_scores=study_bias_scores,
        gamma=gamma,
    )
    # Type: int.
    # Semantics: Number of threads used for running the analysis (if using gt with OpenMP support)
    # Example: 1.
    # Reasonable default: 1.
    # Note: We probably do not want to expose this parameter to the user.
    # excluded for now as the robust-bias-aware tool does not support multithreading and the graph-tool library is compiled without OpenMP support in the Docker container

    # the dataset selection of the user what the user targets (falls back to central DEFAULTS in drugstone/settings)
    ppi_dataset = _normalize_dataset(task_hook.parameters.get("ppi_dataset"), DEFAULTS.get("ppi"))
    pdi_dataset = _normalize_dataset(task_hook.parameters.get("pdi_dataset"), DEFAULTS.get("pdi"))
    config = task_hook.parameters.get("config") or {}
    calculate_properties = bool(config.get("calculate_properties", False))

    conda = shutil.which("conda")
    if conda is None:
        raise RuntimeError("Conda is not available on the task worker PATH, check Docker configuration.")

    task_hook.set_progress(0.05, "Preparing robust-bias-aware inputs")

    with tempfile.TemporaryDirectory(prefix="robust-bias-") as temp_dir:
        work_dir = Path(temp_dir)
        # write out the selected network and seeds (including namespace mapping) into temporary files
        (
            seeds_file,
            network_file,
            namespace,
            g,
            requested_id_space,
            reviewed,
            preferred_ensg_by_symbol,
        ) = _prepare_inputs(task_hook, work_dir, seeds, ppi_dataset, pdi_dataset)

        task_hook.set_progress(0.4, "Running the robust-bias-aware tool")
        output_file = work_dir / "robust-bias.graphml"
        command = [
            conda, "run", "--no-capture-output", "--name", CONDA_ENV_NAME, "--", # explicit conda end necessary: as short name "-n" is used for both conda and tool command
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

        try:
            result = subprocess.run(
                command,
                cwd=work_dir,
                check=False,
                capture_output=True,
                text=True,
                timeout=TOOL_TIMEOUT_SECONDS,
            )
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(
                f"robust-bias-aware timed out after {TOOL_TIMEOUT_SECONDS // 60} minutes."
            ) from exc

        if result.returncode:
            error_output = result.stderr.strip() or result.stdout.strip() or "no error output"
            raise RuntimeError(
                "robust-bias-aware failed "
                f"(exit {result.returncode}): {error_output}"
            )

        if not output_file.is_file():
            raise RuntimeError(
                f"robust-bias-aware completed without producing {output_file.name}."
            )

        task_hook.set_progress(0.9, "Parsing robust-bias-aware results")

        results = _parse_output(output_file, seeds_file)
        # before retranslatiion of Ensembl IDs, this calculates properties and merges ROBUST outputs for frontend availability (pruning, table, etc...)
        properties = calculate_properties_id_based(
            results["network"]["nodes"],
            g,
            results["network"]["edges"],
            calculate_properties,
        )
        for node_id, robust_node_props in results.get("properties", {}).items():
            properties.setdefault(node_id, {}).update(robust_node_props)
        results["properties"] = properties

        if requested_id_space == "ensg":
            results = _translate_results_to_ensg(
                results,
                reviewed,
                preferred_ensg_by_symbol,
                seeds,
            )

        # omit "parameters" here (matching multi_steiner.py) as drugstone/views.py:result_view()already attaches them from Task in the DB
        results.update({
            "gene_interaction_dataset": ppi_dataset,
            "drug_interaction_dataset": pdi_dataset,
        })
        task_hook.set_results(results)
