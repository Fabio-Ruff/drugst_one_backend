"""Shared PPI network preparation helpers for Drugst.One network-expansion tasks.

Provides reusable namespace normalization, dataset normalization, precomputed `.gt`
graph loading with custom edges/nodes, undirected PPI edge extraction, seed
validation, and tool input serialization that can be shared by nf-core-algorithms
(such as ROBUST-bias-aware, ROBUST and DOMINO implementations).
"""

import logging
import os
import sys
import math
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import graph_tool as gt
from tasks.util.custom_network import add_edges, filter_proteins, remove_ppi_edges
from tasks.util.read_graph_tool_graph import read_graph_tool_graph

logger = logging.getLogger(__name__)

# this alias maps other front-end values and repository conventions to drugstone names
_ID_SPACE_ALIASES = {
    "gene_symbol": "symbol",
    "ensembl": "ensg",
    "ncbigene": "entrez",
}
SUPPORTED_ID_SPACES = frozenset({"symbol", "uniprot", "entrez", "ensg"}) # canonical drugstone namespace spelling


def normalize_id_space(id_space: object) -> str:
    """Normalize a requested identifier namespace to Drugst.One's canonical vocabulary."""
    if not isinstance(id_space, str):
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")
    normalized = id_space.strip().lower()
    normalized = _ID_SPACE_ALIASES.get(normalized, normalized)
    if normalized not in SUPPORTED_ID_SPACES:
        raise ValueError(f"Unsupported identifier namespace: {id_space!r}")
    
    return normalized


def normalize_dataset(
    dataset: object,
    default_name: str,
) -> dict[str, object]:
    """Normalize a frontend dataset selection to {'name': ..., 'licenced': False (default)}."""
    if not dataset:
        return {"name": default_name, "licenced": False}
    if isinstance(dataset, str):
        return {"name": dataset, "licenced": False}
    if isinstance(dataset, dict):
        return dataset
    raise ValueError(f"Unsupported dataset configuration: {dataset!r}")


def as_clean_strings(value: object, *, upper: bool = False) -> list[str]:
    """Coerce a scalar or iterable into a list of stripped, non-empty strings.

    Used to handle DB serializer records (where fields may be single values or
    aggregated lists/sets) and raw input ID lists without duplicating coercion loops.
    """
    if value is None or isinstance(value, bool):
        return []
    items: Iterable[object]
    if isinstance(value, (list, tuple, set)):
        items = value
    else:
        items = (value,)

    cleaned: list[str] = []
    for item in items:
        if item is None or isinstance(item, bool):
            continue
        text = str(item).strip()
        if not text:
            continue
        cleaned.append(text.upper() if upper else text)

    return cleaned


def validate_unit_float(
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


def graph_value_to_json(value: object) -> object:
    """Convert graph-tool property values into JSON-compatible Python values."""
    if value is None or isinstance(value, (str, int, float, bool)):
        if isinstance(value, float) and not math.isfinite(value):
            return None
        return value
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, (list, tuple)):
        return [graph_value_to_json(item) for item in value]
    if hasattr(value, "tolist"):
        return graph_value_to_json(value.tolist())
    if hasattr(value, "item"):
        return graph_value_to_json(value.item())
    raise TypeError(f"Unsupported GraphML property value: {type(value).__name__}")

def parse_finite_float(value: object) -> float | None:
    """Parse a scalar property value as a finite float, returning None for missing/NaN/NA values."""
    if value is None or isinstance(value, bool):
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    
    return numeric if math.isfinite(numeric) else None

def load_ppi_graph(
    data_directory: str,
    graph_id_space: str,
    ppi_dataset: Mapping[str, object],
    pdi_dataset: Mapping[str, object],
    reviewed: bool,
    *,
    seed_ids: Iterable[str],
    custom_edges: bool = False,
    exclude_drugstone_ppi_edges: bool = False,
    input_edges: Sequence[Mapping[str, str]] = (),
    custom_nodes: Iterable[str] | None = None,
) -> gt.Graph:
    """Load and return the precomputed `.gt` PPI graph and apply optional custom edges/nodes.

    Follows drugstone's precomputed graph naming convention:
    `{id_space}_{ppi}-{pdi}[_licenced][_reviewed].gt` and strips drug nodes via
    `read_graph_tool_graph(..., target="protein")`.
    """
    filename = f"{graph_id_space}_{ppi_dataset['name']}-{pdi_dataset['name']}"
    if ppi_dataset.get("licenced") or pdi_dataset.get("licenced"):
        filename += "_licenced"
    if reviewed:
        filename += "_reviewed"
    file_path = os.path.join(data_directory, filename + ".gt")
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Network file not found: {file_path}")

    seed_set = set(seed_ids)
    # Read graph with target='protein' to strip drug nodes and keep only the PPI network.
    g, _, _ = read_graph_tool_graph(file_path, seed_set, graph_id_space, sys.maxsize, target="protein")

    if custom_edges:
        if exclude_drugstone_ppi_edges:
            g = remove_ppi_edges(g)
        g = add_edges(g, list(input_edges))
    if custom_nodes is not None:
        custom_node_ids = list(custom_nodes)
        if not custom_node_ids:
            raise ValueError("Filtering skipped as custom node filtering requires at least one node.")
        g, _, _ = filter_proteins(g, custom_node_ids, [], seed_set)

    return g


def extract_ppi_edges(
    g: gt.Graph,
    *,
    node_attr: str = "internal_id",
) -> tuple[list[tuple[str, str]], set[str]]:
    """Extract deduplicated undirected protein-protein edges and active node IDs.

    Explicitly checks both vertex type (`protein`) and edge type (`protein-protein`)
    so drug-target edges and self-loops are never leaked into PPI expansion tools.
    """
    protein_nodes = {str(g.vertex_properties[node_attr][vertex]) for vertex in g.vertices()
                     if g.vertex_properties["type"][vertex] == "protein" and g.vertex_properties[node_attr][vertex]}

    edges_seen: set[tuple[str, str]] = set()
    edges: list[tuple[str, str]] = []
    for edge in g.edges():
        if g.edge_properties["type"][edge] != "protein-protein":
            continue
        u = str(g.vertex_properties[node_attr][edge.source()])
        v = str(g.vertex_properties[node_attr][edge.target()])
        if not u or not v or u == v or u not in protein_nodes or v not in protein_nodes:
            continue
        edge_key = (min(u, v), max(u, v))
        if edge_key not in edges_seen:
            edges_seen.add(edge_key)
            edges.append(edge_key)
    network_node_ids = {node_id for edge in edges_seen for node_id in edge}

    return edges, network_node_ids


def match_seeds_in_network(
    raw_seeds: Sequence[object],
    network_node_ids: set[str],
    *,
    mapped_by_input: Mapping[str, set[str]] | None = None,
) -> tuple[set[str], list[str]]:
    """Match requested seeds case-insensitively against active PPI network nodes.

    When `mapped_by_input` is provided (e.g. ENSG -> symbol translation), each seed's
    mapped candidate IDs are matched; otherwise each seed is matched directly.
    Returns `(valid_seeds_in_graph_casing, missing_raw_seeds)`.
    """
    network_nodes_by_folded_id = {node_id.casefold(): node_id for node_id in network_node_ids}
    valid_seeds: set[str] = set()
    missing_seeds: list[str] = []
    for seed in raw_seeds:
        clean_seed = str(seed).strip()
        if not clean_seed:
            continue
        if mapped_by_input is not None:
            candidate_ids = mapped_by_input.get(clean_seed.casefold(), set())
        else:
            candidate_ids = {clean_seed}
        matching_ids = {network_nodes_by_folded_id[node_id.casefold()] for node_id in candidate_ids
                        if node_id.casefold() in network_nodes_by_folded_id}
        if matching_ids:
            valid_seeds.update(matching_ids)
        else:
            missing_seeds.append(clean_seed)

    if missing_seeds:
        logger.warning("Skipping seeds not present in the selected PPI network: %s", missing_seeds)

    return valid_seeds, missing_seeds


def write_ppi_inputs(
    work_dir: Path,
    edges: Sequence[tuple[str, str]],
    valid_seeds: set[str],
    *,
    tool_name: str,
    network_filename: str = "network.tsv",
    seeds_filename: str = "seeds.txt",
    delimiter: str = "\t",
    include_header: bool = True,
) -> tuple[Path, Path]:
    """Validate non-empty edges/seeds and serialize them into temporary tool files."""
    if not edges:
        raise RuntimeError(f"No edges found in the active network to send to {tool_name}.")
    if not valid_seeds:
        raise ValueError("No supplied seeds are present in the selected PPI network.")

    seeds_file = work_dir / seeds_filename
    seeds_file.write_text("".join(f"{seed}\n" for seed in sorted(valid_seeds)), encoding="utf-8")
    network_file = work_dir / network_filename
    # important: ROBUST (+bias-aware) unconditionally skips first line (expects header) -> added edge list header by default;
    # tools like DIAMOnD however, parse line 1 as an edge and pass include_header=False
    header = f"source{delimiter}target\n" if include_header else ""
    network_file.write_text(header + "".join(f"{u}{delimiter}{v}\n" for u, v in edges), encoding="utf-8")

    return seeds_file, network_file
