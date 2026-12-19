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

CONDA_ENV_NAME = "robust"
TOOL_EXECUTABLE = "robust-pcst"
TOOL_TIMEOUT_SECONDS = 25 * 60
UPPER_TREE_REQUEST_CAP = 500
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

def _validate_parameters(alpha, beta, num_trees, tau, seed):
    pass

def _prepare_inputs(task_hook, work_dir, seeds, ppi_dataset, pdi_dataset):
    pass

def _parse_output(output_file, seeds_file):
    pass

def robust_bias_aware(task_hook: TaskHook):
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
    task_hook.set_progress(0.05, "Preparing robust tool-pcst inputs")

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
        # before retranslation of Ensembl IDs, this calculates properties and merges ROBUST outputs for frontend availability (pruning, table, etc...)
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
