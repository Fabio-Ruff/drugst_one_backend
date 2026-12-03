import shutil
import subprocess
import tempfile
from pathlib import Path

from tasks.task_hook import TaskHook


CONDA_ENV_NAME = "robust_bias_aware"
TOOL_EXECUTABLE = "robust-bias-aware"
TOOL_TIMEOUT_SECONDS = 25 * 60


def _prepare_inputs(task_hook: TaskHook, work_dir: Path) -> tuple[Path, Path, str]:
    """Create the seed and network files expected by robust-bias-aware."""
    raise NotImplementedError(
        "Fill in input serialization and namespace mapping for robust-bias-aware."
    )


def _parse_output(output_file: Path) -> dict:
    """Convert the tool's GraphML output to the DrugstOne result format."""
    raise NotImplementedError(
        "Fill in GraphML parsing and DrugstOne result construction."
    )


def robust_bias(task_hook: TaskHook):
    """
    Run robust-bias-aware in its dedicated Conda environment.
    This follows the implementation of the nfcore/diseasemodule pipeline.
    (this leverages the tagged release of the robust-bias-aware tool, which is loaded via conda and .env version: https://github.com/bioconda/bioconda-recipes/blob/master/recipes/robust-bias-aware/meta.yaml)


    
[1] --network NETWORK					Description: Specify path to graph or identifier of networks shipped with ROBUST ('BioGRID', 'APID', 'STRING'), type=str or file (allowed types: .graphml, .txt, .csv, .tsv), default: 'BioGRID' [read more below]

Network input options:
	- A two-column edgelist. File types and corresponding delimiters are as follows: 1. '.txt' file should be space-separated 2. '.tsv' file should be tab-separated 3. '.csv' file should be comma-separated. No other file  formats except '.txt', '.csv' and '.tsv' are accepted at the moment.
	- A valid .graphml file
	- In-built network name {'BioGRID', 'APID', 'STRING'}


[2] --alpha ALPHA					Description: initial fraction for ROBUST, type=float, expected range=[0,1], default: 0.25

[3] --beta BETA						Description: reduction factor for ROBUST, type=float, expected range=[0,1], default: 0.90

[4] --n N						Description: # of steiner trees for ROBUST, type=int, expected range=(0,+inf], default: 30

[5] --tau TAU						Description: threshold value for ROBUST, type=float, expected range=(0,1], default: 0.1

[6] --namespace {'ENTREZ', 'GENE_SYMBOL', 'UNIPROT'}	Description: gene/ protein identifier options for study bias data, type=str, default: 'GENE_SYMBOL'

[7] --study-bias-scores					Description: specify edge weight function used by ROBUST, type=str, default: 'BAIT_USAGE' [read more below]

Study bias score input options:
	- A two-column file (delimiter: comma), where the first column is the gene or protein name (column datatype: string) and the second column is the study bias score (column datatype: int).
	- In-built study-bias-score options {'NONE' or 'None', 'BAIT_USAGE', 'STUDY_ATTENTION'} ('NONE' or 'None' leads to running ROBUST with uniform edge costs.)


--gamma							Description: Hyper-parameter gamma used by bias-aware edge weights. This hyperparameter regulates to what extent the study bias data is being leveraged when running ROBUST., type=float, expected range=[0,1], default: 1.00
    """
    # the following parameters are available for the tool according to https://github.com/bionetslab/robust_bias_aware

    

    if not task_hook.seeds:
        raise ValueError("robust-bias-aware requires at least one seed.")

    conda = shutil.which("conda")
    if conda is None:
        raise RuntimeError("Conda is not available on the task worker PATH.")

    task_hook.set_progress(0.05, "Preparing robust-bias-aware inputs")

    with tempfile.TemporaryDirectory(prefix="robust-bias-") as temp_dir:
        work_dir = Path(temp_dir)
        seeds_file, network_file, namespace = _prepare_inputs(task_hook, work_dir)
        output_file = work_dir / "robust-bias.graphml"

        command = [
            conda,
            "run",
            "--no-capture-output",
            "-n",
            CONDA_ENV_NAME,
            TOOL_EXECUTABLE,
            "--seeds",
            str(seeds_file),
            "--outfile",
            str(output_file),
            "--namespace",
            namespace,
            "--network",
            str(network_file),
        ]

        task_hook.set_progress(0.1, "Running robust-bias-aware")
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
