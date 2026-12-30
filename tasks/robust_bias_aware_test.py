import argparse
import os
from pathlib import Path

import django

os.environ.setdefault("DJANGO_SETTINGS_MODULE", "drugstone.settings")
django.setup()

from tasks.robust_bias_aware import robust_bias_aware
from tasks.task_hook import TaskHook


def robust_bias_test(algorithm, parameters):

    def set_progress(progress, status):
        print(f'{progress * 100}% [{status}]')

    def set_result(results):
        print()
        print(f'Done.')
        print()
        network = results.get('network')
        print('Network:')
        for j, node in enumerate(network['nodes']):
            print(f'   Node #{j + 1}: {node}')
        for j, edge in enumerate(network['edges']):
            print(f'   Edge #{j + 1}: {edge["from"]} -> {edge["to"]}')
        print()
        print(results.get('node_attributes'))

    # try setting the data directory path dynamically
    data_directory = Path(__file__).resolve().parents[1] / "data" / "Networks"
    task_hook = TaskHook(parameters, str(data_directory), set_progress, set_result)
    algorithm(task_hook)


def build_parser():
    parser = argparse.ArgumentParser("Test suite for robust_bias.py.")
    parser.add_argument("--seeds", type=str, nargs="+", default=['P35612', 'O95158', 'Q9Y6D9', 'Q8N7H5'],
                        help="Names of selected seed proteins.")
    parser.add_argument("--ppi-dataset", "--network", dest="ppi_dataset", type=str, default="NeDRex",
                        help="PPI network identifier or input file.")
    parser.add_argument("--pdi-dataset", type=str, default="NeDRex",
                        help="Optional protein-drug interaction dataset.")
    parser.add_argument("--target", type=str, default="drug-target",
                        help="Analysis target.")
    # not needed to be set as a parameter as these are normally all defaults
    parser.add_argument("--alpha", type=float, default=0.25,
                        help="Initial fraction for ROBUST (0 to 1).")
    parser.add_argument("--beta", type=float, default=0.90,
                        help="Reduction factor for ROBUST (0 to 1).")
    parser.add_argument("--num-trees", "--n", dest="num_trees", type=int, default=30,
                        help="Number of Steiner trees to compute.")
    parser.add_argument("--tau", type=float, default=0.1,
                        help="Threshold fraction for a node to be considered robust (0, 1].")
    parser.add_argument("--identifier", type=str, default="uniprot",
                        help="Seed identifier type: symbol, uniprot, entrez, or ensg.")
    parser.add_argument("--study-bias-scores", type=str, default="BAIT_USAGE",
                        help="Study bias score source or input file.")
    parser.add_argument("--gamma", type=float, default=1.0,
                        help="Study-bias weighting parameter (0 to 1).")
    parser.add_argument("--seed", type=int, default=None,
                        help="Optional random seed for PYTHONHASHSEED (default: auto-generated).")
    return parser


def parse_parameters(args=None):
    parameters = vars(build_parser().parse_args(args))
    parameters["config"] = {"identifier": parameters.pop("identifier")}
    # make parameters dicts as expected by the algorithm (for testing purposes use unlicensed)
    parameters["ppi_dataset"] = {
        "name": parameters["ppi_dataset"],
        "licenced": False,
    }
    parameters["pdi_dataset"] = {
        "name": parameters["pdi_dataset"],
        "licenced": False,
    }

    return parameters


if __name__ == '__main__':
    robust_bias_test(robust_bias_aware, parse_parameters())
