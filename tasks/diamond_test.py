import argparse
import os
from pathlib import Path

import django

os.environ.setdefault("DJANGO_SETTINGS_MODULE", "drugstone.settings")
django.setup()

from tasks.diamond import diamond
from tasks.task_hook import TaskHook


def diamond_test(algorithm, parameters):

    def set_progress(progress, status):
        print(f'{progress * 100}% [{status}]')

    def set_result(results):
        print()
        print('Done.')
        print()
        network = results.get('network')
        print('Network:')
        for j, node in enumerate(network['nodes']):
            print(f'   Node #{j + 1}: {node}')
        for j, edge in enumerate(network['edges']):
            print(f'   Edge #{j + 1}: {edge["from"]} -> {edge["to"]}')
        print()
        print(results.get('node_attributes'))
        print(results.get('properties'))

    # try setting the data directory path dynamically
    data_directory = Path(__file__).resolve().parents[1] / "data" / "Networks"
    task_hook = TaskHook(parameters, str(data_directory), set_progress, set_result)
    algorithm(task_hook)


def build_parser():
    parser = argparse.ArgumentParser("Test suite for diamond.py.")
    parser.add_argument("--seeds", type=str, nargs="+", default=['P35612', 'O95158', 'Q9Y6D9', 'Q8N7H5'],
                        help="Names of selected seed proteins.")
    parser.add_argument("--ppi-dataset", "--network", dest="ppi_dataset", type=str, default="NeDRex",
                        help="PPI network identifier or input file.")
    parser.add_argument("--pdi-dataset", type=str, default="NeDRex",
                        help="Optional protein-drug interaction dataset.")
    parser.add_argument("--target", type=str, default="drug-target",
                        help="Analysis target.")
    parser.add_argument("--n", dest="n", type=int, default=200,
                        help="Number of added DIAMOnD nodes (1 to 1000).")
    parser.add_argument("--alpha", type=int, default=1,
                        help="Integer seed weight for DIAMOnD (1 to 100).")
    parser.add_argument("--identifier", type=str, default="uniprot",
                        help="Seed identifier type: symbol, uniprot, entrez, or ensg.")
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
    diamond_test(diamond, parse_parameters())
