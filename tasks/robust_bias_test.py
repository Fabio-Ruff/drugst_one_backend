from tasks.robust_bias import robust_bias
from tasks.task_hook import TaskHook
import argparse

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
            
    task_hook = TaskHook(parameters, '../data/', set_progress, set_result)
    algorithm(task_hook)

if __name__ == '__main__':
    parser = argparse.ArgumentParser("Test suite for robust_bias_task.py.")
    parser.add_argument("--seeds", type=str, nargs="+", default=['P35612', 'O95158', 'Q9Y6D9', 'Q8N7H5'],
                        help="Names of selected seed proteins (UNIPROT IDs or names of viral proteins).")

    # make further arguments available to the robust_bias function once implemented
    
    parameters = vars(parser.parse_args())
    robust_bias_test(robust_bias, parameters)