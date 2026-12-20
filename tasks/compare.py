from tasks.task_hook import TaskHook


def compare(task_hook: TaskHook):
    # 1. read the two tokens from the parameters dict
    token_a = task_hook.parameters["token_a"]
    token_b = task_hook.parameters["token_b"]

    # 2. (later) load tasks A and B and compare them

    # 3. save a small test result so we can check it works
    task_hook.set_results({
        "algorithm": "compare",
        "hello": "compare",
        "tokenA": token_a,
        "tokenB": token_b,
    })