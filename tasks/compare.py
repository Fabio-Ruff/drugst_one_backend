from tasks.task_hook import TaskHook
from drugstone.backend_tasks import (
    start_task,
    refresh_from_redis,
    task_stats,
    task_result,
    task_parameters,
)
from drugstone.models import Task

def compare(task_hook: TaskHook):
  
    token_a = task_hook.parameters["token_a"]
    token_b = task_hook.parameters["token_b"]
    
    task_a = Task.objects.get(token=token_a) # is Django for "find the row in the Task table whose token equals this"
    result_a = task_result(task_a)
    params_a = task_parameters(task_a)

    task_b = Task.objects.get(token=token_b) 
    result_b = task_result(task_b)
    params_b = task_parameters(task_b)

    result = compare_function(result_a, result_b, params_a, params_b)
    result["algorithm"] = "compare"
    result["token_a"] = token_a
    result["token_b"] = token_b

    task_hook.set_results(result)


SKIP = {"config", "input_network", "custom_edges"} 

def compare_nodes(dataA, dataB):
    node_ids_A = set(dataA["network"]["nodes"])
    node_ids_B = set(dataB["network"]["nodes"])

    common_nodes = node_ids_A.intersection(node_ids_B)
    node_unique_to_A = node_ids_A - node_ids_B
    node_unique_to_B = node_ids_B - node_ids_A
    return {"both": list(common_nodes), "onlyA": list(node_unique_to_A), "onlyB": list(node_unique_to_B)}


def edge_set(edges):
   
    ids = set()
    for edge in edges:
        a = edge["from"]
        b = edge["to"]
        if a > b:
            a, b = b, a
        ids.add((a, b))
    return ids


def compare_edges(dataA, dataB):
    edge_ids_A = edge_set(dataA["network"]["edges"])
    edge_ids_B = edge_set(dataB["network"]["edges"])

    common_edges = edge_ids_A.intersection(edge_ids_B)
    edge_unique_to_A = edge_ids_A - edge_ids_B
    edge_unique_to_B = edge_ids_B - edge_ids_A
    return {"both": list(common_edges), "onlyA": list(edge_unique_to_A), "onlyB": list(edge_unique_to_B)}


def compare_params(paramsA, paramsB):
    keysA = set(paramsA.keys()) - SKIP
    keysB = set(paramsB.keys()) - SKIP

    different = {}
    same = {}
    for key in keysA & keysB:
        a = paramsA[key]
        b = paramsB[key]
        # seeds: order doesn't matter
        if key == "seeds":
            a = set(a)
            b = set(b)
        if a != b:
            different[key] = [paramsA[key], paramsB[key]]
        else:
            same[key] = paramsA[key]

    onlyA = {}
    for key in keysA - keysB:
        onlyA[key] = paramsA[key]

    onlyB = {}
    for key in keysB - keysA:
        onlyB[key] = paramsB[key]

    return {"different": different, "shared": same, "onlyA": onlyA, "onlyB": onlyB}

def compare_function(dataA, dataB, paramsA, paramsB):
    nodes = compare_nodes(dataA, dataB)
    edges = compare_edges(dataA, dataB)

    tags = {}
    for group in ["both", "onlyA", "onlyB"]:
        for node in nodes[group]:
            tags[node] = group

    all_edges = []
    for group in ["both", "onlyA", "onlyB"]:
        for edge in edges[group]:
            all_edges.append({"from": edge[0], "to": edge[1], "compare_tag": group})

   
    shared = len(nodes["both"])
    count_a = shared + len(nodes["onlyA"])
    count_b = shared + len(nodes["onlyB"])
    union = shared + len(nodes["onlyA"]) + len(nodes["onlyB"])

    
    if union > 0:
        jaccard = round(shared / union, 3)
    else:
        jaccard = 0


    if count_a > 0:
        a_in_b = round(shared / count_a, 3)
    else:
        a_in_b = 0
    if count_b > 0:
        b_in_a = round(shared / count_b, 3)
    else:
        b_in_a = 0

    # 6. merge node_types and is_seed from both tasks
    node_types = {}
    is_seed = {}
    for data in [dataA, dataB]:
        attributes = data.get("node_attributes", {})
        types = attributes.get("node_types", {})
        seeds = attributes.get("is_seed", {})
        for node in types:
            node_types[node] = types[node]
        for node in seeds:
            # a node counts as seed if it is a seed in A or in B
            if node in is_seed and is_seed[node] == True:
                continue
            is_seed[node] = seeds[node]

   
    return {
        "network": {
            "nodes": list(tags.keys()),
            "edges": all_edges,
        },
        "node_attributes": {
            "compare_tag": tags,
            "node_types": node_types,
            "is_seed": is_seed,
        },
        "compare": {
            "summary": {
                "nodesA": count_a,
                "nodesB": count_b,
                "sharedNodes": shared,
                "jaccardNodes": jaccard,
                "aInB": a_in_b,
                "bInA": b_in_a,
            },
            "parameters": compare_params(paramsA, paramsB),
        },
    }