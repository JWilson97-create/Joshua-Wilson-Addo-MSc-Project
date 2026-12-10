#!/usr/bin/env python
"""
reconstruct_method2_v2.py

Exploratory reconstruction of Abdul's Method 2.

This is NOT Abdul's original Method-2 source code. It is a transparent
reconstruction based on:
    - Abdul's dissertation description of Method 2
    - the existing data_mining.py parser
    - the existing palindrome/stem and relationship logic in fingerprint.py

Main idea
---------
1. Parse stems for each RNA sequence.
2. Build a directed acyclic graph (DAG) using non-exclusive stem relations.
3. Generate multiple informative traversal signatures rather than one single
   longest-path fingerprint.
4. Hash each signature to a stable integer position.
5. Compare RNAs using Jaccard/Tanimoto similarity on the resulting sets.

Outputs
-------
--output:
    Per-sequence summary CSV.

--pairwise:
    Pairwise Jaccard/Tanimoto comparison CSV.

Example
-------
python reconstruct_method2_v2.py 2ndscore_RF00162.out --all \
    --output reconstructed_RF00162.csv \
    --pairwise reconstructed_RF00162_pairwise.csv
"""
import argparse
import hashlib
from collections import deque
from itertools import combinations
from pathlib import Path
import pandas as pd
from data_mining import seq_data, pall_data
from data_mining import pall_data
from fingerprint import palindromes, relation

def build_graph(stems): 
    """This function builds a directed acyclic graph (DAG) from the list of stems based on their relationships."""
    graph = {node: [] for node in range(len(stems))} # To store the graph as an adjacency list
    labels = {}
    for left, right in combinations(graph, 2):
        label = relation(stems[left], stems[right])
        if label != 'X':  # Only add edges for non-exclusive relations
            graph[left].append(right)
            labels[(left, right)] = label
    return graph, labels # the graph and the labels for the edges

def topological_order(graph): """ This function returns a topological order of the nodes in the graph using Kahn's algorithm. """

    indegree = dict.fromkeys(graph, 0)
    for neighbours in graph.values():
    for neighbour in neighbours:
        indegree[neighbour] += 1


    queue = deque([node for node in graph if indegree[node] == 0])
    order = []
    while queue:
        node = queue.popleft()
        order.append(node)
        for neighbour in graph[node]:
            indegree[neighbour] -= 1
            if indegree[neighbour] == 0:
                queue.append(neighbour)
    return order
