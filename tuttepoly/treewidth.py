"""Treewidth decomposition and a bag dynamic program for the Tutte polynomial."""

from __future__ import annotations
from typing import Any

import networkx as nx
import sympy as sp

from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial, X, Y


def treewidth_decomposition(graph: Any) -> Any:
    """Return ``(width, bags, edges)`` for a tree decomposition.

    The decomposition is produced by the minimum fill-in heuristic on the
    underlying simple graph. Loops do not change the decomposition. The width
    is one less than the largest bag size.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    simple = nx.Graph()
    simple.add_nodes_from(internal.vertices)
    for u, v in internal.edges:
        if u != v:
            simple.add_edge(u, v)
    if simple.number_of_nodes() == 0:
        return 0, [frozenset()], []
    if simple.number_of_edges() == 0:
        bags = [frozenset([vertex]) for vertex in simple.nodes()]
        tree_edges = [(bags[index], bags[index + 1]) for index in range(len(bags) - 1)]
        return 0, bags, tree_edges
    width, decomposition = nx.approximation.treewidth_min_fill_in(simple)
    bags = [frozenset(node) for node in decomposition.nodes()]
    tree_edges = [(frozenset(u), frozenset(v)) for u, v in decomposition.edges()]
    return int(width), bags, tree_edges


def tutte_treewidth(graph: Multigraph, max_width: int = 8) -> dict[tuple[int, int], int]:
    """Compute the Tutte polynomial from a tree decomposition.

    Raises
    ------
    ValueError
        If the constructed decomposition is wider than ``max_width``.
    """
    width, bags, edges = treewidth_decomposition(graph)
    if width > max_width:
        raise ValueError(
            f"tree decomposition width {width} exceeds max_width {max_width}"
        )
    loopless, loops = graph.delete_loops()
    expression = _tutte_from_random_cluster(loopless, bags, edges)
    if loops:
        expression = sp.expand(expression * Y**loops)
    return TuttePolynomial(expression).table()


def _tutte_from_random_cluster(graph: Multigraph, bags: Any, decomposition_edges: Any) -> Any:
    if graph.order() == 0:
        return sp.Integer(1)
    q, v = sp.symbols("q v")
    partition = _random_cluster_dp(graph, bags, decomposition_edges, q, v)
    substituted = partition.subs({q: (X - 1) * (Y - 1), v: Y - 1})
    tutte = substituted / ((X - 1) ** graph.component_count() * (Y - 1) ** graph.order())
    return sp.expand(sp.cancel(sp.together(tutte)))


def _random_cluster_dp(graph: Any, bags: Any, decomposition_edges: Any, q: Any, v: Any) -> Any:
    tree = nx.Graph()
    tree.add_nodes_from(bags)
    tree.add_edges_from(decomposition_edges)
    root = bags[0]
    parent = {root: None}
    order = [root]
    for node in order:
        for neighbour in tree.neighbors(node):
            if neighbour not in parent:
                parent[neighbour] = node
                order.append(neighbour)
    children: dict[Any, list[Any]] = {bag: [] for bag in bags}
    depth = {root: 0}
    for bag in order:
        ancestor = parent[bag]
        if ancestor is not None:
            children[ancestor].append(bag)
            depth[bag] = depth[ancestor] + 1

    home: dict[Any, list[Any]] = {bag: [] for bag in bags}
    for index, (u, v_end) in enumerate(graph.edges):
        candidates = [bag for bag in bags if u in bag and v_end in bag]
        if not candidates:
            raise ValueError("tree decomposition does not cover an edge")
        home[max(candidates, key=lambda bag: depth[bag])].append(index)

    tables: dict[Any, Any] = {}
    vertex_sets: dict[Any, Any] = {}
    for bag in reversed(order):
        tables[bag], vertex_sets[bag] = _bag_table(
            graph, bag, children[bag], tables, vertex_sets, home, q, v
        )

    total = 0
    root_vertices = vertex_sets[root]
    for partition, value in tables[root].items():
        total += value * (q ** len(set(partition)))
    return sp.expand(total)


def _bag_table(graph: Any, bag: Any, child_bags: Any, tables: Any, vertex_sets: Any, home: Any, q: Any, v: Any) -> Any:
    bag_vertices = sorted(bag, key=str)
    if not child_bags:
        states = {tuple(range(len(bag_vertices))): sp.Integer(1)}
    else:
        states = None
        present: list[Any] = []
        for child in child_bags:
            child_vertices = vertex_sets[child]
            kept = [vertex for vertex in child_vertices if vertex in bag]
            forgotten = [vertex for vertex in child_vertices if vertex not in bag]
            projected: dict[Any, Any] = {}
            for partition, value in tables[child].items():
                new_partition, factor = _forget_vertices(
                    partition, child_vertices, forgotten, q
                )
                projected[new_partition] = projected.get(new_partition, 0) + value * factor
            if states is None:
                states = projected
                present = kept
            else:
                states, present = _join_tables(states, present, projected, kept)
        states = _introduce_vertices(states, present, bag_vertices)

    edges = list(graph.edges)
    for edge_index in home[bag]:
        u, w = edges[edge_index]
        states = _process_edge(states, bag_vertices, u, w, v)
    return states, bag_vertices


def _forget_vertices(partition: Any, vertices: Any, forgotten: Any, q: Any) -> Any:
    factor = 1
    remaining_vertices = [vertex for vertex in vertices if vertex not in set(forgotten)]
    labels = []
    for vertex in remaining_vertices:
        labels.append(partition[vertices.index(vertex)])
    closed = set()
    for vertex in forgotten:
        label = partition[vertices.index(vertex)]
        still_present = any(
            partition[vertices.index(other)] == label for other in remaining_vertices
        )
        if not still_present:
            closed.add(label)
    factor = q ** len(closed)
    return _normalize(labels), factor


def _join_tables(left: Any, left_vertices: Any, right: Any, right_vertices: Any) -> Any:
    vertices = sorted(set(left_vertices) | set(right_vertices), key=str)
    result: dict[Any, Any] = {}
    for left_partition, left_value in left.items():
        for right_partition, right_value in right.items():
            parent = list(range(len(vertices)))

            def find(index: Any) -> Any:
                while parent[index] != index:
                    parent[index] = parent[parent[index]]
                    index = parent[index]
                return index

            def union(i: Any, j: Any) -> Any:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[rj] = ri

            for source_vertices, partition in (
                (left_vertices, left_partition),
                (right_vertices, right_partition),
            ):
                groups: dict[int, list[int]] = {}
                for vertex, label in zip(source_vertices, partition):
                    groups.setdefault(label, []).append(vertices.index(vertex))
                for members in groups.values():
                    for other in members[1:]:
                        union(members[0], other)
            joined = _normalize([find(index) for index in range(len(vertices))])
            result[joined] = result.get(joined, 0) + left_value * right_value
    return result, vertices


def _introduce_vertices(states: Any, present: Any, bag_vertices: Any) -> Any:
    result: dict[Any, Any] = {}
    for partition, value in states.items():
        labels = []
        next_label = (max(partition) + 1) if partition else 0
        for vertex in bag_vertices:
            if vertex in present:
                labels.append(partition[present.index(vertex)])
            else:
                labels.append(next_label)
                next_label += 1
        key = _normalize(labels)
        result[key] = result.get(key, 0) + value
    if not states and not bag_vertices:
        return {(): sp.Integer(1)}
    if not states:
        return {tuple(range(len(bag_vertices))): sp.Integer(1)}
    return result


def _process_edge(states: Any, bag_vertices: Any, u: Any, v: Any, weight: Any) -> Any:
    result: dict[Any, Any] = {}
    left = bag_vertices.index(u)
    right = bag_vertices.index(v)
    for partition, value in states.items():
        result[partition] = result.get(partition, 0) + value
        labels = list(partition)
        if u == v:
            merged = tuple(labels)
        else:
            old = labels[right]
            new = labels[left]
            labels = [new if label == old else label for label in labels]
            merged = _normalize(labels)
        result[merged] = result.get(merged, 0) + value * weight
    return result


def _normalize(labels: Any) -> Any:
    remap: dict[Any, Any] = {}
    result = []
    for label in labels:
        if label not in remap:
            remap[label] = len(remap)
        result.append(remap[label])
    return tuple(result)
