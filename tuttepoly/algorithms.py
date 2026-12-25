"""Independent algorithms for the Tutte polynomial."""
from __future__ import annotations
from typing import Any
from itertools import combinations
from tuttepoly.graph import Multigraph, canonical_key
from tuttepoly.poly import poly_add, poly_monomial, poly_mul, poly_one
PARALLEL_EDGE_THRESHOLD = 10

def deletion_contraction(graph: Multigraph, edge_selector: Any=None, cache: Any=None, workers: int=1) -> dict[tuple[int, int], int]:
    """Compute the Tutte polynomial by deletion-contraction with memoization.

    The recursion factors loops and bridges, multiplies over connected
    components and blocks, reduces parallel classes after a contraction, and
    caches intermediate results under an isomorphism-invariant canonical key.

    Parameters
    ----------
    graph : Multigraph
        Input graph.
    edge_selector : str or callable, optional
        Edge-selection heuristic. ``None`` keeps the original deterministic
        choice. Other accepted values are ``"auto"``, ``"minsdeg"``,
        ``"mindeg"``, ``"maxdeg"``, ``"vorder"``, and a callable.
    cache : dict or TutteCache, optional
        Reusable cache. A plain dictionary is accepted. ``None`` uses a
        cache private to this call.
    workers : int, default 1
        ``1`` uses the single-process recursion. A larger value uses a
        process pool for independent components, and for the two branches of
        a deletion-contraction step when the graph has at least
        ``PARALLEL_EDGE_THRESHOLD`` edges. A callable edge selector that
        cannot be sent to a worker runs on the single-process path.
    """
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    if workers == 1:
        store = _cache_store(cache)
        return _deletion(graph, store, edge_selector)
    if callable(edge_selector) and (not _selector_is_shareable(edge_selector)):
        store = _cache_store(cache)
        return _deletion(graph, store, edge_selector)
    return _deletion_parallel(graph, edge_selector, workers)

def _selector_is_shareable(edge_selector: Any) -> bool:
    import pickle
    try:
        pickle.dumps(edge_selector)
    except Exception:
        return False
    return True

def _component_table(payload: Any) -> Any:
    graph, edge_selector = payload
    return deletion_contraction(graph, edge_selector=edge_selector, workers=1)

def _deletion_parallel(graph: Multigraph, edge_selector: Any, workers: int) -> dict[tuple[int, int], int]:
    from concurrent.futures import ProcessPoolExecutor
    from tuttepoly.poly import poly_mul, poly_one
    graph = graph.without_isolates()
    components = [graph.induced(component) for component in graph.connected_components() if graph.induced(component).size() > 0]
    if len(components) > 1:
        result = poly_one()
        with ProcessPoolExecutor(max_workers=workers) as pool:
            tables = list(pool.map(_component_table, [(component, edge_selector) for component in components]))
        for table in tables:
            result = poly_mul(result, table)
        return result
    if graph.size() >= PARALLEL_EDGE_THRESHOLD:
        return _split_parallel(graph, edge_selector, workers)
    return deletion_contraction(graph, edge_selector=edge_selector, workers=1)

def _split_parallel(graph: Multigraph, edge_selector: Any, workers: int) -> dict[tuple[int, int], int]:
    """Split one ordinary edge across processes, then finish sequentially."""
    from concurrent.futures import ProcessPoolExecutor
    from tuttepoly.poly import poly_add, poly_monomial, poly_mul
    loopless, loops = graph.delete_loops()
    if loops:
        return poly_mul(poly_monomial(y_power=loops), _deletion_parallel(loopless, edge_selector, workers))
    blocks = graph.blocks()
    if len(blocks) > 1:
        result = {(0, 0): 1}
        for block in blocks:
            result = poly_mul(result, _deletion_parallel(block, edge_selector, workers))
        return result
    bridges = graph.bridges()
    if bridges:
        contracted = graph
        for u, v in bridges:
            if contracted.multiplicity(u, v) == 1 and contracted.is_bridge(u, v):
                contracted = contracted.contract_edge(u, v)
        return poly_mul(poly_monomial(x_power=len(bridges)), _deletion_parallel(contracted, edge_selector, workers))
    edge = _choose_edge(graph, edge_selector)
    if edge is None:
        return deletion_contraction(graph, edge_selector=edge_selector, workers=1)
    u, v = edge
    deleted = graph.delete_edge_once(u, v)
    contracted = graph.contract_edge(u, v)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        left = pool.submit(_component_table, (deleted, edge_selector))
        right = pool.submit(_component_table, (contracted, edge_selector))
        return poly_add(left.result(), right.result())

def _cache_store(cache: Any) -> Any:
    if cache is None:
        return {}
    if hasattr(cache, 'store'):
        return cache
    return cache

def _cache_get(cache: Any, key: Any) -> Any:
    if hasattr(cache, 'lookup'):
        return cache.lookup(key)
    return cache.get(key)

def _cache_put(cache: Any, key: Any, value: Any) -> None:
    if hasattr(cache, 'store_value'):
        cache.store_value(key, value)
    else:
        cache[key] = value

def _deletion(graph: Multigraph, cache: Any, edge_selector: Any=None) -> dict[tuple[int, int], int]:
    graph = graph.without_isolates()
    if graph.size() == 0:
        return poly_one()
    key = canonical_key(graph)
    cached = _cache_get(cache, key)
    if cached is not None:
        return dict(cached)
    loopless, loops = graph.delete_loops()
    if loops:
        result = poly_mul(poly_monomial(y_power=loops), _deletion(loopless, cache, edge_selector))
        _cache_put(cache, key, result)
        return result
    components = graph.connected_components()
    nontrivial = [component for component in components if graph.induced(component).size() > 0]
    if len(nontrivial) > 1:
        result = poly_one()
        for component in nontrivial:
            result = poly_mul(result, _deletion(graph.induced(component), cache, edge_selector))
        _cache_put(cache, key, result)
        return result
    blocks = graph.blocks()
    if len(blocks) > 1:
        result = poly_one()
        for block in blocks:
            result = poly_mul(result, _deletion(block, cache, edge_selector))
        _cache_put(cache, key, result)
        return result
    bridges = graph.bridges()
    if bridges:
        contracted = graph
        for u, v in bridges:
            if contracted.multiplicity(u, v) == 1 and contracted.is_bridge(u, v):
                contracted = contracted.contract_edge(u, v)
        result = poly_mul(poly_monomial(x_power=len(bridges)), _deletion(contracted, cache, edge_selector))
        _cache_put(cache, key, result)
        return result
    edge = _choose_edge(graph, edge_selector)
    if edge is None:
        result = poly_monomial(x_power=len(graph.bridges()), y_power=graph.loop_count())
        _cache_put(cache, key, result)
        return result
    u, v = edge
    deleted = _deletion(graph.delete_edge_once(u, v), cache, edge_selector)
    contracted = graph.contract_edge(u, v)
    contracted_poly = _deletion(contracted, cache, edge_selector)
    result = poly_add(deleted, contracted_poly)
    _cache_put(cache, key, result)
    return result

def _choose_edge(graph: Multigraph, edge_selector: Any=None) -> tuple[Any, ...] | None:
    """Choose a non-loop edge for deletion-contraction."""
    if edge_selector is None or edge_selector == 'default':
        return _choose_default(graph)
    if callable(edge_selector):
        edge = edge_selector(graph)
        if edge is None:
            return None
        u, v = (edge[0], edge[1])
        if u == v or graph.multiplicity(u, v) < 1:
            raise ValueError('edge selector returned an edge that is not present')
        return (u, v)
    name = edge_selector
    if name == 'auto':
        name = _auto_selector(graph)
    candidates = _ordinary_candidates(graph)
    if not candidates:
        return _choose_default(graph)
    if name == 'minsdeg':
        return min(candidates, key=lambda edge: (min(graph.degree(edge[0]), graph.degree(edge[1])), edge))
    if name == 'mindeg':
        return min(candidates, key=lambda edge: (graph.degree(edge[0]) + graph.degree(edge[1]), edge))
    if name == 'maxdeg':
        return max(candidates, key=lambda edge: (graph.degree(edge[0]) + graph.degree(edge[1]), edge))
    if name == 'vorder':
        return _choose_vorder(graph, candidates)
    raise ValueError(f'unknown edge selector {edge_selector!r}')

def _auto_selector(graph: Multigraph) -> str:
    vertices = [vertex for vertex in graph.vertices if graph.degree(vertex) > 0]
    if not vertices:
        return 'minsdeg'
    average = sum((graph.degree(vertex) for vertex in vertices)) / len(vertices)
    return 'minsdeg' if average < 4 else 'vorder'

def _ordinary_candidates(graph: Multigraph) -> list[tuple[Any, ...]]:
    seen = set()
    candidates = []
    for u, v in graph.edges:
        if u == v:
            continue
        key = (u, v) if _leq(u, v) else (v, u)
        if key in seen:
            continue
        seen.add(key)
        if not graph.is_bridge(u, v):
            candidates.append(key)
    return candidates

def _choose_vorder(graph: Multigraph, candidates: list[tuple[Any, ...]]) -> tuple[Any, ...]:
    order = sorted(graph.vertices, key=lambda vertex: (graph.degree(vertex), str(vertex)))
    rank = {vertex: index for index, vertex in enumerate(order)}
    return min(candidates, key=lambda edge: (min(rank[edge[0]], rank[edge[1]]), max(rank[edge[0]], rank[edge[1]]), edge))

def _choose_default(graph: Multigraph) -> tuple[Any, ...] | None:
    """Choose a non-loop edge, preferring a parallel class of multiplicity > 1."""
    best = None
    best_mult = 1
    seen = set()
    for u, v in graph.edges:
        if u == v:
            continue
        key = (u, v) if _leq(u, v) else (v, u)
        if key in seen:
            continue
        seen.add(key)
        multiplicity = graph.multiplicity(u, v)
        if multiplicity > best_mult:
            best = (u, v)
            best_mult = multiplicity
    if best is not None:
        return best
    ordinary = graph.ordinary_edges()
    if ordinary:
        return ordinary[0]
    for u, v in graph.edges:
        if u != v:
            return (u, v)
    return None

def _leq(u: Any, v: Any) -> bool:
    try:
        return bool(u <= v)
    except TypeError:
        return repr(u) <= repr(v)

def rank_generating(graph: Multigraph) -> dict[tuple[int, int], int]:
    """Compute the Tutte polynomial by the rank-generating subset expansion.

    .. math::

        T_G(x, y) = \\sum_{A \\subseteq E}
        (x-1)^{r(E)-r(A)} (y-1)^{|A|-r(A)}.

    This enumeration is intended for small graphs and for cross-checking.
    """
    edges = list(graph.edges)
    m = len(edges)
    if m > 20:
        raise ValueError('rank-generating expansion is limited to 20 edges')
    rank_e = _rank_of_subset(graph, edges)
    table: dict[tuple[int, int], int] = {}
    for mask in range(1 << m):
        subset = [edges[i] for i in range(m) if mask & 1 << i]
        rank_a = _rank_of_subset(graph, subset)
        table = poly_add(table, _rank_term(rank_e - rank_a, len(subset) - rank_a))
    return table

def _rank_of_subset(graph: Multigraph, edges: list[tuple[Any, ...]]) -> int:
    subgraph = Multigraph(graph.vertices, edges)
    return subgraph.rank()

def _rank_term(corank: int, nullity: int) -> dict[tuple[int, int], int]:
    """Expand ``(x-1)**corank * (y-1)**nullity``."""
    table = poly_one()
    for _ in range(corank):
        table = poly_mul(table, {(1, 0): 1, (0, 0): -1})
    for _ in range(nullity):
        table = poly_mul(table, {(0, 1): 1, (0, 0): -1})
    return table

def activity_expansion(graph: Multigraph, edge_order: list[tuple[Any, ...]] | None=None) -> dict[tuple[int, int], int]:
    """Compute the Tutte polynomial from spanning-tree activities.

    For a connected graph and a linear order on the edges,

    .. math::

        T_G(x, y) = \\sum_T x^{i(T)} y^{e(T)},

    where the sum is over spanning trees. A disconnected graph is handled by
    multiplying the expansions of its components. The result does not depend
    on the chosen order.

    Parameters
    ----------
    graph : Multigraph
        Input graph.
    edge_order : list of pairs, optional
        Linear order of the edges. The default is the insertion order, with
        parallel edges kept as distinct positions.
    """
    graph = graph.without_isolates()
    components = [graph.induced(component) for component in graph.connected_components() if graph.induced(component).size() > 0 or True]
    pieces: list[Multigraph] = []
    for component in graph.connected_components():
        induced = graph.induced(component)
        if induced.size() == 0:
            continue
        pieces.append(induced)
    if not pieces:
        return poly_one()
    result = poly_one()
    for piece in pieces:
        result = poly_mul(result, _activity_connected(piece, edge_order))
    return result

def _activity_connected(graph: Multigraph, edge_order: list[tuple[Any, ...]] | None) -> dict[tuple[int, int], int]:
    edges = list(graph.edges)
    if edge_order is not None:
        edges = _reorder_edges(edges, edge_order)
    n = graph.order()
    rank = n - 1
    if graph.size() < rank:
        raise ValueError('activity expansion requires a connected graph')
    table: dict[tuple[int, int], int] = {}
    indices = range(len(edges))
    for chosen in combinations(indices, rank):
        tree_edges = [edges[i] for i in chosen]
        if not _is_spanning_tree(graph.vertices, tree_edges):
            continue
        internal = 0
        external = 0
        tree_set = set(chosen)
        for position, edge in enumerate(edges):
            if position in tree_set:
                if _internally_active(graph, edges, tree_set, position):
                    internal += 1
            elif _externally_active(graph, edges, tree_set, position):
                external += 1
        table = poly_add(table, poly_monomial(internal, external))
    return table

def _reorder_edges(edges: list[tuple[Any, ...]], edge_order: list[tuple[Any, ...]]) -> list[tuple[Any, ...]]:
    remaining = list(edges)
    ordered = []
    for item in edge_order:
        u, v = (item[0], item[1])
        for index, (a, b) in enumerate(remaining):
            if {a, b} == {u, v} or a == b == u == v:
                ordered.append(remaining.pop(index))
                break
        else:
            raise ValueError(f'edge {item!r} is not present')
    ordered.extend(remaining)
    return ordered

def _is_spanning_tree(vertices: Any, edges: Any) -> bool:
    graph = Multigraph(vertices, edges)
    return graph.size() == max(graph.order() - 1, 0) and graph.component_count() == 1

def _internally_active(graph: Multigraph, edges: Any, tree_set: set[int], position: int) -> bool:
    """A tree edge is internally active if it is the least edge of its fundamental cut."""
    u, v = edges[position]
    rest = [edges[i] for i in tree_set if i != position]
    side = _reachable(graph.vertices, rest, u)
    cut_positions = []
    for index, (a, b) in enumerate(edges):
        if (a in side) != (b in side):
            cut_positions.append(index)
    return bool(cut_positions) and min(cut_positions) == position

def _externally_active(graph: Multigraph, edges: Any, tree_set: set[int], position: int) -> bool:
    """A non-tree edge is externally active if it is the least edge of its fundamental cycle."""
    u, v = edges[position]
    tree_edges = [(i, edges[i]) for i in tree_set]
    path = _tree_path(graph.vertices, tree_edges, u, v)
    if path is None:
        return u == v and min((i for i, edge in enumerate(edges) if edge[0] == edge[1] == u)) == position
    cycle_positions = [position]
    path_edges = set(path)
    for index in tree_set:
        a, b = edges[index]
        key = _edge_id(a, b)
        if key in path_edges:
            cycle_positions.append(index)
    return min(cycle_positions) == position

def _reachable(vertices: Any, edges: Any, start: Any) -> Any:
    graph = Multigraph(vertices, edges)
    adj = graph.adjacency()
    seen = {start}
    stack = [start]
    while stack:
        vertex = stack.pop()
        for neighbour in adj.get(vertex, []):
            if neighbour not in seen:
                seen.add(neighbour)
                stack.append(neighbour)
    return seen

def _tree_path(vertices: Any, tree_edges: Any, start: Any, goal: Any) -> Any:
    if start == goal:
        return []
    adj: dict[Any, Any] = {vertex: [] for vertex in vertices}
    for _index, (u, v) in tree_edges:
        adj[u].append(v)
        if u != v:
            adj[v].append(u)
    parent = {start: None}
    parent_edge = {}
    stack = [start]
    while stack:
        vertex = stack.pop()
        if vertex == goal:
            break
        for neighbour in adj[vertex]:
            if neighbour not in parent:
                parent[neighbour] = vertex
                parent_edge[neighbour] = _edge_id(vertex, neighbour)
                stack.append(neighbour)
    if goal not in parent:
        return None
    path = []
    current = goal
    while parent[current] is not None:
        path.append(parent_edge[current])
        current = parent[current]
    return path

def _edge_id(u: Any, v: Any) -> Any:
    return (u, v) if _leq(u, v) else (v, u)

def evaluate_deletion(graph: Multigraph, x_value: Any, y_value: Any, edge_selector: Any=None) -> Any:
    """Evaluate the Tutte polynomial at one point by deletion-contraction.

    The recursion evaluates the two branches and does not build the
    coefficient table.
    """
    import sympy as sp
    x_value = sp.sympify(x_value)
    y_value = sp.sympify(y_value)
    return sp.simplify(_evaluate(graph, x_value, y_value, edge_selector, {}))

def _evaluate(graph: Any, x_value: Any, y_value: Any, edge_selector: Any, cache: Any) -> Any:
    import sympy as sp
    graph = graph.without_isolates()
    if graph.size() == 0:
        return sp.Integer(1)
    key = (canonical_key(graph), str(x_value), str(y_value))
    if key in cache:
        return cache[key]
    loopless, loops = graph.delete_loops()
    if loops:
        result = y_value ** loops * _evaluate(loopless, x_value, y_value, edge_selector, cache)
        cache[key] = result
        return result
    components = [component for component in graph.connected_components() if graph.induced(component).size() > 0]
    if len(components) > 1:
        result = sp.Integer(1)
        for component in components:
            result *= _evaluate(graph.induced(component), x_value, y_value, edge_selector, cache)
        cache[key] = result
        return result
    blocks = graph.blocks()
    if len(blocks) > 1:
        result = sp.Integer(1)
        for block in blocks:
            result *= _evaluate(block, x_value, y_value, edge_selector, cache)
        cache[key] = result
        return result
    bridges = graph.bridges()
    if bridges:
        contracted = graph
        for u, v in bridges:
            if contracted.multiplicity(u, v) == 1 and contracted.is_bridge(u, v):
                contracted = contracted.contract_edge(u, v)
        result = x_value ** len(bridges) * _evaluate(contracted, x_value, y_value, edge_selector, cache)
        cache[key] = result
        return result
    edge = _choose_edge(graph, edge_selector)
    if edge is None:
        result = x_value ** len(graph.bridges()) * y_value ** graph.loop_count()
        cache[key] = result
        return result
    u, v = edge
    deleted = _evaluate(graph.delete_edge_once(u, v), x_value, y_value, edge_selector, cache)
    contracted = _evaluate(graph.contract_edge(u, v), x_value, y_value, edge_selector, cache)
    result = deleted + contracted
    cache[key] = result
    return result
