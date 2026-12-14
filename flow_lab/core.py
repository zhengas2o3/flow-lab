"""Core algorithms for flow-lab.

Everything here is pure Python standard library.

Conventions
-----------
* Node names are strings (other hashable values also work in the API).
* An edge is a tuple ``(u, v, capacity)`` or ``(u, v, capacity, cost)``.
  ``parse_edges`` always returns 4-tuples ``(u, v, capacity, cost)`` with
  ``cost == 0`` when the input line had no cost column.
* Parallel edges: for plain max-flow / min-cut their capacities are summed
  (the returned flow dict is keyed by ``(u, v)`` so it aggregates anyway).
  For min-cost flow parallel edges are kept separate internally, because
  they may carry different per-unit costs; the returned flow dict still
  aggregates by ``(u, v)``.
* Self-loops ``(u, u, ...)`` are ignored by the flow algorithms: they can
  never carry flow from a source to a distinct sink.
* Capacities must be non-negative; costs may be negative in min-cost flow
  as long as there is no negative-cost directed cycle (one is reported
  with ``ValueError``).
"""

from __future__ import annotations

import math
import random
from collections import deque

__all__ = [
    "parse_edges",
    "max_flow",
    "min_cut",
    "bipartite_matching",
    "minimum_vertex_cover",
    "hungarian",
    "min_cost_flow",
    "generate_network",
    "generate_bipartite",
]

_EPS = 1e-9


# --------------------------------------------------------------------------
# Parsing / validation helpers
# --------------------------------------------------------------------------

def _number(token, lineno, what):
    try:
        value = float(token)
    except ValueError:
        raise ValueError(
            "line %d: %s %r is not a number" % (lineno, what, token)
        ) from None
    if not math.isfinite(value):
        raise ValueError("line %d: %s must be finite" % (lineno, what))
    # Keep integers as ints so output stays clean ("23", not "23.0").
    return int(value) if value == int(value) else value


def parse_edges(text):
    """Parse an edge list into ``[(u, v, capacity, cost), ...]``.

    Each non-blank, non-comment line is ``u v capacity`` with an optional
    fourth column ``cost`` (per-unit cost, used by min-cost flow).
    ``#`` starts a comment anywhere on a line. Node names are strings and
    may not contain whitespace. Raises ``ValueError`` mentioning the
    1-based line number on malformed input.
    """
    edges = []
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) not in (3, 4):
            raise ValueError(
                "line %d: expected 'u v capacity [cost]', got %r"
                % (lineno, raw.strip())
            )
        u, v = parts[0], parts[1]
        capacity = _number(parts[2], lineno, "capacity")
        if capacity < 0:
            raise ValueError("line %d: capacity must be non-negative" % lineno)
        cost = _number(parts[3], lineno, "cost") if len(parts) == 4 else 0
        edges.append((u, v, capacity, cost))
    return edges


def _normalise_edges(edges):
    """Validate edges, drop self-loops, return [(u, v, cap, cost), ...]."""
    out = []
    for edge in edges:
        if len(edge) == 3:
            u, v, cap = edge
            cost = 0
        elif len(edge) == 4:
            u, v, cap, cost = edge
        else:
            raise ValueError("edge must have 3 or 4 items: %r" % (edge,))
        if not isinstance(cap, (int, float)) or not math.isfinite(cap):
            raise ValueError("capacity must be a finite number: %r" % (edge,))
        if cap < 0:
            raise ValueError("capacity must be non-negative: %r" % (edge,))
        if u == v:
            continue  # self-loops never contribute to s-t flow
        out.append((u, v, cap, cost))
    return out


def _aggregate(edges):
    """Sum capacities of parallel edges -> {(u, v): capacity}."""
    agg = {}
    for u, v, cap, _cost in edges:
        agg[(u, v)] = agg.get((u, v), 0) + cap
    return agg


def _check_source_sink(source, sink):
    if source == sink:
        raise ValueError("source and sink must be different nodes")


# --------------------------------------------------------------------------
# Max flow: Dinic and Edmonds-Karp over a shared residual-graph builder
# --------------------------------------------------------------------------

class _Residual:
    """Adjacency-list residual graph.

    Each directed edge is a mutable list ``[to, rev_index, capacity]``;
    the reverse edge starts with capacity 0. ``orig`` records, for every
    aggregated original edge, where its forward residual edge lives so the
    final flow can be read off as ``capacity - residual_capacity``.
    """

    def __init__(self, agg):
        self.graph = {}
        self.orig = {}  # (u, v) -> (capacity, forward edge list)
        for (u, v), cap in agg.items():
            self.graph.setdefault(u, [])
            self.graph.setdefault(v, [])
            fwd = [v, None, cap]
            rev = [u, fwd, 0]
            fwd[1] = rev
            self.graph[u].append(fwd)
            self.graph[v].append(rev)
            self.orig[(u, v)] = (cap, fwd)

    def ensure(self, node):
        self.graph.setdefault(node, [])

    def flows(self):
        return {
            key: cap - fwd[2] for key, (cap, fwd) in self.orig.items()
        }


def _dinic(res, source, sink):
    graph = res.graph
    total = 0
    while True:
        # Level graph via BFS.
        level = {source: 0}
        queue = deque([source])
        while queue:
            u = queue.popleft()
            for v, _rev, cap in graph[u]:
                if cap > _EPS and v not in level:
                    level[v] = level[u] + 1
                    queue.append(v)
        if sink not in level:
            return total
        it = {u: 0 for u in graph}

        def dfs(u, pushed):
            if u == sink:
                return pushed
            edges = graph[u]
            while it[u] < len(edges):
                edge = edges[it[u]]
                v, rev, cap = edge
                if cap > _EPS and level.get(v, -1) == level[u] + 1:
                    sent = dfs(v, min(pushed, cap))
                    if sent > _EPS:
                        edge[2] -= sent
                        rev[2] += sent
                        return sent
                it[u] += 1
            return 0

        while True:
            pushed = dfs(source, math.inf)
            if pushed <= _EPS:
                break
            total += pushed


def _edmonds_karp(res, source, sink):
    graph = res.graph
    total = 0
    while True:
        # BFS for a shortest (fewest edges) augmenting path.
        parent = {source: None}  # node -> (prev node, edge list)
        queue = deque([source])
        while queue and sink not in parent:
            u = queue.popleft()
            for edge in graph[u]:
                v, _rev, cap = edge
                if cap > _EPS and v not in parent:
                    parent[v] = (u, edge)
                    queue.append(v)
        if sink not in parent:
            return total
        # Bottleneck along the path.
        bottleneck = math.inf
        node = sink
        while parent[node] is not None:
            prev, edge = parent[node]
            bottleneck = min(bottleneck, edge[2])
            node = prev
        node = sink
        while parent[node] is not None:
            prev, edge = parent[node]
            edge[2] -= bottleneck
            edge[1][2] += bottleneck
            node = prev
        total += bottleneck


_ALGORITHMS = {"dinic": _dinic, "edmonds-karp": _edmonds_karp}


def _clean(value):
    """Return int for integral floats (keeps 23 instead of 23.0)."""
    if isinstance(value, float) and value == int(value):
        return int(value)
    return value


def max_flow(edges, source, sink, algorithm="dinic"):
    """Maximum ``source`` -> ``sink`` flow.

    ``algorithm`` is ``"dinic"`` (default) or ``"edmonds-karp"``; both
    return the same value. Returns ``(value, flows)`` where ``flows``
    maps every (aggregated) original edge ``(u, v)`` to its flow,
    including zero-flow edges. An unreachable sink gives value 0.
    """
    _check_source_sink(source, sink)
    if algorithm not in _ALGORITHMS:
        raise ValueError(
            "unknown algorithm %r (choose 'dinic' or 'edmonds-karp')"
            % (algorithm,)
        )
    agg = _aggregate(_normalise_edges(edges))
    res = _Residual(agg)
    res.ensure(source)
    res.ensure(sink)
    value = _ALGORITHMS[algorithm](res, source, sink)
    flows = {key: _clean(f) for key, f in res.flows().items()}
    return _clean(value), flows


def min_cut(edges, source, sink):
    """Minimum ``source``-``sink`` cut via the max-flow min-cut theorem.

    Runs Dinic, then takes the set of nodes still reachable from
    ``source`` in the residual graph. Returns
    ``(cut_value, reachable_set, cut_edges)`` where ``cut_edges`` is a
    list of ``(u, v, capacity)`` original edges crossing from the
    reachable side to the other side. ``cut_value`` equals the max-flow
    value.
    """
    _check_source_sink(source, sink)
    agg = _aggregate(_normalise_edges(edges))
    res = _Residual(agg)
    res.ensure(source)
    res.ensure(sink)
    _dinic(res, source, sink)

    reachable = {source}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        for v, _rev, cap in res.graph[u]:
            if cap > _EPS and v not in reachable:
                reachable.add(v)
                queue.append(v)

    cut_edges = [
        (u, v, cap)
        for (u, v), cap in sorted(agg.items(), key=lambda kv: str(kv[0]))
        if u in reachable and v not in reachable
    ]
    cut_value = sum(cap for _u, _v, cap in cut_edges)
    return _clean(cut_value), reachable, cut_edges


# --------------------------------------------------------------------------
# Bipartite matching (Hopcroft-Karp) and König vertex cover
# --------------------------------------------------------------------------

def _as_adjacency(left_edges):
    """Accept {left: [right, ...]} or an iterable of (left, right) pairs."""
    if hasattr(left_edges, "items"):
        adjacency = {}
        for left, rights in left_edges.items():
            seen = adjacency.setdefault(left, [])
            for right in rights:
                if right not in seen:
                    seen.append(right)
        return adjacency
    adjacency = {}
    for pair in left_edges:
        if len(pair) != 2:
            raise ValueError("matching edge must be a pair: %r" % (pair,))
        left, right = pair
        seen = adjacency.setdefault(left, [])
        if right not in seen:
            seen.append(right)
    return adjacency


def bipartite_matching(left_edges):
    """Maximum-cardinality bipartite matching (Hopcroft-Karp).

    ``left_edges`` is either a dict ``left -> [right, ...]`` or an
    iterable of ``(left, right)`` pairs. Returns a dict
    ``{left: right}`` for matched left vertices only.
    """
    adjacency = _as_adjacency(left_edges)
    pair_left = {u: None for u in adjacency}
    pair_right = {}
    dist = {}

    def bfs():
        queue = deque()
        for u in adjacency:
            if pair_left[u] is None:
                dist[u] = 0
                queue.append(u)
            else:
                dist[u] = math.inf
        found = False
        while queue:
            u = queue.popleft()
            for v in adjacency[u]:
                mate = pair_right.get(v)
                if mate is None:
                    found = True
                elif dist[mate] == math.inf:
                    dist[mate] = dist[u] + 1
                    queue.append(mate)
        return found

    def dfs(u):
        for v in adjacency[u]:
            mate = pair_right.get(v)
            if mate is None or (
                dist[mate] == dist[u] + 1 and dfs(mate)
            ):
                pair_left[u] = v
                pair_right[v] = u
                return True
        dist[u] = math.inf
        return False

    while bfs():
        for u in adjacency:
            if pair_left[u] is None:
                dfs(u)
    return {u: v for u, v in pair_left.items() if v is not None}


def minimum_vertex_cover(left_edges, matching=None):
    """Minimum vertex cover of a bipartite graph (König's theorem).

    Returns ``(cover_left, cover_right)`` as two sets whose total size
    equals the maximum matching size. Construction: let Z be the set of
    vertices reachable from free left vertices by alternating paths
    (non-matching edges left->right, matching edges right->left); the
    cover is ``(Left \\ Z) u (Right n Z)``.
    """
    adjacency = _as_adjacency(left_edges)
    if matching is None:
        matching = bipartite_matching(adjacency)
    matched_right = {v: u for u, v in matching.items()}

    seen_left = set()
    seen_right = set()
    queue = deque()
    for u in adjacency:
        if u not in matching:
            seen_left.add(u)
            queue.append(("L", u))
    while queue:
        side, node = queue.popleft()
        if side == "L":
            for v in adjacency[node]:
                if matching.get(node) == v:
                    continue  # alternating: leave left via non-matching
                if v not in seen_right:
                    seen_right.add(v)
                    queue.append(("R", v))
        else:
            mate = matched_right.get(node)
            if mate is not None and mate not in seen_left:
                seen_left.add(mate)
                queue.append(("L", mate))

    cover_left = {u for u in adjacency if u not in seen_left}
    cover_right = set(seen_right)
    return cover_left, cover_right


# --------------------------------------------------------------------------
# Hungarian assignment
# --------------------------------------------------------------------------

def hungarian(cost_matrix, maximize=False):
    """Minimum-cost (or, with ``maximize=True``, maximum-profit) assignment.

    ``cost_matrix`` is a non-empty rectangular list of lists of numbers.
    Rectangular matrices are padded to square internally; only real
    assignments are returned, ``min(rows, cols)`` of them. Returns
    ``(total, pairs)`` with ``pairs`` a list of ``(row, col)`` sorted by
    row and ``total`` summed from the original matrix.
    """
    rows = [list(row) for row in cost_matrix]
    if not rows or not rows[0]:
        raise ValueError("cost matrix must be non-empty")
    n_cols = len(rows[0])
    for row in rows:
        if len(row) != n_cols:
            raise ValueError("cost matrix must be rectangular")
        for value in row:
            if not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError("costs must be finite numbers")
    n_rows = len(rows)
    n = max(n_rows, n_cols)

    # Square padded matrix; negate for maximization. Padding with zeros
    # is safe: exactly min(rows, cols) real assignments survive, the
    # dummy row/column assignments contribute 0.
    sign = -1 if maximize else 1
    a = [[0] * (n + 1) for _ in range(n + 1)]  # 1-indexed for the solver
    for i in range(n_rows):
        for j in range(n_cols):
            a[i + 1][j + 1] = sign * rows[i][j]
    # Shift to non-negative (uniform shift does not change the optimum)
    # so the potentials algorithm's invariants hold with negative costs.
    lowest = min(a[i][j] for i in range(1, n + 1) for j in range(1, n + 1))
    if lowest < 0:
        for i in range(1, n + 1):
            for j in range(1, n + 1):
                a[i][j] -= lowest

    # O(n^3) Hungarian algorithm with potentials (rows -> columns).
    u = [0] * (n + 1)
    v = [0] * (n + 1)
    p = [0] * (n + 1)    # p[j] = row matched to column j
    way = [0] * (n + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [math.inf] * (n + 1)
        used = [False] * (n + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = math.inf
            j1 = 0
            for j in range(1, n + 1):
                if used[j]:
                    continue
                cur = a[i0][j] - u[i0] - v[j]
                if cur < minv[j]:
                    minv[j] = cur
                    way[j] = j0
                if minv[j] < delta:
                    delta = minv[j]
                    j1 = j
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1

    pairs = []
    total = 0
    for j in range(1, n + 1):
        i = p[j]
        if 1 <= i <= n_rows and j <= n_cols:
            pairs.append((i - 1, j - 1))
            total += rows[i - 1][j - 1]
    pairs.sort()
    return _clean(total), pairs


# --------------------------------------------------------------------------
# Min-cost flow (successive shortest augmenting paths, Bellman-Ford)
# --------------------------------------------------------------------------

def min_cost_flow(edges, source, sink, demand=None):
    """Send flow from ``source`` to ``sink`` at minimum total cost.

    Edges are ``(u, v, capacity, cost)`` (cost defaults to 0). Parallel
    edges with different costs are kept separate. ``demand`` is the
    amount of flow wanted; ``None`` sends as much as possible (a
    maximum flow of minimum cost). If the demand cannot be met, as much
    as possible is sent. Returns ``(flow_sent, total_cost, flows)``
    with ``flows`` aggregated by ``(u, v)`` over all original edges
    (zero-flow edges included).
    """
    _check_source_sink(source, sink)
    if demand is not None and demand < 0:
        raise ValueError("demand must be non-negative")
    normalised = _normalise_edges(edges)

    # Residual graph keeping parallel edges separate.
    graph = {}

    def add_edge(u, v, cap, cost):
        graph.setdefault(u, [])
        graph.setdefault(v, [])
        fwd = [v, None, cap, cost]
        rev = [u, fwd, 0, -cost]
        fwd[1] = rev
        graph[u].append(fwd)
        graph[v].append(rev)
        return fwd

    originals = []  # (u, v, capacity, forward edge)
    for u, v, cap, cost in normalised:
        originals.append((u, v, cap, add_edge(u, v, cap, cost)))
    graph.setdefault(source, [])
    graph.setdefault(sink, [])

    wanted = math.inf if demand is None else demand
    sent = 0
    total_cost = 0
    nodes = list(graph)

    while sent < wanted - _EPS:
        # Bellman-Ford (handles negative residual costs).
        dist = {node: math.inf for node in nodes}
        parent = {}  # node -> (prev node, edge)
        dist[source] = 0
        for _ in range(len(nodes)):
            updated = False
            for u in nodes:
                if dist[u] == math.inf:
                    continue
                for edge in graph[u]:
                    v, _rev, cap, cost = edge
                    if cap > _EPS and dist[u] + cost < dist[v] - _EPS:
                        dist[v] = dist[u] + cost
                        parent[v] = (u, edge)
                        updated = True
            if not updated:
                break
        else:
            # Still relaxing after |V| rounds: negative cycle.
            for u in nodes:
                if dist[u] == math.inf:
                    continue
                for edge in graph[u]:
                    v, _rev, cap, cost = edge
                    if cap > _EPS and dist[u] + cost < dist[v] - _EPS:
                        raise ValueError(
                            "negative-cost directed cycle detected"
                        )
        if dist[sink] == math.inf:
            break  # cannot send more
        bottleneck = wanted - sent
        node = sink
        while node != source:
            prev, edge = parent[node]
            bottleneck = min(bottleneck, edge[2])
            node = prev
        node = sink
        while node != source:
            prev, edge = parent[node]
            edge[2] -= bottleneck
            edge[1][2] += bottleneck
            node = prev
        sent += bottleneck
        total_cost += bottleneck * dist[sink]

    flows = {}
    for u, v, cap, fwd in originals:
        flows[(u, v)] = flows.get((u, v), 0) + (cap - fwd[2])
    flows = {key: _clean(f) for key, f in flows.items()}
    return _clean(sent), _clean(total_cost), flows


# --------------------------------------------------------------------------
# Random generators (seeded, synthetic data only)
# --------------------------------------------------------------------------

def generate_network(n_nodes=10, edge_prob=0.3, max_capacity=20, seed=None):
    """Generate a random directed network as an edge list.

    Nodes are ``"s"``, ``"v1"`` .. ``"v{n-2}"``, ``"t"`` (``n_nodes``
    in total, at least 2). Edges only go forward in that order, so the
    network is a DAG; each forward pair is present independently with
    probability ``edge_prob`` and gets an integer capacity in
    ``[1, max_capacity]``. Returns ``[(u, v, capacity), ...]``.
    The same ``seed`` always produces the same network.
    """
    if n_nodes < 2:
        raise ValueError("n_nodes must be at least 2")
    if not 0.0 <= edge_prob <= 1.0:
        raise ValueError("edge_prob must be between 0 and 1")
    if max_capacity < 1:
        raise ValueError("max_capacity must be at least 1")
    rng = random.Random(seed)
    nodes = ["s"] + ["v%d" % i for i in range(1, n_nodes - 1)] + ["t"]
    edges = []
    for i, u in enumerate(nodes):
        for v in nodes[i + 1:]:
            if rng.random() < edge_prob:
                edges.append((u, v, rng.randint(1, max_capacity)))
    return edges


def generate_bipartite(n_left=5, n_right=5, edge_prob=0.4, seed=None):
    """Generate a random bipartite graph as ``{left: [right, ...]}``.

    Left nodes are ``"L1"``.., right nodes ``"R1"``..; each pair is
    present independently with probability ``edge_prob``. Every left
    node appears as a key, possibly with an empty list.
    """
    if n_left < 0 or n_right < 0:
        raise ValueError("n_left and n_right must be non-negative")
    if not 0.0 <= edge_prob <= 1.0:
        raise ValueError("edge_prob must be between 0 and 1")
    rng = random.Random(seed)
    adjacency = {}
    for i in range(1, n_left + 1):
        adjacency["L%d" % i] = [
            "R%d" % j
            for j in range(1, n_right + 1)
            if rng.random() < edge_prob
        ]
    return adjacency
