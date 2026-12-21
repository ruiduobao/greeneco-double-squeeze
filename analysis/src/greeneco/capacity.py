"""Compressed candidate-pattern max-flow with two sink-capacity models.

The December 2026 restructuring experiment "area capacity" asks whether the
relocation rate changes when the capacity of a sink cell is expressed as its
true WGS84 area instead of one unit per cell. To answer that without
re-deriving the candidate graphs, the candidate membership matrix is compressed:
cells that can be used by exactly the same set of facilities share one sink
node.

Two models are compared on identical sources, identical candidate edges and
identical demand:

``baseline``
    source demand in integer hectares, sink capacity in cells;
``area``
    source demand in square metres (hectares x 10000), sink capacity in the
    summed true WGS84 area of the cells of the pattern.

Reported quantities (``D`` is the total demand in the model unit):

``SFC`` = maximum flow / D
``IA``  = sum over sources of min(demand, capacity reachable from that source)
``CL``  = IA / D - SFC
identity: ``1 - SFC = (1 - IA / D) + CL``

The solve is done with OR-Tools ``SimpleMaxFlow`` and cross-checked with an
independent layered Dinic implementation on small graphs, and the minimum cut
is compared with the optimal flow.
"""

from __future__ import annotations

from collections import deque

import numpy as np

__all__ = [
    "pack_patterns",
    "unpack_patterns",
    "build_network",
    "dinic_max_flow",
    "solve",
    "metrics",
]


def pack_patterns(membership):
    """Compress a facility x cell membership matrix into distinct patterns.

    Parameters
    ----------
    membership : ndarray of bool
        Shape ``(n_facilities, n_cells)``.

    Returns
    -------
    (pattern, inverse, cell_count)
        ``pattern`` is the packed bit matrix of shape
        ``(n_patterns, ceil(n_facilities/8))`` (``numpy.packbits`` with
        ``bitorder='little'``), ``inverse`` maps every cell to its pattern row
        and ``cell_count`` counts the cells of each pattern.
    """
    membership = np.asarray(membership, bool)
    n_facilities = membership.shape[0]
    reachable = np.flatnonzero(membership.any(axis=0))
    if reachable.size == 0:
        empty = np.zeros(0, np.int64)
        return (np.zeros((0, (n_facilities + 7) // 8), np.uint8), empty, empty.copy())
    members = np.ascontiguousarray(membership[:, reachable].T)
    packed = np.packbits(members, axis=1, bitorder="little")
    pattern, inverse, counts = np.unique(packed, axis=0, return_inverse=True,
                                         return_counts=True)
    inverse = inverse.reshape(-1)
    rebuilt = np.unpackbits(pattern, axis=1, count=n_facilities,
                            bitorder="little").astype(bool)
    if not np.array_equal(rebuilt[inverse], members):
        raise AssertionError("pattern compression lost a membership")
    return pattern, inverse, counts.astype(np.int64)


def unpack_patterns(pattern, n_facilities):
    """Expand a packed pattern matrix into the boolean membership matrix.

    The result has shape ``(n_patterns, n_facilities)``, which is the
    orientation expected by :func:`build_network`.
    """
    pattern = np.asarray(pattern, np.uint8)
    return np.unpackbits(pattern, axis=1, count=n_facilities,
                         bitorder="little").astype(bool)


def build_network(demand, sink_capacity, membership):
    """Arc arrays of the compressed bipartite network.

    ``membership`` has shape ``(n_patterns, n_facilities)``.
    """
    n_sources = int(np.asarray(demand).size)
    n_patterns = int(np.asarray(sink_capacity).size)
    source = 0
    sink = 1 + n_sources + n_patterns
    source_nodes = 1 + np.arange(n_sources, dtype=np.int32)
    pattern_nodes = 1 + n_sources + np.arange(n_patterns, dtype=np.int32)
    pattern_idx, source_idx = np.nonzero(np.asarray(membership, bool))
    tails = np.concatenate([np.zeros(n_sources, dtype=np.int32),
                            source_nodes[source_idx],
                            pattern_nodes])
    heads = np.concatenate([source_nodes,
                            pattern_nodes[pattern_idx],
                            np.full(n_patterns, sink, dtype=np.int32)])
    caps = np.concatenate([np.asarray(demand, np.int64),
                           np.asarray(demand, np.int64)[source_idx],
                           np.asarray(sink_capacity, np.int64)])
    return dict(source=source, sink=sink, n_nodes=sink + 1, n_sources=n_sources,
                n_patterns=n_patterns, pattern_idx=pattern_idx.astype(np.int64),
                source_idx=source_idx.astype(np.int64),
                tails=tails, heads=heads, caps=caps)


def dinic_max_flow(n_nodes, tails, heads, caps, source, sink):
    """Independent layered max-flow implementation, used as a cross-check."""
    m = int(tails.size)
    edge_to = np.empty(2 * m, np.int64)
    edge_cap = np.empty(2 * m, np.int64)
    adjacency = [[] for _ in range(n_nodes)]
    for i in range(m):
        u, v, c = int(tails[i]), int(heads[i]), int(caps[i])
        e = 2 * i
        edge_to[e], edge_cap[e] = v, c
        adjacency[u].append(e)
        edge_to[e + 1], edge_cap[e + 1] = u, 0
        adjacency[v].append(e + 1)
    original = edge_cap.copy()
    level = [-1] * n_nodes
    iterator = [0] * n_nodes

    def bfs():
        for i in range(n_nodes):
            level[i] = -1
        level[source] = 0
        queue = deque([source])
        while queue:
            u = queue.popleft()
            for e in adjacency[u]:
                if edge_cap[e] > 0 and level[edge_to[e]] < 0:
                    level[edge_to[e]] = level[u] + 1
                    queue.append(edge_to[e])
        return level[sink] >= 0

    def dfs(u, pushed):
        if u == sink:
            return pushed
        while iterator[u] < len(adjacency[u]):
            e = adjacency[u][iterator[u]]
            v = int(edge_to[e])
            if edge_cap[e] > 0 and level[v] == level[u] + 1:
                got = dfs(v, min(pushed, int(edge_cap[e])))
                if got:
                    edge_cap[e] -= got
                    edge_cap[e ^ 1] += got
                    return got
            iterator[u] += 1
        return 0

    total = 0
    infinity = int(np.sum(caps)) + 1
    while bfs():
        for i in range(n_nodes):
            iterator[i] = 0
        while True:
            pushed = dfs(source, infinity)
            if not pushed:
                break
            total += pushed
    arc_flows = np.array([original[2 * i] - edge_cap[2 * i] for i in range(m)], np.int64)
    inflow = np.bincount(heads, weights=arc_flows.astype(np.float64), minlength=n_nodes)
    outflow = np.bincount(tails, weights=arc_flows.astype(np.float64), minlength=n_nodes)
    imbalance = np.abs((outflow - inflow)[1:n_nodes - 1])
    return dict(flow=int(total), arc_flows=arc_flows,
                conservation_max_abs=float(imbalance.max()) if imbalance.size else 0.0)


def solve(network, run_dinic=True):
    """Solve the compressed network and verify the result."""
    from ortools.graph.python import max_flow as ortools_max_flow

    graph = ortools_max_flow.SimpleMaxFlow()
    graph.add_arcs_with_capacity(network["tails"], network["heads"], network["caps"])
    status = graph.solve(network["source"], network["sink"])
    if status != graph.OPTIMAL:
        raise RuntimeError(f"max flow did not reach an optimal solution: {status}")
    flow = int(graph.optimal_flow())

    cut_nodes = np.asarray(graph.get_source_side_min_cut(), np.int64)
    if cut_nodes.size == 0:
        cut_nodes = np.array([network["source"]], np.int64)
    cut = np.zeros(network["n_nodes"], bool)
    cut[cut_nodes] = True
    crossing = cut[network["tails"]] & (~cut[network["heads"]])
    min_cut = int(network["caps"][crossing].sum())

    arc_flows = np.asarray(graph.flows(np.arange(network["tails"].size, dtype=np.int32)), np.int64)
    inflow = np.bincount(network["heads"], weights=arc_flows.astype(np.float64),
                         minlength=network["n_nodes"])
    outflow = np.bincount(network["tails"], weights=arc_flows.astype(np.float64),
                          minlength=network["n_nodes"])
    imbalance = np.abs((outflow - inflow)[1:network["n_nodes"] - 1])

    dinic = None
    if run_dinic:
        dinic = dinic_max_flow(network["n_nodes"], network["tails"], network["heads"],
                               network["caps"], network["source"], network["sink"])
    return dict(flow=flow, min_cut_capacity=min_cut, flow_equals_mincut=bool(flow == min_cut),
                conservation_max_abs=float(imbalance.max()) if imbalance.size else 0.0,
                flow_bounds_ok=bool(np.all(arc_flows >= 0) and np.all(arc_flows <= network["caps"])),
                dinic=dinic,
                ortools_matches_dinic=bool(dinic["flow"] == flow) if dinic else None)


def metrics(demand, sink_capacity, network, solution):
    """SFC, IA, CL and the decomposition residual."""
    total_demand = int(np.sum(demand))
    total_capacity = int(np.sum(sink_capacity))
    flow = int(solution["flow"])
    if network["source_idx"].size:
        reachable = np.bincount(network["source_idx"],
                                weights=sink_capacity[network["pattern_idx"]].astype(np.float64),
                                minlength=int(np.asarray(demand).size))
    else:
        reachable = np.zeros(int(np.asarray(demand).size))
    ia = int(np.rint(np.minimum(np.asarray(demand, np.float64), reachable).sum()))
    if total_demand <= 0:
        return dict(demand_total=0, IA=0, SFC=float("nan"), IA_over_demand=float("nan"),
                    CL=float("nan"), gap_1_minus_SFC=float("nan"),
                    physical_shortage_1_minus_IA=float("nan"),
                    decomposition_residual=float("nan"))
    sfc = flow / total_demand
    ia_fraction = ia / total_demand
    cl = (ia - flow) / total_demand
    gap = (total_demand - flow) / total_demand
    shortage = 1.0 - ia_fraction
    return dict(demand_total=total_demand, sink_capacity_total=total_capacity,
                sink_capacity_over_demand=total_capacity / total_demand,
                max_flow=flow, IA=ia, IA_over_demand=ia_fraction, SFC=sfc, CL=cl,
                gap_1_minus_SFC=gap, physical_shortage_1_minus_IA=shortage,
                decomposition_residual=abs(gap - (shortage + cl)),
                flow_le_IA=bool(flow <= ia), IA_le_demand=bool(ia <= total_demand))
