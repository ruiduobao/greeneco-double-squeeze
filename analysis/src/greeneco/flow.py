"""Certified matching flow to local alternative sites, and the SFC / IA / CL
decomposition.

Model
-----
A set of conflict facilities (sources) with integer demand ``d_i`` (hectares)
is matched to distinct compliant alternative cells within a radius ``r``. The
largest simultaneously matchable share of the demand is the **system optimal
avoidance rate** ``SFC(r)``; it is a certified maximum matched quantity and
not a relocation plan or an obligation.:

.. math::

    \\mathrm{SFC}(r) = \\frac{\\max \\text{flow}}{D},
    \\qquad D = \\sum_i d_i

The flow network is bipartite: source super-node -> facility (capacity ``d_i``)
-> sink cell (capacity 1) -> sink super-node. Among maximum flows the one with
the smallest total distance is selected (OR-Tools min-cost max-flow,
with the distance in metres as the integer cost), so that the reported
distances are the optimal ones for the reported matched quantity.

Decomposition
-------------
The pipeline splits the locked demand into a physical part and a competitive
part:

.. math::

    1 - \\mathrm{SFC}(r) = (1 - \\mathrm{IA}(r)) + \\mathrm{CL}(r)

where ``IA(r)`` is the *independent* availability: the sum over facilities of
``min(d_i, number of candidate cells within r)``, i.e. what each facility
could reach if it did not compete with anybody. ``CL(r) = IA(r) - SFC(r)`` is
the pure spatial crowding loss. The identity is exact and is asserted by the
test suite and by the validation scripts of the project.

Certification
-------------
Candidate lists are truncated for memory. The truncation is made harmless by a
certificate: after the solve, the set ``R`` of nodes reachable from the source
node in the residual graph defines a minimum cut. If every source in ``R`` has
its *complete* list of valid sinks within the radius, all edges removed by the
truncation start at sources outside ``R`` and cannot cross the cut, so the flow
value is maximum in the full graph. Sources in ``R`` with truncated lists are
expanded and the problem is solved again until the certificate holds.

The *value* of the flow is certified. The *total distance* is minimal given the
final candidate lists; it is not claimed to be the minimum over the full graph.
"""

from __future__ import annotations

import numpy as np

from . import parameters as P

__all__ = [
    "decomposition",
    "independent_availability",
    "solve_radius",
    "solve_all",
    "MatchResult",
]


def decomposition(demand, flow, ia_units):
    """Return the SFC / IA / CL triple and the residual of the identity.

    Parameters
    ----------
    demand : ndarray of int
        Demand of every facility.
    flow : int
        Relocated units (the maximum flow).
    ia_units : int
        Independently reachable units.
    """
    total = int(np.sum(demand))
    if total <= 0:
        return dict(total_demand=0, flow=int(flow), sfc=float("nan"), ia=float("nan"),
                    cl=float("nan"), physical_shortage=float("nan"),
                    crowding_loss=float("nan"), decomposition_residual=float("nan"))
    sfc = float(flow) / total
    ia = float(ia_units) / total
    cl = ia - sfc
    gap = 1.0 - sfc
    shortage = 1.0 - ia
    return dict(
        total_demand=total,
        flow=int(flow),
        sfc=sfc,
        ia=ia,
        cl=cl,
        physical_shortage=shortage,
        crowding_loss=cl,
        gap_1_minus_sfc=gap,
        decomposition_residual=abs(gap - (shortage + cl)),
    )


def independent_availability(demand, candidate_distances, radius_km):
    """Independently reachable units per facility and in total.

    ``candidate_distances[i]`` holds the distances from facility ``i`` to its
    candidate sinks (already restricted to the technology and the compliance
    rule). Only candidates within ``radius_km`` count.
    """
    demand = np.asarray(demand, dtype=np.int64)
    per_facility = np.zeros(demand.size, np.int64)
    for i, d in enumerate(candidate_distances):
        if d is None:
            continue
        within = int(np.sum(np.asarray(d) <= radius_km + 1e-9))
        per_facility[i] = min(int(demand[i]), within)
    return per_facility, int(per_facility.sum())


class MatchResult(dict):
    """Result of a multi-radius match (a plain dict with attribute access)."""

    __getattr__ = dict.get


def solve_radius(demand, candidate_sink, candidate_dist, radius_km):
    """Solve one radius with a certified min-cost max-flow.

    Parameters
    ----------
    demand : ndarray of int
        Demand per facility.
    candidate_sink : list of ndarray
        Global sink identifiers of each facility's candidates.
    candidate_dist : list of ndarray
        Distance in km to each of those candidates.
    radius_km : float
        Search radius.

    Returns
    -------
    dict with the keys ``flow`` (per facility units), ``assignment``
    ``(facility_index, sink_id, distance_km)``, ``in_residual_reachable``
    (bool mask over facilities) and ``total_flow``.
    """
    from ortools.graph.python import min_cost_flow

    demand = np.asarray(demand, dtype=np.int64)
    n = demand.size
    srcs, sinks, dists = [], [], []
    for i in range(n):
        m = np.asarray(candidate_dist[i]) <= radius_km + 1e-9
        if m.any():
            srcs.append(np.full(int(m.sum()), i, np.int64))
            sinks.append(np.asarray(candidate_sink[i])[m])
            dists.append(np.asarray(candidate_dist[i])[m])
    if not srcs:
        return MatchResult(flow=np.zeros(n, np.int64), assignment=(np.empty(0, np.int64),
                           np.empty(0, np.int64), np.empty(0)), in_residual_reachable=np.ones(n, bool),
                           total_flow=0)

    s_ix = np.concatenate(srcs)
    k_ix = np.concatenate(sinks)
    d_km = np.concatenate(dists)
    unique_sinks, sink_loc = np.unique(k_ix, return_inverse=True)
    m = unique_sinks.size
    S, T = 0, n + m + 1
    tail = np.concatenate([np.zeros(n, np.int64), 1 + s_ix, 1 + n + np.arange(m)])
    head = np.concatenate([1 + np.arange(n), 1 + n + sink_loc, np.full(m, T, np.int64)])
    cap = np.concatenate([demand, np.ones(s_ix.size + m, np.int64)])
    # Cost in integer metres keeps the solver exact; the minimum-cost flow among
    # maximum flows is then the minimum total distance in km.
    cost = np.concatenate([np.zeros(n, np.int64), np.rint(d_km * 1000).astype(np.int64),
                           np.zeros(m, np.int64)])

    smcf = min_cost_flow.SimpleMinCostFlow()
    arcs = smcf.add_arcs_with_capacity_and_unit_cost(tail, head, cap, cost)
    total = int(cap[:n].sum())
    smcf.set_node_supply(S, total)
    smcf.set_node_supply(T, -total)
    status = smcf.solve_max_flow_with_min_cost()
    if status != smcf.OPTIMAL:
        raise RuntimeError(f"min-cost max-flow did not reach an optimal solution: {status}")

    flows = smcf.flows(arcs)
    flow_src = flows[:n]
    edge_flow = flows[n:n + s_ix.size]
    used = edge_flow > 0

    # Residual graph: forward arcs with spare capacity and reverse arcs carrying flow.
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import breadth_first_order

    res_tail = np.concatenate([tail[flows < cap], head[flows > 0]])
    res_head = np.concatenate([head[flows < cap], tail[flows > 0]])
    graph = csr_matrix((np.ones(res_tail.size, np.int8), (res_tail, res_head)),
                       shape=(T + 1, T + 1))
    reach = breadth_first_order(graph, S, directed=True, return_predecessors=False)
    in_residual = np.zeros(T + 1, bool)
    in_residual[reach] = True
    if in_residual[T]:
        raise RuntimeError("augmenting path left in the residual graph: flow is not maximum")

    return MatchResult(
        flow=flow_src.astype(np.int64),
        assignment=(s_ix[used], unique_sinks[sink_loc[used]], d_km[used]),
        in_residual_reachable=in_residual[1:n + 1],
        total_flow=int(flow_src.sum()),
    )


def solve_all(demand, candidate_sink, candidate_dist, radii_km, need0=None,
              complete=None, fetch=None, log=None, max_rounds=12):
    """Solve several radii, expanding truncated candidate lists until certified.

    Parameters
    ----------
    demand : ndarray of int
        Demand per facility.
    candidate_sink, candidate_dist : list of ndarray
        Candidate sinks and distances per facility. The lists are updated in
        place when a source has to be expanded.
    radii_km : iterable of float
        Radii to solve.
    need0 : ndarray of int, optional
        Initial number of candidates requested per facility. It is the starting
        point of the geometric expansion ``need = 4 * need + 64``.
    complete : ndarray of bool, optional
        ``complete[i]`` is True when the candidate list of facility ``i`` holds
        *every* valid sink within the search radius.
    fetch : callable, optional
        ``fetch(ids, need)`` must enlarge the candidate lists of the given
        facilities. It is required whenever a certificate cannot be reached
        with the current lists.
    log : callable, optional
        Progress callback.
    max_rounds : int
        Maximum number of expansion rounds per radius.

    Returns
    -------
    dict ``{radius: MatchResult}``.
    """
    complete = np.ones(len(demand), bool) if complete is None else np.asarray(complete, bool)
    need = np.asarray(demand, dtype=np.int64) + P.GREEDY_K_FLOOR if need0 is None \
        else np.asarray(need0, dtype=np.int64).copy()
    results = {}
    for r in sorted(radii_km):
        rounds = 0
        expanded = 0
        while True:
            rounds += 1
            result = solve_radius(demand, candidate_sink, candidate_dist, r)
            # A source is complete for this radius when its whole list lies within the
            # search radius, or when the list already reaches beyond it.
            beyond = np.array([bool(np.size(d)) and float(np.max(d)) > r + P.TIE_MARGIN_KM
                               for d in candidate_dist])
            cert = complete | beyond
            bad = np.flatnonzero(result.in_residual_reachable & ~cert)
            if bad.size == 0:
                break
            if rounds >= max_rounds:
                raise RuntimeError(
                    f"certificate not reached at r={r} km after {rounds} rounds "
                    f"({bad.size} sources still truncated)")
            if fetch is None:
                raise RuntimeError(
                    f"certificate not reached at r={r} km and no candidate expansion "
                    f"callback was supplied ({bad.size} sources still truncated)")
            expanded += int(bad.size)
            need[bad] = need[bad] * 4 + 64
            if log:
                log(f"r={r} km: round {rounds}, {bad.size} truncated sources reachable in the "
                    f"residual graph; expanding their candidate lists")
            fetch(bad, need[bad])
        result.rounds = rounds
        result.expanded = expanded
        results[r] = result
    return results
