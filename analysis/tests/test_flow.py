"""The certified relocation flow and the SFC / IA / CL decomposition."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from greeneco import flow, parameters as P


def brute_force_max_flow(demand, candidates):
    """Ground truth by exhaustive enumeration (small instances only)."""
    best = 0
    options = []
    for i, cand in enumerate(candidates):
        n = min(int(demand[i]), len(cand))
        choices = []
        for size in range(n + 1):
            choices.extend(itertools.combinations(range(len(cand)), size))
        options.append(choices)
    for combo in itertools.product(*options):
        used, total, ok = set(), 0, True
        for i, picks in enumerate(combo):
            for pick in picks:
                cell = int(candidates[i][pick])
                if cell in used:
                    ok = False
                    break
                used.add(cell)
            if not ok:
                break
            total += len(picks)
        if ok:
            best = max(best, total)
    return best


def test_contested_instance_matches_brute_force():
    demand = np.array([2, 2, 1], dtype=np.int64)
    candidates = [np.array([1, 2]), np.array([2, 3]), np.array([4])]
    distances = [np.array([1.0, 2.0]), np.array([2.0, 3.0]), np.array([4.0])]
    result = flow.solve_radius(demand, candidates, distances, 10.0)
    assert int(result.flow.sum()) == brute_force_max_flow(demand, candidates) == 4


def test_decomposition_identity_on_a_contested_instance():
    demand = np.array([2, 2, 1], dtype=np.int64)
    candidates = [np.array([1, 2]), np.array([2, 3]), np.array([4])]
    distances = [np.array([1.0, 2.0]), np.array([2.0, 3.0]), np.array([4.0])]
    result = flow.solve_radius(demand, candidates, distances, 10.0)
    _, ia_units = flow.independent_availability(demand, distances, 10.0)
    dec = flow.decomposition(demand, int(result.flow.sum()), ia_units)
    assert dec["sfc"] == pytest.approx(0.8)
    assert dec["ia"] == pytest.approx(1.0)
    assert dec["cl"] == pytest.approx(0.2)
    assert dec["decomposition_residual"] < 1e-12


def test_no_candidates_gives_zero_flow():
    demand = np.array([3], dtype=np.int64)
    result = flow.solve_radius(demand, [np.empty(0, np.int64)], [np.empty(0)], 50.0)
    assert int(result.flow.sum()) == 0


def test_radius_restricts_the_candidates():
    demand = np.array([1], dtype=np.int64)
    candidates = [np.array([1, 2])]
    distances = [np.array([10.0, 40.0])]
    near = flow.solve_radius(demand, candidates, distances, 20.0)
    far = flow.solve_radius(demand, candidates, distances, 50.0)
    assert int(near.flow.sum()) == 1
    assert int(far.flow.sum()) == 1
    # the assignment uses the nearest cell
    assert float(far.assignment[2][0]) == pytest.approx(10.0)


def test_min_cost_objective_prefers_the_closer_assignment():
    demand = np.array([1], dtype=np.int64)
    candidates = [np.array([1, 2])]
    distances = [np.array([1.0, 40.0])]
    result = flow.solve_radius(demand, candidates, distances, 50.0)
    assert int(result.assignment[0].size) == 1
    assert float(result.assignment[2][0]) == pytest.approx(1.0)


def test_independent_availability_is_capped_by_the_demand():
    demand = np.array([5, 1], dtype=np.int64)
    distances = [np.array([1.0, 2.0]), np.array([1.0])]
    per_facility, total = flow.independent_availability(demand, distances, 50.0)
    assert per_facility.tolist() == [2, 1]
    assert total == 3


def test_solve_all_reports_certified_rounds():
    demand = np.array([1, 1], dtype=np.int64)
    candidates = [np.array([1]), np.array([2])]
    distances = [np.array([1.0]), np.array([1.0])]
    results = flow.solve_all(demand, candidates, distances, [1.0, 50.0],
                             complete=np.array([True, True]))
    assert set(results) == {1.0, 50.0}
    for value in results.values():
        assert value.rounds == 1
        assert value.expanded == 0
        assert int(value.flow.sum()) == 2


def test_solve_all_refuses_to_guess_when_the_certificate_is_missing():
    # three units of demand but only two candidate cells: the source stays
    # reachable in the residual graph and its candidate list is incomplete, so
    # the flow value cannot be certified without an expansion callback.
    demand = np.array([3], dtype=np.int64)
    candidates = [np.array([1, 2])]
    distances = [np.array([1.0, 2.0])]
    with pytest.raises(RuntimeError, match="certificate"):
        flow.solve_all(demand, candidates, distances, [50.0],
                       complete=np.array([False]), fetch=None)


def test_solve_all_expands_the_candidates_when_a_callback_is_given():
    demand = np.array([3], dtype=np.int64)
    candidates = [np.array([1])]
    distances = [np.array([1.0])]

    def fetch(ids, need):
        for i in ids:
            candidates[i] = np.array([1, 2, 3])
            distances[i] = np.array([1.0, 2.0, 3.0])

    results = flow.solve_all(demand, candidates, distances, [50.0],
                             complete=np.array([False]), fetch=fetch)
    assert int(results[50.0].flow.sum()) == 3
    assert results[50.0].rounds == 2


def test_energy_keep_and_radius_constants_are_frozen():
    assert P.ENERGY_KEEP == 0.80
    assert P.RADII_KM == (1, 5, 10, 20, 50, 100)
    assert P.GREEDY_K_FLOOR == 30
    assert P.TIE_MARGIN_KM == 2e-6
