"""The compressed candidate-pattern capacity model."""

from __future__ import annotations

import numpy as np
import pytest

from greeneco import capacity, flow


def _instance():
    demand = np.array([2, 2, 1], dtype=np.int64)
    candidates = [np.array([1, 2]), np.array([2, 3]), np.array([4])]
    distances = [np.array([1.0, 2.0]), np.array([2.0, 3.0]), np.array([4.0])]
    return demand, candidates, distances


def _membership(demand, candidates, n_cells=4):
    fac_by_cell = np.zeros((len(demand), n_cells), bool)
    for i, cand in enumerate(candidates):
        for cell in cand:
            fac_by_cell[i, int(cell) - 1] = True
    return fac_by_cell


def test_pattern_packing_round_trip():
    demand, candidates, _ = _instance()
    fac_by_cell = _membership(demand, candidates)
    pattern, inverse, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(pattern, len(demand))
    assert membership.shape == (pattern.shape[0], len(demand))
    assert int(cell_count.sum()) == fac_by_cell.shape[1]
    # the facility set of every cell is preserved
    for cell in range(fac_by_cell.shape[1]):
        from_pattern = set(np.flatnonzero(membership[inverse[cell]]).tolist())
        from_cells = set(np.flatnonzero(fac_by_cell[:, cell]).tolist())
        assert from_pattern == from_cells


def test_compressed_model_agrees_with_the_cell_level_flow():
    demand, candidates, distances = _instance()
    reference = flow.solve_radius(demand, candidates, distances, 10.0)
    fac_by_cell = _membership(demand, candidates)
    pattern, inverse, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(pattern, len(demand))
    net = capacity.build_network(demand, cell_count, membership)
    solution = capacity.solve(net)
    m = capacity.metrics(demand, cell_count, net, solution)
    assert m["max_flow"] == int(reference.flow.sum())
    assert m["SFC"] == pytest.approx(0.8)
    assert m["decomposition_residual"] < 1e-12


def test_cell_and_area_models_agree_when_a_cell_is_exactly_one_hectare():
    """With 10 000 m^2 cells the two capacity models are the same model."""
    demand, candidates, _ = _instance()
    fac_by_cell = _membership(demand, candidates)
    pattern, inverse, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(pattern, len(demand))
    area_m2 = np.full(4, 10_000, dtype=np.int64)
    pattern_area = np.bincount(inverse, weights=area_m2[:inverse.size],
                               minlength=pattern.shape[0]).astype(np.int64)
    net_cells = capacity.build_network(demand, cell_count, membership)
    net_area = capacity.build_network(demand * 10000, pattern_area, membership)
    mc = capacity.metrics(demand, cell_count, net_cells, capacity.solve(net_cells))
    ma = capacity.metrics(demand * 10000, pattern_area, net_area, capacity.solve(net_area))
    assert ma["SFC"] == pytest.approx(mc["SFC"], abs=1e-12)
    assert ma["CL"] == pytest.approx(mc["CL"], abs=1e-12)
    assert ma["decomposition_residual"] < 1e-12


def test_the_area_model_relaxes_the_sink_constraint():
    """A true WGS84 cell holds more than one hectare, so the area model can
    relocate more demand than the one-cell-per-sink model."""
    demand, candidates, _ = _instance()
    fac_by_cell = _membership(demand, candidates)
    pattern, inverse, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(pattern, len(demand))
    area_m2 = np.full(4, 12_115, dtype=np.int64)      # the WGS84 area at the equator
    pattern_area = np.bincount(inverse, weights=area_m2[:inverse.size],
                               minlength=pattern.shape[0]).astype(np.int64)
    net_cells = capacity.build_network(demand, cell_count, membership)
    net_area = capacity.build_network(demand * 10000, pattern_area, membership)
    mc = capacity.metrics(demand, cell_count, net_cells, capacity.solve(net_cells))
    ma = capacity.metrics(demand * 10000, pattern_area, net_area, capacity.solve(net_area))
    assert ma["SFC"] >= mc["SFC"]
    assert ma["decomposition_residual"] < 1e-12
    assert mc["decomposition_residual"] < 1e-12


def test_dinic_agrees_with_ortools():
    demand, candidates, _ = _instance()
    fac_by_cell = _membership(demand, candidates)
    pattern, _, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(pattern, len(demand))
    net = capacity.build_network(demand, cell_count, membership)
    solution = capacity.solve(net, run_dinic=True)
    assert solution["ortools_matches_dinic"] is True
    assert solution["flow_equals_mincut"] is True
    assert solution["conservation_max_abs"] == 0.0
    assert solution["flow_bounds_ok"] is True


def test_empty_graph_is_handled():
    net = capacity.build_network(np.array([], dtype=np.int64), np.array([], dtype=np.int64),
                                 np.zeros((0, 0), bool))
    solution = capacity.solve(net, run_dinic=False)
    assert solution["flow"] == 0
