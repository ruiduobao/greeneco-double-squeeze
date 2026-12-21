"""Minimal, self-contained example of the relocation flow model.

The example builds a tiny synthetic country with four facilities and a handful
of candidate cells, then

* solves the certified min-cost max-flow for one radius,
* computes the independent availability and the crowding loss,
* checks the decomposition identity ``1 - SFC = (1 - IA) + CL``,
* compares the certified flow with a brute-force enumeration of every
  assignment, which is the ground truth for a graph this small,
* and runs the same graph through the compressed capacity model with the
  cell-count and the true-area sink capacities.

No external data and no raster is needed; the script runs in a fraction of a
second.

usage:  python -I scripts/example_minimal_flow.py
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

from greeneco import capacity, flow  # noqa: E402


def build_example():
    """A tiny bipartite instance that shows pure crowding loss.

    Facilities (demand in hectares) and their candidate cells:

    * A (2 ha) may use cells 1 and 2
    * B (2 ha) may use cells 2 and 3
    * C (1 ha) may use cell 4 only

    Every facility has enough cells on its own, so the independent availability
    is the full demand (5 units). Cell 2 is contested by A and B, so the system
    can relocate only 4 units: the loss is pure crowding, with no physical
    shortage.
    """
    demand = np.array([2, 2, 1], dtype=np.int64)
    candidates = [
        np.array([1, 2], dtype=np.int64),
        np.array([2, 3], dtype=np.int64),
        np.array([4], dtype=np.int64),
    ]
    # Distances in km; the assignment cost is the distance.
    distances = [
        np.array([1.0, 2.0]),
        np.array([2.0, 3.0]),
        np.array([4.0]),
    ]
    return demand, candidates, distances


def brute_force_max_flow(demand, candidates, distances):
    """Maximum number of units placeable, found by exhaustive enumeration.

    Every facility must occupy ``demand[i]`` distinct candidate cells, and no
    cell may be used twice. This is the ground truth for a graph this small.
    """
    best = 0
    per_facility = []
    for i, cand in enumerate(candidates):
        n = min(int(demand[i]), len(cand))
        options = []
        for size in range(n + 1):
            options.extend(itertools.combinations(range(len(cand)), size))
        per_facility.append(options)
    for combo in itertools.product(*per_facility):
        used = set()
        total = 0
        ok = True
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


def main() -> int:
    demand, candidates, distances = build_example()
    total = int(demand.sum())

    result = flow.solve_radius(demand, candidates, distances, radius_km=10.0)
    moved = int(result.flow.sum())

    ia_per_facility, ia_units = flow.independent_availability(demand, distances, 10.0)
    dec = flow.decomposition(demand, moved, ia_units)

    brute = brute_force_max_flow(demand, candidates, distances)

    print("=== minimal relocation flow example ===")
    print(f"total demand                : {total} units")
    print(f"certified maximum flow      : {moved} units")
    print(f"brute-force maximum flow    : {brute} units")
    print(f"independent availability    : {ia_units} units  {ia_per_facility.tolist()}")
    print(f"SFC                         : {dec['sfc']:.6f}")
    print(f"IA                          : {dec['ia']:.6f}")
    print(f"CL (crowding loss)          : {dec['cl']:.6f}")
    print(f"1 - SFC                     : {dec['gap_1_minus_sfc']:.6f}")
    print(f"(1 - IA) + CL               : {dec['physical_shortage'] + dec['cl']:.6f}")
    print(f"identity residual           : {dec['decomposition_residual']:.3e}")

    ok = True
    ok &= moved == brute
    ok &= dec["decomposition_residual"] < 1e-12
    ok &= moved <= ia_units
    print(f"flow equals brute force     : {moved == brute}")
    print(f"decomposition identity      : {dec['decomposition_residual'] < 1e-12}")

    # ---- compressed capacity model on the same graph -----------------------
    fac_by_cell = np.zeros((3, 4), bool)        # 3 facilities x 4 cells
    for i, cand in enumerate(candidates):
        for cell in cand:
            fac_by_cell[i, int(cell) - 1] = True
    packed, inverse, cell_count = capacity.pack_patterns(fac_by_cell)
    membership = capacity.unpack_patterns(packed, 3)          # patterns x facilities
    area_m2 = np.array([10_000, 10_000, 10_000, 10_000], dtype=np.int64)
    pattern_area = np.bincount(inverse, weights=area_m2[:inverse.size],
                               minlength=packed.shape[0]).astype(np.int64)

    for model, demand_unit, sink_capacity in (
        ("baseline (cells)", demand, cell_count.astype(np.int64)),
        ("area (m2)", demand * 10000, pattern_area),
    ):
        net = capacity.build_network(demand_unit, sink_capacity, membership)
        solution = capacity.solve(net)
        m = capacity.metrics(demand_unit, sink_capacity, net, solution)
        print(f"\n[{model}] patterns={packed.shape[0]} flow={m['max_flow']} "
              f"SFC={m['SFC']:.6f} IA={m['IA_over_demand']:.6f} CL={m['CL']:.6f} "
              f"residual={m['decomposition_residual']:.3e} "
              f"dinic_agrees={solution['ortools_matches_dinic']}")
        ok &= m["decomposition_residual"] < 1e-12
        ok &= bool(solution["ortools_matches_dinic"])

    print(f"\nall checks passed           : {ok}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
