"""Frozen scientific constants of the GreenEco analysis.

Every number here is a frozen input of the published results. They are collected in
one module so that a reader can check the whole parameterisation at a glance and so
that the configuration file :file:`config/parameters.yaml` can be cross-checked
against the code (see ``tests/test_parameters.py``).

Provenance of each group is given in the section comments.
"""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Global analysis grid
#   source: s1_build_pa_new.py (W, H, RES, GT) and s1_global_pass.py
# ---------------------------------------------------------------------------
GRID_WIDTH = 362880            # columns, 360 degrees
GRID_HEIGHT = 141120           # rows, 80 degrees north to 60 degrees south
CELL_DEGREES = 360.0 / GRID_WIDTH   # 1/1008 degree in both directions
GRID_ORIGIN_LON = -180.0 - CELL_DEGREES / 2.0   # upper-left corner of the grid
GRID_ORIGIN_LAT = 80.0 + CELL_DEGREES / 2.0

# ---------------------------------------------------------------------------
# WGS84 ellipsoid
#   source: s1_sources_global.py (A_W, F_W) and s1_global_pass.py
# ---------------------------------------------------------------------------
WGS84_SEMI_MAJOR_M = 6378137.0
WGS84_FLATTENING = 1.0 / 298.257223563
#: Earth radius used for the great-circle distances of the relocation search.
EARTH_RADIUS_KM = 6371.0088

# ---------------------------------------------------------------------------
# Energy model
#   E_PV [kWh/yr]   = PVOUT [kWh/kWp/day] * 365 * D_PV / 1000 * area[m^2]
#   E_W  [kWh/yr]   = CF    [1]          * 8760 * D_W  / 1000 * area[m^2]
#   source: s1_sources_global.py (PV_K, WIND_K); D values from the manuscript.
# ---------------------------------------------------------------------------
PV_CAPACITY_DENSITY_MWP_PER_KM2 = 5.0
WIND_CAPACITY_DENSITY_MW_PER_KM2 = 1.5
PV_K = 365.0 * PV_CAPACITY_DENSITY_MWP_PER_KM2 / 1000.0    # 1.825
WIND_K = 8760.0 * WIND_CAPACITY_DENSITY_MW_PER_KM2 / 1000.0  # 13.14

#: Technical admissibility thresholds of scenario S1.
PV_MIN_PVOUT = 2.0            # kWh/kWp/day
WIND_MIN_CF = 0.15             # unitless capacity factor
SLOPE_MAX_PV_DEG = 5.0
SLOPE_MAX_WIND_DEG = 15.0

# ---------------------------------------------------------------------------
# Protected-area and scenario definitions
#   source: s1_build_pa_new.py (HALO, CORE), s1_global_pass.py (SCEN),
#            s1_sources_global.py (ECO_MIN, RED_MIN)
# ---------------------------------------------------------------------------
#: Radius, in 100 m pixels, of the buffer added to "all protected areas" (scenario S3).
PA_BUFFER_PIXELS = 10
#: WDPA IUCN categories that make up the "core protected area" class.
PA_CORE_IUCN_CATEGORIES = ("Ia", "Ib", "II", "III", "IV")
#: Minimum share of a footprint that must be ecologically valid.
ECO_VALID_MIN_SHARE = 0.5
#: Minimum share of a footprint that must be inside the red line.
RED_LINE_MIN_SHARE = 0.5

#: Global quantiles of the two ecological indices (see ``data/reference``).
ECOLOGY_QUANTILES = {
    "carbon": {67: 0.22940715000000006, 70: 0.24036865000000002,
               80: 0.28741015000000003, 90: 0.37578965000000003},
    "biodiv": {67: 0.10422605000000003, 70: 0.11269055000000001,
               80: 0.18195535000000002, 90: 0.28682055000000006},
}

#: Scenario codes of the nested protection ladder and of the independent comparisons.
SCENARIOS = {
    "BASE": {"label": "S1", "description": "technical and strict land baseline"},
    "P70": {"label": "P70 + core PA", "ecology_cutoff": 70, "pa": "core"},
    "P80": {"label": "S2", "ecology_cutoff": 80, "pa": "core"},
    "P90": {"label": "P90 + core PA", "ecology_cutoff": 90, "pa": "core"},
    "S3_P67_PABUF": {"label": "S3", "ecology_cutoff": 67, "pa": "all_buffered"},
    "PA_CORE_ONLY": {"label": "core PA", "pa": "core"},
    "PA_ALL_ONLY": {"label": "all PA", "pa": "all"},
}

# ---------------------------------------------------------------------------
# Relocation search
#   source: s1_core.py (ENERGY_KEEP, K_FLOOR), s1_match_global.py (RADII),
#            s1_flow.py (TIE_KM)
# ---------------------------------------------------------------------------
RADII_KM = (1, 5, 10, 20, 50, 100)
#: A candidate cell must deliver at least this fraction of the mean
#: single-pixel energy of the source facility's footprint.
ENERGY_KEEP = 0.80
#: Legacy greedy candidate pool size (comparison only, not used by the exact solver).
GREEDY_K_FLOOR = 30
#: Distance tie margin, in kilometres.
TIE_MARGIN_KM = 2e-6
#: Distances are rounded to this many decimals before ordering.
DIST_DECIMALS = 6

# ---------------------------------------------------------------------------
# Null models
#   source: s1_nulls.py
# ---------------------------------------------------------------------------
NULL_REPLICATES = 99
NULL_REPLICATES_CHINA_INDIA = 19
NULL_CLUSTER_LINKAGE_KM = 2.0
NULL_CLUSTER_MAX_TRIES = 50
#: Number of country-stratified spatial-block permutations of the selectivity test.
SELECTIVITY_BLOCK_PIXELS = 256
SELECTIVITY_BLOCK_DRAWS = 200

__all__ = [name for name in dir() if not name.startswith("_")]
