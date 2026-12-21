"""The configuration file and the frozen parameters must agree with the code."""

from __future__ import annotations

from pathlib import Path

import pytest

from greeneco import parameters as P

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "parameters.yaml"


@pytest.fixture(scope="module")
def config():
    yaml = pytest.importorskip("yaml")
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8"))


def test_grid_block(config):
    assert config["grid"]["width"] == P.GRID_WIDTH
    assert config["grid"]["height"] == P.GRID_HEIGHT
    assert config["grid"]["cell_degrees"] == pytest.approx(P.CELL_DEGREES, abs=1e-18)
    assert config["grid"]["origin_lon"] == pytest.approx(P.GRID_ORIGIN_LON, abs=1e-12)
    assert config["grid"]["origin_lat"] == pytest.approx(P.GRID_ORIGIN_LAT, abs=1e-12)


def test_ellipsoid_block(config):
    assert config["ellipsoid"]["semi_major_m"] == P.WGS84_SEMI_MAJOR_M
    assert config["ellipsoid"]["flattening"] == pytest.approx(P.WGS84_FLATTENING, abs=1e-18)
    assert config["ellipsoid"]["earth_radius_km"] == P.EARTH_RADIUS_KM


def test_energy_block(config):
    energy = config["energy"]
    assert energy["pv_capacity_density_mwp_per_km2"] == P.PV_CAPACITY_DENSITY_MWP_PER_KM2
    assert energy["wind_capacity_density_mw_per_km2"] == P.WIND_CAPACITY_DENSITY_MW_PER_KM2
    assert energy["pv_k"] == pytest.approx(P.PV_K, abs=1e-12)
    assert energy["wind_k"] == pytest.approx(P.WIND_K, abs=1e-12)
    assert energy["pv_min_pvout"] == P.PV_MIN_PVOUT
    assert energy["wind_min_cf"] == P.WIND_MIN_CF
    assert energy["slope_max_pv_deg"] == P.SLOPE_MAX_PV_DEG
    assert energy["slope_max_wind_deg"] == P.SLOPE_MAX_WIND_DEG


def test_protection_block(config):
    protection = config["protection"]
    assert protection["pa_buffer_pixels"] == P.PA_BUFFER_PIXELS
    assert protection["eco_valid_min_share"] == P.ECO_VALID_MIN_SHARE
    assert protection["red_line_min_share"] == P.RED_LINE_MIN_SHARE
    assert tuple(protection["core_iucn_categories"]) == P.PA_CORE_IUCN_CATEGORIES


def test_quantile_block(config):
    for index in ("carbon", "biodiv"):
        for quantile, value in config["ecology_quantiles"][index].items():
            assert value == P.ECOLOGY_QUANTILES[index][int(quantile)]


def test_scenario_block(config):
    assert set(config["scenarios"]) == set(P.SCENARIOS)
    for code, values in config["scenarios"].items():
        assert values["label"] == P.SCENARIOS[code]["label"]


def test_relocation_block(config):
    relocation = config["relocation"]
    assert tuple(relocation["radii_km"]) == P.RADII_KM
    assert relocation["energy_keep"] == P.ENERGY_KEEP
    assert relocation["greedy_k_floor"] == P.GREEDY_K_FLOOR
    assert relocation["tie_margin_km"] == P.TIE_MARGIN_KM
    assert relocation["distance_decimals"] == P.DIST_DECIMALS


def test_null_and_selectivity_blocks(config):
    assert config["null_models"]["replicates"] == P.NULL_REPLICATES
    assert config["null_models"]["replicates_china_india"] == P.NULL_REPLICATES_CHINA_INDIA
    assert config["null_models"]["cluster_linkage_km"] == P.NULL_CLUSTER_LINKAGE_KM
    assert config["null_models"]["cluster_max_tries"] == P.NULL_CLUSTER_MAX_TRIES
    assert config["selectivity"]["block_pixels"] == P.SELECTIVITY_BLOCK_PIXELS
    assert config["selectivity"]["draws"] == P.SELECTIVITY_BLOCK_DRAWS
