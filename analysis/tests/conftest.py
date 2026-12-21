"""Shared pytest fixtures."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

DATA = ROOT / "data" / "reference"


@pytest.fixture(scope="session")
def reference_dir():
    return DATA


@pytest.fixture(scope="session")
def table1_country():
    import pandas as pd

    return pd.read_parquet(DATA / "results" / "table1_country.parquet")


@pytest.fixture(scope="session")
def table1_global():
    import pandas as pd

    return pd.read_csv(DATA / "results" / "table1_global.csv")


@pytest.fixture(scope="session")
def country_results():
    import pandas as pd

    return pd.read_csv(DATA / "results" / "country_results.csv")


@pytest.fixture(scope="session")
def quantiles():
    import csv

    out: dict[str, dict[int, float]] = {"carbon": {}, "biodiv": {}}
    with (DATA / "inputs" / "global_quantiles.csv").open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            out[row["index"]][int(row["quantile"])] = float(row["value"])
    return out
