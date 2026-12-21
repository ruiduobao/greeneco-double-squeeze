"""Report the environment and the availability of the optional dependencies.

usage:  python -I scripts/check_environment.py [--out out/environment.json]
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

REQUIRED = {
    "numpy": "array arithmetic",
    "scipy": "sparse graph, KD-tree, optimisation",
    "pandas": "tabular aggregation",
}
OPTIONAL = {
    "ortools": "certified min-cost max-flow and max-flow",
    "pyproj": "independent geodesic check of the cell area",
    "rasterio": "reading the global product rasters",
    "shapely": "geometry of the facility footprints",
    "pyogrio": "reading the vector inputs",
    "yaml": "reading the parameter configuration",
    "matplotlib": "figures",
}


def _version(name):
    try:
        module = __import__(name)
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"
    return getattr(module, "__version__", "unknown"), None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    report = {
        "python": sys.version,
        "executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "required": {},
        "optional": {},
    }
    missing_required = []
    for name, purpose in REQUIRED.items():
        version, error = _version(name)
        report["required"][name] = {"purpose": purpose, "version": version, "error": error}
        if version is None:
            missing_required.append(name)
    for name, purpose in OPTIONAL.items():
        version, error = _version(name)
        report["optional"][name] = {"purpose": purpose, "version": version, "error": error}

    try:
        from greeneco import parameters as P

        report["frozen_parameters"] = dict(
            grid=[P.GRID_WIDTH, P.GRID_HEIGHT],
            cell_degrees=P.CELL_DEGREES,
            pv_k=P.PV_K,
            wind_k=P.WIND_K,
            radii_km=list(P.RADII_KM),
            energy_keep=P.ENERGY_KEEP,
        )
    except Exception as exc:
        report["frozen_parameters_error"] = f"{type(exc).__name__}: {exc}"

    report["missing_required"] = missing_required
    report["ready"] = not missing_required

    text = json.dumps(report, ensure_ascii=False, indent=2)
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        print(f"wrote {out}")
    else:
        print(text)
    return 0 if not missing_required else 1


if __name__ == "__main__":
    raise SystemExit(main())
