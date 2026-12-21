"""Configuration-driven input paths.

The published code of the original project contains machine-specific absolute
paths. This package keeps the algorithms free of them: every external input is
resolved through a JSON configuration file whose keys are logical names, for
example ``layer_c_data`` or ``product_dir``. The configuration is optional; the
parts of the package that do not read external data (the aggregation, the flow
model, the tests) work without it.

The configuration format is a flat mapping of key -> path::

    {
      "layer_c_data": "../inputs/C_raw/data",
      "product_dir":  "../inputs/work/stage1_data/global/product",
      "workspace":    "../inputs/work"
    }

Relative paths are resolved against the directory of the configuration file.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

__all__ = ["PathConfig", "load_config", "example_config"]


class PathConfig:
    """A read-only mapping of logical names to paths."""

    def __init__(self, mapping=None, base=None):
        self._mapping = dict(mapping or {})
        self._base = Path(base) if base is not None else None

    def __contains__(self, key):
        return key in self._mapping

    def __getitem__(self, key):
        try:
            value = self._mapping[key]
        except KeyError:
            raise KeyError(
                f"path key {key!r} is not configured; known keys: "
                f"{sorted(self._mapping)}"
            ) from None
        path = Path(value)
        if not path.is_absolute() and self._base is not None:
            path = self._base / path
        return path

    def get(self, key, default=None):
        if key not in self._mapping:
            return default
        return self[key]

    def as_dict(self):
        return dict(self._mapping)

    def __repr__(self):
        return f"PathConfig({self._mapping!r}, base={self._base!r})"


def load_config(path):
    """Load a JSON path configuration."""
    path = Path(path)
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return PathConfig(data, base=path.parent)


def example_config():
    """A configuration object with placeholder paths, used by the examples."""
    return PathConfig(
        {
            "layer_c_data": "../inputs/C_raw/data",
            "layer_b_data": "../inputs/B_results/data",
            "workspace": "../inputs/work",
            "product_dir": "../inputs/work/stage1_data/global/product",
            "pa_new": "../inputs/work/stage1_data/global/pa_new/pa_new.tif",
            "truth_dir": "../inputs/truth",
        },
        base=Path(os.getcwd()),
    )
