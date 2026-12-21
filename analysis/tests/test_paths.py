"""Configuration-driven input paths."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from greeneco import paths


def test_absolute_paths_are_returned_unchanged(tmp_path):
    config = paths.PathConfig({"a": str(tmp_path / "folder")}, base=tmp_path)
    assert config["a"] == Path(str(tmp_path / "folder"))
    assert config["a"].is_absolute()


def test_relative_paths_are_resolved_against_the_base(tmp_path):
    config = paths.PathConfig({"a": "sub/dir"}, base=tmp_path)
    assert config["a"] == tmp_path / "sub" / "dir"


def test_missing_key_raises_with_the_known_keys(tmp_path):
    config = paths.PathConfig({"a": "x"}, base=tmp_path)
    with pytest.raises(KeyError, match="known keys"):
        config["b"]
    assert config.get("b") is None
    assert config.get("b", "fallback") == "fallback"


def test_load_config(tmp_path):
    (tmp_path / "paths.json").write_text(json.dumps({"a": "b"}), encoding="utf-8")
    config = paths.load_config(tmp_path / "paths.json")
    assert config["a"] == tmp_path / "b"
    assert "a" in config


def test_example_config_has_the_documented_keys():
    config = paths.example_config()
    for key in ("layer_c_data", "workspace", "product_dir", "truth_dir"):
        assert key in config
