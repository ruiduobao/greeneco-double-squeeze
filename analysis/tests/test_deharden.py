"""The path substitution tool and the secret scanner."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_deharden():
    spec = importlib.util.spec_from_file_location("deharden", ROOT / "tools" / "deharden.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["deharden"] = module
    spec.loader.exec_module(module)
    return module


deharden = _load_deharden()


def test_path_literal_is_replaced_by_a_configured_lookup():
    source = 'from pathlib import Path\nA = Path(r"D:\\work\\stage1\\product")\n'
    new_text, applied = deharden.substitute(source, {r"D:\work": "workspace"})
    assert "_P('workspace', 'stage1', 'product')" in new_text
    assert "D:\\work" not in new_text
    assert len(applied) == 1
    assert applied[0]["key"] == "workspace"


def test_root_without_a_suffix_becomes_a_plain_lookup():
    source = 'A = Path(r"D:\\work")\n'
    new_text, applied = deharden.substitute(source, {r"D:\work": "workspace"})
    assert "_P('workspace')" in new_text
    assert applied[0]["parts"] == []


def test_forward_slashes_are_normalised():
    source = 'A = Path("D:/work/stage1")\n'
    new_text, _ = deharden.substitute(source, {r"D:\work": "workspace"})
    assert "_P('workspace', 'stage1')" in new_text


def test_escaped_backslashes_are_normalised():
    source = 'A = "D:\\\\work\\\\stage1"\n'
    new_text, _ = deharden.substitute(source, {r"D:\work": "workspace"})
    assert "_P('workspace', 'stage1')" in new_text


def test_unmapped_path_is_an_error():
    source = 'A = Path(r"X:\\somewhere\\else")\n'
    with pytest.raises(ValueError, match="could not be mapped"):
        deharden.substitute(source, {r"D:\work": "workspace"})


def test_preamble_is_inserted_after_the_docstring_and_the_future_import():
    source = ('"""Docstring."""\n'
              'from __future__ import annotations\n'
              'import os\n')
    new_text = deharden.inject_preamble(source)
    assert new_text.index("def _P(") > new_text.index("from __future__ import annotations")
    assert new_text.startswith('"""Docstring."""')


def test_preamble_is_inserted_after_a_shebang():
    source = ('#!/usr/bin/env python\n'
              '# -*- coding: utf-8 -*-\n'
              '"""Docstring."""\n'
              'from __future__ import annotations\n')
    new_text = deharden.inject_preamble(source)
    assert new_text.startswith("#!/usr/bin/env python")
    assert new_text.index("def _P(") > new_text.index("from __future__ import annotations")


def test_generated_files_compile():
    import py_compile
    import tempfile

    directories = [ROOT / "scripts" / "stage1_frozen",
                   ROOT / "scripts" / "restructure_experiments"]
    checked = 0
    for directory in directories:
        if not directory.is_dir():
            continue
        for path in sorted(directory.rglob("*.py")):
            with tempfile.TemporaryDirectory() as tmp:
                py_compile.compile(str(path), cfile=str(Path(tmp) / "out.pyc"), doraise=True)
            checked += 1
    assert checked > 0


def test_published_sources_carry_no_absolute_windows_path():
    """No published source may contain a Windows absolute path literal.

    Only the backslash form is checked: the forward-slash form appears in
    prose (for example the drive guard of the capacity worker) and never in a
    path that the interpreter would resolve.
    """
    import re

    pattern = re.compile(r"[A-Za-z]:\\\\")
    offenders = []
    for directory in (ROOT / "scripts" / "stage1_frozen",
                      ROOT / "scripts" / "restructure_experiments"):
        if not directory.is_dir():
            continue
        for path in sorted(directory.rglob("*.py")):
            for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
                if pattern.search(line):
                    offenders.append(f"{path.name}:{number}")
    assert not offenders, offenders


def test_secret_scanner_flags_a_credential():
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "bad.py"
        sample = 'example' * 6
        p.write_text('API_' + 'KEY = "' + sample + '"' + chr(10), encoding="utf-8")
        hits = deharden.scan_secrets(p)
        assert hits
        good = Path(tmp) / "good.py"
        good.write_text("x = 1\n", encoding="utf-8")
        assert deharden.scan_secrets(good) == []
