"""Portable path substitution for the frozen pipeline sources.

The original Stage 1 engine and the December 2026 restructuring experiments
contain machine-specific absolute paths (``Q:\\...``, ``D:\\...``, ``Z:\\...``,
``F:\\...``). The algorithms themselves must stay untouched, so instead of
rewriting the code by hand this tool performs a *mechanical* substitution:

* every absolute path literal of the form ``Path(r"X:\\...")`` or
  ``Path("X:/...")`` is replaced by ``_P("key", "relative", ...)``;
* a short preamble that defines ``_P`` is inserted after the module docstring.

``_P`` resolves a *logical* path key through a JSON configuration file named by
the environment variable ``GREENECO_PATHS``. Nothing else in the file changes,
so the algorithm stays bit-for-bit the same.

The tool is deliberately strict: a path that cannot be mapped to a configured
root is an error, not a warning, so a machine-specific path can never slip into
a published copy unnoticed.

usage:
    python -I tools/deharden.py --apply  SOURCE DEST [--map key=prefix ...]
    python -I tools/deharden.py --check  SOURCE DEST [--map key=prefix ...]
    python -I tools/deharden.py --scan   PATH_OR_FILE
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# Local source paths belong in a private JSON map supplied by the caller.
DEFAULT_ROOTS: dict[str, str] = {}

PREAMBLE = '''# --- injected by tools/deharden.py: portable path resolution -----------------
# Every absolute path of the original file was replaced by a logical key. The
# keys are resolved through the JSON file named by the environment variable
# GREENECO_PATHS; see config/paths.example.json.
import json as _json
import os as _os
from pathlib import Path as _Path

_GREENECO_PATHS = _os.environ.get("GREENECO_PATHS", "")
_GREENECO_PATH_CACHE = {}


def _P(key, *parts):
    """Resolve a configured path.

    Parameters
    ----------
    key : str
        Logical path key, for example ``layer_c_data``.
    *parts : str
        Optional path components appended to the configured root.
    """
    if not _GREENECO_PATHS:
        raise RuntimeError(
            "GREENECO_PATHS is not set: point it at a path configuration JSON file "
            "(see config/paths.example.json)")
    if key not in _GREENECO_PATH_CACHE:
        config = _json.loads(_Path(_GREENECO_PATHS).read_text(encoding="utf-8"))
        if key not in config:
            raise KeyError(f"path key {key!r} is missing from {_GREENECO_PATHS}")
        _GREENECO_PATH_CACHE[key] = _Path(_GREENECO_PATHS).resolve().parent / config[key]
    root = _GREENECO_PATH_CACHE[key]
    for part in parts:
        root = root / part
    return root
'''

PATH_LITERAL = re.compile(r"Path\(\s*(r?)(['\"])([A-Za-z]:[\\/][^'\"]*)\2\s*\)")
BARE_LITERAL = re.compile(r"(?<![\w])(['\"])([A-Za-z]:[\\/][^'\"]*)\1")
#: Any remaining Windows absolute path in backslash form, including one that
#: appears in prose. At least two components are required, so that illustrative
#: fragments such as ``D:/...`` or ``D:/F:`` are not touched. Doubled
#: backslashes (a path written inside a non-raw string) are accepted.
ANY_ABSOLUTE = re.compile(
    r"[A-Z]:(?:\\\\|\\)[^\\\s'\"`|)]+(?:(?:\\\\|\\)[^\s'\"`|)]+)*")

SECRET_PATTERNS = [
    re.compile(p, re.IGNORECASE)
    for p in (
        r"api[_-]?key\s*[:=]",
        r"secret\s*[:=]",
        r"access[_-]?token\s*[:=]",
        r"password\s*[:=]",
        r"passwd\s*[:=]",
        r"credential\s*[:=]",
        r"bearer\s+[A-Za-z0-9\-_\.=]{16,}",
        r"gh[pousr]_[A-Za-z0-9]{16,}",
        r"AKIA[0-9A-Z]{16}",
        r"sk-[A-Za-z0-9]{20,}",
        r"-----BEGIN [A-Z ]*PRIVATE KEY-----",
        r"eyJ[A-Za-z0-9_\-]{10,}\.[A-Za-z0-9_\-]{10,}\.",
    )
]


def _normalise(path: str) -> str:
    """Normalise a path literal for comparison.

    Collapses doubled backslashes (a path written inside a non-raw string),
    converts forward slashes and removes a trailing separator.
    """
    while "\\\\" in path:
        path = path.replace("\\\\", "\\")
    return path.replace("/", "\\").rstrip("\\")


def _relative_parts(root: str, absolute: str) -> list[str]:
    """Split ``absolute`` into the components below ``root``."""
    absolute = _normalise(absolute)
    root = _normalise(root)
    if absolute.lower() == root.lower():
        return []
    if not absolute.lower().startswith(root.lower() + "\\"):
        raise ValueError(f"{absolute!r} is not below {root!r}")
    rest = absolute[len(root) + 1:]
    return [p for p in rest.split("\\") if p]


def substitute(text: str, roots: dict[str, str]) -> tuple[str, list[dict]]:
    """Replace every absolute path literal by a configured lookup.

    Returns the new text and the list of substitutions that were made.
    """
    ordered = sorted(roots.items(), key=lambda kv: len(kv[0]), reverse=True)
    applied: list[dict] = []
    unmapped: list[str] = []
    source_text = text

    def replace_path(match: re.Match) -> str:
        literal = match.group(3)
        for root, key in ordered:
            try:
                parts = _relative_parts(root, literal)
            except ValueError:
                continue
            args = ", ".join([repr(key)] + [repr(p) for p in parts])
            applied.append(dict(original=literal, key=key, parts=parts))
            return f"_P({args})"
        unmapped.append(literal)
        return match.group(0)

    text = PATH_LITERAL.sub(replace_path, text)

    def replace_bare(match: re.Match) -> str:
        literal = match.group(2)
        for root, key in ordered:
            try:
                parts = _relative_parts(root, literal)
            except ValueError:
                continue
            args = ", ".join([repr(key)] + [repr(p) for p in parts])
            applied.append(dict(original=literal, key=key, parts=parts, kind="bare"))
            # Inside a docstring the readable form is used instead of a call.
            if source_text[:match.start()].count('"""') % 2 == 1:
                return "${" + key + "}" + "".join("/" + p for p in parts)
            return f"_P({args})"
        unmapped.append(literal)
        return match.group(0)

    text = BARE_LITERAL.sub(replace_bare, text)

    # Any absolute path that is left (typically inside a docstring) is rewritten
    # to the readable form "${key}\relative\part".
    def replace_any(match: re.Match) -> str:
        literal = match.group(0)
        for root, key in ordered:
            try:
                parts = _relative_parts(root, literal)
            except ValueError:
                continue
            applied.append(dict(original=literal, key=key, parts=parts, kind="prose"))
            return "${" + key + "}" + "".join("/" + p for p in parts)
        unmapped.append(literal)
        return literal

    text = ANY_ABSOLUTE.sub(replace_any, text)
    if unmapped:
        raise ValueError(
            "these absolute paths could not be mapped to a configured root: "
            + ", ".join(sorted(set(unmapped))))
    return text, applied


def inject_preamble(text: str) -> str:
    """Insert the ``_P`` preamble after the module docstring.

    A ``from __future__ import ...`` statement must stay the first statement
    of the module, so the preamble is inserted after it when present. A leading
    shebang or encoding line is preserved at the very top.
    """
    stripped = text.lstrip("\ufeff")
    lines = stripped.splitlines(keepends=True)
    offset = 0
    docstring_end = None

    # Locate a module docstring (it may follow a shebang and coding line).
    for index, line in enumerate(lines):
        stripped_line = line.lstrip()
        if stripped_line.startswith("#"):
            offset += len(line)
            continue
        if stripped_line.startswith('"""'):
            rest = stripped_line[3:]
            if '"""' in rest:
                docstring_end = offset + len(line)
            else:
                # Multi-line docstring: find the closing delimiter.
                pos = offset + len(line)
                close = stripped.find('"""', pos)
                if close == -1:
                    break
                docstring_end = close + 3
            break
        break

    if docstring_end is None:
        docstring_end = offset

    # Keep a __future__ import directly after the docstring.
    tail = stripped[docstring_end:]
    tail_lines = tail.splitlines(keepends=True)
    consumed = 0
    for line in tail_lines:
        if line.strip() == "" or line.lstrip().startswith("#"):
            consumed += len(line)
            continue
        if line.lstrip().startswith("from __future__"):
            consumed += len(line)
        break
    insert_at = docstring_end + consumed
    return stripped[:insert_at] + "\n" + PREAMBLE + stripped[insert_at:]


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def scan_secrets(target: Path) -> list[dict]:
    """Scan a file or directory for credential-like strings."""
    files = [target] if target.is_file() else sorted(p for p in target.rglob("*") if p.is_file())
    hits = []
    for p in files:
        if p.suffix.lower() not in {".py", ".sh", ".md", ".yaml", ".yml", ".json", ".csv",
                                    ".cmd", ".txt", ".log", ".cfg", ".ini"}:
            continue
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        for i, line in enumerate(text.splitlines(), 1):
            for pattern in SECRET_PATTERNS:
                if pattern.search(line):
                    hits.append(dict(file=str(p), line=i, pattern=pattern.pattern))
                    break
    return hits


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", nargs=2, metavar=("SOURCE", "DEST"))
    ap.add_argument("--check", nargs=2, metavar=("SOURCE", "DEST"))
    ap.add_argument("--scan", metavar="PATH")
    ap.add_argument("--map", action="append", default=[],
                    help="extra root mapping, as key=prefix (repeatable)")
    args = ap.parse_args()

    roots = dict(DEFAULT_ROOTS)
    for item in args.map:
        key, _, prefix = item.partition("=")
        roots[prefix] = key

    if args.scan:
        hits = scan_secrets(Path(args.scan))
        print(json.dumps(dict(scanned=str(args.scan), hits=hits, clean=not hits),
                         ensure_ascii=False, indent=2))
        return 1 if hits else 0

    if not args.apply and not args.check:
        ap.error("give --apply, --check or --scan")

    mode = "apply" if args.apply else "check"
    source, dest = Path((args.apply or args.check)[0]), Path((args.apply or args.check)[1])
    text = source.read_text(encoding="utf-8-sig")
    new_text, applied = substitute(text, roots)
    new_text = inject_preamble(new_text)
    header = (f"# source: {source.name}\n"
              f"# sha256 of the original file: {sha256(text)}\n"
              f"# path substitutions: {len(applied)}\n"
              "# generated by tools/deharden.py; edit the original, not this copy\n")
    new_text = header + new_text

    if mode == "apply":
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(new_text, encoding="utf-8")
        print(json.dumps(dict(mode="apply", source=str(source), dest=str(dest),
                              substitutions=len(applied),
                              sha256=sha256(new_text)), indent=2))
        return 0

    if not dest.is_file():
        print(json.dumps(dict(mode="check", dest=str(dest), problem="missing"), indent=2))
        return 1
    current = dest.read_text(encoding="utf-8")
    same = current == new_text
    print(json.dumps(dict(mode="check", source=str(source), dest=str(dest),
                          identical=same,
                          expected_sha256=sha256(new_text),
                          actual_sha256=sha256(current)), indent=2))
    return 0 if same else 1


if __name__ == "__main__":
    raise SystemExit(main())
