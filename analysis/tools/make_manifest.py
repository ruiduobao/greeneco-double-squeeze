"""Write a SHA256 manifest of the package and a summary of the file inventory.

usage:  python -I tools/make_manifest.py [--root .] [--out MANIFEST.json]
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

SKIP_DIRS = {"__pycache__", ".git", ".pytest_cache", "out", "build", "dist"}
SKIP_SUFFIXES = {".pyc", ".pyo"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[1]))
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    out = Path(args.out) if args.out else root / "MANIFEST.json"
    files = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.resolve() == out.resolve():
            continue
        if any(part in SKIP_DIRS for part in path.parts):
            continue
        if path.suffix in SKIP_SUFFIXES:
            continue
        files.append(dict(path=str(path.relative_to(root)).replace("\\", "/"),
                          bytes=path.stat().st_size,
                          sha256=sha256(path)))
    manifest = dict(root=".", n_files=len(files),
                    total_bytes=sum(f["bytes"] for f in files), files=files)
    out = Path(args.out) if args.out else root / "MANIFEST.json"
    out.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(dict(n_files=manifest["n_files"],
                          total_bytes=manifest["total_bytes"],
                          manifest=str(out)), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
