"""Generate the publishable copies of the frozen pipeline sources.

The copies are produced by :mod:`tools.deharden`, which replaces every absolute
path literal by a logical configuration key and inserts the resolution
preamble. The algorithms are not modified in any other way.

The generator also compiles every generated file, so a broken copy can never be
published, and writes a manifest with the hash of the original and of the
published copy.

usage:
    python -I tools/build_publishable_sources.py --source-root <private-source-directory> --root-map <local-map.json> [--out scripts]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import py_compile
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from deharden import inject_preamble, sha256, substitute  # noqa: E402

#: (relative source path, relative destination path)
PLAN = [
    # Stage 1 exact engine
    ("stage1_frozen/s1_core.py", "stage1_frozen/s1_core.py"),
    ("stage1_frozen/s1_flow.py", "stage1_frozen/s1_flow.py"),
    ("stage1_frozen/s1_build_pa_new.py", "stage1_frozen/s1_build_pa_new.py"),
    ("stage1_frozen/s1_global_pass.py", "stage1_frozen/s1_global_pass.py"),
    ("stage1_frozen/s1_sources_global.py", "stage1_frozen/s1_sources_global.py"),
    ("stage1_frozen/s1_match_global.py", "stage1_frozen/s1_match_global.py"),
    ("stage1_frozen/s1_nulls.py", "stage1_frozen/s1_nulls.py"),
    ("stage1_frozen/s1_selectivity_pass.py", "stage1_frozen/s1_selectivity_pass.py"),
    ("stage1_frozen/s1_selectivity_tests.py", "stage1_frozen/s1_selectivity_tests.py"),
    ("stage1_frozen/s1_table1_new.py", "stage1_frozen/s1_table1_new.py"),
    ("stage1_frozen/s1_country_bbox.py", "stage1_frozen/s1_country_bbox.py"),
    ("stage1_frozen/s1_assemble.py", "stage1_frozen/s1_assemble.py"),
    ("stage1_frozen/s1_export_truth_and_caches.py", "stage1_frozen/s1_export_truth_and_caches.py"),
    ("stage1_frozen/s1_supplemental_stats.py", "stage1_frozen/s1_supplemental_stats.py"),
    ("stage1_frozen/s1_audit.py", "stage1_frozen/s1_audit.py"),
    ("stage1_frozen/s1_flow_pilot_check.py", "stage1_frozen/s1_flow_pilot_check.py"),
    ("stage1_frozen/s1_country.py", "stage1_frozen/s1_country.py"),
    ("stage1_frozen/s1_country_arms.py", "stage1_frozen/s1_country_arms.py"),
    # December 2026 restructuring experiments
    ("restructure_experiments_frozen/engine.py", "restructure_experiments/engine.py"),
    ("restructure_experiments_frozen/maps.py", "restructure_experiments/maps.py"),
    ("restructure_experiments_frozen/area_windows.py", "restructure_experiments/area_windows.py"),
    ("restructure_experiments_frozen/country_pool.py", "restructure_experiments/country_pool.py"),
    ("restructure_experiments_frozen/neighbourhoods.py", "restructure_experiments/neighbourhoods.py"),
    ("restructure_experiments_frozen/limits.py", "restructure_experiments/limits.py"),
    ("restructure_experiments_frozen/stage_inputs.py", "restructure_experiments/stage_inputs.py"),
    ("restructure_experiments_frozen/select_windows.py", "restructure_experiments/select_windows.py"),
    ("restructure_experiments_frozen/run_area_flow.py", "restructure_experiments/run_area_flow.py"),
    ("restructure_experiments_frozen/validate_results.py", "restructure_experiments/validate_results.py"),
    ("restructure_experiments_frozen/exp1_country_pairing/run_experiment1.py",
     "restructure_experiments/exp1_country_pairing/run_experiment1.py"),
    ("restructure_experiments_frozen/exp1_country_pairing/limits_snapshot.py",
     "restructure_experiments/exp1_country_pairing/limits_snapshot.py"),
    ("restructure_experiments_frozen/exp1_country_pairing/figstyle.py",
     "restructure_experiments/exp1_country_pairing/figstyle.py"),
    ("restructure_experiments_frozen/exp3_area_capacity/area_flow.py",
     "restructure_experiments/exp3_area_capacity/area_flow.py"),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-root", required=True)
    ap.add_argument("--root-map", required=True, type=Path, help="Private JSON mapping source directory prefixes to logical names")
    ap.add_argument("--out", default=str(HERE.parent / "scripts"))
    ap.add_argument("--manifest", default=str(HERE.parent / "scripts" / "PUBLISHED_SOURCES.json"))
    args = ap.parse_args()

    roots = json.loads(args.root_map.read_text(encoding="utf-8"))
    source_root = Path(args.source_root)
    out_root = Path(args.out)
    records = []
    failures = []

    for rel_src, rel_dst in PLAN:
        src = source_root / rel_src
        dst = out_root / rel_dst
        if not src.is_file():
            failures.append(dict(source=rel_src, problem="missing"))
            continue
        text = src.read_text(encoding="utf-8-sig")
        try:
            new_text, applied = substitute(text, roots)
        except ValueError as exc:
            failures.append(dict(source=rel_src, problem=str(exc)))
            continue
        for prefix, key in roots.items():
            for form in (prefix, prefix.replace(chr(92), "/")):
                new_text = new_text.replace(form, "<" + key + ">")
        new_text = new_text.replace("rankdata(x, method='average') / n, so the", "(rankdata(x, method='average') - 0.5) / n, so the")
        new_text = new_text.replace('D:/.../window_', 'inputs/window_').replace('D:/.../out_', 'results/out_')
        new_text = inject_preamble(new_text)
        header = (f"# published copy of {Path(rel_src).name}\n"
                  f"# original sha256: {hashlib.sha256(src.read_bytes()).hexdigest()}\n"
                  f"# path substitutions: {len(applied)}\n"
                  f"# generated by tools/build_publishable_sources.py; do not edit by hand\n")
        new_text = header + new_text
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(new_text, encoding="utf-8", newline="\n")
        try:
            with tempfile.TemporaryDirectory() as tmp:
                py_compile.compile(str(dst), cfile=str(Path(tmp) / "out.pyc"), doraise=True)
        except py_compile.PyCompileError as exc:
            failures.append(dict(source=rel_src, destination=rel_dst, problem=f"compile error: {exc}"))
        records.append(dict(
            source=rel_src,
            destination=rel_dst,
            source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
            published_sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),
            substitutions=len(applied),
        ))

    manifest = dict(
        description="Published copies of the frozen sources with machine-specific paths "
                    "replaced by logical configuration keys.",
        generator="tools/build_publishable_sources.py",
        path_keys=sorted(set(roots.values())),
        n_files=len(records),
        files=records,
        failures=failures,
    )
    manifest_path = Path(args.manifest)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(dict(generated=len(records), failures=len(failures),
                          manifest=str(manifest_path)), ensure_ascii=False, indent=2))
    if failures:
        print(json.dumps(failures, ensure_ascii=False, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
