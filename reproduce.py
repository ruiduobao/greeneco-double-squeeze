"""Verify the two archives and reproduce the aggregate analysis, tables and figures.

--figures-only checks the archive inventories and draws figures. It does not rerun scientific summaries.
--no-figures keeps the scientific checks and skips drawing. The two switches cannot be combined.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys

CODE = Path(__file__).resolve().parent


def verify_inventory(root):
    index = root / 'SHA256SUMS'
    with index.open(encoding='utf-8') as f:
        entries = [line.rstrip('\n').split('  ', 1) for line in f if line.strip()]
    for expected, name in entries:
        path = (root / name).resolve()
        if not path.is_relative_to(root):
            raise ValueError(f'Invalid inventory entry {name}')
        with path.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != expected:
                raise ValueError(f'Checksum mismatch in {name}')
    return len(entries)


def compare_workbooks(first, second):
    from openpyxl import load_workbook
    a, b = (load_workbook(p, read_only=True) for p in (first, second))
    count = 0
    try:
        if a.sheetnames != b.sheetnames or len(a.sheetnames) != 36:
            raise ValueError('Sheet names or number of sheets differ')
        for sheet in a.sheetnames:
            for index, (left, right) in enumerate(zip(a[sheet].values, b[sheet].values, strict=True), 1):
                if left != right:
                    raise ValueError(f'Workbook mismatch in {sheet}, row {index}')
                count += len(left)
    finally:
        a.close()
        b.close()
    return count


PANEL_EXPORTS = (
    'fig1_display_data.csv',
    'Fig2_country_boxplot_data.csv',
    'Fig2_country_boxplot_summary.csv',
    'Fig2_global_S2_curve_data.csv',
    'Fig2_top10_country_null_replicates_50km.csv',
    'Fig2_top10_country_null_summary_50km.csv',
    'Fig2_top10_country_selection.csv',
    'fig3_country_groups_50km.csv',
    'fig3_global_shares_50km.csv',
    'fig3_mechanism_50km.csv',
)
PUBLIC_FIGURES = (
    'Fig1', 'Fig2', 'Fig3', 'Fig4_panels_abc',
    'FigS1', 'FigS3', 'FigS4', 'FigS5', 'FigS6', 'FigS7_panels_ab', 'FigS8', 'FigS9',
)
COMPLETE_FIGURES = (
    'Fig1', 'Fig2', 'Fig3', 'Fig4',
    'FigS1', 'FigS2', 'FigS3', 'FigS4', 'FigS5', 'FigS6', 'FigS7', 'FigS8', 'FigS9',
)
ATLAS_BASE_TABLE = 'S7_map.csv'


def compare_numeric_csv(expected, actual):
    import pandas as pd
    pd.testing.assert_frame_equal(pd.read_csv(expected), pd.read_csv(actual), check_exact=False,
                                  rtol=1e-9, atol=1e-10, obj=expected.name)


def compare_atlas_tables(deposited, recomputed):
    """Compare recomputed atlas summaries. The organised base table is not a recompute target."""
    if any(path.is_dir() for path in recomputed.iterdir()):
        raise ValueError('Atlas recompute must contain summary tables only')
    produced = [path for path in recomputed.iterdir() if path.is_file()]
    if any(path.suffix.lower() != '.csv' for path in produced):
        raise ValueError('Atlas recompute must contain summary tables only')
    expected = sorted(path.name for path in deposited.glob('*.csv') if path.name != ATLAS_BASE_TABLE)
    actual = sorted(path.name for path in produced if path.name != ATLAS_BASE_TABLE)
    if actual != expected:
        raise ValueError('Recomputed atlas tables do not match Zenodo/data/atlas')
    for name in expected:
        compare_numeric_csv(deposited / name, recomputed / name)
    return len(expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zenodo', type=Path, default=CODE.parent / 'Zenodo')
    parser.add_argument('--out', type=Path, required=True, help='Use a new or empty output directory')
    parser.add_argument('--private', type=Path,
                        help='Local reproduction root for all 13 figures. Omit it for the public 12 outputs')
    parser.add_argument('--no-figures', action='store_true',
                        help='Run the scientific checks and skip drawing')
    parser.add_argument('--figures-only', action='store_true',
                        help='Verify archive inventories and draw figures only. Do not rerun scientific summaries')
    parser.add_argument('--boundary', type=Path,
                        help='Authorised display boundary passed through to figures/atlas/make.py')
    parser.add_argument('--statistical-geometry', type=Path,
                        help='Statistical geometry cache passed through to figures/atlas/make.py')
    args = parser.parse_args()
    if args.figures_only and args.no_figures:
        parser.error('Choose either --figures-only or --no-figures, not both')
    for label, path in (('boundary', args.boundary), ('statistical geometry', args.statistical_geometry)):
        if path is not None and not path.is_file():
            parser.error(f'{label} is not a file: {path}. No substitute boundary is used.')
    z, out = args.zenodo.resolve(), args.out.resolve()
    data, tables = z / 'data', z / 'data/tables'
    private = args.private.resolve() if args.private else None
    if any(out.is_relative_to(p) for p in (z, CODE)) or (out.exists() and any(out.iterdir())):
        parser.error('Choose a new or empty output directory outside the code and data roots')
    if private and (not private.is_dir() or any(private.is_relative_to(p) for p in (z, CODE, out))):
        parser.error('Use an existing private directory outside the code, data and output roots')
    if sys.version_info < (3, 12):
        parser.error('This entry point requires Python 3.12 or newer')
    env = dict(os.environ, PYTEST_DISABLE_PLUGIN_AUTOLOAD='1', MPLBACKEND='Agg', PYTHONDONTWRITEBYTECODE='1')
    for key in ('OMP', 'OPENBLAS', 'MKL', 'NUMEXPR', 'BLIS', 'ARROW', 'GDAL'):
        env[key + '_NUM_THREADS'] = '1'
    os.environ.update(env)
    if args.figures_only:
        mode = 'figures-only'
    elif args.no_figures:
        mode = 'no-figures'
    else:
        mode = 'full'
    report = {
        'mode': mode,
        'scientific_recompute': mode != 'figures-only',
        'code_files_verified': verify_inventory(CODE),
        'data_files_verified': verify_inventory(z),
    }
    out.mkdir(parents=True, exist_ok=True)
    steps = []

    def run(name, *params):
        cmd = [sys.executable, '-I', '-B', '-X', 'utf8', *map(str, params)]
        print('Running', name, flush=True)
        result = subprocess.run(cmd, cwd=out, env=env, capture_output=True, encoding='utf8', errors='replace')
        (out / (name + '.log')).write_text(result.stdout + '\n' + result.stderr, encoding='utf8')
        if result.returncode:
            print(result.stdout[-1800:] + result.stderr[-1800:], file=sys.stderr)
            result.check_returncode()
        steps.append(name)

    def draw_figures():
        render_dir = out / 'figures'
        draw = [CODE / 'figures/atlas/make.py', '--data', data, '--out', render_dir]
        if private:
            draw.extend(('--private', private))
        if args.boundary:
            draw.extend(('--boundary', args.boundary))
        if args.statistical_geometry:
            draw.extend(('--statistical-geometry', args.statistical_geometry))
        run('draw_figures', *draw)
        figures = COMPLETE_FIGURES if private else PUBLIC_FIGURES
        for stem in figures:
            for ext in ('.png', '.pdf', '.svg'):
                path = render_dir / (stem + ext)
                if not path.is_file() or path.stat().st_size == 0:
                    raise ValueError(f'Empty or missing output for {stem}{ext}')
        report['rendered'] = list(figures)
        report['rendered_complete'] = sum('_panels_' not in stem for stem in figures)
        report['rendered_partial'] = sum('_panels_' in stem for stem in figures)
        if args.boundary:
            report['boundary'] = str(args.boundary.resolve())
        if args.statistical_geometry:
            report['statistical_geometry'] = str(args.statistical_geometry.resolve())

    def finish():
        report['completed_steps'] = steps
        print(json.dumps(report, indent=2))
        (out / 'verification.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf8')

    if args.figures_only:
        draw_figures()
        finish()
        return
    run('source_tables', CODE / 'tables/verify_source_data.py', '--tables-dir', tables)
    run('independent_checks', CODE / 'check_evidence.py', '--data', data, '--out', out / 'independent.json')
    run('supplementary_tables', CODE / 'tables/supplementary.py', '--data', data, '--out', out / 'supplementary')
    for i in range(1, 9):
        name = f'TableS{i}.csv'
        with (out / 'supplementary' / name).open(encoding='utf8', newline='') as f, \
                (data / 'supplementary_tables' / name).open(encoding='utf-8-sig', newline='') as g:
            if list(csv.reader(f)) != list(csv.reader(g)):
                raise ValueError(f'Reconstructed table differs in {name}')
    report['supplementary_tables_verified'] = 8
    run('workbook', CODE / 'tables/build_source_data.py', '--tables-dir', tables, '--out', out / 'Source_Data.xlsx')
    report['workbook_positions_verified'] = compare_workbooks(z / 'Source_Data.xlsx', out / 'Source_Data.xlsx')
    analysis = CODE / 'analysis'
    run('core_tests', '-m', 'pytest', '-p', 'no:cacheprovider', '-o', 'addopts=', '-q', analysis / 'tests')
    run('small_flow', analysis / 'scripts/example_minimal_flow.py')
    run('global_totals', analysis / 'scripts/recompute_global_summary.py', '--out', out / 'global_totals.json')
    run('environment', analysis / 'scripts/check_environment.py')
    panel_dir = out / 'panel_exports'
    run('panel_exports', CODE / 'figures/atlas/derive.py', '--data', data, '--out', panel_dir)
    exported = sorted(path.name for path in panel_dir.glob('*.csv'))
    archived = sorted(path.name for path in (data / 'revision').glob('*.csv'))
    if exported != archived or exported != sorted(PANEL_EXPORTS):
        raise ValueError('Expected the ten panel exports')
    for name in PANEL_EXPORTS:
        compare_numeric_csv(data / 'revision' / name, panel_dir / name)
    report['recreated_panel_exports'] = len(PANEL_EXPORTS)
    run('panel_data', CODE / 'figures/atlas/verify_panels.py', '--data', data,
        '--derived', panel_dir, '--out', out / 'panels.json')
    atlas_dir = out / 'atlas_tables'
    atlas_dir.mkdir()
    run('atlas_tables', CODE / 'figures/atlas/map_data.py', '--data', data, '--out', atlas_dir)
    report['recreated_atlas_tables'] = compare_atlas_tables(data / 'atlas', atlas_dir)
    if not args.no_figures:
        draw_figures()
    finish()


if __name__ == '__main__':
    main()
