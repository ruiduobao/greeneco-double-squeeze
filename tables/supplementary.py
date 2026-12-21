"""Derive Supplementary Tables 1 to 8 from the aggregate files using Python 3.12."""
from pathlib import Path
import argparse
import csv
import math
import statistics

RADII = (1, 5, 10, 20, 50, 100)


def ranks(values):
    ordered = sorted(values)
    mid = {}
    for i, x in enumerate(ordered, 1):
        mid.setdefault(x, []).append(i)
    return [statistics.mean(mid[x]) for x in values]


def corr(x, y, w=None):
    if w is None:
        w = [1] * len(x)
    avg = lambda u: math.sumprod(u, w) / sum(w)
    a, b = avg(x), avg(y)
    dot = lambda f, g: math.fsum(z * i * j for z, i, j in zip(w, f, g, strict=True))
    xx, yy = [i-a for i in x], [i-b for i in y]
    return dot(xx, yy) / math.sqrt(dot(xx, xx) * dot(yy, yy))


def derive(data):
    def read(stem):
        with (data / (stem + '.csv')).open(encoding='utf-8-sig', newline='') as f:
            return list(csv.DictReader(f))

    def source(prefix):
        [p] = (data / 'tables').glob(prefix + '_*.csv')
        return read('tables/' + p.stem)

    results = {}
    static = {(r['iso3'], r['raw_scenario']): r for r in source('si_d03') if r['pa'] == 'new'}
    t = [['scenario', 'buildable_area_million_km2', 'exclusive_PWh_yr', 'change_pct',
          'carbon_million_index_km2', 'biodiversity_million_index_km2']]
    base = float(static['GLOBAL', 'BASE']['energy_pwh'])
    for sc in ['BASE', 'PA_CORE_ONLY', 'P90', 'PA_ALL_ONLY', 'P80', 'P70', 'S3_P67_PABUF']:
        r = static['GLOBAL', sc]
        m = lambda k: f'{float(r[k])/1e6:.3f}'
        e = float(r['energy_pwh'])
        t.append([sc, m('compatible_area_km2'), f'{e:.3f}', f'{e/base-1:.1%}',
                  m('carbon_exposure'), m('biodiv_exposure')])
    results[1] = t

    variant = 'S2_new'
    pooled = {(r['variant'], int(r['radius_km'])): r for r in source('si_d06')}
    country = {(r['iso3'], r['variant'], int(r['radius_km'])): r for r in source('si_d10')}
    names = sorted(i for i, v, km in country if v == variant and km == 50)
    rates = lambda r: [f'{float(r[k]):.3f}' for k in ('ia', 'sfc', 'cl')] + [f"{1-float(r['ia']):.3f}"]
    t = [['variant', 'radius_km', 'matched', 'IA', 'SFC', 'CL', 'scarcity']]
    for v in [variant, 'S3_new', 'FIX_S3']:
        for km in RADII:
            n = sum(int(r['relocated']) for (_, var, dist), r in country.items() if var == v and dist == km)
            t.append([v, str(km), str(n)] + rates(pooled[v, km]))
    results[2] = t
    demand = lambda iso: int(country[iso, variant, 50]['units'])
    t = [['iso3', 'demand', 'IA', 'SFC', 'CL', 'scarcity']]
    for iso in sorted(names, key=demand, reverse=True)[:15]:
        t.append([iso, str(demand(iso))] + rates(country[iso, variant, 50]))
    results[3] = t

    t = [['group', 'SFC_5', 'IA_50', 'SFC_50', 'CL_50', 'SFC_100', 'share_of_gain']]
    def group(label, values, prefix=''):
        def value(km, key='sfc'):
            return float(values[km][prefix + key])
        share = (value(50) - value(5)) / (value(100) - value(1))
        cells = [value(5), value(50, 'ia'), value(50), value(50, 'cl'), value(100)]
        t.append([label] + [f'{x:.3f}' for x in cells] + [f'{share:.1%}'])

    weighted = source('si_d07')
    for v in [variant, 'S3_new']:
        for k in ['unweighted', 'potential_weighted']:
            group(v + '_' + k, {int(r['radius_km']): r for r in weighted if r['variant'] == v}, k + '_')
    for rows, key, labels in [
            (source('si_d09'), 'facility_type', ['solar', 'wind']),
            (read('evidence/D31_single_vs_multi_unit_global'), 'size_group', ['single_1', 'medium_2_4', 'large_5plus']),
            (read('evidence/D28_country_exclusion_global'), 'exclusion',
             ['excl_IND', 'excl_CHN', 'excl_IND_CHN', 'excl_IND_CHN_JPN_USA'])]:
        for label in labels:
            group(label, {int(r['radius_km']): r for r in rows if r['variant'] == variant and r[key] == label})
    results[4] = t

    def change(iso, km):
        a, b = (country[iso, v, km] for v in (variant, 'FIX_S3'))
        gap = int(a['relocated']) - int(b['relocated'])
        scarce = round(demand(iso) * float(a['ia'])) - round(demand(iso) * float(b['ia']))
        return gap, scarce, gap - scarce

    pairs = [i for i in names if (i, 'P80') in static and (i, 'S3_P67_PABUF') in static]
    x = {i: 1 - float(static[i, 'S3_P67_PABUF']['energy_pwh']) / float(static[i, 'P80']['energy_pwh']) for i in pairs}
    y = {i: change(i, 50)[0] / demand(i) for i in pairs}
    t = [['n', 'positive_loss', 'pearson', 'spearman', 'weighted_r', 'weighted_without_IND', 'weighted_without_IND_CHN']]
    for threshold in (1, 50):
        cohort = [i for i in pairs if demand(i) >= threshold]
        xx, yy = [x[i] for i in cohort], [y[i] for i in cohort]
        stats = [corr(xx, yy), corr(ranks(xx), ranks(yy))]
        for omit in [(), ('IND',), ('IND', 'CHN')]:
            keep = [i for i in cohort if i not in omit]
            stats.append(corr([x[i] for i in keep], [y[i] for i in keep], [demand(i) for i in keep]))
        t.append([str(len(xx)), str(sum(d > 0 for d in yy))] + [f'{v:.3f}' for v in stats])
    results[5] = t
    t = [['radius_km', 'sample', 'added_gap', 'added_scarcity', 'added_crowding', 'crowding_share']]
    for km in (50, 100):
        for label, keep in [('global', names), ('IND', ['IND']), ('without_IND', [i for i in names if i != 'IND'])]:
            a, b, c = map(sum, zip(*(change(i, km) for i in keep)))
            t.append([str(km), label, str(a), str(b), str(c), f'{c/a:.1%}'])
    results[6] = t
    frame = {(r['iso3'], r['protection_rule']): r for r in source('fig4_map_window')}
    t = [['iso3', 'national_reachable', 'national_shared', 'national_no_candidates', 'frame_S2', 'frame_FIX_S3']]
    for r in source('fig4_country_case'):
        if r['protection_rule'] == 'S2':
            iso = r['iso3']
            t.append([iso, r['reachable_cells'], r['cells_shared_by_2'], r['facilities_without_candidates']]
                     + [frame[iso, v]['candidate_cells'] for v in ['S2', 'FIX_S3']])
    results[7] = t
    windows = {(r['window_id'], r['capacity_rule']): r for r in source('s8_pv_window_two')}
    loc = {r['window_id']: float(r['window_mean_latitude_deg']) for r in read('cases/cases_window_capacity')}
    t = [['window', 'PV_count', 'median_cell_ha', 'S2_cell_pct', 'S2_area_pct', 'FIX_S3_cell_pct', 'FIX_S3_area_pct']]
    for win, k in windows:
        if k == 'baseline':
            r = windows[win, k]
            t.append([f"{r['country']} {loc[win]:.1f}", r['pv_facilities'], f"{float(r['median_pixel_area_ha']):.2f}"]
                     + [f'{100 * float(windows[win, model][col]):.1f}' for col in ('sfc_s2', 'sfc_fix_s3')
                        for model in ('baseline', 'area')])
    results[8] = t
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for index, table in derive(args.data).items():
        with (args.out / f'TableS{index}.csv').open('w', newline='', encoding='utf-8') as f:
            csv.writer(f).writerows(table)
        print(f'Table S{index} has {len(table) - 1} data rows')
