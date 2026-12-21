"""Independent article checks from aggregate CSV files (standard library only)."""
from pathlib import Path
from statistics import mean, median
import argparse
import csv
import math
import json
from collections import defaultdict


def verify(data):
    def rows(path):
        with (data / path).open(encoding='utf-8-sig', newline='') as f:
            return list(csv.DictReader(f))

    def table(name):
        return rows('tables/' + name + '.csv')

    def match(value, expected, name):
        if not math.isclose(value, expected, abs_tol=1e-8, rel_tol=1e-9):
            raise ValueError(f'{name} differs: {value} vs {expected}')

    report = {}
    country = table('si_d10_country_results')
    static = table('si_d03_static_scenarios_baseline')
    base, core, extended = 'BASE', 'P80', 'S3_P67_PABUF'
    p = {(x['iso3'], x['raw_scenario']): float(x['energy_pwh']) for x in static if x['pa'] == 'new'}
    global_p = [p['GLOBAL', s] for s in [base, core, extended]]
    for v,ref in zip(global_p,[379.36,304.22,242.13]):
        match(round(v,2),ref,'global potential')
    report['global_pwh'] = global_p
    report['global_contraction_pct'] = 100 * (1 - global_p[2] / global_p[1])
    fixed = {(x['iso3'], x['variant'], int(x['radius_km'])): x for x in country if x['variant'] in ['S2_new', 'FIX_S3']}
    isos = sorted({k[0] for k in fixed})
    match(len(isos),119,'number of S2 countries')
    pair = {x['iso3']: x for x in table('fig1_paired_country_50km')}
    if set(isos)-set(pair) != {'SGP','NCL'}:
        raise ValueError('Unexpected missing potential data')
    loss50 = {}
    for km in (1,5,10,20,50,100):
        deltas = {}
        for iso in isos:
            a,b = (fixed[iso, var, km] for var in ['S2_new', 'FIX_S3'])
            n = int(a['units'])
            match(n,int(b['units']),'fixed demand')
            match(int(a['facilities']),int(b['facilities']),'fixed facilities')
            matched = int(a['relocated']) - int(b['relocated'])
            scarce = round(n * float(a['ia'])) - round(n * float(b['ia']))
            comp = round(n * float(b['cl'])) - round(n * float(a['cl']))
            match(scarce + comp,matched, f'net gap, {iso} at {km} km')
            if min(matched,scarce) < 0:
                raise ValueError('A stricter rule cannot create additional candidates')
            deltas[iso] = (matched,scarce,comp,n)
            if km == 50 and iso in pair:
                r = pair[iso]
                q = 100 * (1-p[iso,extended]/p[iso,core])
                match(q, float(r['potential_contraction_pct']),iso+' contraction')
                for col,value in zip(['sfc_decline_pp','delta_scarcity_pp','delta_crowding_pp'],deltas[iso]):
                    match(value * 100/n,float(r[col]),iso+' '+col)
                loss50[iso] = (matched,scarce,comp,n,q,int(a['relocated']))
        pooled, ds, dc, total = map(sum,zip(*deltas.values()))
        il, _, ic, _ = deltas['IND']
        report[f'{km}km'] = dict(total=total, added_gap=pooled, scarcity=ds, crowding=dc,
                                   crowding_pct=100*dc/pooled, without_india_pct=100*(dc-ic)/(pooled-il),
                                   india_net_crowding_change=ic)
    for km,refs in [(50,(81831,37868,43963,53.7,29.0)),(100,(82619,24179,58440,70.7,41.6))]:
        d=report[f'{km}km']
        for key,ref in zip(['added_gap','scarcity','crowding','crowding_pct','without_india_pct'],refs):
            match(round(d[key],1),ref,key)
    a=list(loss50.values())
    stats=dict(zero_loss=sum(x[0]==0 for x in a), ceiling_both=sum(x[0]==0 and x[5]==x[3] for x in a),
        median_contraction_zero=median(x[4] for x in a if x[0]==0), scarcity_greater=sum(x[0]>0 and x[1]>x[2] for x in a),
        crowding_greater=sum(x[0]>0 and x[2]>x[1] for x in a),
        equal_country_crowding_share=100*mean(x[2]/x[3] for x in a)/mean(x[0]/x[3] for x in a),
        india_share_of_net_crowding=100*loss50['IND'][2]/report['50km']['crowding'])
    for (key,value),ref in zip(stats.items(),[69,68,57.2,33,15,31.1,83.7]):
        match(round(value,1),ref,key)
    report['countries_50km']=stats
    # Average replicates within each country first. Countries do not all have the same replicate count.
    groups=defaultdict(list)
    fallback=[]
    for x in rows('evidence/D13_null_results.csv'):
        if x['radius_km']!='50':continue
        groups[x['model'],x['iso3']].append(x)
        if x['model']=='N2' and x['n2_cluster_success']:
            fallback.append(x)
    active=[x for x in fallback if float(x['n2_cluster_success'])<1]
    counts=[len(fallback),len(active),len({x['iso3']for x in active})]
    if counts!=[5483,2050,33]:raise ValueError(counts)
    report['group_translation_records']=counts
    for summ in table('si_d14_null_scale_reversal_summary'):
        if summ['radius_km']!='50':continue
        model=summ['model'];blocks=[g for (m,c),g in groups.items() if m==model]
        match(len(blocks),63,'null comparison countries')
        weight=sum(int(g[0]['units']) for g in blocks)
        match(weight,212882,'null comparison units')
        for key in ['ia','sfc']:
            value=sum(int(g[0]['units'])*mean(float(x[key]) for x in g)for g in blocks)/weight
            match(value,float(summ['weighted_'+key]),model+' '+key)
            report['comparison_50km_'+model+'_'+key]=value
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,required=True,help='Zenodo/data directory')
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    text=json.dumps(verify(args.data),indent=2)
    if args.out:args.out.write_text(text+'\n',encoding='utf8')
    print(text)
