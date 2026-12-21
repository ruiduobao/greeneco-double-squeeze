"""Recompute the country and window summaries behind the geographic atlas, without site records."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def compute(data):
    def load(file):
        return pd.read_csv(data / (file+'.csv'))

    def grouped(v,ends):
        values=np.asarray(v)
        return np.where(pd.notna(values),np.searchsorted(ends,values,side='left'),-1)

    def core(t):
        return t[(t.variant=='S2_new') & (t.radius_km==50)].set_index('iso3',verify_integrity=True).sort_index()

    tables={}
    d=load('revision/fig1_display_data').set_index('iso3',verify_integrity=True)
    u=d.potential_contraction_pct;v=d.sfc_decline_pp
    a=pd.DataFrame({'national_pct':u,'matching_loss_pp':v,'column':np.digitize(u,[25,75])+1,
                    'row_from_bottom':np.select([v.eq(0),v.lt(25)],[1,2],3),
                    'core_match_pct':100*d.s2_sfc_50km,'fixed_match_pct':100*d.fix_s3_sfc_50km,
                    'panel_c':d.index.isin('CHN ESP BRA DEU IND GBR JPN ZAF'.split())})
    counts=a.groupby(['row_from_bottom','column']).size().rename('countries').reset_index()
    assert counts.countries.tolist()==[15,27,27,3,11,12,2,5,15] and a.panel_c.sum()==8
    assert np.allclose(a.core_match_pct-a.fixed_match_pct,a.matching_loss_pp,atol=1e-7)
    tables['Fig1_pairs']=a.reset_index();tables['Fig1_key']=counts
    all_countries=load('tables/si_d10_country_results');base=core(all_countries)
    assert len(base)==119 and base.units.sum()==213874
    q=load('revision/Fig2_country_boxplot_data').query('radius_km==50').set_index('iso3').loc[base.index]
    assert np.allclose(q.cl,base.ia-base.sfc,atol=1e-9)
    tables['Fig2_competition']=pd.DataFrame({'cl_pct':100*q.cl,'class':grouped(100*q.cl,[0,2,5,10,20]),
                                           'unmatched_units':base.units-base.relocated}).reset_index()
    z=load('revision/fig3_mechanism_50km').set_index('iso3').loc[base.index]
    fixed=all_countries[(all_countries.variant=='FIX_S3')&(all_countries.radius_km==50)].set_index('iso3').loc[base.index]
    assert (base.relocated-fixed.relocated).eq(z.gap).all() and z.gap.sum()==81831
    assert np.allclose((base.ia-fixed.ia)*base.units,z.scarcity,atol=1e-5)
    assert (z.scarcity+z.crowding==z.gap).all() and (z.gap>0).sum()==48
    tables['Fig3_symbols']=z.assign(marker_size_pt2=z.gap*.0038).reset_index()
    z=load('cases/cases_country_summary');w=load('cases/cases_map_window_summary')
    x=z[['iso3','protection_rule','units','published_sfc','crowding','scarcity']].merge(
        w[['iso3','protection_rule','facilities_classified_total','candidate_cells','facilities_per_cell_max']],validate='1:1')
    assert len(x)==6 and np.allclose(x.published_sfc+x.crowding+x.scarcity,1)
    assert sorted(x.candidate_cells)==[0,10,49,1047,114798,120972]
    tables['Fig4_country_and_window']=x
    z=load('evidence/S1_plot_data_country');a=z[['iso3','cut_s2_pct','bio_rel_s2_pct']].copy()
    for col in a.columns[1:]:
        assert a[col].count()==135
        a[col+'_class']=grouped(a[col],[0,10,25,50,75])
    tables['FigS1_baseline']=a
    z=load('evidence/S2_b_source');assert z.solar_units.sum()==153029 and z.wind_units.sum()==60845
    tables['FigS2_latitude']=z.assign(demand_units=z.solar_units+z.wind_units)
    v=base.mean_km;assert v.notna().eq(base.relocated.gt(0)).all() and v.count()==117
    tables['FigS3_distance']=pd.DataFrame({'matched_units':base.relocated,'mean_km':v,'class':grouped(v,[1,2,5,10,20])}).reset_index()
    z=core(load('supplement/paired_k_truncation_all'));v=z.exact_minus_greedy_pp
    assert (v==0).sum()==87 and np.allclose(100*(z.sfc-z.greedy_k30),v)
    tables['FigS4_gain']=pd.DataFrame({'gain_pp':v,'class':grouped(v,[0,1,5,10,20])}).reset_index()
    z=load('supplement/capacity_weighted_sfc_by_country').query('radius_km==50');v=z.delta_sfc_pp
    assert len(z)==271 and np.allclose(100*(z.potential_weighted_sfc-z.unweighted_sfc),v)
    a=z[['iso3','variant','n_total','delta_sfc_pp']].copy()
    a['signed_class']=(np.sign(v)*(1+grouped(v.abs(),[.5,1,3]))).astype(int)
    eligible=a.loc[(a.variant=='S2_new')&(a.n_total>=200),'iso3']
    largest=v.abs().groupby(a.iso3).max().loc[eligible].nlargest(12).index
    tables['FigS5_weights']=a.assign(panel_d=a.iso3.isin(largest))
    z=load('supplement/energy_threshold_sensitivity')
    assert len(z)==36 and (z.n_relocated+z.units_no_sink_in_radius+z.units_energy_below_floor+z.units_crowding_competition==z.n_units).all()
    a=z[['iso3','radius_km','energy_keep','n_units']].copy()
    for k,col in zip(['matched','no_land','energy','competition'],['n_relocated','units_no_sink_in_radius','units_energy_below_floor','units_crowding_competition']):
        a[k+'_pct']=100*z[col]/z.n_units
    tables['FigS6_thresholds']=a
    z=load('atlas/S7_map').set_index('iso3_join',verify_integrity=True)
    assert z.sfc.notna().sum()==119 and (z.sfc==1).sum()==90 and (z.fac_all==0).sum()==63
    assert np.allclose(z.loc[base.index,'sfc'],base.sfc)
    state=np.select([z.fac_all.eq(0),z.sfc.isna(),z.sfc.eq(0),z.sfc.eq(1)],['no_record','zero_conflict','zero_match','full_match'],'partial')
    tables['FigS7_states']=z.assign(state=state).reset_index()
    z=load('cases/cases_window_capacity');used=load('cases/cases_window_selection').query("status=='used'")
    assert len(used)==6 and len(z)==12 and set(used.window_id)==set(z.window_id)
    a=z.pivot(index='window_id',columns='capacity_rule',values=['sfc_s2','sfc_fix_s3'])
    assert np.allclose(z.added_scarcity_pp+z.added_crowding_pp,z.added_gap_pp)
    tables['FigS8_area_effect']=pd.DataFrame({k+'_area_minus_baseline_pp':100*(a[k].area-a[k].baseline) for k in ['sfc_s2','sfc_fix_s3']}).reset_index()
    n=load('evidence/D13_null_results').query('radius_km==50')
    r=n[n.model=='real'].set_index('iso3');g=n[n.model=='N1'].groupby('iso3').sfc
    t=pd.DataFrame({'observed_sfc':r.sfc,'observed_cl':r.ia-r.sfc,'n1_mean':g.mean(),'p05':g.quantile(.05),'p95':g.quantile(.95),'replicates':g.size()})
    t['below_p05']=t.observed_sfc<t.p05
    flags=load('evidence/S9_panel_d').set_index('iso3');assert len(t)==63 and set(t.index[t.below_p05])==set(flags.index) and len(flags)==14
    for k in ['p05','p95','n1_mean']:assert np.allclose(t.loc[flags.index,k],flags[k])
    t['obs_minus_n1_pp']=100*(t.observed_sfc-t.n1_mean)
    t['signed_class']=(np.sign(t.obs_minus_n1_pp)*(1+grouped(t.obs_minus_n1_pp.abs(),[5,15]))).astype(int)
    tables['FigS9_permutations']=t.reset_index()
    return tables


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    opt=p.parse_args();tables=compute(opt.data);opt.out.mkdir(exist_ok=True,parents=True)
    for name,table in tables.items():
        table.to_csv(opt.out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
        print(name,len(table))


if __name__=='__main__':main()
