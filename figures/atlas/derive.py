"""Recreate the ten numerical exports for the national comparison, distributions and fixed cohort."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

RADII = [1,5,10,20,50,100]
KEYS = ['demand','gap','scarcity','crowding']
TOP_COUNTRIES = 10

def read_data(data_dir: Path) -> pd.DataFrame:
    path = data_dir / "tables" / "fig1_paired_country_50km.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Paired country table not found: {path}")
    df = pd.read_csv(path)
    expected = {"iso3", "in_paired_cohort_117", "s2_potential_twh_per_yr",
                "s3_potential_twh_per_yr", "potential_contraction_pct",
                "s2_sfc_50km", "fix_s3_sfc_50km", "sfc_decline_pp",
                "zero_decline", "dominant_mechanism"}
    missing = sorted(expected - set(df.columns))
    if missing:
        raise ValueError(f"Paired table missing columns: {missing}")
    df = df.loc[df["in_paired_cohort_117"].astype(str).str.lower().eq("true")].copy()
    if len(df) != 117 or df.iso3.nunique() != 117:
        raise ValueError(f"Expected 117 unique paired ISO3 keys, found {len(df)} rows / {df.iso3.nunique()} keys")
    numeric = ["s2_potential_twh_per_yr", "s3_potential_twh_per_yr", "potential_contraction_pct",
               "s2_sfc_50km", "fix_s3_sfc_50km", "sfc_decline_pp"]
    if df[numeric].isna().any().any():
        raise ValueError("Paired cohort contains missing numeric observations")
    recomputed_potential = 100 * (1 - df.s3_potential_twh_per_yr / df.s2_potential_twh_per_yr)
    recomputed_sfc = 100 * (df.s2_sfc_50km - df.fix_s3_sfc_50km)
    if not np.allclose(recomputed_potential, df.potential_contraction_pct, atol=2e-7, rtol=0):
        raise ValueError("Potential contraction column fails S2 to S3 identity")
    if not np.allclose(recomputed_sfc, df.sfc_decline_pp, atol=2e-7, rtol=0):
        raise ValueError("SFC decline column fails S2_new to FIX_S3 identity")
    zero_flag = df.zero_decline.astype(str).str.lower().eq("true")
    if not np.array_equal(zero_flag.to_numpy(), np.isclose(df.sfc_decline_pp.to_numpy(), 0, atol=1e-12)):
        raise ValueError("zero_decline flag does not equal exact zero SFC decline")
    if zero_flag.sum() != 69 or (~zero_flag).sum() != 48:
        raise ValueError(f"Expected 69 zero and 48 positive declines, found {zero_flag.sum()} and {(~zero_flag).sum()}")
    if (df.potential_contraction_pct < -1e-7).any() or (df.sfc_decline_pp < -1e-7).any():
        raise ValueError("Observed contraction/decrement contains a negative value")
    return df.sort_values("iso3").reset_index(drop=True)

def _read_inputs(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = {
        "global": data_dir / "tables" / "fig2_sfc_curves_global_s2.csv",
        "country": data_dir / "supplement" / "country_results.csv",
        "null": data_dir / "evidence" / "D13_null_results.csv",
    }
    missing = [str(p) for p in paths.values() if not p.is_file()]
    if missing:
        raise FileNotFoundError("Required input file(s) missing: " + ", ".join(missing))
    global_df = pd.read_csv(paths["global"])
    country_df = pd.read_csv(paths["country"])
    null_df = pd.read_csv(paths["null"])
    return global_df, country_df, null_df

def _prepare(global_df: pd.DataFrame, country_df: pd.DataFrame,
             null_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    g = global_df[(global_df["scenario"] == "S2") &
                  (global_df["variant"] == "S2_new")].copy()
    g = g.sort_values("radius_km")
    if g["radius_km"].astype(int).tolist() != RADII:
        raise ValueError("Global S2 table must contain the six radii 1, 5, 10, 20, 50, 100 km exactly once")
    for col in ("sfc", "ia", "cl"):
        if not np.isfinite(pd.to_numeric(g[col], errors="coerce")).all():
            raise ValueError(f"Non-finite values in global {col}")
    residual = (g["ia"].astype(float) - g["sfc"].astype(float) - g["cl"].astype(float)).abs()
    if float(residual.max()) > 1e-10:
        raise ValueError("Global table violates IA = SFC + CL")

    c = country_df[(country_df["variant"] == "S2_new") &
                   (country_df["radius_km"].astype(int).isin(RADII))].copy()
    c["sfc"] = pd.to_numeric(c["sfc"], errors="coerce")
    c["ia"] = pd.to_numeric(c["ia"], errors="coerce")
    c["cl"] = pd.to_numeric(c["cl"], errors="coerce")
    if c.duplicated(["iso3", "radius_km"]).any():
        raise ValueError("Country table has duplicate S2 country-radius rows")
    if len(c) != 119 * len(RADII):
        raise ValueError(f"Expected 119 S2 countries at each radius (714 rows), found {len(c)}")
    # The denominator is each country's unmatched demand, (1 - SFC). Fully
    # matched countries have a mathematically undefined 0/0 ratio and are
    # omitted at that radius only. Zero CL with positive unmatched demand stays.
    denom = 1.0 - c["sfc"]
    c["unmatched_share_pct"] = denom * 100.0
    c["crowding_of_unmatched_pct"] = np.where(
        denom > 1e-12, c["cl"] / denom * 100.0, np.nan
    )
    c["ratio_defined"] = denom > 1e-12
    if ((c.loc[c["ratio_defined"], "crowding_of_unmatched_pct"] < -1e-8) |
        (c.loc[c["ratio_defined"], "crowding_of_unmatched_pct"] > 100 + 1e-8)).any():
        raise ValueError("Country crowding share falls outside 0–100%; check source or denominator")

    n = null_df[(null_df["variant"] == "S2_new") &
                (null_df["radius_km"].astype(int) == 50) &
                (null_df["model"].isin(["real", "N1", "N2"]))].copy()
    n["units"] = pd.to_numeric(n["units"], errors="raise").astype(int)
    n["sfc"] = pd.to_numeric(n["sfc"], errors="raise")
    n["ia"] = pd.to_numeric(n["ia"], errors="raise")
    n["cl"] = n["ia"] - n["sfc"]
    if n.empty or n["iso3"].nunique() != 63:
        raise ValueError("D13 null evidence must include all 63 countries at 50 km")
    real = n[n["model"] == "real"]
    if real["iso3"].duplicated().any() or len(real) != 63:
        raise ValueError("Expected one real 50 km observation for each of 63 countries")
    country_units = real[["iso3", "units"]].drop_duplicates()
    chosen = country_units.sort_values(["units", "iso3"], ascending=[False, True]).head(TOP_COUNTRIES)["iso3"].tolist()
    n = n[n["iso3"].isin(chosen)].copy()
    return g, c, n, pd.DataFrame({"iso3": chosen, "rank_by_S2_units": range(1, len(chosen) + 1)})

def _write_derived_data(out_data: Path, g: pd.DataFrame, c: pd.DataFrame,
                        n: pd.DataFrame, top: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    out_data.mkdir(parents=True, exist_ok=True)
    global_out = g[["scenario", "variant", "radius_km", "countries", "facilities",
                    "demand_units_100m", "sfc", "ia", "cl"]].copy()
    global_out["joint_matching_gap_pp"] = (global_out["ia"] - global_out["sfc"]) * 100
    global_out.to_csv(out_data / "Fig2_global_S2_curve_data.csv", index=False, float_format="%.10g")

    country_out = c[["iso3", "radius_km", "facilities", "units", "sfc", "ia", "cl",
                     "unmatched_share_pct", "crowding_of_unmatched_pct", "ratio_defined"]].copy()
    country_out = country_out.sort_values(["radius_km", "iso3"])
    country_out.to_csv(out_data / "Fig2_country_boxplot_data.csv", index=False, float_format="%.10g")
    box_summary = []
    for radius in RADII:
        vals = country_out.loc[(country_out.radius_km == radius) & country_out.ratio_defined,
                               "crowding_of_unmatched_pct"].to_numpy(float)
        q1, median, q3 = np.percentile(vals, [25, 50, 75], method="linear")
        box_summary.append({"radius_km": radius, "n_countries_defined": len(vals),
                            "n_zero_crowding": int(np.count_nonzero(np.isclose(vals, 0))),
                            "q1_pct": q1, "median_pct": median, "q3_pct": q3,
                            "min_pct": float(np.min(vals)), "max_pct": float(np.max(vals))})
    box_stats = pd.DataFrame(box_summary)
    box_stats.to_csv(out_data / "Fig2_country_boxplot_summary.csv", index=False, float_format="%.10g")

    top_order = dict(zip(top["iso3"], top["rank_by_S2_units"]))
    n["rank_by_S2_units"] = n["iso3"].map(top_order).astype(int)
    nout = n[["iso3", "rank_by_S2_units", "units", "model", "rep", "radius_km", "sfc", "ia", "cl"]]
    nout = nout.sort_values(["rank_by_S2_units", "model", "rep"])
    nout.to_csv(out_data / "Fig2_top10_country_null_replicates_50km.csv", index=False, float_format="%.10g")
    summaries = []
    for rank, iso3 in enumerate(top["iso3"], start=1):
        sub = nout[nout.iso3 == iso3]
        u = int(sub["units"].iloc[0])
        observed = sub[sub.model == "real"]["cl"].to_numpy(float)
        if len(observed) != 1:
            raise ValueError(f"Expected one observed real layout for {iso3}")
        summaries.append({"iso3": iso3, "rank_by_S2_units": rank, "units": u,
                          "model": "real", "n_replicates": 1,
                          "mean_cl_pct": observed[0] * 100, "sample_sd_cl_pp": np.nan,
                          "lower_mean_minus_sd_pct": np.nan, "upper_mean_plus_sd_pct": np.nan})
        for model in ("N1", "N2"):
            vals = sub[sub.model == model]["cl"].to_numpy(float)
            if len(vals) not in (19, 99):
                raise ValueError(f"Unexpected replicate count {len(vals)} for {iso3} {model}; expected 19 or 99")
            mean = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            summaries.append({"iso3": iso3, "rank_by_S2_units": rank, "units": u,
                              "model": model, "n_replicates": len(vals),
                              "mean_cl_pct": mean * 100, "sample_sd_cl_pp": sd * 100,
                              "lower_mean_minus_sd_pct": (mean - sd) * 100,
                              "upper_mean_plus_sd_pct": (mean + sd) * 100})
    null_stats = pd.DataFrame(summaries)
    null_stats.to_csv(out_data / "Fig2_top10_country_null_summary_50km.csv", index=False, float_format="%.10g")
    top.to_csv(out_data / "Fig2_top10_country_selection.csv", index=False)
    return box_stats, null_stats

def derive(data: Path):
    rows = pd.read_csv(data / 'tables/fig3_country_fixed_queue_six_radii.csv')
    g = pd.read_csv(data / 'core/fig3_radius_decomposition.csv').sort_values('radius_km')
    assert g.radius_km.tolist() == RADII
    assert not rows.duplicated(['iso3', 'radius_km']).any()
    assert rows.groupby('iso3').size().eq(6).all() and rows.iso3.nunique() == 119
    assert rows.groupby('iso3').s2_units_100m.nunique().eq(1).all()
    rows['demand'] = rows.s2_units_100m.astype(int)
    rows['gap'] = rows.s2_relocated - rows.fix_s3_relocated
    rows['scarcity'] = (rows.demand * rows.s2_ia).round().astype(int) - (rows.demand * rows.fix_s3_ia).round().astype(int)
    rows['crowding'] = (rows.demand * rows.fix_s3_cl).round().astype(int) - (rows.demand * rows.s2_cl).round().astype(int)
    assert rows.gap.ge(0).all() and rows.scarcity.ge(0).all()
    assert (rows.gap == rows.scarcity + rows.crowding).all()
    assert rows.groupby('radius_km').size().to_dict() == {k:119 for k in RADII}
    for r in g.itertuples():
        a = rows.loc[rows.radius_km == r.radius_km]
        ex = a.loc[a.iso3 != 'IND']
        paired = a.loc[a.in_paired_cohort_117]
        assert len(paired) == 117 and a.demand.sum() == 213874
        assert np.allclose([a.gap.sum(), a.scarcity.sum(), a.crowding.sum()],
                           np.array([r.delta_sfc_pp, r.delta_scarcity_pp, r.delta_crowding_pp]) * 213874 / 100, rtol=0, atol=1e-6)
        assert np.allclose([r.crowding_share_of_increment_pct, r.crowding_share_of_increment_pct_excl_india,
                            r.paired117_equal_weight_crowding_share_pct], 100 * np.array([
                                a.crowding.sum()/a.gap.sum(), ex.crowding.sum()/ex.gap.sum(),
                                (paired.crowding/paired.demand).sum() / (paired.gap/paired.demand).sum()
                            ]), rtol=0, atol=1e-8)
    z = rows.loc[rows.radius_km == 50, ['iso3'] + KEYS].set_index('iso3').copy()
    assert not ((z.gap > 0) & (z.scarcity == z.crowding)).any()
    z['larger_increment'] = np.select([z.gap == 0, z.scarcity > z.crowding], ['no_loss', 'scarcity'], default='crowding')
    assert z.larger_increment.value_counts().to_dict() == {'no_loss': 71, 'scarcity': 33, 'crowding': 15}
    counts = z[KEYS].sort_values('gap', ascending=False)
    ranked = counts.iloc[:5].copy()
    ranked.loc['Others'] = counts.iloc[5:].sum(axis=0)
    assert ranked.sum().tolist() == [213874,81831,37868,43963]
    shares = ranked.div(counts.sum(), axis=1) * 100
    assert np.allclose(shares.sum(), 100) and (shares >= 0).all().all()
    return g, z, ranked, shares

def export(data,out_dir):
    out_dir.mkdir(exist_ok=True,parents=True)
    df=read_data(data)
    display = df.copy()
    display["map_state"] = np.where(display.sfc_decline_pp.eq(0), "zero_sfc_decline", "positive_sfc_decline")
    display["map_join_key"] = display.iso3.replace({"KOS": "XKX"})
    display["s2_new_sfc_50km_pct"] = 100 * display.s2_sfc_50km
    display["fix_s3_sfc_50km_pct"] = 100 * display.fix_s3_sfc_50km
    display.to_csv(out_dir/'fig1_display_data.csv',index=False,float_format='%.10g')
    _write_derived_data(out_dir,*_prepare(*_read_inputs(data)))
    g,z,ranked,shares=derive(data)
    for stem,table in [('fig3_mechanism_50km',z),('fig3_country_groups_50km',ranked),('fig3_global_shares_50km',shares)]:
        table.to_csv(out_dir/(stem+'.csv'),index_label='iso3',lineterminator=chr(10))
    for file in sorted((data/'revision').glob('*.csv')):
        pd.testing.assert_frame_equal(pd.read_csv(file),pd.read_csv(out_dir/file.name),check_exact=False,rtol=1e-9,atol=1e-10)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('data','out'):parser.add_argument('--'+key,type=Path,required=True)
    args=parser.parse_args()
    export(args.data,args.out)
