"""Supplementary figures S6 to S9 for the portable atlas renderer."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
import cartography as carto
from pyproj import Transformer
from matplotlib.lines import Line2D

from layout import *


# Fig. S6. Values are proportions in the source tables; all displayed values
# are derived from the archived integer demand counts.
S6_ISOS = ["DEU", "SWE", "ESP", "VNM", "JPN", "KOR"]
S6_NAMES = {"DEU": "Germany", "SWE": "Sweden", "ESP": "Spain",
            "VNM": "Viet Nam", "JPN": "Japan", "KOR": "South Korea"}
S6_ALPHAS = [0.70, 0.80, 0.90]
S6_ALPHA_STYLE = [(TEAL, "o"), (CORE, "s"), (EXT, "D")]
S6_COMPONENTS = [
    ("units_no_sink_in_radius", "No eligible land", "#c8d1d5"),
    ("units_energy_below_floor", "Energy threshold", FIX),
    ("units_crowding_competition", "Competition loss", CROWD),
    ("n_relocated", "Matched", TEAL),
]


def _source(opt, rel):
    path = opt.data / rel
    if not path.is_file():
        raise FileNotFoundError(f"Required figure source is missing: {path}")
    return pd.read_csv(path)


def _s6_data(opt):
    df = _source(opt, "supplement/energy_threshold_sensitivity.csv")
    df = df.loc[df.variant.eq("S2_new") & df.iso3.isin(S6_ISOS)].copy()
    if len(df) != 36 or df.duplicated(["iso3", "radius_km", "energy_keep"]).any():
        raise ValueError("S6 source must have six countries, two radii and three energy floors")
    if set(df.radius_km) != {5, 50} or set(df.energy_keep) != set(S6_ALPHAS):
        raise ValueError("S6 source does not contain the expected radii or energy floors")
    demand = df.n_units.to_numpy(float)
    parts = df[["units_no_sink_in_radius", "units_energy_below_floor",
                "units_crowding_competition", "n_relocated"]].to_numpy(float)
    if not np.array_equal(parts.sum(axis=1), df.n_units.to_numpy()):
        raise ValueError("S6 archived demand counts do not form a complete partition")
    df["sfc_pct"] = 100 * df.n_relocated / demand
    for field, _, _ in S6_COMPONENTS:
        df[field + "_pct"] = 100 * df[field] / demand
    return df


def _s6_rows(df, radius):
    # 两侧按相同的国家和能源门槛排列，中心与每个子行均对齐。
    order = pd.MultiIndex.from_product([S6_ISOS, S6_ALPHAS], names=['iso3', 'energy_keep'])
    rows = df.loc[df.radius_km.eq(radius)].set_index(['iso3', 'energy_keep']).loc[order].reset_index()
    y = np.repeat(np.arange(6), 3) + np.tile([-.285, 0, .285], 6)
    return rows, y


def _s6_sfc_panel(p, df, key, radius, x, y, w, h):
    ax = p.panel(key, f'Joint matching at {radius} km', x, y, w, h, head=x-16, base=y-4.3)
    rows, yy = _s6_rows(df, radius)
    clean_table(ax, [S6_NAMES[k] for k in S6_ISOS])
    ax.set(xlim=(-3, 103), ylim=(5.5, -.5), xticks=[0, 25, 50, 75, 100], xlabel='Joint matching rate (%)')
    for i in range(6):
        sl = slice(3*i, 3*i+3)
        ax.plot(rows.sfc_pct.iloc[sl], yy[sl], color='#94a6af', lw=.85, zorder=1)
    for alpha, (color, marker) in zip(S6_ALPHAS, S6_ALPHA_STYLE):
        mask = rows.energy_keep.eq(alpha)
        ax.scatter(rows.sfc_pct[mask], yy[mask], marker=marker, s=19, facecolor=color,
                   edgecolor='white', linewidth=.5, zorder=4)
    ax.set_axisbelow(True)
    soft_grid(ax, 'x')
    return ax


def _s6_partition_panel(p, df, key, radius, x, y, w, h):
    ax = p.panel(key, f'Demand partition at {radius} km', x, y, w, h, head=x-11, base=y-4.3)
    rows, yy = _s6_rows(df, radius)
    left = np.zeros(len(rows))
    for col, _, color in S6_COMPONENTS:
        vals = rows[col + '_pct'].to_numpy()
        ax.barh(yy, vals, left=left, height=.221, color=color, edgecolor='none', zorder=2)
        left += vals
    assert np.allclose(left, 100)
    ax.set(xlim=(0, 100), ylim=(5.5, -.5), yticks=yy, yticklabels=[f'{a:.0%}' for a in rows.energy_keep],
           xticks=[0, 25, 50, 75, 100], xlabel='Share of demand (%)')
    ax.tick_params(axis='y', length=0, pad=2.5, labelsize=6.25)
    for i, name in enumerate(S6_ISOS):
        txt(ax, -12.7, i, name, 6.85, INK, 'right', 'bold')
    for tick in ax.get_yticklabels()[1::3]:
        tick.set_color(CORE)
        tick.set_weight('bold')
    ax.spines['left'].set_visible(False)
    return ax


def figS6(opt):
    df = _s6_data(opt)
    p = Plate('FigS6',198)
    by = df.pivot(index='iso3',columns=['radius_km','energy_keep'],values='sfc_pct').loc[S6_ISOS]
    delta = {r: by[r,.7]-by[r,.9] for r in (5,50)}
    pal=['#afd7d4','#ffe4a5','#efae53','#d36529','#8f3047']
    for j, (title, bounds, codes) in enumerate([('Europe',(-12,35,27,71),S6_ISOS[:3]),('Asia',(97,7,149,47),S6_ISOS[3:])]):
        x=2+63*j
        a=p.panel('ab'[j],title+' at 5 km',x,7,50,39,base=3)
        region(a,opt.data,bounds,classes(delta[5].loc[codes],[0,.5,2,5],pal),fill=NO,water=OCEAN)
    p.key(3,50,79,pal,['0','(0, 0.5]','(0.5, 2]','(2, 5]','>5'],extra=[swatch('Not tested',NO)])
    b=p.panel('c','Loss from 70% to 90%',128,7,50,39,head=119,base=3)
    clean_table(b,S6_ISOS);b.set(xlim=(-.45,11.4),xlabel='Joint matching loss (pp)',xticks=[0,2,4,6,8,10])
    assert all(value.between(0,10).all() for value in delta.values())
    b.hlines(np.arange(6),delta[5],delta[50],lw=1.55,color='#9fadb6')
    for i,code in enumerate(S6_ISOS):
        x=max(delta[5][code], delta[50][code])
        txt(b,x+.53,i,f'{delta[5][code]:.2f}',6.9,DARK_ORANGE,'left','bold')
    for r,mark,col,size in [(5,'o',DARK_ORANGE,30),(50,'s',CORE,12)]:
        b.scatter(delta[r],np.arange(6),s=size,marker=mark,fc=col,ec='white',lw=.5,zorder=3)
    p.legend(159,3.1,[point('5 km',DARK_ORANGE),point('50 km',CORE,'s')],sz=6.5,gap=.78,loc='center left')
    p.text(2,59.8,'Loss at 5 km (pp)',7.05,weight='bold')
    p.text(40.5,59.8,'Energy floor',7,SUB,weight='bold')
    p.legend(76,59.8,[point(f'{v:.0%}',c,m) for v,(c,m) in zip(S6_ALPHAS,S6_ALPHA_STYLE)],sz=7.1)
    p.legend(108,59.2,[swatch(n,c)for _,n,c in S6_COMPONENTS],ncol=2,sz=6.6,gap=.7,loc='center left')
    for j,r in enumerate([50,5]):
        _s6_sfc_panel(p,df,'df'[j],r,18,71+j*65,66.5,50)
        _s6_partition_panel(p,df,'eg'[j],r,105,71+j*65,73,50)
    p.compare(['abc','de','fg'],['df','eg'])
    return p


# Fig. S7. The Natural Earth statistical code table is the public join spine.
S7_COLORS = ["#C25458", "#DF8A6B", "#ECC796", "#8FBEB7", "#5BA49C",
             "#2A6192", "#DFE5EC", "#F3F5F8"]
S7_LABELS = ["<25", "25 to <50", "50 to <75", "75 to <90", "90 to <100", "100"]
S7_ZERO_ISOS = ("NCL", "SGP")
S7_FRAMES = {
    "c": {"title": "Western Europe", "display": [-16.89514678092085, 36.0, 21.395146780920854, 53.5],
          "selection": [-14.0, 36.0, 18.5, 53.5], "lon": [-10, 0, 10], "lat": [40, 45, 50],
          "scale": 300, "bar": [[15.905253024564484, 37.301394013360316], [19.28918063501956, 37.301394013360316]]},
    "d": {"title": "South America", "display": [-92.4874408402127, -57.5, -22.01255915978729, 13.5],
          "selection": [-82.5, -57.5, -32.0, 13.5], "lon": [-80, -60, -40], "lat": [-50, -20, 10],
          "scale": 1000, "bar": [[-45.91522864649967, -54.44572083599787], [-30.469544961438338, -54.44572083599787]]},
    "e": {"title": "South Asia and western China", "display": [47.196676345350035, 7.0, 107.5, 42.0],
          "selection": [47.196676345350035, 7.0, 107.5, 42.0], "lon": [60, 80, 100], "lat": [10, 20, 30, 40],
          "scale": 400, "bar": [[99.63550014076797, 9.533689795246007], [103.2787673441745, 9.533689795246007]]},
    "f": {"title": "Japan and Korea", "display": [121.76345609802709, 30.8, 149.53654390197286, 45.0],
          "selection": [121.8, 30.8, 149.5, 45.0], "lon": [130, 140], "lat": [35, 40],
          "scale": 250, "bar": [[145.36881137862298, 31.805894356022048], [148.00902407275584, 31.805894356022048]]},
}
S7_STATUS = [
    ("Fully matched facility", "o", TEAL),
    ("Partly or wholly unmatched, no scarcity", "^", CROWD),
    ("Any independent scarcity", "s", SCARCE),
]


def _s7_table(opt):
    d = _source(opt, "atlas/S7_map.csv")
    expected = {"iso3_join", "fac_all", "sfc", "map_category"}
    if set(d.columns) != expected or d.iso3_join.duplicated().any():
        raise ValueError("S7 public map must contain the four unique keyed columns")
    assert len(d)==251 and d.map_category.notna().all()
    if not set(d.map_category.astype(int)).issubset(set(range(8))):
        raise ValueError("S7 map category is outside the published 0 to 7 scheme")
    d["iso3_join"] = d.iso3_join.replace({"KOS": "XKX"})
    if d.iso3_join.duplicated().any():
        raise ValueError("S7 ISO3 normalization produced duplicate statistical keys")
    # Category 0 includes both zero and positive values below 25 percent.
    # Keep the observed zero-SFC countries identifiable with an overprint.
    zero = d.sfc.eq(0) & d.fac_all.gt(0)
    if set(d.loc[zero, "iso3_join"]) != set(S7_ZERO_ISOS):
        raise ValueError("S7 exact-zero SFC observations differ from the published map")
    return d, zero


def _s7_globe(p, ax, opt, table, zero):
    colors = dict(zip(table.iso3_join, table.map_category.map(lambda i: S7_COLORS[int(i)])))
    world(ax,opt.data,colors,default=NO,grid=False)
    for code in table.loc[zero,'iso3_join']:
        x,y=xy(code,opt.data)
        ax.scatter(x,y,s=26,fc='none',ec=INK,lw=1,zorder=10)
    if opt.private:
        boxes={k:v['selection' if k=='d' else 'display'] for k,v in S7_FRAMES.items()}
        tones=[CORE,EXT,TEAL,FIX]
        locators(ax,boxes,tones)
        for (letter,bounds),col,(lon,lat) in zip(boxes.items(),tones,[(-35,45),(-108,-17),(69,-13),(164,40)]):
            w,s,e,n=bounds
            ax.annotate(letter,TR.transform(np.clip(lon,w,e),np.clip(lat,s,n)),xytext=TR.transform(lon,lat),
                        color=col,fontsize=9.3,weight='bold',va='center',ha='center',zorder=15,
                        arrowprops=dict(arrowstyle='-',color=col,lw=.75,shrinkA=1.1,shrinkB=0))


def _s7_quantitative(p,ax,b):
    ax.set(xlim=(-4,104),ylim=(-2.2,39),xticks=[0,25,50,75,100],yticks=[0,10,20,30],
           xlabel='Independent scarcity (%)',ylabel='Competition loss (%)')
    ax.plot([0,37],[0,37],color=EDGE,lw=.7,ls='--')
    for k,v in b.sort_values('units',ascending=False).set_index('iso3').iterrows():
        ix=np.searchsorted([25,50,75,90,100],v.sfc_pct,side='right')
        ax.scatter(v.scarcity_pct,v.crowding_pct,s=21,fc=S7_COLORS[ix],ec=INK if v.sfc_pct==0 else 'white',lw=.5,zorder=3)
    for k,dx,dy in [('ESP',16,6),('JPN',-12,10),('IND',4,13),('CHN',16,-10),('ETH',-2,14)]:
        v=b.loc[b.iso3==k].iloc[0];label(ax,v.scarcity_pct,v.crowding_pct,k,dx,dy,size=6.55)


def _s7_private_path(opt):
    if not getattr(opt, "private", None):
        return None
    root = Path(opt.private) / "复用补图" / "FigS13"
    points = root / "tech_status_points.csv.gz"
    layout = root / "layout_qa.json"
    if not points.is_file() or not layout.is_file():
        raise FileNotFoundError("Missing local facility map inputs")
    return root, points, layout


def _s7_panel_regions(p, opt, root, points_path, layout_path):
    meta = json.loads(layout_path.read_text(encoding="utf-8"))
    original = meta["panels"]
    points = pd.read_csv(points_path)
    if not {"panel", "status", "tech", "x", "y"}.issubset(points.columns):
        raise ValueError("S7 private facility source lacks required display fields")
    if not set(points.panel).issubset(set("cdef")):
        raise ValueError("S7 private facility source contains an unknown panel key")
    geo = carto.land(opt.data)
    tr = Transformer.from_crs(4326, 3395, always_xy=True)
    h=46.5; wide=h*1.54093567251462; narrow=h*.8405103668261564
    ax_specs=[('c',10,89,wide,h),('d',104,89,narrow,h),('e',10,150,wide,h),('f',104,150,wide,h)]
    all_status=[s[0] for s in S7_STATUS]
    counts=points.groupby(['panel','status']).size().unstack(fill_value=0).loc[list('cdef'),all_status]
    assert counts.sum().tolist()==[30100,11108,3643]
    tones=[CORE,EXT,TEAL,FIX]
    letter_to_panel = {"c": "c", "d": "d", "e": "e", "f": "f"}
    for key, x, y, w, h in ax_specs:
        frame = S7_FRAMES[key].copy()
        qa = original[key]
        frame["display"] = qa["display_bounds_wsen"]
        frame["selection"] = qa["selection_bounds_wsen"]
        frame["lon"] = qa["lon_ticks"]
        frame["lat"] = qa["lat_ticks"]
        frame["scale"] = qa["scale_bar_km"]
        frame["bar"] = qa["scale_bar_endpoints_lonlat"]
        frame["title"] = qa["title"]
        assert np.allclose(original['a']['locator_bounds_wsen'][key],frame['selection'] if key=='d' else frame['display'])
        ax=p.panel(key,frame['title'],x,y,wide,h,head=x-5,base=y-4)
        ax.texts[0].set_color(tones['cdef'.index(key)])
        if key=='d':
            # 南美洲的纵长地图与四窗设施构成共用一栏。保留原图墨卡托宽高比。
            ax.set_axis_off()
            ax=p.box(x,y,w,h)
        west, south, east, north = frame["display"]
        selection_w, selection_s, selection_e, selection_n = frame["selection"]
        subset=carto.clip(geo,(west,south,east,north),.1,.021).to_crs('EPSG:3395')
        ax.set_facecolor("#e7eff3")
        first=len(ax.collections)
        subset.plot(ax=ax, color="#f0eee7", edgecolor="#91a0a4", linewidth=.22, zorder=1)
        carto.mark(ax,first,'mercator')
        xs, _ = tr.transform([west, east], [0, 0])
        ax.set_xlim(xs[0], xs[1])
        _, ys = tr.transform([0, 0], [south, north])
        ax.set_ylim(ys[0], ys[1])
        assert abs(w/h-(xs[1]-xs[0])/(ys[1]-ys[0]))<1e-8
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([tr.transform(v, 0)[0] for v in frame["lon"]],
                      [degree(v, False) for v in frame["lon"]])
        ax.set_yticks([tr.transform(0, v)[1] for v in frame["lat"]],
                      [degree(v, True) for v in frame["lat"]])
        ax.tick_params(axis="y", labelrotation=90, labelsize=6.45, pad=1.6, length=1.6)
        ax.tick_params(axis="x", labelsize=6.45, pad=1.5, length=1.6)
        for label in ax.get_yticklabels():
            label.set_rotation_mode("anchor")
            label.set_ha("center")
            label.set_va("bottom")
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color(tones["cdef".index(key)])
            spine.set_linewidth(.78)
        # Explicitly shade map margins outside the selected source window.
        # The subtle tint means an empty margin is not evidence of no facilities.
        xw = tr.transform(selection_w, 0)[0]
        xe = tr.transform(selection_e, 0)[0]
        ys0, ys1 = tr.transform(0, selection_s)[1], tr.transform(0, selection_n)[1]
        if xw > ax.get_xlim()[0]:
            ax.axvspan(ax.get_xlim()[0], xw, color="#dce5e8", alpha=.8, lw=0, zorder=2)
        if xe < ax.get_xlim()[1]:
            ax.axvspan(xe, ax.get_xlim()[1], color="#dce5e8", alpha=.8, lw=0, zorder=2)
        if ys0 > ax.get_ylim()[0]:
            ax.axhspan(ax.get_ylim()[0], ys0, color="#dce5e8", alpha=.8, lw=0, zorder=2)
        if ys1 < ax.get_ylim()[1]:
            ax.axhspan(ys1, ax.get_ylim()[1], color="#dce5e8", alpha=.8, lw=0, zorder=2)
        ax.plot([xw, xe, xe, xw, xw], [ys0, ys0, ys1, ys1, ys0], color=SUB,
                lw=.48, ls=(0, (2.3, 1.7)), zorder=3)
        rows = points.loc[points.panel.eq(letter_to_panel[key])].copy()
        rows = rows.loc[rows.x.between(selection_w, selection_e, inclusive="both")
                        & rows.y.between(selection_s, selection_n, inclusive="both")]
        assert len(rows)==qa['point_count']==int(counts.loc[key].sum())
        for status, marker, color in S7_STATUS:
            part = rows.loc[rows.status.eq(status)]
            if part.empty:
                continue
            px, py = tr.transform(part.x.to_numpy(float), part.y.to_numpy(float))
            ax.scatter(px, py, s=2.85 if key != "d" else 3.9, marker=marker,
                       c=color, edgecolors="white", linewidths=.08, alpha=.77,
                       zorder=5, rasterized=True)
        # Geodesic scale-bar endpoints are copied from the verified local layout.
        (lon0, lat0), (lon1, lat1) = frame["bar"]
        bx, by = tr.transform([lon0, lon1], [lat0, lat0])
        ax.plot(bx,by,c='white',lw=2.65,solid_capstyle='butt',zorder=7)
        ax.plot(bx,by,c=INK,lw=1.2,solid_capstyle='butt',zorder=8)
        p.text(x+w,y-4,f"{frame['scale']:,} km",6.7,ha='right',col=SUB)
    p.text(148,85,'Sites by status (%)',7.3,weight='bold')
    for i,(key,r) in enumerate(counts.iterrows()):
        yy=89.6+i*12.65
        p.text(148,yy,key,8.4,tones[i],weight='bold')
        p.text(180,yy,f'{int(r.sum()):,} sites',7.0,ha='right',weight='bold')
        bar=p.box(148,yy+2.1,32,2.65)
        bar.set_axis_off();bar.set(xlim=(0,r.sum()),ylim=(0,1));left=0
        for j,((_,_,color),num) in enumerate(zip(S7_STATUS,r)):
            bar.add_patch(Rectangle((left,0),num,1,fc=color,ec='none'));left+=num
            p.text(148+16*j,yy+7.15,f'{100*num/r.sum():.1f}',6.9,DARK_ORANGE if j==1 else color,
                   ha=['left','center','right'][j],weight='bold')
        assert left==r.sum()
    p.text(3,204,'Facility status',7.2,weight='bold')
    p.legend(100,204,[point(v,color,marker) for v,(_,marker,color) in zip(['Fully matched','Competition loss only','Scarcity present'],S7_STATUS)]+[swatch('Outside selection','#dce5e8')],sz=6.8,gap=1.15)


def figS7(opt):
    table, zero = _s7_table(opt)
    b = _source(opt, "evidence/S7_b_source.csv")
    b = b.loc[b.variant.eq("S2_new") & b.radius_km.eq(50)].copy()
    if b.iso3.duplicated().any() or len(b) != 119:
        raise ValueError("S7 contrast source must contain 119 unique demand countries")
    private = _s7_private_path(opt)
    name = "FigS7" if private else "FigS7_panels_ab"
    p=Plate(name,207 if private else 81)
    a=p.panel('a','Joint matching at 50 km',1.5,7.8,110,52,base=3)
    _s7_globe(p,a,opt,table,zero)
    b_ax=p.panel('b','Sources of unmet demand',128,7.8,50.5,52,head=117.5,base=3)
    _s7_quantitative(p,b_ax,b)
    p.key(2.5,65,106,S7_COLORS[:6],S7_LABELS)
    p.legend(151,75.5,[swatch('Registered, no conflicts',S7_COLORS[6]),swatch('No record',S7_COLORS[7])],sz=6.55,gap=1.1)
    p.text(3,75.5,'Matched demand (%)',7.1,weight='bold')
    p.legend(81,75.5,[point('Zero matching (NCL and SGP)',INK,'o',4.5,False),line('Equal loss',EDGE,ls='--')],sz=6.9,gap=2)
    if not private:
        p.compare(['ab']);return p
    _s7_panel_regions(p,opt,*private)
    p.compare(['ab','cd','ef'],['ce','df'])
    return p


# Fig. S8. Window order is fixed by the documented latitude-band selection.
S8_ORDER = ["low1_IND", "low2_IND", "mid6_CHN", "mid7_CHN", "high1_FIN", "high2_GBR"]
S8_LABELS = {"low1_IND": "India, 10.6°N", "low2_IND": "India, 14.5°N",
             "mid6_CHN": "China, 31.5°N", "mid7_CHN": "China, 30.7°N",
             "high1_FIN": "Finland, 63.5°N", "high2_GBR": "UK, 51.5°N"}
S8_COLORS = {"S2": CORE, "FIX_S3": FIX}


def _s8_data(opt):
    d = _source(opt, "tables/s8_pv_window_two_rules.csv")
    if len(d) != 12 or d.duplicated(["window_id", "capacity_rule"]).any():
        raise ValueError("S8 requires six windows under each of two capacity rules")
    if set(d.window_id) != set(S8_ORDER) or set(d.capacity_rule) != {"baseline", "area"}:
        raise ValueError("S8 window or capacity rule set differs from the archived selection")
    residual = d.added_scarcity_pp + d.added_crowding_pp - d.added_gap_pp
    if residual.abs().max() > 1e-9:
        raise ValueError("S8 scarcity and competition do not sum to the added gap")
    return d


def _s8_matching(p, ax, d):
    yy = np.arange(len(S8_ORDER))
    ax.set(xlim=(-3, 104), ylim=(5.5, -.5), yticks=yy,
           yticklabels=[S8_LABELS[k] for k in S8_ORDER], xticks=[0, 25, 50, 75, 100],
           xlabel="Matched share of demand (%)")
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines['left'].set_visible(False)
    ax.get_yticklabels()[4].set_weight('bold')
    for i, win in enumerate(S8_ORDER):
        rows = d.loc[d.window_id.eq(win)].set_index("capacity_rule")
        for scenario, field, color, marker, offset in (
            ("S2", "sfc_s2", CORE, "o", -.19),
            ("FIX_S3", "sfc_fix_s3", FIX, "s", .19),
        ):
            cell = 100 * rows.at["baseline", field]
            area = 100 * rows.at["area", field]
            ax.plot([min(cell, area), max(cell, area)], [i + offset] * 2,
                    color=color, lw=1.25, zorder=2)
            ax.scatter([cell], [i + offset], marker=marker, s=38, facecolor="white",
                       edgecolor=color, linewidth=.85, zorder=4)
            ax.scatter([area], [i + offset], marker=marker, s=15, facecolor=color,
                       edgecolor="white", linewidth=.5, zorder=5)
            if win=='high1_FIN' and scenario=='FIX_S3':
                txt(ax,cell+4.2,i+offset,f'{cell:.1f}%',7.2,FIX,'left','bold')
                txt(ax,area-4.2,i+offset,f'{area:.1f}%',7.2,FIX,'right','bold')
    return ax


def _s8_decomposition(p, ax, d):
    groups = [(win, rule) for win in S8_ORDER for rule in ("baseline", "area")]
    yy = np.repeat(np.arange(6), 2) + np.tile([-.19, .19], 6)
    left = np.zeros(len(groups))
    fields = [("added_scarcity_pp", SCARCE), ("added_crowding_pp", CROWD)]
    for field, color in fields:
        vals = np.array([float(d.loc[(d.window_id.eq(win)) & (d.capacity_rule.eq(rule)), field].iloc[0])
                         for win, rule in groups])
        ax.barh(yy, vals, left=left, height=.285, color=color,
                edgecolor="white", linewidth=.35, zorder=3)
        left += vals
    ylabels = ["Cells" if rule == "baseline" else "Area" for _, rule in groups]
    ax.set(xlim=(0, 100), ylim=(5.5, -.5), yticks=yy, yticklabels=ylabels,
           xticks=[0, 25, 50, 75, 100], xlabel="Added gap and its components (pp)")
    ax.tick_params(axis="y", length=0, labelsize=6.5, pad=2)
    for i, win in enumerate(S8_ORDER):
        idx=yy[2*i:2*i+2]
        for y,amt in zip(idx,left[i*2:i*2+2]):
            txt(ax,amt+2.1,y,f'{amt:.1f}',6.6,SUB,'left')
    return ax


def figS8(opt):
    d = _s8_data(opt)
    p=Plate('FigS8',161)
    selected=read(opt,'cases/cases_window_selection').query("status=='used'").set_index('window_id').loc[S8_ORDER]
    caps=read(opt,'cases/cases_window_capacity').query("capacity_rule=='area'").set_index('window_id').loc[S8_ORDER]
    bounds=[(71,7,84,21),(114,27,124,36),(-10,48,30,68)]
    for j,(title,box) in enumerate(zip(['Southern India','Eastern China','Northern Europe'],bounds)):
        x=2+61*j;ax=p.panel('abc'[j],title,x,7,56.8,39,base=3)
        region(ax,opt.data,box,fill='#e5e6df',water=OCEAN)
        for m,k in enumerate(S8_ORDER[2*j:2*j+2]):
            s=selected.loc[k];clr=[TEAL,DARK_ORANGE][m]
            ax.add_patch(Rectangle((s.lon0,s.lat0),1,1,fc=mix(clr,.65),ec=clr,lw=1,zorder=4))
            p.text(x+9,49.3+m*4.5,S8_LABELS[k],7.2,clr,weight='bold')
            p.text(x+47.8,49.3+m*4.5,f'{caps.loc[k,"median_pixel_area_ha"]:.2f} ha',7.2,clr,ha='right',weight='bold')
        assert caps.loc[k,'country']==s.iso3
    axa=p.panel('d','Joint matching at 50 km',24.8,72,64,76,head=6,base=61.2)
    _s8_matching(p,axa,d)
    axb=p.panel('e','Added gap after tightening',106,72,72,76,head=97,base=61.2)
    _s8_decomposition(p,axb,d)
    assert axa.get_ylim()==axb.get_ylim()
    for axis in (axa,axb):
        axis.axhspan(3.5,4.5,fc='#f2eff7',ec='none',zorder=-5)
        for iy in np.arange(.5,5,1):axis.axhline(iy,c=GRID,lw=.48,zorder=-3)
    p.legend(46,66.5,[point('S2 cells',CORE,'o',4,False),point('S2 area',CORE),point('Extended cells',FIX,'s',4,False),point('Extended area',FIX,'s')],sz=6.9,gap=1.05)
    p.legend(145,66.5,[swatch('Scarcity',SCARCE),swatch('Competition loss',CROWD)],sz=7.1)
    p.compare(['abc','de'])
    return p


# Fig. S9. Conditional simulations retain country weights, replicate quantiles,
# and the unadjusted lower-tail interpretation of the published evidence.
S9_COLORS=['#7b2048','#c1525f','#eea077','#ede5cf','#75c4b3','#218c91','#15547f']
S9_MODELS = [("real", INK, "o", "Observed"), ("N1", CORE, "s", "N1"), ("N2", FIX, "^", "N2")]


def _s9_tables(opt):
    countries = _source(opt, "supplement/country_results.csv")
    countries = countries.loc[countries.variant.eq("S2_new") & countries.radius_km.eq(50)].copy()
    if countries.iso3.duplicated().any() or len(countries) != 119:
        raise ValueError("S9 map source requires 119 unique S2 countries at 50 km")
    if (countries.units <= 0).any():
        raise ValueError("S9 source includes a country without positive S2 demand")
    b = _source(opt, "evidence/S9_panel_b.csv")
    c = _source(opt, "evidence/S9_panel_c.csv")
    d = _source(opt, "evidence/S9_panel_d.csv")
    tests = _source(opt, "tables/si_d15_null_tests_50km.csv")
    return countries, b, c, d, tests


def _s9_map(p, ax, opt, countries, d):
    r=read(opt,'evidence/D13_null_results').query('radius_km==50')
    actual=r.query("model=='real'").set_index('iso3').sfc
    g=r.query("model=='N1'").groupby('iso3').sfc
    gap=(actual-g.mean())*100
    assert len(gap)==63 and set(gap.index)==set(countries[countries.units>=50].iso3)
    colors={k:S9_COLORS[3+int(np.sign(x))*(1+np.searchsorted([5,15],abs(x)))] for k,x in gap.items()}
    assert set(gap[actual<g.quantile(.05)].index)==set(d.iso3)
    for col,quantile in [('p05',.05),('p95',.95)]:
        assert np.allclose(d[col],g.quantile(quantile).loc[d.iso3],atol=1e-10,rtol=0)
    assert np.allclose(gap.loc[d.iso3],d.gap_pp,rtol=0,atol=1e-8)
    world(ax,opt.data,colors,grid=False)
    p.text(110.5,3.1,f'n = {len(gap)}',7.1,SUB,ha='right')
    for k in d.iso3:
        x,y=xy(k,opt.data)
        ax.scatter(x,y,s=22,fc='none',ec='white',lw=1.85,zorder=6)
        ax.scatter(x,y,s=22,fc='none',ec=INK,lw=.8,zorder=7)
    p.key(2,68,105,S9_COLORS,['<−15','[−15, −5)','[−5, 0)','0','(0, 5]','(5, 15]','>15'])
    p.legend(52.5,77.6,[swatch('Outside sample',NO),point('Below N1 fifth percentile',INK,'o',4.4,False)],sz=7,gap=2)


def _s9_top15(p, ax, b):
    rows = b.sort_values("units", ascending=False).copy()
    if len(rows) != 15:
        raise ValueError("S9 top-demand panel must retain 15 cohorts")
    yy = np.arange(len(rows))
    left = np.zeros(len(rows))
    for field, color, label in (("sfc_pct", TEAL, "Matched"),
                                ("cl_pct", CROWD, "Competition loss"),
                                ("scarcity_pct", SCARCE, "Scarcity")):
        vals = rows[field].to_numpy(float)
        ax.barh(yy, vals, left=left, height=.68, color=color, edgecolor="white",
                linewidth=.35, label=label, zorder=3)
        left += vals
    assert np.allclose(left,100)
    ax.set(xlim=(0, 100), ylim=(14.6, -.6), yticks=yy,
           yticklabels=rows.iso3, xticks=[0, 25, 50, 75, 100],
           xlabel="Share of national demand (%)")
    ax.tick_params(axis="y", length=0, pad=2)
    soft_grid(ax, "x")
    p.legend(148, 8, [swatch("Matched", TEAL), swatch("Competition loss", CROWD),
                        swatch("Scarcity", SCARCE)], sz=6.45, gap=.65)


def _s9_pooled(p, ax, c):
    assert set(c.n_cohorts)=={63} and set(c.units)=={212882}
    assert np.allclose(c.ia_pct-c.sfc_pct,c.cl_pct)
    ax.set(xlim=(-1, 103), ylim=(5.56, -.56), xticks=[0, 25, 50, 75, 100], xlabel='Demand-weighted share (%)')
    ax.set_yticks(np.arange(6),['Joint matching','Independent access','Competition loss']*2)
    ax.tick_params(axis='y', length=0, pad=3, labelsize=6.75)
    ax.spines['left'].set_visible(False)
    ax.axhline(2.5,color='#81959f',lw=.65)
    for i in (0,1,3,4):ax.axhline(i+.5,color=GRID,lw=.37,zorder=0)
    for n,radius in enumerate((5,50)):
        sub=c.loc[c.radius_km.eq(radius)].set_index('model')
        for i,metric in enumerate(('sfc_pct','ia_pct','cl_pct')):
            row=n*3+i
            vals=[float(sub.at[model,metric]) for model,*_ in S9_MODELS]
            for j,(model,color,marker,_) in enumerate(S9_MODELS):
                ax.scatter(vals[j],row+(j-1)*.259,s=19,marker=marker,facecolor=color if j==0 else 'white',
                           edgecolor=color,linewidth=.87,zorder=4)
            at=vals[0]+5 if vals[0]<65 else vals[0]-6
            txt(ax,at,row-.259,f'{vals[0]:.1f}',6.85,INK,'left' if vals[0]<65 else 'right','bold')
        txt(ax,-53,n*3+1,f'{radius} km',7.55,INK,'center','bold',rotation=90,rotation_mode='anchor')
    p.legend(50,92,[point(label,color,marker,4.2,solid=model=='real') for model,color,marker,label in S9_MODELS],sz=7.0,gap=1.4)


def _s9_low_tail(p, ax, d, tests):
    rows = d.sort_values("gap_pp").reset_index(drop=True)
    if len(rows) != 14 or not rows.observed.lt(rows.p05).all():
        raise ValueError("S9 lower-tail panel must retain the 14 observed N1 lower-tail cohorts")
    n1 = tests.loc[tests.model.eq("N1") & tests.metric.eq("sfc")].set_index("iso3")
    joined = rows.set_index("iso3")
    for source, target in (("real", "observed"), ("null_mean", "n1_mean"), ("null_p05", "p05")):
        if not np.allclose(n1.loc[joined.index, source], joined[target], rtol=0, atol=1e-10):
            raise ValueError(f"S9 lower-tail field {target} does not match the archived N1 test table")
    if not np.allclose(rows.p05, n1.loc[rows.iso3, "null_p05"].to_numpy(), rtol=0, atol=1e-10):
        raise ValueError("S9 fifth percentiles differ from the N1 simulation source")
    assert (rows.p05>=0).all() and (rows.p95<=1).all() and (rows.p05<=rows.p95).all()
    yy = np.arange(len(rows))
    ax.set(xlim=(-3, 103), ylim=(13.6, -.7), yticks=yy,
           yticklabels=rows.iso3, xticks=[0, 25, 50, 75, 100],
           xlabel="Matched share of demand (%)")
    ax.tick_params(axis="y", length=0, pad=2)
    ax.spines['left'].set_visible(False)
    for j in range(13):ax.axhline(j+.525,lw=.33,c=GRID,zorder=-2)
    p.text(179.5,92,'Gap (pp)',6.8,SUB,ha='right',weight='bold')
    for i, r in rows.iterrows():
        txt(ax,121,i,f'{r.gap_pp:.1f}'.replace('-','−'),6.9,SUB,'right','bold')
        lo, hi = 100 * r.p05, 100 * r.p95
        mean, obs = 100 * r.n1_mean, 100 * r.observed
        ax.plot([lo, hi], [i+.23, i+.23], color=CORE, lw=1.1, solid_capstyle="butt", zorder=2)
        ax.plot([mean, obs], [i-.15, i-.15], color="#93a4ad", lw=.65, zorder=1)
        ax.scatter([mean], [i-.15], marker="s", s=12, facecolor="white", edgecolor=CORE,
                   linewidth=.8, zorder=4)
        ax.scatter([obs], [i-.15], marker="o", s=15, facecolor=EXT, edgecolor="white",
                   linewidth=.45, zorder=5)
        ax.plot([lo,hi],[i+.23,i+.23],ls='none',marker='|',color=CORE,markersize=3.5,mew=.79,zorder=3)
    p.legend(129, 92, [Line2D([], [], color=CORE, lw=1.2, label="N1 5th to 95th percentile"),
                          point("N1 mean", CORE, "s", 4.0, solid=False),
                          point("Observed", EXT, "o", 4.0)], sz=6.45, gap=1.0)


def figS9(opt):
    countries, b, c, d, tests = _s9_tables(opt)
    p=Plate('FigS9',166)
    a=p.panel('a','Observed matching minus the N1 mean at 50 km (pp)',1.6,11.5,109.5,52,base=3)
    _s9_map(p,a,opt,countries,d)
    bb=p.panel('b','Highest demand at 50 km',125,11.5,54,52,head=116,base=3)
    _s9_top15(p,bb,b)
    cc=p.panel('c','Observed and simulated layouts',30.8,97,51.8,56,head=14.3,base=86)
    _s9_pooled(p,cc,c)
    dd=p.panel('d','Matching below the N1 fifth percentile',96,97,71.3,56,head=87,base=86)
    _s9_low_tail(p,dd,d,tests)
    p.compare(['ab','cd'])
    return p
