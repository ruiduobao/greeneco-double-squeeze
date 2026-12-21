"""Load the archived NC display layer and preserve all statistical keys without drawing internal seams."""
from functools import lru_cache
from pathlib import Path
import hashlib
import os
import geopandas as gpd
import pandas as pd
import shapely as sh

DISPLAY_SHA = '485a98c3157cbaffe3fa8b86a28e66e46947f49ce7b6d088f6bdf6aa13061ea7'
STATS_SHA = '105dbd76593a99432beb504f58aa313667b5351453e6803d5340ffa105bbf831'
MASKS = ('TWN','HKG','MAC')
SAMPLES = [(91.87,27.59),(93.62,27.10),(94.80,28.06),(95.33,28.60)]
SIDE = {'.shx':'f865e0623d51d1ffdc42a9f691c5614e72e9a76719461eb5173c8e2136fcd886',
        '.dbf':'070f0ba1c8d8a21a5fd8eeb13c0f96a7f482eb6b5772f4116950fd580a4582d4',
        '.prj':'a02a27b1d1982c8516d83398e85a3c8b1aef1713c13ef4d84d7bde17430c07c4',
        '.cpg':'3ad3031f5503a4404af825262ee8232cc04d4ea6683d42c5dd0a2f2a27ac9824'}


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def boundary(data):
    local = Path(data).resolve().parents[1]/'本地复现/复用补图/FigS13/inputs/basemap/display_boundary.shp'
    path = Path(os.environ.get('GREEN_ECO_DISPLAY_BOUNDARY',str(local))).resolve()
    if not path.is_file():
        raise FileNotFoundError('For these maps supply the authorised display_boundary.shp via --boundary. No alternative boundary is substituted.')
    for suffix, expected in {'.shp':DISPLAY_SHA,**SIDE}.items():
        if digest(path.with_suffix(suffix))!=expected:
            raise ValueError('Unexpected project display layer '+suffix)
    return path


def polygonal(g):
    if g.geom_type in ('Polygon','MultiPolygon'):
        return g
    return sh.union_all([polygonal(v) for v in g.geoms if v.geom_type in ('Polygon','MultiPolygon','GeometryCollection')])


def read_geo(path):
    frame = gpd.read_file(path,columns=['ISO_A3_EH','ADM0_A3'],engine='pyogrio')
    assert frame.crs.to_epsg()==4326 and not frame.geometry.isna().any() and not frame.is_empty.any()
    adm = frame.ADM0_A3.astype(str)
    key = frame.ISO_A3_EH.astype(str)
    frame['iso3'] = key.where(~key.isin(['-99','nan','None','']),adm).replace({'KOS':'XKX'})
    return frame[['iso3','geometry']].copy()


def pair(frame):
    return [frame.loc[frame.iso3==key,'geometry'].item() for key in ('IND','CHN')]


def check_pair(frame,transform=lambda x,y:(x,y)):
    ind,chn = pair(frame)
    assert ind.is_valid and chn.is_valid and ind.intersection(chn).area==0
    for x,y in SAMPLES+[(94.0,29.4)]:
        pt = sh.Point(*transform(x,y))
        assert chn.contains(pt) and not ind.covers(pt),(x,y)
    pt = sh.Point(*transform(94.2,26.68))
    assert ind.contains(pt) and not chn.covers(pt)


@lru_cache(None)
def source(data):
    world = read_geo(boundary(data))
    assert len(world)==253 and set(world.iso3).isdisjoint(MASKS)
    bad = ~world.is_valid
    assert world.loc[bad,'iso3'].tolist()==['EGY']
    world.loc[bad,'geometry'] = world.loc[bad,'geometry'].map(sh.make_valid).map(polygonal)
    assert world.is_valid.all()
    check_pair(world)
    return world


def shared_pair(frame,tolerance):
    ind,chn = pair(frame)
    # Node the original common edge. Confirm no area moves before simplifying both sides together.
    aligned = ind.union(chn).difference(ind)
    assert aligned.symmetric_difference(chn).area<1e-10
    assert sh.coverage_is_valid([ind,aligned])
    result = sh.coverage_simplify([ind,aligned],tolerance)
    assert sh.coverage_is_valid(result) and sh.is_valid(result).all()
    return result


@lru_cache(None)
def land(data):
    original = source(data)
    world = original.copy()
    world.geometry = world.geometry.simplify(.015,preserve_topology=True)
    for key,geom in zip(('IND','CHN'),shared_pair(original,.008),strict=True):
        world.at[world.index[world.iso3==key].item(),'geometry'] = geom
    assert world.is_valid.all()
    check_pair(world)
    return world


@lru_cache(None)
def footprints(data):
    # Only the three statistical masks are used. None supplies an administrative outline.
    display = boundary(data)
    path = Path(os.environ.get('GREEN_ECO_STATISTICAL_GEOMETRY',str(display.with_name('ne_10m_admin_0_countries.shp'))))
    if digest(path)!=STATS_SHA or digest(path.with_suffix('.dbf'))!='15fe571a8978dec4fd15398834ac346ec5ba683dca05d769284f8a58e159ac46':
        raise ValueError('Expected the archived statistical geometry cache')
    ref=read_geo(path)
    masks=ref[ref.iso3.isin(MASKS)].copy()
    assert len(masks)==3 and set(masks.iso3)==set(MASKS)
    return masks


def fills(display,masks):
    result=display.copy()
    idx=result.index[result.iso3=='CHN'].item()
    china=result.at[idx,'geometry']
    parts=masks.copy()
    parts.geometry=parts.geometry.map(lambda g:polygonal(china.intersection(sh.make_valid(g))))
    assert not parts.geometry.is_empty.any()
    result.at[idx,'geometry']=polygonal(china.difference(sh.union_all(parts.geometry.values)))
    overlay=[result.at[idx,'geometry'],*parts.geometry]
    assert sh.union_all(overlay).symmetric_difference(china).area<max(1e-8,china.area*1e-10)
    assert abs(sum(g.area for g in overlay)-china.area)<max(1e-8,china.area*1e-10)
    result=gpd.GeoDataFrame(pd.concat([result,parts],ignore_index=True),crs=display.crs)
    assert len(result)==256 and result.is_valid.all() and not result.is_empty.any()
    return result


@lru_cache(None)
def projected(data,crs):
    world=land(data).to_crs(crs)
    other=~world.iso3.isin(['CHN','IND'])
    world.loc[other,'geometry']=world.loc[other,'geometry'].simplify(5200,preserve_topology=True)
    # Reuse each common arc, including its endpoint coordinates, for both national polygons.
    idx=world.index[~other]
    assert world.loc[idx,'iso3'].tolist()==['IND','CHN']
    geom=world.loc[idx,'geometry'].values
    assert sh.coverage_is_valid(geom)
    world.loc[idx,'geometry']=sh.coverage_simplify(geom,1800)
    return world


def clip(frame,bounds,pad,tolerance):
    west,south,east,north=bounds
    subset=frame.cx[west:east,south:north].copy()
    subset.geometry=subset.geometry.clip_by_rect(west-pad,south-pad,east+pad,north+pad)
    subset=subset[~subset.geometry.is_empty].copy()
    other=~subset.iso3.isin(['CHN','IND'])
    subset.loc[other,'geometry']=subset.loc[other,'geometry'].simplify(tolerance,preserve_topology=True)
    return subset


def mark(ax,first,kind):
    # SVG provenance is attached to the actual graphics for each panel.
    tag='supplied-display-boundary-'+DISPLAY_SHA[:16]
    for n,artist in enumerate(ax.collections[first:]):
        artist.set_gid(f'{tag}-{ax.get_gid() or "map"}-{ax.figure.axes.index(ax)}-{kind}-{n}')
