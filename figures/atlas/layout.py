"""Shared physical layout and Equal Earth cartography for the manuscript atlas."""
from pathlib import Path
from functools import lru_cache
import argparse
import json
import os
import sys
import figstyle as fs
import cartography as carto
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon, Patch
from matplotlib.colors import to_rgb, to_hex
import numpy as np
import pandas as pd
from pyproj import Transformer

WIDTH_MM=183
INK='#192833'
SUB='#384c57'
EDGE='#4a5b65'
GRID='#dce3e7'
OCEAN='#f2f7f9'
LAND='#dce1e1'
NO='#dce1e1'
ZERO='#a8d8d0'
CORE='#2166AC'
EXT='#B2182B'
FIX='#7951A1'
EXACT='#1B7837'
TEAL='#087f79'
MINT='#58b4a9'
CROWD='#e18b29'
DARK_ORANGE='#a75312'
SCARCE='#b43962'
PV='#e08228'
WIND='#196a9c'
RADII=[1,5,10,20,50,100]
X=np.arange(6)
VAR=['S2_new','S3_new','FIX_S3']
VNAME=['S2','S3','Fixed S3']
VCOL=[CORE,EXT,FIX]
MARK=['o','^','s']
EE='+proj=eqearth +lon_0=0 +datum=WGS84 +units=m +no_defs'
TR=Transformer.from_crs(4326,EE,always_xy=True)
POS={'GBR':(-2.6,54),'DEU':(10.1,51),'BRA':(-52,-11),'CHN':(104,35),'JPN':(138,36),'IND':(78,22),'ESP':(-3.6,40),'USA':(-100,38),'FRA':(2,46),'CAN':(-103,56),'ZAF':(24,-29),'NZL':(172,-42),'KOR':(128,36),'SWE':(16,61),'VNM':(108,15.5),'THA':(101,15),'ETH':(39,9),'IDN':(114,-1),'UKR':(32,49),'KEN':(37,.3)}


def mix(col,f,other='#ffffff'):
    return to_hex(np.array(to_rgb(col))*f+np.array(to_rgb(other))*(1-f))


def point(name,col,marker='o',size=4,solid=True):
    return Line2D([],[],label=name,ls='none',marker=marker,color=col,ms=size,mec=col,mew=.65,mfc=col if solid else 'white')


def swatch(name,col):return Patch(fc=col,ec='none',label=name)


def line(name,col,marker=None,ls='-'):
    return Line2D([],[],label=name,color=col,lw=1.35,marker=marker,ms=3.5,ls=ls,mew=.4,mec='white')


def series_legend():return [line(n,c,m) for n,c,m in zip(VNAME,VCOL,MARK)]


def soft_grid(ax,direction='y'):
    ax.grid(axis=direction,lw=.36,color=GRID,zorder=0)


def radius(ax,labels=True):
    ax.set_xticks(X,RADII);ax.set_xlim(-.36,5.36)
    if labels:ax.set_xlabel('Search radius (km)')


def clean_table(ax,labels):
    ax.set_yticks(np.arange(len(labels)),labels)
    ax.set_ylim(len(labels)-.47,-.53)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=4)
    for y in np.arange(.5,len(labels)-1,1):
        ax.axhline(y,color='#dce3e7',lw=.37,zorder=-5)


def txt(ax,x,y,s,sz=7,col=INK,ha='center',weight='normal',**kw):
    return ax.text(x,y,s,fontsize=sz,color=col,ha=ha,va='center',weight=weight,clip_on=False,**kw)


def label(ax,x,y,text,dx,dy,color=INK,ha='center',size=7):
    ax.annotate(text,(x,y),xytext=(dx,dy),textcoords='offset points',color=color,ha=ha,va='center',fontsize=size,weight='bold',annotation_clip=False,zorder=15,arrowprops=dict(arrowstyle='-',shrinkA=1.4,shrinkB=2.7,lw=.52,color=EDGE))


class Plate:
    def __init__(self,name,height):
        fs.apply(7.6)
        mpl.rcParams.update({'font.family':'Arial','font.sans-serif':['Arial'],'font.size':7.5,'axes.titlesize':8.5,
            'axes.labelsize':7.5,'axes.labelcolor':INK,'axes.labelpad':2.4,'axes.edgecolor':EDGE,'axes.linewidth':.52,
            'xtick.labelsize':7.25,'ytick.labelsize':7.25,'xtick.major.pad':2.4,'ytick.major.pad':2.4,
            'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.major.width':.48,'ytick.major.width':.48,
            'xtick.color':SUB,'ytick.color':SUB,'legend.fontsize':7.0,'legend.frameon':False,'text.color':INK,
            'lines.linewidth':1.4,'mathtext.fontset':'stix','axes.unicode_minus':True,'pdf.fonttype':42,'svg.fonttype':'none',
            'svg.hashsalt':'greeneco-atlas','axes.grid':False,'figure.dpi':300,'savefig.bbox':None,'savefig.dpi':600,
            'hatch.linewidth':.38,'path.simplify':False})
        self.name=name;self.h=height;self.axs={};self.rows=[];self.cols=[];self.ex=[]
        self.fig=plt.figure(figsize=(WIDTH_MM/25.4,height/25.4),dpi=300,facecolor='white')

    def box(self,x,y,w,h):
        return self.fig.add_axes([x/WIDTH_MM,1-(y+h)/self.h,w/WIDTH_MM,h/self.h])

    def panel(self,key,title,x,y,w,h,head=None,base=None):
        a=self.box(x,y,w,h);a.set_gid(key);self.axs[key]=a
        hx=x if head is None else head
        by=y-3.9 if base is None else base
        a.text((hx-x)/w,1+(y-by)/h,key,transform=a.transAxes,va='center',ha='left',fontsize=10.6,weight='bold',color='#0b1219',clip_on=False)
        if title:self.text(hx+5.1,by+.14,title,8.65,weight='bold')
        return a

    def text(self,x,y,s,sz=7,col=INK,ha='left',weight='normal',**kwargs):
        return self.fig.text(x/WIDTH_MM,1-y/self.h,s,ha=ha,va='center',fontsize=sz,color=col,weight=weight,**kwargs)

    def legend(self,x,y,handles,ncol=None,sz=7,gap=1.3,loc='center'):
        return self.fig.legend(handles=handles,ncol=ncol or len(handles),loc=loc,bbox_to_anchor=(x/WIDTH_MM,1-y/self.h),
            handlelength=1.4,handleheight=.84,handletextpad=.42,borderaxespad=0,borderpad=0,columnspacing=gap,fontsize=sz,labelspacing=.64)

    def key(self,x,y,w,colors,labels,title='',extra=None):
        if title:self.text(x,y-4.1,title,7.1,weight='bold')
        step=w/len(colors)
        for i,(c,t) in enumerate(zip(colors,labels,strict=True)):
            self.fig.add_artist(Rectangle(((x+i*step)/WIDTH_MM,1-(y+1.24)/self.h),(step-.32)/WIDTH_MM,2.48/self.h,transform=self.fig.transFigure,facecolor=c,edgecolor='none'))
            self.text(x+(i+.5)*step,y+3.74,t,6.65,col=SUB,ha='center')
        if extra:self.legend(x+w+4,y+1.7,extra,ncol=1,sz=6.6,loc='center left')

    def compare(self,rows,cols=(),unequal=()):
        self.rows=[list(v) for v in rows];self.cols=[list(v) for v in cols]
        for group,reason in unequal:self.ex.append({'panels':list(group),'checks':['panel-width'],'reason':reason})

    def finish(self,options):
        fig=self.fig;fig.canvas.draw();out=options.out;out.mkdir(exist_ok=True,parents=True)
        if options.qa:
            q=options.qa/self.name;q.mkdir(exist_ok=True,parents=True)
            sys.path.insert(0,os.environ['NATURE_FIGURE_SCRIPTS'])
            from audit_panel_alignment import require_matplotlib_panel_alignment
            require_matplotlib_panel_alignment(fig,axes=list(self.axs.values()),panel_ids=list(self.axs),row_groups=self.rows,column_groups=self.cols,
                exemptions=self.ex,tolerance_pt=1.5,gutter_tolerance_pt=1.5,strict=True,require_panel_labels=True,
                json_out=q/'alignment.json',overlay_svg=q/'alignment.svg')
        fig.savefig(out/(self.name+'.pdf'),dpi=600,facecolor='white',metadata={'CreationDate':None,'Title':self.name,'Author':'Cheng Rui','Subject':'Renewable energy siting under ecological protection','Creator':'Green_eco'})
        fig.savefig(out/(self.name+'.svg'),dpi=600,facecolor='white',metadata={'Date':None})
        fig.savefig(out/(self.name+'.png'),dpi=600,facecolor='white')
        plt.close(fig)
        print('Rendered',self.name,flush=True)


@lru_cache(None)
def display_geo(data):
    layer=carto.projected(data,EE)
    carto.check_pair(layer,TR.transform)
    return layer.loc[layer.iso3!='ATA'].copy()


@lru_cache(None)
def worldgeo(data):
    layer=carto.fills(carto.projected(data,EE),carto.footprints(data).to_crs(EE))
    carto.check_pair(layer,TR.transform)
    return layer.loc[layer.iso3!='ATA'].copy()


@lru_cache(None)
def region_fills(data):
    return carto.fills(carto.land(data),carto.footprints(data))


def xy(country,data):
    if country in POS:return TR.transform(*POS[country])
    parts=worldgeo(data).loc[lambda v:v.iso3==country].explode(index_parts=True)
    if parts.empty:raise KeyError(country)
    geo=max(parts.geometry,key=lambda g:g.area);pt=geo.centroid
    if not geo.contains(pt):pt=geo.representative_point()
    return pt.x,pt.y


def world(ax,data,colors,default=NO,sea=OCEAN,grid=True):
    geo=worldgeo(data);keys=set(colors)-set(geo.iso3)
    if keys:raise ValueError(f'Unmatched map keys {keys}')
    rect=ax.get_window_extent();hw=17.31e6;hh=hw*rect.height/rect.width
    centre=.91e6
    ax.set_xlim(-hw,hw);ax.set_ylim(centre-hh,centre+hh);ax.set_axis_off()
    lats=np.linspace(-61,87,401);xx,yy=TR.transform(0*lats+180,lats)
    shape=Polygon(np.c_[np.r_[xx,-xx[::-1]],np.r_[yy,yy[::-1]]],closed=True,fc=sea,ec='none',zorder=-4)
    ax.add_patch(shape)
    if grid:
        for x in range(-150,180,30):ax.plot(*TR.transform(0*lats+x,lats),lw=.28,color='#dbe6ec',zorder=-3)
        for y in [-60,-30,0,30,60]:ax.plot(*TR.transform([-180,180],[y,y]),lw=.37 if not y else .28,color='#d4e1e8',zorder=-3)
    geo.plot(ax=ax,color=geo.iso3.map(colors).fillna(default),aspect=None,edgecolor='none',linewidth=0,zorder=1)
    outline=display_geo(data).boundary
    first=len(ax.collections)
    outline.plot(ax=ax,aspect=None,color='#ffffff',linewidth=.29,zorder=1.8)
    outline.plot(ax=ax,aspect=None,color='#687e86',linewidth=.15,alpha=.62,zorder=2)
    carto.mark(ax,first,'world')
    ax.set_aspect('auto');ax.set_xlim(-hw,hw);ax.set_ylim(centre-hh,centre+hh)
    return ax


def map_tags(ax,data,positions):
    for country,(lon,lat) in positions.items():
        x,y=xy(country,data);tx,ty=TR.transform(lon,lat)
        ax.scatter([x],[y],s=9,c=INK,edgecolors='white',lw=.6,zorder=7)
        ax.annotate(country,(x,y),xytext=(tx,ty),fontsize=6.8,ha='center',va='center',color=INK,weight='bold',zorder=8,
                    arrowprops=dict(arrowstyle='-',lw=.48,color=SUB,shrinkA=.7,shrinkB=1.9))


def classes(series,breaks,palette):
    assert len(palette)==len(breaks)+1
    if not series.index.is_unique or not np.isfinite(series.to_numpy()).all():
        raise ValueError('地图分级须逐项给出有效值，缺测项应在各图单独处理')
    return {k:palette[np.searchsorted(breaks,v,side='left')] for k,v in series.items()}


def degree(v,lat):
    return f'{abs(v):g}°'+(('N' if v>0 else 'S') if lat else ('E' if v>0 else 'W')) if v else '0°'


def frame(ax):
    for spine in ax.spines.values():spine.set_visible(True);spine.set_color('#69828c');spine.set_linewidth(.42)
    ax.tick_params(length=1.7,pad=2,labelsize=6.5)
    for v in ax.get_yticklabels():v.set_rotation(90);v.set_rotation_mode('anchor');v.set_ha('center');v.set_va('bottom')


def region(ax,data,bounds,highlights=None,ticks=None,fill='#f1eee6',water='#e0eef3'):
    west,south,east,north=bounds
    lat=(north+south)/2;ratio=ax.get_window_extent().width/ax.get_window_extent().height
    mid=(west+east)/2;w=max(east-west,(north-south)*ratio/np.cos(np.deg2rad(lat)))
    h=w*np.cos(np.deg2rad(lat))/ratio
    # Context beyond the data window is only shown in locator maps.
    if ticks is None:
        west,east=mid-w/2,mid+w/2;south,north=lat-h/2,lat+h/2
    ax.set_facecolor(water);ax.set_xlim(west,east);ax.set_ylim(south,north)
    extent=(west,south,east,north)
    outline=carto.clip(carto.land(data),extent,.08,.022)
    geo=carto.clip(region_fills(data),extent,.08,.022) if highlights else outline
    geo.plot(ax=ax,color=geo.iso3.map(highlights or {}).fillna(fill),edgecolor='none',lw=0,aspect=None,zorder=0)
    first=len(ax.collections)
    outline.boundary.plot(ax=ax,color='#85979b',lw=.32,aspect=None,zorder=.1)
    carto.mark(ax,first,'region')
    ax.set_aspect('auto');ax.set_xlim(west,east);ax.set_ylim(south,north)
    if ticks is not None:
        ax.set_xticks(ticks[0],[degree(v,False) for v in ticks[0]])
        ax.set_yticks(ticks[1],[degree(v,True) for v in ticks[1]])
    else:ax.set_xticks([]);ax.set_yticks([])
    frame(ax)


def locators(ax,panels,colors=None):
    for i,(letter,(w,s,e,n)) in enumerate(panels.items()):
        a=np.linspace(0,1,40);lon=np.r_[w+(e-w)*a,a*0+e,e-(e-w)*a,a*0+w];lat=np.r_[a*0+s,s+(n-s)*a,a*0+n,n-(n-s)*a]
        x,y=TR.transform(lon,lat);col=colors[i] if colors else '#3c4558'
        ax.plot(x,y,color=col,lw=.66,zorder=8)


def read(opt,path):return pd.read_csv(opt.data/(path+'.csv'))
