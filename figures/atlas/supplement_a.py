"""Supplementary figures 1 to 5. Country maps, observations and distributional checks."""
from layout import *


def countries(d):
    return d.assign(iso3=d.iso3.replace({'KOS':'XKX'})).set_index('iso3',verify_integrity=True)


def at50(d,scenario='S2_new'):
    return countries(d[(d.variant==scenario)&(d.radius_km==50)])


def figS1(opt):
    t=countries(read(opt,'evidence/S1_plot_data_country'))
    c=read(opt,'evidence/S1_plot_data_c');d=read(opt,'evidence/S1_plot_data_d')
    # All protected areas are read from the frozen null table. The eight-row display table is not rewritten.
    raw=next(x for x in (opt.data/'tables/si_d01_selectivity_null.csv').read_text('utf8').splitlines() if x.startswith('PA_ALL_ONLY,biodiv_area,'))
    fields=raw.split(',')
    assert ','.join(fields[:7])=='PA_ALL_ONLY,biodiv_area,1.227676631031435,1.211966218556603,1.204602538580661,1.221048559770975,0.0049751243781094'
    obs,mu,lo,hi,pval=map(float,fields[2:7])
    assert abs(pval-1/201)<1e-15 and np.allclose(d.loc[d.n_perm.eq(200),'empirical_p'],1/201)
    added=pd.DataFrame([{'test':'All PA / biodiversity','observed':obs,'null_mean':mu,'null_p025':lo,'null_p975':hi,'n_perm':200}])
    d=pd.concat([d.iloc[:3],added,d.iloc[3:]],ignore_index=True)
    d.loc[d.test.eq('PA / biodiversity'),'test']='Core PA / biodiversity'
    d.loc[d.test.eq('PA / threatened mammals'),'test']='Core PA / threat. mammals'
    p=Plate('FigS1',185.75)
    pal=['#feefbc','#cfe3c5','#7bcabc','#2aaba1','#27689b','#46366d']
    for j,(title,v) in enumerate([('Generation potential',t.cut_s2_pct),('Biodiversity exposure',t.bio_rel_s2_pct)]):
        x=1.6+92*j
        assert len(v)==195 and v.isna().sum()==60
        v=v.loc[v.notna()];assert len(v)==135 and (v==0).sum()==3
        ax=p.panel('ab'[j],title,x,7,87.8,41.4,base=3)
        world(ax,opt.data,classes(v,[0,10,25,50,75],pal))
        p.text(x+87.3,3.2,'Median  '+f'{v.median():.1f}%',7.2,TEAL,ha='right',weight='bold')
    p.text(3,54.8,'Loss from S1 to S2 (%)',7.25,weight='bold')
    p.key(38,53.3,110,pal,['0','(0, 10]','(10, 25]','(25, 50]','(50, 75]','>75'],extra=[swatch('Outside sample',NO)])
    ax=p.panel('c','Global generation potential',1.6,69,177.4,38,head=1.6,base=63)
    ax.set_axis_off();ax=p.box(37,69,84,38)
    p.legend(93,63,[swatch('Single technology',TEAL),swatch('Double counting','#d0dce3')],sz=7.15)
    clean_table(ax,c.scenario)
    ix=np.arange(len(c));col=[CORE if k=='S2' else EXT if k=='S3' else TEAL for k in c.scenario]
    ax.barh(ix,c.exclusive_potential,height=.57,color=col)
    ax.barh(ix,c.double_counting,left=c.exclusive_potential,height=.57,color='#d0dce3')
    ax.set(xlim=(0,550),xticks=np.arange(0,501,100),xlabel='Annual potential (PWh per year)')
    for i,v in enumerate(c.exclusive_potential):txt(ax,v-8,i,f'{v:.1f}',6.8,'white','right','bold')
    # The two endpoints are empirical mask versions. An offset scale preserves their separation.
    m=p.box(136,69,43,38);clean_table(m,['']*len(ix));m.set(xlim=(-1,21),xticks=[0,5,10,15,20],xlabel='Difference (PWh per year)')
    p.text(159,63,'Earlier mask minus current',7.1,SUB,ha='center',weight='bold')
    assert np.allclose(c.lower,c.exclusive_potential) and np.allclose(c.upper,c.legacy_pa_exclusive_potential)
    m.hlines(ix,0,c.upper-c.lower,color='#435c6d',lw=1.2)
    m.scatter(np.zeros(len(ix)),ix,c=col,s=13,zorder=3);m.scatter(c.upper-c.lower,ix,marker='|',s=31,c=INK,lw=1,zorder=4)
    for i,delta in enumerate(c.upper-c.lower):
        txt(m,delta+.72 if delta<=17 else delta-.75,i-.27,f'{delta:.1f}',6.55,INK,'left' if delta<=17 else 'right')
    ax=p.panel('d','Ecological selectivity',1.6,130,177.4,42.75,head=1.6,base=123)
    ax.set_axis_off();ax=p.box(37,130,74,42.75)
    ix=np.arange(len(d));clean_table(ax,d.test)
    ax.set(xlim=(.88,2.79),xticks=[1,1.4,1.8,2.2,2.6],xlabel='Selectivity ratio')
    ax.axvline(1,ls='--',lw=.62,color=EDGE)
    valid=d.n_perm.eq(200);assert valid.sum()==7 and d.null_mean.isna().eq(~valid).all()
    for ypos in (1.5,4.5,6.5):ax.axhline(ypos,lw=.72,c='#8499a5')
    p.text(120.65,123,'Observed',7.15,TEAL,ha='center',weight='bold')
    for i,ratio in enumerate(d.observed):
        txt(ax,3.04,i,f'{ratio:.3f}',7.15,TEAL,weight='bold')
    offset=np.where(valid,.137,0.)
    for j in ix[valid]:
        ax.plot([d.null_mean[j],d.observed[j]],[j+offset[j],j-offset[j]],lw=1.05,c='#93aeb6')
    ax.scatter(d.observed,ix-offset,c=TEAL,s=16,zorder=4);ax.scatter(d.null_mean[valid],(ix+offset)[valid],marker='D',s=10,fc='white',ec=INK,lw=.75,zorder=5)
    p.legend(80,123,[point('Observed',TEAL),point('Permutation mean',INK,'D',3.4,False)],sz=7)
    k=p.box(133,130,46,42.75);clean_table(k,['']*len(d));k.set(xlim=(-.023,.023),xticks=[-.02,0,.02],xlabel='Deviation from mean')
    p.text(157.5,123,'Permutation range (2.5–97.5%)',7.2,SUB,ha='center',weight='bold')
    last=float(np.flatnonzero(valid.to_numpy()).max())
    k.plot([0,0],[-.45,last+.45],ls=':',lw=.8,c=EDGE)
    lo=d.null_p025[valid]-d.null_mean[valid];hi=d.null_p975[valid]-d.null_mean[valid]
    assert lo.min()>=-.023 and hi.max()<=.023 and d.observed.between(.88,2.79).all()
    k.hlines(ix[valid],lo,hi,lw=1.38,color=CORE)
    for v in (lo,hi):k.scatter(v,ix[valid],marker='|',s=33,c=CORE,lw=1.0)
    for i in ix[~valid]:txt(k,0,i,'Not permuted',6.65,SUB)
    p.compare(['ab'],['cd'])
    return p


WINDOWS={'c':(-10,36,24,59),'d':(68,8,91.5,32),'e':(102,20,145,45)}


def facility_layer(ax,sites,global_map=False):
    for tech,marker,col in [('solar','o',PV),('wind','^',WIND)]:
        z=sites[sites.tech==tech]
        x,y=TR.transform(z.x.to_numpy(),z.y.to_numpy()) if global_map else (z.x,z.y)
        ax.scatter(x,y,marker=marker,c=col,s=z.marker_area_pt2*(.31 if global_map else .42),alpha=.58 if tech=='solar' else .76,
                   ec='none',rasterized=True,zorder=5)


def figS2(opt):
    root=opt.private/'复用补图/FigS02'
    z=pd.read_csv(root/'a_source.csv');assert len(z)==71068 and z.demand.sum()==213874
    lat=read(opt,'evidence/S2_b_source');top=read(opt,'evidence/S2_f_source').sort_values('rank')
    p=Plate('FigS2',192)
    a=p.panel('a','Facilities in conflict under core protection',1.6,8,133,63,base=3)
    world(a,opt.data,{},default='#e7ebe8');facility_layer(a,z,True)
    edge=['#784f82','#ae392f','#086d65'];locators(a,WINDOWS,edge)
    p.text(88,3.26,f'{len(z):,} sites',7.45,SUB,ha='right')
    for j,((letter,(w,s,e,n)),(lon,lat0)) in enumerate(zip(WINDOWS.items(),[(-36,45),(69,-13),(162,38)])):
        a.annotate(letter,TR.transform(np.clip(lon,w,e),np.clip(lat0,s,n)),xytext=TR.transform(lon,lat0),
                   color=edge[j],fontsize=9.3,weight='bold',va='center',ha='center',zorder=15,
                   arrowprops=dict(arrowstyle='-',color=edge[j],lw=.75,shrinkA=1.1,shrinkB=0))
    p.legend(112,3.3,[point('Solar PV',PV),point('Wind',WIND,'^')],sz=7.3,gap=1.5)
    b=p.panel('b','Demand by latitude',145,8,35,63,head=139.5,base=3)
    assert lat.solar_units.sum()+lat.wind_units.sum()==213874
    # Match the ordinate of each 5 degree band to the Equal Earth panel.
    def ordinate(v):return TR.transform(np.zeros_like(v),np.array(v))[1]/1e6
    lo,hi=ordinate(lat.south_deg),ordinate(lat.north_deg);y=(lo+hi)/2
    b.barh(y,lat.solar_units/1000,height=(hi-lo)*.87,color=PV)
    b.barh(y,lat.wind_units/1000,left=lat.solar_units/1000,height=(hi-lo)*.87,color=WIND)
    ticks=[-45,-15,15,45,75];b.set_yticks(ordinate(ticks),[degree(v,True) for v in ticks]);b.set_ylim(np.asarray(a.get_ylim())/1e6)
    b.set_xlabel('Demand (thousands)');b.tick_params(labelsize=6.6)
    names=['Central and western Europe','South Asia','East Asia']
    ticks=[([0,10,20],[40,50]),([70,80,90],[10,20,30]),([110,125,140],[25,35,43])]
    ratios=[(e-w)*np.cos(np.deg2rad((s+n)/2))/(n-s) for w,s,e,n in WINDOWS.values()]
    height=150/sum(ratios);x=8.3
    for j,(letter,(w,s,e,n)) in enumerate(WINDOWS.items()):
        sites=pd.read_csv(root/(letter+'_source.csv'));sites=sites[sites.in_summary_window]
        assert (sites.x.between(w,e)&sites.y.between(s,n)).all()
        units=sites.groupby('tech').demand.sum();assert [units.solar,units.wind]==[[1261,12259],[81367,25048],[33046,9185]][j]
        width=ratios[j]*height
        ax=p.panel(letter,names[j],x,86.6,width,height,head=x-5.3,base=81.7)
        ax.texts[0].set_color(edge[j])
        region(ax,opt.data,(w,s,e,n),ticks=ticks[j]);facility_layer(ax,sites)
        for side in ax.spines.values():side.set_color(edge[j]);side.set_linewidth(.86)
        p.text(x+width/2,86.6+height+7.4,f'{len(sites):,} sites    {sites.demand.sum():,} units',6.95,SUB,ha='center')
        x+=width+10.5
    f=p.panel('f','Ten largest national demands',2,149,177,31.6,head=1.6,base=143.7);f.set_axis_off()
    p.legend(78.1,143.7,[swatch('Solar PV',PV),swatch('Wind',WIND)],sz=7.25)
    p.text(146.5,143.7,'Technology mix',7.7,ha='center',weight='bold')
    assert np.array_equal(top.solar+top.wind,top.total) and top.total.is_monotonic_decreasing
    y=np.arange(len(top));total=p.box(12.1,149,72,31.6);mixax=p.box(113,149,66,31.6)
    for ax in (total,mixax):
        clean_table(ax,top.iso3);ax.tick_params(axis='y',labelsize=6.8)
        denom=1000 if ax==total else top.total/100
        ax.barh(y,top.solar/denom,height=.66,color=PV)
        ax.barh(y,top.wind/denom,left=top.solar/denom,height=.66,color=WIND)
    total.set(xlim=(0,110),xticks=[0,25,50,75,100],xlabel='Demand (thousand units)')
    mixax.set(xlim=(0,100),xticks=[0,25,50,75,100],xlabel='Share of national demand (%)')
    for i,n in enumerate(top.total):txt(total,130,i,f'{n:,}',6.8,INK,'right','bold')
    p.compare(['ab','cde'],unequal=[('cde','Identical height and local longitude scales corrected for latitude determine the three geographic widths.')])
    return p


def figS3(opt):
    d=at50(read(opt,'supplement/country_results'))
    cdf=read(opt,'supplement/move_distance_cdf');bins=read(opt,'supplement/move_distance_bins');s=read(opt,'supplement/move_distance_summary')
    assert set(d.index[d.mean_km.isna()])=={'SGP','NCL'} and len(d)==119
    p=Plate('FigS3',151)
    a=p.panel('a','Mean assigned distance (km) within 50 km, S2',1.6,9,112,53,base=3)
    pal=['#ceeac6','#83d1bd','#35a9ad','#266d9c','#3c407d','#502553']
    matched=d.mean_km.notna()
    colors=classes(d.loc[matched,'mean_km'],[1,2,5,10,20],pal)
    colors.update({k:'#c77c45' for k in d.index[~matched]})
    assert len(colors)==119
    world(a,opt.data,colors)
    p.key(2,66,76,pal,['≤1','(1, 2]','(2, 5]','(5, 10]','(10, 20]','>20'],extra=[swatch('No match','#c77c45'),swatch('No demand',NO)])
    b=p.panel('b','Cumulative share at 50 km',127.5,9,51.8,53,head=118,base=3)
    b.set(xlim=(0,50),ylim=(0,102),xticks=[0,10,20,30,40,50],yticks=[0,25,50,75,100],xlabel='Distance (km)',ylabel='Matched units (%)')
    b.axhline(50,lw=.55,ls='--',c=EDGE);b.axvline(5,lw=.55,ls='--',c=EDGE)
    cols=[13.2,73.2,133.2];axes=[]
    for j,title in enumerate(['Distance bands at 50 km','Median and spread','Assigned beyond 5 km']):
        axes.append(p.panel('cde'[j],title,cols[j],92,46.3,43,head=1.6+60*j,base=82))
    c,u,v=axes
    txt(b,27.3,38,"Median (km)",7.2,INK,"left","bold")
    for j,(variant,col,m) in enumerate(zip(VAR,VCOL,MARK)):
        z=cdf[(cdf.variant==variant)&(cdf.radius_km==50)]
        assert z.dist_km.is_monotonic_increasing and z.cdf.is_monotonic_increasing
        b.plot(z.dist_km,z.cdf*100,c=col,ls=['-',(0,(4,2.6)),(0,(1.4,1.7))][j],lw=[1.6,1.15,1.55][j])
        median=s.loc[s.variant.eq(variant)&s.radius_km.eq(50),'median_km'].item()
        txt(b,27.3,29-j*8.5,['S2','Full S3','Fixed cohort'][j],6.95,col,'left')
        txt(b,49,29-j*8.5,f'{median:.2f}',7.1,col,'right','bold')
        z=bins[(bins.variant==variant)&(bins.radius_km==50)&(bins.bin_label!='50-100')]
        assert len(z)==8 and np.isclose(z.share_pct.sum(),100)
        c.barh(np.arange(8)+(j-1)*.245,z.share_pct,height=.23,color=col)
        z=s[s.variant==variant].set_index('radius_km').loc[RADII]
        u.fill_between(X,z.p25_km,z.p75_km,fc=col,alpha=.13)
        u.plot(X,z.median_km,c=col,marker=m,ms=[5.5,4,4.3][j],mec='white',mew=.5,lw=[1.6,1.2,1.5][j])
        if j==0:u.plot(X,z.mean_km,c=col,ls='--',lw=.95)
        v.plot(X,100*(1-z.share_le_5km),c=col,marker=m,ms=[5.6,4.1,4.2][j],mec='white',mew=.45,lw=[1.65,1.08,1.4][j],ls=['-','--','-'][j])
    c.set_yticks(np.arange(8),['≤0.25','0.25–0.5','0.5–1','1–2','2–5','5–10','10–20','20–50']);c.invert_yaxis();c.set_xlabel('Matched units (%)');c.tick_params(labelsize=6.65)
    for ax in (u,v):radius(ax)
    u.set(ylabel='Distance (km)',ylim=(0,None));v.set(ylabel='Matched units (%)',ylim=(-3,86),yticks=[0,20,40,60,80])
    assert (1-s.share_le_5km).max()*100<v.get_ylim()[1]
    p.legend(88,76,[point('S2',CORE,'o'),point('Full S3',EXT,'^'),point('Extended (fixed cohort)',FIX,'s')],gap=1.35,sz=7.1)
    p.text(4.2,87,'Distance (km)',6.7,SUB);p.legend(96,87,[swatch('IQR','#d3cadf'),line('S2 mean',CORE,ls='--')],sz=6.65)
    txt(v,4.82,83.2,f'{100*(1-z.share_le_5km.iloc[-1]):.1f}%',7.2,FIX,'right','bold')
    p.compare(['ab','cde']);return p


def figS4(opt):
    d=read(opt,'supplement/paired_k_truncation_all');g=read(opt,'supplement/pooled_results')
    t=at50(d);assert len(d)==1626 and (t.exact_minus_greedy_pp==0).sum()==87
    p=Plate('FigS4',151)
    a=p.panel('a','Maximum flow minus truncated greedy (S2, 50 km, pp)',1.6,10,111.5,52.7,base=3)
    pal=['#d8e4ec','#b8dfb9','#74c5a4','#2d9f84',EXACT,'#103e44']
    world(a,opt.data,classes(t.exact_minus_greedy_pp,[0,1,5,10,20],pal),grid=False)
    map_tags(a,opt.data,{'ESP':(-34.6,46.2),'IND':(68.4,-12.4),'CHN':(157.5,29.5),'ZAF':(44,-40.5)})
    p.key(3,68,84,pal,['0','(0, 1]','(1, 5]','(5, 10]','(10, 20]','>20'],extra=[swatch('No demand',NO)])
    b=p.panel('b','Largest gains at 50 km (S2)',126.5,10,52.5,52.7,head=118,base=3)
    z=t.exact_minus_greedy_pp.nlargest(10);clean_table(b,z.index);ii=np.arange(len(z))
    palette=classes(z,[0,1,5,10,20],pal);b.barh(ii,z,height=.59,color=[palette[k] for k in z.index],zorder=3)
    b.set(xlabel='Matching gain (pp)',xticks=[0,10,20,30],xlim=(0,32))
    for i,n in enumerate(z):txt(b,n+.77,i,f'{n:.1f}',7.1,INK,'left','bold')
    c=p.panel('c','Global matching gain',12,91,46.8,45,head=1.6,base=81)
    f=p.panel('d','Paired estimates at 50 km',72.2,91,46.8,45,head=61.8,base=81)
    e=p.panel('e','National distribution',132.4,91,46.8,45,head=122,base=81)
    for ax in (c,e):radius(ax);ax.set_ylabel('Matching gain (pp)');ax.set_ylim(-1,34);ax.set_yticks([0,10,20,30]);soft_grid(ax)
    f.plot([0,100],[0,100],c=EDGE,lw=.7,ls='--')
    for j,(variant,col,m) in enumerate(zip(VAR[:2],VCOL,MARK)):
        z=g[g.variant==variant].set_index('radius_km').loc[RADII]
        gain=100*(z.sfc-z.greedy_k30)
        c.plot(X,gain,c=col,marker=m,ms=4.45,mec='white',mew=.55)
        txt(c,4.8 if not j else 5.28,gain.iloc[-1]+1.85 if not j else gain.iloc[-1]-3.65,f'{gain.iloc[-1]:.1f}',7,col,'right','bold')
        z=at50(d,variant);f.scatter(z.greedy_k30*100,z.sfc*100,marker=m,fc='none' if j else mix(col,.62),ec=col,lw=.55,s=12,alpha=.85)
        z=d[(d.variant==variant)&(d.units>=50)].groupby('radius_km').exact_minus_greedy_pp.quantile([.5,.75,.9]).unstack().loc[RADII]
        e.fill_between(X,z[.5],z[.9],color=col,alpha=.14);e.plot(X,z[.75],c=col,marker=m,mec='white',mew=.55,ms=4)
        if not j:e.plot(X,z[.9],color=col,ls='--',lw=1)
    txt(f,96,9,'1:1 reference',6.85,SUB,'right')
    f.set(xlim=(-4,104),ylim=(-4,104),xticks=[0,25,50,75,100],yticks=[0,25,50,75,100],xlabel='Truncated greedy (%)',ylabel='Maximum flow (%)')
    p.legend(91.5,86,[point('S2',CORE),point('Full S3',EXT,'^'),line('75th percentile',SUB),swatch('50th to 90th','#dfd9e6'),line('S2 90th',CORE,ls='--')],gap=1.5,sz=6.8)
    p.compare(['ab','cde']);return p


def figS5(opt):
    d=read(opt,'supplement/capacity_weighted_sfc_by_country');g=read(opt,'supplement/capacity_weighted_sfc')
    p=Plate('FigS5',153)
    ds=[at50(d,k) for k in VAR[:2]]
    pal=['#733656','#bc5575','#e99583','#f5d6bf','#b8c7d2','#bdede0','#70cbb6','#168b83','#005861']
    for j,(k,n) in enumerate(zip(ds,['Core protection (S2)','Full cohort (S3)'])):
        x=1.6+92*j;a=p.panel('ab'[j],n,x,7,87.8,41.4,base=3)
        delta=k.delta_sfc_pp
        assert np.allclose(delta,100*(k.potential_weighted_sfc-k.unweighted_sfc))
        colors={key:pal[4+int(np.sign(val))*(1+np.searchsorted([.5,1,3],abs(val)))] for key,val in delta.items()}
        world(a,opt.data,colors);p.text(x+87.5,3.3,f'n = {len(k)}',7,SUB,ha='right')
    p.text(79,51.7,'Potential minus demand weighting at 50 km (pp)',7.35,ha='center',weight='bold')
    p.text(3,51.7,'Lower',7.15,pal[0],weight='bold');p.text(154,51.7,'Higher',7.15,pal[-1],ha='right',weight='bold')
    p.key(3,56.1,152,pal,['<−3','[−3, −1)','[−1, −0.5)','[−0.5, 0)','0','(0, 0.5]','(0.5, 1]','(1, 3]','>3'],extra=[swatch('No demand',NO)])
    a=p.panel('c','Global matching rates',13,78,71.5,61,head=1.6,base=66.8)
    b=p.panel('d','Largest weighting effects at 50 km',106,78,71.5,61,head=95.5,base=66.8)
    radius(a);a.set(ylim=(0,92),yticks=[0,20,40,60,80],ylabel='Matched share (%)')
    txt(a,-.08,84,'Effect at 50 km (pp)',7.15,INK,'left','bold')
    p.legend(48,72,[line('Units',INK),line('Potential',INK,ls='--')],gap=1.6)
    p.legend(142,72,[point('S2',CORE),point('Full S3',EXT,'^')],gap=2)
    v=pd.concat([k.delta_sfc_pp for k in ds],axis=1,keys=['S2','S3']).loc[ds[0].index[ds[0].n_total>=200]]
    v=v.loc[v.abs().max(axis=1).nlargest(12).index];ii=np.arange(12)
    clean_table(b,v.index);b.axvline(0,color=EDGE,lw=.65);b.hlines(ii,v.S2,v.S3,lw=1.6,color='#b8c6d2')
    for j,(variant,col,m) in enumerate(zip(VAR[:2],VCOL,MARK)):
        z=g[g.variant==variant].set_index('radius_km').loc[RADII]
        txt(a,-.08,76-j*7,['S2','Full S3'][j],7.15,col,'left')
        txt(a,1.32,76-j*7,f'{z.delta_sfc_pp.loc[50]:+.2f}'.replace('-', '−'),7.4,col,'right','bold')
        a.plot(X,z.unweighted_sfc*100,c=col,marker=m,mec='white',mew=.55,ms=5.4)
        a.plot(X,z.potential_weighted_sfc*100,c=col,marker=m,ms=3.5,mfc='white',mec=col,lw=1.1,ls='--')
        b.scatter(v.iloc[:,j],ii,s=20,c=col,marker=m,ec='white',lw=.36,zorder=4)
    b.set(xlim=(-5,8),xticks=[-4,-2,0,2,4,6,8],xlabel='Potential minus demand weighting (pp)');assert np.nanmin(v.to_numpy())>=-5 and np.nanmax(v.to_numpy())<=8
    p.compare(['ab','cd']);return p
