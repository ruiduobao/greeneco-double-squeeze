"""全国与局地的空间对照、竞争损失、收紧效应与区域案例。"""
from layout import *
import cells

# 列为全国潜力降幅，行为局地匹配率损失，两轴的分级在地图与散点图中共用。
BIV=np.array([['#d8eee5','#78c9c3','#0b8688'],['#f3cc95','#aa9fb9','#466d9e'],['#eb8056','#b84965','#532962']])
NAMES={'CHN':'China','ESP':'Spain','BRA':'Brazil','DEU':'Germany','IND':'India','GBR':'United Kingdom','JPN':'Japan','ZAF':'South Africa'}


def guide(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.4,color='#dce3e7')
    ax.spines['left'].set_color(EDGE)


def fig1(opt):
    d=read(opt,'revision/fig1_display_data').set_index('iso3');assert len(d)==117 and d.index.is_unique
    u=d.potential_contraction_pct;v=d.sfc_decline_pp
    x=np.digitize(u,[25,75]);y=np.where(v==0,0,np.where(v<25,1,2))
    colors=BIV[y,x];counts=np.zeros((3,3),int);np.add.at(counts,(y,x),1)
    assert counts.tolist()==[[15,27,27],[3,11,12],[2,5,15]] and counts.sum()==len(d)
    p=Plate('Fig1',153)
    a=p.panel('a','National potential loss and local matching loss',1.2,7.5,131,62.1,head=1.4,base=3)
    world(a,opt.data,dict(zip(d.index,colors)),grid=False)
    map_tags(a,opt.data,{'GBR':(-34,54),'CHN':(158,28),'IND':(68.4,-11.7),'JPN':(165,42),'ESP':(-34.4,45.1),'BRA':(-17.9,-19),'ZAF':(44,-40.5)})
    gx,gy=xy('DEU',opt.data)
    a.scatter(gx,gy,s=9,c=INK,edgecolors='white',lw=.6,zorder=7)
    label(a,gx,gy,'DEU',-4,30,size=6.9)
    p.text(180.6,3.1,'Core to extended protection, 50 km',7.45,SUB,ha='right')
    # 二维色标，单元格数字为该类别内的统计单元数。
    x0=146.6;cw=11.25;y0=20.2
    key=p.box(x0,y0,cw*3,cw*3);key.set_xlim(0,3);key.set_ylim(0,3);key.set_axis_off()
    p.text(x0+cw*1.5,11.6,'National loss (%)',7.6,ha='center',weight='bold')
    for i,lab in enumerate(('<25','25 to <75','≥75')):
        p.text(x0+cw*(i+.5),16.9,lab,6.95,ha='center')
    for j,lab in enumerate(('0','(0, 25)','≥25')):
        p.text(x0-1.35,y0+cw*(2.5-j),lab,7,ha='right')
        for i in range(3):
            key.add_patch(Rectangle((i+.012,j+.012),.976,.976,fc=BIV[j,i],ec='none'))
            txt(key,i+.5,j+.5,str(counts[j,i]),9.2,'white' if i==2 or j==2 and i==1 else INK,weight='bold')
    p.text(133.8,y0+cw*1.5,'Matching loss (pp)',7.55,ha='center',weight='bold',rotation=90,rotation_mode='anchor')
    p.text(x0+cw*1.5,57.3,'Countries and territories',6.95,SUB,ha='center')
    p.legend(x0+cw*1.5,63.8,[swatch('No paired estimate',NO)],sz=7.1)
    b=p.panel('b','Paired losses at 50 km',13.2,90.5,73.4,50.1,head=1.4,base=75.3)
    c=p.panel('c','Matching before and after tightening',101.5,90.5,79,50.1,head=101.5,base=75.3)
    c.set_axis_off();c=p.box(128,90.5,38,50.1)
    # 频数直方图的边界与散点图完全一致。相同纵坐标的点不做抖动。
    marginal=p.box(13.2,79.7,73.4,8.9);right=p.box(87.6,90.5,10.4,50.1)
    xt=np.arange(0,101,10);yt=np.arange(0,81,10)
    h1=marginal.hist(u,bins=xt,color='#65b9b3',edgecolor='white',lw=.48)[0]
    h2=right.hist(v,bins=yt,color='#b65c7a',edgecolor='white',lw=.48,orientation='horizontal')[0]
    assert h1.sum()==h2.sum()==len(d)
    marginal.set_xlim(-2,102);right.set_ylim(-4,84);marginal.set_axis_off();right.set_axis_off()
    b.set(xlim=(-2,102),ylim=(-4,84),xticks=[0,25,50,75,100],yticks=[0,25,50,75],xlabel='National potential loss (%)',ylabel='Joint matching loss (pp)')
    b.axhline(0,color=GRID,lw=.48,zorder=0)
    chosen=d.index.isin(NAMES)
    b.scatter(u[~chosen],v[~chosen],s=17,c=colors[~chosen],edgecolors='#42575d',lw=.25,zorder=4,alpha=.84)
    ab=np.polyfit(u,v,1);r=np.corrcoef(u,v)[0,1];assert abs(r-.287223)<1e-5
    b.plot([0,100],np.polyval(ab,[0,100]),ls=(0,(4,2)),color='#313a47',lw=1.0,zorder=1)
    p.text(97.2,75.5,f'Pearson r = {r:.3f}   (n = {len(d)})',7.45,SUB,ha='right')
    b.scatter(u[chosen],v[chosen],s=26,c=colors[chosen],ec='#132637',lw=.8,zorder=7)
    for code,dx,dy in [('CHN',-14,9),('ESP',7,13),('GBR',-22,5),('IND',-31,3),('BRA',-10,-11)]:
        label(b,u[code],v[code],code,dx,dy,size=6.9)
    # 放大右下角的全体样本，保持数据坐标，分开显示低基线和高基线下很接近的降幅。
    detail=(u.between(82,100)&v.between(0,4)).to_numpy()
    assert detail.sum()==26 and set(d.index[detail&chosen])=={'DEU','JPN','ZAF'}
    b.add_patch(Rectangle((82,-1.8),18.8,6.1,fc='none',ec=INK,lw=.68,ls=(0,(3,1.8)),clip_on=False,zorder=8))
    z=p.box(18.6,92.6,28.2,15.3)
    z.set(xlim=(82,100.8),ylim=(-.45,4.3),xticks=[85,90,95,100],yticks=[0,2,4])
    z.tick_params(labelsize=6.35,pad=1.5,length=1.4)
    for spine in z.spines.values():spine.set_visible(True);spine.set_color(EDGE);spine.set_linewidth(.55)
    z.scatter(u[detail],v[detail],s=10,fc=colors[detail],ec=SUB,lw=.28,zorder=3)
    z.scatter(u[detail&chosen],v[detail&chosen],s=16,fc=colors[detail&chosen],ec=INK,lw=.58,zorder=4)
    for code,dx,dy in [('DEU',0,13),('JPN',-17,8.0),('ZAF',-16,-6)]:
        label(z,u[code],v[code],code,dx,dy,size=6.4)
    group=d.loc[list(NAMES)].sort_values('potential_contraction_pct');ii=np.arange(len(group))
    clean_table(c,['']*len(ii));c.set(xlim=(-5,105),xticks=[0,25,50,75,100],xlabel='Matched demand (%)')
    c.set_axisbelow(True);c.grid(axis='x',lw=.38,color=GRID,zorder=-3)
    first=100*group.s2_sfc_50km;last=100*group.fix_s3_sfc_50km
    assert np.allclose(first-last,group.sfc_decline_pp)
    c.hlines(ii,last,first,color='#90a5b6',lw=1.9,zorder=2)
    c.scatter(first,ii,marker='o',s=34,fc='white',ec=CORE,lw=1.35,zorder=4)
    c.scatter(last,ii,marker='D',s=15.6,c=FIX,ec='white',lw=.4,zorder=5)
    # 数值列沿共同基线对齐，百分比与百分点分列。
    p.legend(147,84,[point('Core',CORE,'o',4.8,False),point('Extended',FIX,'D',4.2)],sz=7.15,gap=1.15)
    p.text(119.6,84,'National\nloss (%)',6.95,SUB,ha='center',weight='bold')
    p.text(174.1,84,'Local\nloss (pp)',6.95,SUB,ha='center',weight='bold')
    for i,(code,item) in enumerate(group.iterrows()):
        pos=90.5+50.1*(i+.53)/len(ii)
        p.text(102,pos,code,7.25,INK,weight='bold')
        p.text(123.1,pos,f'{item.potential_contraction_pct:.1f}',7.5,SUB,ha='right')
        p.text(177.6,pos,f'{item.sfc_decline_pp:.1f}',7.65,FIX,ha='right',weight='bold')
    p.compare(['bc']);return p


def fig2(opt):
    q=read(opt,'revision/Fig2_country_boxplot_data');g=read(opt,'revision/Fig2_global_S2_curve_data')
    z=read(opt,'revision/Fig2_top10_country_null_summary_50km');r=read(opt,'revision/Fig2_top10_country_null_replicates_50km')
    d=q[q.radius_km==50].set_index('iso3'); assert len(d)==119 and len(q)==714
    p=Plate('Fig2',158)
    a=p.panel('a','Competition loss at 50 km',1.5,9.2,114.6,54.3,head=1.5,base=3.1)
    b=p.panel('b','Demand met at each radius',128.8,9.2,50.6,54.3,head=117.4,base=3.1)
    pal=['#acd9d5','#fae4a6','#f9b957','#e88232','#bd462f','#732344']
    world(a,opt.data,classes(d.cl*100,[0,2,5,10,20],pal),grid=False)
    map_tags(a,opt.data,{'ESP':(-34.6,46.2),'IND':(68.4,-12.4),'CHN':(157.5,29.5),'JPN':(163,42),'BRA':(-20.8,-15.4)})
    p.key(5,70.2,84,pal,['0','(0, 2]','(2, 5]','(5, 10]','(10, 20]','>20'],'Competition loss (% of demand)',[swatch('No demand',NO)])
    v=g.ia*100;w=g.sfc*100
    assert list(g.radius_km)==RADII and np.allclose(v-w,g.joint_matching_gap_pp)
    radius(b);b.set(ylim=(0,104),yticks=np.arange(0,101,20),ylabel='Share of demand (%)')
    b.fill_between(X,w,v,color='#f6d49a',zorder=1)
    b.plot(X,v,'s-',color=TEAL,ms=4,mew=1,mfc='white');b.plot(X,w,'o-',color=CORE,ms=4.4,mew=.55,mec='white')
    # 数值为两条曲线的垂直差，避免让图例覆盖每个半径的差值标注。
    for i,n in enumerate(v-w):
        txt(b,i+(.28 if i==0 else -.04),v.iloc[i]+(17.4 if i==0 else 11.2 if i==4 else 7.6),f'{n:.1f}',7.15,DARK_ORANGE,weight='bold')
    p.legend(130.8,9.6,[line('Independent access',TEAL,'s'),line('Joint matching',CORE,'o'),swatch('Difference (pp)','#f6d49a')],sz=6.85,loc='upper left',ncol=1)
    c=p.panel('c','Competition share of the shortfall',13,96,59.3,47.6,head=1.5,base=81.5)
    data=[q.loc[(q.radius_km==r0)&q.ratio_defined,'crowding_of_unmatched_pct'].to_numpy() for r0 in RADII]
    assert [len(t) for t in data]==[109,83,67,47,29,20]
    c.set(xlim=(-.5,5.5),ylim=(-5,105),yticks=[0,25,50,75,100],ylabel='Share of unmet demand (%)',xlabel='Search radius (km)')
    guide(c)
    # 每组左侧展示全部原值，右侧展示同一批观测的四分位区间和须线。
    c.boxplot(data,positions=X+.15,widths=.32,whis=1.5,patch_artist=True,showfliers=False,manage_ticks=False,
              medianprops={'lw':1.38,'color':'#7c3717'},boxprops={'facecolor':'#f7d59e','edgecolor':'#bc681c','lw':.83},
              whiskerprops={'lw':.85,'color':'#98511c'},capprops={'lw':.88,'color':'#98511c'})
    for i,t in enumerate(data):
        jitter=np.linspace(-.39,-.072,len(t))[np.argsort(np.argsort((np.arange(len(t))*.61803399)%1))]
        c.scatter(i+jitter,t,s=5.5,color='#ba621d',edgecolor='white',lw=.14,alpha=.68,zorder=3)
    c.set_xticks(X,[str(k)+'\n('+str(len(vals))+')' for k,vals in zip(RADII,data)])
    p.text(13.1,88,'Countries and territories with unmet demand',6.95,SUB)
    # 两组均保留观测、每个重复及均值±样本标准差，不对波动幅度加最小值。
    ids=z.sort_values('rank_by_S2_units').iso3.drop_duplicates().tolist()
    small=[k for k in ids if max(r.loc[r.iso3.eq(k),'cl'].max()*100,z.loc[z.iso3.eq(k),'mean_cl_pct'].max())<4]
    large=[k for k in ids if k not in small];assert len(large)==len(small)==5
    p.legend(137.5,88.1,[point('Observed','#c06718','D',4.4),point('N1 mean ± SD',CORE),point('N2 mean ± SD',FIX,'s')],sz=7.1,gap=1.25)
    for ix,(keys,lim,ticks) in enumerate([(large,(-1.5,36),range(0,36,5)),(small,(-.42,4.1),range(5))]):
        if not ix:
            e=p.panel('d','Observed and simulated competition at 50 km',87.3,96,42.7,47.6,head=78.1,base=81.5)
        else:e=p.box(141.9,96,37.5,47.6)
        clean_table(e,keys);e.set(xlim=lim,xticks=list(ticks));e.axvline(0,color='#b4c1c9',lw=.59,zorder=0)
        p.text([108.7,160.65][ix],93.1,['Full scale','Low values, expanded scale'][ix],6.95,SUB,ha='center',weight='bold')
        for i,k in enumerate(keys):
            df=z[z.iso3==k].set_index('model');obs=df.loc['real','mean_cl_pct']
            for model,dy,col,m in [('N1',-.245,CORE,'o'),('N2',.245,FIX,'s')]:
                row=df.loc[model];values=r[(r.iso3==k)&(r.model==model)].cl*100
                assert lim[0]<=min(values.min(),row.mean_cl_pct-row.sample_sd_cl_pp) and max(values.max(),row.mean_cl_pct+row.sample_sd_cl_pp)<=lim[1]
                assert np.isclose(values.std(ddof=1),row.sample_sd_cl_pp,atol=2e-7) and len(values)==row.n_replicates
                assert np.isclose(values.mean(),row.mean_cl_pct,atol=2e-7)
                e.scatter(values,np.full(len(values),i+dy),s=5,c=mix(col,.35),lw=0,zorder=1)
                e.errorbar(row.mean_cl_pct,i+dy,xerr=row.sample_sd_cl_pp,fmt=m,ms=3.45,capsize=1.85,lw=1.02,color=col,mec=col,mew=.69,zorder=4)
            e.scatter(obs,i,marker='D',s=17,color='#c06718',edgecolor='white',lw=.4,zorder=6)
    p.text(133.35,153.4,'Competition loss (% of demand)',7.5,ha='center')
    p.compare(['ab','cd']);return p


def fig3(opt):
    d=read(opt,'revision/fig3_mechanism_50km').set_index('iso3')
    s=read(opt,'revision/fig3_global_shares_50km').set_index('iso3')
    g=read(opt,'core/fig3_radius_decomposition')
    assert len(d)==119 and list(g.radius_km)==RADII and (d.gap==d.scarcity+d.crowding).all()
    assert d[['demand','gap','scarcity','crowding']].sum().tolist()==[213874,81831,37868,43963]
    assert s.index[:-1].tolist()==d.nlargest(5,'gap').index.tolist() and s.index[-1]=='Others'
    assert np.allclose(s.sum(),100) and np.allclose(s.iloc[:-1],100*d.loc[s.index[:-1],s.columns]/d[s.columns].sum())
    p=Plate('Fig3',149)
    a=p.panel('a','Main source of additional unmet demand at 50 km',1.5,11,108.4,51.4,head=1.5,base=3.2)
    b=p.panel('b','Shares of global totals (%)',121.4,11,60.4,51.4,head=111.2,base=3.2)
    palette={'scarcity':'#c14e72','crowding':'#eea544','no_loss':'#b5d9d6'}
    world(a,opt.data,d.larger_increment.map(palette).to_dict(),grid=False)
    positive=d.gap[d.gap>0].sort_values(ascending=False)
    assert len(positive)==48
    factor=.0046
    for code,amount in positive.items():
        x,y=xy(code,opt.data);size=amount*factor
        # 白色外描边用于隔开底图，半透明圆心保留所属类型的颜色。
        a.scatter(x,y,s=size,fc='none',ec='white',lw=1.28 if size>=2 else .5,zorder=4)
        a.scatter(x,y,s=size,fc='#17253930',ec=INK,lw=.78 if size>=2 else .32,zorder=5)
    for code,lon,lat in [('IND',68.4,-12.4),('CHN',159,29),('GBR',-35,54),('ESP',-35,43),('BRA',-17.9,-19)]:
        x,y=xy(code,opt.data)
        a.annotate(code,(x,y),xytext=TR.transform(lon,lat),ha='center',va='center',fontsize=7.0,weight='bold',color=INK,zorder=7,
                   arrowprops=dict(arrowstyle='-',lw=.58,color=INK,shrinkA=1,shrinkB=np.sqrt(positive[code]*factor)/2+1))
    keys=[('Scarcity','scarcity'),('Competition','crowding'),('No loss','no_loss')]
    p.legend(54.8,66.3,[swatch(f'{t} ({(d.larger_increment==k).sum()})',palette[k]) for t,k in keys]+[swatch('No demand',NO)],sz=6.95,gap=1.05)
    for lx,n in zip([41,62.2,85],[2000,15000,50000]):
        p.fig.add_artist(Line2D([lx/WIDTH_MM],[1-73.3/p.h],marker='o',ms=np.sqrt(factor*n),mec=INK,mfc='#17253930',mew=.74,ls='none',transform=p.fig.transFigure))
        p.text(lx+4.1,73.3,f'{n:,}',7.1)
    p.text(4,73.3,'Added gap (units)',7.25,weight='bold')
    # 每列用同一 0 至 100% 尺度，数值与相邻条形完全分开。
    b.set(xlim=(0,4),ylim=(6,0));b.set_axis_off()
    for j,(title,col) in enumerate(zip(['Demand','Gap','Scarcity','Competition'],[CORE,TEAL,SCARCE,DARK_ORANGE])):
        txt(b,j+.5,-.27,title,6.9,col,weight='bold')
        for i,val in enumerate(s.iloc[:,j]):
            txt(b,j+.5,i+.345,f'{val:.1f}',8.05,col if i==0 else INK,weight='bold' if i==0 or val>=10 else 'normal')
            b.add_patch(Rectangle((j+.08,i+.655),.84,.145,ec='none',fc='#e7ebee'))
            b.add_patch(Rectangle((j+.08,i+.655),.84*val/100,.145,ec='none',fc=CROWD if j==3 else col))
    for i,k in enumerate(s.index):txt(b,-.065,i+.4,k,7,INK,'right','bold' if i==0 else 'normal')
    p.text(146.4,66.4,'Net increase in competition loss',7.15,SUB,ha='center')
    p.text(146.4,72.1,f'India   {d.crowding["IND"]:,} of {d.crowding.sum():,} units',8.05,DARK_ORANGE,ha='center',weight='bold')
    c=p.panel('c','Joint matching',12.6,94.3,46.6,42,head=1.5,base=81.8)
    e=p.panel('d','Change in the shortfall',72.8,94.3,46.6,42,head=62,base=81.8)
    f=p.panel('e','Competition share of the added gap',133,94.3,46.6,42,head=122.4,base=81.8)
    for ax in (c,e,f):
        radius(ax)
        ax.axvspan(3.56,4.44,fc='#eaf0f4',ec='none',zorder=-5)
        ax.get_xticklabels()[4].set_weight('bold');ax.get_xticklabels()[4].set_color(INK)
    c.set(ylim=(0,100),yticks=[0,25,50,75,100],ylabel='Matched demand (%)')
    v=100*g.sfc_s2;w=100*g.sfc_fix_s3
    assert np.allclose(v-w,g.delta_sfc_pp)
    c.fill_between(X,v,w,fc='#e6e4f3');c.plot(X,v,'o-',color=CORE,ms=4.75,mec='white',mew=.5);c.plot(X,w,'s--',color=FIX,ms=4,mfc='white',mew=1)
    c.plot([4,4],[w.iloc[4]+3,v.iloc[4]-3],color=FIX,lw=.88);txt(c,3.44,43,f'{(v-w).iloc[4]:.1f} pp',7.2,INK,'right',weight='bold')
    p.legend(35.8,88.2,[line('Core',CORE,'o'),line('Extended',FIX,'s','--')],sz=7.2)
    v=g.delta_scarcity_pp;w=g.delta_crowding_pp
    assert np.allclose(v+w,g.delta_sfc_pp)
    e.set(ylim=(-5.5,43),yticks=[0,10,20,30,40],ylabel='Change in demand share (pp)');e.axhline(0,lw=.62,c=EDGE,zorder=3)
    e.bar(X,v,width=.72,color=SCARCE);e.bar(X,w,width=.72,bottom=w.gt(0)*v,color=CROWD)
    e.scatter(X,w+v,marker='D',s=17,color=INK,ec='white',lw=.5,zorder=4)
    txt(e,4,v.iloc[4]/2,f'{v.iloc[4]:.1f}',6.65,'white',weight='bold')
    txt(e,4,v.iloc[4]+w.iloc[4]/2,f'{w.iloc[4]:.1f}',6.65,INK,weight='bold')
    p.legend(96,88.2,[swatch('Scarcity',SCARCE),swatch('Competition',CROWD),point('Net',INK,'D',3.2)],sz=6.85,gap=.78)
    f.set(ylim=(-20,85),yticks=[-20,0,20,40,60,80],ylabel='Share of added gap (%)')
    f.axhline(0,lw=.55,c=EDGE);f.axhline(50,color='#82939c',ls=(0,(3,2)),lw=.65)
    ys=[g.crowding_share_of_increment_pct,g.crowding_share_of_increment_pct_excl_india,g.paired117_equal_weight_crowding_share_pct]
    for v,col,m,ls in zip(ys,[DARK_ORANGE,CORE,TEAL],['o','s','^'],['-','--',':']):
        f.plot(X,v,marker=m,c=col,ms=4.75,ls=ls,lw=1.5 if m=='o' else 1.1,mec='white',mew=.55)
    for i in [4,5]:txt(f,i-.12,ys[0].iloc[i]+9,f'{ys[0].iloc[i]:.1f}',7,DARK_ORANGE,weight='bold')
    p.legend(154.3,88.2,[line('Global',DARK_ORANGE,'o'),line('Excl. India',CORE,'s','--'),line('Equal',TEAL,'^',':')],sz=6.8,gap=.68)
    p.compare(['ab','cde']);return p


def fig4(opt):
    cases=read(opt,'cases/cases_country_summary').set_index(['iso3','protection_rule'])
    windows=read(opt,'cases/cases_map_window_summary').set_index(['iso3','protection_rule'])
    ids=['BRA','ESP','JPN'];regions=[(-72,-33,-32,5),(-12,35.4,4.5,46.5),(125,30,148,47)]
    flags=['S2','FIX_S3'];wins={}
    if opt.private:
        for k in ids:wins[k]=cells.load_window(opt.private/'cases_private',k)
    a_height=57.4
    widths=[cells.map_width_mm(wins[k],a_height) for k in ids] if wins else [57.11,41.56,40.51]
    gap=(165-sum(widths))/2;left=np.r_[13.3,13.3+np.cumsum(np.array(widths[:2])+gap)]
    p=Plate('Fig4' if wins else 'Fig4_panels_abc',194 if wins else 53)
    # 地图的经纬跨度相同，纬度决定各列的实际宽度。全国条形独立使用相同的物理长度。
    for j,k in enumerate(ids):
        x=left[j];w=widths[j];site=windows.loc[(k,'S2')];lon=site.window_lon0_deg+.25;lat=site.window_lat0_deg+.25
        column=p.panel('abc'[j],NAMES[k],x,7,w,41,head=x-4.8,base=3)
        column.set_axis_off()
        a=p.box(x,7,w,21.6)
        region(a,opt.data,regions[j],{k:'#75bdb6'},water='#f1f6f8',fill='#d9dfe1')
        a.scatter(lon,lat,s=52,marker='o',fc=INK,ec='white',lw=.88,zorder=3)
        a.scatter(lon,lat,s=7,marker='o',fc='white',ec='none',zorder=4)
        p.text(x+w,3.24,degree(lat,True)+', '+degree(lon,False),7.1,SUB,ha='right')
        assert cases.loc[(k,'S2')].units==cases.loc[(k,'FIX_S3')].units
        barw=34;leftbar=x+(w-barw-10.4)/2
        for row,k2 in enumerate(flags):
            v=cases.loc[(k,k2)];assert np.isclose(v.crowding+v.scarcity+v.published_sfc,1)
            y=31.3+row*6.0
            p.text(leftbar-1.24,y+1.8,['S2','S3'][row],7.1,[CORE,FIX][row],ha='right',weight='bold')
            axis=p.box(leftbar,y,barw,3.6);axis.set_axis_off();axis.set_ylim(0,1);axis.set_xlim(0,1)
            current=0.
            for value,color in zip([v.published_sfc,v.crowding,v.scarcity],[TEAL,CROWD,SCARCE]):
                axis.add_patch(Rectangle((current,0),value,1,fc=color,ec='none'));current+=value
            p.text(leftbar+44.7,y+1.81,f'{100*v.published_sfc:.2f}%' if v.published_sfc<.1 else f'{100*v.published_sfc:.1f}%',7.05,TEAL,ha='right',weight='bold')
    p.text(2.2,46.1,'National demand at 50 km, fixed cohort',7.5,weight='bold')
    p.legend(126,46.1,[swatch('Matched',TEAL),swatch('Competition loss',CROWD),swatch('Scarcity',SCARCE)],sz=7.45,gap=1.65)
    reason='Each half-degree window has the same north-south map scale. Its width depends on latitude. Each locator sits above its own two maps.'
    if not wins:
        p.compare(['abc'],unequal=[('abc',reason)]);return p
    for row,k2 in enumerate(flags):
        y=[56.2,122.3][row]
        p.text(2.75,y+a_height/2,['Core protection (S2)','Extended protection (S3, fixed cohort)'][row],7.75,[CORE,FIX][row],ha='center',weight='bold',rotation=90,rotation_mode='anchor')
        for j,k in enumerate(ids):
            x=left[j];w=widths[j];win=wins[k];site=windows.loc[(k,k2)]
            ax=p.panel(('def','ghi')[row][j],'',x,y,w,a_height,head=x-4.8,base=y-3.25)
            count,peak=cells.draw_map(ax,win,k2,k,annotate_max=(k=='ESP' and row==0))
            assert count==site.candidate_cells and (not count or peak==site.facilities_per_cell_max)
            assert len(win['fac_x'])==site.facilities_classified_total
            if row==0:
                p.text(x+w,y-2.95,f'{count:,} candidate cells',7.45,INK,ha='right',weight='bold')
                p.text(x,y-2.95,f'{int(site.facilities_classified_total):,} sites',7.1,SUB)
            else:
                lost=int(windows.loc[(k,'S2')].candidate_cells-count)
                assert lost==int(np.count_nonzero(cells.candidate_counts(win,'S2')[0]&~cells.candidate_counts(win,k2)[0]))
                p.text(x,y-2.95,f'{lost:,} lost',7.25,'#a34f30',weight='bold')
                p.text(x+w,y-2.95,f'{count:,} cells left',7.45,INK,ha='right',weight='bold')
            yy=6 if k!='ESP' else 36
            ax.plot([3,13],[yy,yy],lw=2.9,solid_capstyle='butt',color='white',zorder=8)
            ax.plot([3,13],[yy,yy],lw=1.35,solid_capstyle='butt',color=INK,zorder=9)
            txt(ax,8,yy+2.8,'10 km',6.8,INK,bbox=dict(facecolor=cells.LAND if k!='ESP' else cells.WATER,edgecolor='none',pad=1.0,alpha=.96),zorder=10)
    p.text(2.3,186.3,'Facilities per cell',7.45,weight='bold')
    p.legend(109,186.3,[swatch(t,c)for t,c in zip(['1','2–9','10–99','100 or more','Removed in S3'],[*cells.CELL,cells.REMOVED])],sz=7.25,gap=1.85)
    p.text(2.3,191.7,'Facility status',7.45,weight='bold')
    p.legend(109,191.7,[point('Fully matched',TEAL),point('Competition only',CROWD,'^'),point('Scarcity present',SCARCE,'s'),point('Candidate in Spain','#132b58','o',4.4,False)],sz=7.1,gap=1.24)
    p.compare(['abc','def','ghi'],['adg','beh','cfi'],[(r,reason)for r in ('abc','def','ghi')]);return p
