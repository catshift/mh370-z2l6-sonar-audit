"""Exact time extents for the three long scenarios and delays relative to published arrivals."""
from shifts import *
from windows import G
def evaluate(sn,low,high,p,band,margin=1.):
    r=records();r=r[(r.sn==sn)&(r.start<high-margin)&(r.stop>low+margin)]
    if not len(r):return None
    assert len(r)==1
    seq=r.seq.iloc[0]
    v=p[(p.sn==sn)&(p.seq==seq)&(p.t>=low)&(p.t<=high)]
    if not len(v):return None
    key='local_'+band
    peak=v.loc[v[key].idxmax()]
    row=dict(sn=sn,seq=seq,start=low,end=high,peak=peak.t,db=peak[key],n=len(v),first=v.rel.min(),last=v.rel.max(),
             inside=min(low-r.start.iloc[0],r.stop.iloc[0]-high))
    return row
def series(p,sn,band):
    a=p[p.sn.eq(sn)]
    z=a.pivot(index='seq',columns='rel',values='local_'+band)
    return z
def shifted(v,row):
    """Keep interval relative to logger start; require same frame count."""
    win=v.loc[:,row['first']:row['last']]
    assert win.shape[1]==row['n']
    q=win.dropna().max(axis=1)
    q.index=q.index-row['seq']
    return q[q.index>=0]
def strict(p):
    a=geometry('motion')
    g=a[(a[['all3315','all3376']].max(axis=1)>=5)&(a[['all3274','all3275']].max(axis=1)>=25)]
    assert len(g)==3 and set(g.site)=={'A83'}
    raw=pd.read_csv(ROOT.parent/'phase8/continuations.csv.gz')
    out=[];pack=[]
    for band in B:
        v={sn:series(p,sn,band) for sn in [3376,3274]}
        together=[]
        for i,row in g.iterrows():
            m={};ref=[]
            for sn,delta,label in [(3376,5.,'P'),(3274,25.,'V')]:
                d=row[f'dist{sn}'];u=row.emit+d/1500.-delta;w=row.emit+d/1486.+delta
                z=evaluate(sn,u,w,p,band)
                assert z is not None and z['inside']>=-.0001
                r=shifted(v[sn],z)
                assert abs(r[0]-z['db'])<1.e-5
                ref.append(r);m.update({label+'_'+k:x for k,x in z.items()})
            scor=pd.concat(ref,axis=1).dropna().min(axis=1)
            together.append(scor)
            params=raw.loc[i,['alt','kt','b','seconds2','from_first']].to_dict()
            out.append(dict(i=i,band=band,case=row['case'],lon=row.lon,south=row.south,emit=row.emit,**params,**m,score=scor[0]))
        mx=pd.concat(together,axis=1).dropna().max(axis=1)
        pack.append(dict(band=band,score=mx[0],n=len(mx)-1,ge=sum(mx[1:]>=mx[0]),q50=mx[1:].median(),q95=mx[1:].quantile(.95)))
    for name,r in [('strict',out),('strict_shift',pack)]:
        pd.DataFrame(r).to_csv(ROOT/f'{name}.csv',index=False,float_format='%.6f',lineterminator='\n')
    print(pd.DataFrame(pack).round(2).to_string(index=False))
def transfer(p):
    a=pd.read_csv(ROOT.parent/'phase14/arrivals.csv')
    a=a[a.source.eq('Table1')&a.ft.eq(20000)&a.lat_shift.eq(0)&a.lon_shift.eq(0)&a.angle_shift.eq(0)]
    assert len(a)==19
    r=[];pack=[];obs=sites()
    allrefs={}
    for sn in [3315,3376]:
        s=obs.loc[sn]
        v=series(p,sn,'main')
        for u in a.itertuples():
            base=dict(tag=u.tag,reported=u.utc,bearing=u.bearing,s=u.s,lon=u.lon,sn=sn)
            if np.isnan(u.s):
                r.append(dict(**base,rule='no_intersection'));continue
            lenp=G.inv(u.lon,-u.s,s.lon,s.lat)[2]
            d=u.range_km*1000
            for rule in ['same','different']:
                trial=[u.t+lenp/c1-d/c2 for c1,c2 in itertools.product([1486.,1500.],repeat=2) if c1==c2 or rule=='different']
                lo=min(trial)-5.;hi=max(trial)+5.
                arrival=u.t+(lenp-d)/1493.
                z=evaluate(sn,lo,hi,p,'main')
                q=dict(**base,rule=rule,delta=lenp-d,central=arrival,low=lo,high=hi,present=z is not None)
                if z:
                    a1=shifted(v,z)
                    cycle=round((arrival-(300 if sn==3376 else 0))/900)
                    a1=a1[a1.index+cycle<96]
                    assert abs(a1[0]-z['db'])<1.e-5
                    q.update(z,control_n=len(a1)-1,ge=sum(a1[1:]>=a1[0]),q50=a1[1:].median())
                    allrefs.setdefault(rule,[]).append(a1)
                r.append(q)
    for rule,refs in allrefs.items():
        mx=pd.concat(refs,axis=1).dropna().max(axis=1)
        pack.append(dict(rule=rule,tests=len(refs),score=mx[0],n=len(mx)-1,ge=sum(mx[1:]>=mx[0]),q50=mx[1:].median(),q95=mx[1:].quantile(.95)))
    for name,rows in [('transfer',r),('transfer_shift',pack)]:
        pd.DataFrame(rows).to_csv(ROOT/f'{name}.csv',index=False,float_format='%.6f',lineterminator='\n')
    print(pd.DataFrame(pack).round(2).to_string(index=False))
    df=pd.DataFrame(r)
    print(df[df.reported.isin(['00:39:02','00:49:58','00:54:30'])][['reported','rule','sn','central','present','peak','db','ge','control_n']].round(2).to_string(index=False))
if __name__=='__main__':
    p=usable(frames())
    strict(p);transfer(p)
