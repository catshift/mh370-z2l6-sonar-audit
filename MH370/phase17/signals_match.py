"""Time/bearing checks with a larger explicitly held-out track family.
Only applying the direct-path signal assumption of phase14/matches.py.
"""
from cross import *
import sys
sys.path.insert(0,str(D.parent/'phase14'))
import arrival as h
sys.path.insert(0,str(D.parent/'phase16'))
import windows as w,shifts as shf
def prepare():
    q=sites();x=q.x.values;y=q.y.values
    f=pd.read_csv(D/'forward_fits.csv.gz').iloc[q.tid.values]
    v=f.gs0019.values*1852./3600.
    x2,y2,_=G.fwd(f.lon.values,-f.south.values,f.az0019.values,v*(h.T2-h.T0))
    b,_,d=G.inv(x2,y2,x,y)
    err=np.abs((b-f.az0019.values+180.)%360.-180.)
    assert err.max()<1.e-5
    q['emit']=h.T2+d/v
    k=['tid','level','warm','err','rule']
    z=pd.read_csv(D/'disk.csv.gz');j=q.merge(z[k].assign(stable=True),on=k,how='left',validate='one_to_one')
    assert len(j)==len(q) and j.stable.notna().sum()==1185
    q['stable']=j.stable.notna()
    q['lon']=x;q['south']=-y
    return q
def score(a,t0,az0,site):
    angle,m=h.bearing(a.x.values,a.y.values,site=site)
    emit=a.emit.values
    summary=[];random=[];coincident=[]
    rng=np.random.default_rng(241208);perm=np.argsort(rng.random((50000,len(t0))),axis=1)
    ix=np.arange(len(t0));base=site==h.SITE
    groups={'broad':np.ones(len(a),bool)}
    if base:groups.update(fast=a.rule.values<2,low=a.score.values<=6.,disk4=a.stable.values)
    modes={'near':(1486.,1500.)}
    if base:modes.update(mid=(1493.,1493.),wide=(1430.,1570.))
    for label,(slow,fast) in modes.items():
        left=emit+m/fast;right=emit+m/slow
        for scope,sel in groups.items():
            for tol in (1,3):
                hit=np.zeros((len(t0),len(t0)),bool)
                for k,(t,b) in enumerate(zip(t0,az0)):
                    idx=np.flatnonzero(sel&(abs(angle-b)<=tol))
                    r0=dict(site_lon=site[0],site_lat=site[1],model=scope,mode=label,tol=tol,i=k,time=t,bearing=b,n=len(idx),hits=0)
                    if len(idx):
                        u,v=left[idx],right[idx]
                        dt=np.maximum(0.,np.maximum(u-t,t-v))
                        i=idx[dt.argmin()]
                        ok=idx[dt<=5.]
                        hit[k]=((u[:,None]<=t0+5.)&(v[:,None]>=t0-5.)).any(axis=0)
                        assert bool(hit[k,k])==bool(len(ok))
                        r0.update(min_time=dt.min(),deg=angle[i]-b,hits=len(ok),best=i,seconds=emit[i],lon=a.x.iloc[i],lat=a.y.iloc[i],
                                  fits=a.tid.iloc[ok].nunique(),min_error=abs(angle[ok]-b).min() if len(ok) else np.nan)
                        if base and scope=='broad' and len(ok):
                            coincident.append(pd.DataFrame(dict(i=k,mode=label,tol=tol,idx=ok,angle=angle[ok],distance=m[ok],cfit=m[ok]/(t-emit[ok]))))
                    summary.append(r0)
                count=hit[ix,perm].sum(1)
                random.append(dict(site_lon=site[0],site_lat=site[1],model=scope,mode=label,tol=tol,possible=hit.sum(),
                    observed=hit.trace(),mean=count.mean(),any=(count>0).mean(),ge=(count>=hit.trace()).mean(),n=len(count)))
    return summary,random,coincident
def audio(a,c):
    if c.empty:return
    bank=shf.Bank()
    g=a.iloc[c.idx].reset_index(drop=True)
    for sn,v in w.index(g.x.values,g.y.values).items():g[f'dist{sn}']=v
    g['observation']=c.i.to_numpy();g['mode']=c['mode'].to_numpy();g['tol']=c.tol.to_numpy()
    out=[]
    for (k,mode,tol),d in g.groupby(['observation','mode','tol']):
        for st in ['P','V','PV']:
            paths=shf.predict(d,st,False)
            if st=='PV':
                rows=shf.collect(bank,paths)
            else:
                pieces=[]
                for sn,speed,t in paths[0]:
                    ok,j,y,x=bank.cols(t,sn)
                    ids=np.flatnonzero(ok)
                    # Both slots use identical samples for a single-instrument scan.
                    if len(ids):pieces.append(np.column_stack([ids,ids*0+j,y[ok],x[ok],ids*0+j,y[ok],x[ok],t[ok],t[ok]]))
                rows=np.concatenate(pieces) if pieces else np.empty((0,9))
            info=dict(i=k,mode=mode,tol=tol,stations=st,n=len(d),covered=len(np.unique(rows[:,0])))
            if len(rows):
                z=rows[np.unique(rows[:,1:7],axis=0,return_index=True)[1]]
                def best(h):return np.minimum(*shf.matrix(bank,z,h))[:,0].max()
                top=best(0)
                ref=[best(h) for h in sorted(set(shf.valid(bank,z,0))&set(shf.valid(bank,z,1)))]
                info.update(pairs=len(z),maximum=top,ge=sum(v>=top for v in ref),controls=len(ref))
            out.append(info)
    v=pd.DataFrame(out)
    if len(v):v.to_csv(D/'h01_recordings.csv',index=False,float_format='%.7f',lineterminator='\n')
    print(v.round(3).to_string(index=False)[:1100],flush=True)
def run():
    a=prepare();q=h.published().query("source=='Table1'")
    ss=[];zz=[];cc=[]
    start=time.monotonic()
    for dx in [0.,-.05,.05]:
        for dy in [0.,-.05,.05]:
            site=tuple(round(t,4) for t in [h.SITE[0]+dx,h.SITE[1]+dy])
            v,z,c=score(a,q.t.values,q.bearing.values,site)
            ss.extend(v);zz.extend(z);cc.extend(c)
            print(site,round(time.monotonic()-start,1),flush=True)
    for f,x in [('h01_match',ss),('h01_random',zz)]:pd.DataFrame(x).to_csv(D/(f+'.csv'),index=False,float_format='%.8f',lineterminator='\n')
    d=pd.DataFrame(ss)
    print(d.query("site_lon==114.1 and site_lat==-34.9 and model=='broad' and hits>0")[['mode','tol','time','hits','fits','min_error']].round(3).to_string(index=False),flush=True)
    if cc:
        ca=pd.concat(cc,ignore_index=True)
        ca.merge(a,left_on='idx',right_index=True).to_csv(D/'h01_cases.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        audio(a,ca)
if __name__=='__main__':run()
