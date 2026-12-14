"""Catalogued earthquake control. Event origins come solely from USGS ComCat."""
from catalog96 import P96,C96
from pathlib import Path
import sys
sys.path.insert(0,str(P96.parent/'phase94'))
from replay94 import *
def data(u,meta):
    fs=[];good=[];qc=[];traces=[]
    for j,s in enumerate(ST):
        a=next(u[u.station==s[1]].itertuples())
        if not a.status==200:
            good.append(False)
            fs.append(np.zeros((2,16800),dtype='f'));traces.append(None)
            continue
        v,m,z=decode(a,meta.loc[s[1],'sens'],a.begin,C96)
        qc.append(z)
        good.append(z['fraction']<.05)
        f=prep(v,s[-1])
        fs.append(f)
        e,mask=levels(v,m,j)
        traces.append((e,mask))
    return np.array(good),traces,np.stack([bank(f) for f in fs]),qc
def run():
    w=pd.read_csv(P96/'waveforms.csv',dtype={'loc':str})
    cat=pd.read_csv(P96/'events.csv').query('mag>=4.5')
    assert len(w)==4*len(cat)
    meta=metadata().set_index('station')
    grids=dict(original=grid(*mesh()[:2]),arc93=arc_grid())
    summary=[];peaks=[];qs=[];tests=[];ft=[];pos=[]
    for z in cat.itertuples():
        u=w[w.id==z.id]
        t0=u.origin.iloc[0]
        ok,tr,b,qc=data(u,meta)
        qs.extend(qc)
        tt,d=tau(z.lon,z.lat)
        arrival=tt+t0
        dt=np.arange(-600.,2401.,60.)
        amps=np.full((len(dt),4),np.nan)
        for j,st in enumerate(ST):
            if not ok[j]:continue
            e,gap=tr[j]
            p,at,noise,energy=station(dt+arrival[j],e,gap)
            amps[:,j]=p
            idx=dt==0
            shift=np.arange(-180.,180.1,.5)
            ix=np.rint(2*(arrival[j]+shift)).astype(int)
            level=10*np.log10(e[ix]/np.median(e[ix]))
            level[gap[ix]]=np.nan
            ft.append(pd.DataFrame(dict(id=z.id,station=st[1],dt=shift,db=level)))
            jmax=np.nanargmax(level)
            peaks.append(dict(id=z.id,station=st[1],mag=z.mag,lon=z.lon,lat=z.lat,km=d[j],tau=tt[j],pred=arrival[j],
                  db=p[idx][0],at=at[idx][0]-arrival[j],ctrl=np.sum((p>=p[idx][0])&~idx),n=np.sum(np.isfinite(p[~idx])),
                  local_max=level[jmax],local_lag=shift[jmax],peak_nm=np.sqrt(energy[idx][0])*1.e9,noise_nm=np.sqrt(noise[idx][0])*1.e9))
        for tag,mask in [('main',ok),('islands',ok&np.array([1,1,1,0],bool))]:
            if mask.sum()<3:continue
            scores=np.sort(amps[:,mask],axis=1)[:,::-1]
            for rank in (1,2,3):
                v=scores[:,rank-1]
                ref=v[dt==0][0]
                summary.append(dict(id=z.id,group=tag,ns=mask.sum(),rank=rank,mag=z.mag,db=ref,ge=np.sum((v>=ref)&(dt!=0)),n=np.sum(np.isfinite(v[dt!=0])),med=np.nanmedian(v[dt!=0])))
        if ok.sum()<3:continue
        for name,g in dict(**grids,known=grid([z.lon],[z.lat])).items():
            series=np.arange(-150.,150.01,2.)
            r,m=score(b,ok,g,t0+series)
            r['node']=r.pop('id')
            rank,_=score(b,ok,g,t0+np.arange(-20.,20.01,2.))
            tests.append(dict(id=z.id,grid=name,mag=z.mag,t0=t0,lag=r['t']-t0,closest=sphere(z.lon,z.lat,r['x'],r['y']),
                near20=rank['c'],found=r['c']>THRESH,**r))
        print(z.id,z.mag,int(ok.sum()),'C',*[round(k['c'],3) for k in tests[-3:]],'peaks',amps[dt==0].round(2),flush=True)
    for name,a in [('quality',qs),('levels',peaks),('network',summary),('detector',tests)]:
        pd.DataFrame(a).to_csv(P96/(name+'.csv'),index=False,float_format='%.11g')
    pd.concat(ft).to_csv(P96/'profiles.csv.gz',index=False,float_format='%.9g',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':run()
