"""Withhold the central 2 km, estimate phase from the two ends without selecting the side."""
from pathlib import Path
import sys
P60=Path(__file__).resolve().parent
sys.path[:0]=[str(P60.parent/'phase58'),str(P60.parent/'phase56'),str(P60.parent/'phase59')]
from stability import *
from match56 import alt56,sonar
from pass59 import horizon,sight
C60=P60/'.cache';C60.mkdir(exist_ok=True)
P56=P60.parent/'phase56'
def anchors():
    q=pd.read_csv(P56/'validation.csv')
    return q[q.pass_filter&(q.Tow>=.005)].copy()
def pixels(tag,x,y):
    m=np.load(P56/'.cache'/(tag+'_detail.npz'))['main']
    u,v,d,w,l=sonar(x,y,1000)
    mask=m&w[0]
    assert np.all(l[0][mask])
    j,i=np.where(mask)
    xx,yy=u[i],v[j]
    x0=xx.mean();y0=yy.mean()
    az,_,dist=G.inv(np.full_like(xx,x0),np.full_like(yy,y0),xx,yy)
    return x0,y0,dict(x=xx,y=yy,i=i,j=j,across=np.sin(np.deg2rad(az-53))*dist,along=np.cos(np.deg2rad(az-53))*dist)
def fit_site(a):
    inclusive=recover(a)
    held=recover(a[abs(a.center)>=1350])
    agree=cycle(inclusive['phase']-held['phase'])
    diff=abs(inclusive.get('axis',np.nan)-held.get('axis',np.nan))
    return {**{'full_'+k:v for k,v in inclusive.items()},**held,'delta':agree,'axis_diff':diff,
           'supported':inclusive['control'] and held['control'] and agree<=100 and diff<=3}
def hist():
    b=pd.read_csv(P58/'windows.csv.gz')
    rows=[]
    ref=targets57()
    for j in range(1,31):
        r=ref.iloc[j]
        d=b[(b.ix==j)&(abs(b.center)<=3000)]
        a=fit_site(d)
        p=a['phase']
        rows.append(dict(ix=j,ref=r.ref,range_m=r.record,err=min(cycle(p-r.record),cycle(p+r.record)),**a))
    d=pd.DataFrame(rows)
    d.to_csv(P60/'calibration.csv',index=False,float_format='%.8f')
    print(d[d.supported][['ix','ref','range_m','phase','err','delta','axis_diff','stability']].round(2).to_string(index=False))
    for m in [0,.65,.8]:
        v=d[(d.stability>=m)&(d.n>=4)]
        print('fraction',m,len(v),(v.err<=100).sum(),round(v.err.median(),2),round(v.err.max(),2))
def trial():
    q=anchors()
    out=[];lines=[]
    with rio.open(data.tif('Tow')) as f:
        for z in q.itertuples():
            x,y,pts=pixels(z.tag,z.x,z.y)
            assert abs(len(pts['i'])*25.e-6-z.Tow)<1.e-7
            np.savez_compressed(C60/f'{z.tag}_samples.npz',**pts)
            s=diff_stats(read_scene(f,x,y,5400))
            v=next(values58(s))[1]
            a=[]
            for off in range(-3000,3001,100):
                p,t=predict58(s,v,53,along=350,center=off)
                a.append(dict(tag=z.tag,center=off,**p))
            a=pd.DataFrame(a)
            lines.append(a)
            out.append(dict(tag=z.tag,x=x,y=y,npts=len(pts['x']),km=z.Tow,arc=exact(x,y,6.096),**fit_site(a)))
    d=pd.DataFrame(out)
    d.to_csv(P60/'sites.csv',index=False,float_format='%.9f')
    pd.concat(lines,ignore_index=True).to_csv(P60/'curves.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print(len(d),d.supported.sum())
    print(d[d.supported|d.tag.str.startswith('Q')][['tag','km','arc','phase','axis','stability','full_phase','axis_diff','delta','supported']].round(3).to_string(index=False))
if __name__=='__main__':hist();trial()
