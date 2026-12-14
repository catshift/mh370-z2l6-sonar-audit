"""Do the previously weak encounters change with latitude and control selection?"""
from pathlib import Path
import numpy as np,pandas as pd,itertools,time,concurrent.futures as cf
from pyproj import Geod
G=Geod(ellps='WGS84')
D=Path(__file__).resolve().parent
E=D/'extended'
arrivals=pd.read_csv(D.parent/'phase14'/'published.csv').query("source=='Table1'")
def scan(src,a,sn):
    x,y=sn
    lon,lat,emit=a['x'],a['y'],a['emit']
    angle,_,length=G.inv(np.full(len(lon),x),np.full(len(lon),y),lon,lat)
    angle%=360.
    start=emit+length/1500.;end=emit+length/1486.
    cap10=a['score']<=10.
    one=a['ratio']<=1.
    masks=[(10,1,cap10&one),(10,2,cap10),(20,1,one),(20,2,np.ones(len(emit),bool))]
    rows=[];fits=[]
    for h in arrivals.itertuples():
        near=abs(angle-h.bearing)<=3.
        s=np.flatnonzero(near)
        sec=np.maximum(0.,np.maximum(start[s]-h.t,h.t-end[s]))
        for cap,u,mask in masks:
            i=np.flatnonzero(mask[s])
            row=dict(dataset=src,x0=x,y0=y,cap=cap,limit=u,tag=h.tag,t=h.t,b=h.bearing,under3=len(i),hits=0,under1_hits=0)
            if len(i):
                best=i[np.argmin(sec[i])]
                j=s[best];ok=s[i[sec[i]<=5.]]
                row.update(hits=len(ok),under1_hits=int((abs(angle[ok]-h.bearing)<=1.).sum()),min_sec=sec[best],
                      tid=a['tid'][j],lon=lon[j],lat=lat[j],emit=emit[j],angle=angle[j],distance=length[j],rule=a['rule'][j],
                      closest_direction=abs(angle[ok]-h.bearing).min() if len(ok) else None)
                if len(ok) and (cap,u)==(20,2) and sn==(114.1,-34.9):
                    fits.append(pd.DataFrame(dict(dataset=src,tag=h.tag,t=h.t,angle=angle[ok],distance=length[ok],deg=angle[ok]-h.bearing,
                                           **{k:v[ok] for k,v in a.items()})))
            rows.append(row)
    return rows,fits
def main():
    z=[];cc=[];total=[]
    s=time.monotonic()
    for src in ('coarse','full'):
        with np.load(D/'.cache'/('bigger_'+src+'.npz')) as raw:a={k:raw[k] for k in raw}
        for score,limit in itertools.product([10,20],[1.,2.]):
            index=(a['score']<=score)&(a['ratio']<=limit)
            total.append(dict(dataset=src,cap=score,limit=limit,n=index.sum(),fits=np.unique(a['tid'][index]).size))
        stations=list(itertools.product([114.1,114.05,114.15],[-34.9,-34.95,-34.85]))
        with cf.ThreadPoolExecutor(3) as pool:
            for j,(rows,matches) in enumerate(pool.map(lambda p:scan(src,a,p),stations)):
                z.extend(rows);cc.extend(matches)
                print(src,j,len(a['x']),round(time.monotonic()-s,1),sum(k['hits'] for k in rows),flush=True)
    q=pd.DataFrame(z)
    assert len(q)==2*9*4*19
    q.to_csv(E/'arrivals.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(total).to_csv(E/'denominators.csv',index=False,lineterminator='\n')
    print(q.groupby(['dataset','cap','limit']).agg(minimum=('min_sec','min'),most_hits=('hits','max'),one=('under1_hits','max')).round(4))
    if cc:
        b=pd.concat(cc,ignore_index=True)
        b.to_csv(E/'matches.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        print(b.groupby(['dataset','tag']).agg(n=('t','size'),low=('score','min'),degree=('deg','mean'),lat=('y','mean')))
if __name__=='__main__':main()
