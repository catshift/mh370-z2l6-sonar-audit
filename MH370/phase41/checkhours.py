"""Intercompare hourly and six-hourly PSD float positions without assuming independence."""
from localhours import *
from functools import lru_cache
@lru_cache(32)
def chunk(k,i):return gethourly((k,i))[0]
def piece(k,i,j):
    stride=meta[k+'/.zarray']['chunks'][0]
    return np.concatenate([chunk(k,m)[max(0,i-m*stride):min(stride,j-m*stride)] for m in range(i//stride,(j-1)//stride+1)])
def stats():
    t,x,y=observations()
    u=offsets()
    good=readhourly('id')
    ids=set(cases().id1)|set(cases().id2)
    data={};rows=[];series=[]
    for no in ids:
        i,j=u[no];j=min(j,i+30*24)
        q=pd.DataFrame({k:piece(k,i,j) for k in ['time','lon','lat','drogue_status','gap','err_lat','err_lon']})
        assert q.time.is_unique and q.time.is_monotonic_increasing
        data[no]=q.set_index('time')
    for r in cases().itertuples():
        stamp=r.slot*N
        index=stamp+np.arange(361)*3600.
        a,b=[data[no].reindex(index) for no in (r.id1,r.id2)]
        D=geodesic(a.lon,a.lat,b.lon,b.lat)
        ds=geodesic(x[r.i:r.i+61]*.001,y[r.i:r.i+61]*.001,x[r.j:r.j+61]*.001,y[r.j:r.j+61]*.001)
        if np.any(t[r.i:r.i+61]!=r.slot+np.arange(61)) or np.any(t[r.j:r.j+61]!=r.slot+np.arange(61)):ds[:]=np.nan
        gap=np.maximum(a.gap,b.gap)/3600
        d=dict(id1=r.id1,id2=r.id2,date=pd.to_datetime(stamp,unit='s'),x=r.lon,y=r.lat,r0=r.dist,r15=ds[-1],
               h0=D[0],h15=D[-1],min15=np.nanmin(D[-13:]),max15=np.nanmax(D[-13:]),
               valid=np.isfinite(D).sum(),same_1m=(D<.001).sum(),same_50m=(D<.05).sum(),
               p95diff=np.nanpercentile(abs(ds-D[::6]),95),gap0=gap.iloc[0],gap15=gap.iloc[-1],
               maxgap=gap.max(),drogue_min=np.nanmin(a.drogue_status+b.drogue_status))
        rows.append(d)
        for i,(hour,dist) in enumerate(zip(index,D)):
            series.append(dict(id1=r.id1,id2=r.id2,hour=i,x1=a.lon.iloc[i],y1=a.lat.iloc[i],x2=b.lon.iloc[i],y2=b.lat.iloc[i],
                        distance=dist,gap=gap.iloc[i],err1_lat=a.err_lat.iloc[i],err1_lon=a.err_lon.iloc[i],
                        err2_lat=b.err_lat.iloc[i],err2_lon=b.err_lon.iloc[i]))
    v=pd.DataFrame(rows)
    v.to_csv(HERE/'hourly_check.csv',index=False,float_format='%.9f')
    pd.DataFrame(series).to_csv(HERE/'case_hourly.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    print(v.query("r0<=1")[['id1','id2','r0','r15','h0','h15','min15','max15','valid','same_50m','gap0','gap15','maxgap']].round(2).to_string(index=False))
if __name__=='__main__':stats()
