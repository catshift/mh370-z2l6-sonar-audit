"""Check the straight-path assumption for the loudest additional station.
Approximate coast/relief tests against the arrival at 01:07:47 UTC.
"""
from signals_match import *
from extended_match import E
import shapely as sh
sys.path.insert(0,str(D.parent/'phase5'))
import coasts
from scipy.ndimage import map_coordinates
import energy
def elevations(pts,land,sn):
    x=pts.x.to_numpy();y=pts.y.to_numpy();site=w.sites().loc[sn]
    az,_,length=G.inv(x,y,np.full(len(x),site.lon),np.full(len(x),site.lat))
    xx,yy,z=w.topo('floor22.nc')
    n=3600 # ~1.1 km for the longest paths. Count samples falling on mainland.
    frames=[]
    for i in range(0,len(x),100):
        s=slice(i,i+100)
        g=np.arange(len(x[s]))
        def rep(q):return np.repeat(q[s],n)
        u,v,_=G.fwd(rep(x),rep(y),rep(az),rep(length)*np.tile((np.arange(n)+.5)/n,len(g)))
        coast=sh.contains_xy(land,u,v).reshape(-1,n)
        height=map_coordinates(z,np.array([(v-yy[0])*60.,(u-xx[0])*60.]),order=1).reshape(-1,n)
        frames.append(pd.DataFrame(dict(sn=sn,d_m=length[s],land_km=coast.mean(1)*length[s]*.001,
                    topo_km=(height>0).mean(1)*length[s]*.001,peak_m=height.max(1),
                    shelf_km=(height>=-200.).mean(1)*length[s]*.001)))
    return pd.concat(frames,ignore_index=True)
def meridians(land):
    vals=[]
    for u in np.arange(115.0,121.001,.05):
        q=sh.intersection(land,sh.LineString([(u,-42.),(u,-10.)]))
        if q.is_empty:continue
        for p in sh.get_parts(q):
            l,s,b,n=p.bounds
            if s<-32. and n>-28.:vals.append(dict(lon=l,south=s,north=n))
    return pd.DataFrame(vals)
def restrictions(pts,station,lines):
    x,y=pts.x.to_numpy(),pts.y.to_numpy()
    lengths=[]
    direct,_,baseline=G.inv(x,y,np.full(len(x),station.lon),np.full(len(x),station.lat))
    for k in lines.itertuples():
        def via(lat):
            second=G.inv(k.lon,lat,station.lon,station.lat)[2]
            return G.inv(x,y,np.full(len(pts),k.lon),np.full(len(pts),lat))[2]+second
        # Direct crossing is inside the land interval? Check with a root below.
        # Longitude increases along these regional paths. Only a line whose
        # blocked interval contains this ray may require a detour.
        theta=lambda lat:G.inv(x,y,np.full(len(pts),k.lon),np.full(len(pts),lat))[0]
        blocked=(theta(k.south)>direct)&(theta(k.north)<direct)
        lengths.append(np.where(blocked,np.minimum(via(k.south),via(k.north)),baseline))
    z=np.stack(lengths,axis=0);j=z.argmax(0)
    ans=lines.iloc[j].reset_index(drop=True)
    ans['via_m']=z.max(0)
    az,_,dist=G.inv(x,y,np.full(len(x),station.lon),np.full(len(x),station.lat))
    l=np.zeros(len(x));r=dist.copy()
    for _ in range(28):
        t=(l+r)/2.
        u,v,_=G.fwd(x,y,az,t)
        ok=u<ans.lon.values
        l=np.where(ok,t,l);r=np.where(ok,r,t)
    assert np.max(abs(u-ans.lon.values))<.000002
    assert ((v>ans.south)&(v<ans.north)).all()
    # Test whether going via the chosen coast edge is locally shortest on each side.
    for k,sign in [('north',1.),('south',-1.)]:
        out=[]
        for dy in [0.,.001,.1,1.,5.,10.,30.]:
            v=ans[k].values+dy*sign;t=ans.lon.values
            out.append(G.inv(x,y,t,v)[2]+G.inv(t,v,np.full(len(x),station.lon),np.full(len(x),station.lat))[2])
        assert np.min(np.diff(np.array(out),axis=0))>=0
    ans['extra_km']=(ans.via_m-dist)*.001
    return ans
def main():
    d=pd.read_csv(E/'profiles.csv.gz').query("dataset=='full'").reset_index(drop=True)
    land=sh.Polygon(next(v for i,v in coasts.read() if i==6))
    if not land.is_valid:land=sh.make_valid(land)
    sh.prepare(land)
    lines=meridians(land)
    lines.to_csv(E/'meridians.csv',index=False,float_format='%.8f',lineterminator='\n')
    table=[]
    for sn in [3275,3376]:
        q=elevations(d,land,sn)
        q['tag']=d.tag;q['tid']=d.tid;q['idx']=q.index
        assert len(q)==len(d)
        table.append(q)
        print(sn,q.groupby('tag')[['land_km','topo_km','peak_m']].agg(['min','max']).round(3).to_string(),flush=True)
    pd.concat(table).to_csv(E/'terrain.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    source=energy.records().query("sn==3275 and seq==4").iloc[0]
    a=energy.one(source);t,spec=energy.read(source)
    best=a.local_main.idxmax();peak=a.loc[best]
    assert abs(peak.local_main-10.911442)<.00001
    part=a[(a.t-peak.t).abs()<=17.].copy()
    part['hz']=10.+np.argmax(spec[part.index,20:80],axis=1)*.5
    part.to_csv(E/'portland_peak.csv',index=False,float_format='%.6f',lineterminator='\n')
    via=restrictions(d,w.sites().loc[3275],lines)
    x=d.emit+table[0].d_m/1493.
    via['tag']=d.tag;via['idx']=via.index
    via['direct']=x;via['emit']=d.emit
    via['speed_need']=via.via_m/(peak.t-d.emit)
    via['under4']=abs(x-peak.t)<=4.
    for c in [1493,1500]:via[f'delta{c}']=d.emit+via.via_m/c-peak.t
    print(via.groupby(['tag','under4'])[['extra_km','speed_need','delta1493','delta1500']].agg(['min','max']).round(3).to_string())
    print('peak',peak.t,peak.local_main,'n4',via.under4.sum())
    via.to_csv(E/'diversion.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':main()
