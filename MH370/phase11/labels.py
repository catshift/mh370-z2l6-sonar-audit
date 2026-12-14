"""Test the station implied by each file name against its own coordinates,
then independent ADS-B fields where available. Source credits in SOURCES.md."""
from outbound import *
from scipy.optimize import least_squares
def compare(k):
    a=reports(k)
    if len(a)==0:return []
    out=[]
    for kind in ('polar','xy'):
        sel=a if kind=='polar' else a.dropna(subset=['x','y','lon2','lat2'])
        if len(sel)==0:continue
        if kind=='polar':
            ang=sel.theta.values;r=sel.rho.values;u,v=sel.lon.values,sel.lat.values
        else:
            ang=np.degrees(np.arctan2(sel.x,sel.y)).values;r=np.hypot(sel.x,sel.y).values
            u,v=sel.lon2.values,sel.lat2.values
        for key in STATIONS:
            x,y=forward(key,ang,r)
            g=G.inv(x,y,u,v)[2]
            out.append(dict(source=k,assigned=k.split('_')[0],using=key,kind=kind,n=len(g),distance=np.median(g),
              p95=np.quantile(g,.95),maximum=np.max(g)))
    return out
def reconstruct(k):
    a=reports(k).dropna(subset=['x','y','lon2','lat2'])
    # Infer the implied centre without using a supplied station coordinate in initialization.
    # This is a file-consistency check, not an estimate of sensor calibration.
    start=np.array([np.median(a.lon2-a.x/60.),np.median(a.lat2-a.y/60.)])
    def delta(p):
        x,y=G.fwd(np.full(len(a),p[0]),np.full(len(a),p[1]),np.degrees(np.arctan2(a.x,a.y)).values,1852.*np.hypot(a.x,a.y).values)[:2]
        return np.r_[(x-a.lon2.values)*110000,(y-a.lat2.values)*110000]
    p=least_squares(delta,start,loss='soft_l1',f_scale=200.).x
    return {name:G.inv(*p,*coords[:2])[2] for name,coords in STATIONS.items()}
def main():
    a=[k for k in files() if ('_SSR_' in k or '_PSR_' in k) and not k.endswith('_corrected')]
    s=pd.DataFrame([v for k in a for v in compare(k)])
    save(s,'station_check')
    b=s.loc[s.groupby(['source','kind']).distance.idxmin()]
    bad=b[b.assigned!=b.using]
    print(len(a),len(b),'different',len(bad))
    print(bad[['source','using','kind','n','distance']].to_string(index=False))
    rows=[]
    for k in a:
        choice=b.loc[(b.source==k)&(b.kind=='polar'),'using'].item()
        nominal=k.split('_')[0]
        near=reconstruct(k)
        w=dict(name=k,label=nominal,polar=choice,xy=min(near,key=near.get),near=min(near.values()),named=near[nominal])
        rows.append(w)
    save(pd.DataFrame(rows),'station_summary')
    print(pd.DataFrame(rows).query('polar!=xy or xy!=label').to_string(index=False))
    checks=[]
    for k,z in MATRIX:
        if k in set(bad.source):
            for station in [k.split('_')[0],b.loc[(b.source==k)&(b.kind=='polar'),'using'].item()]:
                c=summarize(pair(k,z,station=station))
                c['station']=station
                checks.append(c)
    s=pd.concat(checks,ignore_index=True)
    save(s,'station_adsb')
    print(s.query("gap==5 and choice=='raw'")[['radar','station','count','median','p90']].round(2).to_string(index=False))
if __name__=='__main__':main()
