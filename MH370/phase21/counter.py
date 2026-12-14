"""Export counterexamples using the fixed March 7 projected path positions."""
from footprint import *
from scipy.optimize import minimize_scalar
def counterexamples():
    a=pd.read_csv(HERE/'spots.csv.gz')
    p=a.query('delta==0 and km<1').iloc[0]
    q=a[a.raw&a.clean&(a.snr>=p.snr)&(a.excess>=p.excess)].copy()
    nights=sources().set_index('delta')
    q=q.merge(nights[['id','az','zen','estimate']],on='delta')
    hits=[]
    for h in ['last','all']:
        b=pd.read_csv(HERE.parent/'phase19'/f'overpass_{h}.csv.gz')
        for cap in [6,10,20]:
            u=b[b.score<=cap]
            for phase in ['any','normal','late']:
                v=u if phase=='any' else u[u.phase==phase]
                t=cKDTree(s.xyz(v.px.to_numpy(),v.py.to_numpy()))
                dd,idx=t.query(s.xyz(q.x.to_numpy(),q.y.to_numpy()))
                select=q[dd<=5./6335.4]
                for r in select.itertuples():
                    dist=s.geod(r.x,r.y,v.px,v.py)
                    j=dist.argmin()
                    if dist[j]>5.:continue
                    z=v.iloc[j]
                    ii=np.where(dist<=1.)[0]
                    hits.append(dict(hold=h,cap=cap,pool=phase,case=z.case,phase=z.phase,south=z.south,lon=z.lon,
                        mode=z['mode'],fl=z.fl,score=z.score,delay0019=z.delay0019,km=dist[j],n_1km=len(ii),n_5km=(dist<=5.).sum(),
                        px=z.px,py=z.py,delta=r.delta,id=r.id,estimate=r.estimate,az=r.az,zen=r.zen,cloud=r.cloud,
                        source_x=r.x,source_y=r.y,from_light_km=r.km,sample=r.sample,peak=r.peak,excess=r.excess,
                        snr=r.snr,ratio=r.ratio,pair=r.pair,ncopy=r.ncopy))
    a=pd.DataFrame(hits)
    write(a,'controls.csv','%.10g')
    z=a.query("hold=='last' and cap==10 and pool=='any' and km<1")
    print(z[['delta','case','south','score','delay0019','km','n_1km','source_x','source_y','from_light_km','zen','sample','peak','snr','ratio']].round(4).to_string(index=False))
if __name__=='__main__':counterexamples()
