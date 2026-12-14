"""Preserve all one-dimensional time/latitude profiles, including poor and edge solutions."""
from south import *
def cases():
    specs={'base':{},'nominal':dict(plus=0),'NCEP':dict(met=1),'NCEP_wind':dict(met=2),'NCEP_temp':dict(met=3),
        'no_wind':dict(wind=0.),'TAS':dict(tas=1),'wind_low':dict(wind=.8),'wind_high':dict(wind=1.2),
        '2010':dict(mag=2),'surface':dict(mag=1),'R1200':dict(final='7820'),'altclock':dict(final='7812'),
        'pair':dict(final='both'),'pair_low':dict(final='both',horizon=2.),
        'fl_end':dict(horizon=-1.),'ground':dict(horizon=0.),'slower':dict(ratio=.90),
        'faster':dict(ratio=1.08),'biasfit':dict(free='bias'),'bias_low':dict(bias=-4.),
        'bias_high':dict(bias=4.),'looseHz':dict(bfo_scale=12.),'delay_low':dict(timing=-20.),
        'delay_high':dict(timing=20.),'relax':dict(vmin=.65,vmax=.87),
        'all':dict(hold='none'),'maxtemp':dict(temp=3.),'mintemp':dict(temp=-3.)}
    for fl in [250,280,300,320,330,340,360,370,380,390,400,410]:
        specs['FL'+str(fl)]=dict(fl=float(fl))
    for t in EVENTS:
        if t!='2314':specs['hold_'+t]=dict(hold=t)
    for param in ['angle','speed','both']:
        for k,t in enumerate([7700.,11400.,14950.,17900.,20700.]):
            specs[param+str(k)]=dict(free=param,pivot=t)
    return {k:Case(**v) for k,v in specs.items()}
def travel(q):
    # Direct lower bounds on average ground speed before 19:41 if position on map 4.3 is exact.
    a=pd.read_csv(ROOT/'radar_map.csv').iloc[14]
    az,_,m=GEOD.inv(np.full(len(q),a.lon_last),np.full(len(q),a.lat_last),q.lon1941.to_numpy(),q.lat1941.to_numpy())
    q['direct_kt']=m/(TS[0]-1332.207)/KTS
    q['direct_az']=az%360
    return q
def compute(name,c):
    step=45. if name=='base' else 90.
    seeds=4 if c.free in ('both','angle','speed') else 2
    q=solve(np.arange(22.,41.001,.125),c,seeds=seeds,step=step,iterations=18)
    q['case']=name
    q['grid_edge']=q.south.isin([22.,41.])
    q['fl']=c.fl
    if c.hold!='none':
        if c.hold!='0019':q['held_BFO']=q['hz_'+c.hold]
        if c.hold!='2314':q['held_BTO']=q['delay_'+c.hold]
    return travel(q)
def main():
    root=CACHE/'profiles';root.mkdir(exist_ok=True)
    t0=time.time()
    allq=[]
    for name,c in cases().items():
        path=root/(name+'.csv')
        if path.exists():q=pd.read_csv(path)
        else:
            q=compute(name,c)
            q.to_csv(path.with_suffix('.tmp'),index=False)
            path.with_suffix('.tmp').replace(path)
        allq.append(q)
        a=best(q).iloc[0]
        print(name,a['mode'],a.south,round(a.score,2),round(a.direct_kt,2),round(time.time()-t0,1),flush=True)
    d=pd.DataFrame([dict(case=k,**asdict(v)) for k,v in cases().items()])
    d.to_csv(ROOT/'case_spec.csv',index=False)
    z=pd.concat(allq,ignore_index=True)
    z.to_csv(ROOT/'profiles.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    b=best(z,('case','mode')).sort_values(['case','score'])
    b.to_csv(ROOT/'case_min.csv',index=False,float_format='%.6f')
    q=z[(z.flag==0)&(z.direct_kt<=520)]
    best(q,('case','mode')).sort_values(['case','score']).to_csv(ROOT/'direct_min.csv',index=False,float_format='%.6f')
    print('flag',z.flag.value_counts().to_dict(),'spread',z.spread.gt(.01).sum())
if __name__=='__main__':main()
