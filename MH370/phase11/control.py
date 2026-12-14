"""External civil-flight control and cross-flight pairs. See CONTROL_PLAN.md."""
from wind import *
def extension(k):
    url=f'https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure/{k}.2014.nc.ascii?{k}[262:1:263][6:1:9][32:1:36][40:1:42]'
    file=CACHE/(k+'_control.txt')
    if not file.is_file():
        r=requests.get(url,timeout=60)
        r.raise_for_status();assert '1877460' in r.text
        file.write_bytes(r.content)
    t=file.read_text().splitlines()
    a=np.array([list(map(float,row.split(',')[1:]))for row in t if row.startswith('[')])
    def dim(key):
        i=next(j for j,s in enumerate(t)if s.startswith(f'{k}.{key}['))
        return np.array(list(map(float,t[i+1].split(','))))
    assert np.array_equal(dim('time'),[1877460,1877466])
    assert np.array_equal(dim('level'),[400,300,250,200])
    assert np.array_equal(dim('lat'),[10,7.5,5,2.5,0])
    assert np.array_equal(dim('lon'),[100,102.5,105])
    return a.reshape(2,4,5,3),dict(source=url,sha=era.sha(file.read_bytes()))
def graphs():
    with ThreadPoolExecutor(3) as pool:z=list(pool.map(extension,['uwnd','vwnd','air']))
    d=pd.DataFrame([row[1]for row in z])
    if (ROOT/'control_weather.csv').is_file():assert d.equals(pd.read_csv(ROOT/'control_weather.csv'))
    else:save(d,'control_weather')
    a=np.load(era.CACHE/'era8.npz')
    g=np.stack([a[k][:2] for k in 'uvt'],axis=-1)
    return dict(era=(([17,18],a['p'],a['y'],a['x']),g),
                ncep=(([12,18],[400,300,250,200],[10,7.5,5,2.5,0],[100,102.5,105]),np.stack([v[0]for v in z],axis=-1)))
def reference():
    out=[]
    for seg in ('A','B'):
        h,d=raw('KB_SSR_CES5093_'+seg)
        q=pd.DataFrame([x[:22] for x in d],columns=h[:22]).apply(pd.to_numeric,errors='coerce')
        p=q.loc[q.FL>0,FIELDS+['mach']].dropna().copy()
        p['station']=seg
        out.append(p)
    q=pd.concat(out,ignore_index=True)
    assert len(q)==608 and q.ToD.is_unique and q.FL.between(369,371).all()
    q['minute']=np.floor(q.ToD/60.).astype(int)
    q['temp']=(q.TAS*KNOT/q.mach)**2/(1.4*287.05287)
    m=np.load(era.CACHE/'wmm.npz')
    for i,k in [(0,'D14'),(2,'D10')]:q[k]=RGI((m['y'],m['x']),m['d'][i])(q[['lat2','lon2']].values)
    q['p']=pressure(q.FL)
    return q
def calc2(q,models):
    v=vector(q.GS,q.trackAngle)
    results=[];minutes=[]
    for k,(axes,g) in models.items():
        for logp in (True,False):
            x=interpolate(q,axes,g,logp)
            x[:,:2]/=KNOT
            for mode,add in [('released',0.),('D14',q.D14),('D10',q.D10),('opposite',-q.D14)]:
                w=np.column_stack([v-vector(q.TAS,q.heading+add),q.temp])
                z=q[['minute','station','lat2','lon2','D14']].copy()
                z[['de','dn','dt']]=w-x
                z[['u','v']]=w[:,:2]
                name=k+('_log' if logp else '_lin')
                b=z.groupby('minute').mean(numeric_only=True).reset_index()
                b['source']=name;b['mode']=mode;minutes.append(b)
                for group,sub in [('all',z)]+list(z.groupby('station')):
                    for agg in ('fix','minute'):
                        piece=sub if agg=='fix' else sub.groupby('minute').mean(numeric_only=True)
                        results.append(dict(set=group,unit=agg,source=name,mode=mode,
                           dlow=sub.D14.min(),dhigh=sub.D14.max(),**stats(piece)))
    return pd.DataFrame(results),pd.concat(minutes,ignore_index=True)
def paired(q,r):
    z=q.merge(r,on=['mode','source'],suffixes=['_m','_c'])
    z['km']=G.inv(z.lon2_m.values,z.lat2_m.values,z.lon2_c.values,z.lat2_c.values)[2]/1000.
    z=z[abs(z.minute_m-z.minute_c)<=20]
    print('nearest applicable minutes',z.km.min())
    stats=[]
    for limit in [20,40,80]:
        for (mode,src),d in z.groupby(['mode','source']):
            a=d[d.km<=limit]
            k=dict(mode=mode,source=src,km=limit,n=len(a),m=a.minute_m.nunique(),c=a.minute_c.nunique())
            if len(a):
                for x,y,key in [('u','v','raw'),('de','dn','adjusted')]:
                    diff=np.hypot(a[x+'_m']-a[x+'_c'],a[y+'_m']-a[y+'_c'])
                    k[key+'_rms']=np.sqrt(np.mean(diff**2));k[key+'_med']=np.median(diff)
            stats.append(k)
    return pd.DataFrame(stats)
if __name__=='__main__':
    p=graphs()
    q=reference()
    c,d=calc2(q,p)
    assert c.query('set=="all" and unit=="fix"').n.eq(608).all()
    x=prepared()
    check,m=calc2(x[x.FL>=349],p)
    old=pd.read_csv(ROOT/'wind_summary.csv').query('set=="cruise"')
    t=check.query('set=="all"').merge(old,on=['mode','unit','source'])
    assert len(t)==32 and abs(t.vec_rms_x-t.vec_rms_y).max()<.00001
    b=paired(m,d)
    save(c,'control_stats');save(b,'pairs')
    print(c.query('unit=="fix" and source=="era_log"')[['set','mode','n','dlow','dhigh','vec_rms','vec_med','bias','temp_rms']].round(3).to_string(index=False))
    print(b.query('source=="era_log"').round(3).to_string(index=False))
