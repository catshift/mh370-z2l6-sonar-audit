"""Weather/vector audit with both as-released and model-declination headings.
All vectors point in the direction of motion. Data sources and credit in SOURCES.md.
"""
from weather import *
from scipy.interpolate import RegularGridInterpolator as RGI
from field import pressure
KNOT=1852/3600
FIELDS='ToD FL lat2 lon2 GS trackAngle TAS heading'.split()
def vector(s,a):
    w=np.deg2rad(np.asarray(a))
    return np.stack([s*np.sin(w),s*np.cos(w)],axis=-1)
def prepared():
    d=read('MH370_ModeS_wind')
    pairs=[]
    for name in ('Senai','KB'):
        h,lines=raw(name+'_SSR_MH370')
        z=pd.DataFrame([row[:22] for row in lines],columns=h[:22]).apply(pd.to_numeric,errors='coerce')
        z['station']=name
        pairs.append(z[FIELDS+['mach','station']].dropna())
    q=d.merge(pd.concat(pairs),on=FIELDS,validate='one_to_one').sort_values('ToD').reset_index(drop=True)
    assert len(q)==len(d)==501
    assert q.ToD.is_unique and (q.station=='KB').sum()==435
    q['temp_derived']=(q.TAS*KNOT/q.mach)**2/(1.4*287.05287)
    q['minute']=np.floor(q.ToD/60.).astype(int)
    m=np.load(era.CACHE/'wmm.npz')
    for i,k in enumerate(['D14','Dsurface','D10']):
        q[k]=RGI((m['y'],m['x']),m['d'][i])(q[['lat2','lon2']].values)
    q['p']=pressure(q.FL)
    assert q.p.between(225,700).all()
    gw=vector(q.GS,q.trackAngle)-vector(q.TAS,q.heading)
    assert np.abs(gw-q[['WindEW','WindNS']].values).max()<1.e-8
    assert np.abs(vector(-q.WindSpd,q.WindDir)-gw).max()<1.e-8
    return q
def interpolate(d,grid,z,logp=True):
    t,p,y,x=grid
    f=np.log if logp else lambda s:s
    return RGI((t,f(p),y,x),z)(np.column_stack([d.ToD/3600.,f(d.p),d.lat2,d.lon2]))
def local_era(q):
    a=np.load(era.CACHE/'era8.npz')
    data=[]
    for k in 'uvt':
        b=np.load(CACHE/(k+'_16.npz'))
        p,y,x=b['p'],b['y'],b['x']
        ii=[np.flatnonzero(np.isin(a[v],w)) for v,w in zip('pyx',(p,y,x))]
        assert all(np.array_equal(a[v][i],w) for v,w,i in zip('pyx',(p,y,x),ii))
        assert np.array_equal(a['hours'][:2],[-1,0])
        h=a[k][:2][np.ix_([0,1],*ii)]
        data.append(np.concatenate([b['z'][None],h]))
    return ([16,17,18],p,y,x),np.stack(data,axis=-1).astype(float)
def local_ncep():
    data=[]
    for k in ['uwnd','vwnd','air']:
        t=(CACHE/(k+'.txt')).read_text().splitlines()
        a=np.array([list(map(float,row.split(',')[1:]))for row in t if row.startswith('[')])
        data.append(a.reshape(2,9,4,3))
        def dim(key):
            i=next(j for j,s in enumerate(t)if s.startswith(f'{k}.{key}['))
            return np.array(list(map(float,t[i+1].split(','))))
        assert np.array_equal(dim('time'),[1877460,1877466])
        grid=([12,18],dim('level'),dim('lat'),dim('lon'))
    return grid,np.stack(data,axis=-1)
def sets(d):
    mat=vector(-d.windSpdERA5,d.windDirERA5)
    yield 'published',np.column_stack([mat,d.tempERA5])
    for k,(axes,g) in [('era',local_era(d)),('ncep',local_ncep())]:
        for logp in (True,False):
            p=interpolate(d,axes,g,logp)
            p[:,:2]/=KNOT
            yield k+('_log' if logp else '_lin'),p
def stats(x):
    u,v,t=x[['de','dn','dt']].values.T
    r=np.hypot(u,v)
    return dict(n=len(x),east=u.mean(),north=v.mean(),bias=np.hypot(u.mean(),v.mean()),
        vec_rms=np.mean(r*r)**.5,vec_med=np.median(r),vec_p90=np.quantile(r,.9),temp=t.mean(),
        temp_rms=np.mean(t*t)**.5,temp_abs_med=np.median(abs(t)),temp_max_abs=np.max(abs(t)))
def calc():
    q=prepared()
    d=vector(q.GS,q.trackAngle)
    pub=q[['WindEW','WindNS','temp']].values
    ref=dict(sets(q))
    results=[];clips=[]
    for k,x in ref.items():
        for mode,add in [('released',0.),('D14',q.D14),('D10',q.D10),('Dsurface',q.Dsurface),('opposite',-q.D14),('era_column',0.)]:
            if mode=='era_column':
                w=ref['published']
            else:
                w=np.column_stack([d-vector(q.TAS,q.heading+add),q.temp])
            if mode=='released':assert np.max(abs(pub-w))<1.e-8
            z=q[['minute','station','FL','D14','D10','Dsurface','temp','temp_derived']].copy()
            z[['de','dn','dt']]=w-x
            for group,sub in [('all',z),('Senai',z[z.station=='Senai']),('KB',z[z.station=='KB']),
                              ('cruise',z[z.FL>=349]),('climb',z[z.FL<349])]:
                for agg in ('fix','minute'):
                    piece=sub if agg=='fix' else sub.groupby('minute').mean(numeric_only=True)
                    results.append(dict(set=group,unit=agg,source=k,mode=mode,**stats(piece)))
            q2=z.groupby('minute').mean(numeric_only=True).reset_index()
            q2['r']=np.hypot(q2.de,q2.dn)
            q2['n']=z.groupby('minute').size().values
            q2['source']=k;q2['mode']=mode
            clips.append(q2.drop(columns=['temp','temp_derived']))
    a=pd.DataFrame(results)
    b=pd.concat(clips,ignore_index=True)
    save(a,'wind_summary')
    save(b,'wind_minute')
    audit=[]
    for name,y in [('all',q),('Senai',q[q.station=='Senai']),('KB',q[q.station=='KB']),('cruise',q[q.FL>=349])]:
        err=y.temp_derived-y.temp
        audit.append(dict(source=name,n=len(y),first=y.ToD.min(),last=y.ToD.max(),
                          Tmin=err.min(),Tmax=err.max(),Dmin=y.D14.min(),Dmax=y.D14.max(),
                          D2010min=y.D10.min(),D2010max=y.D10.max(),
                          max_heading_effect=(2*y.TAS*np.sin(np.radians(abs(y.D14)/2))).max()))
    c=pd.DataFrame(audit)
    save(c,'wind_audit')
    print(c.round(4).to_string(index=False))
    print(a.query('unit=="fix" and set=="cruise" and mode in ["D14","D10","opposite","released","era_column"]').round(3).iloc[:,:11].to_string(index=False))
if __name__=='__main__':fetch();calc()
