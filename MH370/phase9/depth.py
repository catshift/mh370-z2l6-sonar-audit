"""Additional 15 m current control for drogued GDP buoys. Two model levels bracket 15 m."""
from extra import *
from copy import copy
D1,D2=12.5,17.5153904
def levels(ver,d):
    for p,u in jobs(ver):
        yield p.with_name(f'd{d:.1f}-'+p.name),u.replace('vertCoord=2.5','vertCoord='+str(d))
def acquire(ver):
    rec=[];a=[];prev=None
    for d in [D1,D2]:
        z=list(levels(ver,d))
        with ThreadPoolExecutor(2) as pool:list(pool.map(download,z))
        b={'u':[],'v':[]}
        for p,u in z:
            rec.append(record(p,u))
            k=p.name.split('-')[-2]
            with Dataset(p) as f:
                v=f[k];dt,dz,dy,dx=v.dimensions
                assert abs(f[dz][0]-d)<.001 and len(f[dz])==1
                ab=v[:,0].astype('f').filled(np.nan)
                w=num2date(f[dt][:],f[dt].units)
                t=np.array([(datetime(o.year,o.month,o.day,o.hour,o.minute,o.second)-imos.T0).total_seconds()/86400 for o in w])
                x=f[dx][:].filled(np.nan);y=f[dy][:].filled(np.nan)
                if prev is not None:assert np.allclose(x,prev[0]) and np.allclose(y,prev[1])
                prev=x,y
                b[k].append((ab,t))
        t,tv=[np.concatenate([r[1] for r in b[k]]) for k in ['u','v']]
        assert np.allclose(t,tv) and np.allclose(t,np.arange(54)+.5)
        a.append(np.stack([np.concatenate([r[0] for r in b[k]]) for k in ['u','v']],axis=-1))
    weight=(15.-D1)/(D2-D1)
    checks=save('D'+ver,t,y,x,(1.-weight)*a[0]+weight*a[1])
    pd.DataFrame(checks).to_csv(ROOT/f'field_checks_D{ver}.csv',index=False)
    pd.DataFrame(rec).to_csv(ROOT/f'sources_D{ver}.csv',index=False)
def replace_flow(name):
    from search import engine
    q=copy(engine(name))
    q.cfg=q.cfg.copy()
    q.water,w=fields.load('current','sarD'+{'B15':'15','sar':'20'}[name])
    assert np.allclose(w[1:],q.w[1:],atol=.0001)
    q.w=w;q.cfg[:9]=w
    q.end=min(q.end,w[3]+(w[0]-.5)/w[4])
    return q
if __name__=='__main__':
    for m in (sys.argv[1:] or ['15','20']):acquire(m)
