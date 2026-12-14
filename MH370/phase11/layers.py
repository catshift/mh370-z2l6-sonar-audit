"""Post-hoc test of two missing levels in the 16 UTC climb.
See REPORT.md. The main cruise levels are unaffected.
"""
from wind import *
import numcodecs
def two(k,t,meta):
    file=CACHE/f'{k}_{t}_extra.npz'
    if not file.exists():
        m,ix,iy,ip,x,y=meta
        v=m['level/.zarray']
        p=np.frombuffer(numcodecs.get_codec(v['compressor']).decode((era.STORE/'level0.bin').read_bytes()),v['dtype'])
        ii=np.flatnonzero(np.isin(p,[550,650]))
        assert list(p[ii])==[550,650]
        xp=(x>=101.)&(x<=104.5);yp=(y>=2.)&(y<=7.5)
        a,info=era.subset(t,k,(m,ix[xp],iy[yp],ii,x[xp],y[yp]))
        np.savez_compressed(file,z=a,x=x[xp],y=y[yp],info=json.dumps(info))
    r=np.load(file)
    info=json.loads(str(r['info']))
    assert era.sha(r['z'].tobytes())==info['sha256_le_float32']
    return r['z'],r['x'],r['y'],info
def full(d):
    (t,p,y,x),z=local_era(d)
    meta=era.readmeta()
    jobs=[(k,h,meta)for k in 'uvt' for h in (-2,-1)]
    with ThreadPoolExecutor(3) as pool:
        values=list(pool.map(lambda args:two(*args),jobs))
    sources=[]
    for a,u,v,rec in values:
        assert np.array_equal(u,x) and np.array_equal(v,y)
        sources.append([rec['source'],rec['sha256_le_float32']])
    a=pd.DataFrame(sources,columns=['source','sha'])
    if (ROOT/'extra_levels.csv').is_file():assert pd.read_csv(ROOT/'extra_levels.csv').equals(a)
    else:save(a,'extra_levels')
    p2=np.r_[p,[550.,650.]]
    z2=np.stack([v[0] for v in values]).reshape(3,2,2,len(y),len(x)).transpose(1,2,3,4,0)
    g=np.concatenate([z[:2],z2],axis=1)
    j=p2.argsort()
    return (t[:2],p2[j],y,x),g[:,j]
def main():
    q=prepared()
    d=q[q.station=='Senai'].reset_index(drop=True)
    assert d.ToD.max()<61200
    axes,g=full(d)
    ref=dict(sets(q))
    raw=vector(d.GS,d.trackAngle)
    use=q.station=='Senai'
    out=[]
    for log in (True,False):
        comp=interpolate(d,axes,g,log)
        comp[:,:2]/=KNOT
        for name,add in [('released',0.),('D14',d.D14),('D10',d.D10),('opposite',-d.D14),('era_column',0.)]:
            if name=='era_column':
                obs=ref['published'][use]
            else:
                obs=np.column_stack([raw-vector(d.TAS,d.heading+add),d.temp])
            for tag,k in [('sparse',ref['era_log' if log else 'era_lin'][use]),('filled',comp)]:
                group=pd.DataFrame(obs-k,columns=['de','dn','dt'])
                out.append(dict(set='Senai',mode=name,pressure='log' if log else 'lin',levels=tag,**stats(group)))
    a=pd.DataFrame(out)
    print(a.query('pressure=="log"')[['mode','levels','vec_rms','vec_med','temp_rms']].round(4).to_string(index=False))
    save(a,'extra_stats')
if __name__=='__main__':main()
