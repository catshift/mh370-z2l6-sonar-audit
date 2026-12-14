"""Extend the higher-resolution 61-day Pemba check across the equator."""
from coastal_fields import *
def make(kind):
    tag='north'
    folder=CACHE/tag
    folder.mkdir(exist_ok=True)
    jobs=list(work(kind,START+timedelta(days=775),START+timedelta(days=837)))
    return [fetch(job,folder,(36,-4,62,8)) for job in jobs],jobs,folder
def prep():
    with ThreadPoolExecutor(2) as pool:
        a=list(pool.map(make,['current','wave']))
    info=[]
    for kind,(paths,jobs,folder) in zip(['current','wave'],a):
        assert all(paths)
        store(kind,jobs,'north',folder)
        base=np.load(CACHE/f'{kind}-kojani.npz')
        top=np.load(CACHE/f'{kind}-north.npz')
        assert np.array_equal(base['t'],top['t']) and np.allclose(base['x'],top['x'])
        start=(np.abs(top['y']-base['y'][-1])).argmin()+1
        assert start>1 and np.allclose(base['y'][-start:],top['y'][:start])
        values={}
        for var in fields.spec[kind][0]:
            u,v=base[var],top[var]
            assert np.array_equal(u[:,-start:],v[:,:start])
            values[var]=np.concatenate((u,v[:,start:]),axis=1)
        np.savez_compressed(CACHE/f'{kind}-extended.npz',t=base['t'],x=base['x'],y=np.r_[base['y'],top['y'][start:]],**values)
        info+=fields.prepare(kind,'extended')
    pd.DataFrame(info).to_csv(HOME/'field_checks_extended.csv',index=False,float_format='%.8g')
if __name__=='__main__':prep()
