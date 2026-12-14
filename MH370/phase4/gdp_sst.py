"""Attach independently recorded NOAA GDP fitted drifter temperatures to phase 3 records."""
from pathlib import Path
import numpy as np, numcodecs, requests, json, time
from concurrent.futures import ThreadPoolExecutor
HOME=Path(__file__).resolve().parent
PH3=HOME.parent/'phase3'
DATA='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_sep23.zarr/'
METADATA=json.loads((PH3/'gdp.json').read_text(encoding='utf8'))['metadata']
def get(name,n):
    var=f'{name}.{n}'
    p=PH3/'raw'/var
    if not p.exists():p=HOME/'.cache'/var
    m=METADATA[name+'/.zarray']
    for k in range(5):
        try:
            if not p.exists():
                p.parent.mkdir(exist_ok=True)
                r=requests.get(DATA+name+'/'+str(n),timeout=50)
                r.raise_for_status()
                p.write_bytes(r.content)
            return np.frombuffer(numcodecs.get_codec(m['compressor']).decode(p.read_bytes()),dtype=m['dtype'])
        except Exception:
            if k>=4:raise
            time.sleep(k+2)
def load(name,ii):
    size=METADATA[name+'/.zarray']['chunks'][0]
    out=np.empty(len(ii))
    def gather(n):
        z=ii//size==n
        out[z]=get(name,n)[ii[z]%size]
    with ThreadPoolExecutor(3) as pool:list(pool.map(gather,np.unique(ii//size)))
    return out
def collect():
    obs=np.load(PH3/'buoys.npz')['obs']
    ids=get('id',0)
    offsets=np.r_[0,np.cumsum(get('rowsize',0))]
    indices=np.zeros(len(obs),dtype=np.int64)
    for buoy in np.unique(obs[:,0]):
        i,=np.flatnonzero(ids==buoy)
        ix=np.flatnonzero(obs[:,0]==buoy)
        n=METADATA['time/.zarray']['chunks'][0]
        first,last=offsets[i:i+2]
        trange=np.concatenate([get('time',a) for a in range(first//n,(last-1)//n+1)])[first%n:first%n+last-first]
        assert (np.diff(trange)>0).all()
        pos=np.searchsorted(trange,obs[ix,1])
        assert (trange[pos]==obs[ix,1]).all()
        indices[ix]=first+pos
    assert np.array_equal(load('lon',indices),obs[:,2])
    assert np.array_equal(load('lat',indices),obs[:,3])
    assert np.array_equal(load('time',indices),obs[:,1])
    # This experimental six-hourly snapshot labels 'temp' K, but stored
    # values span 1.16 to 32.27 in this subset. Check against OISST too.
    T=load('temp',indices)
    assert 10 < np.nanmedian(T) < 35 and np.nanmax(T) < 45
    err=load('err_temp',indices)
    print('temp',np.nanpercentile(T,[0,1,50,99,100]),np.isfinite(T).sum())
    print('err',np.nanpercentile(err,[0,1,50,99,100]),np.isfinite(err).sum())
    np.savez_compressed(HOME/'gdp_sst.npz',temp=T.astype('f'),err=err.astype('f'),idx=indices)
if __name__=='__main__':collect()
