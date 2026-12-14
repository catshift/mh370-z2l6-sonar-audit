"""One pre-departure ERA5 hour for first-flight meteorology cross-checks only."""
from era import *
def main():
    meta=readmeta()
    size=meta[0]['time/.zarray']['chunks'][0]
    a=np.frombuffer(numcodecs.get_codec(meta[0]['time/.zarray']['compressor']).decode(
        (STORE/('time'+str(HOUR//size)+'.bin')).read_bytes()),meta[0]['time/.zarray']['dtype'])
    assert a[HOUR%size-2]==HOUR-2
    def one(k):
        p=STORE/(k+'_-2.npz')
        if not p.is_file():
            z,d=subset(-2,k,meta)
            np.savez_compressed(p,a=z,d=json.dumps(d))
        b=np.load(p);v=json.loads(str(b['d']))
        assert sha(b['a'].tobytes())==v['sha256_le_float32']
        return v
    with ThreadPoolExecutor(4) as pool:info=list(pool.map(one,VARIABLES))
    pd.DataFrame(info).to_csv(ROOT/'preflight_era.csv',index=False)
    print(sum(z['bytes_read'] for z in info))
if __name__=='__main__':main()
