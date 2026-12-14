"""Small weather excerpts for checking the Mode S wind derivation, UTC 16:46 to 17:20."""
from inputs import *
import sys,json,requests,re
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(ROOT.parent/'phase8'))
import era
def ncep(key):
    url=f'https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure/{key}.2014.nc.ascii?{key}[262:1:263][1:1:9][33:1:36][40:1:42]'
    file=CACHE/(key+'.txt')
    if not file.is_file():
        r=requests.get(url,timeout=60)
        r.raise_for_status();assert '1877460' in r.text
        file.write_bytes(r.content)
    a=file.read_bytes()
    return dict(name=key,source=url,sha=era.sha(a),n=len(a))
def clip(k):
    file=CACHE/(k+'_16.npz')
    if not file.is_file():
        m,ix,iy,ip,x,y=era.readmeta()
        xx=(x>=101.)&(x<=104.5)
        yy=(y>=2.)&(y<=7.5)
        pp=(np.array(era.PRES)>=225)&(np.array(era.PRES)<=700)
        meta=(m,ix[xx],iy[yy],ip[pp],x[xx],y[yy])
        a,d=era.subset(-2,k,meta)
        np.savez_compressed(file,z=a,x=x[xx],y=y[yy],p=np.array(era.PRES)[pp],info=json.dumps(d))
    b=np.load(file)
    info=json.loads(str(b['info']))
    assert era.sha(b['z'].tobytes())==info['sha256_le_float32']
    return dict(name=k,source=info['source'],sha=info['sha256_le_float32'],n=b['z'].size)
def fetch():
    era.readmeta()
    with ThreadPoolExecutor(4) as pool:
        p=list(pool.map(ncep,['air','uwnd','vwnd']))+list(pool.map(clip,'uvt'))
    d=pd.DataFrame(p).sort_values('name').reset_index(drop=True)
    if (ROOT/'weather_source.csv').is_file():
        assert d.equals(pd.read_csv(ROOT/'weather_source.csv'))
    else:save(d,'weather_source')
    print(d[['name','n']])
if __name__=='__main__':fetch()
