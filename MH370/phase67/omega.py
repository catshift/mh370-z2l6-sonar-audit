"""Public ERA5 vertical pressure velocity. Same block decoder and source as phase 8."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'phase8'))
import era
import numpy as np,pandas as pd
NX=(83,99)
NY=(-43,-28)
def retrieve():
    m,i,j,k,x,y=era.readmeta()
    okx=(x>=NX[0])&(x<=NX[1]);oky=(y>=NY[0])&(y<=NY[1])
    meta=(m,i[okx],j[oky],k[:9],x[okx],y[oky])
    era.VARIABLES['w']='vertical_velocity'
    assert m['vertical_velocity/.zattrs']['units']=='Pa s**-1'
    def call(t):
        a,b=era.subset(t,'w',meta)
        b['variables']='150-450 hPa';b['west']=NX[0];b['east']=NX[1];b['south']=NY[0];b['north']=NY[1]
        return a,b
    with era.ThreadPoolExecutor(2) as p:out=list(p.map(call,[6,7]))
    np.savez_compressed(CACHE/'omega.npz',x=meta[4],y=meta[5],w=np.stack([a for a,b in out]),p=era.PRES[:9])
    d=pd.DataFrame([b for a,b in out]);d.to_csv(HERE/'omega.csv',index=False)
    print(d[['utc','sha256_le_float32','bytes_read','vmin','vmax']].to_string(index=False))
if __name__=='__main__':retrieve()
