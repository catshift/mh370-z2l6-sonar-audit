"""Lower-level ERA5 omega, 10 m winds, near-surface temperature and pressure."""
from pathlib import Path
import sys
P68=Path(__file__).resolve().parent
C68=P68/'.cache';C68.mkdir(exist_ok=True)
sys.path.insert(0,str(P68.parent/'phase67'))
from omega import *
SFC=['10m_u_component_of_wind','10m_v_component_of_wind','2m_temperature','surface_pressure']
def run():
    m,i,j,k,x,y=era.readmeta()
    ix=(x>=NX[0])&(x<=NX[1])
    iy=(y>=NY[0])&(y<=NY[1])
    meta=m,i[ix],j[iy],k[9:],x[ix],y[iy]
    era.VARIABLES['w']='vertical_velocity'
    def one(pair):
        name,t=pair
        if name=='omega':return era.subset(t,'w',meta)
        url=era.BASE+name+'/'+str(era.HOUR+t)+'.0.0'
        buf=era.get(url)
        z=m[name+'/.zarray']
        a=np.frombuffer(era.numcodecs.get_codec(z['compressor']).decode(buf),z['dtype']).reshape(z['chunks'])
        b=a[0][np.ix_(meta[2],meta[1])]
        return b,dict(key=name,rel_hour=t,source=url,sha256_le_float32=era.sha(b.tobytes()),
                 bytes_read=len(buf),raw_hash=era.sha(buf),vmin=b.min(),vmax=b.max())
    names=SFC+['omega']
    with era.ThreadPoolExecutor(4) as p:out=list(p.map(one,[(k,t) for k in names for t in [6,7]]))
    u={k:np.stack([out[j*2][0],out[j*2+1][0]]) for j,k in enumerate(names)}
    np.savez_compressed(C68/'surface.npz',x=x[ix],y=y[iy],**u)
    d=pd.DataFrame([r for a,r in out]);d.to_csv(P68/'sources.csv',index=False)
    print(d[['key','rel_hour','bytes_read','vmin','vmax']].to_string(index=False))
if __name__=='__main__':run()
