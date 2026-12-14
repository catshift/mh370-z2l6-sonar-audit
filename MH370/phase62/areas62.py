"""Tighter analytic extrema over each 4 m bin for all retained cells. No descent-rate interpolation."""
from range62 import *
def bulk(lon,lat,rule):
    t,b0,allow=RULES[rule]
    edges=np.arange(3049)*.004
    _,p,_,_,n=sat.frame(lon,lat,0.)
    s=sat.ephem(t)[0]
    L=s-p
    z=sat.dot(L,n)[:,None]
    q=np.linalg.norm(np.cross(L,n),axis=1)[:,None]
    assert np.all(z>13)
    r=np.sqrt(q*q+(z-edges)**2)
    assert r.min()>SLANT
    r0=(b0+495679.)*sat.C/2.e6-np.linalg.norm(s-sat.GES)
    w=allow*sat.C/2.e6
    gap=np.maximum(0,np.maximum(r[:,1:]-r0-w,r0-w-r[:,:-1]))
    c=q/r[:,1:]
    ratio=1+edges[1:]/RMIN
    curve=1/RMIN+ratio/SLANT
    d=2*(gap/ratio)/(np.sqrt(c*c+2*curve*gap/ratio)+c)
    return edges[1:],d
def margin(lon,lat,mode):
    results=[]
    for start in range(0,len(lon),160):
        hi,req=bulk(lon[start:start+160],lat[start:start+160],mode)
        assert (req>=0).all()
        out=[]
        for h in HT:
            n=round(h/.004)
            for kt,extra in [(500,0.),(500,2.),(550,5.)]:
                for fpm in (10000,13800):
                    speed=kt*co.KTS
                    # 4 m buffer beyond the centre covers all corners of a conceptual 5 m cell.
                    reach=extra+.004+speed*((co.T2-RULES[mode][0])/1000+hi[:n]/(fpm*FPM))
                    out.append(np.min(req[:,:n]-reach,axis=1))
        results.append(np.stack(out))
    return np.hstack(results)
def run():
    d=pd.read_csv(P62.parent/'phase60'/'samples.csv.gz')
    d=d.loc[d.retained].copy()
    print(len(d))
    result=[]
    for mode in ['first','both','union','both2','union2']:
        vals=margin(d.lon.to_numpy(),d.lat.to_numpy(),mode)
        f=iter(vals)
        for cap in HT:
            for kt,extra in [(500,0.),(500,2.),(550,5.)]:
                for fpm in (10000,13800):
                    vec=next(f)
                    for tag,m in d.groupby('tag',sort=False).indices.items():
                        val=vec[m]
                        result.append(dict(tag=tag,mode=mode,km=cap,kt=kt,extra=extra,fpm=fpm,
                          lower=val.min(),upper=val.max(),excluded=(val>0).sum(),n=len(val)))
        print(mode,flush=True)
    tab=pd.DataFrame(result)
    tab.to_csv(P62/'areas.csv',index=False,float_format='%.8f')
    print(tab[(tab['mode']=='union2')&(tab.km==12.192)&(tab.kt==550)&(tab.fpm==13800)].round(3).to_string(index=False))
    print(tab[(tab['mode']=='both')&(tab.km==9.144)&(tab.extra==0.)&(tab.fpm==13800)].round(3).to_string(index=False))
if __name__=='__main__':run()
