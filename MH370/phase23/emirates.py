"""UAE405 consistency along filed route. Screen marker known; not an independent search."""
from airways import *
@lru_cache(None)
def winds():
    with np.load(D.parent/'phase8'/'.cache'/'era8.npz') as f:
        return RegularGridInterpolator((f['hours'],np.log(f['p']),f['y'],f['x']),
                        np.stack([f[k] for k in ['u','v','t']],axis=-1))
def track(gs=None,alt=None,step=5.):
    t=pd.read_csv(D/'positions.csv')
    start=t[(t.flight=='UAE405')&(t.kind=='project1')].iloc[0]
    a=[(start.from_x,start.from_y),coord(973508,61056),coord(962928,63014),WAY['NILAM'],WAY['IGOGU']]
    b=[311,300,300,300,340]
    mach=[.82,.82,.83,.83]
    path=[]
    time=start.from_t;km=0.
    for i,(prev,w) in enumerate(zip(a,a[1:])):
        x,y=prev
        bearing,_,distance=G.inv(x,y,*w)
        f=0.
        while f<1.:
            az,_,r=G.inv(x,y,*w)
            h=b[i]+(b[i+1]-b[i])*f if alt is None else alt
            if gs is None:
                u,v,T=winds()([(time-64800.)/3600,np.log(pressure(h)),y,x])[0]
                a0=np.radians(az)
                tas=mach[i]*np.sqrt(1.4*287.05287*T)
                speed=(u*np.sin(a0)+v*np.cos(a0)
                    +np.sqrt(tas*tas-(u*np.cos(a0)-v*np.sin(a0))**2))
            else:speed=gs*KTS
            path.append([time,x,y,h,speed/KTS,km])
            dt1=min(step,r/speed)
            x,y,_=G.fwd(x,y,az,speed*dt1)
            km+=dt1*speed*.001
            f+=(dt1*speed/distance)
            time+=dt1
            if r-speed*dt1<.001:break
    return np.array(path)
def main():
    q=pd.read_csv(D/'airways.csv')
    r=q[(q.flight=='UAE405')&(q.fl==340)].iloc[0]
    rows=[]
    for title,v,h in [('previousGS',493.,340.),('previousGS-10',483.,340.),('previousGS+10',503.,340.),
               ('levels',None,None),('FL300',None,300.),('FL320',None,320.),('FL340',None,340.)]:
        path=track(v,h)
        def p(t):return tuple(np.interp(t,path[:,0],col) for col in path[:,1:4].T)
        t=calctime(p)
        obj=location(p,t)
        g=o.geod(r.peak_x,r.peak_y,obj['ground_x'],obj['ground_y'])
        rows.append(dict(scenario=title,**obj,error=g,avg_kt=np.interp(t,path[:,0],path[:,5])*1000/KTS/(t-path[0,0])))
    out=pd.DataFrame(rows)
    out.to_csv(D/'emirates.csv',index=False,float_format='%.9g')
    print(out[['scenario','sec','avg_kt','fl','ground_x','ground_y','error']].round(4).to_string(index=False))
if __name__=='__main__':main()
