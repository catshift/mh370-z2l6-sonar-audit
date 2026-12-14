"""Extract map marker centers in the released animation, using the original local pixels.
Color association to supplemental Figure S4 is a working assumption. Test all IDs as well.
"""
from herbert import CACHE,HOME
from rerank import sample,dist,d
from figurecheck import extract
from sst import SST
import numpy as np,pandas as pd,cv2
from datetime import date,timedelta
refs={2410:(249,4,5),2632:(5,6,247),3003:(105,210,3),3306:(148,110,216),7228:(255,163,4)}
def images():
    cap=cv2.VideoCapture(str(CACHE/'Feb25_animation.mp4'))
    assert int(cap.get(cv2.CAP_PROP_FRAME_COUNT))==696
    i=0;last=None;frames=[]
    while True:
        ok,a=cap.read()
        if not ok:break
        assert a.shape[:2]==(572,1100)
        day=a[39:75,58:240,0]<155
        if last is None or np.sum(day!=last)>42:frames.append((i,a))
        last=day;i+=1
    cap.release()
    assert len(frames)==155 and frames[0][0]==0 and frames[-1][0]==692
    return frames
def scale(frame):
    # Dark tick marks in two disjoint gutters adjacent to the map.
    grey=frame.mean(axis=2)
    def calibration(block,position):
        z=np.maximum(0,210-block).sum(axis=0)
        pix=np.arange(len(z))
        cent=[]
        for p in position:
            w=z*(abs(pix-p)<3)
            cent.append(np.average(pix,weights=w))
        return np.array(cent)
    tx=calibration(grey[479:482,:932],[138,257,375,494,613,732,851])
    ty=calibration(grey[:479,57:60].T,[115,175,234,293,353,412,472])
    hx=np.polyfit(np.arange(50,111,10),tx,1)
    hy=np.polyfit(np.arange(5,36,5),ty,1)
    assert max(abs(np.polyval(hx,np.arange(50,111,10))-tx))<.55
    assert max(abs(np.polyval(hy,np.arange(5,36,5))-ty))<.55
    print('tick transform',hx,hy,flush=True)
    return hx,hy
def locate(frame):
    x0,y0=141,273
    rgb=frame[y0:460,x0:456,::-1].astype('f')
    z=rgb@np.array([.299,.587,.114],'f')
    h,w=np.mgrid[-10:11,-10:11]
    r=np.hypot(w,h)
    def kernel(a):return (a/a.sum()).astype('f')
    def convolve(a,k):return cv2.filter2D(a,-1,kernel(k))
    ring=np.exp(-((r-6.9)/.9)**2)
    inside=(r<=4.6)
    # Look for colored interiors with a thin dark outline. A plotted trail has no outline.
    relative=convolve(z,(r>8.4)&(r<10))-convolve(z,ring)
    ring_strength=np.clip(relative/115,0,1)
    for idx,c in refs.items():
        diff=np.sum((rgb-np.array(c,'f'))**2,axis=-1)
        affinity=convolve(np.exp(-diff/(2*50.**2)),inside)
        field=affinity*(.37+.63*ring_strength)
        _,peak,_,(x,y)=cv2.minMaxLoc(field)
        field[max(0,y-12):y+13,max(0,x-12):x+13]=0
        second=field.max()
        yield idx,x+x0,y+y0,peak,second,affinity[y,x],ring_strength[y,x]
def extract_tracks():
    movie=images()
    (a,b),(c,e)=scale(movie[0][1])
    points=[]
    for k,(frame,img) in enumerate(movie):
        for idx,x,y,peak,second,color,outline in locate(img):
            points.append(dict(id=idx,k=k,date=date(2015,2,25)+timedelta(days=k),frame=frame,x=x,y=y,
                         lon=(x-b)/a,lat=-(y-e)/c,peak=peak,second=second,color=color,outline=outline))
    f=pd.DataFrame(points)
    f['trusted']=(f.peak>=.5)&(f.peak-f.second>=.055)&(f.color>.65)
    f['island']=d.hav(f.lon,f.lat,55.5,-21.1)
    f.to_csv(HOME/'movie_points.csv',index=False,float_format='%.6f')
    return f
def test(f):
    X,Y,T=sample('Feb25')
    rows=[]
    for idx,g in f.groupby('id'):
        h=g[g.trusted].copy()
        dt=np.diff(h.k)
        step=d.hav(h.lon.values[1:],h.lat.values[1:],h.lon.values[:-1],h.lat.values[:-1])/dt
        print(idx,len(h),'speed_max',round(step.max(),1),'first + last',h[['k','lon','lat']].iloc[[0,-1]].round(2).values.tolist(),
             'closest',h.loc[h.island.idxmin(),['k','island']].values.tolist(),flush=True)
        for offset in [0,-1,1,-2,2]:
            k=2*h.k.to_numpy()+offset
            ok=(k>=0)&(k<X.shape[1])
            k=k[ok]
            x=h.lon.to_numpy()[ok];y=h.lat.to_numpy()[ok]
            def delta(a):
                return d.hav(X[a][:,k],Y[a][:,k],x[None,:],y[None,:])
            err=np.concatenate([np.sqrt(np.mean(delta(slice(i,i+5000))**2,axis=1)) for i in range(0,len(X),5000)])
            o=np.argsort(err)
            best=o[0];j=idx-1
            rows.append(dict(id=idx,n=len(k),offset_hours=12*offset,same_id_km=err[j],
                        best_id=best+1,best_km=err[best],runnerup_km=err[o[1]],lon0=X[best,0],lat0=Y[best,0],
                        lonfinal=X[best,-1],latfinal=Y[best,-1],
                        min_km=h.island.min(),closest_day=h.k.loc[h.island.idxmin()],max_km_per_day=step.max()))
    r=pd.DataFrame(rows)
    print(r.query('offset_hours==0').round(2).to_string(index=False))
    r.to_csv(HOME/'movie_matches.csv',index=False,float_format='%.5f')
def crosscheck(f):
    sea=SST()
    fig=dict(extract())
    X,Y,_=sample('Feb25')
    ans=[]
    for idx,h in f[f.trusted].groupby('id'):
        k=h.k.to_numpy()
        a=sea(354+k,h.lat.to_numpy(),h.lon.to_numpy())
        b=sea(354+k,Y[idx-1,k],X[idx-1,k])
        for subject,u in [('movie',a),('same_csv_id',b)]:
            for i,y in fig.items():
                r=y[k]
                kept=np.isfinite(r+u)
                ans.append(dict(id=idx,source=subject,figure=i,n=kept.sum(),bias=np.nanmean(u-r),
                     rms=np.nanmean((u-r)**2)**.5,r=np.corrcoef(u[kept],r[kept])[0,1]))
    pd.DataFrame(ans).to_csv(HOME/'movie_temperature.csv',index=False,float_format='%.5f')
if __name__=='__main__':
    f=extract_tracks()
    test(f)
    crosscheck(f)
