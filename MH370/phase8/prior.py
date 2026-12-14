"""Recover published map geometry and digitise Figure 4.2 vector endpoints after 17:40 UTC."""
from coastfit import *
from scipy.stats import theilslopes
def vector():
    # The last solid subpaths are drawn in reverse section order in the PDF.
    with fitz.open(fetch('springer')) as d:
        paths=d[33].get_drawings()
    x0,x1=paths[4]['rect'].x0,paths[5]['rect'].x0
    xx=lambda x:7200*(x-x0)/(x1-x0)-5400
    out=[]
    for n,name,top,lo,hi in [(34,'speed_kt',4,100,600),(70,'track_deg',42,-150,50)]:
        y0,y1=paths[top]['rect'].y0,paths[top]['rect'].y1
        assert abs(y1-y0-96.8)<.1
        assert paths[n]['dashes']=='[] 0'
        for i,item in enumerate(paths[n]['items']):
            x,y=item[-1]
            speed=lo+(hi-lo)*(y1-y)/(y1-y0)
            t=xx(x)
            if t<-1200:continue
            stamp=(EPOCH+pd.Timedelta(seconds=t)).isoformat(timespec='milliseconds')
            out.append(dict(kind=name,segment=i,x=x,y=y,seconds=t,utc=stamp,value=speed%360 if name=='track_deg' else speed))
    q=pd.DataFrame(out)
    q.to_csv(ROOT/'vector_radar.csv',float_format='%.7f',index=False)
    return q
def beams():
    # Screen only. The red channel resolves the two fine yellow rays against the blue sea.
    # Exclude the vertical BTO line, the pin label and 100+ px near the apex where they blend.
    a=image(1).astype(float)
    v=a[:,:,2]
    vals=[]
    for x in range(179,439):
        if 190<=x<=207:continue
        y0=142.3+.367*(x-181)
        s=int(round(y0))
        base=np.median(v[np.r_[s-14:s-10,s+11:s+15],x])
        row={'x':x}
        for sign,key in [(-1,'upper'),(1,'lower')]:
            yc=y0+sign*.01955*(579-x)
            # Observed radius to each edge is unknown. Locate local maximum first.
            i=np.arange(int(round(yc))-2,int(round(yc))+3)
            i=i[(i-y0)*sign>2.20]
            if not len(i):continue
            k=i[np.argmax(v[i,x])]
            if v[k,x]-base<17 or v[k,x]>154:continue
            yy=k+np.array([-1,0,1])
            w=np.maximum(v[yy,x]-base,0.)
            if max(w)>w[1]+10:continue
            row[key]=np.sum(w*yy)/np.sum(w)
        vals.append(row)
    return pd.DataFrame(vals)
def fan_fit(q):
    params=[]
    for key in ['upper','lower']:
        x,y=q['x'].to_numpy(),q[key].to_numpy()
        use=np.isfinite(y)
        guess=np.polyfit(x[use],y[use],1)
        loss=lambda b:(y[use]-np.polyval(b,x[use]))
        opt=least_squares(loss,guess,loss='cauchy',f_scale=.25)
        params.append(opt.x)
    l,u=params
    x=(u[1]-l[1])/(l[0]-u[0])
    y=np.polyval(l,x)
    return x,y,*l,*u
def fan():
    t=beams()
    x,y,*p=fan_fit(t)
    print('apex',x,y,'sides',p)
    for key,b in [('upper',p[:2]),('lower',p[2:])]:
        r=t[key]-np.polyval(b,t.x)
        print(key,t[key].count(),np.round(np.nanpercentile(abs(r),[50,80,95]),3))
    rng=np.random.default_rng(434)
    cut=np.array_split(np.arange(len(t)),16)
    res=[]
    for j in range(250):res.append(fan_fit(t.iloc[np.concatenate([cut[v] for v in rng.integers(0,16,16)])]))
    print('resampling',np.percentile(np.array(res)[:,:2],[2.5,50,97.5],axis=0))
    pd.DataFrame([dict(variant='full',lo=0,hi=999,x=x,y=y)]+[
        dict(variant='cut',lo=a,hi=b,**dict(zip(['x','y'],fan_fit(t[(t.x>=a)&(t.x<=b)])[:2])))
        for a,b in [(179,340),(179,385),(179,410),(230,410),(240,380),(270,430)]]).to_csv(ROOT/'fan_windows.csv',index=False,float_format='%.6f')
    pd.DataFrame(res,columns=['x','y','slope1','intercept1','slope2','intercept2']).to_csv(ROOT/'fan_blocks.csv',index=False,float_format='%.6f')
    return x,y,np.array(p)
def regs():
    q=pd.read_csv(ROOT/'coast_registration.csv')
    for k in (0,1):
        for j,p in q[q.figure==[4.1,4.3][k]].iterrows():
            b=p[['origin_e_km','origin_n_km','scale_ppt','rotation_mrad']].to_numpy()
            if p.aspect:b=np.r_[b,p.yscale_ppt]
            yield k,j,p.to_dict(),b,bool(p.sphere)
def geometry():
    vec=vector()
    a=vec.groupby('kind').tail(2)
    print(a[['kind','seconds','value']].round(3).to_string(index=False))
    time0=a[a.kind=='speed_kt'].seconds.iloc[0]
    time1=a[a.kind=='speed_kt'].seconds.iloc[1]
    hx,hy,p=fan()
    out=[]
    for k,j,info,b,sphere in regs():
        x,y=[(111.95,125.55),(226.45,161.25)][k]
        x1,y1=inverse(k,b,x,y,sphere)
        row=dict(index=j,**info,lon_last=x1,lat_last=y1,mekar_nm=G.inv(x1,y1,96.3408,6.5777)[2]/1852)
        if k==1:
            x0,y0=inverse(k,b,hx,hy,sphere)
            az,a2,dist=G.inv(x0,y0,x1,y1)
            x2,y2=inverse(k,b,172.,138.6,sphere)
            cat,_,proj=G.inv(x0,y0,x2,y2)
            side1,side2=[G.inv(x0,y0,*inverse(k,b,180.,np.polyval(c,180.),sphere))[0] for c in [p[:2],p[2:]]]
            row.update(lon_early=x0,lat_early=y0,course=az%360,range_nm=dist/1852,speed_kt=dist/1852*3600/(time1-time0),
                       yellow=cat%360,cone=abs(side1-side2),fan_nm=proj/1852)
        out.append(row)
    s=pd.DataFrame(out)
    s.to_csv(ROOT/'radar_map.csv',index=False,float_format='%.8f')
    print(s.query('drop==-1 and sphere==0 and aspect==0')[['figure','threshold','lon_last','lat_last','mekar_nm','lon_early','lat_early','course','speed_kt','yellow','cone']].round(4).to_string(index=False))
if __name__=='__main__':geometry()
