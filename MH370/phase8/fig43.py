"""Independent numerical checks of Figure 4.3 and the final two filtered radar estimates."""
from prior import *
from sat import link
from scipy.optimize import brentq
def bounds():
    with fitz.open(fetch('springer')) as d:paths=d[33].get_drawings()
    q=vector().groupby('kind').tail(2).copy()
    for name,dots,axis,lo,hi in [('speed_kt',39,4,100.,600.),('track_deg',75,42,-150.,50.)]:
        pts=np.array([list(p) for item in paths[dots]['items'] for p in item[1:]])
        y0,y1=paths[axis]['rect'].y0,paths[axis]['rect'].y1
        for j,x in q.loc[q.kind==name,'x'].items():
            y=pts[abs(pts[:,0]-x)<.01,1]
            assert len(np.unique(y))==2
            vals=lo+(hi-lo)*(y1-y)/(y1-y0)
            if name=='track_deg':vals%=360.
            q.loc[j,['lower3','upper3','sigma_read']]=[min(vals),max(vals),np.ptp(vals)/6.]
    q.to_csv(ROOT/'radar_bounds.csv',index=False,float_format='%.7f')
    return q
def curve():
    red=image(1)[:,:,2].astype(float)
    v=np.arange(6,415)
    i=np.round(175+v*.114).astype(int)[:,None]+np.arange(-8,9)[None,:]
    a=red[v[:,None],i]
    key=i[:,0]+a.argmax(1)
    k=key[:,None]+np.arange(-1,2)
    w=np.maximum(red[v[:,None],k]-np.median(a,axis=1)[:,None],0.)
    px=(k*w).sum(1)/w.sum(1)
    use=(w[:,1]>80)&((v<128)|(v>165))
    return px[use],v[use]
def solvearc():
    xx,yy=curve()
    rows=[]
    radar=pd.read_csv(ROOT/'radar_map.csv').set_index('index')
    for k,j,info,b,sphere in regs():
        if k==0:continue
        x,y=inverse(k,b,xx,yy,sphere)
        e=radar.loc[j]
        for fl in [0,250,300,350,400]:
            h=fl*.03048
            t=1534.461
            bt,_=link(t,x,y,h,0,0)
            if j==14 and fl==300:
                pd.DataFrame(dict(px=xx,py=yy,lon=x,lat=y,bto300=bt)).to_csv(ROOT/'fig43_arc.csv',index=False,float_format='%.7f')
            rec=dict(index=j,n=len(bt),fl=fl,median=np.median(bt),p05=np.percentile(bt,5),p95=np.percentile(bt,95),
                equatorward=np.median(bt[yy>300]),poleward=np.median(bt[yy<90]))
            def speed(dt,meas):
                def f(d):
                    x1,y1,_=G.fwd(e.lon_last,e.lat_last,e.course,d*1852)
                    return link(dt,x1,y1,h,0.,0.)[0]-meas
                return brentq(f,-50,130)*3600/(dt-1332.207)
            for name,dt,meas in [('r600',1527.421,12520),('a7820',t,12600),('r28',1694.904,12480)]:
                rec[name+'_kt']=speed(dt,meas)
                x1,y1,_=G.fwd(e.lon_last,e.lat_last,e.course,(dt-1332.207)*507.813*1852/3600)
                rec[name+'_residual']=link(dt,x1,y1,h,0.,0.)[0]-meas
            rows.append(rec)
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'fig43_checks.csv',index=False,float_format='%.6f')
    return q
if __name__=='__main__':
    print(bounds().round(3).to_string(index=False))
    q=solvearc()
    print(q[q['index']==14].round(2).to_string(index=False))
    print(q.loc[q.fl==300,['index','median','p05','p95']].round(2).to_string(index=False))
