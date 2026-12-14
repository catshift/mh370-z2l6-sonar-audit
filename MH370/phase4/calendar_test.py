"""Arrival-window sensitivity. Compare moving trajectories to stationary locations on identical dates."""
from shell_match import np,pd,HOME,SST,d,get_t
def test():
    sea=SST()
    ref,days,obs=get_t()
    tback=np.arange(154,-1,-1)
    stations=[]
    for radius in (50,100,150,250):
        iy,ix=np.where(~sea.land)
        dx=d.hav(sea.x[ix],sea.y[iy],55.5,-21.1)
        a=(dx<=radius)
        t=sea.sst[-155:,iy[a],ix[a]].T
        diff=t-ref[None,:]
        rm=np.mean(diff**2,axis=1)**.5
        stations.append(dict(radius=radius,n=a.sum(),rms_min=rm.min(),rms_median=np.median(rm),shape_median=np.median(np.std(diff,axis=1))))
    pd.DataFrame(stations).to_csv(HOME/'stationary.csv',index=False,float_format='%.5f')
    print(stations[2])
    res=[]
    for model in ['fast','proxy']:
        z=np.load(HOME/f'replay_{model}.npz')
        X,Y=z['xy'].transpose((2,0,1)).astype(float)
        T=z['t']
        for width in (0,1,3,7,10,14,17,20):
            offs=len(T)-1-width*2
            ds=d.hav(X[:,offs:],Y[:,offs:],55.5,-21.1)
            dist=np.where(np.isfinite(ds),ds,np.inf)
            hit=dist.min(axis=1)<=150
            i=np.flatnonzero(hit)
            j=offs+np.argmin(dist[hit],axis=1)
            recent=j[:,None]-2*tback
            x=X[i[:,None],recent]
            y=Y[i[:,None],recent]
            continuous=np.isfinite(x).all(axis=1)
            assert continuous.all()
            s=sea(T[recent],y,x)
            # Control local seasonal cycle at each fitted particle's endpoint, same date as that particle.
            fixed=sea(T[recent],y[:,[-1]],x[:,[-1]])
            start=sea(T[recent],y[:,[0]],x[:,[0]])
            e=s-ref[None,:]
            assert np.isfinite(e+fixed+start).all()
            def rms(q):return np.sqrt(np.mean(q**2,axis=1))
            a=pd.DataFrame(dict(model=model,window=width,id=z['id'][hit],south=z['lat'][hit],day=T[j],
                                dist=dist[hit].min(axis=1),survived=z['survived'][hit],exit_same=z['end'][hit]==T[j],
                                full=rms(e),anchor=rms(s[:,days]-obs),shape=np.std(e,axis=1),bias=e.mean(axis=1),
                                fixed=rms(fixed-ref),start=rms(start-ref),fixed_shape=np.std(fixed-ref,axis=1),
                                x0=x[:,0],y0=y[:,0],x1=x[:,-1],y1=y[:,-1]))
            a['stop']=~a.survived&a.exit_same
            a['beats_end']=a.full<a.fixed
            a['beats_start']=a.full<a.start
            a['beats_shape']=a['shape']<a.fixed_shape
            a['under1']=a.full<1
            a['anchors_under1']=a.anchor<1
            res.append(a)
    f=pd.concat(res,ignore_index=True)
    f.to_csv(HOME/'by_window.csv.gz',index=False,float_format='%.5f')
    g=f.groupby(['model','window']).agg(n=('id','size'),under1=('under1','sum'),anchors_lt1=('anchors_under1','sum'),
        stopped=('stop','sum'),min=('full','min'),median=('full','median'),static_end=('fixed','median'),
        beats_end=('beats_end','mean'),beats_start=('beats_start','mean'),shape=('shape','median'),
        static_shape=('fixed_shape','median'),beats_shape=('beats_shape','mean')).reset_index()
    g.to_csv(HOME/'windows.csv',index=False,float_format='%.5f')
    print(g.round(2).to_string(index=False))
    q=f.query('window==20 and under1')
    print(q[['id','south','day','dist','survived','stop','full','anchor','fixed','start','shape','fixed_shape']].round(2).to_string(index=False))
if __name__=='__main__':test()
