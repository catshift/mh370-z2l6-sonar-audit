"""Treat line translations as sensitivity checks, not independent null observations."""
from strokes import *
def trial(a,k,model,tol=2.,restrict=False):
    g=shape('slash'+k,model)
    p,q=np.asarray(g.coords)
    u=(q-p)/g.length;v=np.array([-u[1],u[0]])
    steps=np.arange(-24,24.01,.25);move=np.arange(-30.,31.,1.)
    h,b=np.meshgrid(move,steps)
    along=h.ravel();side=b.ravel()
    if restrict:
        ps=p+along[:,None]*u+side[:,None]*v
        ends=np.stack([ps,ps+(q-p)],axis=1)
        poly=cov('OI18')
        sh.prepare(poly)
        take=sh.covers(poly,sh.linestrings(ends))
        along=along[take];side=side[take]
    origin=(side==0)&(along==0)
    assert origin.sum()==1
    # Preselect a large box independent of translations. Distances in projected km.
    r=points(a.lon.values,a.lat.values)-p
    i=(np.abs(r@v)<30.)&(np.abs(r@u-g.length/2.)<g.length/2.+36.)
    t=a[i];r=r[i]
    x,y=r@u,r@v
    result=[]
    for mask,h0 in [('all',np.ones(len(t),bool)),('slow',t.kts.values<4.)]:
        count=np.zeros(len(side),int);mx=np.full(len(side),-np.inf);mn=-mx
        run=count.copy();longest=count.copy();runspan=np.zeros(len(side))
        prev=0.;ax=np.full(len(side),0.)
        for j,(timed,z,c,sel) in enumerate(zip(t.utc,x,y,h0)):
            dist=np.hypot(c-side,np.maximum(0.,abs(z-along-g.length/2.)-g.length/2.))
            ok=(dist<=tol)&sel
            where=np.clip((z-along)/g.length,0.,1.)
            count+=ok
            mx[ok]=np.maximum(mx[ok],where[ok])
            mn[ok]=np.minimum(mn[ok],where[ok])
            if not j or (timed-prev).total_seconds()> (3660 if t.leg.iloc[0]==1 else 1860):run[:]=0
            prev=timed
            ax[run==0]=where[run==0]
            run=(run+1)*ok
            longest=np.maximum(longest,run)
            runspan=np.maximum(runspan,np.where(ok,abs(where-ax),0.))
        span=np.maximum(0.,mx-mn)
        stats=dict(count=count,span=span,longest=longest,travel=runspan)
        row=dict(label=k,model=model,leg=a.leg.iloc[0],tol=tol,subset=mask,restricted=restrict,n=len(side))
        good=np.ones(len(side),bool)
        for name,y0 in stats.items():
            val=y0[origin][0]
            row[name]=val
            row[name+'_ge']=(y0>=val-1.e-7).mean()
            good&=(y0>=val-1.e-7)
        row['ge']=good.mean()
        row['neighbors']=good.sum()
        row['count_possible']=count.max()
        row['travel_possible']=runspan.max()
        result.append(row)
    return result
def main():
    d=ships().query('inbox')
    d=d[(d.leg==1)|((d.leg==4)&d.utc.between('2026-12-06T00:00Z','2026-12-12T19:00Z'))]
    y=[]
    for _,a in d.groupby('leg'):
        for k in 'AB':
            for model in models2():
                for tol in (2.,5.):
                    for restrict in (False,True):y+=trial(a,k,model,tol,restrict)
    t=pd.DataFrame(y)
    t.to_csv(ROOT/'translations.csv',index=False,float_format='%.7f')
    print(t.query('model=="terrain" and restricted==True and (count>0)')[['label','leg','tol','subset','n','count','longest','span','travel','ge','count_ge','travel_ge']].round(3).to_string(index=False))
if __name__=='__main__':main()
