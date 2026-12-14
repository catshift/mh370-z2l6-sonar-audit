"""Native-pixel pair statistics. Do not compare adjacent pixels after rotating the image."""
from pathlib import Path
import sys
P58=Path(__file__).resolve().parent
sys.path.insert(0,str(P58.parent/'phase57'))
from bands import *
C58=P58/'.cache';C58.mkdir(exist_ok=True)
def diff_stats(scene,B=12):
    q,j,i,dx,dy=scene
    u=q.shape[0]//B;v=q.shape[1]//B
    x0=(np.arange(v)*B+.5*(B-1)-j)/dx
    y0=(np.arange(u)*B+.5*(B-1)-i)/dy
    x,y=np.meshgrid(x0,y0)
    a=q[:u*B,:v*B].reshape(u,B,v,B).transpose(0,2,1,3).reshape((-1,B,B))
    keep=(a.min((1,2))>0)
    val=255.-a[keep].astype('f')
    def flat(z):return z.reshape(len(z),B*(B-1)) if z.ndim==3 and z.shape[1]*z.shape[2]==B*(B-1) else z.reshape(len(z),-1)
    dx0=np.abs(flat(np.diff(val,axis=2)))
    dy0=np.abs(flat(np.diff(val,axis=1)))
    dd=np.abs(flat(val[:,1:,1:]-val[:,:-1,:-1]))
    q=np.c_[dx0,dy0]
    med=np.median(q,axis=1)
    p=np.percentile(val,[25,50,75],axis=(1,2))
    return dict(x=x.ravel()[keep],y=y.ravel()[keep],avg=val.mean((1,2)),b=p[1],iqr=p[2]-p[0],
           med=med,e=np.median(dx0,1),n=np.median(dy0,1),diag=np.median(dd,1),
           absolute=q.mean(1),m2=(q**2).mean(1))
def raw(f,r,b=12,radius=3900):
    name=C58/f'{r.ref}_{b}_{radius}.npz'
    if not name.exists():
        w=diff_stats(read_scene(f,r.x,r.y,radius),b)
        np.savez_compressed(name,**w)
    return dict(np.load(name))
def axes57(w,course):
    theta=np.deg2rad(course)
    s,c=np.sin(theta),np.cos(theta)
    return w['x']*c-w['y']*s,w['x']*s+w['y']*c
def compare(noise,level,constant=8.,coef=.18,width=1.25):
    return np.exp(-.5*((noise-constant)/width)**2)-np.exp(-.5*((noise-coef*level)/width)**2)
def values58(w):
    yield 'median',compare(w['med'],w['avg'])
    yield 'median_b',compare(w['med'],w['b'])
    yield 'x',compare(w['e'],w['avg'])
    yield 'y',compare(w['n'],w['avg'])
    yield 'diagonal',compare(w['diag'],w['avg'])
    yield 'iqr',compare(w['iqr']/np.sqrt(2),w['avg'])
    yield 'abs',compare(.84535*w['absolute'],w['avg'])
    yield 'rms',compare(.67449*np.sqrt(w['m2']),w['avg'])
def predict58(w,z,course,along=650,center=0):
    t,u=axes57(w,course)
    ix=np.round(t/10).astype(int)+400
    use=(abs(u-center)<=along)&(ix>=0)&(ix<=800)
    density=np.bincount(ix[use],minlength=801)
    value=np.bincount(ix[use],weights=z[use],minlength=801)
    out=[]
    for r in [10,13,16,19,22,25,27]:
        def mean(t):return uniform_filter1d(t.astype('d'),size=2*r+1)
        den=mean(density)
        v=np.divide(mean(value),den,out=np.zeros(len(den)),where=den>1e-5)
        l=np.roll(v,2*r+4);h=np.roll(v,-2*r-4)
        enough=den>=max(.1,np.median(den[250:550])*.55)
        score=v-.25*(l+h)
        score[~enough]=-2.
        out.append(score)
    q=np.array(out)
    a=q[:,280:521]
    i,j=np.unravel_index(a.argmax(),a.shape)
    score=q.max(0)
    # Additional periodic estimate uses neighbouring bands at nominal spacing.
    p=score[315:485]+.42*(score[145:315]+score[485:655])
    return dict(est=(j-120)*10,width=[200,260,320,380,440,500,540][i],peak=a[i,j],
                cyc=(np.argmax(p)-85)*10,period_peak=max(p),support=use.sum()),score
def score(d):
    info=[]
    for (mode,method),sub in d.groupby(['mode','method']):
        a=sub[(sub.ix>0)&sub.record.notna()&(sub.peak>-1)]
        r=a.record.to_numpy()
        rng=np.random.default_rng(3871)
        null=r[np.argsort(rng.random((9999,len(r))),axis=1)]
        for key in ['est','cyc']:
            p=a[key].to_numpy()
            err=abs(abs(p)-r)
            ecycle=np.minimum(cycle(p-r),cycle(p+r))
            v=abs(abs(p[None,:])-null)
            q=np.minimum(cycle(p[None,:]-null),cycle(p[None,:]+null))
            info.append(dict(mode=mode,method=method,model=key,n=len(a),median=np.median(err),hit=(err<=100).sum(),
                median_null=np.median(v),hit_null=np.mean((v<=100).sum(1)),p_med=(np.sum(np.median(v,1)<=np.median(err))+1)*.0001,
                p_hit=(np.sum((v<=100).sum(1)>=(err<=100).sum())+1)*.0001,
                cycle_median=np.median(ecycle),cycle_p90=np.percentile(ecycle,90),hit_c=(ecycle<=100).sum(),
                cycle_null=np.median(q),p_c=(np.sum(np.median(q,1)<=np.median(ecycle))+1)*.0001))
    a=pd.DataFrame(info)
    a.to_csv(P58/'accuracy.csv',index=False,float_format='%.8f')
    print(a[(a.method=='median')|((a['mode']=='fixed')&(a.model=='est'))].round(3).to_string(index=False))
def main():
    rows=[]
    with rio.open(data.tif('Tow')) as f:
        for ix,r in targets57().iterrows():
            w=raw(f,r)
            for mode,course in [('recorded',r.course),('fixed',53.)]:
                for k,values in values58(w):
                    a,curve=predict58(w,values,course)
                    rows.append(dict(ix=ix,name=r.ref,mode=mode,method=k,course=course,record=r.record,h=r.h,
                         error=abs(abs(a['est'])-r.record),cyc_error=min(cycle(a['est']-r.record),cycle(a['est']+r.record)),**a))
    d=pd.DataFrame(rows)
    d.to_csv(P58/'predictions.csv',index=False,float_format='%.8f')
    score(d)
    print(d[(d['mode']=='fixed')&d.record.isna()][['name','method','est','width','peak','cyc']].round(3).to_string(index=False))
if __name__=='__main__':main()
