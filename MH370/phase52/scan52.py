"""Primary one-kilometre disk ranking by topographic obstruction AND single-layer darkness."""
from field52 import *
from quantify import measures,groups
from scipy.signal import fftconvolve
def area(m):
    # 317 cell centres within one kilometre. Physical units corrected by latitude.
    axis=np.arange(-10,11)
    kernel=(axis[:,None]**2+axis**2<=100).astype('d')
    return np.rint(fftconvolve(m.astype('d'),kernel,mode='same')).astype(np.int32)
def test():
    a=np.zeros((150,100),int);a[22,51]=34
    i,j=np.ogrid[:150,:100]
    assert np.array_equal(area(a),34*((i-22)**2+(j-51)**2<=100))
    assert area(np.ones_like(a))[20,20]==317
def modelset(k):
    if k=='gmrt':return get52()
    if k=='ga':return load()
    if k=='north20':return get52((0,20))
    if k=='blur':return get52(smooth=3)
    raise ValueError(k)
def footprint(rays):
    ok=np.isfinite(rays).all(0)
    hit=rays>100.
    return dict(ok=ok,both=ok&hit[16]&hit[17],either=ok&(hit[16]|hit[17]),cross=ok&hit[18]&hit[19],
         twoaxes=ok&hit[16]&hit[17]&hit[18]&hit[19],
         nopp=ok*np.sum(hit[:8]&hit[8:16],axis=0),n=ok*hit[:16].sum(0))
def scan(k):
    z=grid()
    xx,yy=z['x'],z['y']
    test()
    shots=modelset(k)
    m=footprint(shots[1])
    valid=area(z['valid'])
    rays_n=area(m['ok'])
    complete=(valid>=.95*317*400)&(rays_n>=.8*317)
    masks={'inside':z['box']&complete,'outside':~z['box']&complete,'all':complete}
    scale=correction(yy)[:,None]*.01/400
    single=z['dark']-z['multi_dark']
    def count(d):return (area(d)*scale).astype('f')
    q=dict(dark=count(z['dark']),single=count(single),multi=count(z['multi']),available=count(z['valid']),
           rays=rays_n/317,two_sides=count(m['both']*single),
           either_side=count(m['either']*single),all_low=count(m['both']*z['dark']),
           heading30=count(m['cross']*single),both_headings=count(m['twoaxes']*single),
           opposed=count(m['nopp']*single)/8.,direct=count(m['n']*single)/16.,
           multi_low=count(m['both']*z['multi_dark']),any_bed=count(m['both']*z['valid']))
    bins=[]
    for region,flag in masks.items():
        for method,s in q.items():
            if method not in ['two_sides','all_low','heading30','both_headings','opposed','direct']:continue
            v=s[flag]
            bins.append(dict(model=k,region=region,metric=method,n=len(v),n01=(v>=.1).sum(),n02=(v>=.2).sum(),n05=(v>=.5).sum(),
                             q90=np.quantile(v,.9),q99=np.quantile(v,.99),q999=np.quantile(v,.999),peak=v.max()))
    rows=[];baseline=[]
    def show(i,j,s):
        return dict(model=k,x=xx[j],y=yy[i],i=i,j=j,box=z['box'][i,j],usable=complete[i,j],area=scale[i,0]*317*400,
               low_shown=z['plotted'][i,j],**{key:v[i,j] for key,v in q.items()},
               **{r+'_percent':100*float(np.sum((s>=s[i,j])&f))/f.sum() for r,f in masks.items()})
    for tag,x,y in selected():
        if tag.startswith(('S','L')):continue
        j=abs(xx-x).argmin();i=abs(yy-y).argmin()
        baseline.append(dict(tag=tag,**show(i,j,q['two_sides'])))
    for group,flag in list(masks.items())[:2]:
        for metric in ('two_sides','all_low','heading30','both_headings','opposed','direct'):
            s=q[metric]
            p=np.where(flag,s,-np.inf)
            for nth in range(1,11):
                i,j=np.unravel_index(np.argmax(p),p.shape)
                row=show(i,j,s)
                rows.append(dict(region=group,metric=metric,rank=nth,**row))
                a,b=np.ogrid[max(0,i-50):i+51,max(0,j-50):j+51]
                sub=p[max(0,i-50):i+51,max(0,j-50):j+51]
                sub[(a[:sub.shape[0]]-i)**2+(b[:,:sub.shape[1]]-j)**2<50**2]=-np.inf
    np.savez_compressed(CACHE52/('heat_'+k+'.npz'),complete=complete,two=q['two_sides'],avg=q['opposed'],two_axes=q['both_headings'])
    return bins,baseline,rows
def run():
    output=[[],[],[]]
    for k in ('gmrt','ga'):
        for a,b in zip(output,scan(k)):a.extend(b)
        print(k,'done',flush=True)
    a,b,c=[pd.DataFrame(lst) for lst in output]
    for v,name in zip([a,b,c],['distribution','controls','ranking']):v.to_csv(S52/(name+'.csv'),index=False,float_format='%.9f')
    cols=['model','x','y','rays','dark','single','two_sides','all_low','heading30','both_headings','opposed','outside_percent']
    print(c[(c.metric=='two_sides')&(c['rank']<=4)][['region','rank']+cols].round(4).to_string(index=False))
    print(b[b.tag.isin(['D01','D03','D10','T2','T1','T3','T4'])][['tag','usable']+cols].round(4).to_string(index=False))
if __name__=='__main__':run()
