"""Post-hoc check for broad alignment between Phase 1 and Phase 2.
Compare high-pass, robust texture in the same metric coordinates. Exclude each contact core.
"""
from false_centers import *
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from pyproj import Geod
from study import readxy
def aligned(r,t,x,y):
    z,e,n,step=square(r,x,y,3400)
    # Low-pass filter native 5 m side scan to MBES grid. WGS84 Mercator local axes.
    a,b=MERC.transform(x,y)
    xx,yy=pyproj.Transformer.from_crs(3857,4326,always_xy=True).transform(a+e/np.cos(np.deg2rad(y)),b+n/np.cos(np.deg2rad(y)))
    ix=np.arange(len(e));px=np.interp(np.arange(0,len(e)-1+.01,.25),ix,xx)
    py=np.interp(np.arange(0,len(e)-1+.01,.25),ix,yy)
    q=readxy(t,px,py);w,m=strength(q,'Tow')
    v=blur(np.where(m,w,np.nan),2.4)[::4,::4]
    assert z.shape==v.shape
    return z,v,e,n,step
def local_texture(a,s):
    if not np.isfinite(a).any():return a
    lo,hi=np.nanpercentile(a,[1.,99.])
    a=np.clip(a,lo,hi)
    z=blur(a,.88)-blur(a,s)
    var=blur(z*z,s)
    return z/np.sqrt(var+.10*np.nanmedian(var)+1.e-5)
def one(z,v,e,n,step,radius,core=300):
    # Rigid shift, EM302 minus SSS in real metres. Target finite reference pixels only.
    size=int(np.round(radius/step));margin=int(np.floor(925/step));h=len(e)//2
    cut=slice(h-size,h+size+1);big=slice(h-size-margin,h+size+margin+1)
    d=np.hypot(e[None,:],n[:,None])
    basis=(d>core)&(d<=radius)
    ok=np.isfinite(v)&np.isfinite(z)&basis
    if ok.sum()<basis.sum()*.60:return
    delta=np.arange(-margin,margin+1)*step
    for span in [160,540]:
        a=local_texture(z,span/step);b=local_texture(v,span/step)
        bb=np.where(basis,b,np.nan)[cut,cut]
        if np.isfinite(bb).sum()<.55*basis.sum():continue
        c=corr(a[big,big],bb,.7)
        if not np.isfinite(c).any():continue
        # No accidental polarity selection. Retain both the peak and its signed value at zero.
        i,j=np.unravel_index(np.nanargmax(c),c.shape)
        da=np.hypot(delta[None,:]+455,-delta[:,None]+43)
        db=np.hypot(delta[None,:],delta[:,None])
        assert abs(c[i,j])<=1.0001
        out=dict(span_m=span,R=radius,core=core,fraction=ok.sum()/basis.sum(),
                 dp=step,peak=c[i,j],east=delta[j],north=-delta[i],offset=db[i,j],zero=c[margin,margin],
                 near100=np.max(c[db<=100],initial=-1,where=np.isfinite(c[db<=100])),
                 west100=np.max(c[da<=100],initial=-1,where=np.isfinite(c[da<=100])))
        if min(out['near100'],out['west100'])>-.99:yield out
def process_offsets(p):
    out=[]
    with ExitStack() as st:
        r=phase1(st)[1];t=opens(st,['Tow'])['Tow']
        arr=aligned(r,t,p['x'],p['y'])
        for R in [1150,2350]:
            for a in one(*arr,R):out.append(dict(**p,**a))
    return out
def run():
    controls_in=controls().query('origin!="museum"')[['name','x','y']].to_dict('records')
    groups=controls_in+generate()
    with ProcessPoolExecutor(5) as pool:
        out=[row for rows in pool.map(process_offsets,groups) for row in rows]
    s=pd.DataFrame(out)
    s['type']=np.where(s.name.str.contains('@'),'offset','GA')
    s.to_csv(HOME/'survey_offsets.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    q=s[(s.R==2350)&(s.span_m==160)].copy()
    q['closer']=q.near100>q.west100
    q['small']=q.offset<=100
    print(q.groupby('type')[['zero','peak','offset','near100','west100','closer','small']].mean().round(3).to_string())
    print(q[q['name'].str.startswith('HH0009')][['name','zero','peak','east','north','near100','west100']].round(3).to_string(index=False))
if __name__=='__main__':run()
