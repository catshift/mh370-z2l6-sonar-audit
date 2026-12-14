"""Independent implementation of Pinho's primary four-station Detector C, DOI 10.5281/zenodo.25166826, CC BY 4.0."""
from pathlib import Path
import sys,json
from functools import lru_cache
P94=Path(__file__).resolve().parent
C94=P94/'.cache';C94.mkdir(exist_ok=True)
sys.path[:0]=[str(P94.parent/k) for k in ('phase93','phase72')]
from wave93 import *
import archive72
from scipy.signal import hilbert,fftconvolve
from scipy.ndimage import gaussian_filter1d,maximum_filter1d
from scipy.fft import rfft,irfft,next_fast_len
WIDTH=np.array([12.,16.,20.,26.])
THRESH=2.0574429230689995
@lru_cache(None)
def coefficients(hz,a,b):return butter(4,[a,b],fs=hz,btype='bandpass',output='sos')
def bp(y,hz,a,b):return sosfiltfilt(coefficients(hz,a,b),y)
def logamp(y,hz,a,b,sm):
    analytic=hilbert(bp(y,hz,a,b))
    v=np.hypot(analytic.real,analytic.imag).reshape(-1,hz//2)
    rms=np.sqrt(np.mean(v*v,axis=1))
    return np.log10(np.maximum(1.e-20,gaussian_filter1d(rms,sm*2/2.355,mode='nearest')))
def standard(p):
    x=p-np.median(p)
    return x/max(1.e-12,np.median(np.abs(x))*1.4826)
def prep(v,hz):
    h=np.linspace(-1,1,len(v))
    y=v-np.mean(v)
    y-=h*(np.sum(y*h)/np.sum(h*h))
    n=len(v)//100
    edge=np.sin(np.arange(n)*np.pi/(2*n))**2
    y[:n]*=edge;y[-n:]*=edge[::-1]
    env=logamp(y,hz,1.,8.5 if hz==20 else 10.,6.)
    hi=logamp(y,hz,3.,8.,8.)
    lo=logamp(y,hz,.5,1.5,8.)
    return np.stack([standard(env),np.clip(standard(hi-lo),-2,4)]).astype('f')
@lru_cache(None)
def template(w):
    t=np.maximum(0.,np.arange(-16,int(5*w)+1)*.5)
    y=-np.expm1(-t/3)*np.exp(-t/w)
    return (y-y.mean())/np.linalg.norm(y-y.mean())
def bank(feature):
    # Return a bank of standardized levels, ratios and the four normalised correlations.
    x=feature[0].astype('d')
    a=np.r_[0.,np.cumsum(x)];b=np.r_[0.,np.cumsum(x*x)]
    out=np.zeros((6,len(x)),dtype='f')
    out[:2]=feature
    for i,w in enumerate(WIDTH):
        k=template(w);m=len(k)
        r=fftconvolve(x,k[::-1],mode='valid')
        sd=np.sqrt(np.maximum(1.e-12,(b[m:]-b[:-m])-(a[m:]-a[:-m])**2/m))
        out[i+2,16:16+len(r)]=np.clip(r/sd,-1.,1.)
    return maximum_filter1d(out,13,axis=-1,mode='nearest')
def actual(day):
    f=C94/(day+'.npz')
    if not f.exists():
        cols=[]
        for j,s in enumerate(ST):
            y,_=raw(day,j)
            cols.append(prep(y,s[-1]) if y is not None else np.zeros((2,16800),dtype='f'))
        np.savez(f,feat=np.stack(cols))
    z=np.load(f)['feat']
    return z,np.any(z!=0.,axis=(1,2))
def grid(x,y):
    tt,d=tau(np.asarray(x),np.asarray(y))
    width=np.abs(8+d[:,:,None]*.004-WIDTH).argmin(axis=2)+2
    return np.array(x),np.array(y),tt,width
def score(b,valid,gridset,times,shift=None):
    x,y,tt,width=gridset
    if shift is not None:tt=tt+np.array(shift)
    k=np.flatnonzero(valid)
    vals=np.empty((len(k),len(x),len(times)),dtype='f')
    hits=np.zeros(vals.shape[1:],dtype='i1')
    for row,j in enumerate(k):
        loc=np.rint((times+tt[:,j,None])*2).astype('i')
        ok=(loc>=0)&(loc<b.shape[-1])
        np.clip(loc,0,b.shape[-1]-1,out=loc)
        u=b[j,0,loc]
        v=b[j,1,loc]
        corr=b[j,width[:,j,None],loc]
        hits+=ok&(u>=2.)&(corr>=.35)
        vals[row]=np.where(ok,np.maximum(0.,corr)*(1.+.15*np.maximum(0.,v))*np.log1p(np.maximum(0.,u)),0.)
    vc=np.sort(vals,axis=0)
    winner=np.minimum(vc[-1],1.5*vc[-2])
    mat=np.where(hits>=2,(vc[-3]+vc[-2]+winner)/3,0.)
    j,h=np.unravel_index(np.argmax(mat),mat.shape)
    return dict(c=float(mat[j,h]),id=int(j),x=x[j],y=y[j],t=times[h],hits=int(hits[j,h]),
        **{ST[ix][1]:float(val) for ix,val in zip(k,vals[:,j,h])}),mat
def arc_grid(n=93,tag='timing'):
    z=pd.read_csv(P/'actual.csv.gz').query('group==@tag')
    j=np.linspace(0,len(z)-1,n)
    return grid(*[np.interp(j,np.arange(len(z)),z[k].values) for k in ('x','y')])
def reference():
    # Static numeric results only. No third-party source execution.
    a=json.loads(archive72.entry(10,'pre_unblinding_swarm.json'))['real_control_days_full90m']
    b=json.loads(archive72.entry(10,'unblinded_2014_03_08.json'))['primary_4sta_results']['c']
    r={q['date'][5:].replace('-',''):[q['c'],q['c_t0'],q['c_lat']] for q in a}
    r['0308']=[b['max_score'],b['best_t0_s'],b['best_lat']]
    assert abs(b['frozen_thresh_p1e3']-THRESH)<1.e-8
    return r
def main():
    q=reference();allrows=[]
    coords={'original':grid(*mesh()[:2]),'arc93':arc_grid(),'arc751':arc_grid(751),'GA401':arc_grid(401,'GA')}
    for day in DAYS:
        features,valid=actual(day)
        b=np.stack([bank(feat) for feat in features])
        for label,g in coords.items():
            for start,end in [(0,5400),(1178,1390)]:
                r,_=score(b,valid,g,np.arange(start,end+1,2.))
                r.update(day=day,grid=label,start=start,end=end,n=int(valid.sum()))
                if label=='original' and start==0:
                    r['published'],r['pub_t'],r['pub_y']=q[day]
                    r['diff']=r['c']-r['published']
                    print(day,valid.sum(),round(r['c'],6),round(r['diff'],8),r['t']-r['pub_t'],r['y']-r['pub_y'],flush=True)
                allrows.append(r)
    a=pd.DataFrame(allrows)
    a.to_csv(P94/'score.csv',index=False,float_format='%.12g')
    print(a.query('day=="0308"')[['grid','start','c','x','y','t','hits','COCO','DGAR','AIS','NWAO']].round(4).to_string(index=False))
    assert abs(a['diff'].dropna()).max()<2.e-5
if __name__=='__main__':main()
