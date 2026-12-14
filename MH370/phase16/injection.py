"""Scale real snippets at the receiver, preserving complex STFT phase and background.
This does not model a source, radiated level, propagation, detectability in general or aircraft acoustics.
"""
from shifts import *
from functools import lru_cache
@lru_cache(None)
def waveform(sn,seq):
    r=records()
    row=next(r[(r.sn==sn)&(r.seq==seq)].itertuples())
    x,fs=data(row)
    return x,row
def spec(x):
    n=12000
    w=hann(n,sym=False)
    z=fft.rfft(sliding_window_view(x,n)[::3000]*w,axis=1)
    return z[:,20:80].copy()
def energy(z):return (abs(z)**2).sum(-1)
@lru_cache(None)
def background(sn,seq):
    x,r=waveform(sn,seq)
    z=spec(x)
    t,p=read(r)
    power=p[:,20:80].sum(1)*.5
    m=10**np.median(np.log10(energy(z)))
    z/=np.sqrt(m)
    assert np.allclose(energy(z),power/(10**np.median(np.log10(power))),rtol=2.e-7)
    return z
def template(b,half):
    x,r=waveform(3315,int(b.seq))
    i=int(np.rint((b.at-r.start)*6000))
    n=int(half*6000)
    w=x[i-n:i+n].copy()
    assert len(w)==n*2
    taper=np.sin(np.linspace(0,np.pi/2,6000))**2
    w[:6000]*=taper;w[-6000:]*=taper[::-1]
    z=spec(np.pad(w,126000-n))
    mid=40
    assert len(z)==2*mid+1
    z/=np.sqrt(energy(z[mid]))
    return z,mid
def timewindows(bank,pair):
    a=[]
    for j,y,x in pair:
        sn=bank.order[j];seq=bank.seq[j,y]
        a.append(background(sn,seq)[x:x+16])
    h=np.stack(a)
    s=10*np.log10(np.max(energy(h),axis=-1))
    assert np.allclose(s,bank.data[tuple(pair.T)][:,0],atol=2.e-5)
    return h
def test():
    bank=Bank();a=geometry('motion')
    raw=collect(bank,predict(a,'PV',False))
    keys=np.unique(raw[:,1:7].astype(int),axis=0)
    assert len(keys)==603
    v1,v2=[timewindows(bank,h) for h in (keys[:,:3],keys[:,3:])]
    table=pd.read_csv(ROOT/'reference.csv.gz')
    d=table.query("source=='motion' and pair=='PV' and not variable and method=='matched'")
    assert len(d)==89
    threshold=d.main.quantile(.95)
    c=pd.read_csv(ROOT/'controls.csv').query("band=='main'")
    base=np.minimum(energy(v1).max(1),energy(v2).max(1))
    assert abs(10*np.log10(base.max())-1.789)<.001
    out=[]
    for b,half in itertools.product(c.itertuples(),[20,6]):
        z,mid=template(b,half)
        for delta in [0.,5.,10.]:
            # First centre is t-3.5..t-4.0, sample 7 at most 0.5 s earlier than predicted.
            s=z[mid-7:mid+9]
            i=mid-7-int(2.*delta)
            t=z[i:i+16]
            for db in [0,3,6,9,12,15]:
                amp=10**(db/20.)
                a1=np.stack([energy(v1+sign*amp*s).max(1) for sign in [-1.,1.]])
                a2=np.stack([energy(v2+sign*amp*t).max(1) for sign in [-1.,1.]])
                score=10.*np.log10(np.minimum(a1[:,None,:],a2[None,:,:]))
                ok=score>=threshold
                out.append(dict(target=b.seconds,half=half,delay=delta,level=db,threshold=threshold,windows=len(keys),tries=ok.size,
                    above=ok.sum(),fraction=ok.mean(),low=ok.mean(2).min(),high=ok.mean(2).max(),
                    q10=np.percentile(score,10),median=np.median(score),q90=np.percentile(score,90)))
    r=pd.DataFrame(out)
    r.to_csv(ROOT/'injection.csv',index=False,float_format='%.7f',lineterminator='\n')
    print(r.query("half==20").pivot_table(index=['target','delay'],columns='level',values='fraction').round(3).to_string())
if __name__=='__main__':test()
