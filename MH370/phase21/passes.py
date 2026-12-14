"""Compare native map cells across control nights. All times UTC; radiance nW cm^-2 sr^-1."""
from revisit import *
from affine import Affine
import cv2
from scipy.spatial import cKDTree
import scene as s
def write(d,f,fmt='%.9g'):
    settings=dict(compression=dict(method='gzip',mtime=0)) if str(f).endswith('.gz') else {}
    d.to_csv(HERE/f,index=False,float_format=fmt,**settings)
def read(ident,folder=CACHE):
    d={}
    for k in KEYS:
        with np.load(folder/f'{ident}_{k}.npz') as z:
            a=z['a']
            assert sha256(a.tobytes()).hexdigest()==str(z['digest'])
            tr=Affine(*z['trans'])
            if d:assert tr==d['trans'] and a.shape==d['rad'].shape
            d.update({k:a,'trans':tr,'off':tuple(z['off'])})
    i,j=a.shape
    f=d['flag']
    d['x']=tr.c+(np.arange(j)+.5)*tr.a
    d['y']=tr.f+(np.arange(i)+.5)*tr.e
    d['cloud']=((f>>3)&3).astype('u1')
    d['valid']=((f>>31)==0)&(d['sample']>0)&(d['sample']<=4064)&(d['rad']>-1.5)&np.isfinite(d['rad'])
    d['dark']=(f&32)!=0
    d['clean']=d['valid']&((f&(4|(3<<14)|(3<<22)|(1<<24)))==0)&(((f>>6)&3)==2)
    d['good']=d['clean']&(d['cloud']==0)
    d['pure']=d['dark']&d['good']
    d['water']=s.shore(d['x'][None,:],d['y'][:,None])>=40.
    return d
def refs():
    a=read(s.ID)
    i,j,v=s.target(a,*orb.L0)
    return dict(raw=float(v),center=orb.L0,sample=int(a['sample'][i,j]))
def sources(folder=HERE):
    src=pd.read_csv(folder/'sources.csv').query("layer=='rad'")
    return src.merge(pd.read_csv(folder/'predicted.csv'),on='delta',validate='one_to_one')
def describe(folder=HERE):
    r=refs()
    v=[]
    for w in sources(folder).itertuples():
        d=read(w.id)
        i=np.argmin(abs(d['y']-orb.L0[1])); j=np.argmin(abs(d['x']-orb.L0[0]))
        r0=d['rad']
        keep=d['water']&d['valid']
        seed=cv2.dilate(np.where(keep,r0,-np.inf),np.ones((7,7),'u1'))
        peaks=keep&(r0==seed)&(r0>=.4)
        roi=np.s_[i-78:i+79,j-78:j+79]
        sample=r0[roi][keep[roi]]
        mid=np.median(sample) if len(sample) else np.nan
        q=dict(delta=w.delta,id=w.id,zen=w.zen,az=w.az,lag=w.lag,
            pure=d['pure'][i,j],dark=d['dark'][i,j],cloud=d['cloud'][i,j],valid=d['valid'][i,j],
            rad=r0[i,j],sample=d['sample'][i,j],cells=keep.sum(),clean_cells=d['clean'][keep].sum(),
            dark_cells=d['dark'][keep].sum(),pure_cells=d['pure'][keep].sum(),
            bg=mid,noise=np.median(abs(sample-mid))*1.4826 if len(sample) else np.nan,
            peaks=peaks.sum(),bright=(keep&(r0>=r['raw'])).sum(),clr_peak=(peaks&d['pure']).sum(),
            clr_bright=(keep&(r0>=r['raw'])&d['pure']).sum())
        v.append(q)
    a=pd.DataFrame(v)
    print(a.groupby(['dark','pure']).agg(dict(delta='size',bg='median',noise='median',peaks='sum',clr_peak='sum',bright='sum',clr_bright='sum')))
    print(a.sort_values('clr_peak',ascending=False)[['delta','pure','dark','sample','bg','noise','peaks','clr_peak','clr_bright']].head(10).round(3).to_string(index=False))
    write(a,folder/'nights.csv')
if __name__=='__main__':describe()
