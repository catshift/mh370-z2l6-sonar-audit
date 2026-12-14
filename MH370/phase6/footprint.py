"""A common WGS84 lattice for approximate overlap areas. Retain native masks for checking gaps."""
from study import *
from itertools import combinations
from compare import at
from functools import lru_cache
LEFT,TOP=85.,-32.6
DX=.0005
NX,NY=22800,15200
fixedkeys=tuple(TAGS.values())
def flag(k):return 1<<fixedkeys.index(k)
def labels(bits):return '+'.join(k for k in fixedkeys if flag(k)&bits) or 'none'
def dimensions(ox=.5,oy=.5):
    return LEFT+(np.arange(NX)+ox)*DX,TOP-(np.arange(NY)+oy)*DX
def bitset(phase=0,choose=None):
    ox,oy=[(.5,.5),(.25,.75),(.75,.25)][phase]
    x,y=dimensions(ox,oy)
    z=np.zeros((NY,NX),np.uint8)
    with ExitStack() as stack:
        sources=mask_sources(stack)
        for key,r in sources.items():
            if choose is not None and key not in choose:continue
            assert (HOME/f'{key}_info.json').is_file()
            a=r.transform
            support=np.load(HOME/f'blocks_{key}.npz')['support']
            assert x[0]<r.bounds.left<x[-1] and x[-1]>r.bounds.right
            assert y[-1]<r.bounds.bottom<y[0] and y[0]>r.bounds.top
            ii=np.floor((x-a.c)/a.a).astype('i4')
            jj=np.floor((y-a.f)/a.e).astype('i4')
            begin=time.perf_counter()
            for j,i in np.argwhere(support>0):
                l,rr=np.searchsorted(ii,[i*512,min(r.width,i*512+512)])
                t,b=np.searchsorted(jj,[j*512,min(r.height,j*512+512)])
                if l<rr and t<b:
                    data=r.read(1,window=bx(r,int(j),int(i)))
                    z[t:b,l:rr]|=data[np.ix_(jj[t:b]%512,ii[l:rr]%512)]*flag(key)
            print('mask',key,round(time.perf_counter()-begin,2),flush=True)
    return x,y,z
def verify(x,y,z,choose=None):
    rng=np.random.default_rng(129)
    jj=rng.integers(len(y),size=15000)
    ii=rng.integers(len(x),size=15000)
    with ExitStack() as stack:
        for key,r in mask_sources(stack).items():
            if choose is not None and key not in choose:continue
            assert np.array_equal(at(r,x[ii],y[jj]),(z[jj,ii]&flag(key))>0)
def cell_area(y):
    mx,my=scales(y)
    return mx*my*DX**2*1.e-6
def aggregate(x,y,z,phase):
    a=cell_area(y)
    bins=1<<len(fixedkeys)
    areas=np.zeros((len(y),bins))
    for j,line in enumerate(z):areas[j]=np.bincount(line,minlength=bins)*a[j]
    total=areas.sum(axis=0)
    rows=[]
    for kind in ('exact','including'):
        for i in range(1,bins):
            mask=np.arange(bins)==i if kind=='exact' else np.arange(bins)&i==i
            rows.append(dict(phase=phase,selection=kind,instruments=labels(i),sqkm=total[mask].sum()))
    for k in (1,2,3):
        m=np.array([i.bit_count()>=k for i in range(bins)])
        rows.append(dict(phase=phase,selection='at_least',instruments=str(k),sqkm=total[m].sum()))
    return rows
def out(phase):
    x,y,z=bitset(phase)
    if phase==0:verify(x,y,z)
    res=aggregate(x,y,z,phase)
    if phase==0:np.savez_compressed(CACHE/'lattice.npz',x=x,y=y,z=z)
    print(pd.DataFrame(res).query('sqkm>.05').round(3).to_string(index=False),flush=True)
    return res
def load():
    with np.load(CACHE/'lattice.npz') as a:return a['x'],a['y'],a['z']
def main():
    assert all((HOME/f'{key}_info.json').exists() for key in fixedkeys)
    a=pd.DataFrame([rec for phase in range(3) for rec in out(phase)])
    a.to_csv(HOME/'footprint.csv',index=False,float_format='%.6f')
    m=a.query('selection=="including"')
    for key in fixedkeys:
        ref=json.loads((HOME/f'{key}_info.json').read_text())['area_km2']
        assert abs(m[m.instruments==key].sqkm-ref).max()<.002*ref
if __name__=='__main__':main()
