"""Preregistered fixed-window retrieval and remeasurement. Download only flagged-night subsets."""
import sys
from pathlib import Path
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'phase21'))
import footprint as fp
from spots import spots
from passes import *
DATA=OUT/'.cache'
DATA.mkdir(exist_ok=True)
SMALL=(93.,3.15,95.15,7.6)
BANDS=(-2,3,-5)
DATES=[x for x in range(-800,2600) if x%16 in {i%16 for i in BANDS} and x not in DELTAS and
    dt.date(2012,4,1)<=(START+dt.timedelta(days=x)).date()<=dt.date(2020,12,31)]
def grid():
    d=read(s.ID)
    p=dict(fp.points())['last_any_6']
    x0,y0,x1,y1=SMALL
    assert np.min(p[:,0]-x0)>.32 and np.min(x1-p[:,0])>.32
    assert np.min(p[:,1]-y0)>.32 and np.min(y1-p[:,1])>.32
    i,j=np.where(d['water'])
    x=d['x'][j]; y=d['y'][i]
    dd=fp.near(p,x,y)
    w=s.areas(y,d['trans'].a,d['trans'].e)
    use=dd<=22
    return dict(p=p,d=d,i=i[use],j=j[use],dd=dd[use],w=w[use])
def dereference(g,a):
    i,j,e=fp.indices(g['d'],a)
    iy=i[g['i']]; ix=j[g['j']]
    c=(iy>=0)&(iy<len(a['y']))&(ix>=0)&(ix<len(a['x']))
    return c,iy.clip(0,len(a['y'])-1),ix.clip(0,len(a['x'])-1),e
def upper(g,path):
    with np.load(path) as z:
        f=z['a']
        tr=Affine(*z['trans'])
    a=dict(trans=tr,x=tr.c+(np.arange(f.shape[1])+.5)*tr.a,y=tr.f+(np.arange(f.shape[0])+.5)*tr.e)
    c,i,j,e=dereference(g,a)
    m=f[i,j]
    upper=c&((m>>31)==0)&((m&32)!=0)&((m&(4|(3<<14)|(3<<22)|(1<<24)))==0)&(((m>>6)&3)==2)
    def area(r):
        k=g['dd']<=r
        return g['w'][k&upper].sum()/g['w'][k].sum()
    return dict(**{f'upper{r}':area(r) for r in fp.RADS[:-1]},offset=e)
def one(g,row):
    rows=[]
    try:
        a=pd.DataFrame(entries(row))
        f=a.query("layer=='flag'")
        r=next(f.itertuples(index=False))
        rows.append(remote(r,SMALL,DATA))
        check=upper(g,DATA/f'{r.id}_flag.npz')
        take=max(v for k,v in check.items() if k.startswith('upper'))>=.7999999
        if take:
            for v in a.query("layer!='flag'").itertuples(index=False):
                rows.append(remote(v,SMALL,DATA))
        return rows,dict(delta=row.delta,id=r.id,take=take,**check),None
    except Exception as e:
        print('failed',row.delta,repr(e)[:130],flush=True)
        return [],None,dict(delta=row.delta,fail=type(e).__name__,message=str(e)[:150])
def fetch():
    g=grid()
    t=times(DATES,OUT)
    known=pd.concat([pd.read_csv(HERE.parent/f'phase{i}'/'predicted.csv') for i in (21,22)])
    assert not set(t.delta)&set(known.delta)
    print(len(t),t.zen.describe().round(2).to_list(),flush=True)
    if 'list' in sys.argv:return
    with ThreadPoolExecutor(4) as pool:
        rows=[]
        for i,r in enumerate(pool.map(lambda row:one(g,row),t.itertuples()),1):
            rows.append(r)
            if i%20==0:
                print(i,'dates',sum(len(s0) for s0,_,_ in rows),'layers',flush=True)
    save(pd.DataFrame([z for q,_,_ in rows for z in q]),OUT/'sources.csv')
    save(pd.DataFrame([a for _,a,_ in rows if a]),OUT/'quality.csv')
    save(pd.DataFrame([b for _,_,b in rows if b],columns=['delta','fail','message']),OUT/'failures.csv')
def subset(a):
    t=a['trans']
    x0,y0,x1,y1=SMALL
    lo=int((x0-t.c)/t.a); hi=int((x1-t.c)/t.a)+1
    top=int((y1-t.f)/t.e); end=int((y0-t.f)/t.e)+1
    d={k:v[top:end,lo:hi] for k,v in a.items() if isinstance(v,np.ndarray) and v.ndim==2}
    return dict(**d,x=a['x'][lo:hi],y=a['y'][top:end],trans=t*Affine.translation(lo,top))
def examine(g,a,delta,event):
    c,i,j,e=dereference(g,a)
    ok=c&a['clean'][i,j]&a['dark'][i,j]&a['water'][i,j]
    q=pd.DataFrame(spots(a,delta,event.peak))
    if len(q):
        q['distance']=fp.near(g['p'],q.x.to_numpy(),q.y.to_numpy())
        q=q[q.distance<=22].copy()
        # phase21/footprint reads the reference and controls from the same %.11g export.
        for name in ['snr','excess']:
            q[name]=q[name].map(lambda v:float(format(v,'.11g')))
    out=[]
    for radius in fp.RADS[:-1]:
        mask=g['dd']<=radius
        use=mask&ok
        k=dict(delta=delta,radius=radius,area=g['w'][mask].sum(),offset=e)
        k['coverage']=g['w'][use].sum()/k['area']
        k['clear_fraction']=g['w'][use&a['good'][i,j]].sum()/k['area']
        k['hits']=int((a['rad'][i[use],j[use]]>=event.peak).sum())
        if len(q):
            r=q[(q.distance<=radius)&q.clean]
            strong=r.raw&(r.snr>=event.snr)&(r.excess>=event.excess)
            k.update(peaks=r.raw.sum(),strong=strong.sum(),clear=(strong&r.good).sum(),
                     contrast=((r.snr>=8)&(r.excess>=.4)).sum())
        else:k.update(peaks=0,strong=0,clear=0,contrast=0)
        out.append(k)
    return out,q
def run(test):
    g=grid()
    event=pd.read_csv(HERE/'spots.csv.gz').query('delta==0 and km<1').iloc[0]
    assert abs(event.peak-refs()['raw'])<1e-10
    event['peak']=refs()['raw']
    if test:
        src=sources()
        src=src[src.delta.isin([0,*BANDS])]
    else:src=sources(OUT)
    results=[];qs=[]
    for ix,r in enumerate(src.itertuples()):
        a=subset(read(r.id)) if test else read(r.id,DATA)
        vals,q=examine(g,a,r.delta,event)
        results.extend(vals)
        if len(q):qs.append(q)
        if ix%25==0:print(ix,r.delta,flush=True)
    a=pd.DataFrame(results)
    k=pd.concat(qs,ignore_index=True)
    if test:
        old=pd.read_csv(HERE/'observed.csv.gz').query("zone=='last_any_6' and quality=='dark'")
        z=a.merge(old,on=['delta','radius'],suffixes=['','_ref'])
        assert len(z)==len(a)
        for key in 'area coverage hits peaks strong contrast'.split():
            assert np.max(abs(z[key]-z[key+'_ref']))<1e-4,key
        print(z.query('radius==1')[['delta','area','coverage','hits','strong']])
        save(z[['delta','radius','area','coverage','hits','peaks','strong','contrast','strong_ref','coverage_ref']],OUT/'crop_test.csv')
    else:
        write(a,OUT/'observed.csv','%.11g')
        write(k,OUT/'spots.csv.gz','%.11g')
if __name__=='__main__':
    if 'fetch' in sys.argv or 'list' in sys.argv:fetch()
    else:run('test' in sys.argv)
