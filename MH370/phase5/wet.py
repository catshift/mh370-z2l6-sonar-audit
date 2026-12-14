"""Waterborne and shore-contact alternatives for Kojani (Pemba) and Îlot Bernache."""
from flaps import *
from coastal_fields import REGIONS
from nested import subset
KOJANI=(39.85,-5.08333)
ALL={'bernache':SITES['bernache'][:2],'kojani':KOJANI,'pemba':SITES['pemba'][:2]}
DAYS=[1,3,7,30,60]
DIST=[10,25,50,100]
def info(site):
    tag='kojani' if site=='pemba' else site
    x,y=ALL[site]
    lo,hi,area=REGIONS[tag]
    end=cutoff(*SITES['pemba' if tag=='kojani' else tag][3:])
    assert 60.8<end-lo<60.9
    return x,y,lo,end,area
def events(z,h,site):
    x,y,split,end,box=info(site)
    tt=np.arange(len(h))*.25+split+T0
    assert len(h)==245
    close=(np.abs(h[:,:,0]-x)<=1.05)&(np.abs(h[:,:,1]-y)<=1.0)
    j,i=np.where(close)
    d=hav(h[j,i,0],h[j,i,1],x,y)
    days=end-tt[j]
    east=h[j,i,0]>=x
    dv=hav(z[:,0],z[:,1],x,y)
    lag=end-z[:,2]
    land=(z[:,3]>0)&(lag>0)
    s={}
    for window in DAYS:
        ok=(days<=window)&(days>0)
        wet=np.full(len(z),np.inf)
        np.minimum.at(wet,i[ok],d[ok])
        for k in DIST:
            s[f'wet{k}_{window}']=wet<=k
            s[f'land{k}_{window}']=land&(dv<=k)&(lag<=window)
        for label,mask in [('east',east),('west',~east)]:
            w=ok&mask&(d<=25)
            val=np.zeros(len(z),bool);val[i[w]]=True
            s[f'{label}25_{window}']=val
        assert np.array_equal(s[f'wet25_{window}'],s[f'east25_{window}']|s[f'west25_{window}'])
        s[f'either25_{window}']=s[f'wet25_{window}']|s[f'land25_{window}']
    assert np.all(~s['wet25_1']|s['wet25_60'])
    return s
def ingest(e,model,south,n=100000,seed=5512):
    folder=CACHE/'wet'
    folder.mkdir(exist_ok=True)
    file=folder/f'{model}_{south:.2f}.json'
    if file.is_file():return json.loads(file.read_text())
    src=CACHE/'flaps'/file.name
    reference=json.loads(src.read_text())
    assert reference['n']==n and reference['seed']==seed and reference['K']==300
    z0=np.load(src.with_suffix('.npz'))['z']
    assert len(z0)==n
    totals={name:dict(site=name,south=south,model=model,n=n,seed=seed,replayed=0,regional=0) for name in ALL}
    saves={key:[] for key in REGIONS}
    for a in range(0,n,BATCH):
        # Conservative screen. The original run retains time as float32, so keep marginal cases.
        old=z0[a:a+BATCH];ok=old[:,2]>=734
        old=old[ok]
        p=start(south,BATCH,a,model,seed)[ok]
        if not len(p):continue
        z,h=e.positions(p,836.,h=.25,stride=1,first=734*4,seed=seed+391)
        early=old[:,2]<836.
        assert np.allclose(z[early,:4],old[early],rtol=0,atol=.000032)
        for name in ALL:
            x,y,split,end,(left,bottom,right,top)=info(name)
            j=(split-734)*4
            history=h[j:j+245]
            near=events(z,history,name)
            good=(history[0,:,0]>left+.5)&(history[0,:,0]<right-.5)&(history[0,:,1]>bottom+.5)&(history[0,:,1]<top-.5)
            b=totals[name]
            b['replayed']+=len(p);b['regional']+=int(good.sum())
            def count(key,mask):b[key]=b.get(key,0)+int(mask.sum())
            count('wet_start',np.isfinite(history[0,:,0]))
            for key,v in near.items():
                count(key,v);count('inside_'+key,v&good)
            if name in saves:
                d=np.column_stack([p[:,12],history[0],*[near[f'{v}25_{w}'] for v in ('wet','land') for w in (1,7,60)]])
                saves[name].append(d[good])
    for name,u in saves.items():
        x=np.concatenate(u)
        assert len(x)==totals[name]['regional']
        np.savez_compressed(file.with_name(file.stem+'_'+name+'.npz'),entries=x)
    rows=list(totals.values())
    file.write_text(json.dumps(rows))
    return rows
def main(test=False):
    e=Engine('full',jobs=6)
    rows=[];t=time.time()
    for model in REGIMES:
        for south in LATS:
            a=ingest(e,model,south)
            rows.extend(a)
            print(model,south,[(q['site'],q['wet25_1'],q['wet25_7'],q['land25_60'],q['regional']) for q in a],round(time.time()-t,2),flush=True)
            if test:return
    d=pd.DataFrame(rows)
    d.to_csv(HOME/'water.csv',index=False)
if __name__=='__main__':main('test' in sys.argv)
