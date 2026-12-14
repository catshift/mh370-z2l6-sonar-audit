"""Matched release quadrature inside each published 0.5 x 1/3 degree cell."""
from search import *
@lru_cache(6)
def sites(n=21,m=15):
    a=pd.read_csv(ROOT/'published.csv')
    dx=((np.arange(n)+.5)/n-.5)/2.
    dy=((np.arange(m)+.5)/m-.5)/3.
    j,u,v=np.meshgrid(np.arange(len(a)),dx,dy,indexing='ij')
    j=j.ravel()
    x=a.lon.values[j]+u.ravel()
    y=-a.south.values[j]+v.ravel()
    s,r=geo.offset(x,y)
    return a,j,x,y,s,r
def avg(q,ix,weights):
    w=np.bincount(ix,weights)
    return np.bincount(ix,weights*q)/np.where(w==0,np.nan,w)
def runfield(field,n=21,m=15,model='low',k=0):
    name=f'{field}-{n}-{m}-{model}-{k}'
    where=LOCAL/'cells'
    where.mkdir(exist_ok=True)
    file=where/(name+'.npz')
    if file.exists():return
    t=time.perf_counter()
    a,ix,x,y,s,r=sites(n,m)
    z,h=run(x,y,field,model,k)
    packs={'status':z[:,3].astype('u1')}
    for key,b in variations(h,n==21 and model=='low' and k==0):
        packs[key]=np.packbits(b,axis=1)
    np.savez_compressed(file,**packs)
    print(name,round(time.perf_counter()-t,2),sum(packs['status']!=0),flush=True)
def main(fields):
    for f in fields:
        for model,k in [('low',0),('low',250),('stokes',0),('water',0),('high',0)]:
            runfield(f,model=model,k=k)
        if f=='sar':runfield(f,41,29)
def decode(key='sar-21-15-low-0',scheme='active'):
    field,n,m,model,k=key.split('-')
    a,ix,x,y,s,r=sites(int(n),int(m))
    with np.load(LOCAL/'cells'/(key+'.npz')) as z:
        b=np.unpackbits(z[scheme],axis=1,count=len(ix)).astype(bool)
        return a,ix,x,y,s,r,z['status'],b
def summaries():
    info=[];rows=[];byday=[]
    for file in sorted((LOCAL/'cells').glob('*.npz')):
        field,n,m,model,k=file.stem.split('-')
        a,ix,x,y,s,r=sites(int(n),int(m))
        config=dict(field=field,n=int(n),m=int(m),model=model,K=int(k))
        with np.load(file) as z:
            status=z['status']
            for scheme in z.files:
                if scheme=='status':continue
                b=np.unpackbits(z[scheme],axis=1,count=len(ix))
                hits=b.sum(0)
                for width in ([45.,99.,25.] if scheme=='active' else [45.]):
                    selected=abs(r)<=width
                    w=selected*np.cos(np.deg2rad(y))
                    f=a.copy()
                    f['total']=np.bincount(ix,selected)
                    f['met']=avg(hits>0,ix,w)
                    f['multi']=avg(hits>=2,ix,w)
                    f['days']=avg(hits,ix,w)
                    f['exits']=avg(status>0,ix,w)
                    f['before28']=avg(b[:10].any(0),ix,w)
                    f['since28']=avg(b[10:].any(0),ix,w)
                    keys=dict(**config,scheme=scheme,width=width)
                    if scheme=='active':
                        for name,value in keys.items():f[name]=value
                        rows.append(f)
                        if width==45. and model=='low' and int(k)==0 and int(n)==21:
                            c=a[['cell','south','lon']].copy()
                            for d,col in zip(DAYS,b):c['d'+str(d)]=avg(col,ix,w)
                            c['field']=field;byday.append(c)
                    for zone,mask in [('all',np.ones(len(f),bool)),('in',abs(f.radial_nm)<25.),('north',f.south.between(26.,32.5)),
                                 ('centre',f.south.between(34.,38.)),('south',f.south.between(38.,40.))]:
                        g=f[mask&(f.total>=.25*int(n)*int(m))]
                        # Unknown PODs can only reduce a box intersection for the modelled single object.
                        info.append(dict(**keys,zone=zone,cells=len(g),mean=g.met.mean(),ref=g.centre.mean(),
                            mad=(g.centre-g.met).abs().mean(),corr=g.met.corr(g.centre) if g.met.std() and g.centre.std() else np.nan,
                            excess10=((g.lo-g.met)>.1).sum(),excess30=((g.lo-g.met)>.3).sum(),
                            deficits=((g.lo-g.met).clip(lower=0)).mean(),shortfall=(g.lo-g.met).max(),
                            excess_exit10=((g.lo-g.met-g.exits)>.1).sum(),exits=g.exits.mean(),
                            early=g.before28.mean(),late=g.since28.mean()))
    u=pd.concat(rows,ignore_index=True)
    u.to_csv(ROOT/'cells.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    pd.concat(byday,ignore_index=True).to_csv(ROOT/'days.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    v=pd.DataFrame(info)
    v.to_csv(ROOT/'sensitivity.csv',index=False,float_format='%.7f')
    print(v.query("zone=='all' and scheme=='active' and width==45 and K==0 and model=='low'").round(3).to_string(index=False))
    print(len(v),len(u))
if __name__=='__main__':
    if sys.argv[1:]==['sum']:summaries()
    else:main(sys.argv[1:] or FIELDS)
