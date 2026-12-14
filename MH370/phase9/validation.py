"""Out-of-drifter loop. All member pairs for the dispersion term of the energy score."""
from errors import *
from scipy.spatial.distance import pdist
M=384
def check_doubles():
    a=pd.DataFrame(data()[:,:6],columns=['id','t','x','y','lost','status'])
    d=a[a.duplicated(['t','x','y'],False)]
    g=d.merge(d,on=['t','x','y'])
    q=g[g.id_x<g.id_y]
    rows=[]
    for (i,j),z in q.groupby(['id_x','id_y']):
        p=a[a.id==i].merge(a[a.id==j],on='t')
        km=hav(p.x_x,p.y_x,p.x_y,p.y_y)
        rows.append(dict(first=int(i),second=int(j),matches=len(z),shared=len(p),median=km.median(),maximum=km.max(),
            first53=len(p[p.t<=53]),same53=len(z[z.t<=53]),max53=km[p.t<=53].max() if (p.t<=53).any() else np.nan))
    v=pd.DataFrame(rows)
    v.to_csv(ROOT/'duplicate_ids.csv',index=False,float_format='%.8f')
    assert v.loc[v.matches.idxmax(),'second']==DUPLICATE
    print(v)
    old=pd.read_csv(ROOT.parent/'phase5/buoy_pred_full.csv.gz')
    rows=[]
    for (sec,status,days),b in old.groupby(['section','status','days']):
        if DUPLICATE not in b.id.values:continue
        for name in ['static','current','wind012','wind010','wind020','stokes']:
            med=b[name].median()
            alt=b.loc[b.id!=DUPLICATE,name].median()
            rows.append(dict(section=sec,status=status,days=days,n=len(b),model=name,old=med,new=alt,delta=alt-med))
    z=pd.DataFrame(rows)
    print('largest median change',z.delta.abs().max())
    z.to_csv(ROOT/'dedup_phase5.csv',index=False,float_format='%.7f')
    s=pd.read_csv(ROOT/'buoys.csv')
    m=pd.read_csv(ROOT/'buoy_results.csv.gz')
    scores2=[]
    for (field,model),p in m.groupby(['field','model']):
        p=p.set_index('idx')
        sel=s[s.id!=DUPLICATE].copy().set_index('idx')
        b=scores(sel,p.loc[sel.index])
        b['field']=field;b['model']=model
        scores2.append(b)
    v=pd.concat(scores2,ignore_index=True)
    v.to_csv(ROOT/'buoy_dedup.csv',index=False,float_format='%.7f')
def heldout(days):
    s=samples6()
    _,i,_,_=starts(days*4)
    ix=[]
    for _,g in s.iloc[i].groupby('id'):
        c=g[(g.x>=70)&(g.x<=116.4)&(g.y>=-47.6)&(g.y<=-12.4)]
        if not len(c):continue
        ix.append(c.index[0])
    p=s.iloc[ix].copy()
    end=s.iloc[np.array(ix)+4*days-1]
    assert np.array_equal(p.id.values,end.id.values)
    p['X']=end.X.values;p['Y']=end.Y.values
    return p
def distances(z,xe,ye):
    x,y=z[:,:,0],z[:,:,1]
    # Local east/north coordinates using inverse geodesics; exact to the reference, approx between members.
    angle,_,d=GEOD.inv(np.broadcast_to(xe[:,None],x.shape),np.broadcast_to(ye[:,None],y.shape),x,y)
    d=d/1000.
    u,v=d*np.sin(np.deg2rad(angle)),d*np.cos(np.deg2rad(angle))
    r=np.sqrt((u-u.mean(1,keepdims=True))**2+(v-v.mean(1,keepdims=True))**2)
    bias=np.hypot(u.mean(1),v.mean(1))
    half=np.array([pdist(np.column_stack([a,b])).mean()*.5 for a,b in zip(u,v)])
    q50,q80,q90=np.quantile(r,[.5,.8,.9],axis=1)
    return dict(error=bias,r50=q50,r80=q80,r90=q90,cover50=bias<=q50,cover80=bias<=q80,cover90=bias<=q90,
            mean_radius=r.mean(1),mean_dist=d.mean(1),energy=d.mean(1)-half,stops=(z[:,:,3]!=0).mean(1))
def validate(f,days):
    s=heldout(days)
    q=params(s.x,s.y,s.t,FLOWS['low'])
    n=len(q);nstep=days*4
    e=engine(f)
    z,_=e.positions(q,days,jobs=1)
    base=GEOD.inv(s.X.values,s.Y.values,z[:,0],z[:,1])[2]/1000.
    result=[]
    for length in LENS+[-250,-1000]:
        p=np.repeat(q,M,axis=0)
        if length>0:
            columns=[]
            for r in s.itertuples():
                rng=np.random.default_rng([SEED,days,length,int(r.id)])
                c=draw(M,nstep,length,rng,int(r.id))
                if length==212:c=c+int(r.t*4.)
                columns.append(c)
            v=np.concatenate(columns,axis=1)
            h=nstep if length==212 else length
            z,_=simulate(f,p,h,v,nstep,jobs=4)
        else:
            p[:,10]=-length;p[:,12]=np.arange(len(p))
            z,_=e.positions(p,days,seed=SEED+days,jobs=4)
        u=distances(z.reshape(n,M,-1),s.X.values,s.Y.values)
        result.append(pd.DataFrame(dict(field=f,id=s.id.values,t=s.t.values,x=s.x.values,y=s.y.values,days=days,
                          length=length,base=base,**u)))
    return pd.concat(result,ignore_index=True)
def main():
    check_doubles()
    rows=[]
    for f in FIELDS:
        for days in (1,3,7,14,21,28,35):
            rows.append(validate(f,days))
        print(f,flush=True)
    z=pd.concat(rows,ignore_index=True)
    z.to_csv(ROOT/'block_scores.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    out=z.groupby(['field','days','length']).agg(n=('id','size'),base=('base','mean'),median=('base','median'),energy=('energy','mean'),
            error=('error','median'),r50=('r50','median'),r80=('r80','median'),r90=('r90','median'),
            cover50=('cover50','mean'),cover80=('cover80','mean'),cover90=('cover90','mean'),stop=('stops','mean')).reset_index()
    out['gain']=out.base-out.energy
    out.to_csv(ROOT/'block_summary.csv',index=False,float_format='%.7f')
    print(out.query('days in [14,21,28,35]').groupby('length')[['energy','cover50','cover80','cover90','stop']].mean().round(3))
    print('component paths',len(z)*M)
if __name__=='__main__':main()
