"""Determine whether the 18 or 19 March outline matters for matching Fig 20.
A hypothesis test by substitution only, since individual edges in Fig 20 are not dated."""
from cells import *
from outline import inverse,xy,Polygon,black
from scipy.optimize import lsq_linear
def frame():
    v=np.array([[92,487],[134,435],[186,401],[249,476],[170,536],[92,498]],float)
    b=black()
    rows=[]
    for k,(u,w) in enumerate(zip(v,np.roll(v,-1,axis=0))):
        d=w-u;l=np.linalg.norm(d);d/=l
        n=np.array([-d[1],d[0]])
        p=(b-u)@d;r=(b-u)@n
        ok=(p>=-.5)&(p<=l+.5)&(abs(r)<3.)
        assert ok.sum()>=10
        rows.append(dict(edge=k+1,x=u[0],y=u[1],length=l,support=ok.sum(),
                        median=np.median(abs(r[ok])),p95=np.quantile(abs(r[ok]),.95)))
    poly=Polygon(inverse(*v.T))
    pd.DataFrame(rows).to_csv(ROOT/'outline_south.csv',index=False,float_format='%.5f')
    print('pixel median',np.median([r['median'] for r in rows]),'areas',geo.measure(poly))
    assert poly.is_valid
    for i in (11,12):
        g=shapes()[i][0]
        w=geo.measure(poly.intersection(g))
        print(i,w,w/geo.measure(g),w/geo.measure(poly.union(g)))
    return poly
def estimate(field,poly):
    a,ix,x,y,s,r,status,b=decode(field+'-21-15-low-0')
    w=(abs(r)<=45)*np.cos(np.deg2rad(y))
    # Reconstruct positions for the candidate day(s), and verify against the precomputed masks.
    z,h=run(x,y,field,days=13.)
    for d in (11,12):
        assert np.array_equal(hit(*h[(d-1)*4+1].T,shapes()[d]),b[d-11])
    row0=b[0]
    alt1=hit(*h[41].T,(poly,poly.bounds));alt2=hit(*h[45].T,(poly,poly.bounds))
    other=b[2:].any(0)
    g=a[['cell','south','lon','centre','lo','hi']].copy()
    g['field']=field
    g['d11']=avg(row0,ix,w);g['d12']=avg(b[1],ix,w);g['other']=avg(other,ix,w)
    for name,v in [('map',row0|b[1]),('sub',row0|alt2),('line',alt2),('earlier',alt1),
                   ('both',alt1|alt2),('none',np.zeros_like(row0))]:
        g[name]=avg(v,ix,w)
    g['overlap']=avg(row0&b[1],ix,w)
    return g
def evaluation(g):
    report=[]
    for tag,f in g.groupby('field'):
        for name,mask in [('south',f.south>=36.5),('centre',f.south.between(37.,40.)),('outer',(f.south>=36.5)&~f.south.between(37.,40.))]:
            d=f[mask]
            assert d.other.max()==0
            for m in ['map','sub','line','earlier','both','d11','d12','none','separate']:
                x=d[[m]].values if m!='separate' else d[['d11','d12']].values
                # The separate fit is an additive descriptive control (not a probability model).
                y=np.where(d.lo>0,d.centre,0.)
                yhat=np.zeros(len(x))
                folds=np.floor(d.south.values).astype(int)
                for fold in np.unique(folds):
                    use=folds!=fold
                    beta=lsq_linear(x[use],y[use],bounds=(0.,1.)).x
                    yhat[~use]=x[~use]@beta
                beta=lsq_linear(x,y,bounds=(0.,1.)).x
                r=dict(field=tag,band=name,n=len(x),test=m,avg=x.sum(1).mean(),fit=beta[0],
                    fit2=beta[-1] if len(beta)>1 else np.nan,
                    rms=np.mean((y-x@beta)**2)**.5,mae_cv=abs(y-yhat).mean(),
                    rms_cv=np.mean((y-yhat)**2)**.5,mad20=abs(y-x.sum(1)*.2).mean())
                report.append(r)
    return pd.DataFrame(report)
def main(fields):
    poly=frame()
    allf=pd.concat([estimate(f,poly) for f in fields],ignore_index=True)
    allf.to_csv(ROOT/'southdays.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    v=evaluation(allf)
    v.to_csv(ROOT/'outline_tests.csv',index=False,float_format='%.7f')
    print(v.query("band=='south'").pivot(index='field',columns='test',values='rms_cv').round(4))
    print(v.query("band=='south' and test=='separate'")[['field','fit','fit2']].round(4))
if __name__=='__main__':main(sys.argv[1:] or FIELDS)
