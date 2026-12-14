"""Forecast 06 UTC GDP fixes and test box intersection. No aircraft position used."""
from search import *
from buoy_validation import data,tracks,hav
def domain(x,y):
    return (x>=68.)&(x<=118.4)&(y>=-49.6)&(y<=-10.4)
def nearest(x,y,p):
    if not len(x):return np.empty(0)
    # Ellipsoidal distances after extracting nearest boundary point in a local plane.
    f=CRS.from_proj4(f'+proj=aeqd +lat_0={p.centroid.y} +lon_0={p.centroid.x} +ellps=WGS84 +units=m')
    proj=Transformer.from_crs('EPSG:4326',f,always_xy=True)
    g=sh.transform(sh.segmentize(p.boundary,.025),proj.transform,interleaved=False)
    return sh.distance(g,sh.points(*proj.transform(x,y)))/1000.
def samples():
    rows=[]
    a=data()
    for track in tracks(a):
        ids,t,x,y,loss,status,end,cause=track.T
        if t[0]>52.:continue
        valid=domain(x,y)
        for d,part in shapes().items():
            i=int(np.searchsorted(t,d-.75))
            if i>=len(t) or t[i]!=d-.75 or not valid[i]:continue
            for lead in [0,1,3,7,14,21,28,35]:
                start=t[i]-lead if lead else 0.
                j=int(np.searchsorted(t,start))
                if start<0. or j>=i or t[j]!=start or not valid[j]:continue
                s=int(status[j]);l=int(status[i])
                if lead and (s!=l or (not l and t[j]<=loss[i]+1) or (l and t[i]>=loss[i]-1)):continue
                assert l<=s and t[i]-t[j]>0
                rows.append(dict(id=int(ids[0]),day=d,lead=lead,status=l,initial=s,loss=loss[i],x=x[j],y=y[j],xe=x[i],ye=y[i],
                    t=t[j],te=t[i],dt=t[i]-t[j]))
    g=pd.DataFrame(rows)
    g['observed']=False;g['edge_km']=np.nan
    for day,q in g.groupby('day'):
        part=shapes()[day]
        g.loc[q.index,'observed']=hit(q.xe.values,q.ye.values,part)
        g.loc[q.index,'edge_km']=nearest(q.xe.values,q.ye.values,part[0])
    assert g.query('lead==0 and observed').id.nunique()==6 and g.query('lead==0 and observed').shape[0]==10
    assert np.isfinite(g.edge_km).all() and g.groupby(['id','day','lead']).size().max()==1
    return g.sort_values(['lead','day','id']).reset_index(drop=True)
def predict(s,field,model,deep=None):
    e=engine(field)
    tdeep=deep or e
    # Before or after loss. Rounding a known loss to 00 UT is a retrospective convenience.
    cut=np.maximum(s.t,np.minimum(s.te,s.loss))
    dp=np.where(s.initial==0,0.,np.where(s.status==1,s.dt,cut-s.t))
    x=s.x.to_numpy().copy();y=s.y.to_numpy().copy()
    outside=np.zeros(len(x),'i')
    for env,fl,interval,start in [(tdeep,'water',dp,s.t),(e,model,s.dt-dp,s.t+dp)]:
        for n in np.unique(interval):
            if not n:continue
            i=(interval==n)&(outside==0)
            if not i.any():continue
            p=params(x[i],y[i],start[i],FLOWS[fl])
            z,_=env.positions(p,n,jobs=1)
            x[i],y[i],outside[i]=z[:,0],z[:,1],z[:,3]
    out=pd.DataFrame(dict(px=x,py=y,stop=outside))
    out['km']=GEOD.inv(x,y,s.xe.values,s.ye.values)[2]/1000.
    out['predicted']=False
    for day,group in s.groupby('day'):
        j=group.index.to_numpy()
        out.loc[j,'predicted']=hit(x[j],y[j],shapes()[day])&(outside[j]==0)
    return out
def scores(s,results):
    g=pd.concat([s,results],axis=1)
    rows=[]
    for (lead,state),q in g.groupby(['lead','status']):
        for patch in ['all','near300','near100']:
            a=q if patch=='all' else q[q.edge_km<=(300 if patch=='near300' else 100)]
            if not len(a):continue
            pred=a.predicted;obs=a.observed
            b=a.groupby('id').km.median()
            rows.append(dict(lead=lead,status=state,area=patch,n=len(a),ids=a.id.nunique(),actual=obs.sum(),detected=(obs&pred).sum(),
                 miss=(obs&~pred).sum(),extra=(pred&~obs).sum(),true_neg=(~pred&~obs).sum(),
                 mean=a.km.mean(),median=a.km.median(),idmedian=b.median(),p90=a.km.quantile(.9),stops=(a.stop>0).sum()))
    return pd.DataFrame(rows)
def main(deeper=False):
    s=samples()
    print('samples',len(s),s.groupby(['lead','status'])['observed'].agg(['size','sum']))
    print(s.query("lead==0 and observed")[['id','day','status','loss','xe','ye','edge_km']].round(2))
    tag='_depth' if deeper else ''
    if not deeper:s.to_csv(ROOT/'buoys.csv',index_label='idx',float_format='%.7f')
    rows=[];info=[]
    for f in (['sar','B15'] if deeper else FIELDS):
        deep=None
        if deeper:
            from depth import replace_flow
            deep=replace_flow(f)
        for model in (['low'] if deeper else ['water','half','low','medium','high','stokes']):
            out=predict(s,f,model,deep)
            val=scores(s,out)
            out['field']=f;out['model']=model;out['idx']=out.index
            val['field']=f;val['model']=model
            rows.append(out);info.append(val)
    report=pd.concat(info,ignore_index=True)
    g=report.query("lead==0 and area=='all' and model=='low'")
    print(g[['field','status','n','actual','detected','extra','stops','median','idmedian']].round(1).to_string(index=False))
    report.to_csv(ROOT/f'buoy_scores{tag}.csv',index=False,float_format='%.6f')
    pd.concat(rows,ignore_index=True).to_csv(ROOT/f'buoy_results{tag}.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':main('depth' in sys.argv[1:])
