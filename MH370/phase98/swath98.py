"""Measure flat runs across the line, not assuming the positions of either edge."""
from pathlib import Path
import sys
P98=Path(__file__).resolve().parent
sys.path.insert(0,str(P98.parent/'phase79'))
from strip79 import *
def centre(s,model='axis'):
    if model=='axis':return 4.919210+.003938*s
    p=pd.read_csv(ROOT/'phase85'/'plan.csv')
    return np.interp(s,p.s,p.c)
def slices(s,z,c,model='axis',offset=0.):
    mid=centre(s,model)+offset
    u=mid[:,None]+np.arange(-1197.5,1200.,5.)*.001
    iy=np.rint((u-c[0])/.005).astype(int)
    assert iy.min()>=0 and iy.max()<len(c)
    a=z[iy,np.arange(len(s))[:,None]]
    return a[:,:240][:,::-1],a[:,240:]
def longest(a,k):
    # All runs in each cross section, cropped to 0–1,200 m.
    j=np.diff(np.pad((a==k).astype('i1'),((0,0),(1,1))),axis=1)
    u,v=np.where(j==1);w,x=np.where(j==-1)
    assert np.array_equal(u,w)
    order=np.argsort(-(x-v),kind='stable')
    _,take=np.unique(u[order],return_index=True)
    pick=order[take]
    d=np.zeros((len(a),2),dtype=int)
    d[u[pick]]=np.array([v[pick],x[pick]]).T*5
    return d.T
def measure(s,a,b,k):
    u,v=longest(a,k);w,x=longest(b,k)
    d=pd.DataFrame(dict(s=s,code=k,lo1=u,hi1=v,lo2=w,hi2=x,inside=.5*(u+w),outside=.5*(v+x),
                       minlen=np.minimum(v-u,x-w),difference=np.abs(v-x),ilo_diff=np.abs(u-w)))
    d['edge_err']=np.minimum(abs(d.outside-600),abs(d.outside-1000))
    d['edge']=np.where(d.outside<800,600,1000)
    d['pair_ok']=(abs(d.hi1-d.edge)<=50)&(abs(d.hi2-d.edge)<=50)
    return d
def summary(q):
    n=len(q)
    if n==0:return dict(n=0)
    return dict(n=n,length_m=n*5,near=int((q.edge_err<=50).sum()),both=int(q.pair_ok.sum()),med_error=q.edge_err.median(),
          p95_error=q.edge_err.quantile(.95),med_diff=q.difference.median(),med_inner=q.inside.median(),med_outer=q.outside.median(),
          outer600=(q.edge==600).sum(),outer1000=(q.edge==1000).sum(),end=(q.outside>=1199.).sum())
def events(v):
    h=v.copy()
    h['part']=np.cumsum(np.r_[1,np.diff(h.s)>.01001])
    rows=[]
    for i,b in h.groupby('part'):
        d=summary(b)
        rows.append(dict(code=b.code.iloc[0],part=i,start=b.s.min()-.0025,stop=b.s.max()+.0025,**d))
    return rows
def run():
    s,c=lattice();z=image79();rows=[];details=[];series=[]
    for off in [0.,-.05,.05,-.10,.10,-.20,.20,-.40,.40,-.8,.8,-1.6,1.6,-3.2,3.2]:
        for model in (['axis','plan'] if not off else ['axis']):
            a,b=slices(s,z,c,model,off)
            for k in [243,0]:
                f=measure(s,a,b,k)
                if not off:
                    details.append(f[f.minlen>=50].assign(model=model))
                    if model=='axis':series.extend(events(f[f.minlen>=100]))
                for tag,group in [('all',f),('local',f[f.s.between(-10,48)]),('other',f[~f.s.between(-10,48)])]:
                    for width in [100,150]:
                        q=group[group.minlen>=width]
                        rows.append(dict(offset=off,model=model,code=k,zone=tag,minlen=width,**summary(q)))
    totals=pd.DataFrame(rows)
    totals.to_csv(P98/'summary.csv',index=False,float_format='%.10g')
    v=pd.concat(details)
    v.to_csv(P98/'sections.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    e=pd.DataFrame(series)
    e.to_csv(P98/'episodes.csv',index=False,float_format='%.10g')
    print(totals.query('zone=="all" and offset==0').round(2).to_string(index=False))
    print(e.query('length_m>=35')[['code','start','stop','length_m','med_inner','med_outer','p95_error','med_diff']].round(3).to_string(index=False))
    print(totals.query('zone=="local" and minlen==100 and model=="axis" and code==243')[['offset','n','near','both','med_diff']].round(2).to_string(index=False))
if __name__=='__main__':run()
