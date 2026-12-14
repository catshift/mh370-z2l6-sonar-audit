"""Allocate every 0.00005-degree blank sample in full-extent GA component runs to a coarser grid."""
from pathlib import Path
import numpy as np,sys,pandas as pd
P73=Path(__file__).resolve().parent;C73=P73/'.cache';C73.mkdir(exist_ok=True)
sys.path[:0]=[str(P73.parent/p) for p in ['phase72','phase6']]
import dense
from replicate import NAMES,C72,px,image
def edges(x):
    mid=(x[1:]+x[:-1])/2
    return np.r_[2*x[0]-mid[0],mid,2*x[-1]-mid[-1]]
def mesh(ph=0,diag=False):
    x,y=dense.grid(ph)
    r,h=dense.read(ph)
    p,n=dense.label(r,diag)
    assert np.all(p[(r[:,1]==0)|(r[:,2]==len(x)-1)|(r[:,0]==0)|(r[:,0]==len(y)-1)]==0)
    area=dense.cell_area(y)/100
    return x,y,r,p,area
def aggregate(domain,bx,by):
    # bx,by are edges, x increasing and y decreasing. Results in sample counts and km².
    x,y,r,p,area=domain
    a=np.searchsorted(x,bx)
    b=np.searchsorted(-y,-by)
    assert (np.diff(a)>=0).all() and (np.diff(b)>=0).all()
    xa=np.diff(a)
    ya=np.diff(b)
    ny,nx=len(ya),len(xa)
    sizes=ya[:,None]*xa
    A=np.diff(np.r_[0,np.cumsum(area)][b])[:,None]*xa
    use=np.flatnonzero((r[:,0]>=b[0])&(r[:,0]<b[-1])&(r[:,2]>=a[0])&(r[:,1]<a[-1]))
    row,l,rr=r[use].T
    j=np.searchsorted(b,row,side='right')-1
    l=np.maximum(l,a[0]);rr=np.minimum(rr+1,a[-1])
    i=np.searchsorted(a,l,side='right')-1
    k=np.searchsorted(a,rr,side='left')-1
    assert np.all(i<=k) and np.all(k<nx)
    def sumruns(inside,w):
        # accumulate binned end pieces and a row difference array for all whole bins
        take=(p[use]!=0)==inside
        def scatter(sel,u,weight):
            return np.bincount(j[sel]*nx+u[sel],weight[sel],minlength=ny*nx).reshape(ny,nx)
        two=take&(k>i)
        core=take&(k>i+1)
        out=scatter(take,i,w*(np.minimum(rr,a[i+1])-l))+scatter(two,k,w*(rr-a[k]))
        out+=np.cumsum(scatter(core,i+1,w)-scatter(core,k,w),axis=1)*xa
        return out
    ret=dict(n=sizes,A=A)
    for name,ind in [('internal',True),('ocean',False)]:
        ret[name]=sumruns(ind,np.ones(len(row))).astype('i8')
        ret[name+'_area']=sumruns(ind,area[row])
    assert np.all(ret['internal']+ret['ocean']<=sizes)
    assert np.all(ret['internal_area']+ret['ocean_area']<=A+1.e-9)
    return ret
def tests():
    rg=np.random.default_rng(782011)
    for _ in range(15):
        n,m=rg.integers(80,400,size=2)
        data=(rg.uniform(size=(n,m))>rg.uniform(.15,.85)).astype('u1')
        data[[0,-1]]=0;data[:,[0,-1]]=0
        r,h=dense.encode(data);p,c=dense.label(r,_%2)
        a=rg.uniform(.4,2.,n)
        src=(np.arange(m),-np.arange(n),r,p,a)
        u=np.sort(rg.integers(-10,m+10,size=38));v=np.sort(rg.integers(-10,n+10,size=36))
        ret=aggregate(src,u,-v)
        perm=np.zeros_like(data,dtype='i4')
        for j,(row,l,rr) in enumerate(r):perm[row,l:rr+1]=1+(p[j]>0)
        for code,name in [(1,'ocean'),(2,'internal')]:
            for suf,w in [('',1),('_area',a[:,None])]:
                full=np.pad(np.cumsum(np.cumsum((perm==code)*w,0),1),((1,0),(1,0)))
                alt=np.diff(np.diff(full[np.ix_(np.clip(v,0,n),np.clip(u,0,m))],axis=1),axis=0)
                assert np.allclose(alt,ret[name+suf],atol=1.e-8)
    print('15 full-array controls OK',flush=True)
def audit(ph,diag):
    src=mesh(ph,diag)
    out=[];cells=[]
    for name in NAMES:
        d=dict(np.load(C72/(name+'_check.npz')))
        xb=edges(d['x']);yb=edges(d['y'])
        ret=aggregate(src,xb,yb)
        a=d['area']
        h=d['miss']&d['keep']
        assert (ret['n'][h]>0).all()
        op=ret['ocean']/np.maximum(1,ret['n'])
        it=ret['internal']/np.maximum(1,ret['n'])
        coverage=1-op-it
        weights=(d['keep']&(ret['n']>0))
        cases={'holiday':h,'appears_open':h&d['outer'],'appears_closed':h&~d['outer'],
             'colored':d['cov']&weights,'other':~d['cov']&~h&weights}
        for k,flag in cases.items():
            near=flag
            if k=='colored':
                from scipy.ndimage import distance_transform_edt
                near=flag&(distance_transform_edt(~h)<=10)
            for prefix,m in ([(k,flag),('color_near',near)] if k=='colored' else [(k,flag)]):
                w=a[m]
                out.append(dict(phase=ph,rule=4+4*diag,name=name,group=prefix,km2=w.sum(),cells=m.sum(),
                    samples=ret['n'][m].sum(),exact=ret['A'][m].sum(),open=(w*op[m]).sum(),inner=(w*it[m]).sum(),
                    image=(w*coverage[m]).sum(),open_5m=ret['ocean_area'][m].sum(),inner_5m=ret['internal_area'][m].sum(),
                    dominant=(w*(op[m]>.5)).sum(),pure=(w*(op[m]==1)).sum(),closed50=(w*(it[m]>.5)).sum()))
        if ph==0 and not diag:
            j,i=np.where(h)
            cells.append(pd.DataFrame(dict(name=name,row=j,col=i,x=d['x'][i],y=d['y'][j],a=a[h],
                  outer=d['outer'][h],alpha=d['alt'][h],N=ret['n'][h],o=ret['ocean'][h],t=ret['internal'][h],open=op[h],inner=it[h],filled=coverage[h])))
            np.savez_compressed(C73/(name+'.npz'),**ret)
    q=pd.DataFrame(out)
    print(ph,4+4*diag,q.query('group=="holiday"')[['km2','samples','exact','open','image','inner','open_5m','inner_5m']].sum().round(4).tolist(),flush=True)
    if cells:pd.concat(cells).to_csv(P73/'bins.csv.gz',index=False,float_format='%.10f',compression={'method':'gzip','mtime':0})
    return q
def overlap():
    q=pd.read_csv(P73/'bins.csv.gz')
    results=[]
    for a,b in zip(NAMES,NAMES[1:]):
        d=np.load(C72/(a+'_check.npz'));e=np.load(C72/(b+'_check.npz'))
        ax,ay=edges(d['x']),edges(d['y']);bx,by=edges(e['x']),edges(e['y'])
        r=q[(q.name==a)&(ay[q.row.clip(upper=len(ay)-2)+1]<by[0])]
        s=q[(q.name==b)&(by[q.row.clip(upper=len(by)-2)]>ay[-1])]
        km=0.
        for t in r.itertuples():
            i,j=t.col,t.row
            dx=np.maximum(0,np.minimum(ax[i+1],bx[s.col+1])-np.maximum(ax[i],bx[s.col]))
            dy=np.maximum(0,np.minimum(ay[j],by[s.row])-np.maximum(ay[j+1],by[s.row+1]))
            km+=(dx*dy).sum()*t.a/((ax[i+1]-ax[i])*(ay[j]-ay[j+1]))
        results.append(dict(north=a,south=b,km2=km))
    pd.DataFrame(results).to_csv(P73/'duplicates.csv',index=False,float_format='%.9f')
if __name__=='__main__':
    tests()
    q=pd.concat([audit(ph,diag) for ph in range(3) for diag in (False,True)])
    q.to_csv(P73/'partition.csv',index=False,float_format='%.10f')
    overlap()
