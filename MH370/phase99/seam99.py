"""Predict the dominant range edge away from selected constant-code pixels."""
from pathlib import Path
import sys
P99=Path(__file__).resolve().parent
sys.path.insert(0,str(P99.parent/'phase98'))
from swath98 import *
from scipy.ndimage import uniform_filter1d
from scipy.spatial import cKDTree
def preprocess():
    s,c=lattice();z=image79()
    m=pd.read_csv(P98/'sections.csv.gz').query('model=="axis" and minlen>=100')
    u=s.reshape(-1,100).mean(axis=1)
    x=u[(u>=-10)&(u<55)]
    sep=cKDTree(m[['s']].values).query(s[:,None])[0].reshape(-1,100).min(axis=1)
    q=(u>=-10)&(u<55)
    rows=pd.DataFrame(dict(s=x,dist=sep[q],keep=sep[q]>=.50,region=np.where(x<35,'SW','NE')))
    a,b=slices(s,z,c)
    return rows,[v.reshape(-1,100,240)[q] for v in (a,b)]
def gradients(raw,k):
    x,y=raw[:,:,:-2*k],raw[:,:,2*k:]
    keep=(x!=0)&(y!=0)&(x!=243)&(y!=243)
    diff=np.where(keep,abs(x.astype('f')-y),0)
    g=uniform_filter1d(diff.sum(axis=1)/np.maximum(1,keep.sum(axis=1)),3,axis=1,mode='nearest')
    v=np.arange(k,240-k)*5+2.5
    return g,v,keep.sum(axis=1)
def peak(g,v,target,tol):
    q=np.flatnonzero(abs(v-target)<=tol)
    i=q[np.argmax(g[:,q],axis=1)]
    return g[np.arange(len(g)),i],v[i]
def run():
    a,parts=preprocess();rows=[];lines=[]
    for k in (2,3,5):
        for delta in [50,75,100]:
            u=a.copy()
            for side,h in zip(['NW','SE'],parts):
                g,v,n=gradients(h,k)
                for b in (600,1000):
                    p,w=peak(g,v,b,delta)
                    u[side+str(b)]=p
                    u[side+'pos'+str(b)]=w
                u[side]=u[side+'1000']-u[side+'600']
                if k==3 and delta==75:
                    g0=g.copy()
                    for name in ['SW','NE']:
                        mask=(a.keep&(a.region==name)).values
                        lines.append(pd.DataFrame(dict(region=name,side=side,d=v,mean=g0[mask].mean(0),median=np.median(g0[mask],axis=0),n=n[mask].min(0))))
            u['NW_right']=np.where(u.region=='SW',u.NW>0,u.NW<0)
            u['SE_right']=np.where(u.region=='SW',u.SE>0,u.SE<0)
            u['both']=u.NW_right&u.SE_right
            if k==3 and delta==75:u.to_csv(P99/'parts.csv',index=False,float_format='%.10g')
            for (region,keep),q in u.groupby(['region','keep']):
                rows.append(dict(diff=5*k,tolerance=delta,region=region,keep=keep,n=len(q),
                     both=q.both.sum(),neither=(~q.NW_right&~q.SE_right).sum(),nw=q.NW_right.sum(),se=q.SE_right.sum(),
                     mean_nw=q.NW.mean(),mean_se=q.SE.mean(),med_nw=q.NW.median(),med_se=q.SE.median(),
                     nw600=q.NW600.mean(),nw1000=q.NW1000.mean(),se600=q.SE600.mean(),se1000=q.SE1000.mean()))
    b=pd.DataFrame(rows)
    b.to_csv(P99/'tests.csv',index=False,float_format='%.10g')
    p=pd.concat(lines);p.to_csv(P99/'profile.csv',index=False,float_format='%.10g')
    print(b.query('keep')[['diff','tolerance','region','n','nw','se','both','neither','mean_nw','mean_se']].round(2).to_string(index=False))
    print(b.query('keep and diff==15 and tolerance==75').round(2).to_string(index=False))
    for (reg,side),f in p[p.d.between(350,1150)].groupby(['region','side']):
        print(reg,side,f.nlargest(4,'mean')[['d','mean']].round(2).values.tolist())
if __name__=='__main__':run()
