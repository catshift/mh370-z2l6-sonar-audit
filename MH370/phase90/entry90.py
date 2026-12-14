"""Prior cruise states recalculated at TARGET for the refined, pre-discovery southern library."""
from prior90 import *
def site(which='Go-0005'):
    d=pd.read_csv(R/'phase82'/'index.csv')
    w=d[d.id==which].iloc[0]
    return w.x,w.y
def screen():
    d=pd.read_csv(R/'phase17'/'forward_fits.csv.gz')
    good=d.query("hold=='last' and 32.5<=south<=34.8 and score<=10")
    group=[]
    for k,p in good.groupby(r.KEYS):
        h=r.model(*k)
        s,m,u=r.unpack(p,h)
        b=estimate(p.trajectory.iloc[0],u,20.) if len(p)==1 else None
        if b is None:
            a=cr.calc(s,m,h,u,step=20.,turnstep=2.25,detail=True)
            z,x=a[:2]
            _,_,_,path,at,_=cr.segment(s,m,h,u,step=20.,more=[T0])
            j=int(np.searchsorted(at,T0))
            assert at[j]==T0
            y=path[:,j]
            slack,kg,gap,hi,lo=cr.proxy(h,x,path[:,:j+1],at[:j+1])
            b=z.copy()
            b['initial']=h.initial;b['over']=kg-h.initial;b['revised_gap']=gap
            b['revised_slack']=slack;b['revised_score']=b.fit+(slack/h.fuel)**2+(gap/.01)**2
            b['x0']=y[:,0];b['y0']=y[:,1];b['v0']=y[:,7];b['h0']=y[:,9]*1000;b['a0']=r.no.track(y)%360
        b['tid']=p.trajectory.to_numpy()
        b['parent']=p.case.to_numpy()
        group.append(b)
    d=pd.concat(group,ignore_index=True)
    assert len(d)==len(good)
    for k in ['delay_0011','hz_0011','score']:
        err=np.abs(d[k].values-good.set_index('trajectory').loc[d.tid,k].to_numpy())
        print(k,err.max())
    az,_,dist=G.inv(*[v.copy() for v in np.broadcast_arrays(d.x0,d.y0,*site())])
    d['leg']=dist*.001
    d['bend']=(az-d.a0+180)%360-180
    d['inside']=(d.revised_gap<1e-6)&(d.flag==0)&(d.delay_0011.abs()<=29)&(d.hz_0011.abs()<=7)
    d['near']=d.leg.between(30.,58.)&(d.bend.abs()<=24.)
    d=d.sort_values('tid')
    z=d[d.near]
    print('start',len(d),'near',len(z),'near and in table',z.inside.sum(),flush=True)
    print(z[z.inside].groupby('parent').agg(dict(tid='size',over=['min','max'],leg=['min','max'],revised_score='min')).round(2).to_string())
    cols='tid parent mode south lon x0 y0 h0 v0 a0 flag fit revised_score revised_gap revised_slack over leg bend inside near delay_0011 hz_0011'.split()
    d[cols].to_csv(P/'entries.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    print(z[z.inside].iloc[z[z.inside].over.abs().argsort()[:6]][cols].round(3).to_string(index=False))
if __name__=='__main__':screen()
