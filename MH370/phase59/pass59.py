"""Straight rays from actual 5 m samples to nearest feet on a hypothesized tow line and its neighbour."""
from pathlib import Path
import sys
P59=Path(__file__).resolve().parent
sys.path.insert(0,str(P59.parent/'phase58'))
from noise import *
C59=P59/'.cache';C59.mkdir(exist_ok=True)
@lru_cache()
def pts():
    # Fix all samples passing the Q01 test. Distinguish the two large contiguous subsets.
    b=pd.read_csv(P55/'fine.csv').query("tag=='Q01'").iloc[0]
    d=package('Q01',b.x,b.y)
    m=mask(d)&d['disk']
    p,n=label(m)
    j,i=np.where(m)
    e,n=data.scales(b.y)
    x=b.x+((i+.5)*5-1500)/e
    y=b.y-((j+.5)*5-1500)/n
    q=targets57().iloc[31]
    az,_,dist=G.inv(np.full_like(x,q.x),np.full_like(y,q.y),x,y)
    across=np.sin(np.deg2rad(az-53))*dist
    along=np.cos(np.deg2rad(az-53))*dist
    t=pd.DataFrame(dict(x=x,y=y,along=along,across=across,id=p[j,i],echo=d['any_echo'][m],i=i,j=j))
    assert len(t)==4208 and (t.id==86).sum()==2246 and (t.id==62).sum()==1702
    return t
def fit():
    a=pd.read_csv(P58/'stability.csv')
    v=a.query("ix==31 and subset=='outside'").iloc[0]
    return v.phase,v.axis
def terrain59(heading):
    # Pair of full profiles. Side 0 in the positive cross-track direction.
    key=C59/f'heights_{heading:.5f}.npz'
    if key.exists():return dict(np.load(key))
    t=pts()
    dist=np.arange(201)*5
    v=np.broadcast_arrays(t.x.to_numpy()[None,:,None],t.y.to_numpy()[None,:,None],
                          heading+np.array([90.,-90.])[:,None,None],dist[None,None,:])
    xx,yy,_=G.fwd(*[z.ravel() for z in v])
    z={}
    for name in ['ga','gmrt']:
        h=values(name,xx,yy).reshape(v[0].shape).astype('f')
        z[name]=h
    np.savez_compressed(key,**z)
    return z
def horizon(h,object_m):
    # Critical height at every endpoint. For intervals of length 0 or 1 step there are no intervening samples.
    dh=h-h[:,:,:1]-object_m
    path=np.arange(h.shape[-1],dtype='f')
    angle=(dh[:,:,1:]/path[None,None,1:])
    required=np.full_like(h,-1.e8)
    required[:,:,2:]=np.maximum.accumulate(angle[:,:,:-1],axis=2)*path[None,None,2:]-dh[:,:,2:]
    required[~np.isfinite(dh)]=np.nan
    return dh,required
def sight(u,sensors,alt,slant=False):
    # Nearest and next closest parallel line, maximum 1000 m ground range.
    loc=np.stack([u,np.where(u>=0,u-1700,u+1700)])
    dist=np.abs(loc)
    poss=dist<=1000
    j=np.minimum(200,np.round(dist/5).astype(int))
    idx=(np.where(loc<0,1,0),np.arange(len(u))[None,:],j)
    dz=np.stack([v[0][idx] for v in sensors])+alt
    required=np.stack([v[1][idx] for v in sensors])
    blocked=required>alt
    known=np.isfinite(required)
    within=np.hypot(dist[None,:,:],dz)<=1000
    accepted=poss[None,:,:]&(within if slant else True)
    clear=known&accepted&~blocked
    hidden=blocked&known&accepted
    yes=clear.all(0).any(0)
    no=((~poss)|hidden.all(0)).all(0)
    outside=slant&((~poss)|((~within)&known).all(0)).all(0)
    unresolved=~(yes|no|outside)
    missing=unresolved&((~known)&poss[None,:,:]).any((0,1))
    assert np.all(np.sum([yes,no,outside,unresolved],axis=0)==1)
    d=dict(clear=yes,hidden=no,unknown=missing,disagree=unresolved&~missing,exceeds=outside,
        near150=yes&(dist[0]<=150),near200=yes&(dist[0]<=200),near250=yes&(dist[0]<=250),
        near350=yes&(dist[0]<=350),overlap=poss[1],shallow=dz[0,0]>alt,under=dz[0,0]<0,
        range0=dist[0],s0=np.hypot(dist[0],dz[0,0]),dh0=dz[0,0],req0=required[0,0],req1=required[1,0])
    return d
def run():
    t=pts()
    b,theta=fit()
    parts={'Q01':np.ones(len(t),bool),'SW':(t.id==86).to_numpy(),'NE':(t.id==62).to_numpy()}
    out=[];start=time.time()
    for heading in [theta,theta-3,theta+3]:
        s=terrain59(heading)
        d=np.deg2rad(heading-53)
        cross=(t.across.to_numpy()-b)*np.cos(d)-t.along.to_numpy()*np.sin(d)
        for obj in Z:
            sensors=[horizon(s[k],obj) for k in ['ga','gmrt']]
            if heading!=theta and obj!=2:continue
            for alt in H:
                if heading!=theta and alt!=125:continue
                changes=range(-850,850,25) if obj==2 or alt==125 else (0,)
                for slant in ([False,True] if alt==125 and obj==2 else [False]):
                    for dx in changes:
                        u=(dx-cross+850)%1700-850
                        r=sight(u,sensors,alt,slant)
                        flag=dx==0 and heading==theta and alt==125 and obj==2 and not slant
                        if flag:
                            for name,q in r.items():t[name]=q
                            t['signed']=u
                            t.to_csv(P59/'fixed.csv.gz',float_format='%.8f',index=False,compression={'method':'gzip','mtime':0})
                        for group,m in parts.items():
                            row=dict(group=group,heading=heading,shift=dx,obj=obj,h=alt,slant=slant,n=m.sum())
                            for name,val in r.items():
                                if val.dtype==bool:row[name]=np.sum(val[m])
                            row['dist']=np.median(abs(u[m]))
                            out.append(row)
        print('axis',heading,round(time.time()-start,1),flush=True)
    a=pd.DataFrame(out)
    a.to_csv(P59/'phase.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    b=a[(a.heading==theta)&(a.h==125)&(a.obj==2)&~a.slant]
    print(b[(b['shift']==0)|((b.group=='Q01')&b['shift'].isin([-600,-500,-400,-200,-100,100,200,400,600,800]))][['group','shift','n','dist','clear','hidden','unknown','disagree','near200','overlap']].round(2).to_string(index=False))
    print(t[['range0','s0','dh0','req0','req1']].quantile([0,.1,.5,.9,1]).round(1).to_string())
if __name__=='__main__':run()
