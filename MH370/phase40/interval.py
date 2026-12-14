"""Same-scene separations and straight-crest test, keeping singleton and post-selection controls distinct."""
from shape import *
from itertools import combinations
def pairs():
    c=pd.read_csv(HERE.parent/'phase37'/'centroids.csv')
    obs=pd.read_csv(HERE.parent/'phase37'/'plates.csv')
    rows=[]
    for scene,r in obs.groupby('scene'):
        for a,b in combinations(r.itertuples(),2):
            az,_,s=G.inv(a.x,a.y,b.x,b.y)
            if s>1500:continue
            east,north=s*np.sin(np.radians(az)),s*np.cos(np.radians(az))
            dxdy=[('printed',east,north)]
            if len(v:=c[(c.a==a.figure)&(c.b==b.figure)]):
                sx,sy=scale(a.figure)
                dxdy+=[(q.method,q.dx*sx,-q.dy*sy) for q in v.itertuples()]
            for tag,e,n in dxdy:
                for k in range(4):
                    w=wave().loc[(a.figure,k)]
                    direction=w.to;lam=w.wavelength
                    sep=e*np.sin(np.deg2rad(direction))+n*np.cos(np.deg2rad(direction))
                    rows.append(dict(scene=scene,a=a.figure,b=b.figure,ga=a.rating,gb=b.rating,position=tag,e=e,n=n,
                                 distance=np.hypot(e,n),axis=np.degrees(np.arctan2(e,n))%180,
                                 k=k,to=direction,lam=lam,along_wave=sep,nearest_residual=abs((sep+.5*lam)%lam-.5*lam),
                                 nearest_period=np.rint(sep/lam)))
    t=pd.DataFrame(rows)
    t.to_csv(HERE/'pairs.csv',index=False,float_format='%.8f')
    print('pair n',t.loc[(t.position=='printed')&(t.k==0)].groupby('scene').size().to_dict())
    print(t.query('a>=61 and b<=63 and k==0 and position in ["printed","contrast","180"]').round(2).to_string(index=False))
    return t
def score(v,azimuth,length):
    m=np.radians(azimuth)
    y=np.sin(m)*v[0,0]+np.cos(m)*v[0,1]
    z=np.sin(m)*v[1,0]+np.cos(m)*v[1,1]
    # Minimum width occupied by three phases on a circle expressed in metres.
    y=np.mod(y,length);z=np.mod(z,length)
    return np.minimum(np.maximum(y,z),np.minimum(length-abs(y-z),length-np.minimum(y,z)))
def linefit(t):
    rows=[]
    for label,g in t.query("a==61 and b<=63 and k==0").groupby('position'):
        v=g.sort_values('b')[['e','n']].to_numpy()
        assert v.shape==(2,2)
        for k in range(4):
            w=wave().loc[(61,k)]
            direct=w.to;wl=w.wavelength
            theta=np.arange(1800)*.1
            residual=score(v,theta,wl)
            err=score(v,direct,wl)
            idx=residual.argmin()
            good=np.abs(diff(theta,direct))<=w.spread
            v0=theta[good]
            j=np.argmin(residual[good])
            rows.append(dict(tag=label,partition=k,to=direct,length=wl,spread=w.spread,width=err,
                    any_min=residual[idx],best_angle=theta[idx],sector_min=residual[good][j],sector_angle=v0[j],
                    orient_fraction=(residual<err).mean(),width_under5=(residual<5).mean(),width_under10=(residual<10).mean()))
    q=pd.DataFrame(rows);q.to_csv(HERE/'linefit.csv',index=False,float_format='%.8f')
    print(q.query("tag in ['printed','contrast','180']").round(3).to_string(index=False))
    # Broader wavelength grid search, excluding tiny wavelengths with arbitrary high-order aliases.
    g=t.query("a==61 and b<=63 and k==0 and position=='printed'")
    v=g.sort_values('b')[['e','n']].to_numpy()
    theta=np.arange(1800)*.1
    L=np.arange(30,121,.1)
    s=score(v,theta[:,None],L[None,:])
    i,j=np.unravel_index(s.argmin(),s.shape)
    print('wide',theta[i],L[j],s[i,j],'grid fraction <5m',np.mean(s<5))
    pd.DataFrame(dict(length=L,best=theta[s.argmin(axis=0)],min_width=s.min(axis=0),angular_fraction_under5=(s<5).mean(axis=0))).to_csv(HERE/'wavelength.csv',index=False,float_format='%.7f')
if __name__=='__main__':linefit(pairs())
