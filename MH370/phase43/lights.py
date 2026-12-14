"""Frozen observations vs same day, adjacent days, within-year offsets and point displacements."""
from day import *
def offsets30(obs):
    ang=np.arange(0,360,45)
    xx,yy,aa=np.broadcast_arrays(obs.x.values[:,None],obs.y.values[:,None],ang)
    lon,lat,_=G.fwd(xx.copy(),yy.copy(),aa.copy(),np.full(aa.shape,30000.))
    return np.stack((np.c_[obs.x,lon],np.c_[obs.y,lat]),axis=2)
def nearest(p,points):
    x,y=points[:,:,0],points[:,:,1]
    # cap at 101 km to avoid inferring exact long distances from a regionally cropped fleet
    p=p[p.x.between(90,98)&p.y.between(1,10)]
    r=np.full(x.shape,101.0)
    for w in p.itertuples():
        sel=(abs(x-w.x)<1)&(abs(y-w.y)<1)
        if not sel.any():continue
        d=km(w.x,w.y,x[sel],y[sel])
        r[sel]=np.minimum(r[sel],d)
    return r
def compare():
    obs=observations()
    obs=obs[obs.day.dt.year.between(2013,2015)].copy()
    obs['id']=obs.index
    rows=[];summary=[];control=[];tag=[]
    for yr,w in obs.groupby(obs.day.dt.year):
        pts=offsets30(w)
        assert pts[:,:,0].min()>91 and pts[:,:,0].max()<97 and pts[:,:,1].min()>2 and pts[:,:,1].max()<9
        ds=pd.date_range('2014-01-01','2014-12-31') if yr==2014 else pd.DatetimeIndex(days(yr))
        dist=np.stack([nearest(pd.read_pickle(C/(str(d.date())+'.pkl')),pts) for d in ds])
        j=ds.get_indexer(w.day)
        assert (j>=0).all()
        ok=dist[j,np.arange(len(w))]
        res=w[['id','day','x','y','good','source','excess','snr']].copy()
        res['km_cap101']=ok[:,0]
        for i,v in enumerate(range(0,360,45)):res[f'km_{v}']=ok[:,i+1]
        for shift in [-1,1]:
            ind=ds.get_indexer(w.day+pd.Timedelta(days=shift))
            res['adj'+str(shift)]=np.where(ind<0,np.nan,dist[ind,np.arange(len(w)),0])
        rows.append(res)
        for radius in RADII+[50,100]:
            u=ok<=radius
            for label,sub in [('same',u[:,0]),('shift30',u[:,1:]),('other_dates',None)]:
                if label=='other_dates':
                    off=dist[:,:,0]<=radius;off[j,np.arange(len(w))]=False
                    count=int(off.sum());denom=(len(ds)-1)*len(w)
                else:count=int(sub.sum());denom=sub.size
                summary.append(dict(year=yr,rad=radius,method=label,count=count,n=denom,rate=count/denom))
            if yr==2014:
                ne=dist[:,:,0]<=radius
                for rot in range(365):
                    flags=ne[(j+rot)%365,np.arange(len(w))]
                    control.append(dict(rad=radius,rot=rot,hits=flags.sum(),days=w.day[flags].nunique()))
    t=pd.concat(rows,ignore_index=True)
    t.to_csv(HERE/'light_match.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.8f')
    s=pd.DataFrame(summary)
    s.to_csv(HERE/'light_summary.csv',index=False,float_format='%.9f')
    c=pd.DataFrame(control)
    c.to_csv(HERE/'shifts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(s.pivot(index=['year','rad'],columns='method',values='count').to_string())
    print(t[t.km_cap101<22][['day','x','y','km_cap101','excess']].to_string(index=False)[:1000])
    print('time shift control; observed, median, inclusive fraction')
    for k,g in c.groupby('rad'):print(k,g.hits.iloc[0],g.hits.median(),(g.hits>=g.hits.iloc[0]).mean())
    print('event night',t[t.day==BASE].km_cap101.min())
if __name__=='__main__':compare()
