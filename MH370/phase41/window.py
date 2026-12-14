"""Same floats at neighbouring timestamps; retain the original 15d selection. Also test full shared-ID fleets."""
from groups import *
LIMIT=pd.read_csv(HERE/'phr_distances.csv').distance.max()
def test():
    t,x,y=observations();q=read('drogue_status')
    curr=np.r_[0,read('rowsize').cumsum()]
    p={int(k):i for i,k in enumerate(read('id'))}
    out=[]
    for k in [3,4]:
        z=pd.read_csv(HERE/f'groups{k}.csv.gz')
        inds=np.array([[p[k_] for k_ in row] for row in z[['id'+str(w+1) for w in range(k)]].values])
        first=curr[inds]
        # valid first window with no missing 6h step through the selected time
        slot=z.slot.to_numpy()[:,None]
        start=first+slot-t[first]
        assert np.array_equal(t[start],np.broadcast_to(slot,inds.shape))
        for h in range(56,65):
            hi=start+h
            ok=(hi<curr[inds+1]).all(axis=1)
            hi=hi[ok]
            v=z[ok].copy()
            valid=((t[hi]==slot[ok]+h)&(q[hi]==1)).all(axis=1)
            hi=hi[valid];v=v[valid]
            pairs=list(combinations(range(k),2))
            r=np.array([geodesic(x[hi[:,a]]*.001,y[hi[:,a]]*.001,x[hi[:,b]]*.001,y[hi[:,b]]*.001) for a,b in pairs]).T
            if h==60:assert np.max(abs(r.max(axis=1)-v.maximum))<.0001
            close=r.min(axis=1) if k==3 else np.min([np.max(r[:,[p for p,(i,j) in enumerate(pairs) if i in triple and j in triple]],axis=1) for triple in combinations(range(k),3)],axis=0)
            w=pd.DataFrame(dict(day=h/4,N=k,ix=v.index,group=v.group,r_max=r.max(axis=1),r_near=close,
                   dep=v.deploy_match,SIO=v.lat.between(-45,-20)&v.lon.between(50,115)))
            out.append(w)
    a=pd.concat(out,ignore_index=True)
    a.to_csv(HERE/'window.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    rows=[]
    for k,w in a.groupby('N'):
        for tag,u in [('day15',w[w.day==15]),('day15.25',w[w.day==15.25]),('any14to16',w)]:
            for r0 in [.25,1,5]:
                for margin in [100,LIMIT,150]:
                    b=u[(u.r_max>=margin)&(u.r_near<=r0)]
                    rows.append(dict(N=k,period=tag,r=r0,minimum=margin,n=u.ix.nunique(),groups=u.group.nunique(),
                            events=b.ix.nunique(),with_dep=b[b.dep].ix.nunique(),
                            events_by_group=b.group.nunique(),SIO_events=b[b.SIO].ix.nunique()))
    s=pd.DataFrame(rows)
    s.to_csv(HERE/'timing.csv',index=False,float_format='%.8f')
    print(s.query('minimum>117 and minimum<118 and r<=1').round(3).to_string(index=False))
if __name__=='__main__':test()
