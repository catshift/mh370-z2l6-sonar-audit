"""Query archived phase 8 flight families without changing their observation nodes."""
from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
import pandas as pd
from pyproj import Geod
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase8'))
import rolling as roll
import cruise as cr
import north as no
import propagate as pr
G=Geod(ellps='WGS84')
CACHE=HERE/'.cache'
CACHE.mkdir(exist_ok=True)
T=3337.
X,Y=94.1292,5.3686
XA,YA=94.2124,5.3539
HREF=38000*.0003048
KEYS='fl phase family slow hold stamp'.split()
def csv(d,name,fmt='%.8f'):
    kw=dict(compression=dict(method='gzip',mtime=0)) if name.endswith('.gz') else {}
    d.to_csv(HERE/name,index=False,float_format=fmt,**kw)
def geod(x,y,u,v):
    return G.inv(*np.broadcast_arrays(x,y,u,v))[2]*.001
def model(*key):
    fl,phase,family,slow,hold,stamp=key
    if family=='base':
        assert int(stamp)==0
        return roll.make(fl,phase,family,slow,'none' if hold=='all' else '0019')
    return roll.new(*key)
def unpack(a,h):
    return (a.south.to_numpy(float), a['mode'].map(pr.MODES).to_numpy(int),a[h.limits()[0]].to_numpy(float))
def project(z,ratio=1.):
    # First-order apparent geolocation on the ellipsoid for the *reported* slant geometry.
    # A separate pass estimates the pointing direction from the instrument's sample map.
    w=z[:,9]*ratio/HREF
    return z[:,0]-w*(XA-X),z[:,1]-w*(YA-Y)
def offset(z,x=X,y=Y,ratio=1.):
    a,b=project(z,ratio)
    az,_,d=G.inv(*np.broadcast_arrays(x,y,a,b))
    return d*.001*np.sin(np.deg2rad(az)),d*.001*np.cos(np.deg2rad(az))
def query(h,M,P,x,t=T,step=80.,turnstep=9.,jobs=6,start1941=None):
    # Between 18:41:40 and 18:56:40 the pressure schedule is linear. Use the states
    # already calculated at the later endpoint of *each* subsegment during reverse.
    n=h.e.n
    c=n.c
    s=P['tm']+n.dur/2
    t=np.broadcast_to(t,s.shape)
    assert np.all((no.TRISE<=t)&(t<=(no.TCLOSE if start1941 is None else no.TS[0])))
    f=s-n.dur
    d=P.get('descent',n.rate)
    v=P['mach']+P.get('change',c.slope)
    kw=c.conditions()
    out=np.empty_like(x['tail'])
    status=np.zeros(len(out),int)
    for k,test in [('a',t>=s),('b',(t<s)&(t>=f)),('e',t<f)]:
        if not np.any(test): continue
        status[test]+=1
        q=x[k][test,0]
        t0=np.broadcast_to(x['t'+k][0],s.shape)[test]
        tq=t[test]
        later=tq>no.TCLOSE
        if later.any():
            # At or after the upper pressure breakpoint the segment starts at 19:41,
            # the end of the turn, or the beginning of the turn respectively.
            origin={'a':start1941,'b':x['tail'],'e':x['b'][:,-1]}[k]
            clock={'a':no.TS[0],'b':s,'e':f}[k]
            t0[later]=np.broadcast_to(clock,s.shape)[test][later]
            q[later]=origin[test][later]
        assert (t0>=tq-1.e-5).all()
        dd=np.broadcast_to(d,s.shape)[test]
        kw2=dict(fl2=no.height(tq,n,dd),**kw)
        fl=no.height(t0,n,dd)
        delta=step
        if k=='a':
            ll=pr.leg(tq,q[:,2],v[test],fl,M[test],**kw2)
        else:
            speed=(P['kt']-P.get('loss',0.))[test]
            angle=P['az'][test]
            if k=='b':
                tail=x['tail'][test]
                da=no.difference(angle-no.track(tail))
                u0=(s[test]-t0)/n.dur
                u1=(s[test]-tq)/n.dur
                gs=tail[:,7]/pr.KTS
                ll=pr.leg(tq,no.track(tail)+u0*da,-(gs+u0*(speed-gs)),fl,'track',
                          turn=(u1-u0)*da,speed2=-(gs+u1*(speed-gs)),**kw2)
                delta=turnstep
            else:
                ll=pr.leg(tq,angle,-speed,fl,'track',**kw2)
        out[test]=pr.run(t0,q[:,0],q[:,1],[ll],delta,jobs,False)[:,0]
    assert (status==1).all() and np.isfinite(out).all()
    return out
def data(hold):
    raw=pd.read_csv(roll.FOLDER/f'raw_{hold}.csv.gz',low_memory=False)
    src=pd.read_csv(roll.ROOT/f'roll_{hold}.csv.gz')
    assert (raw.case==src.case).all() and raw.case.is_unique
    assert (raw[KEYS+['mode','score','south','lon']]==src[KEYS+['mode','score','south','lon']]).all().all()
    b=pd.read_csv(roll.ROOT/('low_none.csv.gz' if hold=='all' else 'low_0019.csv.gz'))
    b=b[b.family=='base'].copy()
    b['stamp']=0
    b['hold']=hold
    b['case']=['base_'+hold+'_'+str(i) for i in b.index]
    return pd.concat([raw,b],ignore_index=True)
def replay(hold):
    saved=data(hold)
    parts=[];tests=[]
    for key,a in saved.groupby(KEYS,sort=False):
        h=model(*key)
        S,M,p=unpack(a,h)
        b,x,_,_,_=cr.calc(S,M,h,p,detail=True)
        scores=abs(a.score.to_numpy()-b.score.to_numpy())
        d=geod(b.xC,b.yC,a.xC,a.yC)
        dt=abs(a.delay0019.to_numpy()-b.delay0019.to_numpy())
        P=dict(zip(h.limits()[0],p.T))
        z=query(h,M,P,x)
        test=query(h,M,P,x,no.TRISE)
        # At the early end of this interval (turn and NW states included).
        f=P['tm']-h.e.n.dur/2;s=f+h.e.n.dur
        truth=np.where((no.TRISE>=s)[:,None],x['a'][:,1],
                    np.where((no.TRISE>=f)[:,None],x['b'][:,1],x['e'][:,1]))
        end=geod(test[:,0],test[:,1],truth[:,0],truth[:,1])
        tests.append(dict(zip(KEYS,key),n=len(a),max_score=scores.max(),km40=d.max(),
                          km41=end.max(),bt19=dt.max(),maxflag=max(b.flag.max(),z[:,15].max())))
        b=a.copy()
        b['x55'],b['y55'],b['km55'],b['gs55'],b['az55']=z[:,0],z[:,1],z[:,9],z[:,7]/pr.KTS,no.track(z)
        b['px'],b['py']=project(z)
        b['dx'],b['dy']=offset(z)
        b['miss']=np.hypot(b.dx,b.dy)
        b['no_shift']=geod(b.x55,b.y55,X,Y)
        b['fixed38']=geod(b.x55,b.y55,XA,YA)
        for t,name in ((T-5,'early5'),(T+5,'late5')):
            b[name]=np.hypot(*offset(query(h,M,P,x,t)))
        parts.append(b)
    tests=pd.DataFrame(tests)
    print(hold,tests.iloc[:,6:].max().to_dict(),flush=True)
    csv(tests,'check_'+hold+'.csv','%.11g')
    assert tests.max_score.max()<.005 and tests.km40.max()<.005 and tests.km41.max()<.0001
    assert tests.bt19.max()<.01 and tests.maxflag.max()==0
    joined=pd.concat(parts).sort_index()
    joined.to_csv(CACHE/f'{hold}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    cols='case south lon mode fl phase family slow stamp hold flag score boundary delay0019 x55 y55 km55 gs55 az55 px py dx dy miss no_shift fixed38 early5 late5'.split()
    csv(joined[cols],f'pre_{hold}.csv.gz')
    return joined[cols]
def summarize(a):
    rows=[]
    for (hold,fam),q in a.groupby(['hold','family']):
        for cap in (6,10,20,np.inf):
            b=q[(q.score<=cap)&(q.flag==0)]
            if b.empty: continue
            z=b.loc[b.miss.idxmin()]
            rows.append(dict(hold=hold,family=fam,cap=cap,n=len(b),case=z['case'],miss=z.miss,south=z.south,score=z.score,
                 fixed=b.fixed38.min(),nos=b.no_shift.min(),under1=(b.miss<=1).sum(),under5=(b.miss<=5).sum(),
                 under10=(b.miss<=10).sum(),under22=(b.miss<=22).sum(),winner=b.loc[b.score.idxmin()].miss,
                 below5=b[b.miss<=5].south.min(),above5=b[b.miss<=5].south.max()))
    d=pd.DataFrame(rows)
    csv(d,'summary.csv')
    print(d.round(3).to_string(index=False))
if __name__=='__main__':
    for k in sys.argv[1:] or ['all','last']:
        if k!='summary':replay(k)
    if all((HERE/f'pre_{k}.csv.gz').exists() for k in ('all','last')):
        summarize(pd.concat([pd.read_csv(HERE/f'pre_{k}.csv.gz') for k in ('all','last')],ignore_index=True))
