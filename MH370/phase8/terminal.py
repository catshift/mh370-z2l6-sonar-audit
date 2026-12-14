"""Paired 00:19:29.416/37.443 UTC BFO inversion, descending is positive.
Forward ground positions in metres, height km, east/north/up velocity m/s, BTO us, BFO Hz."""
from cruise_check import *
from sat import link
T1,T2=FIRST.seconds.iloc[-2:].to_numpy()
F1,F2=FIRST.bfo.iloc[-2:].to_numpy()
DURATION=T2-T1
G=9.80665
SCALE=.00508
assert abs(DURATION-8.027)<1.e-7 and (F1,F2)==(182,-2)
assert np.array_equal(FIRST.bto_7820.values[-2:],[18400,18380]) and FIRST.bto_7812p5.iloc[-1]==18410
def holland():
    given=np.array([[[3900,5100,13600,14800],[14800,15900,24100,25300]],
                    [[2900,4100,5600,6800],[13800,14900,16500,17600]]])
    out=[]
    for i,warm in enumerate([[(17,136),(17,130)],[(0,0),(0,0)]]):
        for j,(t,f,(m,w)) in enumerate(zip((T1,T2),(F1,F2),warm)):
            low=f-w-18;hi=f-m+28
            fpm=100*(np.array([260.,280.,260.,280.])-np.array([hi,hi,low,low]))/1.7
            rounded=100*np.rint(fpm/100).astype(int)
            assert np.array_equal(rounded,given[i,j]),(rounded,given[i,j])
            out.append(dict(hypothesis=i+1,time=utc(t),raw=f,lo=low,hi=hi,
                south_min=rounded[0],north_min=rounded[1],south_max=rounded[2],north_max=rounded[3]))
    pd.DataFrame(out).to_csv(ROOT/'holland.csv',index=False)
def warmup():
    rows=[]
    data=pd.read_csv(ROOT/'cruise_best.csv')
    a=data.query("test=='normal' and slow in [0,.035] and family in ['base','angle1','both1'] and fuel in [0,15]")
    for _,q in a.iterrows():
        h=build(q.tag,q.slow,q.family,q.fuel,q.test)
        p=np.array([[q[k] for k in h.limits()[0]]])
        m=np.array([MODES[q['mode']]])
        u,bt,bf,z,t,P=segment(np.array([q.south]),m,h,p,jobs=1)
        x=reverse(h.e.n,m,u[:,0],P,1,80.,9.,record=True)
        dt,df,bc=obs(h.e.n,x,P)
        for j,r in enumerate(TR):
            rows.append(dict(case=q['case'],number=j,utc=utc(r),elapsed=r-TR[1],
              observed=EF[j],expected=EF[j]+df[0,j],excess=-df[0,j],delay=-dt[0,j],
              used_frequency=j in [5,7],used_time=j!=6))
    g=pd.DataFrame(rows)
    assert len(g)==192*8
    g.to_csv(ROOT/'warmup.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    v=g.groupby('number').agg(utc=('utc','first'),offset=('elapsed','first'),bfo=('observed','first'),
                 used=('used_frequency','max'),low=('excess','min'),median=('excess','median'),high=('excess','max'),
                 delay=('delay','median')).reset_index()
    v.to_csv(ROOT/'warmup_check.csv',index=False,float_format='%.6f')
    print(v.round(2).to_string(index=False))
def bto_x(s,alt=6.096,db=0.):
    s,alt,db=np.broadcast_arrays(s,alt,db)
    x=guess(s)
    for _ in range(4):
        a=link(T1,x,-s,alt,0.,0.)[0]
        g=link(T1,x+.01,-s,alt,0.,0.)[0]
        x=x-.01*(a-18400.-db)/(g-a)
    assert np.max(abs(link(T1,x,-s,alt,0.,0.)[0]-18400.-db))<1.e-5
    return x
def uv(kt,b):
    return kt*KTS*np.sin(np.deg2rad(b)),kt*KTS*np.cos(np.deg2rad(b))
def solution(x,s,alt,kt,b,turn=0.,dk=0.,w1=0.,w2=0.,err1=0.,err2=0.,plus=1,stale=0.,bias=150.):
    """stale=0 uses per-message compensation. 1 freezes compensation at first message for stress only."""
    x,s,h,k,a,turn,dk,w1,w2,err1,err2,bias=np.broadcast_arrays(x,s,alt,kt,b,turn,dk,w1,w2,err1,err2,bias)
    assert x.ndim==1
    u,v=uv(k,a)
    un,vn=uv(k+dk,a+turn)
    lo,la,_=GEOD.fwd(x,-s,np.degrees(np.arctan2(u+un,v+vn)),DURATION*.5*np.hypot(u+un,v+vn))
    nom=nominal(plus)
    d=link(T1,x,-s,h,u,v,bias=bias,details=True,nom=nom)
    l1,c1=d[1],d[7]
    v1=(l1+w1+err1-F1)/c1
    v2=v1
    for _ in range(3):
        h2=h-(v1+v2)*(.0005*DURATION)
        e=link(T2,lo,la,h2,un,vn,bias=bias,details=True,nom=nom)
        l2,c2=e[1]+stale*(d[5]-e[5]),e[7]
        v2=(l2+w2+err2-F2)/c2
    assert np.max(abs(h2-h+(v1+v2)*(.0005*DURATION)))<1.e-5
    delta=e[0]-d[0]
    return dict(x=x,s=s,h1=h,kt=k,b=a,turn=turn,dk=dk,w1=w1,w2=w2,e1=err1,e2=err2,x2=lo,s2=-la,h2=h2,
          f1=l1,f2=l2,coef1=c1*SCALE*100.,coef2=c2*SCALE*100.,rate1=v1/SCALE,rate2=v2/SCALE,
          diff=(v2-v1)/SCALE,mean_g=(v2-v1)/(DURATION*G),fall=1000*(h-h2),bt1=d[0],bt2=e[0],dbt=delta,
          dcomp=e[5]-d[5],df_level=l2-l1,total1=np.hypot(k*KTS,v1),total2=np.hypot((k+dk)*KTS,v2),
          need1=l1+w1+err1-F1,need2=l2+w2+err2-F2)
def check(q,plus=1,stale=0.):
    nom=nominal(plus)
    d=link(T1,q['x'],-q['s'],q['h1'],*uv(q['kt'],q['b']),vz=-q['rate1']*SCALE,details=True,nom=nom)
    e=link(T2,q['x2'],-q['s2'],q['h2'],*uv(q['kt']+q['dk'],q['b']+q['turn']),vz=-q['rate2']*SCALE,details=True,nom=nom)
    assert np.max(abs(d[1]+q['w1']+q['e1']-F1))<1.e-6
    assert np.max(abs(e[1]+q['w2']+q['e2']-F2+stale*(d[5]-e[5])))<1.e-6
def samples():
    out=[]
    for lat in [22.,26.,30.,32.,33.,34.,35.,36.,37.,38.,39.,40.,41.]:
        for w1,w2 in [(0.,0.),(17.,17.),(80.,77.),(136.,130.)]:
            q=solution(np.atleast_1d(bto_x(lat)),lat,6.096,430.,180.,w1=w1,w2=w2)
            check(q)
            out.append(pd.DataFrame(q))
    a=pd.concat(out,ignore_index=True)
    a.to_csv(ROOT/'descent_examples.csv',index=False,float_format='%.7f')
    print(a[a.s==35][['x','s','w1','w2','f1','f2','coef1','rate1','rate2','mean_g','fall','dbt']].round(3))
if __name__=='__main__':holland();samples();warmup()
