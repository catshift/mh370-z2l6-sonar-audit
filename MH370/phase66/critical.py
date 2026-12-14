"""Bounds for Pinho's A1 from two satellite ranges. Direct ECEF chord enclosure on WGS84."""
from pathlib import Path
import sys
P66=Path(__file__).resolve().parent
sys.path.insert(0,str(P66.parent/'phase65'))
from gate import *
T1=co.T1
T2=co.T2
A=sat.ephem(T1)[0]
H=12.192
ratio=1+H/RMIN
def data():
    a=dict(np.load(P66.parent/'phase65'/'evidence.npz'))
    use=a['group']==1
    return pd.DataFrame({k:a[k][use] for k in ['i','j','x','y','a','arc']})
def coeff(x,y,s,h):
    p,_,_,_,n=sat.frame(x,y,0.)
    l=s-p
    z0=sat.dot(l,n)
    z=z0-h
    q=np.linalg.norm(np.cross(l,n),axis=-1)
    assert np.all(z>0)
    a=ratio**2+z*ratio/RMIN
    b=2*ratio*q
    c=q*q+z*z
    # Derivative of the upper bound on squared range w.r.t. altitude is >=
    # b * d'(h) - 2*z0 - ratio*d(h)^2/RMIN. We only need the envelope to
    # increase for descent floors 5k..25k fpm and distances up to 220 km.
    assert np.all(b*(430*co.KTS/(25000*FPM))-2*z0-ratio*220**2/RMIN>0)
    return a,b,c
def inverse(r,abc):
    a,b,c=abc
    gap=np.maximum(0.,r*r-c)
    return 2*gap/(b+np.sqrt(b*b+4*a*gap))
def ceiling(abc,d,s):
    assert np.max(d)<=220.
    a,b,c=abc
    r=np.sqrt(c+(a*d+b)*d)
    return (r+np.linalg.norm(s-sat.GES))*2e6/sat.C-495679
def azimuth(x,y,s):
    p,_,e,n,_=sat.frame(x,y,0.)
    return np.rad2deg(np.arctan2(sat.dot(p-s,e),sat.dot(p-s,n)))
def trycase(d,kt,drop,scatter,descent=13800.,cap=H):
    x,y=d.x.values,d.y.values
    assert 430<=kt<=550 and 5000<=descent<=25000 and 0<=drop<cap<=H
    speed=kt*co.KTS
    h=cap-drop
    a=coeff(x,y,A,cap);b=coeff(x,y,S,h)
    dt=(T2-T1)*speed/1000
    D2=speed*h/(descent*FPM)+scatter
    D1=D2+dt
    u1=ceiling(a,D1+PAD,A);u2=ceiling(b,D2+PAD,S)
    # Complementary existence check at actual cell centres. Straight motion
    # from 00:19:29 only, no claim about earlier positions or BFO in this test.
    bearing=azimuth(x,y,S)
    def ray(t,h,distance):
        lon,lat,_=G.fwd(x,y,bearing,np.full_like(x,distance*1000))
        return sat.link(t,lon,lat,h,0.,0.)[0]
    w1=ray(T1,cap,D1)
    w2=ray(T2,h,D2)
    assert (w1<=ceiling(a,D1,A)+1.e-7).all() and (w2<=ceiling(b,D2,S)+1.e-7).all()
    o=d.copy()
    o['kt']=kt;o['drop']=drop;o['extra']=scatter;o['descent']=descent;o['cap']=cap
    o['bt1_max']=u1;o['bt2_max']=u2;o['bt1_trial']=w1;o['bt2_trial']=w2
    o['us1']=np.maximum(0.,18400-u1)
    for mode in ['either','both']:
        # Minimax normalized residual. For the union the closest alternative is 18380 when predicted BTO is low.
        e1=o.us1/62
        e2=(np.maximum(0.,18395-u2)+15)/43 if mode=='both' else np.maximum(0.,18380-u2)/43
        q1=abs(w1-18400)/62
        q2=(abs(w2-18395)+15)/43 if mode=='both' else abs(abs(w2-18395)-15)/43
        o['us2_'+mode]=e2*43
        o['lower_'+mode]=np.maximum(e1,e2)
        o['trial_'+mode]=np.maximum(q1,q2)
        assert (o['lower_'+mode]<=o['trial_'+mode]+1.e-8).all()
        for scale in (1,2):
            target1=slant(18400-62*scale,A);target2=slant((18410 if mode=='both' else 18380)-43*scale,S)
            need1=inverse(target1,a)-dt
            need2=inverse(target2,b)
            dist=np.maximum(need1,need2)-PAD
            assert np.all(dist>scatter)
            name=mode+str(scale)
            o['more_km_'+name]=dist-D2
            f=h*speed/(dist-scatter)/FPM
            # If the bound is above 25k the monotonicity check is not used to exclude anything.
            o['max_fpm_'+name]=np.where(f<=25000,f,np.inf)
            o['active_'+name]=np.where(need2>=need1,2,1)
            assert np.array_equal(o['lower_'+mode]>scale+1.e-8,dist>D2)
    return o
def run():
    d=data();assert len(d)==584
    allrows=[]
    for kt in [430,500,550]:
        for drop in [0.,.3]:
            for extra in [0.,2.,5.]:
                allrows.append(trycase(d,kt,drop,extra))
    t=pd.concat(allrows,ignore_index=True)
    t.to_csv(P66/'bounds.csv.gz',float_format='%.8f',index=False,compression={'method':'gzip','mtime':0})
    groups=[]
    for (kt,drop,z),b in t.groupby(['kt','drop','extra']):
        for mode in ['both','either']:
            lo=b['lower_'+mode];tr=b['trial_'+mode]
            for scale in [1,2]:
                name=mode+str(scale)
                f=b['max_fpm_'+name]
                groups.append(dict(kt=kt,drop=drop,extra=z,mode=mode,scale=scale,
                        k_min=lo.min(),k_med=lo.median(),k_max=lo.max(),possible=(lo<=scale).sum(),
                        witness=(tr<=scale).sum(),trial_min=tr.min(),trial_med=tr.median(),trial_max=tr.max(),
                        us2_min=b['us2_'+mode].min(),us1_min=b.us1.min(),us2_max=b['us2_'+mode].max(),
                        min_extra_km=b['more_km_'+name].min(),max_fpm=f.max(),med_fpm=f.median(),min_fpm=f.min(),
                        active2=(b['active_'+name]==2).sum()))
    s=pd.DataFrame(groups)
    s.to_csv(P66/'limits.csv',index=False,float_format='%.8f')
    print(s.query('kt==500 and extra==0').round(3).to_string(index=False))
    print(s.query("kt>=500 and mode=='either' and scale==1")[['kt','drop','extra','possible','witness','min_extra_km','max_fpm']].round(2).to_string(index=False))
if __name__=='__main__':run()
