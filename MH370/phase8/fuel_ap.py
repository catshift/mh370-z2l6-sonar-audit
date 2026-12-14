"""Compare generic OpenAP to airframe-specific range data before using any fuel estimate."""
from boeing import *
import sys,warnings
from functools import lru_cache
sys.path.insert(0,str(CACHE/'pkg'))
from importlib.metadata import version
@lru_cache(None)
def engine(eng='Trent 892',wave=False):
    # Terminal timing checks do not evaluate the optional OpenAP comparison.
    from openap import FuelFlow
    assert version('openap')=='2.6.2'
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore','Warning: Wave drag is experimental')
        f=FuelFlow('B772',eng,force_engine=eng=='Trent 892',wave_drag=wave)
    assert f.aircraft['engine']['number']==2 and f.engine['name']==eng
    return f
def ff(f,mass,tas,fl,vs=0.,acc=0.,dT=0.):
    z=np.broadcast_arrays(mass,tas,fl,vs,acc,dT)
    m,t,h,v,a,d=[q.ravel() for q in z]
    return np.array(f.enroute(m,t,h*100.,v,a,d)).reshape(z[0].shape)
def endurance(f,fl,tas,samples=32):
    x,w=np.polynomial.legendre.leggauss(samples)
    m=ZFW+F0*(1.+x)*.5
    g=ff(f,m,np.asarray(tas)[...,None],np.asarray(fl)[...,None])
    return F0*.5*(1/g@w)/3600.
def feature(tag,fl,m):
    q,r=np.broadcast_arrays((np.asarray(fl)-350.)/100.,(np.asarray(m)-.8)*10.)
    base=np.ones_like(q)
    return np.stack(dict(global_mean=[base],level=[base,q],linear=[base,q,r],
                  mach2=[base,q,r,r*r],quadratic=[base,q,r,q*q,q*r,r*r])[tag],axis=-1)
def pad(key,data):
    X=feature(key,data.fl.values,data.via_tas.values)
    return np.linalg.lstsq(X,np.log(data.factor.values),rcond=None)[0]
MODELS=('global_mean','level','linear','mach2','quadratic')
def calibrate():
    q=pd.read_csv(ROOT/'table4.csv')
    q=q[q.fl>=250].copy().reset_index(drop=True)
    samples=[];models=[];checks=[]
    for eng,wave in [('Trent 892',False),('Trent 892',True),('Trent 895',False),('PW4090',False)]:
        f=engine(eng,wave)
        u=q.copy()
        u['engine']=eng;u['wave']=wave
        u['raw']=endurance(f,u.fl,u.tas)
        assert np.max(abs(u.raw-endurance(f,u.fl,u.tas,64)))<1.e-5
        u['factor']=u.raw/u.hours
        u['raw_kg_h']=F0/u.raw
        u['raw_delta']=60*(u.raw-u.hours)
        samples.append(u)
        def score(label,x):
            v=np.abs(x)
            checks.append(dict(engine=eng,wave=wave,method=label,n=len(v),mean=np.mean(x),mae=v.mean(),
                           rms=np.sqrt(np.mean(x*x)),worst=v.max(),p50=np.median(v)))
        score('raw',u.raw_delta)
        for key in MODELS:
            params=pad(key,u)
            models.append(dict(engine=eng,wave=wave,method=key,**{'p'+str(i):x for i,x in enumerate(params)}))
            X=feature(key,u.fl.values,u.via_tas.values)
            for test in ['full','one','height']:
                out=[]
                for j,row in u.iterrows():
                    sub= u[u.index!=j] if test=='one' else u[u.fl!=row.fl] if test=='height' else u
                    factor=np.exp(X[j]@pad(key,sub))
                    out.append((row.raw/factor-row.hours)*60.)
                col=key+'_'+test
                u[col]=out
                score(col,np.array(out))
    b=pd.DataFrame(checks)
    b.to_csv(ROOT/'fuel_cv.csv',index=False,float_format='%.7f')
    pd.DataFrame(models).to_csv(ROOT/'fuel_coeff.csv',index=False,float_format='%.10f')
    pd.concat(samples,ignore_index=True).to_csv(ROOT/'fuel_openap.csv',index=False,float_format='%.7f')
    print(b.iloc[:16][['method','mae','rms','worst']].round(2).to_string(index=False))
    return b
@lru_cache(None)
def coeff(eng='Trent 892',wave=False,key='global_mean'):
    a=pd.read_csv(ROOT/'fuel_coeff.csv')
    row=a[(a.engine==eng)&(a.wave==wave)&(a.method==key)].iloc[0]
    return row[[c for c in row.index if c.startswith('p')]].dropna().to_numpy(float)
def factor(fl,m,eng='Trent 892',wave=False,key='global_mean'):
    if key=='raw':return 1.
    return np.exp(feature(key,fl,m)@coeff(eng,wave,key))
def cross():
    # Additional controls, not used to determine the above regression coefficients.
    # Table C-3: a few samples from another team's calculation. NOT actual fuel sensor readings.
    ref=[(202.965,.8397,3099),(201.049,.8399,3069),(194.966,.8407,2989),
         (189.569,.8410,2922),(183.192,.8401,2831),(178.701,.8383,2766),(174.848,.8356,2712)]
    cases=[('UGIB_C3',390,w*1000,m,2*rate) for w,m,rate in ref]
    # At ISA: new engine normalization from UGIB p.105, and unadjusted mass change from 17:01:43.
    early=pd.read_csv(ROOT/'acars_input.csv').tail(2)
    wt=early.GWT.mean()*LB
    cases.extend([('UGIB_105',350,wt,.82,6628.),('GWT_1707',350,wt,.82,-early.GWT.diff().iloc[-1]*LB*12),
                ('FUEL_1707',350,wt,.82,-early.fuel.diff().iloc[-1]*12)])
    a=pd.read_csv(ROOT/'table3.csv')
    begin=96563*LB
    for k,s in a.iterrows():
        if k in [0,2,3,4]:cases.append(('Boeing3_'+str(k+1),s.fl,ZFW+.5*(s.kg+begin),s.via_tas,s.rate_kg_h))
        begin=s.kg
    rows=[]
    for name,h,w,m,f in cases:
        k=m*isa(h)
        val=ff(engine(),w,k,h)*3600.
        base=dict(test=name,fl=h,mass=w,mach=m,tas_isa=k,ref=f,raw=float(val))
        for key in MODELS:
            y=val*factor(h,m,key=key)
            base[key]=float(y)
            base[key+'_pct']=float(100*(y/f-1.))
        rows.append(base)
    u=pd.DataFrame(rows)
    u.to_csv(ROOT/'fuel_controls.csv',index=False,float_format='%.7f')
    print(u[['test','mass','ref','raw','global_mean','level','linear','quadratic']].round(1).to_string(index=False))
if __name__=='__main__':calibrate();cross()
