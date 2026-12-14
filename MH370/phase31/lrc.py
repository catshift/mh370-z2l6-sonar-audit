"""A fast LRC sensitivity study from a secondary 777-200ER/TRENT892B chart.
Derived linear coefficients for a small operating box. No airworthiness or operational use.
"""
from pathlib import Path
import sys
BASE31=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE31.parent/'phase28'))
from onward import *
from boeing import Range,F0,ZFW,M0,temp,TARGET,REFERENCE
from dataclasses import asdict
from functools import lru_cache
import time
def out(df,f):write(df,str(BASE31/f),'%.10g')
# Sources noted in REPORT.md. Fit piecewise linear models in mass at FL290,310,...,390.
# First column is 180 t. Following columns are increments in (Mach*1000, combined kg/h)
# for 160<-180, 180->200 and 200->220 t. Limited to FL390 because no 220 t/410 observation.
MATRIX=np.array([[714,-32,31,28],[740,-33,32,28],[768,-35,31,26],[796,-35,29,15],[822,-32,18,0],[839,-22,1,-1]],float)
FLOW=np.array([[5668,-604,532,654],[5550,-624,646,654],[5544,-636,646,636],[5540,-642,630,574],
               [5558,-630,572,544],[5568,-580,540,724]],float)
def coefficients(fl,table):
    h=(np.asarray(fl)-290)/20.
    i=np.clip(np.floor(h).astype(int),0,4)
    z=(h-i)[...,None]
    return (1.-z)*table[i]+z*table[i+1]
def lookup(mass,fl):
    w,h=np.broadcast_arrays(np.asarray(mass),np.asarray(fl))
    assert w.min()>160000 and w.max()<=220000 and h.min()>=290 and h.max()<=390
    d=(w-180000.)/20000.
    a=np.stack([np.ones_like(d),np.clip(-d,0.,1.),np.clip(d,0.,1.),np.clip(d-1.,0.,1.)],axis=-1)
    return np.sum(a*coefficients(h,MATRIX),-1)*.001,np.sum(a*coefficients(h,FLOW),-1)
def controls():
    m,ff=lookup(190000.,300.)
    # Blelly p9, four corners. His site gives 0.743 and 5904 after rounding 5903.5.
    assert abs(ff-5903.5)<.01 and abs(m-.74275)<.00001
    f=pd.read_csv(pr.ROOT/'fuel_controls.csv').query("test=='UGIB_C3'").copy()
    f['interp_m'],f['interp_rate']=lookup(f.mass,f.fl)
    f['diff_m']=f.interp_m-f.mach
    f['diff_percent']=(f.interp_rate/f.ref-1)*100
    f=f[['mass','fl','mach','ref','interp_m','interp_rate','diff_m','diff_percent']]
    out(f,'check.csv')
    print('UGIB C3 worst case',abs(f.diff_m).max(),abs(f.diff_percent).max())
    z=np.linspace(M0,ZFW,1001)
    q=[]
    for level in np.arange(290,391,10):
        mm,r=lookup(z,level)
        mass_step=(M0-ZFW)/1000.
        dur=mass_step*np.trapezoid(1/r)
        avg=np.trapezoid(mm/r)/np.trapezoid(1/r)
        table=Range().predict(avg,level)
        q.append(dict(level=level,start=mm[0],end=mm[-1],weighted=avg,ideal_hours=dur,kg_h=F0/dur,
                     boeing_at_mean=table,ratio=dur/table,eq_min=(dur-table)*60.))
    a=pd.DataFrame(q);out(a,'comparison.csv')
    print(a.iloc[1::2].round(4).to_string(index=False))
@dataclass(frozen=True)
class Rule:
    fl0:float=370.
    fl1:float=370.
    pivot:float=11400.
    ramp:float=600.
    kg:float=0.
    factor:float=1.
    warm:float=0.
    perf:float=1.
    accel:float=0.
    extra:float=40.    # kg per 1000 feet step-climbed after U
    pin:str='sheet'
    def h(self,t):return self.fl0+(self.fl1-self.fl0)*np.clip((t-self.pivot)/self.ramp,0.,1.)
def schedule(c,dense=False):
    t,x,y=starting(c.pin,c.fl0)
    grid=np.unique(np.r_[REFERENCE,np.arange(t,TARGET,120. if dense else 420.),TT,t,c.pivot,c.pivot+c.ramp,TARGET])
    assert (np.diff(grid)>0.).all() and grid[0]==REFERENCE
    h=c.h(grid)
    climb=np.diff(h)
    dt=np.diff(np.minimum(grid,TARGET))
    # A proxy for the unspecified northern segment from 18:28 to the optical observation.
    # Use tabulated level burn there; the factor and extra mass tests address the ambiguity.
    def curve(r,v=None):
        mass=(M0+c.kg)-np.clip((grid-REFERENCE)/(TARGET-REFERENCE),0.,1.)*(F0+c.kg)
        for _ in range(7):
            u=(mass[:-1]+mass[1:])*.5
            m,ff=lookup(u,(h[:-1]+h[1:])*.5)
            coeff=1. if v is None else 1.+c.warm*v*(1.+.2*m*m)
            burn=ff*(dt/3600.)*r*coeff+c.extra*climb/10.
            mass=(M0+c.kg)-np.r_[0.,np.cumsum(burn)]
        return mass
    def loop(r):
        mass=curve(r)
        for _ in range(2 if c.warm else 0):
            v=lookup(mass,h)[0]*c.perf
            # First pass uses a 186° reference to sample temperature; no use of SATCOM positions.
            sel=grid>=t
            times=grid[sel]
            a=pr.run(t,x,y,[pr.leg(b,186.,v[j+1],h[j+1],speed2=v[j+2],fl2=h[j+2]) for j,b in enumerate(times[1:])],65.,jobs=1)[0]
            onset=at(t,x,y,c.fl0)[0,12]
            temperature=np.r_[onset,onset,a[:,12]]
            anomaly=temperature-temp(h)
            mass=curve(r,(anomaly[1:]+anomaly[:-1])*.5)
        return mass
    level=loop(c.factor)
    r=c.factor
    for _ in range(5):
        m=loop(r)
        r*=(F0+c.kg)/(M0+c.kg-m[-1])
    budget=loop(r)
    assert abs(budget[-1]-ZFW)<1.0
    result=[]
    for tag,mass,scale in [('free',level,c.factor),('timed',budget,r)]:
        mach,ff=lookup(mass,h)
        mach=mach*c.perf+c.accel
        exhausted=np.interp(ZFW,mass[::-1],grid[::-1]) if mass[-1]<=ZFW else np.nan
        sel=grid>=t
        result.append((dict(model=tag,scale=scale,margin=mass[-1]-ZFW,exhausted=exhausted,first=mach[sel][0],
                last=mach[-1],mass55=mass[sel][0]),grid[sel],h[sel],mach[sel],mass[sel],t,x,y))
    return result
if __name__=='__main__':
    controls()
    for c in [Rule(),Rule(fl0=390,fl1=390,warm=.003),Rule(fl0=330,fl1=370,warm=.003)]:
        for row in schedule(c):print(c.fl0,c.fl1,row[0])
