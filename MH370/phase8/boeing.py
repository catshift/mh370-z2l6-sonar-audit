"""Extract performance relations directly from Appendix 1.6E. Timing and speed are rounded."""
from signals import *
from scipy.interpolate import PchipInterpolator
LB=.45359237
ZFW=174369.
F0=73908*LB
M0=F0+ZFW
KNOT=1852/3600
TARGET=22650. # 00:17:30 relative to 18:00
REFERENCE=1694.904
HOURS=(TARGET-REFERENCE)/3600
def temp(fl):return np.maximum(216.65,288.15-.0065*np.asarray(fl)*30.48)
def isa(fl):return np.sqrt(1.4*287.05287*temp(fl))/KNOT
def extract():
    with fitz.open(fetch('boeing')) as doc:
        a,b=[' '.join(doc[i].get_text().split()) for i in [4,5]]
    r=re.findall(r'(\d) (\d\.[\d]+) (\d+\.?\d*) FL(\d+) (-?\d+) (\d+) (0\.\d+) ([0-9,]+)',a)
    s=re.findall(r'FL(\d+) (\d+) (0\.\d+)(\*?) (\d+\.\d+) (\d+)',b)
    assert len(r)==5 and len(s)==22
    t=pd.DataFrame([[float(e.replace(',','')) for e in line] for line in r],
                   columns='segment hours distance fl headwind tas mach fuel_lb'.split())
    u=pd.DataFrame([[float(e) if j!=3 else int(e=='*') for j,e in enumerate(line)] for line in s],
                   columns='fl tas mach mrc_hours hours nm'.split()).rename(columns={'mrc_hours':'mrc'})
    for q in (t,u):
        q['isa_tas']=q.mach*isa(q.fl)
        q['via_tas']=q.tas/isa(q.fl)
        q['mach_delta']=q.via_tas-q.mach
    t['kg']=t.fuel_lb*LB
    t['rate_kg_h']=(np.r_[96563.,t.fuel_lb.to_numpy()[:-1]]-t.fuel_lb)*LB/t.hours
    t['tas_from_range']=t.distance/t.hours+t.headwind
    u['rate_kg_h']=F0/u.hours
    u['time_range']=u.nm/u.tas
    u['extra_minutes']=(u.time_range-u.hours)*60
    u['vs_target']=(u.hours-HOURS)*60
    assert t.kg.iloc[-1]==F0
    return t,u
class Range:
    """Interpolate by relative speed in the local tabulated TAS envelope. Expose any clipping."""
    def __init__(self,target='hours',interp='linear',coordinate='via_tas'):
        self.u=pd.read_csv(ROOT/'table4.csv')
        self.knots=[];self.x=[];self.target=[];self.y=[];self.interp=interp
        for k,q in self.u.groupby('fl'):
            q=q.sort_values('tas')
            m=q[coordinate].values.copy()
            if coordinate=='mach':m[np.r_[False,np.diff(m)==0]]=q.via_tas.to_numpy()[np.r_[False,np.diff(m)==0]]
            ix=m.argsort();m=m[ix]
            assert np.all(np.diff(m)>0)
            self.knots.append(k);self.x.append((m[0],m[-1]))
            xi=(m-m[0])/(m[-1]-m[0]);y=q[target].to_numpy()[ix]
            self.y.append((xi,y))
            self.target.append(PchipInterpolator(xi,y))
        self.axis=np.array(self.knots)
    def predict(self,mach,fl,details=False):
        mm,H=np.broadcast_arrays(np.asarray(mach,'d'),np.asarray(fl,'d'))
        shape=mm.shape
        mm=mm.ravel();H=H.ravel()
        low,high=[np.interp(H,self.axis,v) for v in np.array(self.x).T]
        xi=np.clip((mm-low)/(high-low),0.,1.)
        frac=np.interp(H,self.axis,np.arange(len(self.axis)))
        j=frac.astype('i')
        res=np.zeros_like(mm)
        for k in range(len(self.knots)):
            ok=(j==k)|(j==k-1)
            if ok.any():
                weight=1.-abs(frac[ok]-k)
                if self.interp=='pchip':v=self.target[k](xi[ok])
                else:v=np.interp(xi[ok],*self.y[k])
                res[ok]+=weight*v
        if details:return tuple(a.reshape(shape) for a in [res,np.maximum(low-mm,np.maximum(0.,mm-high)),low,high])
        return res.reshape(shape)
def run():
    t,u=extract()
    t.to_csv(ROOT/'table3.csv',index=False,float_format='%.9f')
    u.to_csv(ROOT/'table4.csv',index=False,float_format='%.9f')
    for typ in ['linear','pchip']:
        r=Range(interp=typ)
        e=np.abs(r.predict(u.via_tas,u.fl)-u.hours)
        assert np.max(e)<1.e-6
    print(t[['segment','hours','kg','rate_kg_h','tas_from_range','via_tas']].round(3).to_string(index=False))
    print(F0,HOURS,u.loc[u.mach_delta.abs()>.001,['fl','tas','mach','via_tas','mach_delta']].round(4))
if __name__=='__main__':run()
