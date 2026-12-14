"""Substitute one piece of the old equivalent-fuel proxy. No second subtraction for engine-out time."""
from pathlib import Path
import sys
P70=Path(__file__).resolve().parent
sys.path.insert(0,str(P70.parent/'phase69'))
from join69 import *
sys.path.insert(0,str(P70.parent/'phase19'))
import replay as r
import cruise as cr
import boeing
def oldlegs(p,m,step=80.):
    S,M,v=r.unpack(p,m)
    u,bt,bf,z,t,l=cr.segment(S,M,m,v,step)
    i=np.searchsorted(t,T)
    assert t[i]==T and t[-1]==T1
    fl=m.altitude(t)
    mach=z[:,:,5]
    H0=cr.table().predict(mach,fl)
    rate=(1+m.temperature*(z[:,:,12]-cr.temp(fl))*(1+.2*mach**2))/H0
    dt=np.diff(np.minimum(t[i:],cr.TARGET))/3600.
    amount=.5*((rate[:,i:-1]+rate[:,i+1:])*dt).sum(1)*cr.F0
    o=pd.DataFrame(dict(old_x=z[:,i,0],old_y=z[:,i,1],old_kt=z[:,i,7]/co.KTS,old_hdg=r.no.track(z[:,i]),
                old_km=z[:,i,9],old_dt=bt[:,5]-18040,old_df=bf[:,5]-252,old_use=amount,old_end_height=z[:,-1,9]*1000,
                old_end_tas=z[:,-1,8],old_initial=m.initial,old_factor=m.scale,old_temp=m.temperature))
    return o
def prior(d):
    z=r.data('last')
    raw=z[z.case.isin(d.old_case.unique())]
    rows=[]
    for key,p in raw.groupby(r.KEYS):
        m=r.model(*key)
        b=oldlegs(p,m)
        for k in ['case','score','slack','kg','clip']:
            b['old_'+k]=p[k].values
        rows.append(b)
    o=pd.concat(rows,ignore_index=True).set_index('old_case')
    q=d.copy()
    for k in o:
        v=o.loc[q.old_case,k].values
        if k in q:assert np.max(abs(v-q[k]))<.001,(k,np.max(abs(v-q[k])))
        q[k]=v
    return q
def revised(d,step=4.):
    kine=bridge69(d,step)
    t,x,y,b,v,h,w=kine
    wx=sample(T1+t,x,y,h)
    N,M=scales67(y)
    u=(1.+h/N)*v*np.sin(b*sat.R)-wx['east']
    n=(1.+h/M)*v*np.cos(b*sat.R)-wx['north']
    tas=np.sqrt(u*u+n*n+(w+wx['up'])**2)
    mach=tas/np.sqrt(1.4*287.053*wx['temp'])
    assert np.max(wx['pressure'])<22632.1
    fl=(11000.-6341.62*np.log(wx['pressure']/22632.06))/30.48
    hours,gap,lo,hi=cr.table().predict(mach,fl,True)
    rate=(1+d.old_temp.to_numpy()[None,:]*(wx['temp']-cr.temp(fl))*(1+.2*mach**2))/hours
    load=np.sum(avg(rate)*np.diff(t,axis=0)/3600,axis=0)*cr.F0
    dh=h[-1]-d.old_end_height.to_numpy()+(tas[-1]**2-d.old_end_tas.to_numpy()**2)/19.6133
    q=d.copy()
    q['load_new']=load
    q['energy_change']=dh/304.8*45.
    q['kg']=q.old_kg+q.old_factor*(q.load_new-q.old_use+q.energy_change)
    q['over']=q.kg-q.old_initial
    q['scale']=q.old_initial/q.kg
    q['minutes']=(q.scale-1)*cr.HOURS*60
    q['gap_new']=gap.max(0)
    q['minfl']=fl.min(0);q['maxfl']=fl.max(0)
    return q
def run():
    d=pd.read_csv(P70.parent/'phase69'/'profiles.csv.gz')
    p=prior(d[d.ok&(d.low>=0)].copy())
    assert np.max(abs((p.old_initial/p.old_kg-1)*cr.HOURS*60-p.old_slack))<.001
    a=pd.concat([revised(p.iloc[j:j+200]) for j in range(0,len(p),200)],ignore_index=True)
    a.to_csv(P70/'revised.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    print(a[['over','scale','minutes','gap_new','old_clip','energy_change','minfl','maxfl']].agg(['min','median','max']).round(4).to_string())
    print(a[(a.old_case=='last_2010_8192')&(a.id==9)].T.tail(16))
    print(a.nsmallest(3,'over')[['old_case','id','minutes','over','scale','high']])
if __name__=='__main__':run()
