"""Use the actual position message to check ERA5 and grouped R/T timing residuals."""
from propagate import *
from signals import fetch
from scipy.interpolate import RegularGridInterpolator
from sat import C as C_LIGHT
from scipy.interpolate import PchipInterpolator
GATE=np.array([-1293.,6238.3,303.5])
# Table 2, Inmarsat paper. Distances used solely for checking our geometry.
ORBIT=np.array([[18118.9,38081.8,706.7,39222.7,37296.0],[18119.6,38081.5,727.9,39225.0,37296.4],
                [18120.3,38081.2,748.7,39227.3,37296.7],[18120.9,38080.9,769.2,39229.6,37297.1],
                [18121.6,38080.6,789.4,39231.8,37297.4],[18122.2,38080.3,809.1,39233.9,37297.8],
                [18122.9,38080.,828.5,39236.1,37298.1]])
def gate(t):
    s=ORBIT[:,:3]
    d=np.column_stack([np.linalg.norm(s-k,axis=1) for k in (GES,GATE)])
    assert abs(d-ORBIT[:,3:]).max()<.15
    b=2e6/C_LIGHT*d.sum(1)-495679
    return np.interp(t,np.arange(-7200,-5399,300),b)
def weather(t,x,y,fl):
    z=np.load(CACHE/'era8.npz')
    fields=[np.concatenate([np.load(CACHE/'era'/f'{k}_-2.npz')['a'][None,...],z[k][:2]]) for k in ['u','v','t','z']]
    p=np.log(np.clip(pressure(fl),150.,1000.))
    grid=((-2.,-1.,0.),np.log(z['p']),z['y'],z['x'])
    data=np.column_stack((np.array(t)/3600,p,y,x))
    u,v,T,H=[RegularGridInterpolator(grid,q)(data) for q in fields]
    return u,v,T,H/9.80665/(1-H/9.80665/6371000.)/1000
def acars(table=False,kts=True):
    d=pd.read_csv(ROOT/'acars_input.csv')
    if table:
        for name in ('lat','lon','true_heading','TAT','wind_from'):d[name]=d['table_'+name]
        # The printed '01.988' is on another continent. Restore its leading digit in both comparisons.
        d.loc[d.lon<2,'lon']+=100.
    t=d.utc.map(sec)
    d['seconds']=t
    u,v,T,H=weather(t,d.lon,d.lat,d.ft*.01)
    U=-d.wind_speed*(KTS if kts else 1)*np.sin(d.wind_from*R)
    V=-d.wind_speed*(KTS if kts else 1)*np.cos(d.wind_from*R)
    d['static_error_K']=T-(d.SAT+273.15)
    d['wind_units']='knots' if kts else 'm/s'
    d['du']=u-U;d['dv']=v-V;d['wind_error']=np.hypot(d.du,d.dv)
    d['era_speed']=np.hypot(u,v)
    d['km']=np.where(d.ft<500,d.ft*.0003048,H)
    d['tas']=d.mach*np.sqrt(1.4*287.05287*(d.SAT+273.15))
    d['u']=d.tas*np.sin(d.true_heading*R)+U
    d['v']=d.tas*np.cos(d.true_heading*R)+V
    d['track']=np.degrees(np.arctan2(d.u,d.v))%360
    d['gs']=np.hypot(d.u,d.v)/KTS
    x,y=d.lon.to_numpy(),d.lat.to_numpy()
    az,_,step=GEOD.inv(x[:-1],y[:-1],x[1:],y[1:])
    d['chord_kt']=np.r_[np.nan,step/300/KTS]
    d['chord_course']=np.r_[np.nan,az%360]
    d['vel_avg_kt']=np.hypot(d.u.rolling(2).mean(),d.v.rolling(2).mean())/KTS
    d['vel_avg_course']=np.degrees(np.arctan2(d.u.rolling(2).mean(),d.v.rolling(2).mean()))%360
    d['source']='table' if table else 'figure'
    return d
def at_observation(c,t,use_chord=False):
    """Hermite curves on 5 minute positions with wind-corrected true airspeed at both ends.
    The final ~66 seconds after 17:06:43 use a tangent extension with fixed last velocity.
    """
    tx=c.seconds.to_numpy();x,y=c.lon.to_numpy(),c.lat.to_numpy()
    n=A/np.sqrt(1-E*np.sin(y*R)**2)
    rx=c.u.to_numpy()/(1000*R*(n+c.km)*np.cos(y*R))
    ry=c.v.to_numpy()/(1000*R*(n*(1-E)/(1-E*np.sin(y*R)**2)+c.km))
    def f(a,b):
        if use_chord:
            slope=np.diff(a)/np.diff(tx)
            v=np.interp(t,tx,a)+np.maximum(0,t-tx[-1])*slope[-1]
            dv=slope[np.clip(np.searchsorted(tx,t)-1,0,len(slope)-1)]
            return v,dv
        h=CubicHermiteSpline(tx,a,b)
        return np.where(t>tx[-1],a[-1]+(t-tx[-1])*b.iloc[-1],h(t)),np.where(t>tx[-1],b.iloc[-1],h(t,1))
    xx,dx=f(x,rx);yy,dy=f(y,ry)
    z=PchipInterpolator(tx,c.km)
    h=z(np.minimum(t,tx[-1]));vz=np.where(t>tx[-1],0.,z(t,1)*1000.)
    n=A/np.sqrt(1-E*np.sin(yy*R)**2)
    u=dx*1000*R*(n+h)*np.cos(yy*R);v=dy*1000*R*(n*(1-E)/(1-E*np.sin(yy*R)**2)+h)
    return xx,yy,h,u,v,vz
def packets(dt=.5):
    a=pd.read_csv(ROOT/'observations.csv')
    b=a[a.channel=='T1200'].copy()
    t=b.groupby((b.seconds.diff()>dt).cumsum()).agg(first=('seconds','min'),last=('seconds','max'),n=('bto','size'),
                                  seconds=('seconds','mean'),bto=('bto','mean'),bfo=('bfo','mean'),uniq=('bto','nunique'))
    if .3<=dt<=1.:assert len(t)==32 and t.uniq.eq(1).all() and t.n.sum()==425
    t['channel']='T1200'
    r=a[a.channel.isin(['R600','R1200'])][['channel','seconds','bto','bfo']].copy()
    r['n']=1;r['first']=r.seconds;r['last']=r.seconds;r['uniq']=1
    q=pd.concat([r,t.reset_index(drop=True)],ignore_index=True).sort_values('seconds').reset_index(drop=True)
    q['utc']=q.seconds.map(utc)
    q['adj']=q.bto+q.channel.map({'R600':-4600,'R1200':0,'T1200':5000})
    return q
def groups(ac,dt=.5,chord=False):
    z=packets(dt)
    g=z[z.seconds<0].copy()
    g['window']=np.select([g.seconds<sec('16:04:00'),g.seconds<sec('16:15:00'),g.seconds<sec('16:40:00'),
                    g.seconds<sec('16:45:00'),g.seconds<sec('17:00:00')],['1600','1610','1629','1642','1655'],'1707')
    ground=g.seconds<sec('16:30:00')
    t=g.seconds.to_numpy()
    g.loc[ground,'expected']=gate(t[ground])
    x,y,h,u,v,vz=at_observation(ac,t[~ground],chord)
    bt,bf=link(t[~ground],x,y,h,u,v,vz)
    g.loc[~ground,'expected']=bt
    g.loc[~ground,'expected_bfo']=bf
    g['observed_minus_model']=g.adj-g.expected
    g['observed_minus_freq']=g.bfo-g.expected_bfo
    g['source']=ac.source.iloc[0]
    g['method']='chord' if chord else 'velocity'
    g['gap']=dt
    return g
def run_all():
    fetch('sir')
    m=pd.concat([acars(tab,kts) for kts in [True,False] for tab in [False,True]],ignore_index=True)
    m.to_csv(ROOT/'acars_check.csv',index=False,float_format='%.7f')
    q=m[(m.source=='figure')&(m.wind_units=='knots')]
    print(q[['utc','gs','track','chord_kt','chord_course','vel_avg_kt','vel_avg_course','wind_error','static_error_K','km']].round(2).to_string(index=False))
    a=pd.concat([groups(acars(tab),dt,chord) for tab in [False,True] for dt in [.5,2.] for chord in (False,True)],ignore_index=True)
    g=a[(a.gap==.5)&(a.source=='figure')&(a.method=='velocity')]
    g.to_csv(ROOT/'rt_observed.csv',index=False,float_format='%.6f')
    q=a.groupby(['source','method','gap','window','channel']).agg(n=('bto','size'),rows=('n','sum'),
            bias=('observed_minus_model','mean'),sd=('observed_minus_model','std'),
            freq=('observed_minus_freq','mean'),freq_sd=('observed_minus_freq','std')).reset_index()
    q.to_csv(ROOT/'rt_groups.csv',index=False,float_format='%.6f')
    print(q[(q.gap==.5)&(q.method=='velocity')&((q.source=='figure')|(q.window>='1642'))].round(2).to_string(index=False))
    a=packets().query("channel=='T1200' and seconds>0")
    assert len(a)==1
    print(a.to_string(index=False))
if __name__=='__main__':run_all()
