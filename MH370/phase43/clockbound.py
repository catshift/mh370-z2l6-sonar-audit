"""Invert daily AIS interval credits. Identity is used only for joining the published tables."""
from day import *
from itertools import product
def seconds(h):
    x=3600*np.asarray(h)
    s=np.ceil(x-1.e-7).astype(np.int64)
    assert np.all((s-x> -1.e-6)&(s-x<.36+1.e-6))
    # Some exactly divisible values are one final decimal down, consistent with
    # binary representation just below the decimal truncation boundary.
    ticks=np.rint(10000*np.asarray(h)).astype('int64')
    assert np.all((s*10000-ticks*3600>=0)&(s*10000-ticks*3600<=3600))
    return s
def get_raw(v):
    raw=zlib.decompress((C/(v.member+'.deflate')).read_bytes(),-15)
    assert hashlib.sha256(raw).hexdigest()==v.sha256
    return pd.read_csv(io.BytesIO(raw))
def fine_track():
    meta=pd.read_csv(HERE/'members_m2014_extra.csv')
    ar=pd.concat([get_raw(v) for v in meta.itertuples()],ignore_index=True)
    sec=seconds(ar.hours)
    print('hours explained',len(sec),'zeros',sum(sec==0),'on 0.36s boundary',sum(sec-ar.hours*3600>.35999),'round-to-nearest failures',sum(abs(ar.hours*3600-np.rint(ar.hours*3600))>.1800001))
    ship=ar.query('date=="2014-03-07" and cell_ll_lon==93.7 and cell_ll_lat==5.9')
    assert len(ship)==1 and np.isclose(ship.hours.item(),14.0166)
    coarse=ar[ar.mmsi==ship.mmsi.item()].drop(columns='mmsi').copy()
    coarse['sec']=seconds(coarse.hours)
    coarse['day']=pd.to_datetime(coarse.date).dt.day
    coarse['kx']=np.rint(coarse.cell_ll_lon*10).astype(int);coarse['ky']=np.rint(coarse.cell_ll_lat*10).astype(int)
    out=[];rows=[]
    for day,b in coarse.groupby('day'):
        if not 4<=day<=10:continue
        d=pd.read_pickle(C/(str(b.date.iloc[0])+'.pkl')).query('flag=="TWN" and geartype=="drifting_longlines"').copy()
        d['kx']=np.floor(d.x*10).astype(int);d['ky']=np.floor(d.y*10).astype(int)
        t=d.merge(b[['kx','ky']],on=['kx','ky'])
        t['sec']=seconds(t.hours)
        t['day']=day
        assert (t.mmsi_present==1).all() and (t.fishing_hours==0).all()
        assert (t.groupby(['kx','ky']).sec.sum().sort_index()==b.set_index(['kx','ky']).sec.sort_index()).all()
        rows.append(dict(day=day,coarse_cells=len(b),fine_cells=len(t),sec=b.sec.sum(),fine_sec=t.sec.sum(),
                         min_s=t.sec.min(),max_s=t.sec.max(),zero=(t.sec==0).sum()))
        out.append(t[['day','x','y','sec']])
    totals=pd.DataFrame(rows)
    use=totals[totals.day>=5]
    assert (use.zero==0).all() and use.max_s.max()<86400
    totals.to_csv(HERE/'credits.csv',index=False)
    fine=pd.concat(out,ignore_index=True).sort_values(['day','x'],ascending=[True,False]).reset_index(drop=True)
    return fine,coarse
def orders(f):
    # For each cell its first arrival must come from another cell,
    # unless this cell is the first recorded that day. Multiple visits permitted.
    rows=[]
    for day,t in f.groupby('day'):
        if day not in (7,10):continue
        for r in t.itertuples():
            other=t.loc[t.index!=r.Index]
            best=np.min(km(r.x,r.y,other.x.values,other.y.values))
            rows.append(dict(day=day,x=r.x,y=r.y,sec=r.sec,near_km=best,
                     prior_min_kn=(best-1.6)/(r.sec/3600*1.852)))
    d=pd.DataFrame(rows)
    d.to_csv(HERE/'incoming.csv',index=False,float_format='%.8f')
    return d
def clock(sec):
    h,m=divmod(int(sec),3600);m,s=divmod(m,60)
    return f'{h:02d}:{m:02d}:{s:02d}'
def clock_limits(f):
    sums=f.groupby('day').sec.sum()
    t10=f[f.day==10]
    east=t10.loc[t10.x.idxmax()]
    # Last detection of Mar 4 must be before 24:00. First on 10th must be >=00:00.
    upper=sums.loc[5:7].sum()-2*86400-1
    lower=3*86400-sums.loc[8:9].sum()-int(east.sec)
    assert lower<=upper
    return lower,upper
def speed(f):
    z=f[f.day.between(6,10)]
    rows=[]
    for r,s in zip(z.itertuples(),list(z.itertuples())[1:]):
        d=G.inv(r.x,r.y,s.x,s.y)[2]/1000
        rows.append(dict(day=s.day,x=s.x,y=s.y,sec=s.sec,km=d,kn=d/(1.852*s.sec/3600),min_kn=max(d-1.6,0)/(1.852*s.sec/3600)))
    out=pd.DataFrame(rows)
    out.to_csv(HERE/'westbound.csv',index=False,float_format='%.9f')
    return out
def test():
    f,_=fine_track()
    order=orders(f)
    print(order[order.day==10].iloc[0].to_dict())
    # In the base v<=18 kn case the nearest cell is necessarily last on 7th:
    # If reached first from the only cell of 6th, or if the eastern cell is visited twice.
    a,b,c=f[f.day.isin([6,7])].itertuples()
    def low(x,y):return km(np.array([x.x]),[x.y],[y.x],[y.y])[0]-1.6
    first=low(a,c)/(c.sec/3600*1.852)
    revisit=(low(a,b)+low(b,c))/(b.sec/3600*1.852)
    print('C first and B return lower speed',first,revisit)
    assert min(first,revisit)>18
    west=speed(f)
    print('sequence speeds for >10km links',west[west.km>10].kn.agg(['min','median','max']).round(3).to_dict())
    lo,hi=clock_limits(f)
    print('time UTC',clock(lo),clock(hi))
    L=(94.12879,5.36613)
    q=observations().query('delta==0')
    near=q.iloc[np.argmin(km(c.x,c.y,q.x.values,q.y.values))]
    remain=[]
    for lab,(x,y) in [('claim',L),('peak',(94.12917717,5.368743895)),('nearest_other',(near.x,near.y))]:
        for r in (b,c):
            d=G.inv(r.x,r.y,x,y)[2]/1000.
            for buf in (1,5):
                for err in (0,300,600,1800,3600,7200,10800):
                    # Conservative: even allowing +60 s data timing error on VIIRS.
                    dt=max(abs(lo-68137.18),abs(hi-68137.18))+err+60
                    remain.append(dict(light=lab,x=x,y=y,cell_x=r.x,cell_y=r.y,km=d,buffer=buf,seconds_error=err,
                                    lo=lo,hi=hi,dtmax=dt,required_kn=(d-.8-buf)/1.852/(dt/3600)))
    t=pd.DataFrame(remain)
    t.to_csv(HERE/'required.csv',index=False,float_format='%.7f')
    print(t.query("cell_x<94 and buffer==5").pivot(index='seconds_error',columns='light',values='required_kn').round(2))
    # Independently reconstruct nearest time under the additional progressive transit assumption.
    z=f.query('day>=6 and day<=10').copy()
    v=z.sec.cumsum()
    z['utc_offset']=v-v[z.day==7].max()
    z['earliest']=BASE+pd.to_timedelta(lo+z.utc_offset,unit='s')
    z['latest']=BASE+pd.to_timedelta(hi+z.utc_offset,unit='s')
    assert (z.earliest.dt.day==z.day).all() and (z.latest.dt.day==z.day).all()
    z[z.day.isin([6,7,8])].to_csv(HERE/'passage.csv',index=False)
    print(z.query('day==7').to_string(index=False))
if __name__=='__main__':test()
