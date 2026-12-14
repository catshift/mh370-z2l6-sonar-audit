"""At the surface coordinates only. The spatial sampling is highly correlated."""
import numpy as np,pandas as pd,sys,time
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'phase10'))
import robust as r
from pyproj import Geod
G=Geod(ellps='WGS84')
st=r.st
def sites():
    f=pd.read_csv(D/'forward_fits.csv.gz')
    b=np.load(D/'.cache'/'impacts.npz')
    j=b['tid']
    good=f.hold.eq('last').to_numpy()[j]&(f.score.to_numpy()[j]<=10.)&(b['ratio']<=1.)
    w=pd.DataFrame({k:b[k][good] for k in b if k!='tested'})
    assert len(w)==822300
    return w.merge(f[['trajectory','stamp','score','family','south','fl','offset']],left_on='tid',right_on='trajectory',validate='many_to_one')
def pixels(m,x,y):
    l,k=np.floor((x-st.LEFT)/st.step).astype('i8'),np.floor((st.TOP-y)/st.step).astype('i8')
    inside=(l>=0)&(l<st.width)&(k>=0)&(k<st.height)
    i=k*st.width+l
    v=np.zeros(len(x),bool)
    t=i[inside]
    v[inside]=m.antiderivative(t+1)-m.antiderivative(t)
    return v,inside
def run():
    a=sites()
    m=st.Measure(0)
    shapes=[r.cov('OI18'),r.combo().buffer(2.),r.cov('ship25'),r.o.shape('NW'),r.o.shape('SE')]
    for g in shapes:r.sh.prepare(g)
    area=r.band(*r.FOCUS,-25.,25.)
    r.sh.prepare(area)
    x,y=a.x.to_numpy(),a.y.to_numpy();n=len(x)
    def flags(x,y):
        blank,inside=pixels(m,x,y)
        u,v=r.base.xy(x,y)
        j,h,s,nw,se=[r.sh.contains_xy(g,u,v) for g in shapes]
        return {'grid':inside,'empty':blank,'no2018':blank&~j,'residual':blank&~h,
            'out':~inside&~h,'new':blank&~h&s,'trial':blank&~h&(nw|se),'focus':blank&~h&r.sh.contains_xy(area,u,v)}
    g=flags(x,y);tot=g['residual'].copy()
    shifts=[]
    for deg in [0.,90.,180.,270.]:
        xx,yy,_=G.fwd(x,y,np.full(n,deg),np.full(n,1000.))
        sel=flags(xx,yy)
        tot&=sel['residual']
        shifts.append(dict(azimuth=deg,**{k:int(v.sum()) for k,v in sel.items()},same=int((sel['residual']&g['residual']).sum())))
    a=a.assign(**g,stable=tot)
    pd.DataFrame(shifts).to_csv(D/'cross_shifts.csv',index=False,lineterminator='\n')
    rows=[]
    for name,v in [('all',a.score<=10.),('fast',a.rule<2),('six',a.level.eq(1)&(a.rule<2)),('low_score',a.score<=6.),('low_fast',(a.score<=6.)&(a.rule<2))]:
        for stamp in [0,2010,2110,2210,2255,2340]:
            u=v if not stamp else v&a.stamp.eq(stamp)
            w=a[u]
            ids=w[w.residual]
            rows.append(dict(subset=name,stamp=stamp,n=len(w),fits=w.tid.nunique(),**{k:int(w[k].sum()) for k in g},
                    stable=int(w.stable.sum()),res_fits=ids.tid.nunique(),stable_fits=w.loc[w.stable,'tid'].nunique()))
    z=pd.DataFrame(rows)
    z.to_csv(D/'cross.csv',index=False,lineterminator='\n')
    print(z[z.stamp==0].to_string(index=False),flush=True)
    q=a[a.residual|a.out].copy()
    q.to_csv(D/'cross_tail.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    if len(q):
        q['latitude_bin']=np.floor(-q.y*4)/4
        print(q.groupby('latitude_bin').agg(n=('x','size'),fits=('tid','nunique'),st=('stable','sum'),out=('out','sum'),east=('x','max'),west=('x','min')).round(3))
if __name__=='__main__':run()
