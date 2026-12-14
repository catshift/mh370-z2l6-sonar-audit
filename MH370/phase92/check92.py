"""Convergence checks and post-hoc distances. The force simulation never opens sonar files."""
from fall92 import *
import shapely as sh
from pyproj import Transformer
import json
def distance(a):
    tr=Transformer.from_crs(4326,32746,always_xy=True)
    doc=json.loads((P.parent/'phase82'/'panels.geojson').read_text(encoding='utf8'))
    idx=[s['properties']['id'] for s in doc['features']]
    shapes=sh.transform(np.array([sh.geometry.shape(s['geometry']) for s in doc['features']]),tr.transform,interleaved=False)
    pts=sh.points(*tr.transform(a.lon.values.copy(),a.lat.values.copy()))
    d=sh.distance(pts[:,None],shapes[None,:])
    a['nearest']=[idx[k] for k in d.argmin(1)]
    a['edge_m']=d.min(1)
    a['Go5_m']=d[:,idx.index('Go-0005')]
    return a
def pairs(a):
    def maximum(z,group):
        s=z.reset_index(drop=True)
        i,j=np.triu_indices(len(s),1)
        v=s.iloc[i];w=s.iloc[j]
        d=g.inv(v.lon.values.copy(),v.lat.values.copy(),w.lon.values.copy(),w.lat.values.copy())[2]
        k=d.argmax()
        return dict(group=group,n=len(s),a=v.case.iloc[k],b=w.case.iloc[k],apart=d[k]/1000,km_min=z.km.min(),km_max=z.km.max(),min_edge_m=z.edge_m.min())
    return pd.DataFrame([maximum(q,k) for k,q in [
        ('all',a),('straight',a[a.bank==0]),('same_polar_extra',a[(a.older==1)&(a.bank==0)&(a.extra==.08)]),
        ('same_CL_extra',a[(a.older==1)&np.isclose(a.cl,.30)&(a.extra==.08)])]])
def check():
    q=pd.read_csv(P/'cases.csv')
    nom=q[q.within].copy()
    print(nom.groupby(['bank','extra']).size())
    a=design().iloc[nom['case'].values]
    b,t=simulate(a,dt=.1,keep=True)
    c,_=simulate(a,dt=.05)
    def diff(val):
        m=val.merge(c,on='case',suffixes=['','_2'],validate='1:1')
        m['delta_m']=g.inv(m.lon.values,m.lat.values,m.lon_2.values,m.lat_2.values)[2]
        u=m[['case','step','delta_m']].copy()
        for k in ['seconds','cas_hi','mach_hi','n_hi','sink_lo']:u['diff_'+k]=m[k]-m[k+'_2']
        return u
    z=pd.concat([diff(nom),diff(b)])
    z.to_csv(P/'convergence.csv',index=False,float_format='%.11g')
    c=distance(c)
    c.to_csv(P/'fine.csv',index=False,float_format='%.12g')
    assert len(c)==len(nom)
    print('pass',len(c[c.within]),len(c),c.down.sum(),'residual',abs(c.work_error).max())
    print(z.abs().groupby('step').max().to_string())
    x=pairs(c[c.within])
    print(x.to_string(index=False))
    x.to_csv(P/'separation.csv',index=False,float_format='%.12g')
    t.to_csv(P/'track.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
if __name__=='__main__':check()
