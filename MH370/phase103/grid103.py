"""Independent operations on the frozen inputs to Zenodo 25172634. Only data, no upstream executables."""
from pathlib import Path
from io import BytesIO
import sys
P103=Path(__file__).resolve().parent;R103=P103.parent;C103=P103/'.cache';C103.mkdir(exist_ok=True)
sys.path.insert(0,str(R103/'phase74'))
from ranking import MU,STD,W,datum,entry,marks,xyz,sep,cKDTree,np,pd,json,normalize
from pyproj import Geod
from scipy.special import ndtr
from functools import lru_cache
G=Geod(ellps='WGS84')
def npz(idx,file):
    with np.load(BytesIO(entry(idx,file+'.npz')),allow_pickle=False) as f:return {k:f[k] for k in f}
raw=npz(103,'master_grid_2x2nm')
results=json.loads(entry(103,'master_grid_results.json'))
targets=pd.read_csv(BytesIO(entry(103,'top10_priority_squares.csv')))
prior,published,pod=[raw[t].astype(float) for t in ['prior_base','post_base','pod_total_ind']]
se,de=raw['s_edges'],raw['d_edges']
S=se[:-1]+1;D=de[:-1]+1
shape=prior.shape
assert shape==(430,110) and len(S)==430 and len(D)==110
def frame():
    line=next(m for key,m in marks(entry(9,'doc.kml')) if key=='Arc 7 at 20000ft')
    x,y=np.array([tuple(map(float,t.split(',')[:2])) for t in line.findtext('.//LineString/coordinates').split()]).T
    i=np.where((x>70)&(y>=-43)&(y<=-15))[0];i=i[np.argsort(y[i])]
    lat=np.linspace(y[i[0]],y[i[-1]],14000)
    lon=np.interp(lat,y[i],x[i])
    u=xyz(lon,lat)
    s=np.r_[0,sep(np.linalg.norm(np.diff(u,axis=0),axis=1)).cumsum()/1.852]
    s-=np.interp(-35,lat,s)
    theta=np.arctan2(np.gradient(lon)*np.cos(np.deg2rad(lat)),np.gradient(lat))
    return lat,lon,s,-np.sin(theta),np.cos(theta),cKDTree(u)
Y,X,A,N,E,T=frame()
def toSD(x,y):
    pt=xyz(x,y)
    d,i=T.query(pt)
    sign=np.where(np.sum((pt-T.data[i])*xyz(64.467,1.648),axis=-1)>0,-1,1)
    return A[i],sign*sep(d)/1.852
def coords(s,d):
    q=np.interp(s,A,Y)
    y=q+np.interp(s,A,N)*d/60
    x=np.interp(s,A,X)+np.interp(s,A,E)*d/60/np.cos(np.deg2rad(.5*(y+q)))
    return x,y
GX,GY=coords(S[:,None],D)
assert abs(raw['lon_grid']-GX).max()<4.e-6 and abs(raw['lat_grid']-GY).max()<2.1e-6
def last():
    j=datum('eof_energy_bounds')['mc_envelope_model_a_ncep']
    return np.array([j[k]['cross_arc']['p50_nm'] for k in ('spiral_dive','rat_only_glide')])
def proxy():
    wa=datum('wa_beach_unblind')['model_c_bayes']['primary_on_model_a']
    i=np.argsort(wa['lats'])
    w=datum('windage_backtrack_unblind')['model_b_preregistered']
    b=datum('barnacle_sst_unblind')['targets']['Extended_ATSB_DeDeckker_24_18_25']['C']
    a=datum('argo_seal_sst_unblind')['model_c_primary_kn1982_io']['dlat_combined_local']['est']
    return np.array(wa['lats'])[i],np.log(np.maximum(1.e-6,wa['bf_vs_best']))[i],[(w['combined_mean_lat'],w['combined_sd_lat']),(b['mean_lat'],np.hypot(b['sd_lat'],a))]
LAT,WA,PARS=proxy()
def drift(y):
    w=np.exp(np.interp(y,LAT,WA))
    for m,sd in PARS:w=w/(1+((y-m)/sd)**2/3)**2
    return w
def endpoints():
    p=pd.DataFrame(npz(17,'viable_endpoints'))
    q=p[p.model_class.str.startswith('class2')].copy()
    assert len(q)==5729
    q['s'],q['d']=toSD(q.end_lon.values,q.end_lat.values)
    q['range_nm']=G.inv(q.arc7_lon,q.arc7_lat,q.end_lon,q.end_lat)[2]/1852
    q['weight']=score(q.chi2_red)
    q['source_row']=q.index
    return q.reset_index(drop=True)
def score(v):
    v=np.asarray(v)
    return normalize(np.exp(np.maximum(-30.,-6*(v-v.min()))))
def condition(p,q=pod):
    p=normalize(p)
    return (p*q).sum(),normalize(p*(1.-q))
def tiles(p):
    return p.reshape(86,5,22,5).sum(axis=(1,3))
def order(p):
    q=tiles(p)
    i,j=np.unravel_index(np.argsort(-q.ravel(),kind='stable'),q.shape)
    x,y=coords(se[5*i]+5,de[5*j]+5)
    return pd.DataFrame(dict(i=i,j=j,prob=q[i,j],x=x,y=y,rank=np.arange(1,len(i)+1)))
def measures(case,a,b,wa=.75,podmap=pod):
    a=normalize(a);b=normalize(b);w=wa*a+(1-wa)*b
    det,post=condition(w,podmap)
    rank=order(post)
    win=rank.iloc[0];grid=rank.set_index(['i','j'])
    top=grid.loc[list(zip(targets.block_si,targets.block_di))]
    return dict(case=case,prob_det=det,det_a=np.sum(a*podmap),det_b=np.sum(b*podmap),after_b=(1-wa)*np.sum(b*(1.-podmap))/(1-det),
      win_i=int(win.i),win_j=int(win.j),win_x=win.x,win_y=win.y,win_p=win.prob,top10=rank.prob.iloc[:10].sum(),
      orig10=top.prob.sum(),orig10_kept=(top['rank']<=10).sum(),sq01_rank=int(top['rank'].iloc[0]),sq01_p=top.prob.iloc[0],
      shift_km=G.inv(targets.center_lon.iloc[0],targets.center_lat.iloc[0],win.x,win.y)[2]/1e3,tv=.5*abs(post-published).sum())
def check():
    d,m=condition(prior)
    print('chart match deg',abs(GX-raw['lon_grid']).max(),abs(GY-raw['lat_grid']).max())
    print('baseline',d,abs(m-published).max(),.5*abs(m-published).sum())
    a=order(m).head(20).copy()
    assert np.array_equal(a.i.iloc[:10],targets.block_si) and np.array_equal(a.j.iloc[:10],targets.block_di)
    assert abs(a.prob.iloc[:10]*100-targets.post_prob_pct).max()<.00051
    print(a.head(3).round(6),a.prob[:10].sum(),a.prob.sum())
    a.to_csv(P103/'rank.csv',index=False,float_format='%.12g')
    b=endpoints()
    print('b',b.groupby('model_class').agg(n=('s','size'),min_d=('d','min'),max_d=('d','max'),weight=('weight','sum')))
    print(MU,last(),PARS)
if __name__=='__main__':check()
