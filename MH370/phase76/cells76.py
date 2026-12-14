"""Recover closed fine components, constant cores and scale sensitivity inside the seven testable cells."""
from pathlib import Path
import sys
P76=Path(__file__).resolve().parent;C76=P76/'.cache'
ROOT=P76.parent
sys.path.insert(0,str(ROOT/'phase74'))
from ranking import *
import rasterio as rio,netCDF4 as nc
from rasterio.windows import Window
from pyproj import Transformer
from scipy.ndimage import map_coordinates
from rasterio.features import shapes
from affine import Affine
def locate():
    d=pd.read_csv(P74/'detail.csv').query("group=='cell' and rank in [1,2,3,4,6,7,8]").copy()
    tops=pd.read_csv(P74/'ten.csv').set_index('rank')
    d['key']=d['rank'].map(tops.key)
    return d
def labels(t,src):
    x,y,r,p,a=src
    l,e=np.searchsorted(x,[t.west,t.east]);b,d=np.searchsorted(-y,[-t.north,-t.south])
    z=np.full((d-b,e-l),-1,'i4')
    pick=np.where((r[:,0]>=b)&(r[:,0]<d)&(r[:,1]<e)&(r[:,2]>=l))[0]
    for k in pick:
        j,i,h=r[k]
        z[j-b,max(i-l,0):h-l+1]=p[k]
    return x[l:e],y[b:d],z,a[b:d]
def sampleg(x,y,X,Y,z):
    ix=(x-X[0])/(X[1]-X[0]);iy=(y-Y[0])/(Y[1]-Y[0])
    return map_coordinates(z,np.broadcast_arrays(iy,ix),order=1,cval=np.nan)
def metric(x,y,z):
    mx,my=dense.scales(y)
    a,b=np.gradient(z)
    sx=b/((x[1]-x[0])*mx[:,None]);sy=a/((y[1]-y[0])*my[:,None])
    return np.degrees(np.arctan(np.hypot(sx,sy)))
def terrain(t):
    with nc.Dataset(str(C76/f't{t.rank:02d}.nc')) as f:
        x=f['lon'][:].data;y=f['lat'][:].data[::-1];z=f['altitude'][:].filled(np.nan)[::-1]
    yield 'masked',x,y,z
    with rio.open(next((ROOT/'phase2').glob('Southern*tif'))) as f:
        to=Transformer.from_crs(4326,f.crs,always_xy=True).transform
        back=Transformer.from_crs(f.crs,4326,always_xy=True).transform
        i,j=(~f.transform)*to(t.west,t.north)
        h,k=(~f.transform)*to(t.east,t.south)
        ii=np.arange(int(i)-15,int(h)+15);jj=np.arange(int(j)-15,int(k)+15)
        xx=f.transform.c+(ii+.5)*f.transform.a;yy=f.transform.f+(jj+.5)*f.transform.e
        x=back(xx,np.zeros(len(xx)))[0];y=back(np.zeros(len(yy)),yy)[1]
        z=f.read(1,window=Window(int(ii[0]),int(jj[0]),len(ii),len(jj)),masked=True).filled(np.nan)
    yield 'GA',x,y,z
    x,y,z=grid72(t.band)
    yield 'med',x,y,z
def cores():
    # Aligned single-layer 9x9 centers as archived for phase 80
    sys.path.insert(0,str(ROOT/'phase80'))
    import components80 as flat
    for sensor in ['Go','Tow','DHJ','AUV']:
        r=flat.read(sensor);alt=np.load(flat.C80/('alt_'+sensor+'.npz'))['alt']
        q=r[(alt==0)&(r[:,3]>=9)]
        _,x,y,a=flat.geometry(sensor,q)
        yield pd.DataFrame(dict(x=x,y=y,a=a,sensor=sensor,v=q[:,2],key=key(x,y)))
def run():
    d=locate()
    src=mesh(0,True)
    names=pd.read_csv(ROOT/'phase6'/'voids_0_8.csv').set_index('code')
    plates=pd.concat(cores())
    if not C76.is_dir():C76.mkdir()
    allc=[];features=[];groups=[];comp=[]
    for t in d.itertuples():
        x,y,z,a=labels(t,src)
        area=np.broadcast_to(a[:,None],z.shape)
        k=data(t.band);q=k['key']==t.key
        med=np.load(C72/(t.band+'_check.npz'))
        i=np.searchsorted(edges(med['x']),x)-1;j=np.searchsorted(-edges(med['y']),-y)-1
        cov=med['cov'][np.ix_(j,i)]
        hol=med['miss'][np.ix_(j,i)]&med['keep'][np.ix_(j,i)]
        assert not np.any(z==0)
        cat=plates[plates.key==t.key]
        cols=dict(rank=t.rank,closed_area=area[z>0].sum(),covered=(area*(z<0)).sum(),
          missing_at10=area[~cov].sum(),blank_at10=area[(~cov)&(z>0)].sum(),as_holiday=area[(z>0)&hol].sum(),
          false_area=area[(z<0)&hol].sum(),cores=cat.a.sum(),val243=cat.a[cat.v==243].sum())
        ids=np.unique(z[z>0])
        for c in ids:
            m=z==c;u=area[m].sum()
            if u<.0005:continue
            tag=names.loc[c,'id'] if c in names.index else str(c)
            rec=dict(id=tag,code=int(c),rank=t.rank,n=int(m.sum()),area=float(u),area10=float(area[m&~cov].sum()),
                 as_holiday=float(area[m&hol].sum()),centroid_x=float(x[np.where(m)[1]].mean()),centroid_y=float(y[np.where(m)[0]].mean()))
            comp.append(rec)
            if u>=.015:
                tr=Affine(dense.step,0,t.west,0,-dense.step,t.north)
                g=sh.union_all([sh.make_valid(sh.geometry.shape(v)) for v,h in shapes(m.astype('u1'),mask=m,transform=tr)])
                features.append(dict(type='Feature',properties=rec,geometry=json.loads(sh.to_geojson(sh.orient_polygons(g)))))
        raw_s=k['s'][q].astype(float);w=k['area'][q].astype(float)
        opt=k['green'][q];boat=k['ship'][q]<=5.5
        def miss(s,mask=k['fine'][q]):return np.average(residual(s,mask,opt,boat),weights=w)
        cols['original_s']=np.average(raw_s,weights=w);cols['base_r']=miss(raw_s)
        cols['no_blanks']=miss(raw_s,1);cols['floor_r']=miss(-300.+raw_s*0.)
        pool={}
        for label,X,Y,H in terrain(t):
            G=metric(X,Y,H)
            grid=sampleg(x[None,:],y[:,None],X,Y,G)
            s2=sampleg(k['lon'][q],k['lat'][q],X,Y,G)
            ok=np.isfinite(s2)
            cols[label+'_ok']=ok.mean()
            s2[~ok]=raw_s[~ok]
            cols[label+'_s']=np.average(s2,weights=w)
            cols[label+'_r']=miss(s2)
            for name,m in [('blank',z>0),('visible',z<0),('B0013',z==669121)]:
                if not m.any():continue
                samples=grid[m]
                groups.append(dict(rank=t.rank,layer=label,group=name,n=m.sum(),dx=(X[1]-X[0])*dense.scales(t.y)[0],
                   dy=(Y[0]-Y[1])*dense.scales(t.y)[1],ok=np.mean(np.isfinite(samples)),mean=np.nanmean(samples),
                   q10=np.nanpercentile(samples,10),med=np.nanmedian(samples),q90=np.nanpercentile(samples,90),
                   steep=np.nanmean(samples>15.),q20=np.nanmean(samples>=20.)))
            if t.rank in [1,2,6]:pool[label]=grid.astype('f')
        if pool:np.savez_compressed(C76/f'map{t.rank}.npz',x=x,y=y,z=z,cov=cov,hol=hol,**pool)
        allc.append(cols)
    for name,rows in [('detail',allc),('slope',groups),('components',comp)]:
        v=pd.DataFrame(rows)
        v.to_csv(P76/(name+'.csv'),index=False,float_format='%.10f')
        if name=='detail':print(v.round(5).to_string(index=False))
        if name=='components':print(v[v.area>.01].round(5).to_string(index=False))
        if name=='slope':print(v[v['rank']==2].round(3).to_string(index=False))
    (P76/'voids.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
