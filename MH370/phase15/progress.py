"""Site 1 photos, map area controls and two real graphic gaps that later disappear.
These diagnostic rasters are not effective sonar coverage.
"""
from seams import *
from scipy.ndimage import binary_closing,label,generate_binary_structure
from scipy.ndimage import binary_opening
from known import ships
REPORTED=[4500,7500,7500,7500,8200,16000,24000,29500,33000,37000]+[38214]*8
@lru_cache(None)
def site1():
    x=json.loads((ROOT.parent/'oi-2018-coverage-traced.geojson').read_text(encoding='utf8'))
    f=next(f for f in x['features'] if f['properties']['site']=='site-1')
    return sh.make_valid(base.geo(f))
def footprint():
    g=site1()
    y,x=np.indices(pic(10).shape[:2])
    uv=np.stack([x,y],axis=-1)
    a=to_ground(uv,10)
    ok=sh.contains_xy(g.buffer(12.),*a.transpose(2,0,1))
    ref=sh.contains_xy(g,*a.transpose(2,0,1))
    # The pixel area varies slightly with projection.
    dy,dx=np.gradient(a,axis=(0,1))
    area=np.abs(dx[...,0]*dy[...,1]-dx[...,1]*dy[...,0])
    return uv,ok,ref,area
def mass(n):
    p=pic(n).astype(float)
    def clean(data):
        c,l=label(data,generate_binary_structure(2,2))
        sizes=np.bincount(c.ravel())
        return (sizes[c]>=60)&(c!=0)
    for color in [38.,60.,82.]:
        # Euclidean RGB distance to typical fill. No independent operating threshold.
        d=np.linalg.norm(p-[168,206,194],axis=2)
        x=clean(d<color)
        # trim changes smaller than an individual raster pixel at the reference resolution
        for r in [0,1,2]:
            y=x if not r else binary_closing(x,np.ones((2*r+1,2*r+1)))
            yield color,r,y
def grid_area():
    uv,ok,ref,area=footprint()
    d=[];prev={}
    for n in range(1,19):
        pp=move(uv[ok],warp(n))
        for col,close,q in mass(n):
            v=np.zeros_like(ok)
            v[ok]=map_coordinates(q,pp[:,::-1].T,order=0,cval=0)
            k=(col,close)
            old=prev.get(k,np.zeros_like(ok))
            d.append(dict(n=n,reported=REPORTED[n-1],color=col,closing=close,area=area[v].sum(),
                      overlap=area[v&ref].sum(),remainder=area[ref&~v].sum(),outside=area[v&~ref].sum(),
                      increase=area[v&~old].sum(),decrease=area[old&~v].sum(),clipped=(v&~binary_closing(ok)).sum()))
            prev[k]=v
    z=pd.DataFrame(d)
    z.to_csv(ROOT/'areas.csv',index=False,float_format='%.4f')
    b=z.groupby('n').area.agg(['min','max','median']).round()
    p=z.query('color==60 and closing==1').set_index('n')
    print(b.join(p[['reported','area','increase','decrease','outside']].round()).head(14).to_string())
def actual():
    # U10 NE outer slanted rectangle, from the full panel.
    controls={
       'NW06':to_ground(np.array([[247.,133.],[266.,151.]]),6),
       'NE10':to_ground(np.array([[517.,144.],[554.,108.]]),10),
       'pale10':to_ground(np.array([[496.,122.],[528.,88.]]),10)}
    rows=[];ar=[]
    for key,g in controls.items():
        c=g.mean(0);p,q=g;e=(q-p)/np.linalg.norm(q-p);v=np.array([e[1],-e[0]])
        y=np.arange(-120,121)/10.
        t=(np.arange(-24,25)/80.)*np.linalg.norm(q-p)
        mesh=c+t[:,None,None]*e+y[None,:,None]*v
        lon,lat=base.ll(*c)
        for n in range(1,19):
            im=sample(n,mesh)
            z=np.nanmedian(tone(im,'main'),axis=0)
            # Near the middle, search for a downwards dip flanked by green.
            j0=abs(y).argmin()
            a=np.where(z[:j0]>.5)[0];b=np.where(z[j0:]>.5)[0]
            full=(len(a)>0 and len(b)>0)
            width=y[b[0]+j0]-y[a[-1]] if full and z[j0]<.5 else 0 if z[j0]>=.5 else np.nan
            rows.append(dict(control=key,n=n,lon=lon,lat=lat,center=z[j0],
                      intensity=np.median(z[abs(y)<=1.]),width=width,negative=np.mean(z<.5)))
            ar.append(pd.DataFrame(dict(control=key,n=n,y=y,value=z)))
    d=pd.DataFrame(rows);d.to_csv(ROOT/'positive.csv',index=False,float_format='%.5f')
    pd.concat(ar,ignore_index=True).to_csv(ROOT/'positive_profiles.csv.gz',index=False,float_format='%.5f',compression=dict(method='gzip',mtime=0))
    print(d.query('n in [6,7,9,10,11,18]').pivot(index='n',columns='control',values='center').round(2))
def targets():
    d=pd.read_csv(ROOT/'geological.csv').query('baseline')
    out=[]
    for j in d.iloc[:3].itertuples():
        p=np.array(base.xy(j.lon,j.lat))
        for n in range(1,19):
            du,dv=np.mgrid[-2:2.1:.2,-2:2.1:.2]
            q=p+np.stack([du,dv],axis=-1)
            z=tone(sample(n,q),'main')
            out.append(dict(tag=j.tag,n=n,center=z[10,10],mean=np.mean(z),best=np.max(z),
                 fraction1=np.mean(z[du**2+dv**2<=1.]>.5),fraction2=np.mean(z[du**2+dv**2<=4.]>.5)))
    a=pd.DataFrame(out);a.to_csv(ROOT/'site1_points.csv',index=False,float_format='%.5f')
    print(a.query("n in [1,2,5,9,10,11,18]").pivot(index='n',columns='tag',values='fraction1').round(2))
if __name__=='__main__':actual();targets();grid_area()
