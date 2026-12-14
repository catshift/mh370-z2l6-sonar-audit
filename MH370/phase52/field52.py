"""Map GA and masked GMRT into the same WGS84 local frame, retain missing data and compare independently sized requests."""
from pathlib import Path
import sys
S52=Path(__file__).resolve().parent
sys.path.insert(0,str(S52.parent/'phase51'))
from visibility import *
from gmrt import windows,a
import netCDF4 as nc
CACHE52=S52/'.cache'
def read_alt(key):
    with nc.Dataset(str(CACHE52/(key+'.body'))) as f:
        x,y=f['lon'][:].data,f['lat'][:].data[::-1]
        elev=f['altitude'][:].filled(np.nan)[::-1].astype('f')
        assert 'GMRT' in f.history and 'v4.5.1' in f.history
    assert abs(np.diff(x,2)).max()<1e-9 and abs(np.diff(y,2)).max()<1e-9
    return x,y,elev
def index(v,axis):return (v-axis[0])/(axis[1]-axis[0])
def metric(x,y,a0,b0):
    ix=index(x,a0);iy=index(y,b0)
    ex,ny=data.scales(y)
    return ix,iy,ex*(a0[1]-a0[0]),ny*(b0[0]-b0[1])
def sample2(z,ix,iy):
    return sample(z,np.array(np.broadcast_arrays(iy,ix)),order=1,cval=np.nan)
def agreement(k,u,v):
    ok=np.isfinite(u)&np.isfinite(v)
    diff=u[ok]-v[ok]
    return dict(label=k,n=u.size,one=np.isfinite(u).sum(),two=np.isfinite(v).sum(),both=ok.sum(),
         bias=np.median(diff),mae=np.mean(abs(diff)),med=np.median(abs(diff)),p90=np.percentile(abs(diff),90),
         p99=np.percentile(abs(diff),99),corr=np.corrcoef(u[ok],v[ok])[0,1])
def tiles():
    x,y=lattice()
    for k,d in windows():
        xx=(x>=d['west']+.02)&(x<d['east']-.02)
        yy=(y>=d['south']+.02)&(y<d['north']-.02)
        yield k,slice(np.where(yy)[0][0],np.where(yy)[0][-1]+1),slice(np.where(xx)[0][0],np.where(xx)[0][-1]+1)
def prepare():
    x,y=lattice()
    with rio.open(DEPTH) as f:q,i,j=windowed(f,x,y,12)
    ga=aggregate(q,j,i,1)
    other=np.full_like(ga,np.nan)
    scaled=np.zeros_like(ga)
    tests=[];blocks=[];shifts=[]
    smallx,smally,small=read_alt('masked')
    with rio.open(CACHE52/'gmrt_tiff.body') as f:
        im=f.read(1)
        assert im.shape==small.shape
        assert max(abs(f.xy(0,0)[0]-smallx[0]),abs(f.xy(0,0)[1]-smally[0]))<1e-8
        tests.append(agreement('format',im,small))
    for k,sy,sx in tiles():
        gx,gy,raw=read_alt(k)
        u=x[sx];v=y[sy]
        ix,iy,ew,ns=metric(u,v,gx,gy)
        g=aggregate(raw,iy,ix,1)
        b=ga[sy,sx]
        scaled[sy,sx]+=1
        other[sy,sx]=g
        tests.append(agreement(k,b,g))
        blocks.append(dict(tile=k,w=gx.size,h=gy.size,x0=gx[0],y0=gy[0],dx=np.mean(ew),dy=np.mean(ns),valid=np.isfinite(raw).mean()))
        if k=='g11':
            crop=aggregate(raw,index(smally,gy),index(smallx,gx),1)
            tests.append(agreement('small_big',small,crop))
        # Find global shifts on a deterministic subsample. Withhold the alternating checkerboard squares.
        iy0,ix0=np.mgrid[:len(v):7,:len(u):7]
        xx=ix[ix0];yy=iy[iy0]
        target=b[iy0,ix0]
        split=(iy0//50+ix0//50)%2
        openmask=np.isfinite(target)
        from scipy.ndimage import minimum_filter
        ok=minimum_filter(np.isfinite(raw).astype('u1'),size=7)
        openmask&=sample(ok,[yy,xx],order=0)>0
        for dx in range(-60,61,10):
            for dy in range(-60,61,10):
                alt=sample2(raw,xx+dx/ew[iy0],yy-dy/ns[iy0])
                for s in (0,1):
                    m=openmask&(split==s)
                    dif=alt[m]-target[m]
                    shifts.append(dict(tile=k,fold=s,dx=dx,dy=dy,n=len(dif),mae=np.mean(np.abs(dif)),p50=np.median(abs(dif)),rmse=np.mean(dif**2)**.5))
    assert np.all(scaled==1)
    np.savez_compressed(CACHE52/'paired.npz',ga=ga,gmrt=other)
    tests.append(agreement('whole',ga,other))
    z=grid()
    for k in ('box','patch_dark','inside'):tests.append(agreement(k,ga[z[k]],other[z[k]]))
    for tag,lon,lat in selected():
        if not tag.startswith(('T','D')):continue
        e,n=data.scales(lat)
        r=(e*(x-lon))**2+(n*(y[:,None]-lat))**2<2000**2
        tests.append(agreement(tag,ga[r],other[r]))
    d=pd.DataFrame(tests)
    d.to_csv(S52/'agreement.csv',index=False,float_format='%.8f')
    pd.DataFrame(blocks).to_csv(S52/'grids.csv',index=False,float_format='%.8f')
    cols=pd.DataFrame(shifts)
    cols.to_csv(S52/'registration.csv',index=False,float_format='%.7f')
    print(d[d.label.isin(['format','small_big','whole','box','D01','D03','T2'])].round(3).to_string(index=False))
    print(cols.loc[cols.groupby(['tile','fold']).mae.idxmin()].round(2).to_string(index=False))
def reference():
    s=pd.DataFrame(a.js('Grids_list'))
    s[s.display_name.str.contains('MH370')].to_csv(S52/'mh370.csv',index=False)
    b=pd.DataFrame(a.js('Cruises_list'));v=b[['west','east','south','north']].apply(pd.to_numeric,errors='coerce')
    c=b[(v.west<89.46)&(v.east>87.14)&(v.south<-37.07)&(v.north>-38.93)]
    c[['entry_id','platform_id','url','year','gmrt_version_number','west','east','south','north']].to_csv(S52/'cruises.csv',index=False)
def model52(shift=(0,0),step=25,smooth=1):
    x,y=lattice()
    out=np.full((len(LENGTH),len(DEGREES),len(y),len(x)),np.nan,'f')
    for k,sy,sx in tiles():
        gx,gy,raw=read_alt(k)
        ix,iy,ew,ns=metric(x[sx],y[sy],gx,gy)
        if smooth>1:
            den=uniform_filter(np.isfinite(raw).astype('f'),size=smooth)
            raw=uniform_filter(np.nan_to_num(raw),size=smooth)/np.maximum(.1,den)
            raw[den<.99]=np.nan
        dx=step*np.sin(np.deg2rad(DEGREES))[None,:]/ew[:,None]
        dy=-step*np.cos(np.deg2rad(DEGREES))[None,:]/ns[:,None]
        out[:,:,sy,sx]=compute(raw,ix+shift[0]/np.median(ew),iy-shift[1]/ns,dx,dy,LENGTH//step)
    return out
def get52(shift=(0,0),step=25,smooth=1):
    filename=CACHE52/f'alt_{shift[0]}_{shift[1]}_{step}_{smooth}.npy'
    if not filename.exists():np.save(filename,model52(shift,step,smooth))
    return np.load(filename,mmap_mode='r')
if __name__=='__main__':
    reference()
    prepare()
    get52()
