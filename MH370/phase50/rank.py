"""Independent of the peer probability map, find mapped low-signal subsets for record checks."""
from pathlib import Path
import sys
OUT=Path(__file__).resolve().parent
CACHE50=OUT/'.cache';CACHE50.mkdir(exist_ok=True)
sys.path.insert(0,str(OUT.parent/'phase49'))
from groups import *
from scipy.ndimage import label,find_objects,distance_transform_edt,generate_binary_structure
from scipy.signal import fftconvolve
from pyproj import Geod
G=Geod(ellps='WGS84')
def components(flag='patch_dark',conn=1):
    z=grid()
    lab,n=label(z[flag],generate_binary_structure(2,conn))
    npix=np.bincount(lab.ravel())
    cuts=find_objects(lab)
    rows=[]
    for c in np.where(npix>=2)[0]:
        if not c:continue
        ys,xs=cuts[c-1]
        m=lab[ys,xs]==c
        y,x=np.where(m);y+=ys.start;x+=xs.start
        frac=z['box'][y,x].mean()
        if not frac and npix[c]<10:continue
        maxrad=distance_transform_edt(np.pad(m,1))[1:-1,1:-1]
        i,j=np.unravel_index(maxrad.argmax(),m.shape)
        i+=ys.start;j+=xs.start
        rows.append(dict(flag=flag,conn=conn,idx=c,n=npix[c],km=z['area'][y,x].sum(),frac_box=frac,
                     x=z['x'][j],y=z['y'][i],maxstep=maxrad.max(),height=ys.stop-ys.start,width=xs.stop-xs.start,
                     avg_multi=z['multi'][y,x].mean()*.25,avg_depth=np.nanmean(z['depth'][y,x]) if np.isfinite(z['depth'][y,x]).any() else np.nan,
                     avg_slope=np.nanmean(z['slope_native'][y,x]) if np.isfinite(z['slope_native'][y,x]).any() else np.nan))
    d=pd.DataFrame(rows).sort_values('km',ascending=False)
    summary=dict(flag=flag,conn=conn,n=n,n1=(npix[1:]==1).sum(),n100=sum(npix[1:]>=100),peak=d.km.max(),
              peak_box=d[d.frac_box>0].km.max(),n100_box=len(d[(d.n>=100)&(d.frac_box>0)]))
    return d,summary
def region(g=1.0):
    z=grid()
    s=round(g*10)
    u=np.arange(-s,s+1)
    disk=(u[None,:]**2+u[:,None]**2<=s*s).astype('float64')
    # A fixed metric grid. Recheck shortlisted positions under WGS84 below.
    def measure(arr):
        return np.rint(fftconvolve(arr.astype('float64'),disk,mode='same')).astype('int32')
    valid=measure(z['valid'])
    inside=(valid>=.98*400*disk.sum())&(measure(np.isfinite(z['depth']))>=.90*disk.sum())
    def share(arr):return np.divide(measure(arr),valid,out=np.zeros(valid.shape,'f'),where=inside)
    return dict(inside=inside,usable=valid/(disk.sum()*400),dark=share(z['dark']),low32=share(z['all32']),
                single=share(z['dark']-z['multi_dark']),double=share(z['multi_dark']),
                auv=share(z['AUV_n']),multi=share(z['multi']),tow=share(z['Tow_lo']),high=share(z['bright']))
def series():
    z=grid()
    coords=list(load_sites())
    known=coords[4:]
    q=region()
    np.savez_compressed(CACHE50/'rank.npz',**q)
    data=[];controls=[]
    x,y=z['x'],z['y']
    ax,ay=np.mgrid[:len(y),:len(x)]
    for m in ('dark','low32','single','double'):
        v=q[m]
        inside=q['inside']&z['box']
        ext=q['inside']&~z['box']
        a=np.where(inside,v,-np.inf)
        for rank in range(1,11):
            i,j=np.unravel_index(a.argmax(),a.shape)
            xx=x[j];yy=y[i]
            a[(ax-i)**2+(ay-j)**2<50**2]=-np.inf
            dref=[(tag,G.inv(xx,yy,xp,yp)[2]/1000) for tag,xp,yp in known]
            name,d=min(dref,key=lambda x:x[1])
            r=dict(metric=m,rank=rank,row=i,col=j,x=xx,y=yy,nearest=name,near_km=d,slope=z['slope_native'][i,j],depth=z['depth'][i,j],
                   **{k:t[i,j] for k,t in q.items() if k!='inside'},outside_pct=100*np.mean(v[ext]>=v[i,j]),
                   inside_pct=100*np.mean(v[inside]>=v[i,j]),peer=z['plotted'][i,j])
            data.append(r)
        for tag,xx,yy in coords:
            j=abs(x-xx).argmin();i=abs(y-yy).argmin()
            controls.append(dict(metric=m,tag=tag,x=x[j],y=y[i],pass_filter=q['inside'][i,j],share=v[i,j],
                      outside_pct=100*np.mean(v[ext]>=v[i,j]),inside_pct=100*np.mean(v[inside]>=v[i,j])))
    t=pd.DataFrame(data);t.to_csv(OUT/'ranking.csv',index=False,float_format='%.9f')
    c=pd.DataFrame(controls);c.to_csv(OUT/'ranks_control.csv',index=False,float_format='%.9f')
    print(t[t.metric=='dark'][['rank','x','y','nearest','near_km','dark','low32','single','multi','outside_pct']].round(4).to_string(index=False))
    print(t[t['rank']==1][['metric','x','y','dark','low32','single','multi']].round(4).to_string(index=False))
def main():
    group=[];out=[]
    for flag in ('patch_dark','patch_all32','patch_tow','patch_auv'):
        for c in (1,2):
            d,stats=components(flag,c)
            group.append(d);out.append(stats)
    r=pd.DataFrame(out);r.to_csv(OUT/'clusters.csv',index=False,float_format='%.6f')
    print(r.round(2).to_string(index=False))
    pd.concat(group).to_csv(OUT/'patterns.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    series()
if __name__=='__main__':main()
