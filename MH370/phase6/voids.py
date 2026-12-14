"""Exact connectivity on the common 0.00005 degree sampled grid. Re-evaluate with shifted lattices."""
from dense import *
from geolocate import GEOD,center,markers
from proximity import shapes
import warnings
LIMIT=.003
def runs_by_id(phase=0,diag=True):
    runs,h=read(phase)
    p,n=label(runs,diag)
    x,y=grid(phase)
    inside=(runs[:,1]>0)&(runs[:,2]<width-1)&(runs[:,0]>0)&(runs[:,0]<height-1)
    assert np.all(p[~inside]==0) and runs[0,2]==width-1
    count=runs[:,2]-runs[:,1]+1
    area=cell_area(y)/100.
    km2=np.bincount(p,weights=count*area[runs[:,0]])
    assert np.isclose(km2[1:].sum(),float(h[:,0]@area)-km2[0],atol=1.e-4)
    keep=np.flatnonzero(km2>=LIMIT);keep=keep[keep!=0]
    keep=keep[np.argsort(-km2[keep])]
    q=np.flatnonzero(km2[p]>=LIMIT)
    q=q[p[q]!=0]
    s=q[np.argsort(p[q],kind='stable')]
    ends=np.searchsorted(p[s],keep,side='right')
    starts=np.searchsorted(p[s],keep,side='left')
    groups={j:runs[s[i:k]] for j,i,k in zip(keep,starts,ends)}
    print('phase',phase,'diag',diag,'total',n-1,'sum all internal',round(km2[1:].sum(),4),
          '>=0.003 km2',len(groups),round(km2[keep].sum(),4),flush=True)
    return groups,km2,x,y,n-1
def component(group):
    y0=group[:,0].min();x0=group[:,1].min()
    z=np.zeros((np.ptp(group[:,0])+1,group[:,2].max()-x0+1),'u1')
    for j,a,b in group:z[j-y0,a-x0:b-x0+1]=1
    return z,int(x0),int(y0)
def describe(group,x,y):
    z,l,t=component(group)
    ny,nx=z.shape
    mx,my=scales(y[t+ny//2])
    dx,dy=step*mx,step*my
    d=distance_transform_edt(np.pad(z,1),sampling=(dy,dx))[1:-1,1:-1]
    j,i=np.unravel_index(d.argmax(),z.shape)
    contour,_=cv2.findContours(z,cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_SIMPLE)
    rect=np.concatenate(contour).astype('f');rect[:,:,0]*=dx;rect[:,:,1]*=dy
    (_,__),(a,b),ang=cv2.minAreaRect(rect)
    widths=(group[:,2]-group[:,1]+1)
    cx=np.average((x[group[:,1]]+x[group[:,2]])*.5,weights=widths)
    cy=np.average(y[group[:,0]],weights=widths)
    # Subtract the common cell half diagonal when requiring a complete disk of sampled cells.
    conservative=d-.5*np.hypot(dx,dy)
    sums={f'core_{r}m_km2':np.sum(conservative>=r)*dx*dy*1.e-6 for r in (25,50,100,150,200,300)}
    return dict(x=x[l+i],y=y[t+j],cx=cx,cy=cy,rad_m=conservative[j,i],nearest_pixel_m=d[j,i],
                cells=widths.sum(),short_m=min(a,b)+(dx+dy)*.5,long_m=max(a,b)+(dx+dy)*.5,
                north=y[t]+step/2,south=y[t+ny-1]-step/2,west=x[l]-step/2,east=x[l+nx-1]+step/2,**sums)
def neighbors(q):
    pts=markers().query('kind=="pink"')
    mx,my=scales(-33.4)
    tree=cKDTree(pts[['x','y']].values*np.array([mx,my]))
    d,i=tree.query(q[['cx','cy']].values*np.array([mx,my]))
    q['pink']=np.where(d<900,pts.id.values[i],'')
    q['dist_pink_m']=np.where(d<900,d,np.nan)
    q['center_nm']=GEOD.inv(np.full(len(q),center[0]),np.full(len(q),center[1]),q.cx,q.cy)[2]/1852.
    enrich(q)
    return q
def process(phase=0,diag=True):
    groups,km2,x,y,n=runs_by_id(phase,diag)
    rows=[]
    for i,(j,runs) in enumerate(groups.items()):
        z=describe(runs,x,y)
        rows.append(dict(id=f'B{i+1:04d}',code=j,km2=km2[j],**z))
    q=pd.DataFrame(rows)
    if phase==0 and diag:neighbors(q)
    q.to_csv(HOME/f'voids_{phase}_{8 if diag else 4}.csv',index=False,float_format='%.7f')
    rows=[dict(phase=phase,rule=8 if diag else 4,min_radius_m='all',n=n,km2=km2[1:].sum(),core_km2=None)]
    for v in (0,25,50,100,150,200,300):
        s=q[q.rad_m>=v] if v else q
        rows.append(dict(phase=phase,rule=8 if diag else 4,min_radius_m=v,n=len(s),km2=s.km2.sum(),core_km2=s[f'core_{v}m_km2'].sum() if v else np.nan))
    a=pd.DataFrame(rows)
    print(a.round(4).to_string(index=False),flush=True)
    a.to_csv(HOME/f'void_summary_{phase}_{8 if diag else 4}.csv',index=False,float_format='%.7f')
    return q
def table(phase=0,diag=True):return pd.read_csv(HOME/f'voids_{phase}_{8 if diag else 4}.csv')
def sensitivity():
    q=table()
    screen=q.query('rad_m>=45').copy()
    # Connect each center to the containing component in each alternative, not just the closest centroid.
    for phase,diag,suffix in [(0,False,'four'),(1,True,'sw'),(2,True,'ne')]:
        g,km,x,y,_=runs_by_id(phase,diag)
        alt=table(phase,diag).set_index('code')
        a=sorted(g)
        r=np.concatenate([g[j] for j in a])
        ids=np.repeat(a,[len(g[j]) for j in a])
        order=np.argsort(r[:,0],kind='stable')
        t=r[order];codes=ids[order]
        mapped=[]
        for p in screen.itertuples():
            i=round((p.x-x[0])/step);j=round((y[0]-p.y)/step)
            l,u=np.searchsorted(t[:,0],[j,j+1])
            hit=codes[l:u][(t[l:u,1]<=i)&(t[l:u,2]>=i)]
            mapped.append(int(hit[0]) if len(hit) else -1)
        m=alt.reindex(mapped)
        for c in ('id','km2','rad_m','core_100m_km2'):
            screen[c+'_'+suffix]=m[c].to_numpy()
    cols=[c for c in screen if c.startswith('rad_m')]
    screen['min_radius_m']=screen[cols].fillna(0).min(axis=1)
    screen['max_radius_m']=screen[cols].max(axis=1)
    screen.to_csv(HOME/'void_sensitivity.csv',index=False,float_format='%.7f')
    print(screen.query('min_radius_m>=140')[['id','x','y','km2','min_radius_m','max_radius_m','pink','arc_40000_nm','OI18_km','ship25_area_km']].round(4).to_string(index=False))
if __name__=='__main__':
    for job in sys.argv[1:] or ['0','four','1','2','sens']:
        if job=='sens':sensitivity()
        elif job=='four':process(0,False)
        else:process(int(job))
