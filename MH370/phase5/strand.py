"""Known GDP grounding events, selected by ending status, ending date and independent shoreline distance."""
from engine import *
from buoy_validation import data,tracks,periods
from coasts import W,S
from scipy.spatial import cKDTree
import cv2
def cart(x,y):
    a,b=np.deg2rad(x),np.deg2rad(y)
    return 6371*np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
def shore_ref(m):
    v=m.land
    scale=int(m.cfg[24])
    coast=(v>0).astype('u1')
    coast-=cv2.erode(coast,np.ones((3,3),'u1'))
    iy,ix=coast.nonzero()
    x=W+(ix+.5)/scale;y=S+(iy+.5)/scale
    code=v[iy,ix]
    return cKDTree(cart(x,y)),code
def events(m):
    tree,codes=shore_ref(m)
    result=[];rows=[]
    for a in tracks(data()):
        uid,t,x,y,loss,status,end,cause=a[-1]
        if cause!=1 or abs(end-t)>1. or t>=m.end:continue
        km,idx=tree.query(cart([x],[y]))
        pos=(29<=x<=119.9 and -50<=y<=-3.2)
        event=dict(id=int(uid),day=t,x=x,y=y,loss=loss,flag=status,coast_km=km[0],coastcode=codes[idx[0]],in_bounds=pos,
                   section='early' if t<511 else 'late')
        result.append(event)
        if km[0]>50 or not pos:continue
        for dt in [7,30,90,180]:
            z=dt*4+1
            if len(a)<z or t-a[-z,1]!=dt:continue
            j=a[-z]
            if not (29<j[2]<119.9 and -50<j[3]<-3.2):continue
            if status!=j[5] or (status==0 and j[1]<=loss+1) or (status==1 and t>=loss-1):continue
            rows.append(dict(**event,x0=j[2],y0=j[3],t0=j[1],days=dt,static=hav(x,y,j[2],j[3])))
    p=pd.DataFrame(result)
    p.to_csv(HOME/('stranding_catalog_'+m.phase+'.csv'),index=False,float_format='%.6f')
    print('all grounding reports',len(p),'in bounds within 50',len(p.query('coast_km<=50 and in_bounds')))
    return pd.DataFrame(rows)
def simulate(m,events,n=512):
    out=[]
    for dt,q in events.groupby('days'):
        ids=np.repeat(np.arange(len(q)),n)
        x,y,t,xe,ye=[q[k].to_numpy()[ids] for k in ['x0','y0','t0','x','y']]
        for model in ('current','wind012','stokes'):
            p=params(x,y,t,model,K=300)
            # Deterministic noise per buoy replicate across models and field updates.
            p[:,12]=(q.id.to_numpy()[ids]%1000000000)*10000+np.arange(len(p))%n
            e,g=m.positions(p,dt,h=.25,stride=1,first=max(0,(dt-20)*4),seed=14092015)
            dist=hav(e[:,0],e[:,1],xe,ye)
            dd=np.fmin.reduce(hav(g[:,:,0],g[:,:,1],xe,ye),axis=0)
            best=np.fmin(dd,dist)
            land=e[:,3]>0
            num=lambda k:np.mean(k.reshape(-1,n),axis=1)
            med=lambda k:np.median(k.reshape(-1,n),axis=1)
            z=q.copy()
            z['model']=model
            z['ensemble_n']=n
            z['land_p']=num(land)
            z['exit_p']=num(e[:,3]<0)
            z['touch50']=num(land&(dist<=50))
            z['touch150']=num(land&(dist<=150))
            z['median_min']=med(best)
            z['median_end']=med(dist)
            z['near50']=num(best<=50)
            z['near150']=num(best<=150)
            z['center_error']=hav(med(e[:,0]),med(e[:,1]),z.x,z.y)
            z['median_east']=med(e[:,0])
            z['median_north']=med(e[:,1])
            out.append(z)
    return pd.concat(out,ignore_index=True)
def run(phase):
    m=Engine(phase)
    f=simulate(m,events(m),512)
    f.to_csv(HOME/('stranding_'+phase+'.csv'),index=False,float_format='%.7f')
    part=f.query('flag==0')
    out=part.groupby(['days','model']).agg(n=('id','size'),truth_displacement=('static','median'),center_med=('center_error','median'),
       mean_land=('land_p','mean'),mean_touch50=('touch50','mean'),mean_touch150=('touch150','mean'),
       touch150_positive=('touch150',lambda a:(a>0).sum()),mean_near150=('near150','mean'),median_touch150=('touch150','median'))
    out.to_csv(HOME/('stranding_summary_'+phase+'.csv'),float_format='%.6f')
    print(out.round(3).to_string())
    print(f.query('id in (109201,101656,133652) and days==30')[['id','model','day','coast_km','static','center_error','touch50','touch150','near150']].round(3).to_string(index=False))
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'pilot')
