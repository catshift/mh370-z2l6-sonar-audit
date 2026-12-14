"""Compare non-negative centroid offsets against lag correlation and geometric perturbations."""
from channels import *
def offset(z,r,bg):
    y,x=np.mgrid[-15:16,-15:16]
    rr=np.hypot(x,y)
    g=lum(z)
    c=chroma(z)
    L=np.log((z[:,:,2].astype(float)+5)/(z[:,:,0].astype(float)+5))
    def centroid(v,q):
        w=np.maximum(v-q,0)*(rr<=r)
        return np.array([(w*x).sum(),(w*y).sum()])/max(w.sum(),1e-6)
    ou={}
    for key,v in [('lum',g),('br',c),('log',L)]:
        k=v[rr>=13]
        m=np.median(k)
        mad=np.median(np.abs(k-m))/.67449
        pos=centroid(v,m+bg*mad)
        if key=='lum':ref=pos
        ou[key+'_x'],ou[key+'_y']=pos-ref
        ou[key+'_avg']=np.mean(v[rr<5])-m
    return ou
def run():
    rows=[]
    for d,src,z,keep in chips():
        for r in (8,12,14):
            for k in (0,1):
                row=offset(z,r,k)
                rows.append(dict(**d,source=src,clean=keep,r=r,k=k,**row))
    a=pd.DataFrame(rows)
    a.to_csv(HERE/'moments.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    b=a.query("r==12 and k==0 and scene==4 and source=='target'").set_index('figure')
    print(b.query('rating==5')[['br_x','br_y','log_x','log_y']].round(2).to_string())
    p=a.query('scene==4 and r==12 and k==0').copy()
    p['west']=p.br_x<0
    print(p.groupby(['source','rating'])[['west','br_x','br_y','log_x','log_y']].mean().round(2).to_string())
    print('P4',a.query("scene==4 and source=='target'").groupby(['r','k'])[['br_x','br_y','log_x','log_y']].mean().round(2).to_string())
if __name__=='__main__':run()
