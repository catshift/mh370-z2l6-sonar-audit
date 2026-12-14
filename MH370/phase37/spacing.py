"""Record how much choice of centroid changes a local angular calibration."""
from ties import *
def bright(n,k):
    w=records()[n]
    if k=='window':return origin(n)
    r=im(w.xref)[w.T+3:w.B-2,w.L+3:w.R-2].astype(float)
    lum=r.mean(axis=2)
    if k=='percent':v=lum>=np.quantile(lum,.98)
    elif k=='contrast':v=np.maximum(lum-np.median(lum)-30,0)
    else:v=(lum>=float(k))
    xy=np.indices(lum.shape).reshape(2,-1)[::-1]
    return np.average(xy,axis=1,weights=v.ravel())+[w.L+3,w.T+3]
def run():
    a=pd.read_csv(HERE/'texture.csv').dropna(subset=['udeg'])
    out=[];z=[]
    for method in ['window','contrast','percent','120','140','160','180']:
        data=[]
        for t in a.itertuples():
            delta=bright(t.b,method)-bright(t.a,method)-np.array([t.dx,t.dy])
            obs=np.array([t.printed_x,t.printed_y])
            data.append(dict(method=method,a=t.a,b=t.b,dx=delta[0],dy=delta[1],px=obs[0],py=obs[1],
                        assumed4=np.linalg.norm(delta-obs/4),assumed5=np.linalg.norm(delta-obs/5),
                        spacing=np.linalg.norm(obs)/np.linalg.norm(delta)))
        out+=data
        d=pd.DataFrame(data)
        for pair,v in [('all',d),('group1',d[d.a<68]),('group2',d[d.a>=68]),('disjoint',d[d.a.isin([60,62,68,70])&(d.b==d.a+1)])]:
            u=v[['dx','dy']].values;o=v[['px','py']].values
            step=(u*o).sum()/(u*u).sum()
            xy=(u*o).sum(axis=0)/(u*u).sum(axis=0)
            z.append(dict(method=method,group=pair,n=len(v),step=step,stepX=xy[0],stepY=xy[1],
                 rmse4=np.sqrt(np.mean(v.assumed4**2)),rmse5=np.sqrt(np.mean(v.assumed5**2)),
                 fit=np.sqrt(np.mean(np.sum((u-o/step)**2,axis=1)))))
    q=pd.DataFrame(z)
    pd.DataFrame(out).to_csv(HERE/'centroids.csv',index=False,float_format='%.9f')
    q.to_csv(HERE/'spacing.csv',index=False,float_format='%.9f')
    print(q.query("group=='all' or method=='contrast'").round(4).to_string(index=False))
    b=pd.read_csv(HERE/'scales.csv')
    p=b.reported/b.pixels
    print((abs(p-.25)<=.01).sum(),b.loc[abs(p-.25)>.01,['scene','object','pixels','reported']].to_string(index=False))
if __name__=='__main__':run()
