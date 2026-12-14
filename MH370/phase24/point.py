from context import *
import footprint as fp
from scipy.spatial import cKDTree
def target():
    q=pd.read_csv(D.parent/'phase22'/'bright.csv.gz')
    d=pa.read(sn.ID)
    t=q[q.delta==0].nsmallest(1,'km').iloc[0]
    w=t.ratio/(1+t.ratio)
    pts=dict(sheet=BASE,peak=(t.x,t.y),pair=(t.x+w*(t.x2-t.x),t.y+w*(t.y2-t.y)))
    for r in q[(q.delta!=0)&(q.last6_peak<1.15)].itertuples():
        pts[str(r.date)]=(r.x,r.y)
    rows=[]
    a,x,y=load('commercial')
    for key,(sx,sy) in pts.items():
        d0=sn.geod(sx,sy,x[None,abs(x-sx)<.1],y[abs(y-sy)<.1,None])
        for k in ['commercial','fish','all']:
            v=load(k)[0][abs(y-sy)<.1,:][:,abs(x-sx)<.1]
            raw=v.flat[d0.argmin()]
            for km in [.5,1,3,5,10]:
                z=v[d0<=km]
                rows.append(dict(location=key,x=sx,y=sy,layer=k,km=km,n=len(z),raw=raw,median=np.median(z),
                      occupied=np.mean(z>0),large=np.mean(z>1000),value=at(sx,sy,'bounded',km).item() if k=='commercial' else None))
    save(pd.DataFrame(rows),'point.csv')
    choice=d['clean']&d['dark']&d['water']
    i,j=np.where(choice)
    x0=d['x'][j];y0=d['y'][i]
    coast=sn.shore(x0,y0)
    alt=sn.geod(*BASE,x0,y0)
    cen=sn.shore(*map(np.asarray,BASE))
    masks={'R22':alt<=22,'R50':alt<=50,'R100':alt<=100,'all':choice[i,j],
            'matched':(abs(d['sample'][i,j].astype(int)-1311)<=100)&(abs(coast-cen)<=50)&d['good'][i,j]}
    a=pd.read_csv(D.parent/'phase19'/'overpass_last.csv.gz')
    for cap in [6,10]:
        b=a[a.score<=cap]
        dist=fp.near(b[['px','py']].to_numpy(),x0,y0)
        for r in [1,2,5,10,22]:masks[f'last{cap}_{r}']=dist<=r
    values=metrics(x0,y0)
    area=sn.areas(y0,d['trans'].a,d['trans'].e)
    out=[]
    for key,(sx,sy) in pts.items():
        v=metrics(sx,sy)
        for label,mask in masks.items():
            score=values[mask]
            weights=area[mask]
            wt=weights/weights.sum()
            ratios=wt@((v>score)+.5*(v==score))
            out.append(dict(location=key,mask=label,km2=weights.sum(),proxy=v[0],**dict(zip(NAMES,ratios))))
    table=pd.DataFrame(out)
    save(table,'ranks.csv')
    print(table[(table.location=='sheet')|((table['mask']=='R50')&(table.location!='sheet'))]
         [['location','mask','km2','proxy','bounded','occupied','large','truncated','fish']].round(3).to_string(index=False))
def seasonal():
    x=pd.concat([pd.read_csv(D.parent/('phase'+i)/'observed.csv.gz') for i in ('21','22')])
    dates=pd.concat([pd.read_csv(D.parent/('phase'+i)/'nights.csv') for i in ('21','22')])
    x=x.merge(dates[['id','delta']],on='delta')
    x=x[(x.delta!=0)&(x.coverage>=.8)&(x.quality=='dark')]
    x['month']=x.id.str[9:11].astype(int)
    x['march_april']=x.month.isin([3,4])
    p=x.groupby(['zone','radius','march_april']).agg(n=('delta','size'),n_strong=('strong',lambda v:(v>0).sum()),
                         peak_count=('strong','sum'),dark_area=('covered','sum')).reset_index()
    save(p,'seasons.csv')
    print(p[(p.zone=='last_any_6')&p.radius.isin([1,2,5])].to_string(index=False))
if __name__=='__main__':target();seasonal()
