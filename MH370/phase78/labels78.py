"""Read the legend in color-difference space and test ambiguous or obstructed labels."""
from reverse import *
KEYS={'equipment':(944,950,1008,985),'offtrack':(944,1071,1008,1107),'shadow':(944,1030,1008,1067),
      'avoid':(944,990,1008,1026),'low':(944,775,1008,828)}
def angle(z):
    r,g,b=z.T
    return np.rad2deg(np.arctan2(b-g,r-g))
def legends():
    result=[]
    for k,(x,y,w,h) in KEYS.items():
        a=pic()[y:h,x:w].reshape(-1,3)
        strength=np.ptp(a,axis=1)
        for p in (90.,95.,98.):
            sample=a[strength>=np.percentile(strength,p)]
            ang=angle(sample)
            result.append(dict(label=k,p=p,n=len(sample),r=sample[:,0].mean(),g=sample[:,1].mean(),b=sample[:,2].mean(),
                 med=np.median(ang),lo=np.percentile(ang,10),hi=np.percentile(ang,90)))
    return pd.DataFrame(result)
def positions():
    q,large=control()
    g=pd.read_csv(ROOT/'phase6'/'review_markers.csv').tail(16).copy()
    g['source']=np.where(g.id.str.startswith('P'),'2022new','2022old')
    ref=large[['x','y','id']].copy().assign(source='void')
    p=pd.concat([ref,g[['x','y','id','source','kind']]],ignore_index=True)
    return p
def test():
    a=legends()
    a.to_csv(P78/'legend.csv',index=False,float_format='%.6f')
    print(a.query('p==95.').round(1).to_string(index=False))
    p=positions()
    lon,lat=p.x.to_numpy(),p.y.to_numpy()
    u,v=uv(lon,lat)
    f=frames()
    clr=pic()
    r,g,b=clr.transpose(2,0,1)
    # compare samples at tick position + independent GA arc offset estimate, and +/-0.8 pixel translations
    k=8
    dx=np.r_[0.,.34,.8*np.cos(np.arange(k)*2*np.pi/k)]
    dy=np.r_[0.,.34,.8*np.sin(np.arange(k)*2*np.pi/k)]
    rows=[]
    for style in ('ellipsoid','sphere','quad'):
        for mode in ('pixel','manual','high'):
            a1,a2=uv(lon,lat,style,mode)
            for j in range(k+2):
                X=a1+dx[j];Y=a2+dy[j]
                col=np.stack([sample(z,X,Y) for z in [r,g,b]],axis=-1)
                h=angle(col)
                s=np.minimum(col[:,0],col[:,2])-col[:,1]
                rows.append(pd.DataFrame(dict(id=p.id,style=style,tick=mode,du=dx[j],dv=dy[j],x=X,y=Y,
                   angle=h,purple=s,equip_like=(s>=60)&(h<45),off_like=(s>=60)&(h>=45),strong=s>=60,
                   r=col[:,0],g=col[:,1],b=col[:,2])))
    w=pd.concat(rows)
    w.to_csv(P78/'readings.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    m=w[(w.du==0)&(w['style']=='ellipsoid')&(w.tick=='pixel')].set_index('id')
    p['u']=u;p['v']=v;p['mask']=sample(f['mask'],u,v)
    for name in ['r','g','b','angle','purple']:
        p[name]=p.id.map(m[name])
    for name in ['strong','equip_like','off_like']:
        p[name]=p.id.map(w.groupby('id')[name].mean())
    s=pd.read_csv(P78/'marks.csv').query('keep & level==60')
    d,idx=cKDTree(s[['uc','vc']]).query(np.c_[u,v])
    p['tag']=s.tag.to_numpy()[idx];p['centroid']=d;p['peak_colour']=s.angle.to_numpy()[idx]
    p.to_csv(P78/'attribution.csv',index=False,float_format='%.6f')
    print(p[p.id.isin(['B0006','B0007','B0011','B0013','B0050','B0025','B0086','B0102','M04','M03','M05','P06','P07'])][['id','r','g','b','angle','purple','strong','equip_like','off_like','tag','centroid']].round(3).to_string(index=False))
    # Counterexample for angular classification: mix neutral coverage with actual legend hues.
    L=a.query('p==95.').set_index('label')[['r','g','b']]
    out=[]
    from scipy.optimize import nnls
    for aa in p.itertuples():
        if aa.purple<20:continue
        def diff(z):return np.array([z[0]-z[1],z[2]-z[1]])
        c=diff([aa.r,aa.g,aa.b])
        for s1,s2 in [('equipment','shadow'),('offtrack','avoid'),('equipment','avoid'),('offtrack','shadow')]:
            coeff,err=nnls(np.stack([diff(L.loc[k].to_numpy()) for k in [s1,s2]]).T,c)
            out.append(dict(id=aa.id,main=s1,other=s2,A=coeff[0],B=coeff[1],grey=1.-coeff.sum(),error=err))
    pd.DataFrame(out).to_csv(P78/'mix.csv',index=False,float_format='%.6f')
if __name__=='__main__':test()
