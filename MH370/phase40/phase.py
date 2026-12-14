"""Can the background predict the relative phase of a straight wave at the target?"""
from shape import *
def estimate(e,n,z,theta,length):
    # Plane trend and one prescribed wave. Condition the harmonic terms on the loss of a plane.
    u=(np.sin(np.deg2rad(theta))*e+np.cos(np.deg2rad(theta))*n)*2*np.pi/length
    b=np.column_stack([np.ones(len(u)),e/120,n/120])
    h=np.column_stack([np.cos(u),np.sin(u)])
    w=np.column_stack([z,h])
    p=w-b@np.linalg.solve(b.T@b,b.T@w)
    a=p[:,-2:];v=p[:,:2]
    lam=np.linalg.eigvalsh(a.T@a)/len(a)
    c=np.linalg.solve(a.T@a,a.T@v)
    mag=np.hypot(*c)
    ph=np.arctan2(c[1],c[0])
    var=np.sum((a@c)**2,axis=0)/np.sum(v*v,axis=0)
    sigma=np.sqrt(np.mean(v*v,axis=0))
    # Repeat with a known injected sinusoidal signal at the center of the hole. Linearity is exact.
    ph0=1.25
    inj=c+np.array([[np.cos(ph0)],[np.sin(ph0)]])*.25*sigma[None,:]
    err=np.arccos(np.cos(np.arctan2(inj[1],inj[0])-ph0))
    return dict(count=len(e),coverage=lam[0],other=lam[1]),[dict(angle=np.degrees(ph[j]),R2=var[j],amplitude=mag[j],
                                 relative=mag[j]/sigma[j],injected_error=np.degrees(err[j])) for j in range(2)]
def run():
    p=pd.read_csv(HERE.parent/'phase37'/'profiles.csv.gz')
    ui=pd.read_csv(HERE.parent/'phase39'/'zoom.csv').set_index('figure')
    rows=[]
    for v in p.query("source=='target' and inner==3 and outer==10 and aspect=='angular'").itertuples():
        num=v.figure
        if ui.loc[num].yellow>10:continue
        sx,sy=scale(num)
        x0,y0=int(v.x),int(v.y)
        a=lum(photo(num))
        g=cv2.GaussianBlur(a,(0,0),sigmaX=1.7/sx,sigmaY=1.7/sy)
        hi=cv2.GaussianBlur(np.abs(a-g),(0,0),sigmaX=1.7/sx,sigmaY=1.7/sy)
        b=background(num)[1]
        mask=cv2.erode(b.astype('u1'),np.ones((25,25),'u1'))>0
        # Deterministic sub-sampling. ~1.5 metres per sample, many per wavelength.
        j,i=np.where(mask[1::3,1::3])
        i=i*3+1;j=j*3+1
        e=(i-x0)*sx;n=(y0-j)*sy
        ok=(np.hypot(e,n)>=25)&(np.hypot(e,n)<=120)
        t=np.column_stack([g[j,i],hi[j,i]]).astype(float)
        t=np.clip(t,*np.percentile(t[ok],[2,98],axis=0))
        for band in range(4):
            r=wave().loc[(num,band)]
            if not r.wavelength>0:continue
            for name,cond in [('full',ok),('west',ok&(e<0)),('east',ok&(e>=0))]:
                if cond.sum()<100:continue
                details,result=estimate(e[cond],n[cond],t[cond],r.to,r.wavelength)
                for kind,v0 in zip(['light','rough'],result):
                    rows.append(dict(figure=num,scene=v.scene,obj=v.obj,rating=v.rating,k=band,wavelength=r.wavelength,
                                     subset=name,kind=kind,**details,**v0))
    q=pd.DataFrame(rows)
    q.to_csv(HERE/'harmonic.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    data=[]
    for group,x in [('all',q),('P4',q[q.scene==4]),('P4_5',q[(q.scene==4)&(q.rating==5)]),('omit',q[~q.figure.isin([61,62,63,69,71])])]:
        for (band,kind),data0 in x.groupby(['k','kind']):
            tabs=[data0[data0.subset==s].set_index('figure') for s in ('full','west','east')]
            a,b,c=tabs
            z0=np.exp(1j*np.deg2rad(a.angle))
            shared=b.index.intersection(c.index)
            z=np.cos(np.deg2rad((b.angle-c.angle).loc[shared]))
            data.append(dict(group=group,k=band,kind=kind,n=len(a),eig=a.coverage.median(),fit=a.R2.median(),
                    halves=len(shared),halves_c=z.mean(),halves_in45=np.sum(z>np.sqrt(.5)),
                    coherence=abs(z0.mean()),positive=z0.mean().real,phase=np.angle(z0.mean(),deg=True),
                    inject_med=a.injected_error.median(),inject_45=(a.injected_error<45).mean()))
    a=pd.DataFrame(data);a.to_csv(HERE/'phasecheck.csv',index=False,float_format='%.7f')
    print(a.query("group in ['omit','P4_5']").round(3).to_string(index=False))
if __name__=='__main__':run()
