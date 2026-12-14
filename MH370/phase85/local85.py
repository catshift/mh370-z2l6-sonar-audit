"""Read a separate family of seven higher-scale chart grids, then read the red Z2L6 pixels.
The expected image column/row selects labelled graticule strokes, not positions for registration.
"""
from register85 import *
from scipy.ndimage import median_filter
# SW to NE by page. (top x of 3 meridians, eastern longitude of first, left y of two parallels,
# southern latitude magnitude of first, seed x+y for the printed Z2L6, central mark)
defs={
54:([145,386,628],93+50/60,[124,416],34+21/60,1040,(400,300)),
56:([220,462,703],93+59/60,[171,463],34+14/60,1025,(400,300)),
58:([105,347,589],94+5/60,[17,308],34+8/60,1040,(400,300)),
60:([206,451,696],95+13/60,[14,305],33+11/60,895,(400,298)),
62:([87,333,579],95+34/60,[107,398],32+54/60,515,(400,300)),
64:([183,429,675],95+30/60,[221,512],32+57/60,867,(402,300)),
66:([87,329,571],94+14/60,[40,331],34+1/60,890,(400,300))}
def strokes(page):
    xx,x,yy,y,_,_=defs[page]
    b,g,r=pic(page).transpose(2,0,1)
    # Only strong local blue differences. Compare to adjacent pixels to reject water fill.
    raw=b-np.maximum(g,r)
    rows=[]
    for k,lst in enumerate([xx,yy]):
        a=raw.T if k else raw
        contrast=a-.5*(np.roll(a,-3,axis=1)+np.roll(a,3,axis=1))
        for j,seed in enumerate(lst):
            # The slope across this image is only a few percent. Fit the centre line by trimming.
            z=np.arange(12,a.shape[0]-12)
            v=seed+np.arange(-23,24)
            v=v[(v>6)&(v<a.shape[1]-7)]
            total=contrast[z[:,None],v[None,:]]
            value=total.max(1)
            pos=v[np.argmax(total,axis=1)]
            ok=value>32
            for tol in [7,3,1.6,1.1]:
                slope,offset=np.polyfit(z[ok],pos[ok],1)
                ok&=abs(slope*z+offset-pos)<tol
            assert ok.sum()>120,(page,k,j,ok.sum())
            for loc in [0,a.shape[0]-1]:
                center=slope*loc+offset
                u,v=(loc,center) if k else (center,loc)
                rows.append(dict(page=page,edge='vh'[k]+str(j),u=u,v=v,axis=k,geo=-(y+j/60) if k else x+j/60,n=ok.sum()))
    return pd.DataFrame(rows)
def red(page,xy):
    b,g,r=pic(page).transpose(2,0,1)
    v,u=np.where((r-np.maximum(b,g)>23)&(r>40))
    seed=defs[page][4]
    ok=(u>8)&(u<792)&(v>8)&(v<592)&(abs(u+v-seed)<43)
    for margin in (20,9,4):
        m,z=np.polyfit(u[ok],v[ok],1)
        ok&=abs(v-m*u-z)<margin
    assert -.1<1+m<.1 and ok.sum()>220
    x,y=xy(u[ok],v[ok])
    s,c=sc(x,y)
    return pd.DataFrame(dict(page=page,s=s,c=c,u=u[ok],v=v[ok]))
def analyse():
    d0=pd.read_csv(P/'headers.csv')
    rr=[];charts=[];ticks=[]
    for page in defs:
        d=strokes(page)
        ticks.append(d)
        xy,uv,err,params=fit(d,square=True)
        plain=fit(d)[3]
        z=d0[d0.page==page-1].iloc[0]
        x,y=uv(z.x,z.y)
        u,v=defs[page][5]
        pixels=red(page,xy)
        slope,intercept=np.polyfit(pixels.u,pixels.v,1)
        side=(y-x*slope-intercept)*params[2]/np.hypot(slope,1.)
        charts.append(pixels)
        # Leave both ends of one full graticule line out.
        held=[]
        for k in d.edge.unique():
            _,back,_,_=fit(d[d.edge!=k],square=True)
            sub=d[d.edge==k]
            a,b=xy(sub.u.to_numpy(),sub.v.to_numpy())
            # Evaluate exact longitude (latitude) at latitude (longitude) from the complete fit.
            if k[0]=='v':held.extend(abs(back(sub.geo.to_numpy(),b)[0]-sub.u.to_numpy()))
            else:held.extend(abs(back(a,sub.geo.to_numpy())[1]-sub.v.to_numpy()))
        rr.append(dict(page=page,gp=z.gp,n=len(pixels),mppx=params[2],mppy=params[3],error=abs(err).max(),
              loo=max(held),free_dx=plain[2],free_dy=plain[3],holdout_mark_m=np.hypot((x-u)*params[2],(y-v)*params[3]),
              s=pixels.s.mean(),c=pixels.c.mean(),width_m=pixels.c.std()*1000,cmin=pixels.c.min(),cmax=pixels.c.max(),gp_se_m=side))
    a=pd.DataFrame(rr)
    a.to_csv(P/'local.csv',index=False,float_format='%.9f')
    pd.concat(ticks).to_csv(P/'strokes.csv',index=False,float_format='%.9f')
    print(a.round(4).to_string(index=False))
    return pd.concat(charts,ignore_index=True)
if __name__=='__main__':analyse()
