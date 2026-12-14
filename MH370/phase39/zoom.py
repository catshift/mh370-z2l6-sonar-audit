"""Register enlarged natural-colour windows. Export statistics only, not imagery."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase37'))
from profiles import records,origin,im,background,links,np,pd,cv2,lru_cache
def corr(a,b):
    return np.corrcoef(a.ravel(),b.ravel())[0,1]
def lum(a):
    return a.mean(axis=2).astype('f4')
def chroma(a):
    t=a.astype('f4')
    return t[:,:,2]-t[:,:,0]
def window(n):
    r=records()[n]
    x,y=np.floor(origin(n)).astype(int)
    return x,y
@lru_cache(maxsize=16)
def photo(n):
    return im(records()[n].xref)
def locate(n,m,side):
    x,y=window(m)
    v=photo(m)[y-18:y+19,x-18:x+19]
    k=records()[n]
    x0=max(getattr(k,'x'+str(side)),0);y0=max(getattr(k,'y'+str(side)),0)
    a=photo(n)[y0:y0+4*k.h+57,x0:x0+4*k.w+27]
    t=np.repeat(np.repeat(lum(v),4,axis=0),4,axis=1)
    p=cv2.matchTemplate(lum(a),t,cv2.TM_CCOEFF_NORMED)
    mn,r,_,(i,j)=cv2.minMaxLoc(p)
    return r,i+x0+4*18,j+y0+4*18
def reduced(n,x,y):
    z=photo(n)[y-72:y+76,x-72:x+76]
    assert z.shape==(148,148,3),(n,z.shape)
    return z.astype('f4').reshape(37,4,37,4,3).mean(axis=(1,3))
def one(n):
    r=records()[n];x,y=window(n)
    image=photo(n).astype('f4')
    v=image[y-18:y+19,x-18:x+19]
    items=[locate(n,n,s) for s in [0,1]]
    side=int(items[1][0]>items[0][0])
    score,i,j=items[side]
    rr,gg,bb=image.transpose(2,0,1)
    mask=np.ones_like(rr,bool)
    for xx,yy in [(r.x0,r.y0),(r.x1,r.y1)]:
        mask[max(0,yy-10):yy+4*r.h+65,max(0,xx-10):xx+4*r.w+25]=False
    yellow=(np.minimum(rr,gg)-bb>65)&(rr>115)&(gg>120)&mask
    d=dict(figure=n,scene=r.scene,obj=r.object,x=x,y=y,zx=i,zy=j,side=side,
           within_x=i-getattr(r,'x'+str(side))-2*r.w,within_y=j-getattr(r,'y'+str(side))-2*r.h,
           template=score,other_ncc=items[1-side][0],yellow=yellow.sum(),
           yellow_in=yellow[r.T+3:r.B-3,r.L+3:r.R-3].sum())
    z=reduced(n,i,j)
    cropped=image[j-72:j+76,i-72:i+76].reshape(37,4,37,4,3)
    alt=[reduced(n,i+dx,j+dy) for dx,dy in [(4,0),(-4,0),(0,4),(0,-4)]]
    for func,key in [(lum,'lum'),(chroma,'br')]:
        u=func(v)
        a=func(z)
        d[key+'_ncc']=corr(u,a)
        d[key+'_mae']=np.mean(abs(a-u))
        d[key+'_off']=max(corr(u,func(k)) for k in alt)
        d[key+'_sd']=np.std(u)
        d[key+'_zoom_sd']=np.std(a)
    d['within_rep_mae']=np.mean(abs(cropped-z[:,None,:,None,:]))
    # Negative controls from other scenes, matching against all possible display positions in zoom 1
    remote=[m for m,h in records().items() if h.scene!=r.scene]
    for k in range(2):
        m=remote[(n*7+11*k)%len(remote)]
        d['control_%d'%k]=m;d['control_ncc_%d'%k]=max(locate(n,m,s)[0] for s in [0,1])
    return d
def rerender():
    rows=[]
    a=pd.read_csv(HERE.parent/'phase37'/'profiles.csv.gz')
    a=a.query("inner==3 and outer==10 and aspect=='angular' and source=='target'").set_index('figure')
    for u in links().itertuples():
        for n,m,dx,dy in [(u.a,u.b,u.dx,u.dy),(u.b,u.a,-u.dx,-u.dy)]:
            x,y=int(a.loc[n].x),int(a.loc[n].y)
            i,j=x+int(dx),y+int(dy)
            b=background(m)[0]
            if min(i,j)<15 or i+15>=b.shape[1] or j+15>=b.shape[0]:continue
            sl=np.s_[j-15:j+16,i-15:i+16]
            v=photo(n)[y-15:y+16,x-15:x+16]
            z=photo(m)[sl]
            ok=b[sl]
            if ok.mean()<.50:continue
            g=dict(figure=n,other=m,x=i,y=j,fraction=ok.mean())
            for func,key in [(lum,'lum'),(chroma,'br')]:
                g[key+'_ncc']=corr(func(v)[ok],func(z)[ok])
                g[key+'_mae']=np.mean(abs(func(v)[ok]-func(z)[ok]))
            rows.append(g)
    b=pd.DataFrame(rows)
    b.to_csv(HERE/'rerender.csv',index=False,float_format='%.7f')
    print(b.round(3).to_string(index=False))
def run():
    z=pd.DataFrame([one(n) for n in records()])
    z.to_csv(HERE/'zoom.csv',index=False,float_format='%.9f')
    print(z[['within_x','within_y','template','lum_ncc','lum_off','br_ncc','br_off','control_ncc_0','control_ncc_1','within_rep_mae']].agg(['min','median','max']).round(3).to_string())
    print('luminance vs wrong object',sum(z.template>z[['control_ncc_0','control_ncc_1']].max(axis=1)))
    print('correct vs neighbour',sum(z.lum_ncc>z.lum_off),sum(z.br_ncc>z.br_off))
    print('opposite',z.loc[z.side==1,'figure'].tolist(),'yellow',z.loc[z.yellow>10,'figure'].tolist())
    rerender()
    # The one distinct body illustration has a slightly different crop.
    v=im(81)
    w=im(189)
    rows=[]
    for j in range(len(v)-len(w)+1):
        a=v[j:j+len(w)]
        rows.append(dict(dy=j,mae=np.abs(a.astype(float)-w).mean(),ncc=corr(lum(a),lum(w)),
                    edges=corr(cv2.Laplacian(lum(a),cv2.CV_32F),cv2.Laplacian(lum(w),cv2.CV_32F))))
    pd.DataFrame(rows).to_csv(HERE/'duplicate.csv',index=False,float_format='%.9f')
if __name__=='__main__':run()
