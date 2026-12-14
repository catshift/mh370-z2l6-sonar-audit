"""Colour-disparity diagnostics. These are display statistics, not MS or PAN pixels."""
from zoom import *
def chips():
    p=pd.read_csv(HERE.parent/'phase37'/'profiles.csv.gz')
    q=pd.read_csv(HERE/'zoom.csv').set_index('figure')
    for v in p.query("inner==3 and outer==10 and aspect=='angular' and source in ['target','match','ratio']").itertuples():
        n=v.figure
        row=q.loc[n]
        x,y=int(v.x),int(v.y)
        chip=photo(n)[y-15:y+16,x-15:x+16]
        mask=background(n)[0 if v.source=='target' else 1][y-15:y+16,x-15:x+16]
        d=dict(figure=n,scene=v.scene,obj=v.obj,rating=v.rating,ui=bool(row.yellow>10),contrast=v.contrast)
        yield d,v.source,chip,bool(mask.all())
        if v.source!='target':continue
        i=int(row.zx+4*(x-row.x));j=int(row.zy+4*(y-row.y))
        z=reduced(n,i,j)[3:-3,3:-3]
        yield d,'zoom',z,bool(mask.all())
def measure(a,r=10):
    assert a.shape==(31,31,3)
    z=a.astype('f4')
    y,x=np.ogrid[-15:16,-15:16]
    R=np.hypot(x,y)
    valid=R<=r
    def blur(v,sigma):return cv2.GaussianBlur(v,(0,0),sigmaX=sigma)
    g=lum(z)
    # Smooth the achromatic signal more to match the lower effective resolution of colour.
    light=blur(g,1.6)
    c=z[:,:,2]-z[:,:,0]
    rel=np.log((z[:,:,2]+5)/(z[:,:,0]+5))
    view=light[valid].astype(float)
    view-=view.mean();view/=max(.001,np.linalg.norm(view))
    def extract(h):
        m=blur(h,1.0)
        ii,jj=np.where(valid)
        t=np.lib.stride_tricks.sliding_window_view(m,(9,9))[ii-4,jj-4]
        t=t.reshape(len(ii),-1).astype(float)
        t-=t.mean(axis=0)
        a=((view@t)/np.maximum(np.linalg.norm(t,axis=0),.001)).reshape(9,9)
        j,i=np.unravel_index(np.argmax(a),a.shape)
        def adjust(w):
            left,center,right=w
            return .5*(right-left)/max(1e-8,2*center-left-right)
        dx=i-4+(adjust(a[j,i-1:i+2]) if 0<i<8 else 0)
        dy=j-4+(adjust(a[j-1:j+2,i]) if 0<j<8 else 0)
        return dict(dx=dx,dy=dy,peak=a[j,i],zero=a[4,4],boundary=max(abs(dx),abs(dy))>=4,
                    strength=np.mean(h[R<5])-np.median(h[R>=12]))
    out=dict(clip=((z.min(axis=2)<=3)|(z.max(axis=2)>=252))[valid].mean(),
             clip_hi=(z.max(axis=2)[valid]>=252).mean())
    for k,h in [('br',c),('log',rel),('bg',z[:,:,2]-z[:,:,1])]:
        out.update({k+'_'+f:v for f,v in extract(h).items()})
    return out
def run():
    rows=[]
    for d,src,a,keep in chips():
        rows.append(dict(**d,source=src,clean=keep,**measure(a)))
    t=pd.DataFrame(rows)
    t.to_csv(HERE/'channels.csv',index=False,float_format='%.8f')
    a=t.query("scene==4 and source=='target'").set_index('figure')
    b=t.query("scene==4 and source=='zoom'").set_index('figure')
    print(a.query('rating==5')[['clip_hi','br_strength','br_peak','br_dx','br_dy','log_peak','log_dx','log_dy']].round(2).to_string())
    print('P4: median target vs zoom',np.median(np.hypot(a.br_dx-b.br_dx,a.br_dy-b.br_dy)))
    print('P4: median difference vs log',np.median(np.hypot(a.br_dx-a.log_dx,a.br_dy-a.log_dy)))
    print(t.query('scene==4').groupby(['source','rating'])[['br_dx','br_dy','br_strength','br_peak','br_boundary','log_dx','log_dy','clip_hi']].mean().round(2))
if __name__=='__main__':run()
