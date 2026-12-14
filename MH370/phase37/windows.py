"""Locate the red annotation and screen dialogs. Match zoom cutouts to the native display for verification."""
from plates import *
def identify(a,template):
    # Shared Windows title text used only to mask the two dialogs.
    gray=cv2.cvtColor(a,cv2.COLOR_RGB2GRAY)
    out={}
    for k,ref in enumerate(template):
        r=cv2.matchTemplate(gray,ref,cv2.TM_CCOEFF_NORMED)
        if not k:r[:,gray.shape[1]//2:]=0
        else:r[:,:gray.shape[1]//2]=0
        _,best,_,(x,y)=cv2.minMaxLoc(r)
        out['title%d'%k]=best
        out['x%d'%k]=x-5;out['y%d'%k]=y-5
    return out
def mask(a):
    # Red annotations have little saturation after JPEG compression. A clear four-sided edge is required.
    r,g,b=a.astype(float).transpose(2,0,1)
    x=(r-np.maximum(g,b))
    return x
def rectangle(a):
    h,w=a.shape[:2]
    red=mask(a)
    left=int(.30*w)
    right=int(.70*w)
    top=0
    t=red[:,left:right]
    v=np.maximum(t-13,0).clip(0,110)
    # Use 1px-thick segments followed by an exhaustive scan over likely GUI overlay dimensions.
    s=0;best=None
    def peaks(v):
        maxima=np.flatnonzero(v==cv2.dilate(v.astype('f4')[:,None],np.ones((5,1),'u1')).ravel())
        return maxima[np.argsort(-v[maxima])[:15]]
    x=peaks(v.astype('f4').sum(axis=0));y=peaks(v.astype('f4').sum(axis=1))
    for i in x:
        for j in x[(x-i>32)&(x-i<152)]:
            for p in y:
                for q in y[(y-p>32)&(y-p<152)]:
                    a0=v[p:q,i].mean();b0=v[p:q,j].mean()
                    c=v[p,i:j].mean();d=v[q,i:j].mean()
                    score=(a0+b0+c+d)/8+.5*min(a0,b0,c,d)
                    if score>s:
                        best=(i,p,j,q);s=score
    if best is None:return dict(red=0,L=-1,T=-1,R=-1,B=-1)
    i,p,j,q=best
    return dict(red=s,L=i+left,T=p,R=j+left,B=q)
@lru_cache()
def template():
    a=cv2.cvtColor(im(286),cv2.COLOR_RGB2GRAY)
    return [a[57:82,33:121],a[46:71,594:682]]
def measure():
    a=getlist()
    data=[]
    for row in a.itertuples():
        z=im(row.xref)
        record=dict(figure=row.figure,**identify(z,template()),**rectangle(z))
        data.append(record)
    q=pd.DataFrame(data)
    q['w']=q.R-q.L;q['h']=q.B-q['T']
    q=q.merge(a[['figure','scene','object','width','height','xref']],on='figure')
    q.to_csv(HERE/'windows.csv',index=False,float_format='%.7f')
    print(q[['red','title0','title1','w','h']].describe().round(2))
    print(q.query('red<20 or title0<.5 or title1<.5 or w<40')[['figure','red','title0','title1','L','T','w','h']].round(2).head(16).to_string(index=False))
if __name__=='__main__':measure()
