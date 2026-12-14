"""Locate two historical comparison plots by masking the source and matching surrounding noise."""
from scene import *
from hashlib import sha256
from scipy.ndimage import gaussian_filter
PLATE=CACHE/'sources'/'earlier-nights.jpg'
TWO='npp_d20140302_t2027140_e2032543_b12151'
SIX='npp_d20140306_t1905514_e1911318_b12207'
ENV={TWO:(392,441.,12.,(78.,5.,92.8,17.8),336.,412.),SIX:(1223,441.,18.,(103.,12.2,114.,24.),1181.,456.)}
LAYERS=['rad','sample','flag']
def make_template(tag,lat=None):
    cx,cy,y0,_,_,_=ENV[tag]
    if lat is None:lat=y0
    # The plots span 40 km in 700 px. Mask the labeled central point and all colored annotations.
    p=cv2.imread(str(PLATE))
    assert p.shape[:2]==(860,1600) or 850<=p.shape[0]<=870
    i,j=np.mgrid[-37:38,-37:38].astype('f')
    dy=i*110.65/240;dx=j*(111.32/240*np.cos(np.deg2rad(lat)))
    u,v=(cx+dx*17.5).astype('f'),(cy+dy*17.5).astype('f')
    m=(np.hypot(dx,dy)>=8)&(abs(dy)<16)&(abs(dx)<16)
    colored=((np.ptp(p.astype('i'),axis=2)>12)|(p.max(2)>100)).astype('u1')
    color=cv2.dilate(colored,np.ones((13,13),'u1'))
    m&=cv2.remap(color,u,v,cv2.INTER_NEAREST)==0
    gray=cv2.cvtColor(p,cv2.COLOR_BGR2GRAY).astype('f')
    a=cv2.remap(gray,u,v,cv2.INTER_LINEAR)
    m=m.astype('f')
    a=(a-(a*m).sum()/m.sum())*m
    return a/np.linalg.norm(a),m
def match(d,tag):
    # Masked normalized cross-correlation by translation. Clip strong outliers and remove slow gradients.
    a,m=make_template(tag)
    img=np.clip(d['rad'],-.5,.7)
    # A sliding high-pass filter can leak information if it reaches into the held-out center.
    # Keep radiances unfiltered. Only the pixels selected by m contribute.
    def corr(x,t):return cv2.matchTemplate(x,t,cv2.TM_CCORR)
    s=corr(img,a)
    std=np.sqrt(np.maximum(corr(img*img,m)-corr(img,m)**2/m.sum(),0.))
    good=(std>1.)&(corr(d['valid'].astype('f'),m)>m.sum()*.99)
    score=s/np.maximum(1.,std)
    score[~good]=-2
    hh,ww=a.shape[0]//2,a.shape[1]//2
    i,j=np.where((cv2.dilate(score,np.ones((61,61),'u1'))==score)&good)
    order=np.argsort(-score[i,j],kind='stable')[:12]
    i,j=i[order]+hh,j[order]+ww
    rows=pd.DataFrame(dict(template=tag,row=i+d['off'][0],col=j+d['off'][1],map_x=d['x'][j],map_y=d['y'][i],
         corr=score[i-hh,j-ww],placements=good.sum(),template_cells=m.sum()))
    return rows
def predict(row,tag):
    cx,cy,_,_,u,v=ENV[tag]
    y=row.map_y-(v-cy)/17.5/110.65
    x=row.map_x+(u-cx)/17.5/(111.32*np.cos(np.deg2rad(y)))
    return x,y
def runmain():
    print(sha256(PLATE.read_bytes()).hexdigest())
    frames=[]
    for key in ENV:
        b=ENV[key][3]
        d=read(key,b,LAYERS)
        for tag in ENV:
            q=match(d,tag)
            q['pass_id']=key
            print(q.head(3).to_string(index=False),flush=True)
            frames.append(q)
    a=pd.concat(frames,ignore_index=True)
    csv_out=[]
    for r in a.itertuples():
        x,y=predict(r,r.template)
        csv_out.append(dict(guess_x=x,guess_y=y))
    store_csv(pd.concat([a,pd.DataFrame(csv_out)],axis=1),'registration.csv')
    store_csv(pd.concat([manifest(k,LAYERS) for k in ENV],ignore_index=True),'positive_sources.csv')
if __name__=='__main__':runmain()
