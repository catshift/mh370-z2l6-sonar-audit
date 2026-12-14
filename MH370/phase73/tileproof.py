"""Open routes on the unresampled display grid. Unknown tile = wall / empty in turn."""
from mesh import *
import re,cv2
def envelope():
    x,y=px(np.array([85.,96.4]),np.array([-32.6,-40.2]))
    return x[0]//256-1,x[1]//256+1,y[0]//256-1,y[1]//256+1
def frame(tiles,mode='numeric'):
    a,b,c,d=envelope()
    z=np.full(((d-c+1)*256,(b-a+1)*256),2,np.uint8)
    for t in tiles:
        j,i=map(int,re.fullmatch(r'L10R(\d+)C(\d+).png',t).groups())
        if not a<=i<=b or not c<=j<=d:continue
        r=(j-c)*256;l=(i-a)*256
        z[r:r+256,l:l+256]=image(i,j,mode)
    u,v=px(np.array([85.,96.4]),np.array([-32.6,-40.2]))
    return z[v[0]-c*256-1:v[1]-c*256+2,u[0]-a*256-1:u[1]-a*256+2],u[0]-1,v[0]-1
def exterior(z,rule,wall):
    q=np.pad((z>0 if wall else z==1).astype('u1'),1)
    cv2.floodFill(q,None,(0,0),3,flags=rule)
    return q[1:-1,1:-1]==3
def sample(z,a,b,g):
    i,j=px(g.x.to_numpy(),g.y.to_numpy())
    return z[j-b,i-a]
def audit():
    t=pd.read_csv(P73.parent/'phase72'/'tiles.csv')
    bins=pd.read_csv(P73/'bins.csv.gz')
    rows=[]
    for mode in ['numeric','alpha']:
        z,a,b=frame(t.tile,mode)
        k=sample(z,a,b,bins)
        assert (k<2).all()
        if mode=='numeric':assert k.sum()==0
        else:assert np.array_equal(k,bins.alpha)
        for rule in [4,8]:
            lower=sample(exterior(z,rule,True),a,b,bins)
            upper=sample(exterior(z,rule,False),a,b,bins)
            assert (upper>=lower).all()
            g=bins.assign(known=lower*bins.a,possible=upper*bins.a,filled=k*bins.a,ambiguous=(upper&~lower)*bins.a,shut=(1-k-upper)*bins.a)
            v=g.groupby('name')[['known','possible','filled','ambiguous','shut']].sum()
            print(mode,rule,v.sum().round(3).to_dict(),flush=True)
            if mode=='numeric' and rule==4:print(v.round(3).to_string(),flush=True)
            rows.append(v.assign(mode=mode,rule=rule))
    pd.concat(rows).to_csv(P73/'display.csv',float_format='%.8f')
if __name__=='__main__':audit()
