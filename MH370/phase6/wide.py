"""Exploratory, post-hoc wider Figure 34 recovery. Render no source images."""
from register import *
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
@lru_cache(None)
def templates():
    a=plate()
    A=blur(rgb_decode(a),2.35)
    cut=a[:,527:527+500,:]
    assert cut.shape==(445,500,3)
    b=cv2.cvtColor(cut,cv2.COLOR_BGR2GRAY).astype('f')
    y,x=np.indices(b.shape)
    good=(x>26)&(x<484)&(y>12)&(y<433)&((x<365)|(y<269))&((x>76)|(y<377))
    b=np.where(good,b,np.nan)
    return A,blur(b,2.35)
def data(st,p,which,R):
    if which=='A':
        r=phase1(st)
        z,e,n,step=square(r[1],p['x'],p['y'],R)
        return np.clip(z,-50,-20),e,n,step
    r=opens(st,['Tow'])['Tow']
    a=window(r,p['x'],p['y'],R=R)
    vals,ok=strength(a,'Tow')
    if ok.sum()<100:return
    z=blur(np.where(ok,vals,np.nan),1.30)[::3,::3]
    e=np.arange(0,a.shape[1],3)*5-R
    return z,e,-e,15.
def scan(p):
    out=[]
    with ExitStack() as st:
        for k,(which,A) in enumerate(zip(['A','B'],templates())):
            cells=data(st,p,which,2205)
            if cells is None:continue
            z,e,n,step=cells
            h=34 if which=='A' else 55
            ans=match(A,z,e,n,step,maxoff=1200,h=h)
            for a in ans:out.append(dict(name=p['name'],x=p['x'],y=p['y'],image=which,**a))
    return out
def results():
    inp=controls().query('origin!="museum"').to_dict('records')
    with ProcessPoolExecutor(6) as pool:
        q=pd.DataFrame([r for results in pool.map(scan,inp) for r in results])
    q['rank']=q.groupby(['image','hole_m']).ncc.rank(ascending=False,method='first').astype(int)
    q.to_csv(HOME/'plate_1200.csv',index=False,float_format='%.7f')
    print(q.query('rank<=3 or name.str.startswith("HH0009")').sort_values(['image','hole_m','rank']).round(3).to_string(index=False))
if __name__=='__main__':results()
