"""Decompose the remaining display blanks without replacing them by navigation or sonar coverage."""
from pathlib import Path
import sys
P66=Path(__file__).resolve().parent
sys.path.insert(0,str(P66.parent/'phase35'))
from bounds import *
from scipy.ndimage import label
def run():
    g=dict(np.load(P66.parent/'phase65'/'.cache'/'grid.npz'))
    row,col=g['j'],g['i']
    f,o=principal()
    inmap=o[row,col]&(g['y']< -33)
    alt=[v[row,col] for c,b,v,ok in cover(18)]
    paint=np.mean(np.stack(alt),axis=0)
    assert np.array_equal(g['chart'],np.where(inmap,f[row,col],g['trace']))
    out=[];pts=[];groups=[]
    for name in ['narrow','either','narrow2','either2','wide','relaxed']:
        turns=np.load(P66.parent/'phase65'/'.cache'/(name+'.npz'))['mask']
        for angle,k in [(30,1),(60,2),(90,3),(180,5)]:
            possible=turns[k]
            for ship in [False,True]:
                t=possible&~g['old']&~g['chart']
                if ship:t&=~g['ships']
                img=np.zeros_like(m.X,bool)
                img[row[t],col[t]]=True
                cc,n=label(img,np.ones((3,3)))
                hist=np.bincount(cc[img],weights=m.A[img],minlength=n+1)
                order=np.argsort(-hist)
                info=dict(case=name,angle=angle,ships=ship)
                def one(u):
                    def ar(mask):return g['a'][mask&u].sum()
                    return dict(n=u.sum(),area=g['a'][u].sum(),inside=ar(inmap),outside=ar(~inmap),
                        other_chart=ar(g['cap']),trace=ar(g['trace']),ships_area=ar(g['ships']),
                        fine_pixels=(g['a'][u]*g['frac'][u]).sum(),alternate=ar(inmap&(paint>0)),
                        unpainted=ar((~inmap|(paint==0))&~g['cap']&~g['trace']&(g['frac']==0)))
                out.append(dict(**info,**one(t)))
                ids=cc[row,col]
                for rank,ix in enumerate(order[:12],1):
                    if not ix:continue
                    u=(ids==ix)&t
                    x=g['x'][u];y=g['y'][u];w=g['a'][u];w=w/w.sum()
                    assert np.isclose(hist[ix],g['a'][u].sum())
                    groups.append(dict(**info,rank=rank,x=w@x,y=w@y,s=y.min(),n_lat=y.max(),w=x.min(),e=x.max(),
                                 arc=w@g['arc'][u],**one(u)))
                if name in ['narrow','either'] and angle==60 and ship:
                    d=pd.DataFrame({k:v[t] for k,v in g.items()})
                    d['inside']=inmap[t];d['paint']=paint[t];d['label']=ids[t];d['case']=name
                    pts.append(d)
    a=pd.DataFrame(out);b=pd.DataFrame(groups)
    for key,tab in [('charts',a),('groups',b),('cells',pd.concat(pts,ignore_index=True))]:
        tab.to_csv(P66/(key+'.csv'),index=False,float_format='%.8f')
    print(a.query('angle==60 and ships').round(2).to_string(index=False))
    print(b.query("case=='narrow' and angle==60 and ships").head(6).round(3).to_string(index=False))
if __name__=='__main__':run()
