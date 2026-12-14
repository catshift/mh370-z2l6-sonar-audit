"""Compare only blank/unknown masks. Neither vessel presence nor a chart pixel proves detection."""
from gate import *
from scipy.ndimage import label
def layers(d):
    common=~d['old']
    no2018=~d['chart'];empty=common&no2018
    return dict(all=np.ones(len(common),bool),peer=common&~d['cap']&~d['ships'],
          updated=empty&~d['ships'],no_ship=empty,fractional=(1-d['frac'])*no2018,
          both_full=empty&~d['ships']&~d['cap']&~d['trace']&(d['frac']==0))
def features(d,mask):
    idx=np.where(mask)[0]
    im=np.zeros((700,1200),bool)
    im[d['j'][idx],d['i'][idx]]=True
    labs,n=label(im,np.ones((3,3)))
    if n==0:return []
    k=labs[d['j'][idx],d['i'][idx]]
    areas=np.bincount(k,weights=d['a'][idx])
    out=[]
    for z in np.argsort(-areas)[:10]:
        if not z:continue
        use=idx[k==z];a=d['a'][use];w=a/a.sum()
        x=d['x'][use];y=d['y'][use];r=d['arc'][use]
        out.append(dict(rank=len(out)+1,n=len(use),km=a.sum(),x=w@x,y=w@y,s=y.min(),n_lat=y.max(),w=x.min(),e=x.max(),
               inward=r.min(),outer=r.max(),avg=w@r))
    return out
def run():
    d=grid();m=layers(d)
    summaries=[];detail=[];rad=[]
    for case in CASES:
        q=np.load(C65/(case+'.npz'))['mask']
        for nm in [25,40]:
            band=abs(d['arc'])<=nm*1.852
            for name,f in m.items():
                a=d['a']*f*band
                initial=a.sum()
                for k,angle in enumerate(TURNS):
                    p=q[k]
                    wt=a*p
                    meta=dict(case=case,nm=nm,map=name,turn=angle)
                    summaries.append(dict(**meta,base=initial,kept=wt.sum(),pct=100*wt.sum()/initial,
                          inside=wt[d['arc']<0].sum(),outside=wt[d['arc']>=0].sum()))
                    if name=='both_full' and angle in [30,60,90,180] and case in ['narrow','either','wide','height30','relaxed']:
                        for b in features(d,wt>0):detail.append({**meta,**b})
                    if nm==40 and name in ['both_full','updated'] and angle in [30,60,90,180]:
                        for z in range(32,39):
                            loc=(d['y']>-z-1)&(d['y']<-z)
                            rad.append(dict(**meta,s=z+1,base=a[loc].sum(),kept=wt[loc].sum(),inner=wt[loc&(d['arc']<0)].sum()))
    for name,t in [('comparison',summaries),('blocks',detail),('rows',rad)]:
        pd.DataFrame(t).to_csv(P65/(name+'.csv'),index=False,float_format='%.8f')
    print(pd.DataFrame(summaries).query("case=='narrow' and turn==60").round(1).to_string(index=False))
    print(pd.DataFrame(detail).query("case=='narrow' and turn==60 and nm==25").head(5).round(3).to_string(index=False))
if __name__=='__main__':run()
