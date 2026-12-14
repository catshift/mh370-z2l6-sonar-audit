"""Locate the off-line 243 panels and controls on the two existing charts."""
from margins102 import *
sys.path.insert(0,str(ROOT/'phase85'))
from register85 import labels2
def run():
    p=groups();d=labels2()
    q=pd.read_csv(ROOT/'phase81'/'pairs.csv')
    q=q[(q.limit.isin([.01,.03]))&q.unique_pair]
    rows=[]
    def row(key,s,c,n):
        x,y=inv(*plane(s,c));u,v=uv(x,y)
        r,g,b=[float(sample(z,np.array([u]),np.array([v]))[0]) for z in pic().transpose(2,0,1)]
        score=sample(frames()['purple'],np.array([u]),np.array([v]))[0]
        a=dict(name=key,n=n,s=s,c=c,x=x,y=y,r=r,g=g,b=b,score=score,u=u,v=v)
        for line in [2,4,6,8]:
            z=d.loc[(d.line==line)&(abs(d.s-s)<=.25),'c']
            a[f'line{line}_m']=(z.median()-c)*1000
            a[f'n{line}']=len(z)
        rows.append(a)
    for name,h in p.groupby('label'):
        if name=='SW':continue
        row(name,h.s.mean(),h.c.mean(),len(h))
    for r in q.itertuples():
        if r.value==243 and r.c>2:continue
        row(f'{r.a}+{r.b}_{r.limit:g}',r.s,r.c,0)
    t=pd.DataFrame(rows)
    t.to_csv(P102/'checkpoints.csv',index=False,float_format='%.12g')
    print(t[['name','n','s','c','x','y','score','line2_m','n2','line6_m','n6']].round(5).to_string(index=False))
    # Separate accounting of AUV-only locations, including rare southwestern leftovers.
    q=p[p.alt>0].sort_values('s').copy()
    rows=[]
    for k,g in q.groupby((q.s.diff()>.75).cumsum()):
        rows.append(dict(label=g.label.iloc[0],part=k,n=len(g),km2=g.a.sum(),x=g.x.mean(),y=g.y.mean(),
                      s1=g.s.min(),s2=g.s.max(),c1=g.c.min(),c2=g.c.max()))
    pd.DataFrame(rows).to_csv(P102/'overlaps.csv',index=False,float_format='%.12g')
if __name__=='__main__':run()
