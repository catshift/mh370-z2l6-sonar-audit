"""Placement uncertainty and a control constrained along the same ship survey direction."""
from compare86 import *
def sensitivity():
    t=cores();rows=[];trans=[];drops=[]
    for f in pd.read_csv(P86/'fit.csv').itertuples():
        a,m=sample86(f.page,f,t)
        rect=pic(f.page).mean(2)
        def evaluate(m):
            B=np.vstack([x for _,x,w in m])
            weights=np.concatenate([w for z,x,w in m])
            y,x=B.T
            out=[]
            for j in range(-180,181):
                # NE/SW local chart direction, 45 degrees. No warping or wrapping of the template.
                if (y-j).min()<0 or (x+j).min()<0 or (x+j).max()>=288 or (y-j).max()>=216:continue
                z=rect[y-j,x+j]
                out.append(dict(page=f.page,fold=f.fold,rotate=f.rotate,shift=j,metres=j*f.scale*2**.5,
                    block=0 if len(set(z0.block for z0,u,v in m))>1 else m[0][0].block,grey=np.average(z,weights=weights),
                    white=np.average(z>=210,weights=weights)))
            return out
        for g in sorted(a.block[a.frac>0].unique()):
            trans.extend(evaluate([row for row in m if row[0].block==g]))
        if f.page==74:trans.extend(evaluate(m))
        if f.page==74 and f.fold==-1 and not f.rotate:
            for keep in [[3,4],[3,4,6],[4],[3],[5],[6]]:
                drops.extend(shift(74,f,[q for q in m if q[0].block in keep]))
        for row in shift(f.page,f,m):
            if row['min_m']==1000:
                rows.append(dict(fold=f.fold,rotate=f.rotate,**row))
    z=pd.DataFrame(rows)
    z.to_csv(P86/'robust.csv',index=False,float_format='%.7f')
    print(z.groupby(['page','var']).agg({'observed':['min','max'],'reached':['min','max']}).round(3))
    u=pd.DataFrame(trans)
    pd.DataFrame(drops).to_csv(P86/'drops.csv',index=False,float_format='%.7f')
    u.to_csv(P86/'along.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    for (pg,b),v in u.query('fold==-1 and not rotate').groupby(['page','block']):
        h=v[abs(v.metres)>=1000]
        main=v[v['shift']==0].iloc[0]
        print(pg,b,len(h),round(main.grey,2),round(h.grey.mean(),2),round(h.grey.max(),2),(h.grey>=main.grey).sum())
if __name__=='__main__':sensitivity()
