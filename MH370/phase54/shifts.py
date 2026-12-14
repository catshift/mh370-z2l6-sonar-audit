"""Translate imagery relative to two-model classification on fixed single-layer support."""
from paired import *
def shift(v,i,j):
    return v[100-j:500-j,100+i:500+i]
def run():
    rows=[]
    for tag,x,y in targets():
        _,sg,lo,v=view(x,y,1500)
        for obj,alt in [(0,100),(2,125)]:
            a=np.load(C54/f'{tag}_{obj}_{alt}.npz')
            m=a['yes']
            use=a['ok']
            assert np.array_equal(shift(lo,0,0),a['dark'])
            assert np.array_equal(shift(sg,0,0),a['single'])
            for r in (20,60,100):
                vec=[(0,0),(r,0),(0,r),(-r,0),(0,-r)]
                same=use&np.logical_and.reduce([shift(sg,i,j) for i,j in vec])
                keep=same&m
                def fraction(ij):
                    return shift(lo,*ij)[keep].mean() if keep.any() else np.nan
                first=fraction(vec[0])
                comp=[fraction(q) for q in vec[1:]]
                frac=np.mean(comp)
                rows.append(dict(tag=tag,object_m=obj,alt=alt,offset=r*5,valid=same.sum()*25e-6,exposed=keep.sum()*25e-6,
                         bg=(lo[100:500,100:500][same&~m]).mean() if (same&~m).any() else np.nan,
                         weak=first,east=comp[0],north=comp[1],west=comp[2],south=comp[3],shift=frac,excess=first-frac))
    t=pd.DataFrame(rows)
    t.to_csv(ROOT54/'shifts.csv',index=False,float_format='%.7f')
    print(t.query('object_m==2 and offset==300 and exposed>0.001')[['tag','exposed','bg','weak','shift','excess']].round(3).to_string(index=False))
if __name__=='__main__':run()
