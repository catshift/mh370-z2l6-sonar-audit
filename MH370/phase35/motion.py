"""Shift each chart coherently in 8 directions. Retain the originally admissible blank cells too."""
from bounds import *
from scipy.ndimage import map_coordinates
def run():
    d=common();margins=[];time=[]
    ref=(abs(d['arc'])<=40*1.852)&(d['n']<3)&~current()
    key=boxes()[boxes().id.isin(['A2','A3','B5','B6','C1'])]
    # Fixed cells in each published box. Perturb the geographical correspondence, not their location.
    for w in key.itertuples():
        b=limits(w);ids=requirement(w)
        yx=m.Y[b],m.X[b];xy=cart(yx[1].ravel(),yx[0].ravel())
        q=ref[b].ravel();cap=(~d['caption'][b]).ravel()&q
        need=ids['minimum_blanks']
        for n in (10,11,18):
            h=ground(n)[1]
            fixtures=list(p.mass(n))
            for r in [0,1,2,3,4,5]:
                for k in range(8 if r else 1):
                    a=np.pi*k/4
                    uv=p.to_pixels(xy+r*np.array([np.cos(a),np.sin(a)]),n)
                    uv=uv[:,::-1].T
                    ok=map_coordinates(h,uv,order=0,cval=0)
                    for cut,close,map0 in fixtures:
                        inside=ok&map_coordinates(map0,uv,order=0,cval=0)
                        free=q&~inside
                        oldfree=(cap&~inside).sum()
                        margins.append(dict(id=w.id,n=n,cut=int(cut),closing=close,radius=r,direction=k*45,
                            blanks=int(free.sum()),deficit=int(need-free.sum()),off_chart=int((~ok).sum()),
                            orig_retain=int(oldfree),min_changed=int(max(0,need-oldfree)),
                            min_changed_ratio=max(0,1-oldfree/need)))
        for n in range(1,19):
            uv=p.to_pixels(xy,n)[:,::-1].T
            use=map_coordinates(ground(n)[1],uv,order=0,cval=0)
            f=next(v for c,b0,v in p.mass(n) if c==60 and b0==1)
            green=use&map_coordinates(f,uv,order=0,cval=0)
            time.append(dict(id=w.id,n=n,admissible=cap.sum(),required=need,with_chart=(cap&use).sum(),
                             painted=(cap&green).sum(),left=(cap&~green).sum()))
    t=pd.DataFrame(margins);t.to_csv(HERE/'translation.csv.gz',compression={'method':'gzip','mtime':0},float_format='%.9g',index=False)
    s=t.groupby(['id','radius'],as_index=False).agg(n=('blanks','size'),min=('blanks','min'),max=('blanks','max'),
                 least_changed=('min_changed','min'),most_retained=('orig_retain','max'),min_delta=('min_changed_ratio','min'),outside=('off_chart','max'))
    s.to_csv(HERE/'motion.csv',float_format='%.7f',index=False)
    h=pd.DataFrame(time);h.to_csv(HERE/'time.csv',index=False)
    print(s.query('radius in [0,3,5]').round(3).to_string(index=False))
    print(h[h.n.isin([1,2,5,9,10,18])].pivot(index='id',columns='n',values='painted'))
if __name__=='__main__':run()
