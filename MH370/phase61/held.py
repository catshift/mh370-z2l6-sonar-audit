"""Pre-existing extended first-stage endpoint sets. WGS84 exact nearest and translations."""
from inversion import *
from impacts import nearest
def testpoints():
    rows=[]
    for q in subjects().itertuples():
        for km in [0.,5.,10.,20.]:
            for a in range(0,360,45) if km else [0]:
                x,y,_=G.fwd(q.lon,q.lat,a,km*1000)
                rows.append(dict(id=q.id,km_shift=km,direction=a,lon=x,lat=y))
    return pd.DataFrame(rows)
def replay():
    t=testpoints();output=[]
    for source in ['full','coarse']:
        g=dict(np.load(WORK/f'bigger_{source}.npz'))
        for scale,lim in [(1,10),(1,6),(2,10),(2,20)]:
            for steady in [False,True]:
                take=(g['ratio']<=scale)&(g['score']<=lim)&((g['rule']!=2) if steady else True)
                idx=np.flatnonzero(take)
                q,dis=nearest(g['x'][idx],g['y'][idx],t)
                b=t.copy()
                b['source']=source;b['scale']=scale;b['score_cap']=lim;b['steady']=steady;b['cases']=len(idx)
                b['d_km']=dis
                for k in g:b[k]=g[k][idx[q]]
                output.append(b)
        print('done',source,flush=True)
    d=pd.concat(output,ignore_index=True)
    d.to_csv(P61/'nearest.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    mask=(d.km_shift==0)&(d.source=='full')
    print(d[mask].pivot(index='id',columns=['scale','score_cap','steady'],values='d_km').round(2).to_string())
if __name__=='__main__':replay()
