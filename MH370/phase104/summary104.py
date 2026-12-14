"""Blocked summaries of paired reoptimisations. The unit is one complete two-class fit."""
from restore104 import *
from integrate103 import *
def adapt(f):
    q=f[f.viable].copy().reset_index(drop=True)
    q['root']=q.kind+'-'+q.parent0.astype(str)
    q['s'],q['d']=toSD(q.end_lon.values,q.end_lat.values)
    q['weight']=score(q.chi2_red)
    return q
def aligned():
    q=adapt(pd.read_csv(P104/'aligned.csv.gz'))
    # Refer back to the archived coordinates and costs wherever available.
    u=endpoints()
    assert np.array_equal(u.source_row,q.source_row)
    for key in ['s','d','weight','arc7_lat','arc7_lon','end_lat','end_lon','chi2_red']:q[key]=u[key]
    return q
@lru_cache()
def length_grid():
    p=targets.iloc[0]
    q=G.inv(np.full(GX.size,p.center_lon),np.full(GX.size,p.center_lat),GX.ravel(),GY.ravel())[2].reshape(shape)/1.e3
    return q
def summary(case,a,b,podmap=pod):
    m=measures(case,a,b,podmap=podmap)
    _,p=condition(.75*a+.25*b,podmap)
    for k in [25,50,100]:
        m[f'near{k}km']=p[length_grid()<=k].sum()
    m['inner25']=p[:,abs(D)<=25].sum();m['se50']=p[:,D>50].sum();m['nw30']=p[:,D< -30].sum()
    m['north33']=p[GY> -33].sum();m['lat33_36']=p[(GY<=-33)&(GY>=-36)].sum()
    m['nodem']=p[~raw['has_bathy']].sum()
    m['s_win']=10*m['win_i']-355
    m['d_win']=10*m['win_j']-75
    return m
def roots(q,t):
    w=normalize(blockcontrib(q,t.win_i,t.win_j))
    a=q.assign(part=w).groupby('root').part.sum()
    return dict(donors=len(a),win_root=a.idxmax(),win_root_share=a.max(),win_root_ess=1/np.sum(a.values**2),
                abs_turn=w@abs(q.turn.values),n=len(q),turn_gt60=w@(abs(q.turn.values)>60))
def run():
    memo={};details=[];hist=[];a=modelA(2)
    for offset in range(33):
        for goal in [240,252]:
            q=adapt(pair(offset,goal))
            b=pool(q)
            memo[offset,goal]=b
            m=summary(f'{goal}_{offset}',a,b)
            rec=roots(q,pd.Series(m))
            details.append(dict(offset=offset,goal=goal,**m,**rec))
            for k in 'ab':
                tab=pd.read_csv(C104/f'{k}_{goal}_{offset}_trace.csv')
                hist.append(tab.assign(offset=offset))
        if offset%8==0:print('pairs',offset+1,flush=True)
    pd.concat(hist).to_csv(P104/'progress.csv',index=False,float_format='%.12g')
    d=pd.DataFrame(details)
    d.to_csv(P104/'seeds.csv',index=False,float_format='%.12g')
    # Average distributions, not ranks. Repeated fits do not add new observations.
    p=d[d.offset>0]
    pooled=[];quants=[]
    for g in [240,252]:
        m=p[p.goal==g]
        b=np.mean([memo[j,g] for j in range(1,33)],axis=0)
        np.save(C104/f'b{g}.npy',b)
        pooled.append(summary(f'pooled_{g}',a,b))
        for k in ['prob_det','after_b','det_b','win_p','top10','orig10','orig10_kept','sq01_rank','sq01_p','shift_km',
            'near25km','near50km','near100km','inner25','se50','nw30','north33','lat33_36','nodem','donors','win_root_share','win_root_ess','abs_turn','turn_gt60']:
            t=m[k]
            quants.append(dict(goal=g,metric=k,n=len(t),low=t.min(),q10=t.quantile(.1),q25=t.quantile(.25),median=t.median(),
                mean=t.mean(),q75=t.quantile(.75),q90=t.quantile(.9),high=t.max()))
        print(g,'unique win',len(m.groupby(['win_i','win_j'])),'top1',sum(m.sq01_rank==1),'top10',sum(m.sq01_rank<=10),
              'within50',sum(m.shift_km<=50),'within100',sum(m.shift_km<=100),'over50nm',sum(m.d_win>50),flush=True)
    orig=aligned()
    for allow in [False,True]:
        q=orig.copy()
        q.chi2_red+=((q.bfo11-252)**2-(q.bfo11-240)**2)/(12*4.3**2)
        if not allow:q=q[q.chi2_red<=2]
        q['weight']=score(q.chi2_red)
        pooled.append(summary('log_fixed_include_all' if allow else 'log_fixed_le2',a,pool(q)))
    paired=[]
    for i in range(33):
        p1=summary(f'240_{i}',a,memo[i,240]);p2=summary(f'252_{i}',a,memo[i,252])
        _,t1=condition(.75*a+.25*memo[i,240]);_,t2=condition(.75*a+.25*memo[i,252])
        k1,k2=[{(t.i,t.j) for t in order(y).iloc[:10].itertuples()} for y in [t1,t2]]
        paired.append(dict(offset=i,winner_km=G.inv(p1['win_x'],p1['win_y'],p2['win_x'],p2['win_y'])[2]*.001,
              kept=len(k1&k2),delta_b=p2['after_b']-p1['after_b'],delta_detection=p2['prob_det']-p1['prob_det'],tv=abs(t1-t2).sum()*.5))
    pd.DataFrame(paired).to_csv(P104/'paired.csv',index=False,float_format='%.12g')
    z=pd.DataFrame(pooled);v=pd.DataFrame(quants)
    z.to_csv(P104/'pooled.csv',index=False,float_format='%.12g')
    v.to_csv(P104/'quantiles.csv',index=False,float_format='%.12g')
    print(z[['case','win_x','win_y','prob_det','after_b','win_p','top10','orig10','orig10_kept','sq01_rank','sq01_p','shift_km']].round(5).to_string(index=False))
    print(v[v.metric.isin(['shift_km','after_b','sq01_rank','orig10_kept','win_root_share','top10','orig10'])].round(4).to_string(index=False))
if __name__=='__main__':run()
