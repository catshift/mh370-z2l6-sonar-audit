"""Attribute each original top tile to ancestral lineages before resampling."""
from summary104 import *
def run():
    q=aligned()
    a=modelA(2);b=pool(q,2)
    parents=[];rows=[];vectors=[]
    for t in targets.itertuples():
        w=normalize(blockcontrib(q,t.block_si,t.block_di,r=4))
        v=normalize(blockcontrib(q,t.block_si,t.block_di,r=2))
        total_b=(1-pod)*b*.25
        total=(1-pod)*(.75*a+.25*b)
        k=(t.block_si,t.block_di)
        frac=tiles(total_b)[k]/tiles(total)[k]
        mass=q.assign(p=w).groupby('root').p.sum().sort_values(ascending=False)
        rows.append(dict(rank=t.rank,i=t.block_si,j=t.block_di,b_share=frac,founder=mass.index[0],founder_b=mass.iloc[0],
            all=mass.iloc[0]*frac,founder_neff=1/np.sum(mass**2),endpoint_neff=1/(w@w),top15=w@q['sorted'].values,
            recovery=w@(q.kind=='b').values,turn=w@q.turn.values,abs_turn=w@abs(q.turn.values),turn_gt60=w@(abs(q.turn.values)>60),
            turn_gt80=w@(abs(q.turn.values)>80),ld=w@q.ld.values,height=w@q.recover_fl.values,bfo=w@q.bfo11.values,
            fuel_margin=w@q.fuel_margin_kg.values,err_tv=abs(w-v).sum()*.5))
        for root,m in mass.items():vectors.append(dict(rank=t.rank,root=root,contribution_B=m))
    d=pd.DataFrame(rows)
    d.to_csv(P104/'ancestry.csv',index=False,float_format='%.12g')
    pd.DataFrame(vectors).to_csv(P104/'contributions.csv',index=False,float_format='%.12g')
    print(d[['rank','founder','b_share','all','founder_neff','top15','recovery','turn','turn_gt60','ld','height','bfo']].round(4).to_string(index=False))
    print('max tv',d.err_tv.max())
    for root,h in q.groupby('root'):
        out=summary('omit_'+root,a,pool(q[q.root!=root]))
        parents.append(dict(root=root,n=len(h),weight=h.weight.sum(),**out))
    z=pd.DataFrame(parents)
    z.to_csv(P104/'omit.csv',index=False,float_format='%.12g')
    print(z[z.root.isin(d.founder)][['root','n','weight','sq01_rank','win_x','win_y','shift_km','orig10_kept']].round(5))
    variants=[]
    for name,coef in [('equal_root',1/q.groupby('root').weight.transform('sum')),('elite_only',q['sorted'].astype(float)),
                   ('random_only',(~q['sorted']).astype(float)),('recovery_only',(q.kind=='b').astype(float)),('full_only',(q.kind=='a').astype(float)),
                   ('equal_mass_per_class',1/q.groupby('kind').weight.transform('sum')),('fuel1t',np.exp(-.5*(q.fuel_margin_kg/1000)**2)),
                   ('turn_le60',(q.turn.abs()<=60).astype(float)),('turn_le30',(q.turn.abs()<=30).astype(float))]:
        variants.append(summary(name,a,pool(q.assign(weight=q.weight*coef))))
    v=pd.DataFrame(variants);v.to_csv(P104/'variants.csv',index=False,float_format='%.12g')
    print(v[['case','prob_det','after_b','win_x','win_y','sq01_rank','orig10_kept','shift_km']].round(4).to_string(index=False))
if __name__=='__main__':run()
