"""A sensitivity grid, not priors. All profiles use zero warm-up and zero BFO error."""
from end90 import *
from scipy.stats import qmc
def profiles(n=12):
    z=qmc.Sobol(d=7,scramble=True,seed=900370).random_base2(n)
    u=qmc.scale(z,[11.,14.,145.,-6.,128.,105.,10.],[21.,52.,207.,2.,202.,168.,37.])
    b=pd.DataFrame(u,columns='dv drop v1 dv2 v3 v4 delay'.split())
    b['v2']=b.v1+b.dv2
    b['c1']=0.;b['c2']=0.
    b['idx']=b.index
    return b.drop(columns='dv2')
def parents():
    a=pd.read_csv(P/'entries.csv.gz').query('near and inside and revised_score<=10').reset_index(drop=True)
    return a
def trial(a,x,y,step=3.):
    z=conditions(a,x,y)
    m=z[z.valid&(z.both<=1.)&(z.w3<165)&(z.tf<400)].reset_index(drop=True)
    if m.empty:return m
    r=pd.concat([evaluate(m.iloc[j:j+240],x,y,step) for j in range(0,len(m),240)],ignore_index=True)
    return r
def run():
    x,y=site()
    a=parents();z=profiles()
    focus=[7161,8689,6021,6024,6031,6042]
    t=a[a.tid.isin(focus)].merge(z,how='cross')
    u=a[~a.tid.isin(focus)].merge(z.iloc[:128],how='cross')
    s=pd.concat([t,u],ignore_index=True)
    print(len(a),len(s),flush=True)
    d=trial(s,x,y)
    d['pass0']=d.clean&d.diagnostic
    d['pass1']=d.pass0&(d.older_min>=0.)
    d['fast']=d.pass0&(d.fpm>=13800)
    r=d.groupby('tid').agg(timing=('tid','size'),passive=('passive','sum'),clean=('clean','sum'),ok=('pass0','sum'),old=('pass1','sum'),fast=('fast','sum'))
    p=a.merge(r,how='left',left_on='tid',right_index=True).fillna(0.)
    p['tested']=np.where(p.tid.isin(focus),len(z),128)
    p.to_csv(P/'counts.csv',index=False,float_format='%.8f')
    print(p[p.tid.isin(focus)][['tid','timing','ok','old','fast','over','leg']],flush=True)
    print('any',p[['timing','ok','old','fast']].gt(0).sum(),flush=True)
    keep=d[d.pass0].copy().sort_values('short_max')
    keep=keep.groupby('tid').head(6)
    print(keep.groupby('tid').head(1).query("tid in @focus")[['tid','idx','short_min','short_max','n_max','cas_max','turn_deg','bt1','bt2','fpm']].round(4).to_string(index=False))
    v=evaluate(keep,x,y,.5) if len(keep)<140 else pd.concat([evaluate(keep.iloc[i:i+70],x,y,.5) for i in range(0,len(keep),70)],ignore_index=True)
    v['pass0']=v.clean&v.diagnostic
    v['pass1']=v.pass0&(v.older_min>=0.)
    v['fast']=v.pass0&(v.fpm>=13800)
    v.to_csv(P/'shortlist.csv.gz',index=False,float_format='%.10g',compression={'method':'gzip','mtime':0})
    print(v[v.pass0].sort_values('short_max').drop_duplicates('tid').nsmallest(5,'short_max')[['tid','idx','revised_score','short_max','over','leg','turn_deg','fpm']].round(4).to_string(index=False))
if __name__=='__main__':run()
