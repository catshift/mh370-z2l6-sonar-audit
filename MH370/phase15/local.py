"""Post-hoc test, using borders near two stroke symbols as alternate local control.
No use of the target symbols as registration points.
"""
from seams import *
from scipy.optimize import least_squares
PATHS={
'west':[(233,485),(326,402),(331,406),(344,393),(341,388)],
'inboard':[(341,388),(374,357),(377,361),(382,356),(393,366),(426,334)],
'junction':[(404,309),(429,333)],
'east':[(432,334),(468,299),(486,282),(510,262),(514,265)],
'outboard':[(311,384),(357,342),(395,308)],
'eastern':[(538,239),(591,185),(635,141),(661,169)],
'cross':[(640,68),(668,95),(683,111),(718,145)]}
def samples(m):
    # Dark core between neighboring fills. Estimate the displacement along its normal only.
    s=[]
    for a,b in zip(m[:-1],m[1:]):
        l=np.linalg.norm(b-a)
        if l<4.5:continue
        e=(b-a)/l
        t=np.linspace(1.6,l-1.6,max(3,round(l)))
        s.append(np.column_stack([a+t[:,None]*e,np.tile([e[1],-e[0]],(len(t),1))]))
    return np.concatenate(s)
def calibrate(n,model):
    rows=[]
    test=np.arange(-4,4.001,.1)
    for key,p in PATHS.items():
        if n==5 and key in ['outboard','cross']:continue
        m=samples(np.asarray(p,float))
        verts=m[:,None,:2]+test[None,:,None]*m[:,None,2:]
        v=o.px_to_map(verts.reshape(-1,2),*o.models2()[model]).reshape(verts.shape)
        gap=np.array([sh.distance(o.shape('slash'+k,model),sh.points(v[:,40]))for k in 'AB']).min(0)
        im=sample_pixels(o.photo(),verts)
        r=sample(n,v)
        def infer(x):
            dark=132.-x.max(-1)
            w=np.maximum(dark,0.)**1.4
            den=w.sum(1)
            return (w@test)/np.maximum(den,.001),dark.max(1),den
        before,low,bmass=infer(im)
        after,low2,amass=infer(r)
        ok=(gap>4.)&(low>42.)&(low2>30.)&(abs(before)<2.7)&(abs(after)<3.35)
        frame=np.array(v[:,50]-v[:,40]);norm=np.linalg.norm(frame,axis=1)
        for i in np.where(ok)[0]:
            rows.append(dict(key=key,dx=frame[i,0]/norm[i],dy=frame[i,1]/norm[i],delta=(after[i]-before[i])*norm[i]))
    return pd.DataFrame(rows)
def shift(r):
    m=r[['dx','dy']].values
    return least_squares(lambda p:m@p-r.delta.values,x0=[0,0],loss='soft_l1',f_scale=.25).x
def main():
    rows=[]
    sources=['terrain','three','etopo1','fourFull']
    for model in sources:
        for n in [5,7,9,10,11,18]:
            a=calibrate(n,model)
            for tag,keys in [('local',['junction','inboard']),('sides',['inboard','west','east','junction']),
                      ('all',list(PATHS)),('omit_ne',[k for k in PATHS if k not in ['eastern','cross']])]:
                d=a[a.key.isin(keys)]
                delta=shift(d)
                r=d[['dx','dy']].values@delta-d.delta.values
                cond=np.linalg.cond(d[['dx','dy']].values)
                ok=bool(len(r)>=30 and d.key.nunique()>=2 and cond<6 and np.linalg.norm(delta)<4.)
                row=dict(model=model,n=n,fit=tag,num=len(r),segments=d.key.nunique(),condition=cond,accepted=ok,dx=delta[0],dy=delta[1],
                         before=abs(d.delta).median(),after=np.median(np.abs(r)),high=np.quantile(abs(r),.9))
                for k in 'AB':
                    mid,e,v,l=prism(k,model)
                    c,e0,w,l0=prism(k)
                    row[k+'_pre']=(mid-c)@w
                    row[k+'_normal']=(mid-c+delta)@w
                    row[k+'_along']=(mid-c+delta)@e0
                rows.append(row)
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'translation_check.csv',index=False,float_format='%.6f')
    print(d.query('model=="terrain" and fit in ["local","sides","all"]').round(2).to_string(index=False))
    print(d.groupby('n').B_normal.agg(['min','median','max']).round(2))
if __name__=='__main__':main()
