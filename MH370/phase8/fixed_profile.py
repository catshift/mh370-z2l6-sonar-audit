"""Hold the Mach programme fixed; separate altitude effects from optimizing Mach."""
from cruise_check import *
def constant(tag,family,fuel_scale,mach=.83,slow=.035):
    h=build(tag,slow,family,fuel_scale,'normal')
    return replace(h,e=replace(h.e,n=replace(h.e.n,c=replace(h.e.n.c,vmin=mach,vmax=mach))))
def check(tag,family,d,mach,slow):
    h=constant(tag,family,d,mach,slow)
    key=f'{tag}-{family}-f{d}-m{round(1000*mach)}-{round(1000*slow)}'
    q=best(fit(h)).copy()
    assert np.allclose(q.mach,mach) and np.allclose(q.end_mach,mach-slow)
    q['case']=key;q['tag']=tag;q['fuel']=d;q['slow']=slow;q['family']=family
    # Recalculate flags, excluding the imposed value of Mach.
    names,lim,_=h.limits()
    q['boundary']=np.stack([((abs(q[k]-a)<2.e-5)|(abs(q[k]-b)<2.e-5)) for k,(a,b) in zip(names,lim) if a!=b]).any(0)
    q.loc[(q.south<22.0001)|(q.south>40.9999),'boundary']=True
    t=q.iloc[0]
    info,path=forward_sample(h,t)
    assert info['horizontal_max']<75.
    b=fuel.burn([path],fuel.budget_options()['standard']).iloc[0]
    result=dict(case=key,same_budget=b.eq_min,extrapolate=b.outside,kg_dense=b.required,
       score_dense=t.fit+((b.eq_min/d)**2+(b.gap/.01)**2 if d else 0),horizontal_max=info['horizontal_max'])
    return q,result,path
def main():
    start=time.time()
    rows=[];checks=[];traces=[]
    cases=list(product(plans(),('base','angle1'),(0.,15.),[.83],[.035]))
    cases+=list(product(['L330','L350','L370','L390','L400','S2'],('base','angle1'),[15.],[.78,.80,.81,.82,.83,.84],[.0,.035]))
    for i,(tag,f,d,m,v) in enumerate(dict.fromkeys(cases)):
        a,b,c=check(tag,f,d,m,v)
        rows.append(a);checks.append(b)
        if m==.83 and v==.035 and d==15.:traces.append(c)
        if i%10==0:print(i,round(time.time()-start,1),b['case'],round(b['same_budget'],2),flush=True)
    a=pd.concat(rows,ignore_index=True)
    a.to_csv(ROOT/'fixed_modes.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    s=best(a,('case',)).merge(pd.DataFrame(checks),on='case',validate='1:1')
    s.to_csv(ROOT/'fixed_best.csv',index=False,float_format='%.8f')
    pd.concat(traces,ignore_index=True).to_csv(ROOT/'fixed_traces.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(len(s),len(a),s.horizontal_max.max(),round(time.time()-start,1))
if __name__=='__main__':main()
