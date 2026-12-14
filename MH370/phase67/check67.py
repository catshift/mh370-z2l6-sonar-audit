"""Changed wind, height, vertical approximation and integration step."""
from work67 import *
def run():
    q=read()
    q=q[(q.side>0)&(q.name=='floor')&(q.score<=2)].reset_index(drop=True)
    assert len(q)==353
    rows=[]
    reference=None
    for name,n,opts in [('ref',120,{}),('half',240,{}),('fine',480,{}),('coarse',60,{}),
                        ('up',120,dict(height_shift=300.)),('down',120,dict(height_shift=-300.)),
                        ('earlier',120,dict(time_shift=-900.)),('later',120,dict(time_shift=1800.)),
                        ('hydro',120,dict(vertical='hydro')),('calm',120,dict(windscale=0.))]:
        k=curved(q,n)
        v=energy(k,**opts)
        p=compress(q,k,v)
        if reference is None:reference=p
        for key in ['work_30','win30','stress30_10','work_105','work_128','closure','peak_ma']:
            b=p[key]
            rows.append(dict(method=name,n=n,key=key,lo=b.min(),hi=b.max(),median=b.median(),
                         positive=(b>0).sum(),max_change=(b-reference[key]).abs().max()))
    d=pd.DataFrame(rows);d.to_csv(P67/'check.csv',index=False,float_format='%.9f')
    print(d.query("key=='work_30'").round(4).to_string(index=False))
if __name__=='__main__':run()
