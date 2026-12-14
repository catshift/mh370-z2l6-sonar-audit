"""Separate the published 7820 microsecond correction from an alternative, for the outer edge."""
from pathlib import Path
import sys
P71=Path(__file__).resolve().parent
sys.path.insert(0,str(P71.parent/'phase65'))
from gate import *
def run():
    a=pd.read_csv(P71/'positions_d65b819e3.csv')
    x=a.x.values;y=a.y.values
    variants=['both','union','primary','alternative','primary2','alternative2']
    for k,t in [('primary',18380.),('alternative',18410.)]:
        RULES[k]=(co.T2,t,43.);RULES[k+'2']=(co.T2,t,86.)
    out=[]
    for k in variants:
        for kt in [500,550]:
            for drift in [0.,2.,5.]:
                for fpm in [13800,10000]:
                    name='single';CASES[name]=(k,kt,drift,fpm,12.192)
                    p=np.hstack([ranges(x[j:j+130],y[j:j+130],name) for j in range(0,len(a),130)])
                    assert np.max(abs(p[-1]-p[0]))<1.e-6
                    q=p[-1];mask=q<=0
                    out.append(dict(k=k,kt=kt,extra=drift,fpm=fpm,lo=q.min(),hi=q.max(),n=mask.sum(),km=a.a[mask].sum()))
                    if (kt,drift,fpm)==(500,0.,13800):a[k]=q
    b=pd.DataFrame(out)
    b.to_csv(P71/'separate.csv',index=False,float_format='%.8f')
    a[['x','y','a','arc','cluster',*variants]].to_csv(P71/'slant.csv',index=False,float_format='%.8f')
    print(b.query('kt==500 and fpm==13800').round(3).to_string(index=False))
if __name__=='__main__':run()
