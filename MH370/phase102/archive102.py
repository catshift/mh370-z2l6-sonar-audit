"""Does the 2015 work chart also contain the newly identified AUV-overlapped examples?"""
from margins102 import *
sys.path.insert(0,str(ROOT/'phase86'))
import compare86 as c86
from types import SimpleNamespace
def projections():
    fits=[];steps=[]
    for page in (72,81,89):
        a,b=c86.one(page,(20 if page==89 else 45,255))
        fits.append(b);steps.append(a)
    q=pd.concat(fits,ignore_index=True)
    q.to_csv(P102/'fit.csv',index=False,float_format='%.8f')
    pd.concat(steps).to_csv(P102/'scale.csv',index=False,float_format='%.8f')
    return q
def evaluate(q,p):
    rr=[];shifts=[]
    for f in q.itertuples():
        for key,h in p.groupby('label'):
            if key=='SW' or (key=='A130')!=(f.page!=74):continue
            e,n=c86.UTM(h.x.values,h.y.values)
            z=SimpleNamespace(block=key,pair=0,id=key)
            d,m=c86.sample86(f.page,f,[(z,e,n)])
            rr.append(d)
            if m and d.frac.iloc[0]==1. and f.fold==-1 and not f.rotate:
                shifts.extend(c86.shift(f.page,f,m))
    a=pd.concat(rr,ignore_index=True)
    a.to_csv(P102/'older.csv',index=False,float_format='%.10g')
    t=pd.DataFrame(shifts)
    t.to_csv(P102/'shift.csv',index=False,float_format='%.10g')
    print(a.query('fold==-1 and not rotate')[['page','id','frac','bins','grey','b185']].round(3).to_string(index=False))
    print(t.query('var=="grey" and min_m==1000').round(2).to_string(index=False))
def run():
    if len(sys.argv)>1 and sys.argv[1]=='read':q=pd.read_csv(P102/'fit.csv')
    else:q=projections()
    f=pd.read_csv(ROOT/'phase86'/'fit.csv').query('page==74')
    evaluate(pd.concat([q,f],ignore_index=True),groups())
if __name__=='__main__':run()
