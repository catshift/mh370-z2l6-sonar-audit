"""Repeat-distance peaks from normal pixels. Measure the phase of gap midpoints."""
from sections import *
from scipy.signal import find_peaks
from scipy.optimize import minimize
def contrast(y,coma=20,a=26,b=49):
    # central ±100 m minus the mean of both shoulders, 135–245 m from the centre.
    z=np.lib.stride_tricks.sliding_window_view(np.pad(y,[b,b],constant_values=np.nan),2*b+1)
    return z[:,b-coma:b+coma+1].mean(1)-z[:,np.r_[0:b-a,b+a+1:2*b+1]].mean(1)
def acf(t):
    a=[]
    for lg in range(100,901):
        x=t[lg:];y=t[:-lg]
        ok=np.isfinite(x+y)
        w=np.corrcoef(x[ok],y[ok])[0,1] if ok.sum()>40 else np.nan
        a.append(dict(lag=5*lg,overlap=int(ok.sum()),ac=w))
    return pd.DataFrame(a)
def period(y):
    # Initial scale inferred from strip spacing in the figure. Fit central peak and pitch using only valid pixels.
    domain=(R>31700)&(R<43500)&np.isfinite(y)
    q=y.copy();q[~domain]=np.nan
    # Choose the seven strongest non-adjacent peaks in the main strip without using any gap coordinates.
    pk=find_peaks(q,distance=160,height=7.,prominence=7.)[0]
    pk=pk[np.argsort(q[pk])[::-1][:7]]
    x=np.sort(R[pk])
    assert len(x)==7
    i=np.arange(7.)
    m,b=np.polyfit(i,x,1)
    # Use a robust fit to tolerate a false peak, then refine within ±180 m of the fitted position.
    from scipy.optimize import least_squares
    for _ in range(3):
        b,m=least_squares(lambda w:x-w[0]-w[1]*i,[b,m],loss='soft_l1',f_scale=30.).x
        data=[]
        for p in b+m*i:
            w=np.where((abs(R-p)<=180.)&domain)[0]
            data.append(R[w[q[w].argmax()]])
        x=np.array(data)
    b,m=least_squares(lambda w:x-w[0]-w[1]*i,[b,m],loss='soft_l1',f_scale=30.).x
    return b,m,np.sort(R[pk]),x
def test(pr):
    a=pd.read_csv(ROOT/'pairs.csv')
    pairs=a.query('pair_source=="DHJ" and 600<=separation<=850').copy()
    stand=[]
    q=[];acf_all=[];h=[];scores=[]
    for (source,part),d in pr.groupby(['source','part']):
        for k in ['resid','contrast','grad']:
            y=d[k].values.copy()
            y[d.n<70]=np.nan
            target=contrast(y) if k=='resid' else y
            z=acf(target)
            peaks=find_peaks(z.ac.values,distance=30)[0]
            z['source']=source;z['part']=part;z['metric']=k
            z['rank']=np.nan
            z.loc[peaks,'rank']=z.loc[peaks].ac.rank(ascending=False)
            acf_all.append(z)
            if k!='resid':continue
            tmp=pd.DataFrame({'source':source,'part':part,'metres':R,'peak':target})
            scores.append(tmp)
            if source!='DHJ':continue
            b,m,raw,x=period(target)
            for j in range(7):
                h.append(dict(source=source,part=part,line=j,initial=raw[j],adjusted=x[j],origin=b,pitch=m,guess=b+j*m,off=x[j]-b-m*j))
            for row in pairs.itertuples():
                p=row.r*1852
                i=round((p-b)/m)
                near=np.where(np.isfinite(target)&(abs(R-(b+i*m))<250))[0]
                best=R[near[target[near].argmax()]] if len(near) else np.nan
                stand.append(dict(part=part,lo=row.lo,hi=row.hi,s=row.s,mid=p,line=i,pred=b+i*m,
                     offset=p-b-i*m,local=best,delta=p-best,score=np.interp(p,R,target)))
    for name,w in [('peaks',pd.DataFrame(h)),('alignment',pd.DataFrame(stand))]:
        w.to_csv(ROOT/f'{name}.csv',index=False,float_format='%.7f')
        print(w[w.part=='all'].round(2).to_string(index=False))
    for name,w in [('lag',pd.concat(acf_all)),('centers',pd.concat(scores))]:
        w.to_csv(ROOT/f'{name}.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
def main():
    test(pd.read_csv(ROOT/'profiles.csv.gz'))
if __name__=='__main__':main()
