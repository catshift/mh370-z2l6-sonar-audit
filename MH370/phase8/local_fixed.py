"""Separate time integration changes from subsequent step-40 reoptimisation."""
import cruise as cr
from local_refine import *
def test():
    t0=time.perf_counter();rows=[]
    for w in ORDER:
        q=pd.concat([loadgroup(w,k) for k in ('original','extra')],ignore_index=True)
        for key,g in q.groupby(KEY,sort=False):
            h=timecase(*key)
            p=g[h.limits()[0]].to_numpy(float)
            S=g.south.to_numpy(float);M=g['mode'].map(MODES).to_numpy(int)
            out=g[['case','score','delay_0019','loss_hold','hold','family','stamp']].copy()
            for step in [80.,40.,10.]:
                b=cr.calc(S,M,h,p,jobs=4,step=step,turnstep=step*9./80.,detail=True)[0]
                v=losses(b,HOLDS2[w])
                assert (v.flag==0).all()
                for col in ['score','delay_0019','loss_hold']:
                    out[col+'_'+str(int(step))]=v[col].to_numpy()
            rows.append(out)
        print(w,len(q),round(time.perf_counter()-t0,2),flush=True)
    a=pd.concat(rows,ignore_index=True)
    for k in ['score','delay_0019']:
        assert np.max(abs(a[k]-a[k+'_80']))<.001
        for step in [80,40]:
            print(k,step,(a[k+'_'+str(step)]-a[k+'_10']).abs().quantile([.5,.95,.99,1.]).round(6).to_list())
    a.to_csv(ROOT/'fixed_steps.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':test()
