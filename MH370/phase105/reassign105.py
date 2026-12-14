"""End-of-flight controls with exactly unchanged satellite scores and cruise states."""
from pathlib import Path
import sys
P105=Path(__file__).resolve().parent
sys.path.insert(0,str(P105.parent/'phase104'))
from summary104 import *
def move(q,kind,rng,heading=None):
    ex=np.zeros(len(q));ey=np.zeros(len(q))
    turn=q.turn.values.copy()
    for k in 'ab':
        i=np.flatnonzero(q.kind.values==k)
        j=rng.permutation(i) if kind in ['turn','bundle'] else i
        if heading is not None:turn[i]=heading
        else:turn[i]=q.turn.values[j]
        u=j if kind=='bundle' else i
        levels=q.recover_fl.values[u] if k=='b' else q.fl.values[i]
        xy=np.array([q.arc7_lon.values[i],q.arc7_lat.values[i]])
        ex[i],ey[i]=glide(xy,q.track.values[i],turn[i],levels,q.ld.values[u],k=='b',True)
    s,d=toSD(ex,ey)
    keep=(ey>=-36.5)&(ey<=-28.)
    return s,d,keep,ex,ey
def solution(q,kind,rng,angle=None,r=2):
    s,d,ok,x,y=move(q,kind,rng,angle)
    w=q.weight.values
    b=modelB(s[ok],d[ok],w[ok],r)
    delta=G.inv(q.end_lon,q.end_lat,x,y)[2]/1e3
    info=dict(n_ok=ok.sum(),kept=w[ok].sum(),median_shift=np.median(delta),max_shift=delta.max(),
         outside_weight=w[(s<se[0])|(s>=se[-1])|(d<de[0])|(d>=de[-1])].sum())
    return b,info
def run():
    a=modelA(2);q=aligned();rng=np.random.default_rng(105370)
    rows=[];groups=[];controls=[]
    for kind in ['identity','turn','bundle']:
        pieces=[]
        for i in range(1 if kind=='identity' else 32):
            b,check=solution(q,kind,rng)
            result=summary(f'{kind}_{i}',a,b)
            rows.append(dict(shift=kind,i=i,**result,**check))
            pieces.append(b)
        groups.append(summary(kind,a,np.mean(pieces,axis=0)))
        print(kind,groups[-1]['sq01_rank'],groups[-1]['orig10_kept'],groups[-1]['shift_km'],flush=True)
    for j,lim in enumerate([15,30,60,90]):
        # Midpoint integration in one-degree bins. End-point weight retained until common normalization.
        ss=[];dd=[];wt=[];flags=[]
        for ang in np.arange(-lim+.5,lim,1.):
            s,d,ok,x,y=move(q,'uniform',rng,ang)
            ss.append(s[ok]);dd.append(d[ok]);wt.append(q.weight.values[ok]);flags.append(q.weight.values[ok].sum())
        s=np.concatenate(ss);d=np.concatenate(dd);w=np.concatenate(wt)
        b=modelB(s,d,w,r=2)
        groups.append(summary('uniform'+str(lim),a,b))
        controls.append(dict(deg=lim,step=1.,kept=np.mean(flags),out=w[(s<se[0])|(s>=se[-1])|(d<de[0])|(d>=de[-1])].sum()/w.sum()))
        print('angle',lim,'kept',np.mean(flags),groups[-1]['sq01_rank'],flush=True)
    o=pd.DataFrame(rows)
    o.to_csv(P105/'permutations.csv',index=False,float_format='%.12g')
    v=pd.DataFrame(groups)
    v.to_csv(P105/'averages.csv',index=False,float_format='%.12g')
    pd.DataFrame(controls).to_csv(P105/'uniform.csv',index=False,float_format='%.12g')
    print(v[['case','prob_det','after_b','win_x','win_y','sq01_rank','sq01_p','orig10_kept','orig10','shift_km']].round(5).to_string(index=False))
if __name__=='__main__':run()
