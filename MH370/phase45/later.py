"""Check the following two days not used to select orbital geometry; same 18 kn ordering test."""
from reception import *
sys.path.insert(0,str(HERE.parent/'phase43'))
import clockbound as cb
a.LOC=HERE;a.CACHE=HERE/'.cache'
def dataset():
    f,_=cb.fine_track()
    lo,hi=cb.clock_limits(f)
    z=f.query('day>=6 and day<=10').copy()
    v=z.sec.cumsum()
    z['mid']=cb.BASE+pd.to_timedelta((lo+hi)/2+v-v[z.day==7].max(),unit='s')
    assert list(z.mid[:7])==list(fixes().mid)
    return z.reset_index(drop=True)
def more():
    f=dataset()
    t=np.arange(-43200,43200,10)
    rows=[]
    for w in f.itertuples():
        arr=[]
        for n in sats:
            e,d,ep=observation(n,w.mid,t,w.x,w.y)
            arr.append(e)
        rows.append(np.array(arr))
    z=np.stack(rows)
    scores=[];rr=[]
    for label,idx in [('first',slice(0,7)),('following',slice(7,None)),('all',slice(None))]:
        q=z[idx,:,:]
        for cutoff in [0,5,10]:
            for pair in [True,False]:
                x=q[:,:2,:] if pair else q
                v=x.max(axis=1)
                cnt=(v>cutoff).sum(axis=0)
                mid=cnt[len(cnt)//2]
                scores.append(dict(portion=label,V_only=pair,elevation=cutoff,n=len(q),visible=mid,mean=cnt.mean(),
                            max=cnt.max(),proportion=(cnt>=mid).mean(),stronger=(cnt>mid).mean(),
                            offset_first_max_sec=t[cnt.argmax()]))
                if not pair and cutoff==0:
                    rr.append(pd.DataFrame(dict(section=label,offset=t,seen=cnt)))
    d=pd.DataFrame(scores)
    d.to_csv(HERE/'extension.csv',index=False,float_format='%.8f')
    print(d.query("not V_only").round(5).to_string(index=False))
    p=f[['mid']].copy()
    for i,n in enumerate(sats):p[NAMES[n]]=z[:,i,len(t)//2]
    p.to_csv(HERE/'angles.csv',index=False,float_format='%.6f')
    print(p.iloc[7:].round({'V1':1,'V2':1,'FM39':1}).to_string(index=False))
    pd.concat(rr).to_csv(HERE/'sweep.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':more()
