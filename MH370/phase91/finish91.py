"""Attach variable sink histories to a joint cruise solution. All dates UTC."""
from fine91 import *
from verify90 import review
def candidates():
    a=pd.read_csv(P91/'fine.csv')
    return a[(a.revised_score<=10)&(a.revised_gap<1e-6)&(a.miss<=1)&(abs(a.over)<5.)&~a.boundary].copy()
def init():
    x,y=site()
    a=candidates()
    z=a[['ref','x0','y0','a0','h0','v0']].merge(profiles(10),how='cross')
    d=trial(z,x,y,2.)
    k=d[d.diagnostic&d.clean&(d.older_min>=0.)&(d.cas_max<326.)].sort_values('short_max')
    print('tested',len(z),'strict nominal',len(k),flush=True)
    t=k.groupby('ref').head(8).reset_index(drop=True)
    s=evaluate(t,x,y,.05)
    s['both_pass']=s.diagnostic&(s.older_min>=0.)&s.clean
    s.to_csv(P91/'end.csv',index=False,float_format='%.11g')
    print(s[s.both_pass].sort_values('short_max').drop_duplicates('ref')[['ref','idx','bt1','bt2','w1','w2','tf','w3','fpm','n_max','cas_max','short_min','short_max','older_min']].round(5).to_string(index=False))
def bundle():
    x,y=site()
    q=pd.read_csv(P91/'end.csv')
    q=q[q.both_pass].sort_values('short_max').drop_duplicates('ref')
    rows=[];pts=[];checks=[];mode=[]
    for ref in [3,6,10,12,13]:
        b=candidates().query('ref==@ref').iloc[0]
        i=(int(b.tid),b.fl,b.slow)
        h=row(i)[3]
        p=b[h.limits()[0]].to_numpy(float)[None,:]
        j=int(q[q.ref==ref].idx.iloc[0])
        # Same fixed parameters, no retraining.
        for step in (80.,20.,5.,2.):
            u=eval91(i,'joint',p,step)
            u['ref']=ref
            mode.append(u)
        pa,t,pack,track=review(i,j,p)
        for f in [pa,t,pack,track]:f['ref']=ref
        t['impact']=pa.impact.values[0]
        checks.append(t)
        rows.append(pack);pts.append(track)
    p=pd.concat(rows);r=pd.concat(checks);a=pd.concat(mode);v=pd.concat(pts)
    a.to_csv(P91/'replay.csv',index=False,float_format='%.12g')
    p.to_csv(P91/'packets.csv',index=False,float_format='%.10g')
    r.to_csv(P91/'sensitivity.csv',index=False,float_format='%.10g')
    v.to_csv(P91/'track.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    print(r.query('step==.05').groupby('ref').agg({'n_hi':'max','cas_hi':'max','older_lo':'min','short_hi':'max','impact':'first'}))
    print(a.groupby('ref')[['over','miss','revised_score']].agg(['min','max']).round(5))
if __name__=='__main__':init();bundle()
