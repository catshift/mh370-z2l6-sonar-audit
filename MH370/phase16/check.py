"""Small independent checks, including all 603 primary window pairs and the two-site count."""
from energy import *
def check():
    w=pd.read_csv(ROOT/'windows.csv.gz')
    c=pd.read_csv(ROOT/'availability.csv')
    q=c[c.speed.eq('near')].set_index(['site','mode'])
    for site,g in w.groupby('site'):
        ps=[]
        for pad,mode in [(False,'full'),(True,'inner')]:
            viable=[]
            for sns,extra in [([3315,3376],5),([3274,3275],25),([3250],5)]:
                any0=np.zeros(len(g),bool)
                for sn in sns:
                    r=records().query('sn==@sn and start<6000 and stop>1000')
                    d=g['dist'+str(sn)]
                    a=g.emit+d/1500-extra*pad
                    b=g.emit+d/1486+extra*pad
                    for row in r.itertuples():any0|=(a>=row.start)&(b<=row.stop)
                viable.append(any0)
            n=[v.sum() for v in viable]+[(viable[0]&viable[1]).sum(),np.logical_and.reduce(viable).sum()]
            assert n==q.loc[(site,mode),['Perth','Portland','Scott','PP','three']].tolist()
            ps.append(n[-2:])
        assert ps=={'S35':[[26,26],[0,0]],'A80':[[956,956],[0,0]],'A83':[[19,0],[3,0]]}[site]
    p=usable(frames())
    refs=pd.read_csv(ROOT/'reference.csv.gz').query("source=='motion' and pair=='PV' and not variable and method=='matched'")
    row=pd.read_csv(ROOT/'swaps.csv').query("source=='motion' and pair=='PV' and not variable and band=='main'").iloc[0]
    # Direct comparison against actual per-frame timestamps, with no cycle rounding or peak lookup table.
    a=w[[f'arr{sn}' for sn in (3315,3376,3274,3275)]]
    r=records()
    def brute(lag):
        states=[]
        for sns in [[3315,3376],[3274,3275]]:
            result=np.full(len(a),-np.inf)
            for sn in sns:
                for rec in r.query('sn==@sn and start<5100 and stop>2100').itertuples():
                    rel=a[f'arr{sn}'].to_numpy()-rec.start
                    use=np.flatnonzero((rel>=6.)&(rel<=301.))
                    if not len(use):continue
                    t=p[(p.sn==sn)&(p.seq==rec.seq+lag)]
                    x=t.rel.to_numpy();z=t.local_main.to_numpy()
                    result[use]=np.maximum(result[use],[np.max(z[(x>v-4)&(x<=v+4)]) for v in rel[use]])
            states.append(result)
        z=np.minimum(*states)
        return np.max(z),np.isfinite(z).sum()
    val,n=brute(0)
    assert n==1329 and abs(row.score-val)<.00001
    for r0 in refs.iloc[::11].itertuples():assert abs(brute(r0.shift)[0]-r0.main)<.00001
    print('Verified two-site counts, all primary time windows and nine control scans.',val,n)
if __name__=='__main__':check()
