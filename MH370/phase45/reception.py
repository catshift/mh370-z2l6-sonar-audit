"""Earth visibility check for a time bound inferred with no orbital data."""
from satellite import *
from scipy.optimize import brentq
sats=[37840,38047,33063]
def fixes():
    p=pd.read_csv(HERE.parent/'phase43'/'passage.csv',parse_dates=['earliest','latest'])
    p['mid']=p.earliest+(p.latest-p.earliest)/2
    return p
def run():
    p=fixes()
    shifts=np.arange(-43200,43200,10)
    target=np.arange(-52,53,1)
    total=[];ranges=[];detail=[]
    for r in p.itertuples():
        values=[];windows=[]
        for n in sats:
            elev,rng,epoch=observation(n,r.mid,shifts,r.x,r.y)
            el,ra,ep=observation(n,r.mid,target,r.x,r.y)
            values.append(elev)
            windows.append(el)
            detail.append(dict(index=r.Index,mid=r.mid,x=r.x,y=r.y,sat=NAMES[n],tle_epoch=epoch,age_hr=(r.mid-epoch).total_seconds()/3600,
                        mid_el=el[52],min_el=min(el),max_el=max(el),km=ra[52],visible=(el>0).sum()))
        total.append(np.array(values))
        ranges.append(np.array(windows))
    q=pd.DataFrame(detail)
    q.to_csv(HERE/'geometry.csv',index=False,float_format='%.7f')
    print(q.pivot(index='mid',columns='sat',values='mid_el').round(2).to_string())
    z=np.stack(total)
    w=np.stack(ranges)
    rows=[];stats=[]
    for ids in [[0],[1],[2],[0,1],[0,1,2]]:
        best=z[:,ids,:].max(axis=1);probe=w[:,ids,:].max(axis=1)
        for cut in [0,5,10]:
            score=(best>cut).sum(axis=0)
            win=(probe>cut).sum(axis=0)
            name='_'.join(NAMES[sats[i]] for i in ids)
            stats.append(dict(group=name,cut=cut,middle=win[52],min=win.min(),max=win.max(),best24=score.max(),mean=score.mean(),
                inclusive=np.mean(score>=win[52]),exclusive=np.mean(score>win[52]),all=np.mean(score==len(p))))
            if len(ids)==3:
                rows.append(pd.DataFrame(dict(cut=cut,offset=shifts,num=score)))
    m=pd.DataFrame(stats)
    m.to_csv(HERE/'controls.csv',index=False,float_format='%.8f')
    print(m.tail(6).round(4).to_string(index=False))
    pd.concat(rows).to_csv(HERE/'shift.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print('critical elevations')
    print(q[q['index']==2][['sat','min_el','mid_el','max_el']].round(3))
if __name__=='__main__':sanity();run()
