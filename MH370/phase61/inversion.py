"""Out-of-area replay of first-stage reverse end grid on the new sites. All model restrictions retained."""
from pathlib import Path
import sys
P61=Path(__file__).resolve().parent
sys.path.insert(0,str(P61.parent/'phase17'))
from bridge import *
def subjects():
    a=pd.read_csv(P61.parent/'phase60'/'summary.csv')
    b=pd.read_csv(P61.parent/'phase49'/'sites.csv')
    v=[(r.tag,r.cx if r.survive else r.x,r.cy if r.survive else r.y,'kept' if r.survive else 'weak') for r in a.itertuples()]
    v.extend((r.label,r.lon,r.lat,'prior') for r in b.itertuples() if r.label.startswith('T'))
    v.append(('B0006',*targets().query("id=='B0006'")[['lon','south']].iloc[0].mul([1,-1]).tolist(),'control'))
    d=pd.DataFrame(v,columns=['id','lon','lat','source'])
    d['south']=-d.lat
    d['res20']=co.link(co.T1,d.lon.to_numpy(),d.lat.to_numpy(),6.096,0.,0.)[0]-18400
    return d
def single(r):return testsite(r,step=5,angle_step=15,dur=120.)
def run():
    d=subjects()
    d.to_csv(P61/'sites.csv',index=False,float_format='%.9f')
    start=time.time()
    rows=[]
    with cf.ThreadPoolExecutor(4) as pool:
        for j,answers in enumerate(pool.map(single,d.itertuples(index=False))):
            rows.extend(answers)
            print(j,answers[0]['id'],round(time.time()-start,1),flush=True)
    t=pd.DataFrame(rows)
    assert (t.passed1<=t.passed2).all() and (t.passed2<=t.left).all()
    t.to_csv(P61/'ends.csv.gz',index=False,float_format='%.9f',compression={'method':'gzip','mtime':0})
    a=t[t.group=='south11'].copy().set_index('id')
    b=t[t.group=='any'].copy().set_index('id')
    p=d.set_index('id')
    p[['n','last_2','pass1','pass2','best','degrees_1','degrees_2']]=a[['tested','eligible','passed1','passed2','best','smallest1','smallest2']]
    p[['unrestricted1','unrestricted2','free_best']]=b[['passed1','passed2','best']]
    p.to_csv(P61/'results.csv',float_format='%.8f')
    print(p[['res20','last_2','best','degrees_1','degrees_2','free_best']].round(3).to_string(),flush=True)
if __name__=='__main__':run()
