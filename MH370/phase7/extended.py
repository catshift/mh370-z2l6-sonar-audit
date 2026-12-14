"""Add surrounding tracks and time buffers for a withheld-track experiment."""
from rads import *
CYCLES=plans+[('j2',208,254,84.59,281.11,360*10/127,'2014-02-23T14:30:00',6745.85),
              ('j2',211,254,84.58,281.09,360*10/127,'2014-03-25T08:27:00',6745.85)]
BOX=(84.0,-42.,100.,-29.)
def main():
    tasks=choose(CYCLES,-8.8,24.0,15)
    print('tasks',len(tasks),flush=True)
    data=[]
    with ThreadPoolExecutor(4) as pool:
        for j,(a,p) in enumerate(zip(tasks,pool.map(fetch,tasks))):
            if p is None:
                print('missing',a['track'],flush=True)
                continue
            q=values(a,p,BOX,-8.,23.)
            if len(q):data.append(q)
            if j%25==0:print(j,flush=True)
    s=pd.DataFrame(tasks)
    s.to_csv(ROOT/'extended_sources.csv',index=False,float_format='%.8f')
    q=pd.concat(data,ignore_index=True)
    q.to_csv(ROOT/'extended.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    old=pd.read_csv(ROOT/'radar_obs.csv.gz').query('window and ok')
    chk=old.merge(q,on=['track','raw_index'],suffixes=('_a','_b'),validate='1:1')
    assert len(chk)==len(old) and np.allclose(chk.ssh_a,chk.ssh_b)
    print(s.assign(dx=s.actual_lon-s.est_x,dt=s.day-s.est_day).groupby(['sat','cycle'])[['dx','dt']].agg(['min','max']).round(3))
    print(q[q.ok].groupby('sat').track.agg(['size','nunique']))
if __name__=='__main__':main()
