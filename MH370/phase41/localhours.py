"""Recheck Indian Ocean case studies in the separately interpolated hourly archive. Shared floats."""
from encounters import *
from hourly import readhourly,meta,gethourly,fetchall
def cases():
    t,x,y=observations()
    q=pd.read_pickle(CACHE/'pairs.pkl')
    v=q.query("age1<=4 and age2<=4 and (age1==0 or age2==0)").copy()
    v['lon']=x[v.i]*.001;v['lat']=y[v.i]*.001
    v=v.query("lon>=50 and lon<=115 and lat>=-45 and lat<=-20").copy()
    ids=read('id');v['id1']=ids[v['first']];v['id2']=ids[v['second']]
    hr=readhourly('id')
    return v[v.id1.isin(hr)&v.id2.isin(hr)]
def offsets():
    ends=readhourly('rowsize').cumsum(dtype='i8')
    return dict(zip(readhourly('id'),zip(np.r_[0,ends[:-1]],ends)))
def required():
    h=offsets();z=cases()
    pairs=sorted(set(z.id1)|set(z.id2))
    for k in ['time','lat','lon','gap','err_lat','err_lon','drogue_status']:
        # Enough to obtain 15.0 day matches from first simultaneous time, check the tails for repeated tracks.
        stride=meta[k+'/.zarray']['chunks'][0]
        chunks=set()
        for no in pairs:
            i,j=h[no]
            chunks.update(range(i//stride,(min(i+24*30,j)-1)//stride+1))
        for n in sorted(chunks):yield k,n
def acquire():
    tasks=list(required())
    print('hourly subsets',len(tasks),'for pairs',len(cases()),flush=True)
    fetchall(tasks,'cases')
if __name__=='__main__':acquire()
