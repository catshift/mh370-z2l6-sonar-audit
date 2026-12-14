"""Convert the public, unaltered supplementary CSV files into validated local arrays."""
import numpy as np
import pandas as pd
from herbert import CACHE
from sst import D0
from datetime import date
AGES={'Feb25':154,'Apr5':115,'Jan17':193}
def convert(tag):
    path=CACHE/f'All_Drifters_Simulated_Trajectories_from{tag}.csv'
    nh=AGES[tag]*2+1
    time0=int((np.datetime64('2015-07-29')-np.timedelta64(AGES[tag],'D')).astype('datetime64[s]').astype(int))
    data=np.full((3,50000,nh),np.nan,dtype='f')
    used=np.zeros((50000,nh),bool)
    count=0
    for chunk in pd.read_csv(path,usecols=range(5),chunksize=600000):
        k=chunk.iloc[:,0].to_numpy(dtype=int)-1
        t=(chunk.iloc[:,4].to_numpy()-time0)/43200
        assert np.isfinite(t).all() and (t==t.astype(int)).all()
        j=t.astype(int)
        assert k.min()>=0 and k.max()<50000 and j.min()>=0 and j.max()<nh
        data[:,k,j]=chunk.iloc[:,1:4].to_numpy(dtype='f').T
        count+=len(chunk)
        used[k,j]=True
    assert used.sum()==count and used[:,0].all()
    print(tag,count,'rows per particle',np.percentile(used.sum(axis=1),[0,10,50,90,100]),
          'finite',np.isfinite(data).sum(axis=(1,2)),flush=True)
    for key,a in zip(['x','y','temp'],data):
        print(key,np.nanpercentile(a,[0,1,50,99,100]),flush=True)
    np.save(CACHE/(tag+'.npy'),data)
if __name__=='__main__':
    for tag in AGES:convert(tag)
