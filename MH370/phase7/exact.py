"""Confirm the selected PHR4 permutation results by exhaustive combination enumeration."""
from clusters import *
import ctypes as ct
sys.path.insert(0,str(ROOT.parent))
from native import library,ptr
def exact():
    q=objects().query('scene==4')
    assert len(q)==36 and (q.rating==5).sum()==9
    d=cdist(locations(q),locations(q))
    np.fill_diagonal(d,np.inf)
    k=np.flatnonzero(q.rating==5)
    obs=stats(d[np.ix_(k,k)][None,:,:])[0]
    val=np.empty(11)
    lib=library(ROOT/'exact.cpp')
    lib.enumeration.argtypes=[ct.c_void_p]*3
    lib.enumeration.restype=None
    lib.enumeration(ptr(d),ptr(obs),ptr(val))
    assert int(val[0])==math.comb(36,9)
    b=pd.read_csv(ROOT/'permutation.csv').query('scene==4 and level==5').copy()
    assert np.max(abs(np.abs(obs)-b.observed.to_numpy()))<1e-6
    b['draws']=int(val[0]);b['count']=val[1:6].astype('i8');b['fraction']=b['count']/b.draws
    b['null_mean']=np.abs(val[6:]);b['exact']=True
    print(b[['stat','observed','null_mean','count','draws','fraction']].round(7).to_string(index=False))
    b.to_csv(ROOT/'exact.csv',index=False,float_format='%.10f')
if __name__=='__main__':exact()
