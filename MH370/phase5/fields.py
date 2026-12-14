"""Prepare regular, coast-filled int16 arrays for fast vector-field interpolation in drift.cpp."""
from pathlib import Path
from datetime import date
import numpy as np,pandas as pd
import hashlib,sys
from scipy.ndimage import distance_transform_edt
import subsets as s
from subsets import HOME,CACHE
spec={'current':(('u','v'),-32768,1.),'wave':(('uuss','vuss','uwnd','vwnd'),-32767,.25)}
def preview(end=date(2014,10,31)):
    s.store('current',list(s.work('current',s.START,end)),'pilot')
def prepare(kind,phase):
    tags={'pilot':['pilot'] if kind=='current' else [0],'first':[0],'full':[0,1]}.get(phase,[phase])
    keys,bad,dt=spec[kind]
    arrays=[]
    info=[]
    target=CACHE/f'{kind}-{phase}-native.npy'
    for j,tag in enumerate(tags):
        path=CACHE/f'{kind}-{tag}.npz'
        with np.load(path) as z:
            data=np.ascontiguousarray(np.stack([z[v] for v in keys],axis=-1))
            t,x,y=z['t'],z['x'],z['y']
        h=hashlib.sha256(data.tobytes()).hexdigest()
        if j==0:
            t0,x0,y0=t,x,y
            dry=data[0,:,:,0]==bad
            accessor=distance_transform_edt(dry,return_distances=False,return_indices=True)
            assert np.allclose(np.diff(y),np.diff(y).mean(),atol=2.e-5)
            assert np.allclose(np.diff(x),np.diff(x).mean(),atol=2.e-5)
        else:
            assert np.allclose(x,x0) and np.allclose(y,y0) and abs(t[0]-last-dt)<1.e-4
        assert np.allclose(np.diff(t),dt,atol=.001)
        last=t[-1]
        for key,v in enumerate(keys):
            mask=(data[:,:,:,key]==bad)
            other=(mask!=dry[None,:,:]).sum()
            info.append(dict(kind=kind,block=tag,var=v,sha256_interleaved_i16=h,first=t[0],last=t[-1],nt=len(t),
                  left=x[0],right=x[-1],nx=len(x),bottom=y[0],top=y[-1],ny=len(y),dry=dry.sum(),non_static=other))
            if other:
                if other>len(t)*len(x)*len(y)*.002:raise ValueError((v,other))
                for step in np.flatnonzero((mask!=dry[None,:,:]).any(axis=(1,2))):
                    m0=mask[step]
                    ix=distance_transform_edt(m0,return_distances=False,return_indices=True)
                    data[step,:,:,key][m0]=data[step,ix[0][m0],ix[1][m0],key]
        data[:,dry,:]=data[:,accessor[0][dry],accessor[1][dry],:]
        assert (data>-32000).all()
        arrays.append(data)
    total=np.concatenate(arrays,axis=0) if len(arrays)>1 else arrays[0]
    assert total.shape==(round((last-t0[0])/dt)+1,len(y),len(x),len(keys))
    cfg=np.array([*total.shape[:3],t0[0],1/dt,y0[0],1/np.diff(y0).mean(),x0[0],1/np.diff(x0).mean()])
    np.save(target,total)
    np.save(target.with_name(target.stem+'-cfg.npy'),cfg)
    print(kind,phase,total.shape,cfg.round(4),flush=True)
    return info
def load(kind,phase):
    file=CACHE/f'{kind}-{phase}-native.npy'
    a=np.load(file,mmap_mode='r');q=np.load(file.with_name(file.stem+'-cfg.npy'))
    assert a.dtype==np.int16 and np.array_equal(q[:3],a.shape[:3]) and a.shape[3]==len(spec[kind][0])
    return a,q
def setup(phase):
    from region import regions
    assert phase in ['pilot','first','full',*regions]
    if phase=='pilot':preview()
    info=[]
    for w in ['current','wave']:info+=prepare(w,phase)
    pd.DataFrame(info).to_csv(HOME/f'field_checks_{phase}.csv',index=False,float_format='%.6f')
if __name__=='__main__':setup(sys.argv[1])
