"""Run the local advection kernel. All times in days from 2014-03-08 00:00 UTC."""
from fields import HOME,CACHE,load
from coasts import W,S,E,N
import numpy as np,pandas as pd
import time,sys,ctypes as ct
from native import library,ptr
def vec(size,angle):
    d=np.deg2rad(angle)
    return [size*np.cos(d),size*np.sin(d)]
def flow(wind=0,theta=0,extra=0,angle=0,wave=0,turn=0,water=1):
    return np.array([water,*vec(wind,theta),*vec(extra,angle),*vec(wave,turn)],'d')
models={'static':flow(water=0),'current':flow(),'wind005':flow(.005),'wind010':flow(.01),
        'wind012':flow(.012),'wind015':flow(.015),'wind020':flow(.02),
        'stokes':flow(wave=1),'stokes05':flow(wave=.5),'stokes15':flow(wave=1.5),
        'extra10':flow(.012,0,.1,10),'extra20':flow(.012,0,.1,20),
        'total20':flow(.012,20,.1,20),'total10':flow(.012,10,.1,10),
        'wave10':flow(extra=.1,angle=10,wave=1),'wave20':flow(extra=.1,angle=20,wave=1),
        'wave0':flow(extra=.1,wave=1),'wave16':flow(extra=.1,angle=16,wave=1),
        'waveTotal20':flow(extra=.1,angle=20,wave=1,turn=20),'fast':flow(.03,20),
        'fast018':flow(.033,18),'extra0':flow(.012,0,.1,0),
        'wind012L':flow(.012,20),'wavehalf20':flow(extra=.1,angle=20,wave=.5)}
def params(x,y,t,model,K=0,capture=1,key=None):
    w=models[model] if isinstance(model,str) else model
    x,y,t=np.broadcast_arrays(x,y,t)
    n=x.size
    p=np.empty((n,13),'d')
    p[:,:3]=np.column_stack((x.ravel(),y.ravel(),t.ravel()))
    p[:,3:10]=w
    p[:,10]=K;p[:,11]=capture;p[:,12]=np.arange(n) if key is None else key
    return p
def hav(x,y,X,Y):
    k=np.pi/180
    return 12742*np.arcsin(np.minimum(1,np.sqrt(np.sin((y-Y)*k/2)**2+np.cos(y*k)*np.cos(Y*k)*np.sin((x-X)*k/2)**2)))
class Engine:
    def __init__(self,phase='first',grid=100,buffer=0,jobs=6):
        self.phase=phase
        self.water,w=load('current',phase)
        self.wave,a=load('wave',phase)
        self.start=max(w[3]-.5/w[4],a[3])
        self.end=min(w[3]+(w[0]-.5)/w[4],a[3]+a[0]/a[4])
        self.extent=tuple(np.round([max(w[7],a[7]),max(w[5],a[5]),
                min(z[7]+(z[2]-1)/z[8] for z in [w,a]),min(z[5]+(z[1]-1)/z[6] for z in [w,a])],4))
        assert 29<=self.extent[0] and -50<=self.extent[1] and self.extent[2]<=120 and self.extent[3]<=-3
        if phase in ('pilot','first','full'):assert self.extent==(29.,-50.,119.9,-3.2)
        self.w=w;self.a=a
        self.mask(grid,buffer)
        self.lib=library(HOME/'drift.cpp',True)
        for fname in ['drift','velocity','coast_crossing']:getattr(self.lib,fname).restype=None
        self.lib.drift.argtypes=[ct.c_int,ct.c_int,ct.c_double,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_uint64,ct.c_int]+[ct.c_void_p]*8
        self.jobs=jobs
    def mask(self,grid=100,buffer=0):
        file=CACHE/f'coast-{grid}-{buffer}.npz'
        z=np.load(file)
        self.land=z['coast'];self.near=z['near']
        assert np.array_equal(z['base'],[W,S,grid])
        assert self.land.shape==((N-S)*grid,(E-W)*grid) and self.near.shape==((N-S)*10,(E-W)*10)
        self.cfg=np.r_[self.w,self.a,self.extent,self.land.shape[::-1],grid,self.near.shape[1],W,S].astype('d')
        assert len(self.cfg)==28
    def positions(self,p,days,h=.25,stride=0,first=0,seed=370,jobs=None,skip=0):
        p=np.ascontiguousarray(p,dtype='d')
        steps=round(days/h)
        assert np.isclose(steps*h,days) and 0<=first<=steps and steps>=0 and stride>=0 and 0<=skip<2**31-steps
        assert p.ndim==2 and p.shape[1]==13 and np.isfinite(p).all() and (p[:,10]>=0).all()
        assert p[:,2].min()+min(0.,days)>=self.start-1.e-6 and p[:,2].max()+max(0.,days)<=self.end+1.e-6
        result=np.empty((len(p),6),'d')
        a=None
        if stride:a=np.empty((1+(steps-first)//stride,len(p),2),dtype='f')
        self.lib.drift(len(p),steps,h,stride,first,p.shape[1],jobs or self.jobs,seed,skip,
                   ptr(self.cfg),ptr(self.water),ptr(self.wave),ptr(self.land),ptr(self.near),
                   ptr(p),ptr(result),ptr(a) if stride else None)
        assert np.isfinite(result).all()
        return result,a
    def velocity(self,p):
        q=np.ascontiguousarray(p[:,:10],dtype='d')
        assert q.shape==(len(p),10)
        out=np.empty((len(q),2),'d')
        self.lib.velocity(len(p),ptr(self.cfg),ptr(self.water),ptr(self.wave),ptr(q),ptr(out))
        return out
    def cross(self,lines):
        x=np.ascontiguousarray(lines,'d')
        assert x.ndim==2 and x.shape[1]==4 and np.isfinite(x).all()
        assert x[:,0].min()>=29 and x[:,0].max()<=120 and x[:,1].min()>=-50 and x[:,1].max()<=-3
        out=np.empty((len(x),2),'d')
        self.lib.coast_crossing(len(x),ptr(self.cfg),ptr(self.land),ptr(self.near),ptr(x),ptr(out))
        return out
if __name__=='__main__':
    a=Engine(sys.argv[1] if len(sys.argv)>1 else 'pilot')
    p=params(np.linspace(90,94,10000),-35.,0.,'wave20',300.)
    t=time.perf_counter()
    x,g=a.positions(p,210,stride=4)
    print('particles',len(p),'elapsed',round(time.perf_counter()-t,3),'duration',a.end,'mean final',x.mean(axis=0),flush=True)
