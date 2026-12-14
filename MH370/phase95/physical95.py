"""Sensitivity to an inland station and to the conversion from energy to ground motion. No aircraft source assumed."""
import sys,time
from pathlib import Path
P95=Path(__file__).resolve().parent
sys.path.insert(0,str(P95.parent/'phase94'))
from paired94 import *
def add_base(waves,base,seeds,jitter,t0,pt,land_s=0.,energy=0.,full=False):
    tt,d=tau(*pt)
    signal=5.5*np.sqrt(np.median(d)/d)*np.exp(-.00015*(d-np.median(d)))*[1.,1.,1.,.60]
    work=base.copy()
    r={}
    for j,s in enumerate(ST):
        hz=s[-1]
        arrival=t0+tt[j]+jitter[j]-(land_s if j==3 else 0.)
        target=signal[j]
        if energy:
            # Use the same received waveform shape but normalise its time-integrated square.
            # Conversion in units of 1e-8 (m/s)/Pa. Attenuation referenced to 2000 km.
            n=round(hz*arrival)
            bg=bp(waves[j][n-120*hz:n+120*hz],hz,1.,min(10.,.425*hz))
            noise=np.median(abs(bg-np.median(bg)))*1.4826
            seconds=np.sum(pulse(seeds[j],hz,d[j])**2)/hz
            v=1.e-8*energy*np.sqrt(3.2e8*1.5e6/(2*np.pi*d[j]*1000.*1000.*seconds))*np.exp(-.00015*(d[j]-2000.))
            if j==3:v*=.60
            target=v/noise
            r.update({s[1]+'_snr':target,s[1]+'_v':v*1.e9,s[1]+'_bg':noise*1.e9,s[1]+'_duration':seconds})
        inject(waves[j],work[j],hz,arrival,seeds[j],d[j],target,full)
    return np.stack([bank(z) for z in work]),r
def run(nrep=48,whole=12):
    tic=time.perf_counter()
    data=setup()
    meshes={'orig':grid(*data[0][:2]),'arc93':arc_grid()}
    co=pd.read_csv(P/'coast.csv').query('group=="GA"').sort_values('y')
    rows=[]
    for ix,day in enumerate(DAYS[1:]):
        base,valid=actual(day)
        if not valid.all():continue
        assert day!='0308'
        waves=[raw(day,j)[0] for j in range(4)]
        for ik in range(nrep):
            k=ix*nrep+ik
            loc,t0,block,jitter,seeds=draw(k,data,nrep)
            if block!=-1:continue
            times=t0+np.arange(-150.,151.,2.)
            x,y=pt=loc['GA']
            lag=np.interp(y,co.y,co.earlier_5)
            for name,early,energy in [('point',0,0),('inland',lag,0),('whole',0,0),('low',lag,1),('mid',lag,2),('high',lag,5)]:
                if name=='whole' and ik>=whole:continue
                b,r=add_base(waves,base,seeds,jitter,t0,pt,early,energy,full=(name=='whole'))
                for model,coords in meshes.items():
                    for count in [4,3]:
                        if count==3 and name in ('inland','whole'):continue
                        m,_=score(b,np.arange(4)<count,coords,times)
                        km=sphere(x,y,m['x'],m['y'])
                        rows.append(dict(k=k,day=day,test=name,model=model,stations=count,tx=x,ty=y,t0=t0,lag=early,
                            dist=km,ae=abs(y-m['y']),dt=m['t']-t0,found=m['c']>THRESH,**r,**m))
        print(day,len(rows),round(time.perf_counter()-tic,1),flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(P95/'results.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))
    print(a.groupby(['test','model','stations']).found.agg(['size','mean']).round(4))
if __name__=='__main__':run()
