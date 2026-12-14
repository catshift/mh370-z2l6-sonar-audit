"""Hold route-ray intersections fixed. Check every night-66 peak, including clusters."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase18'))
import scene as s
def main():
    a=pd.read_csv(P/'peaks.csv').query('day==66').copy()
    t=pd.read_csv(P/'targetA.csv').iloc[0]
    a['target']=a.lat.eq(t.lat)&a.lon.eq(t.lon)
    d=s.read(box=(90.3,2.3,95.7,8.7))
    for k,r in a.iterrows():
        # Nearest projected WB cell and highest distinct value within 450 m.
        i,j,v=s.target(d,r.lon,r.lat,.45)
        p,q=np.mgrid[i-3:i+4,j-3:j+4]
        take=(d['rad'][p,q]==v)&(d['sample'][p,q]==d['sample'][i,j])
        x=d['x'][q[take]].mean();y=d['y'][p[take]].mean()
        a.loc[k,['wb','dx_m','cloud','sample','ir']]=[v,s.geod(r.lon,r.lat,x,y)*1000,
                d['cloud'][i,j],d['sample'][i,j],d['ir'][i,j]]
    for key in ('last','all'):
        traj=pd.read_csv(P.parent/'phase19'/('overpass_'+key+'.csv.gz'))
        for threshold in [6,10]:
            g=traj[traj.score<=threshold]
            km=s.geod(a.lon.to_numpy()[:,None],a.lat.to_numpy()[:,None],
                g.px.to_numpy()[None,:],g.py.to_numpy()[None,:])
            a[f'{key}{threshold}_km']=km.min(axis=1)
            a[f'{key}{threshold}_cases']=(km<=1).sum(axis=1)
    a.to_csv(P/'field.csv',index=False,float_format='%.9f')
    print(a[['lat','lon','snr','excess_nw','wb','dx_m','cloud','last6_km','last6_cases','all6_km','last10_km']].round(3).to_string(index=False))
    print('R',a.wb.corr(a.excess_nw))
if __name__=='__main__':main()
