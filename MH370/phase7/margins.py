"""Exploratory extension after the best M32 covariance lay at both initial upper boundaries."""
from altimeter import *
EXTRA=[('M32',L,T) for L,T in itertools.product([90,125,160,210,280],[9,16,24,36,72]) if ('M32',L,T) not in PARAMS]
EXTRA += [('SE',L,T) for L,T in itertools.product([65,90],[24,36,72])]
def main():
    q=observations()
    runs=[]
    folder=CACHE/'gp'/'all'
    folder.mkdir(exist_ok=True,parents=True)
    for conf in EXTRA:
        path=folder/(key(*conf)+'.npy')
        if path.is_file():p=np.load(path)
        else:
            p=loo(q,conf);np.save(path,p)
        v=scores(q,p,conf)
        print(key(*conf),round(v.mae.mean(),6),flush=True)
        runs.append(v)
    out=pd.concat(runs,ignore_index=True)
    out.to_csv(ROOT/'loo_extras.csv.gz',index=False,float_format='%.9f',compression=dict(method='gzip',mtime=0))
    s=out.groupby(['key','kernel','length','days'],as_index=False).agg(tracks=('track','size'),mae=('mae','mean'),
        raw=('raw','mean'),control=('control','mean'),rmse=('rmse','mean'),corr=('corr','mean')).sort_values('mae')
    s.to_csv(ROOT/'loo_extras_params.csv',index=False,float_format='%.9f')
if __name__=='__main__':main()
