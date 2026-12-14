"""Run fixed seed pairs. Each task is a local independent numerical fit, with a private log."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[var]='1'
from restore104 import *
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
def task(pair):
    i,goal=pair
    for kind in 'ab':
        stem=C104/f'{kind}_{goal}_{i}'
        if stem.with_suffix('.csv.gz').exists() and (C104/(stem.name+'_trace.csv')).exists():continue
        with open(stem.with_suffix('.log'),'w',encoding='utf8') as log,redirect_stdout(log):
            restore(kind,i,goal)
    return pair
if __name__=='__main__':
    t=perf_counter()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
        for j,r in enumerate(pool.map(task,[(s,f) for s in range(33) for f in [240,252]])):
            print(j+1,'/66',*r,round(perf_counter()-t),flush=True)
