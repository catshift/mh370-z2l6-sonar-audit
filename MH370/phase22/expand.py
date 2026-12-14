"""Additional repeated tracks, no overlap with phase21 controls; use the same cache."""
import sys
from pathlib import Path
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'phase21'))
from revisit import *
EXTRA=[x for x in range(-800,2600,16) if x not in DELTAS and dt.date(2012,4,1)<=(START+dt.timedelta(days=x)).date()<=dt.date(2020,12,31)]
def realize():
    w=times(EXTRA,OUT)
    print('date count, range',len(w),min(w.delta),max(w.delta),flush=True)
    assert not set(w.delta)&set(DELTAS)
    if 'list' in sys.argv:return
    if 'probe' in sys.argv:
        w=w.iloc[[0,37,72,103,-1]]
    with ThreadPoolExecutor(3) as pool:
        rows=list(pool.map(one,w.itertuples()))
    out=pd.DataFrame([r for q,_ in rows for r in q])
    fail=pd.DataFrame([e for _,e in rows if e],columns=['delta','fail','message'])
    print('complete layers',len(out),'failed passes',len(fail),flush=True)
    if 'probe' not in sys.argv:
        save(out,OUT/'sources.csv')
        save(fail,OUT/'failures.csv')
if __name__=='__main__':realize()
