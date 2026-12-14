"""Acquire the full spatial grids around the four Pleiades frames. Cache with phase 5."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'phase5'))
import subsets as s,fields
from datetime import date
from concurrent.futures import ThreadPoolExecutor
def grab(kind):
    tag='march'
    folder=s.CACHE/tag
    folder.mkdir(exist_ok=True)
    box=(83,-44,103,-26)
    jobs=list(s.work(kind,date(2014,3,8),date(2014,3,31)))
    files=[s.fetch(job,folder,box) for job in jobs]
    assert all(files)
    return jobs
def main():
    import pandas as pd
    info=[]
    with ThreadPoolExecutor(2) as pool:
        wave,water=list(pool.map(grab,['wave','current']))
    for k,jobs in [('wave',wave),('current',water)]:
        s.store(k,jobs,'march',s.CACHE/'march')
        info+=fields.prepare(k,'march')
    pd.DataFrame(info).to_csv(ROOT/'field_checks_march.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()
