"""Acquire higher-resolution forcing for 61-day, end-of-drift checks."""
from subsets import *
import fields,pandas as pd
REGIONS={'kojani':(775,837,(36,-22,62,-3.2)),'bernache':(734,796,(48,-32,74,-12))}
def prepare_site(tag,kind):
    a,b,box=REGIONS[tag]
    folder=CACHE/tag
    folder.mkdir(exist_ok=True)
    jobs=list(work(kind,START+timedelta(days=a),START+timedelta(days=b)))
    return [fetch(job,folder,box) for job in jobs],jobs,folder
def main():
    for tag in REGIONS:
        with ThreadPoolExecutor(2) as pool:
            a=list(pool.map(lambda k:prepare_site(tag,k),['current','wave']))
        info=[]
        for kind,(paths,jobs,folder) in zip(['current','wave'],a):
            assert all(paths)
            store(kind,jobs,tag,folder)
            info+=fields.prepare(kind,tag)
        pd.DataFrame(info).to_csv(HOME/f'field_checks_{tag}.csv',index=False,float_format='%.7g')
if __name__=='__main__':main()
