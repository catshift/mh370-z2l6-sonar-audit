"""Higher resolution BRAN2020 and CAWCR ocean forcing for the first 54 days."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
sys.path.insert(0,str(ROOT.parent/'phase5'))
from coastal_fields import *
TAG='sar'
BOX=(68.,-49.6,118.4,-10.4)
def collect(kind):
    folder=CACHE/TAG
    folder.mkdir(exist_ok=True)
    jobs=list(work(kind,START,START+timedelta(days=54)))
    return [fetch(job,folder,BOX) for job in jobs],jobs,folder
def main():
    info=[];records=[]
    with ThreadPoolExecutor(2) as pool:a=list(pool.map(collect,['current','wave']))
    for kind,(paths,jobs,folder) in zip(['current','wave'],a):
        assert all(paths)
        store(kind,jobs,TAG,folder)
        for path,job in zip(paths,jobs):
            records.append(dict(name=path.name,size=path.stat().st_size,uri=link(job,BOX)))
        info+=fields.prepare(kind,TAG)
    pd.DataFrame(info).to_csv(ROOT/'field_checks_sar.csv',index=False,float_format='%.8g')
    pd.DataFrame(records).to_csv(ROOT/'sar_sources.csv',index=False)
if __name__=='__main__':main()
