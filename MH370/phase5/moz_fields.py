"""Regional forcing for an independent 61-day replication at the two Mozambique dates."""
from coastal_fields import *
TAG='moz'
# Four tenths align to global wave grid. Domains chosen after inspecting aggregate coast counts.
FIRST=598
LAST=722
BOX=(29.2,-39.6,64,-3.2)
def grab(kind):
    folder=CACHE/TAG
    folder.mkdir(exist_ok=True)
    jobs=list(work(kind,START+timedelta(days=FIRST),START+timedelta(days=LAST)))
    return [fetch(job,folder,BOX) for job in jobs],jobs,folder
def main():
    info=[]
    with ThreadPoolExecutor(2) as pool:a=list(pool.map(grab,['current','wave']))
    for kind,(paths,jobs,folder) in zip(['current','wave'],a):
        assert all(paths)
        store(kind,jobs,TAG,folder)
        info+=fields.prepare(kind,TAG)
    pd.DataFrame(info).to_csv(HOME/'field_checks_moz.csv',index=False,float_format='%.8g')
if __name__=='__main__':main()
