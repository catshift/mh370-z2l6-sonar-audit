"""Higher spatial resolution local runs for two observed Pemba drifters, Mauritius, and Reunion."""
from subsets import *
regions={'pemba':(date(2014,6,21),date(2014,9,12),(37,-19,57,-3)),
         'maur':(date(2016,1,29),date(2016,3,6),(53,-26,69,-14)),
         'run':(date(2015,5,29),date(2015,7,31),(48,-31,72,-13))}
def get(kind):
    for tag,(begin,end,box) in regions.items():
        jobs=list(work(kind,begin,end))
        folder=CACHE/tag
        folder.mkdir(exist_ok=True)
        files=[fetch(job,folder,box) for job in jobs]
        if all(files):store(kind,jobs,tag,folder)
if __name__=='__main__':get(sys.argv[1])
