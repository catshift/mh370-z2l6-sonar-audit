from gmrt import *
from bs4 import BeautifulSoup
def references():
    v={k:u for k,u in inventory().items() if k in ['contributors','cruises','grids','terms']}
    for key in ('Grids','Cruises'):
        v[key+'_list']='https://www.gmrt.org/services/Gmrt'+key+'.php'
    a.harvest(v,'references',sys.argv[1:])
    for key in ('grids','cruises'):
        s=BeautifulSoup(a.get(key),'html.parser')
        print(key,[k['src'] for k in s.select('script[src]')][-5:])
        for k in s.select('script'):
            for line in (k.string or '').splitlines():
                if any(v in line for v in ['json','php','url','csv','xml']):print(line[:200])
if __name__=='__main__':references()
