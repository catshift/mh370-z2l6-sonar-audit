"""Get open GMRT masked fields. Avoid interpolation from a global base DEM where there are no soundings."""
from archive import *
URLG='https://www.gmrt.org/services/GridServer'
def args(w,s,e,n):
    return dict(west=round(w,4),south=round(s,4),east=round(e,4),north=round(n,4),layer='topo-mask',format='coards',resolution='max')
def windows():
    for i in range(2):
        for j in range(2):
            w=87.1+i*1.2
            s=-39+j
            yield f'g{i}{j}',args(w-.02,s-.02,w+1.22,s+1.02)
def inventory():
    b=args(88.25,-37.85,88.55,-37.64)
    src={'masked':URLG+'?'+a.urlencode(b),'gmrt_grid':'https://www.gmrt.org/services/gridserverinfo.php',
         'gmrt_meta':URLG+'/metadata?'+a.urlencode(dict(b,mformat='json')),
         'gmrt_tiff':URLG+'?'+a.urlencode(dict(b,format='geotiff')),
         'contributors':'https://www.gmrt.org/contributors/index.php',
         'cruises':'https://www.gmrt.org/contributors/cruises.php',
         'grids':'https://www.gmrt.org/contributors/grids.php',
         'terms':'https://www.gmrt.org/about/terms_of_use.php'}
    for tag,d in windows():
        src[tag]=URLG+'?'+a.urlencode(d)
    return src
if __name__=='__main__':
    a.harvest(inventory(),'gmrt',sys.argv[1:])
