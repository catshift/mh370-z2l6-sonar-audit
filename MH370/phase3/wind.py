from fetch import *
def windall():
 jobs=[]
 for v in 'uv':
  for year,i,j in [(2014,264,1459),(2015,0,848)]:
   for a in range(i,j+1,256):
    b=min(j,a+255);jobs.append((wind(v,year)+f'.dods?{v}wnd[{a}:1:{b}][48:1:73][18:1:65]',f'{v}{year}_{a:04}.dods'))
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(fetch,jobs))
if __name__=='__main__':windall()
