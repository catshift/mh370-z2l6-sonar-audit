from testmini import *
tasks=[(v,y,m) for y in [2014,2015] for m in (range(3,13) if y==2014 else range(1,8)) for v in 'uv']
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as pool:list(pool.map(tiny,tasks))

