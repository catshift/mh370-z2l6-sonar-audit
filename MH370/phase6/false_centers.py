"""Repeat the full 1.2 km registration on control locations near the contact sites."""
from wide import *
from study import scales
def generate():
    rng=np.random.default_rng(20261213)
    q=controls().query('origin!="museum"')
    inp=[]
    for p in q.itertuples():
        mx,my=scales(p.y)
        # Jitter 12 even directions. Reject a center if the 1.2 km alignment radius
        # plus ~1.25 km diagonal could include a catalogue site (not just this parent).
        for i in range(12):
            for _ in range(200):
                r=np.sqrt(rng.uniform(3200**2,10500**2));ang=(i+rng.uniform(-.35,.35))*np.pi/6
                x=p.x+np.cos(ang)*r/mx;y=p.y+np.sin(ang)*r/my
                if np.min(np.hypot((q.x-x)*mx,(q.y-y)*my))>2800:break
            else:raise ValueError
            inp.append(dict(name=p.name+'@%02d'%i,x=x,y=y))
    return inp
def process(p):
    path=CACHE/'false_centers'/(p['name']+'.json')
    if path.is_file():return json.loads(path.read_text())
    out=scan(p)
    path.with_suffix('.tmp').write_text(json.dumps(out,default=float))
    path.with_suffix('.tmp').replace(path)
    return out
def run():
    (CACHE/'false_centers').mkdir(exist_ok=True)
    inp=generate()
    out=[]
    with ProcessPoolExecutor(6) as pool:
        for i,b in enumerate(pool.map(process,inp)):
            out+=b
            if i%30==29:print(i+1,flush=True)
    q=pd.DataFrame(out)
    q.to_csv(HOME/'plate_controls.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    print(q.groupby(['image','hole_m']).ncc.describe().round(4).to_string())
if __name__=='__main__':run()
