"""Refit speed, longitude, navigation type, and early flight at fixed final latitude.
Independent starting points at each latitude. No ocean or seabed information is passed in."""
from cruise_check import *
MID=['L330','L350','L370','L390','L400','S2']
SOUTH=np.arange(24.,41.01,.25)
def specs():
    for tag,slow,family in product(MID,[0.,.035],['base','angle1','both1']):
        yield tag,slow,family,'normal'
    for tag,slow,test in product(['L350','L390'],[0.,.035],['hz-','hz+','late','direct','wide','NCEP','cool','first','through']):
        yield tag,slow,'angle1',test
def scan():
    st=time.time()
    folder=CACHE/'lat';folder.mkdir(exist_ok=True)
    source=digest()+''.join(hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in (
            'early.py','predictive.py','cruise.py','boeing.py','table4.csv','cruise_grid.py','latitude.py'))
    frames=[]
    for i,(tag,slow,family,test) in enumerate(specs()):
        h=build(tag,slow,family,15.,test)
        sig=hashlib.sha256((source+str(h)).encode()).hexdigest()[:20]
        dest=folder/(sig+'.csv')
        if not dest.exists():
            a=fit(h,lat=SOUTH,profile=True,jobs=7,iterations=24)
            assert len(a)==len(SOUTH)*5
            a.to_csv(dest.with_suffix('.tmp'),index=False)
            dest.with_suffix('.tmp').replace(dest)
        a=pd.read_csv(dest)
        a['tag']=tag;a['family']=family;a['test']=test;a['slow']=slow
        frames.append(a)
        print(i,tag,slow,family,test,round(time.time()-st,2),a.south.iloc[0],round(a.score.iloc[0],3),flush=True)
    f=pd.concat(frames,ignore_index=True)
    f.to_csv(ROOT/'latitude.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    print(len(f),f.flag.value_counts(),flush=True)
    return f
def verify(a):
    rows=[]
    for keys,g in a.query("test=='normal'").groupby(['family','slow']):
        for q in g.sort_values(['flag','score']).drop_duplicates('south').itertuples():
            rows.append(dict(family=keys[0],slow=keys[1],south=q.south,row=q.Index))
    b=a.loc[[s['row'] for s in rows]].copy()
    frames=[];info=[]
    for i,q in b.iterrows():
        h=build(q.tag,q.slow,q.family,15.,q.test)
        x=q.copy()
        x['case']=str(i)
        item,frame=forward_sample(h,x)
        frames.append(frame);info.append(item)
    v=pd.DataFrame(info)
    print('max horizontal, m',v.horizontal_max.max(),flush=True)
    budgets=fuel.budget_options()
    for k in ['standard','table','no_temp','mach2']:
        ext=[]
        for i in range(0,len(frames),36):
            ext.append(fuel.burn(frames[i:i+36],budgets[k]))
        z=pd.concat(ext,ignore_index=True)
        v[k]=z.eq_min
        if k=='standard':
            v['outside']=z.outside;v['gap_dense']=z.gap
    v.index=b.index
    out=pd.concat([b,v],axis=1)
    out['score_dense']=out.fit+(out.standard/15.)**2+(out.gap_dense/.01)**2
    out['change_score']=out.score_dense-out.score
    out.sort_values(['family','slow','south']).to_csv(ROOT/'latitude_replay.csv',index=False,float_format='%.8f')
    print(out.query("score<20")[['standard','change_score','horizontal_max']].describe().round(2))
if __name__=='__main__':
    if sys.argv[1:]:verify(pd.read_csv(ROOT/'latitude.csv.gz'))
    else:verify(scan())
