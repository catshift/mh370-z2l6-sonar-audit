"""Use all valid pixels of two reference annuli and perturb the local sampling by half a pixel."""
from survey import *
from multiprocessing.util import Finalize
import atexit
R=1100
def initialize():
    global sources,env,xx,yy,d0,bpw
    env=ExitStack()
    env.enter_context(rio.Env(GDAL_CACHEMAX=200000000))
    sources=opens(env,['AUV','Tow'])
    Finalize(None,env.close,exitpriority=2)
    atexit.register(env.close)
    c=np.arange(-R,R+5,5)
    xx,yy=np.meshgrid(c,-c)
    d0=np.hypot(xx,yy)
    bpw=(d0<=75,(d0>150)&(d0<275),(d0>=275)&(d0<=875))
def shape_stats(z,e,n,co):
    # Components of nearby high returns (2.5 for strong peaks, or 65% of lower signals).
    signal=co['signal']
    value=min(2.5,max(1.0,.65*signal))
    binary=((z>=value)&(d0<=250)).astype('u1')
    count,lab,stats,centres=cv2.connectedComponentsWithStats(binary,connectivity=8)
    which=lab[co['row'],co['col']]
    if which==0:return {}
    chosen=(lab==which)
    local=np.column_stack([e[chosen],n[chosen]])
    centre=np.mean(local,axis=0)
    u=local-centre
    if len(local)>1:
        vals,axes=np.linalg.eigh(u.T@u/len(local))
        v=u@axes
        width,length=np.ptp(v,axis=0)+5
    else:length=width=5.
    use=np.unique(lab[d0<=150]);use=use[use>0]
    near=stats[use,cv2.CC_STAT_AREA]
    v=d0[chosen]
    return dict(thresh=value,length_m=length,width_m=width,peak_cells=len(local),cells150=binary[d0<=150].sum(),
                blobs150=int((near>=3).sum()),span_m=v.max(),east_m=e[co['row'],co['col']],north_m=n[co['row'],co['col']])
def stats(z,masks):
    axis=np.where(masks[0],z,-100)
    row,col=np.unravel_index(axis.argmax(),axis.shape)
    signal=z[row,col]
    cover=(z[masks[0]]>-90).mean()
    if signal<0:signal=0.
    out=dict(row=row,col=col,signal=signal,coverage=cover)
    for key,mask in [('inner',masks[1]),('outer',masks[2])]:
        a=z[mask]
        ok=a>-90
        ref=a.max()
        # No extrapolation when no usable background exists.
        out.update({key+'_ref':max(0,ref),key+'_share':ok.mean(),
              key+'_ratio':signal/ref if ref>0 else np.nan,key+'_larger':np.sum(a>=signal)})
    return out
def one(rec):
    case,number,x,y,which=rec
    result=[]
    _,dx,dy=next(s for s in STEPS if s[0]==which)
    for i,(sx,sy) in enumerate([(0,0),(-2.5,-2.5),(-2.5,2.5),(2.5,-2.5),(2.5,2.5)]):
        z=window(sources['AUV'],x,y,R,shift=(sx,sy))
        w=window(sources['Tow'],x,y,R,shift=(sx+dx*5,sy-dy*5))
        a=contrast(z,'AUV')[0];b=contrast(w,'Tow')[0]
        c=combine(a,b,cv2.dilate(b,disk(8)))
        if i==0:masks=bpw
        else:
            d=np.hypot(xx+sx,yy+sy)
            masks=(d<=75,(d>150)&(d<275),(d>=275)&(d<=875))
        v=dict(case=case,number=number,sample=i)
        scores=[]
        for tag,r in [('auv',a),('tow',b),('duo',c)]:
            s=stats(r,masks)
            if i==0 and tag!='duo':s.update(shape_stats(r,xx,yy,s))
            scores.append(s)
            v.update({tag+'_'+k:z0 for k,z0 in s.items() if k not in ('row','col')})
        for k in ['inner_ratio','outer_ratio','inner_share','outer_share','coverage']:
            v['min_'+k]=np.min([s[k] for s in scores])
        result.append(v)
    return result
def run(jobs=4):
    tasks=[]
    for case,path in [('actual','isolation'),('shift','shift')]:
        z=pd.read_csv(HOME/(path+'.csv.gz'),dtype={'which':str},low_memory=False).query('isolation>=1')
        tasks.extend((case,p.number,p.x,p.y,p.which) for p in z.sort_values('y').itertuples())
    print('total',len(tasks),flush=True)
    os.environ['OPENBLAS_NUM_THREADS']='1'
    t=time.perf_counter()
    out=[]
    with ProcessPoolExecutor(jobs,initializer=initialize) as pool:
        for j,rows in enumerate(pool.map(one,tasks,chunksize=12)):
            out.extend(rows)
            if (j+1)%120==0:print(j+1,round(time.perf_counter()-t,3),flush=True)
    v=pd.DataFrame(out).sort_values(['case','number','sample'])
    v.to_csv(HOME/'annuli.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    combine_results(v)
def combine_results(df):
    q=df.copy()
    group=['case','number']
    q['both']=q[['min_outer_ratio','min_inner_ratio']].min(axis=1,skipna=False)
    summary=q.groupby(group).agg(usable=('both','count'),median=('both','median'),max_score=('both','max'),min_score=('both','min'),
        outer_min=('min_outer_ratio','min'),outer_pass=('min_outer_ratio',lambda a:(a>1).sum()),pass_both=('both',lambda a:(a>1).sum()),
        min_wide_share=('min_outer_share','min'),core=('min_coverage','min')).reset_index()
    base=q[q['sample']==0].merge(summary,on=group,validate='1:1')
    out=[]
    for k,f in [('actual','isolation'),('shift','shift')]:
        r=pd.read_csv(HOME/(f+'.csv.gz'),low_memory=False,dtype={'which':str})
        z=base[base.case==k].merge(r,on='number',validate='1:1')
        z['rank']=z.min_score.rank(ascending=False,method='min',na_option='bottom')
        print(k,len(z),'outer always',sum(z.outer_pass==5),'both always',sum(z.pass_both==5))
        if k=='actual':
            s=pd.read_csv(HOME/'isolation_terrain.csv.gz').query('kind=="peak"').drop(columns=['kind','x','y'])
            z=z.merge(s,on='number',validate='1:1')
            print(z[z.number.isin([1,15,19,23,26,34,396])][['number','min_score','outer_min','min_wide_share','core','rank','auv_length_m','tow_length_m']].round(2).to_string(index=False))
        out.append(z)
    pd.concat(out,ignore_index=True).to_csv(HOME/'dense_ranks.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
if __name__=='__main__':
    if 'report' in sys.argv:combine_results(pd.read_csv(HOME/'annuli.csv.gz'))
    else:run()
