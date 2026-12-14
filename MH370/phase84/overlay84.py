"""Compare bounding rectangles, reference contacts and candidate positions. These are not exact patch masks."""
from scale84 import *
def boxes():
    b=pd.read_csv(io.BytesIO(entry(38,'top15_pockets.csv')))
    p=pd.read_csv(R/'phase56'/'qualified.csv.gz')
    t=pd.read_csv(R/'phase60'/'samples.csv.gz').query('retained')
    u=data.controls().iloc[:43]
    rows=[];masks=[]
    for r in b.itertuples():
        def inside(x,y):
            # Include entire cells in the tabulated centre-coordinate bounding rectangle.
            return (x>=r.lon_min-.0025-1.e-8)&(x<=r.lon_max+.0025+1.e-8)&(y>=r.lat_min-.0025-1.e-8)&(y<=r.lat_max+.0025+1.e-8)
        ok=inside(p.x,p.y)
        hit=t[inside(t.lon,t.lat)]
        if r.rank>4:masks.append(ok)
        x=np.arange(r.lon_min,r.lon_max+.001,.005)
        y=np.arange(r.lat_min,r.lat_max+.001,.005)
        rect=np.prod(data.scales(y),axis=0).sum()*len(x)*.005**2/1.e6
        rows.append(dict(rank=r.rank,area=r.total_area_km2,rectangle=rect,ratio=r.total_area_km2/rect,
             cells=ok.sum(),coarse=(p.area*p.single/400)[ok].sum(),contacts=inside(u.x,u.y).sum(),
             centres=','.join(sorted(hit.tag.unique())),pixels=len(hit)))
    a=pd.DataFrame(rows)
    a.to_csv(P/'rectangles.csv',index=False,float_format='%.8f')
    print(a.iloc[4:].round(4).to_string(index=False))
    print('screen coverage',(p.area*p.single/400)[np.logical_or.reduce(masks)].sum(),(p.area*p.single/400).sum())
def points():
    a=data.controls().iloc[:43][['name','x','y','origin']].copy()
    a['type']='contact'
    r=pd.read_csv(R/'phase6'/'review_markers.csv').tail(16).rename(columns={'id':'name','kind':'origin'})
    r['type']='review'
    p=pd.read_csv(R/'phase82'/'panels.csv').query('limit==.03').copy()
    p['type']='243';p['name']=p.block.map(lambda j:f'G{j:02d}')
    q=pd.read_csv(R/'phase56'/'validation.csv').rename(columns={'tag':'name'})
    q['type']='profile'
    allrows=pd.concat([v.reindex(columns=a.columns) for v in [a,r,p,q]],ignore_index=True)
    d=dict(np.load(C/'comparison.npz'))
    j=np.floor((allrows.x-85)*100).astype(int)
    i=np.floor((-32.6-allrows.y)*100).astype(int)
    ok=(d['ok1']&d['ok2']&d['ok4']&(d['seen']>=.95))
    allrows['match']=ok[i,j]
    for k in ['seen','k','s2','b_raw2','c_raw4','c_raw2','c_raw1']:
        allrows[k]=np.where(d['ok2'][i,j],d[k][i,j],np.nan)
    allrows.to_csv(P/'points.csv',index=False,float_format='%.7f')
    print(allrows.query("type=='243' or name in ['Q01','M01','M02','M03','M04','M05']").round(3).to_string(index=False))
    print(allrows.groupby('type').agg(n=('x','size'),valid=('match','sum'),under=('c_raw2',lambda a:(a<.5).sum())))
def union():
    d=dict(np.load(C/'comparison.npz'))
    a=area();good=(d['ok1']&d['ok2']&d['ok4']&(d['seen']>=.95))
    out=[]
    for name in ['raw','metric']:
        b=np.stack([d[f'b_{name}{i}']<=.5 for i in [1,2,4]])
        c=np.stack([d[f'c_{name}{i}']<=.5 for i in [1,2,4]])
        for mode,test in [('B',b),('C',c),('both',np.concatenate([b,c]))]:
            core=test.all(0)&good
            some=test.any(0)&good
            out.append(dict(name=name,mode=mode,all_km2=a[core].sum(),some_km2=a[some].sum(),fraction=a[core].sum()/a[some].sum()))
    z=pd.DataFrame(out);print(z.round(3))
    z.to_csv(P/'stable.csv',index=False,float_format='%.7f')
if __name__=='__main__':boxes();points();union()
