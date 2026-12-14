"""Match the 2022 review symbols to the visible extent of different 5 m mosaics."""
from geolocate import *
from scipy.ndimage import distance_transform_edt
def at(r,x,y):
    a=r.transform
    ii=np.floor((np.asarray(x)-a.c)/a.a).astype('i4')
    jj=np.floor((np.asarray(y)-a.f)/a.e).astype('i4')
    inside=(ii>=0)&(ii<r.width)&(jj>=0)&(jj<r.height)
    dest=np.zeros(ii.size,dtype=np.dtype(r.dtypes[0]))
    idx=np.flatnonzero(inside)
    nr,nc=(r.height+511)//512,(r.width+511)//512
    j=jj.ravel()[idx];i=ii.ravel()[idx]
    tiles=(j//512)*nc+(i//512)
    order=np.argsort(tiles)
    ids,start=np.unique(tiles[order],return_index=True)
    for tid,k,k2 in zip(ids,start,np.r_[start[1:],len(order)]):
        w=bx(r,int(tid//nc),int(tid%nc))
        sel=order[k:k2]
        q=r.read(1,window=w)
        dest[idx[sel]]=q[j[sel]%512,i[sel]%512]
    return dest.reshape(ii.shape)
def cover(q,which=None):
    with ExitStack() as stack:
        for k,r in mask_sources(stack).items():
            if which and k not in which:continue
            q[k]=at(r,q.x,q.y)
    add_union(q)
def add_union(q):
    used=[k for k in TAGS.values() if k in q]
    q['SAS']=q[[k for k in used if k in ('Go','DHJ')]].max(axis=1).fillna(0).astype('u1')
    q['SSS']=q[[k for k in used if k in ('AUV','Tow')]].max(axis=1).fillna(0).astype('u1')
    q['any_data']=q[used].max(axis=1)
    q['n']=q[used].sum(axis=1)
    q['multi']=(q.n>=2).astype('u1')
def line_report(dest=True):
    s=lines()
    cover(s)
    metrics=[k for k in TAGS.values() if k in s]+['SAS','SSS','any_data','multi']
    p=s[s.from_center_nm<=40]
    result=[]
    for q,group in [(p,0)]+[(u,i) for i,u in p.groupby('segment')]:
        z=q.groupby('offset_m')[metrics].mean().reset_index()
        z['segment']=group;z['n']=q.groupby('offset_m').size().reindex(z.offset_m).values
        result.append(z)
    df=pd.concat(result,ignore_index=True)
    if dest:
        s.to_csv(HOME/'review_matches.csv',index=False,float_format='%.7f')
        df.to_csv(HOME/'review_summary.csv',index=False,float_format='%.6f')
    print(df[(df.segment==0)|(df.offset_m==0)].round(3).to_string(index=False))
    return s,df
def coverage_test(r):
    rows=[]
    # Sample the fraction of an area around each symbol. Georeferencing errors and symbolization vary.
    for p in markers().itertuples():
        flags={k:window(a,p.x,p.y,1250) for k,a in r.items()}
        f=pd.DataFrame({k:v.ravel() for k,v in flags.items()})
        add_union(f)
        shape=next(iter(flags.values())).shape
        miss=1-f.any_data.values.reshape(shape)
        dist=distance_transform_edt(miss)*5
        if miss.all():dist=np.full(shape,1250)
        none=f.any_data.to_numpy().reshape(shape)
        i,j=np.indices(shape);c=i.shape[0]//2
        d=np.hypot(i-c,j-c)*5
        for radius in [50,100,150,250,400,800,1200]:
            mask=d<=radius
            s=f[mask.ravel()]
            idx=np.unravel_index(np.where(mask,dist,-1).argmax(),d.shape)
            mx,my=scales(p.y)
            rows.append(dict(id=p.id,kind=p.kind,radius_m=radius,**s.mean().to_dict(),largest_blank_radius_m=dist[idx],
                             dx_m=(idx[1]-c)*5,dy_m=(c-idx[0])*5,central_blank_m=dist[c,c],
                             gap_x=p.x+(idx[1]-c)*5/mx,gap_y=p.y+(c-idx[0])*5/my))
    return pd.DataFrame(rows)
def marks_report(dest=True):
    with ExitStack() as stack:q=coverage_test(mask_sources(stack))
    print(q[(q.radius_m==150)&(~q.id.str.startswith('GA_'))].drop(columns=['n','SSS','SAS','gap_x','gap_y']).round(2).to_string(index=False))
    if dest:q.to_csv(HOME/'review_disks.csv',index=False,float_format='%.7f')
    return q
if __name__=='__main__':
    final=all(mask_tif(k).is_file() and (HOME/f'{k}_info.json').is_file() for k in TAGS.values())
    print('final',final)
    line_report(final)
    marks_report(final)
