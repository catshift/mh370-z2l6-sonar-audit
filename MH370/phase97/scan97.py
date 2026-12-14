"""Predeclared full search, with whole-date controls and same-record time offsets."""
from extra97 import P97,C97,plan
from pathlib import Path
import sys
sys.path.insert(0,str(P97.parent/'phase93'))
from wave93 import *
from scipy.ndimage import maximum_filter1d
K=[s[1] for s in ST[:3]]
def rule(e,gap):
    # Evaluate the exact phase-93 relative power statistic at every half-second.
    b=np.r_[np.arange(-204,-28,8),np.arange(28,204,8)]*2
    ix=np.arange(-min(b),len(e)-max(b))
    bg=ix[:,None]+b
    ok=~(gap[bg].any(1)|maximum_filter1d(gap.astype('i1'),81)[ix].astype(bool))
    scores=np.full(len(e),np.nan)
    s=ix[ok]
    scores[s]=10*np.log10(maximum_filter1d(e,81)[s]/np.median(e[bg[ok]],axis=1))
    assert np.allclose(scores[ix[::151]],station(ix[::151]*.5,e,gap)[0],atol=1.e-7,equal_nan=True)
    return scores
def records97():
    for d in DAYS:
        yield 'event' if d=='0308' else 'old','2014'+d,[energies(d,j) for j in range(3)]
    w=pd.read_csv(P97/'stations.csv',dtype={'loc':str,'day':str,'id':str})
    assert len(w)==len(list(plan())) and w.station.nunique()==3
    meta=metadata().set_index('station');rows=[]
    for d,u in w.groupby('day'):
        assert d not in ['2014'+day for day in DAYS]
        cols=[]
        for i,name in enumerate(K):
            r=next(u[u.station==name].itertuples())
            if r.status!=200:continue
            v,m,z=decode(r,meta.loc[name,'sens'],r.begin,C97)
            rows.append(z)
            if z['fraction']<.05:cols.append(levels(v,m,i))
        if len(cols)==3:yield 'new',d,cols
    pd.DataFrame(rows).to_csv(P97/'quality.csv',index=False,float_format='%.12g')
def profiles(fields,a,tt,window,allfields=False):
    # Timing convention exactly matches phase 93.
    iy=np.rint((tt[:,:3,None]+window)*2).astype('i')
    assert iy.min()>=408 and iy.max()<fields.shape[1]-392
    s=fields[np.arange(3)[None,:,None],iy]
    z=np.sort(s,axis=1)
    peaks=[];bylat=[]
    for j,name in enumerate(['third','second']):
        mat=z[:,j,:].copy()
        mat[(~np.isfinite(s)).any(axis=1)]=np.nan
        if not np.isfinite(mat).any():continue
        p,h=np.unravel_index(np.nanargmax(mat),mat.shape)
        peaks.append(dict(rank=name,score=mat[p,h],x=a.x.values[p],y=a.y.values[p],at=window[h],valid=np.isfinite(mat).sum(),
           **{k:v for k,v in zip(K,s[p,:,h])},**{k+'_t':v for k,v in zip(K,tt[p,:3]+window[h])}))
        if allfields:
            h=np.argmax(mat,axis=1)
            bylat.append(pd.DataFrame(dict(rank=name,score=mat[np.arange(len(a)),h],x=a.x.values,y=a.y.values,at=window[h],
                     **{k:s[np.arange(len(a)),j,h] for j,k in enumerate(K)})))
    return peaks,bylat
def run():
    a=pd.read_csv(P/'actual.csv.gz').query('group=="timing"').reset_index(drop=True)
    tt,ds=tau(a.x.values,a.y.values)
    span=np.arange(1178.,1391.,2.)
    assert len(a)*len(span)==1501*107
    results=[];z=[]
    for kind,day,triples in records97():
        y=np.array([rule(e,m) for e,m in triples])
        np.save(C97/(day+'.npy'),y)
        for mode,delays in [('primary',tt),('1493',ds/1.493)]:
            for offset in np.arange(-720,2641,240):
                r,b=profiles(y,a,delays,span+offset,allfields=(offset==0))
                for j in r:results.append(dict(kind=kind,day=day,mode=mode,shift=offset,**j))
                for k in b:z.append(k.assign(day=day,kind=kind,mode=mode))
        print(day,len(results),flush=True)
    m=pd.DataFrame(results)
    m.to_csv(P97/'peaks.csv',index=False,float_format='%.10g')
    pd.concat(z).to_csv(P97/'profiles.csv.gz',index=False,float_format='%.9g',compression=dict(method='gzip',mtime=0))
    base=m[m['shift']==0]
    out=[]
    for (mode,rank),v in base.groupby(['mode','rank']):
        hit=v[v.kind=='event'].iloc[0]
        for label,w in [('old',v[v.kind=='old']),('new',v[v.kind=='new']),('same',m[(m['mode']==mode)&(m['rank']==rank)&(m.kind=='event')&(m['shift']!=0)]),
                        ('other',m[(m['mode']==mode)&(m['rank']==rank)&(m.kind!='event')&(m['shift']!=0)])]:
            out.append(dict(mode=mode,rank=rank,sample=label,event=hit.score,x=hit.x,y=hit.y,at=hit['at'],count=len(w),ge=(w.score>=hit.score).sum(),
               med=w.score.median(),p95=w.score.quantile(.95),high=w.score.max()))
    b=pd.DataFrame(out)
    print(b.round(3).to_string(index=False))
    b.to_csv(P97/'tests.csv',index=False,float_format='%.10g')
if __name__=='__main__':run()
