"""Paired examples with the same sea-level positions and different emission times."""
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'phase16'))
import windows as w,shifts as s
import numpy as np,pandas as pd
def compare(bank,codes,p,flex,labels):
    routes=s.predict(p,codes,flex)
    raw=s.collect(bank,routes)
    keep=np.unique(raw[:,0]).astype(int)
    info={'coverage':len(keep),'attempted':len(p),'record_pairs':len(raw)}
    item=dict(**labels,codes=codes,flex=flex,**info)
    if not len(keep):return item,[],keep
    indices=np.unique(raw[:,1:7].astype(int),axis=0,return_index=True)[1]
    z=raw[indices]
    mat=s.matrix(bank,z)
    actual=np.minimum(*mat)[:,0]
    j=np.argmax(actual)
    assert np.isfinite(actual).all()
    win=p.iloc[int(z[j,0])]
    item.update(n_pairs=len(z),score=actual[j],emit=win.emit,lon=win.lon,south=win.south,time1=z[j,7],time2=z[j,8],
                id1=bank.order[int(z[j,1])],id2=bank.order[int(z[j,4])],speed1=z[j,9],speed2=z[j,10],
                tid=win.tid,code=win.code)
    ref=[]
    for h in sorted(set(s.valid(bank,z,0))&set(s.valid(bank,z,1))):
        a,b=s.matrix(bank,z,h)
        r=np.minimum(a[:,0],b[:,0]).max()
        assert np.isfinite(r)
        ref.append(dict(**labels,codes=codes,flex=flex,shift=h,value=r))
    item.update(ge=sum(q['value']>=item['score'] for q in ref),n=len(ref))
    return item,ref,keep
def main():
    d=pd.read_csv(D/'edge_stable.csv.gz')
    a=d[(d.gend==1)&(d.vend==.5)].reset_index(drop=True)
    b=d[(d.gend==.8)&(d.vend==.4)].reset_index(drop=True)
    assert len(a)==4097
    for k in ['lon','lat','tid','code']:assert a[k].equals(b[k])
    assert not a.duplicated(['tid','code']).any()
    assert np.allclose(b.time-7.5,(a.time-7.5)*1.25)
    print((b.time-a.time).describe(),flush=True)
    bank=s.Bank()
    worlds={};availability=[]
    for case,t in [('earlier',a),('later',b)]:
        p,q=w.runframe(t.assign(site=case,emit=w.T2+t.time,south=-t.lat))
        worlds[case]=p;availability.append(q)
    full=pd.concat(availability,ignore_index=True)
    full.to_csv(D/'paired_windows.csv',index=False,lineterminator='\n')
    print(full.query("speed=='near' and mode=='inner'")[['site','Perth','Portland','PP','PS','two','three']],flush=True)
    metrics=[];reference=[];counts=[]
    for codes in ['PV','PS']:
        for flex in [False,True]:
            joint=np.arange(len(a))
            for case,p in worlds.items():
                row,ref,i=compare(bank,codes,p,flex,dict(case=case,group='all'))
                metrics.append(row);reference.extend(ref)
                joint=np.intersect1d(joint,i)
            counts.append(dict(codes=codes,flex=flex,matched=len(joint)))
            for case,p in worlds.items():
                row,ref,i=compare(bank,codes,p.iloc[joint].reset_index(drop=True),flex,dict(case=case,group='same'))
                metrics.append(row);reference.extend(ref)
                assert len(joint)==len(i)
    result=pd.DataFrame(metrics)
    for name,t in [('scans',result),('controls',pd.DataFrame(reference)),('common',pd.DataFrame(counts))]:
        t.to_csv(D/('paired_'+name+'.csv'),index=False,lineterminator='\n',float_format='%.8f')
    print(result[['case','group','codes','flex','attempted','coverage','n_pairs','score','ge','n']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
