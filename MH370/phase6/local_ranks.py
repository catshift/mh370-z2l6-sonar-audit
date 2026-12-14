"""Rank the exploratory matched local-maximum contrast test and diagnose the displaced sample."""
from ratings import *
from scipy.spatial import cKDTree
def decide(z):
    # Score retained only where there are at least 12 valid reference disks in each field.
    a=z.dropna(subset=['auv_ratio','tow_ratio','duo_ratio']).copy()
    a['isolation']=a[['auv_ratio','tow_ratio','duo_ratio']].min(axis=1)
    a['nref']=a[['auv_n','tow_n','duo_n']].min(axis=1).astype('i4')
    assert (a.nref>=12).all() and (a.isolation>0).all()
    a=a.sort_values(['isolation','pair','nref'],ascending=False,kind='stable').reset_index(drop=True)
    tree=cKDTree(coords(a));points=tree.data
    used=np.zeros(len(a),bool);ix=[]
    for j in range(len(a)):
        if used[j]:continue
        ix.append(j)
        used[tree.query_ball_point(points[j],.100)]=True
    a=a.iloc[ix].reset_index(drop=True)
    a.insert(0,'number',np.arange(1,len(a)+1))
    a.insert(1,'key','AUV+Tow')
    return a
def links(t):
    b=controls()[['name','x','y','ref']].copy()
    p=prior_scan()
    p['name']='L'+p.no.astype(str);p['ref']=p.classification
    q=pd.concat([b,p[b.columns]],ignore_index=True)
    tree=cKDTree(coords(t))
    for dist in (40,75,120,250):
        s=tree.query_ball_point(coords(q),dist/1000)
        idx=[min(a) if a else -1 for a in s]
        q['n'+str(dist)]=[len(a) for a in s]
        m=t.reindex(idx)
        for k in ['number','isolation','nref']:q[k+str(dist)]=m[k].to_numpy()
        q['d'+str(dist)]=np.linalg.norm(coords(q)-coords(m),axis=1)*1000
    q.to_csv(HOME/'local_matches.csv',index=False,float_format='%.7f')
    print(q[q.ref.isin(['IOS-001','IOS-002'])][['ref','number40','number75','isolation75','nref75','d75','number120']].round(4).to_string(index=False))
    return q
def main():
    raw=pd.read_csv(CACHE/'local_all.csv.gz',dtype={'which':str})
    f=pd.read_csv(CACHE/'local_blocks.csv',dtype={'which':str})
    assert len(raw)==f.peaks.sum()
    counts=[]
    for tag,cond in [('actual',True),('shift',False)]:
        b=raw[(raw.which=='0')==cond]
        z=f[(f.which=='0')==cond]
        t=decide(b)
        print(tag,'n raw / with all ratios / after thinning',len(b),len(b.dropna()),len(t))
        if cond:
            q=links(t)
            refs=q[q.ref.isin(['IOS-001','IOS-002'])].iloc[:2]
            t=relate(t)
            t.to_csv(HOME/'isolation.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
            print(t[['number','x','y','isolation','nref','pair','GA_id','lilani_id','arc_40000_nm']].head(8).round(4).to_string(index=False))
        else:
            t[['number','which','x','y','nref','pair','isolation']].to_csv(HOME/'shift.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
        for k in (12,24,36):
            u=t[t.nref>=k]
            for name,r in [(str(r),r) for r in (0,1,1.1,1.2,1.5,2,2.4,3)]+list(zip(refs.ref,refs.isolation75)):
                passed=(u.isolation>=r).sum()
                counts.append(dict(type=tag,label=name,threshold=r,nref=k,zones=len(z),base_km2=z.area.sum()*.000025,
                                  passed=passed,eligible=len(u),per1000=1000*passed/len(u),per100km2=100*passed/(z.area.sum()*.000025)))
    df=pd.DataFrame(counts)
    df.to_csv(HOME/'isolation_counts.csv',index=False,float_format='%.7f')
    print(df[df.nref==12][['type','label','base_km2','passed','eligible','per100km2']].round(2).to_string(index=False))
if __name__=='__main__':main()
