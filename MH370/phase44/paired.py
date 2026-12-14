"""Additional public control comparisons after noticing identical nonempty service responses."""
from panel import *
def tests():
    for d,(x,y) in [('2020-03-07',(122.,30.)),('2020-03-07',(4.2,51.87)),('2020-03-07',(140.,35.5)),
                      ('2025-03-26',(103.8,1.2)),('2025-03-25',(4.2,51.87)),('2023-01-12',(113.8,22.25))]:
        r,c=cell(x,y)
        yield tile(getday(d),r,c)
        for k,label in [('fishing_effort_hours_daily_v02','fish'),('sar_detection_daily_matched_v02','match'),('sar_detection_daily_unmatched_v02','unmatch')]:
            day=pd.Timestamp(d)
            ids=panel_ids(k)
            if day not in ids:continue
            yield f'{label}_{d}_{r}_{c}',byname(k)+f'/tile/7/{r}/{c}?sliceId={ids[day]}'
def compute():
    rows=[]
    for setup,q in [('discover',dict(request_set())),('extra',dict(tests()))]:
        for k,u in q.items():
            if not k.startswith(('fish_','match_')):continue
            label,d,r,c=k.split('_')
            j='un'+k if label=='match' else key(getday(d),int(r),int(c))
            if j not in q:continue
            b=a.get(k);h=a.get(j)
            f,g=[raw(data)[0] for data in (b,h)]
            rows.append(dict(setup=setup,kind=label,day=d,r=int(r),c=int(c),key1=k,key2=j,id1=int(u.split('sliceId=')[-1]),id2=int(q[j].split('sliceId=')[-1]),
                n1=np.sum(f>0),n2=np.sum(g>0),both=np.sum((f>0)&(g>0)),same=b==h,total1=np.nansum(f),total2=np.nansum(g)))
    t=pd.DataFrame(rows)
    t.to_csv(HERE/'compare.csv',index=False)
    print(t[['setup','kind','day','r','c','id1','id2','n1','n2','both','same']].to_string(index=False))
if __name__=='__main__':
    if 'fetch' in sys.argv:a.harvest(dict(tests()),'paired',sys.argv[2:])
    compute()
