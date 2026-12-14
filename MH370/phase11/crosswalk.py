"""Internal file-to-file traceability only. Source attribution in SOURCES.md."""
from inputs import *
import json
from collections import Counter
def load(name):
    z,paths=index()
    return [json.loads(row) for row in z.read(paths['JSON/'+name+'_MH370.json']).splitlines()]
def polar(m):
    p=m.get('I040')
    return (p['RHO']['val'],p['THETA']['val']) if p else (None,None)
def test():
    summary=[]
    def record(name,a,b):
        u,v=Counter(a),Counter(b)
        summary.append(dict(group=name,jrows=sum(u.values()),crows=sum(v.values()),ju=len(u),cu=len(v),
          j_only=len(set(u)-set(v)),c_only=len(set(v)-set(u)),j_dupes=sum(u.values())-len(u),c_dupes=sum(v.values())-len(v)))
    bw=load('BW')
    events={1:[],2:[]};aux=[]
    for j,m in enumerate(bw):
        if m['category']==2:
            if m['I000']['type']['val']==1:aux.append((m['I030']['ToD']['val'],m['I041']['RotS']['val']))
            continue
        u,w=polar(m)
        t,period=aux[-1]
        # Verify the publisher's time convention (note v1.7, PDF p.8).
        estimate=t+period*(w/360.-float(w>=213.))
        events[m['I020']['SSRPSR']['val']].append((u,w,estimate))
    timings=[]
    for typ,kind in [(1,'PSR'),(2,'SSR')]:
        q=read('BW_'+kind+'_MH370')
        record('BW_'+kind,[(r,t) for r,t,_ in events[typ]],list(zip(q.rho,q.theta)))
        assert len(q.drop_duplicates())==len(set((r,t) for r,t,_ in events[typ]))
        lookup={(r.rho,r.theta):r.ToD for r in q.itertuples()}
        for z,(r,t,sec) in enumerate(events[typ]):
            timings.append(dict(kind=kind,index=z,error_s=sec-lookup[(r,t)],wrap=t>=213.))
    time=pd.DataFrame(timings)
    print(time.groupby(['kind','wrap']).error_s.agg(['size','min','max']).round(6))
    save(time,'time_check','%.12g')
    q=load('KB')
    m=[(m['I140']['ToD']['val'],*polar(m)) for m in q if m['category']==48 and 'I040' in m]
    a=pd.concat([read(k) for k in ('KB_SSR_MH370','KB_PSR_IN_MH370','KB_PSR_OUT_MH370')])
    a=a.dropna(subset=['rho','theta'])
    record('KB',m,list(zip(a.ToD,a.rho,a.theta)))
    q=load('KT_ADSB')
    a=read('KT_ADSB_MH370')
    def key(t,x,y):return t,round(x,7),round(y,7)
    record('KT_ADSB',[key(m['I030']['time'],m['I130']['lon'],m['I130']['lat']) for m in q],
        [key(r.ToD,r.lon,r.lat) for r in a.itertuples()])
    v=pd.DataFrame(summary)
    print(v.to_string(index=False))
    save(v,'crosswalk')
if __name__=='__main__':test()
