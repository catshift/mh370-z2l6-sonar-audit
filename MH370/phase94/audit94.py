"""Predeclared matched comparisons. Report raw numbers, not a probability that the flight ended here."""
from pathlib import Path
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
def to_csv(rows,name,root=P):
    a=pd.DataFrame(rows)
    a.to_csv(root/(name+'.csv'),index=False,float_format='%.10g')
    return a
def stats(b):
    hit=b[b.found]
    return dict(n=len(b),count=len(hit),rate=len(hit)/len(b),median_score=b.c.median(),
         med_abs_t=abs(hit.dt).median(),med_abs_lat=hit.ae.median(),med_km=hit.dist.median(),p90_km=hit.dist.quantile(.90),
         close=((abs(b.dt)<=15)&(b.ae<=.25)&b.found).sum(),loc25=((b.dist<=25)&b.found).sum())
def paired(a,b):
    q=a.merge(b,on='k',validate='1:1',suffixes=('1','2'))
    x=q.found1;y=q.found2
    assert len(q)==min(len(a),len(b))
    diff=(y.astype(int)-x.astype(int)).groupby(q.day1).mean()
    return dict(n=len(q),both=(x&y).sum(),first=(x&~y).sum(),second=(~x&y).sum(),neither=(~x&~y).sum(),
                delta=y.mean()-x.mean(),days=len(diff),positive=(diff>0).sum(),negative=(diff<0).sum(),day_min=diff.min(),day_max=diff.max())
def main():
    a=pd.concat([pd.read_csv(p,dtype={'day':str}) for p in sorted(P.glob('paired_*.csv.gz'))])
    assert not a.duplicated(['S','k','src','dest','model']).any()
    rows=[];pairs=[]
    for snr,z in a.groupby('S'):
        for tag,w in [('all',z),('open',z[z.block<0]),('lost',z[z.block>=0]),('four',z[(z.ns==4)&(z.block<0)])]:
            for (src,dest,model),b in w.groupby(['src','dest','model']):
                rows.append(dict(S=snr,kind=tag,src=src,dest=dest,model=model,**stats(b)))
            for src,v in w.groupby('src'):
                m=v[(v.model=='original')&(v.dest==src)]
                q=v[(v.model=='arc93')&(v.dest==src)]
                pairs.append(dict(S=snr,kind=tag,src=src,change='grid',**paired(m,q)))
                if src in ('box','arc'):
                    pairs.append(dict(S=snr,kind=tag,src=src,change='box_to_arc_delay',
                         **paired(v[(v.model=='original')&(v.dest=='box')],v[(v.model=='original')&(v.dest=='arc')])))
    t=to_csv(rows,'injection')
    p=to_csv(pairs,'contrast')
    print(t.query('kind=="all" and src==dest and S==6')[['src','model','n','count','med_km','med_abs_t','close']].round(2).to_string(index=False))
    print(p.query('kind=="all" and S==6').round(3).to_string(index=False))
    z=pd.read_csv(P/'score.csv',dtype={'day':str})
    obs=[]
    for (source,start),d in z.groupby(['grid','start']):
        v=d[d.day=='0308'].iloc[0]
        ctrl=d[d.day!='0308']
        obs.append(dict(grid=source,start=start,n=len(ctrl),event=v.c,lat=v.y,lon=v.x,t=v.t,ge=(ctrl.c>=v.c).sum(),median=ctrl.c.median(),hi=ctrl.c.max()))
    print(to_csv(obs,'control').round(3).to_string(index=False))
if __name__=='__main__':main()
