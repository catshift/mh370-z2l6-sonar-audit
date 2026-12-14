"""Worldwide date controls as well as local results, from daily Canada EODMS catalogue. No imagery orders."""
from eodms import *
import pandas as pd,numpy as np,re
def dates(interval):
    return {'early':pd.date_range('2014-03-07','2014-03-14'),'south':pd.date_range('2014-03-15','2014-03-31'),
            'follow':pd.date_range('2014-04-01','2014-04-10')}[interval]
def key(t):return 'q'+t.strftime('%Y%m%d')
def links(span):
    for d in dates(span):
        yield key(d),query(d.strftime('%Y-%m-%dT00:00:00'),d.strftime('%Y-%m-%dT23:59:59'),1000)
def parse(k):
    v=a.js(k)
    assert not v['moreResults'] and v['hitCount']==v['totalResults']==len(v['results']),k
    for x in v['results']:
        assert x['collectionId']==COL
        m=dict(x['metadata'])
        dt=pd.to_datetime(m['Date'],utc=True)
        if k.startswith('q'):assert key(dt)==k
        r=re.fullmatch(r'rsat2_(\d{8})_([NS])(\d{4})([WE])(\d{5})',x['title'])
        lat=int(r[3])*.01*(-1 if r[2]=='S' else 1) if r else np.nan
        lon=int(r[5])*.01*(-1 if r[4]=='W' else 1) if r else np.nan
        yield dict(utc=dt.tz_localize(None),id=x['recordId'],title=x['title'],x=lon,y=lat,
              mode=m['Beam Mode'],polarization=m['Polarization'],image=m.get('Image Id'),link=x['metadataUrl'])
def run(span):
    z=[];counts=[]
    for d in dates(span):
        q=pd.DataFrame(parse(key(d)))
        if len(q)==0:
            counts.append(dict(day=d,total=0,parsed=0,regional=0));continue
        keep=q.x.between(70,120)&q.y.between(-50,12)
        counts.append(dict(day=d,total=len(q),parsed=q.x.notna().sum(),regional=keep.sum()))
        z.append(q[keep|q.x.isna()])
    pd.DataFrame(counts).to_csv(HERE/(span+'_n.csv'),index=False)
    t=pd.concat(z).sort_values('utc')
    t.to_csv(HERE/(span+'_locations.csv'),index=False,float_format='%.2f')
    print(pd.DataFrame(counts).to_string(index=False))
    print('regional samples',t[['utc','title','mode']].head(5).to_string(index=False))
    print('southern',t[t.y.between(-46,-17)].shape)
if __name__=='__main__':
    for span in sys.argv[2:]:
        if sys.argv[1]=='fetch':a.harvest(dict(links(span)),span)
        run(span)
