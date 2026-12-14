"""Date and position controls on the worldwide EODMS time-series metadata."""
from history import *
from pyproj import Geod
G=Geod(ellps='WGS84')
def allrecords():
    p=pd.concat([pd.DataFrame(parse(key(t))) for k in ('early','south','follow') for t in dates(k)]).sort_values('utc')
    assert not p[['x','y','image']].isna().any().any() and p.id.is_unique
    for k,s,e in [('rs2event','2014-03-07 23:25:00','2014-03-08 00:36:00'),('rs2control','2014-03-07 00:00:00','2014-03-07 04:00:00')]:
        assert set(p[p.utc.between(s,e)].id)==set(v['id'] for v in parse(k))
    return p
def shots():
    p=allrecords()
    z=p[p.x.between(75,110)&p.y.between(-47,-18)]
    print('world',len(p),p.image.nunique(),'region',len(z),z.image.nunique())
    r=z.groupby(['utc','image','x','y','mode','polarization']).agg(n=('id','size'),ids=('id',lambda s:','.join(map(str,s)))).reset_index()
    print('unique groups',len(r))
    ref=pd.read_csv(HERE.parent/'phase37'/'plates.csv')
    lon,lat=np.meshgrid(ref.x,r.x)
    dist=G.inv(lon.copy(),np.broadcast_to(ref.y.to_numpy(),lon.shape).copy(),lat.copy(),np.broadcast_to(r.y.to_numpy()[:,None],lon.shape).copy())[2]/1000
    r['minGA']=dist.min(axis=1)
    r['hours_after']=(r.utc-pd.Timestamp('2014-03-23 04:09:00')).dt.total_seconds()/3600.
    r.to_csv(HERE/'southern.csv',index=False,float_format='%.7f')
    print(r.groupby(r.utc.dt.date).agg(n=('image','size'),minS=('y','max'),maxS=('y','min'),km=('minGA','min')).round(1))
    return r
def probes(r):
    x=r.sort_values('minGA').iloc[0]
    y=r[r.utc.dt.day==23].iloc[0]
    ids=set(str(x.ids).split(',')+str(y.ids).split(','))
    for k in sorted(set([key(x.utc),key(y.utc),'rs2event'])):
        p=a.js(k)['results']
        for v in p:
            if str(v['recordId']) not in ids and not (k=='rs2event' and p[0]==v):continue
            u=v['thumbnailUrl']
            assert u.startswith(BASE.split('/rapi/')[0]+'/getObject?') and 'ObjectType=Thumbview' in u
            yield 'thumb_'+str(v['recordId']),u
if __name__=='__main__':
    q=shots()
    if 'fetch' in sys.argv:a.harvest(dict(probes(q)),'thumbnails',sys.argv[2:])
