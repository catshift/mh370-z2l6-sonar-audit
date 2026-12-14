"""Compare later public CAPTION commits without silently overwriting the original study."""
from relate import *
VERSIONS=[('8a8f62db1ed3ba778ad571bc349e1144c07f7b8c','ec8976beb3fc83ccea43bcd42176c4396b8dddd4','2026-12-12 22:00Z',20,35.51,91.12)]
def load_update(commit,blob):
    file='update_'+commit[:12]+'.kml'
    URL[file]=URL['track.kml'].replace('b296bbc57e0805ee1c679efa062945dd9c5344af',commit)
    name=CACHE/file
    if not name.is_file():
        response=requests.get(URL[file],timeout=65)
        response.raise_for_status();name.write_bytes(response.content)
    doc=name.read_bytes()
    assert hashlib.sha1(f'blob {len(doc)}\0'.encode()+doc).hexdigest()==blob
    HASH[file]=hashlib.sha256(doc).hexdigest()
    return stream(file,4),HASH[file]
def run():
    a=dec()
    layers=geometries()
    out=[];lens=[]
    for commit,sha,last,n,s,x in VERSIONS:
        b,d=load_update(commit,sha)
        b=b[(b.utc>=a.utc.min())&(b.utc<=pd.Timestamp(last))].copy()
        first=b[b.utc<=a.utc.max()]
        assert len(a)==len(first)
        ch=GEOD.inv(first.lon,first.lat,a.lon,a.lat)[2]
        assert (first.utc.values==a.utc.values).all() and max(ch)<1.
        day=b[b.utc.dt.day==12]
        assert not day.space.any() and day.iloc[-1].utc==pd.Timestamp(last)
        k=day.iloc[-1]
        check=GEOD.inv(k.lon,k.lat,x,-s)[2]
        g=b[b.utc.dt.day>=8]
        out.append(dict(commit=commit,sha256=d,end=last,n=len(b),distance_nm=b.step.iloc[1:].sum(),
             new_n=len(b)-len(a),max_change_m=max(ch),dec12_n=len(day),dec12_step_nm=day.step.iloc[1:].sum(),
             log_nm=n,offset_m=check))
        p=positions(g)
        for name,obj in layers.items():
            delta=sh.distance(p,obj)
            lens.append(dict(through=last,layer=name,samples=len(p),inside=sum(delta==0.),min_distance_km=delta.min(),median=np.median(delta)))
    a1=pd.DataFrame(out);b1=pd.DataFrame(lens)
    print(a1.drop(columns=['sha256','commit']).round(2).to_string(index=False))
    print(b1[b1.layer.isin(['2024_NW','web_reconstruction','web_remainder'])].round(2).to_string(index=False))
    for nm,data in [('later_ship',a1),('later_layers',b1)]:data.to_csv(ROOT/f'{nm}.csv',index=False,float_format='%.6f',lineterminator='\n')
if __name__=='__main__':run()
