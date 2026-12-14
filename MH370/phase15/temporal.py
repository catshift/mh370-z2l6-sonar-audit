"""Compare fill with the pre-existing seabed color, retaining an exception for the initially
painted leg. Evaluate multiple thresholds so the area bias remains visible.
"""
from progress import *
from known import G
def site_box():
    # Independent diagram 1 digitisation by Frederik Lilani (CC BY 4.0), not the weekly coverage.
    file=ROOT.parent/'research/oi-2018-sites.geojson'
    if not file.is_file():
        file=CACHE/file.name
        if not file.is_file():
            doc=requests.get('https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/main/layers/'+file.name,timeout=60)
            doc.raise_for_status();file.write_bytes(doc.content)
    assert hashlib.sha256(file.read_bytes()).hexdigest()=='08d6275a1c17a4fcb4093f7e345cf0822acfa0ad241dc0d32de06eb78f4ec0b7'
    s=next(f for f in json.loads(file.read_bytes())['features'] if f['properties']['site']=='site-1')
    return sh.make_valid(base.geo(s))
def analyze():
    uv,ok,ref,area=footprint()
    p=to_ground(uv[ok],10)
    ll=np.column_stack(base.ll(*p.T))
    original=np.zeros_like(ok)
    original[ok]=sh.contains_xy(site_box(),*p.T)
    # The NW leg was not yet colored in U1. Separate geographically to estimate background there.
    m=(ll[:,0]-np.interp(-ll[:,1],[31.,32.,33.,34.,35.,36.5],[97.5,96.25,95.16,94.1,93.,90.9]))<0.
    expected=np.array([168,206,194])
    def colors(n):
        return sample_pixels(pic(n),move(uv[ok],warp(n)))
    t=colors(1);r=np.linalg.norm(t-expected,axis=1)
    d=[];before={}
    q=pd.read_csv(ROOT/'geological.csv').query('baseline')
    diag=[]
    for n in range(1,19):
        x=colors(n)
        delta=np.linalg.norm(x-expected,axis=1)
        diff=r-delta
        for cut in [45,65,85]:
            for threshold in [0.,25.,45.]:
                visible=(delta<=cut)&(~m|(diff>=threshold))&np.isfinite(r)
                v=np.zeros_like(ok);v[ok]=visible
                # Discard tiny unsupported components, close the thin dark drawing strokes.
                c,l=label(v,generate_binary_structure(2,2));sizes=np.bincount(c.ravel())
                keep=(c!=0)&(sizes[c]>60)
                v=binary_closing(keep,np.ones((3,3)))
                old=before.get((cut,threshold),np.zeros_like(v))
                d.append(dict(n=n,cut=cut,threshold=threshold,raw=area[ok][visible].sum(),area=area[v].sum(),
                         original=area[v&original].sum(),extension=area[v&~original].sum(),
                         outside=area[v&~ref].sum(),increase=area[v&~old].sum(),decrease=area[old&~v].sum()))
                before[cut,threshold]=v
                if cut!=65 or threshold!=25:continue
                for row in q.iloc[:3].itertuples():
                    xy=base.xy(row.lon,row.lat)
                    ds=np.linalg.norm(p-xy,axis=1)
                    j=ds.argmin()
                    diag.append(dict(n=n,tag=row.tag,sideNW=m[j],first_delta=r[j],now_delta=delta[j],
                               raw=visible[j],mask=v[ok][j],minnear=np.min(ds[v[ok]]),
                               local1=np.mean(v[ok][ds<1.5]),local3=np.mean(v[ok][ds<3.])))
    a=pd.DataFrame(d);b=pd.DataFrame(diag)
    a.to_csv(ROOT/'time_masks.csv',index=False,float_format='%.4f')
    b.to_csv(ROOT/'control_masks.csv',index=False,float_format='%.5f')
    print(a.query('threshold==25 and cut==65').round().iloc[:14].to_string(index=False))
    print(b.query('n in [2,5,10,11,18]').round(2).to_string(index=False))
if __name__=='__main__':analyze()
