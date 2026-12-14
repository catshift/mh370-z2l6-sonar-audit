"""Positive contacts test whether geometry is at least possible. Does not estimate sensitivity."""
from pathlib import Path
import sys,json
ROOT54=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT54.parent/'phase53'))
from sensitivity import *
from functools import lru_cache
@lru_cache(4)
def alt_tile(k):
    return read_alt(k)
def values(model,lon,lat):
    if model=='ga':
        xx,yy=MERC.transform(lon.ravel(),lat.ravel())
        with rio.open(DEPTH) as f:
            x=(xx-f.transform.c)/f.transform.a-.5;y=(yy-f.transform.f)/f.transform.e-.5
            left=max(0,int(x.min())-3);top=max(0,int(y.min())-3)
            w=int(x.max())-left+5;h=int(y.max())-top+5
            if w<1 or h<1 or left>=f.width or top>=f.height:return np.full_like(lon,np.nan)
            z=f.read(1,window=rio.windows.Window(left,top,w,h),masked=True).astype('f').filled(np.nan)
            z[(z<-20000)|(z>10000)]=np.nan
            q=sample(z,[y-top,x-left],order=1,cval=np.nan)
            return q.reshape(lon.shape)
    v=np.full_like(lon,np.nan)
    for k,d in windows():
        use=(lon>=d['west']+.02)&(lon<d['east']-.02)&(lat>=d['south']+.02)&(lat<d['north']-.02)
        if not use.any():continue
        x,y,z=alt_tile(k)
        v[use]=sample(z,[index(lat[use],y),index(lon[use],x)],order=1,cval=np.nan)
    return v
def get_contact(x,y,heading,dist,h,model):
    # Assume target located directly across-track, test either side.
    s=np.linspace(0,dist,max(3,1+int(np.ceil(dist/10))))
    a,b,c,d=[v.ravel() for v in np.broadcast_arrays(x,y,np.array([heading+90,heading-90])[:,None],s[None,:])]
    u,v,_=G.fwd(a,b,c,d)
    q=values(model,u.reshape(2,-1),v.reshape(2,-1))
    dz=q-q[:,0,None]
    need=np.max(dz[:,1:-1]*(dist/s[None,1:-1]),axis=1)-dz[:,-1]
    flags=need>=h
    return dict(bed=-q[0,0],first=need[0],second=need[1],available=np.isfinite(need).sum(),
          one_clear=(need<h).any(),both_hidden=flags.all(),one_hidden=flags.any())
def main():
    f=json.loads((ROOT54.parent/'phase3'/'ga_contacts.geojson').read_text(encoding='utf8'))
    rows=[]
    for item in f['features']:
        x,y=item['geometry']['coordinates']
        v=item['properties'];ref=v['CONTACT_RE'];fs=v['ACOUSTIC_S'] or ''
        kind='AUV' if ('HUGIN' in fs.upper() or ref.startswith('HH')) else ('Go' if ref.startswith('GP') else 'Tow')
        h,d,hd=v['FISH_HEIGH'],v['RANGE_CONT'],v['HEADING_D']
        if h<=0 or d<=0:continue
        for unit,dist in [('ground',d),('slant',np.sqrt(max(0,d*d-h*h)))]:
            if dist<=0:continue
            for key in ('ga','gmrt'):
                if key=='gmrt' and not(87.1<=x<=89.5 and -39.<=y<=-37.):continue
                r=get_contact(x,y,hd,dist,h,key)
                rows.append(dict(ref=ref,x=x,y=y,sensor=kind,model=key,unit=unit,record=d,h=h,course=hd,ground=dist,**r))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT54/'contacts.csv',index=False,float_format='%.8f')
    print(d.groupby(['model','sensor','unit']).agg(n=('ref','size'),pairs=('available',lambda z:sum(z==2)),one_visible=('one_clear','sum'),
          hidden=('both_hidden','sum'),either_hidden=('one_hidden','sum')).to_string())
    print(d[d.ref.str.startswith('FE0108')][['ref','model','unit','first','second','h']].round(2).to_string(index=False))
if __name__=='__main__':main()
