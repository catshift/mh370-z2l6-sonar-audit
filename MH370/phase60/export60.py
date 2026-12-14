"""Publish the modelled cells, no raw sonar. Four-connected polygons retain the actual 5 m samples."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rasterio.features import shapes,rasterize
from affine import Affine
import shapely
import pyproj
P=Path(__file__).resolve().parent
G=pyproj.Geod(ellps='WGS84')
def affine(x,y):
    a=np.deg2rad(y)
    e=.0066943799901413165
    f=1-e*np.sin(a)**2
    dx=5*np.sqrt(f)/(111319.490793*np.cos(a))
    dy=5*f**1.5/(111319.490793*(1-e))
    return Affine(dx,0,x-dx*200,0,-dy,y+dy*200)
def export():
    d=pd.read_csv(P/'summary.csv')
    f=pd.read_csv(P.parent/'phase56'/'validation.csv').set_index('tag')
    coord=[];pieces=[];tracks=[];rows=[]
    for r in d.itertuples():
        x0,y0=f.loc[r.tag,['x','y']].to_numpy(float)
        transform=affine(x0,y0)
        q=dict(np.load(P/'.cache'/(r.tag+'_samples.npz')))
        keep=dict(np.load(P/'.cache'/(r.tag+'_retained.npz')))
        i,j=q['i'],q['j']
        x,y=transform*(i+.5,j+.5)
        assert np.max(np.hypot(x-q['x'],y-q['y']))<1.e-8
        mask=keep['mask'][1,1]
        assert mask.sum()==r.survive
        coord.append(pd.DataFrame(dict(tag=r.tag,lon=q['x'],lat=q['y'],i=i,j=j,model=keep['central'],
                   retained=mask,robust150=keep['mask'][2,2],clear=keep['clear'])))
        # Inferred strip centres with two hypothetical neighbours, never treated as observed navigation.
        for relative in [-1,0,1]:
            along=np.arange(-2000,2001,100)
            offset=r.phase*np.cos(np.deg2rad(r.axis-53))+1700*relative
            az=r.axis+np.rad2deg(np.arctan2(offset,along))
            xx,yy,_=G.fwd(np.full_like(az,r.x),np.full_like(az,r.y),az,np.hypot(along,offset))
            prop=dict(tag=r.tag,kind='inferred strip' if relative==0 else 'assumed neighbour',index=relative,
                      heading_deg=r.axis,stability=r.stability,phase_m=r.phase)
            tracks.append(dict(type='Feature',properties=prop,geometry=dict(type='LineString',coordinates=np.c_[xx,yy].round(9).tolist())))
        if not mask.any():continue
        im=np.zeros((400,400),np.uint8)
        im[j[mask],i[mask]]=1
        features=[]
        for geom,_ in shapes(im,mask=im>0,transform=transform,connectivity=4):
            poly=shapely.geometry.shape(geom)
            cells=round(poly.area/abs(transform.determinant))
            # Some rings may touch at a point. Repair such cases, then rerasterize the result.
            if not poly.is_valid:poly=shapely.make_valid(poly)
            poly=shapely.orient_polygons(poly)
            assert poly.is_valid and poly.geom_type in ['Polygon','MultiPolygon']
            area=abs(G.geometry_area_perimeter(poly)[0])
            assert abs(area/cells-25.)<.02
            features.append((cells,area,poly))
        assert sum(n for n,a,g in features)==mask.sum()
        assert np.array_equal(rasterize([(g,1) for n,a,g in features],out_shape=im.shape,transform=transform),im)
        features.sort(key=lambda t:-t[0])
        for k,(n,a,g) in enumerate(features):
            prop=dict(tag=r.tag,part=k+1,status='model sensitivity only',cells=n,geodesic_m2=round(a,3),
                      above_bottom_m=125,object_m=2,heading_deg=r.axis,stability=r.stability)
            pieces.append(dict(type='Feature',properties=prop,geometry=shapely.geometry.mapping(g)))
        rows.append(dict(tag=r.tag,cells=int(mask.sum()),parts=len(features),largest=features[0][0],
                         core_m2=features[0][1],total_m2=sum(a for n,a,g in features)))
    for fn,v in [('cells',pieces),('lines',tracks)]:
        z=dict(type='FeatureCollection',name='MH370 model only, not for navigation',features=v)
        (P/(fn+'.geojson')).write_text(json.dumps(z,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
    pd.concat(coord,ignore_index=True).to_csv(P/'samples.csv.gz',index=False,float_format='%.11f',compression={'method':'gzip','mtime':0})
    a=pd.DataFrame(rows)
    a.to_csv(P/'parts.csv',index=False,float_format='%.4f')
    print(a.round(1).to_string(index=False))
if __name__=='__main__':export()
