"""Native per-instrument masks and block accounting of GA's 5 m display mosaics."""
from download import CACHE,HOME,TAGS
import rasterio as rio,numpy as np,pandas as pd
import mmap,time,json,sys
import cv2
from rasterio.windows import Window
from pathlib import Path
from collections import Counter
RAW='https://pid.geoscience.gov.au/dataset/ga/120969'
def keys():
    return [k for k in TAGS.values() if (CACHE/(k+'-extract.json')).exists()]
def tif(key):return CACHE/(key+'.tif')
def mask_tif(key):return CACHE/('valid-'+key+'.tif')
def nodata(key):return 256 if key=='DHJ' else 0
def usable(q):
    return (q>0)&(q<256)
def strength(q,key):
    # Low counts are bright echoes in the two side-scan products. High counts in the SAS views.
    valid=usable(q)
    echo=255.-q.astype('f') if key in ['AUV','Tow'] else q.astype('f')
    echo[~valid]=0
    return echo,valid
def bx(a,ir,ic):
    return Window(ic*512,ir*512,min(512,a.width-ic*512),min(512,a.height-ir*512))
def blockset(a,key):
    nr,nc=(a.height+511)//512,(a.width+511)//512
    assert a.count==1 and a.block_shapes==[(512,512)] and a.crs.to_epsg()==4326
    sizes=np.full((nr,nc),-1,np.int64)
    for j in range(nr):
        for i in range(nc):
            try:sizes[j,i]=a.block_size(1,j,i)
            except rio.errors.RasterBlockError:sizes[j,i]=0
    # Only skip blocks proved byte-for-byte identical to a decoded blank block.
    skip=np.zeros(sizes.shape,bool)
    common,count=Counter(sizes.flatten()).most_common(1)[0]
    if common and common<9000 and count>10:
        with tif(key).open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as data:
            detect=np.argwhere(sizes==common)
            blank=None
            for j,i in detect:
                j,i=int(j),int(i)
                pos=int(a.get_tag_item(f'BLOCK_OFFSET_{i}_{j}','TIFF',1))
                q=data[pos:pos+int(common)]
                if blank is None:
                    tile=a.read(1,window=bx(a,j,i))
                    if not np.all(tile==nodata(key)) or tile.shape!=(512,512):continue
                    blank=q
                if q==blank:skip[j,i]=True
    print(key,'tile sizes',sizes.shape,'common',common,count,'verified blank',skip.sum(),flush=True)
    return sizes,skip
def index(key):
    time0=time.perf_counter()
    h=np.zeros(257,dtype='int64')
    with rio.Env(GDAL_CACHEMAX=250000000),rio.open(tif(key)) as a:
        print(key,a.width,a.height,a.dtypes,a.nodata,a.res,a.bounds,flush=True)
        sizes,skip=blockset(a,key)
        support=np.zeros_like(sizes,dtype='int32')
        rows=np.zeros(a.height,dtype='int64')
        zero=np.zeros(a.height,dtype='int64')
        dark_holes=np.zeros(9,dtype='int64')
        zero_blocks=0
        profile=dict(driver='GTiff',height=a.height,width=a.width,count=1,dtype='uint8',crs=a.crs,
                     transform=a.transform,nodata=0,tiled=True,blockxsize=512,blockysize=512,
                     BIGTIFF='YES',NBITS=1,SPARSE_OK='YES',COMPRESS='DEFLATE')
        with rio.open(mask_tif(key),'w',**profile) as dest:
            for z,(j,i) in enumerate(np.argwhere(~skip)):
                w=bx(a,int(j),int(i))
                tile=a.read(1,window=w)
                assert tile.max()<=256
                hist=np.bincount(tile.ravel(),minlength=257);h+=hist
                valid=usable(tile)
                zero[w.row_off:w.row_off+w.height]+=(tile==0).sum(axis=1)
                if not np.any(tile):zero_blocks+=1
                if valid.any() and (tile==0).any():
                    cnt=cv2.boxFilter(valid.astype('u1'),-1,(3,3),normalize=False,borderType=cv2.BORDER_CONSTANT)
                    dark_holes+=np.bincount(cnt[tile==0],minlength=9)
                if valid.any():
                    dest.write(valid.astype(np.uint8),1,window=w)
                    support[j,i]=int(valid.sum())
                    rows[w.row_off:w.row_off+w.height]+=valid.sum(axis=1)
                if z%5000==0:print(key,'read',z,round(time.perf_counter()-time0,2),flush=True)
        h[nodata(key)]+=a.width*a.height-h.sum()
        assert rows.sum()==support.sum()==h[1:256].sum()
        if key=='DHJ':assert h[0]==zero.sum()
        y=a.transform.f+(np.arange(a.height)+.5)*a.transform.e
        # Lengths per degree on WGS84.
        v=np.deg2rad(y)
        b=1.-.0066943799901413165*np.sin(v)**2
        mx=111319.490793*np.cos(v)/np.sqrt(b)
        my=111319.490793*(1-.0066943799901413165)/(b**1.5)
        area=(rows*mx*my).sum()*np.prod(a.res)*1.e-6
        rec=dict(name=key,epsg=4326,width=a.width,height=a.height,dtype=a.dtypes[0],xstep=a.res[0],ystep=a.res[1],
            west=a.bounds.left,south=a.bounds.bottom,east=a.bounds.right,north=a.bounds.top,
            declared_nodata=a.nodata,used_blank=[0,256] if key=='DHJ' else [0],total_tiles=int(sizes.size),
            blank_identical=int(skip.sum()),extra_zero_blocks=zero_blocks,zeros_surrounded_in_block=int(dark_holes[-1]),
            nonempty_tiles=int((support>0).sum()),valid=int(support.sum()),area_km2=area,
            area_non256_km2=area+(zero*mx*my).sum()*np.prod(a.res)*1.e-6 if key=='DHJ' else None)
        np.savez_compressed(HOME/f'blocks_{key}.npz',support=support,sizes=sizes,hist=h,rows=rows,zero_adjacency=dark_holes)
        print(rec,flush=True)
        (HOME/(key+'_info.json')).write_text(json.dumps(rec,indent=2))
def check(key):
    a=np.load(HOME/f'blocks_{key}.npz')
    rows=a['rows']
    rng=np.random.default_rng(921)
    with rio.open(tif(key)) as raw,rio.open(mask_tif(key)) as mask:
        assert raw.transform==mask.transform and raw.shape==mask.shape
        for j,i in np.argwhere(a['support']>0)[rng.permutation((a['support']>0).sum())[:120]]:
            w=bx(raw,int(j),int(i))
            assert np.array_equal(usable(raw.read(1,window=w)),mask.read(1,window=w))
    print('native mask matched',key,flush=True)
if __name__=='__main__':
    for key in sys.argv[1:] or keys():
        index(key);check(key)
