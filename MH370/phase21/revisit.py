"""NOAA historical orbit -> World Bank single-pass swath subset. Only anonymous public GETs."""
from pathlib import Path
import sys
import math
import os
import time
import re
import json
import requests
from hashlib import sha256
import datetime as dt
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from rasterio.io import MemoryFile
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase18'))
import archive as ar
import orbit as orb
import scene
from sgp4.api import Satrec
from sgp4.io import verify_checksum
CACHE=HERE/'.cache'
CACHE.mkdir(exist_ok=True)
START=orb.EPOCH[7]
BOX=(91.6,2.85,96.65,7.9)
KEYS=['rad','sample','flag']
DELTAS=[0]+[a*i for j in [range(1,8),range(16,513,16)] for i in j for a in [-1,1]]
def save(d,f):
    d.to_csv(HERE/f,index=False,float_format='%.10f')
def all_sat():
    rows=ar.CACHE.joinpath('NPP_historical_tle.txt').read_text().splitlines()
    sats={}
    for x,y in zip(rows,rows[1:]):
        if not x.startswith('1 37849') or not y.startswith('2 37849'):continue
        yy=int(x[18:20])+2000
        if not 2012<=yy<=2021:continue
        stamp=dt.datetime(yy,1,1)+dt.timedelta(days=float(x[20:32])-1)
        try: verify_checksum(x,y)
        except ValueError:continue
        sats[stamp]=(x,y)
    return sats
def times(deltas=DELTAS,folder=HERE):
    sats=all_sat()
    target=orb.ecef(*orb.L0,0)
    table=[];used=[]
    for delta in deltas:
        around=START+dt.timedelta(days=delta)
        nearest=min(sats,key=lambda t:abs((around-t).total_seconds()))
        a,b=sats[nearest]
        if a not in used: used+=[a,b]
        sat=Satrec.twoline2rv(a,b)
        def line(s):
            pos,vel=orb.coord(around+dt.timedelta(seconds=s),sat)
            return (target-pos)@vel
        grid=np.arange(-4800,6600,120.)
        v=np.array([line(s) for s in grid])
        roots=[]
        for idx in np.where((v[:-1]>=0)&(v[1:]<0))[0]:
            z=brentq(line,grid[idx],grid[idx+1])
            when=around+dt.timedelta(seconds=z)
            pos,_=orb.coord(when,sat)
            az,zen=orb.polar(target,pos)
            roots.append(dict(delta=delta,estimate=when.isoformat(timespec='milliseconds'),orbit=nearest.isoformat(),
                      lag=(when-nearest).total_seconds()/3600.,az=az,zen=zen,range_km=np.linalg.norm(pos-target)))
        table.append(min(roots,key=lambda r:r['range_km']))
    df=pd.DataFrame(table)
    save(df,folder/'predicted.csv')
    (folder/'elements.txt').write_text('\n'.join(used)+'\n',encoding='ascii')
    return df
def entries(r):
    when=dt.datetime.fromisoformat(r.estimate)
    def catalog(date):
        return ar.list_day(date.strftime('%Y%m%d'),date.strftime('%H'),'SVDNB')
    day=when.strftime('%Y%m%d')
    keys=catalog(when)
    if when.minute<6:keys+=catalog(when-dt.timedelta(hours=1))
    def dist(name):
        t=re.search(r'_t(\d{7})_e(\d{7})_',name)
        stamps=[dt.datetime.strptime(day+i+'00000','%Y%m%d%H%M%S%f') for i in t.groups()]
        return max((stamps[0]-when).total_seconds(),(when-stamps[1]).total_seconds(),0.)
    key,n=min(((a,n) for a,n in keys if a.endswith('.tif')),key=lambda r:dist(r[0]))
    if dist(key)>2.:raise ValueError('No aggregate during predicted pass')
    ag=re.search(r'npp_d\d{8}_t(\d{7})_e\d{7}_b\d{5}',key)
    name=ag[0]
    out=[dict(delta=r.delta,id=name,layer='rad',key=key,n=n)]
    for layer,tag in [('sample','GDTCN'),('flag','')]:
        candidates=ar.list_day(day,ag[1][:2],tag)
        selected=[(s,b) for s,b in candidates if name in s and s.endswith('.tif')]
        if len(selected)!=1 and layer=='sample':
            selected=[(s,b) for s,b in ar.list_day(day,ag[1][:2],'GDNBO') if name in s and s.endswith('samples.co.tif')]
        if len(selected)!=1: raise KeyError(f'{layer}: {len(selected)} files')
        out.append(dict(delta=r.delta,id=name,layer=layer,key=selected[0][0],n=selected[0][1]))
    return out

def tile_data(n,loader,box=BOX,scale=240):
    # Read the TIFF header + GDAL's declared tile byte ranges. Only the desired full-resolution tiles are decoded.
    start=loader(0,min(n,131072))
    with MemoryFile() as mem:
        mem.write(start)
        mem.seek(n-1)
        mem.write(b'\0')
        mem.seek(0)
        with mem.open() as src:
            assert src.count==1 and src.crs.to_epsg()==4326 and src.is_tiled
            tr=src.transform
            assert abs(tr.a-1/scale)<1.e-7 and abs(tr.e+1/scale)<1.e-7,tr
            a,b,c,d=box
            top,left=src.index(a,d);end,right=src.index(c,b)
            req=Window(left,top,right-left+1,end-top+1)
            win=req.intersection(Window(0,0,src.width,src.height))
            bh,bw=src.block_shapes[0]
            ranges=[]
            for i in range(win.row_off//bh,(win.row_off+win.height-1)//bh+1):
                tiles=[]
                for j in range(win.col_off//bw,(win.col_off+win.width-1)//bw+1):
                    def part(kind):return int(src.get_tag_item(f'BLOCK_{kind}_{j}_{i}','TIFF',bidx=1) or 0)
                    off,size=part('OFFSET'),part('SIZE')
                    if off==size==0:continue
                    assert size>0 and 0<off<off+size<=n
                    tiles.append((off,off+size))
                if tiles:
                    lo=min(t[0] for t in tiles);hi=max(t[1] for t in tiles)
                    assert hi-lo<12_000_000
                    if ranges and lo>=ranges[-1][1] and hi-ranges[-1][0]<3_000_000 and lo-ranges[-1][1]<40000:
                        ranges[-1]=(ranges[-1][0],hi)
                    else:ranges.append((lo,hi))
            tr2=src.window_transform(win)
        total=len(start)
        for l,h in ranges:
            chunk=loader(l,h)
            assert len(chunk)==h-l
            mem.seek(l);mem.write(chunk)
            total+=h-l
        mem.seek(0)
        with mem.open() as src:
            v=src.read(1,window=win)
    return v,tuple(tr2)[:6],(win.row_off,win.col_off),total,1+len(ranges)

def test():
    q=scene.read(box=BOX,layers=KEYS)
    for k,p in scene.files(layers=KEYS).items():
        with p.open('rb') as f:
            def load(i,j):f.seek(i);return f.read(j-i)
            v,t,o,n,b=tile_data(p.stat().st_size,load)
            assert t==tuple(q['trans'])[:6] and o==q['off'] and np.array_equal(v,q[k])
            print('full vs tiles OK',k,v.shape,n,b,flush=True)
def remote(row,box=BOX,folder=CACHE,scale=240):
    path=folder/f'{row.id}_{row.layer}.npz'
    if not path.exists():
        url=ar.WB+row.key
        with requests.Session() as session:
            def loader(i,j):
                for ii in range(4):
                    try:
                        with session.get(url,headers={'Range':f'bytes={i}-{j-1}','Accept-Encoding':'identity'},
                                stream=True,timeout=(12,40)) as r:
                            r.raise_for_status()
                            assert r.status_code==206 and r.headers['Content-Range']==f'bytes {i}-{j-1}/{row.n}'
                            b=r.content
                            assert len(b)==j-i
                            return b
                    except Exception:
                        if ii>=3: raise
                        time.sleep(1.5*ii+.5)
            a,t,o,n,b=tile_data(row.n,loader,box,scale=scale)
            h=sha256(a.tobytes()).hexdigest()
            tmp=path.with_suffix('.part.npz')
            np.savez_compressed(tmp,a=a,trans=t,off=o,digest=h,n=n,b=b)
            tmp.replace(path)
    with np.load(path) as z:
        a=z['a']
        assert sha256(a.tobytes()).hexdigest()==str(z['digest'])
        return dict(**row._asdict(),sha256=str(z['digest']),bytes_read=int(z['n']),calls=int(z['b']),rows=a.shape[0],cols=a.shape[1])
def one(r):
    try:
        q=pd.DataFrame(entries(r))
        out=[remote(z) for z in q.itertuples(index=False)]
        print('ok',r.delta,out[0]['id'],flush=True)
        return out,None
    except Exception as exc:
        print('failed',r.delta,str(exc)[:130],flush=True)
        return [],dict(delta=r.delta,fail=type(exc).__name__,message=str(exc)[:140])
def run(deltas):
    test()
    w=times()
    if deltas:w=w[w.delta.isin(deltas)]
    with ThreadPoolExecutor(3) as pool:
        out=list(pool.map(one,w.itertuples()))
    a=pd.DataFrame([z for q,_ in out for z in q])
    err=pd.DataFrame([e for _,e in out if e],columns=['delta','fail','message'])
    if deltas:
        print(a[['delta','layer','bytes_read','calls']].to_string(index=False) if not a.empty else err)
    else:
        save(a,'sources.csv')
        save(err,'failures.csv')
if __name__=='__main__':
    if 'test' in sys.argv:
        test();print(times().iloc[:20].to_string(index=False))
    else:run(list(map(int,sys.argv[1:])))
