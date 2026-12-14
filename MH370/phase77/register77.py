"""Register native figure 73 against ticks only. Other layers serve as checks, never control points."""
from pathlib import Path
from functools import lru_cache
import hashlib,io
import numpy as np,pandas as pd
from PIL import Image
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
import pymupdf
P77=Path(__file__).resolve().parent;C77=P77/'.cache';C77.mkdir(exist_ok=True)
ROOT=P77.parent
@lru_cache()
def pic():
    f=ROOT/'tmp'/'pdfs'/'ops-archived.pdf'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='bb6ccea27d83d42caeaea2dfaad9c8b0b8e9e12c7e75c103fbf0e09628509bf3'
    with pymupdf.open(f) as pdf:
        p=pdf[104]
        item=next(k for k in p.get_images() if k[2:4]==(1301,1191))
        b=pdf.extract_image(item[0])['image']
    return np.asarray(Image.open(io.BytesIO(b)),float)
def ticks():
    # Printed ticks are near-white 3–4 pixel wide bars; line edges absorb local background.
    z=pic().min(axis=-1)
    result=[]
    for tag,degree,centers,pixels in [('x',range(86,99,2),[160,336,513,689,865,1042,1218],z[6:17,:]),('y',range(32,41,2),[146,354,569,788,1014],z.T[6:17,:])]:
        for deg,u in zip(degree,centers):
            patch=pixels[:,u-6:u+7]
            def mid(a):
                return float(np.average(np.arange(u-6,u+7),weights=a.sum(axis=0)))
            c=np.clip(patch-220,0,30)
            result.append(dict(axis=tag,deg=deg,pixel=mid(c),high=mid(patch>236),mid=mid(patch>205),manual=u))
    return pd.DataFrame(result)
def project(s,style):
    if style in ('sphere','ellipsoid'):
        q=np.sin(np.deg2rad(s))
        e=np.sqrt(.00669437999) if style=='ellipsoid' else 0.
        return np.arctanh(q)-e*np.arctanh(e*q)
    return s
@lru_cache()
def coeff(axis='x',style='linear',mode='pixel',omit=None):
    d=ticks();d=d[(d.axis==axis)&(d.deg!=omit)]
    return np.polyfit(project(d.deg.values,style),d[mode].to_numpy(),{'quad':2,'cubic':3}.get(style,1))
def uv(x,y,style='ellipsoid',mode='pixel'):
    return np.polyval(coeff(mode=mode),x),np.polyval(coeff('y',style,mode),project(-np.asarray(y),style))
def ll(u,v):
    x=(u-coeff()[1])/coeff()[0]
    y=np.arange(28,45,.00001)
    axis=np.polyval(coeff('y','ellipsoid'),project(y,'ellipsoid'))
    return x,-np.interp(v,axis,y)
def gridtest():
    d=ticks();out=[]
    for r in d.itertuples():
        for style in (['linear'] if r.axis=='x' else ['linear','sphere','ellipsoid','quad','cubic']):
            for mode in ['pixel','high','mid','manual']:
                x=project(r.deg,style);z=getattr(r,mode)
                pred=np.polyval(coeff(r.axis,style,mode),x);alt=np.polyval(coeff(r.axis,style,mode,r.deg),x)
                out.append(dict(axis=r.axis,model=style,position=mode,deg=r.deg,pixel=z,fit=pred,residual=pred-z,loo=alt-z))
    a=pd.DataFrame(out)
    a.to_csv(P77/'ticks.csv',index=False,float_format='%.8f')
    print(a.query("position=='pixel'").groupby(['axis','model'])[['residual','loo']].agg(lambda q:np.max(abs(q))).round(4))
    print('XY coeffs',coeff(),coeff('y','ellipsoid'),flush=True)
def sample(img,x,y,order=1):
    x,y=np.broadcast_arrays(x,y)
    return map_coordinates(img,np.vstack([y.ravel(),x.ravel()]),order=order,cval=np.nan).reshape(x.shape)
def blackarc():
    arcs=pd.read_csv(ROOT/'phase10'/'arc_deltas.csv')
    arcs=arcs[(arcs.s>=32.1)&(arcs.s<=39.6)]
    def measure(name,u,v):
        dx,dy=np.gradient(u),np.gradient(v)
        den=np.hypot(dx,dy);nx=dy/den;ny=-dx/den
        k=np.arange(-18.,18.001,.25)
        brightness=sample(pic().max(axis=2),u[:,None]+nx[:,None]*k,v[:,None]+ny[:,None]*k)
        # the black curve is the only extensive line within the dark gray interior
        loc=np.nanmin(brightness,axis=1)
        w=np.clip(66.-brightness,0,66);w=np.nan_to_num(w)
        center=(w@k)/np.maximum(w.sum(axis=1),1.e-9)
        width=(brightness<60.).sum(axis=1)*.25
        ok=(loc<40)&(width>=1.)&(width<=6.)
        return pd.DataFrame(dict(ref=name,s=arcs.s,u=u,v=v,dark=loc,width=width,good=ok,delta=center))
    out=[]
    for name in ['ga','0','20000','40000']:
        x,y=(arcs.ga,arcs.s) if name=='ga' else (arcs['lon_'+name],arcs['s_'+name])
        u,v=uv(x.to_numpy(),-y.to_numpy())
        out.append(measure(name,u,v))
    q=pd.concat(out)
    print(q[q.good].groupby('ref').delta.agg(['count','median','mean','std','min','max']).round(3))
    q.to_csv(P77/'black.csv.gz',index=False,float_format='%.6f',compression={'method':'gzip','mtime':0})
if __name__=='__main__':gridtest();blackarc()
