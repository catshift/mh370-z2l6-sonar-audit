"""Enumerate the 70 appendix screenshots in the fixed 2017 PDF. No redistribution of source imagery."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;CACHE=HERE/'.cache';CACHE.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'phase7'))
import registration as reg
import numpy as np,pandas as pd,pymupdf,cv2,hashlib,re
from functools import lru_cache
from pyproj import Geod
G=Geod(ellps='WGS84')
cv2.setNumThreads(1)
@lru_cache()
def doc():
    pdf=HERE.parent/'tmp'/'pdfs'/'ga-phr.pdf'
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==reg.SHA
    return pymupdf.open(pdf)
def im(xref):
    b=doc().extract_image(int(xref))
    return cv2.imdecode(np.frombuffer(b['image'],np.uint8),cv2.IMREAD_COLOR)[:,:,::-1].copy()
def getlist():
    output=[]
    for page in list(doc())[25:]:
        # In the PDF resource dictionary figures 44 and 45 are out of order. Sort by rendered top.
        figs=sorted(page.get_image_info(xrefs=True),key=lambda i:i['bbox'][1])
        blocks=[i for i in page.get_text('blocks') if re.search(r'Figure\s*\d+\s*:',i[4])]
        assert len(blocks)==len(figs),(page.number,len(blocks),len(figs))
        for b,a in zip(sorted(blocks,key=lambda v:v[1]),figs):
            cap=' '.join(b[4].split())
            assert -4<b[1]-a['bbox'][3]<45,(page.number,b[1],a['bbox'])
            if 'representative' in cap.lower():continue
            u=re.search(r'Figure\s*(\d+)\s*:\s*PHR_(\d)\s+(?:Image )?objects?\s+(\d+)',cap,re.I)
            assert u,cap
            nf,scene,no=map(int,u.groups())
            info=doc().extract_image(a['xref'])
            output.append(dict(scene=scene,object=no,figure=nf,page=page.number+1,xref=a['xref'],
                 width=info['width'],height=info['height'],sha256=hashlib.sha256(info['image']).hexdigest()))
    a=pd.DataFrame(output)
    assert len(a)==70
    t=pd.read_csv(reg.ROOT/'tables.csv')
    a=a.merge(t,on=['scene','object'],how='left',validate='one_to_one')
    assert len(a)==70 and a.pixels.min()>0 and a.rating.notna().all()
    a['x']=np.where(a.swap==0,a.printed_lon,a.printed_lat)
    a['y']=np.where(a.swap==0,a.printed_lat,a.printed_lon)
    return a
def scale(a):
    rows=[]
    for row in a.itertuples():
        d=dict(scene=row.scene,object=row.object,pixels=row.pixels,reported=row.m2)
        for k in [4,5]:
            h=k*.000001/2
            cell=abs(G.polygon_area_perimeter([-h,h,h,-h],[row.y-h,row.y-h,row.y+h,row.y+h])[0])
            d['m2_'+str(k)]=cell*row.pixels
        d['inferred_udeg']=5*np.sqrt(row.m2/d['m2_5'])
        rows.append(d)
    s=pd.DataFrame(rows)
    s.to_csv(HERE/'scales.csv',index=False,float_format='%.9g')
    print(s.groupby('scene')[['reported','m2_4','m2_5','inferred_udeg']].median().round(4))
    for k in [4,5]:
        z=s['m2_'+str(k)]-s.reported
        print('scale',k,'within 0.5 m2',sum(abs(z)<=.5),'Q',np.quantile(z,[0,.5,1]).round(3))
def run():
    a=getlist()
    a.to_csv(HERE/'plates.csv',index=False)
    print(a.groupby('scene').width.agg(['size','min','max']))
    scale(a)
if __name__=='__main__':run()
