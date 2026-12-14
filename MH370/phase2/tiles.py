import numpy as np,requests,concurrent.futures as cf
from PIL import Image
from io import BytesIO
from pathlib import Path
bases=['https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/','https://s3-ap-southeast-2.amazonaws.com/mh370-cache/MH370_Phase2_5m_WGS84/']
def tile(x,y,z):return (x+180)/360*2**z,(1-np.arcsinh(np.tan(np.radians(y)))/np.pi)*2**(z-1)
def test(k):
 z,b=k;col,row=tile(92.771017,-34.681567,z); link=bases[b]+f'L{z}R{int(row)}C{int(col)}.png'
 try:
  rr=requests.get(link,timeout=12)
  print(z,b,rr.status_code,len(rr.content),rr.content[:55],flush=True)
  if rr.ok:print(Image.open(BytesIO(rr.content)).size);Path(f'probe{z}_{b}.png').write_bytes(rr.content)
 except Exception as e:print(str(e)[:90])
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as pool:list(pool.map(test,[(z,b) for b in [0,1] for z in [12,14,15,16]]))
