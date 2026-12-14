"""Only extract numeric/map information from the bottom right item on the second page. Local cache only."""
from get85 import *
import cv2,numpy as np
def extract():
    headers=pd.read_csv(P/'headers.csv')
    data=[]
    with fitz.open(C/'gp.pdf') as d:
        for z in headers.itertuples():
            p=d[z.page]
            selected=[]
            for xr,_,w,h,*_ in p.get_images():
                rects=p.get_image_rects(xr)
                if w>180 and any(j.y0>400 for j in rects):
                    raw=d.extract_image(xr)['image'];selected.append(raw)
                    img=cv2.imdecode(np.frombuffer(raw,'u1'),cv2.IMREAD_COLOR)
            if selected:
                assert len(selected)==1
                (C/f'map{z.page+1}.jpg').write_bytes(raw)
                data.append(dict(gp=z.gp,page=z.page+1,w=w,h=h,sha256=hashlib.sha256(raw).hexdigest()))
    df=pd.DataFrame(data);df.to_csv(P/'mapfiles.csv',index=False)
    print(df.groupby(['w','h']).gp.apply(list))
    imgs=[]
    for k in range(0,18):
        z=headers.iloc[k]
        fil=C/f'map{z.page+1}.jpg'
        a=cv2.imread(str(fil)) if fil.exists() else np.zeros((250,375,3),dtype='u1')
        a=cv2.resize(a,(375,250),interpolation=cv2.INTER_AREA)
        cv2.putText(a,str(z.page+1),(7,243),cv2.FONT_HERSHEY_SIMPLEX,.8,(0,255,255),2)
        imgs.append(a)
    cv2.imwrite(str(C/'index.png'),np.vstack([np.hstack(imgs[j:j+3]) for j in range(0,18,3)]))
if __name__=='__main__':extract()
