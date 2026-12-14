"""Link historical filenames to official example IDs. Filename inclusion only."""
from archives import *
from collections import defaultdict,Counter
from hashlib import sha1
from base64 import b32encode
from html import unescape
from pyproj import Geod
from PIL import Image
import numpy as np
from io import BytesIO
GEOD=Geod(ellps='WGS84')
def references(label):
    codes=re.findall(r'RMSF[DE]\d{3}|BSF[DE]\d{4}|(?:F[DES]|HH)\d{4}|(?:GP|DJ)-?\d{3}|GK_T0161|Pr_D_JH_0591',label)
    return [re.sub(r'^GP(?=\d)','GP-',c) for c in codes]
def archived():
    dirs=[];pdfs=[]
    for i,h in enumerate(js('way0')[1:]):
        if i<11:continue
        key='history_%02d'%i
        d=b32encode(sha1(get(key)).digest()).decode()
        assert d==h[5],(key,d,h[5])
        base=h[2].split('/catalog/iy57/')[-1].rsplit('catalog.html',1)[0]
        for line in re.findall('<tr[^>]*>(.*?)</tr>',read(key),re.S):
            f=re.findall('<tt>(.*?)</tt>',line)
            if len(f)!=3:continue
            s,v,m=f
            if s.endswith('/'):
                dirs.append(dict(source=key,cdx_time=h[1],cdx_sha1=d,subdir=base+s))
            elif s.lower().endswith('.pdf'):
                assert i==12
                ids=references(s)
                assert ids,s
                pdfs.append(dict(file=s,size=v,modified=m,primary=ids[0],tokens='|'.join(ids),
                                 rov='ROV' in s,auv='AUV' in s))
    a=pd.DataFrame(pdfs);b=pd.DataFrame(dirs)
    assert len(a)==a.file.nunique()==669
    a.to_csv(LOC/'registry.csv',index=False)
    b.to_csv(LOC/'subdirs.csv',index=False)
    print(len(a),a.primary.nunique(),a.rov.sum(),a.auv.sum(),len(b))
    return a
def tagged(kind):
    for f in js(kind+'_0_points')['features']:
        p=f['properties']
        yield p['CONTACT_RE'],f['geometry']['coordinates'],p
def locs(a):
    links=defaultdict(list)
    for r in a.itertuples():
        for c in r.tokens.split('|'):links[c].append(r.file)
    t={};out=[];imgs=[]
    for kind in ['MH370_Phase_2_contacts','Contact_Locations']:
        for ref,xy,p in tagged(kind):
            x,y=xy
            tokens=references(ref)
            assert tokens
            matched=sorted(set(q for s in tokens for q in links.get(s,[])))
            assert ref not in t or kind=='Contact_Locations'
            if ref in t:
                w=t[ref];w['dxy_m']=GEOD.inv(x,y,w['lon'],w['lat'])[2]
            else:
                w=dict(ref=ref,lon=x,lat=y,OBJECTID=int(p.get('OBJECTID',p.get('OBJECT_ID'))),
                    block=p['BLOCK_NO'].strip(),kind=p['CONTACT_CL'],
                    public43=kind=='MH370_Phase_2_contacts',gallery=0,
                    file=p.get('ACOUSTIC_S',''),ping=p.get('PING_NO',''),
                    ids='|'.join(tokens),missing='|'.join(q for q in tokens if q not in links),
                    primary_in_registry=bool(links.get(tokens[0])),files=len(matched),matches='|'.join(matched))
                t[ref]=w;out.append(w)
            if kind=='Contact_Locations':
                w['gallery']=p['FID']
                w['example']=p['CONTACT_DE'].split(' -')[0].strip()
                w['gallery_objectid']=p['OBJECT_ID']
                for j in [1,2,3]:
                    url=(p['Image_'+str(j)] or '').strip()
                    if not url:continue
                    key='image_%02d_%d'%(p['FID'],j)
                    im=Image.open(BytesIO(get(key)));im.verify()
                    imgs.append(dict(id=key,ref=ref,lon=x,lat=y,label=p[f'Image{j}_NAME'],url=url,width=im.width,height=im.height))
    result=pd.DataFrame(out)
    result.to_csv(LOC/'crosswalk.csv',index=False,float_format='%.12g')
    pd.DataFrame(imgs).to_csv(LOC/'images.csv',index=False,float_format='%.12g')
    print(result.shape,result.primary_in_registry.sum(),(result.files>0).sum(),len(imgs))
    print(result[(result.gallery>0)|(result.missing!='')][['ref','OBJECTID','gallery_objectid','dxy_m','files','missing']].round(2).to_string(index=False))
    return result
def distances(g):
    b=pd.read_csv(LOC.parent/'phase6'/'void_ranking.csv')
    rec=[]
    for w in b.itertuples():
        dist=GEOD.inv(np.repeat(w.x,len(g)),np.repeat(w.y,len(g)),g.lon,g.lat)[2]
        for nm,mask in [('43',g.public43),('12',g.gallery>0)]:
            j=np.argmin(np.where(mask,dist,np.inf))
            rec.append(dict(id=w.id,layer=nm,nearest=g.ref.iloc[j],km=dist[j]/1000))
    c=pd.DataFrame(rec)
    c.to_csv(LOC/'nearest.csv',index=False,float_format='%.7f')
    print(c.loc[c.km.idxmin()].to_dict(),c[c.id.isin(['B0006','B0025'])].to_string(index=False))
if __name__=='__main__':distances(locs(archived()))
