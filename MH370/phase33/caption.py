"""Public recovery survey KML files, raw data kept out of the repository."""
from tiles import *
from io import BytesIO
from xml.etree import ElementTree as ET
from html import unescape
def urls():
    d=(CACHE/'caption.html').read_text(encoding='utf8')
    for url in sorted(set(re.findall(r'href=["\x27]([^"\x27]+)',d))):
        if url.startswith('https://www.mh370-caption.net/wp-content/uploads/') and url.lower().endswith('.zip'):yield url
def inner(b,k=0):
    if k>2:raise ValueError('depth')
    with zipfile.ZipFile(BytesIO(b)) as z:
        assert sum(i.file_size for i in z.infolist())<40_000_000
        for i in z.infolist():
            if i.filename.lower().endswith('.kmz'):yield from inner(z.read(i),k+1)
            if i.filename.lower().endswith('.kml'):yield z.read(i)
def kml(phase):
    b=(CACHE/('ship%d'%phase)).read_bytes()
    if phase in [4,5]:return b
    return next(inner(b))
def load(phase):
    b=kml(phase)
    assert b'<!DOCTYPE' not in b.upper() and b'<!ENTITY' not in b.upper()
    root=ET.fromstring(b)
    for n in root.iter():n.tag=n.tag.split('}')[-1]
    return root
def refresh():
    previous={v['path'].rsplit('/',1)[-1]:v['sha256'] for v in listed()}
    s=[];links=list(urls())
    assert len(links)==5
    for i,u in zip([40,2,3,1,18],links):
        f=CACHE/f'ship{i}'
        if not f.exists():
            q=a.requests.get(u,timeout=45);q.raise_for_status()
            assert len(q.content)<10000000
            f.write_bytes(q.content)
        h=hashlib.sha256(f.read_bytes()).hexdigest()
        print(i,len(kml(i)),h==previous[u.split('/')[-1]])
        s.append(dict(phase=i,url=u,sha256=h,match=h==previous[u.split('/')[-1]],inner_hash=hashlib.sha256(kml(i)).hexdigest()))
        if i==40:
            print([t.text for t in load(i).iter('href') if t.text and 'kml' in t.text.lower()][:8])
    a.pd.DataFrame(s).to_csv(HERE/'kml.csv',index=False)
if __name__=='__main__':refresh()
