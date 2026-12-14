"""Only read public PDF documents. Save a content hash, never republish the underlying pages."""
from pathlib import Path
import sys,hashlib,requests,pymupdf as fitz,pandas as pd
P=Path(__file__).resolve().parent;R=P.parent
C=P/'.cache';C.mkdir(exist_ok=True)
links={'gp':'https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf'}
def get(k):
    p=C/(k+'.pdf')
    if not p.exists():
        r=requests.get(links[k],timeout=(10,120));r.raise_for_status()
        assert r.content[:5]==b'%PDF-' and len(r.content)<400_000_000
        p.write_bytes(r.content)
    z=p.read_bytes()
    with fitz.open(p) as doc:
        return dict(key=k,url=links[k],sha256=hashlib.sha256(z).hexdigest(),pages=len(doc),size=len(z))
if __name__=='__main__':
    z=pd.DataFrame([get(k) for k in links]);print(z.to_string(index=False))
    z.to_csv(P/'sources.csv',index=False)
