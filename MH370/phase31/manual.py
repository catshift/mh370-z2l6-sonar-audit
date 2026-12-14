"""Check the publicly posted secondary source. The manual page remains in the ignored cache."""
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'phase18'))
import archive
import pymupdf as fitz
from hashlib import sha256
import json
URL='https://www.mh370-caption.net/wp-content/uploads/Blelly-Analysis-of-Flight-MH370.pdf'
FILE=archive.CACHE/'Blelly-analysis.pdf'
def inspect():
    if 'fetch' in sys.argv:archive.fetch(URL,FILE.name,50_000_000)
    with fitz.open(FILE) as pdf:
        print(len(pdf),pdf.metadata.get('title'))
        for i,p in enumerate(pdf):
            txt=p.get_text()
            if i in [8,9]:print(i+1,len(txt))
            if i in [8,9]:
                p.get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(archive.CACHE/f'ops{i+1}.png')
        (D/'source.json').write_text(json.dumps(dict(url=URL,sha256=sha256(FILE.read_bytes()).hexdigest(),size=FILE.stat().st_size),indent=2)+'\n')
if __name__=='__main__':inspect()
