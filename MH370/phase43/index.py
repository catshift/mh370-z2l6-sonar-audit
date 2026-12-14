"""Probe whether adjacent-year archives allow fetching only the needed days."""
from effort import *
import re,xml.etree.ElementTree as ET
def test(yr):
    f=inventory()[files(str(yr))[0]]
    n=f['size']
    start=n-65536
    url=f['links']['self']
    assert url.startswith('https://zenodo.org/api/records/14982712/files/fleet-daily-')
    with requests.get(url,headers={'Range':f'bytes={start}-{n-1}'},stream=True,timeout=80) as r:
        print(yr,r.status_code,r.headers.get('Content-Range'),r.headers.get('Accept-Ranges'))
        if r.status_code!=206:return
        assert r.headers.get('Content-Range')==f'bytes {start}-{n-1}/{n}'
        data=r.content
        assert len(data)==65536 and data[-22:-18]==b'PK\x05\x06'
        (C/f'footer{yr}').write_bytes(data)
        import io
        with zipfile.ZipFile(io.BytesIO(data)) as z:print(len(z.namelist()),z.namelist()[0])
if __name__=='__main__':
    for key in sys.argv[1:]:test(key)
