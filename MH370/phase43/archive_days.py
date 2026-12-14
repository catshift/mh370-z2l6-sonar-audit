"""Request selected days of large published archives by HTTP Range. Only metadata goes to version control."""
from subset import *
def selected(series,seq):
    entry=inventory()[files(series)[0]]
    url=entry['links']['self']
    assert url=='https://zenodo.org/api/records/14982712/files/'+entry['key']+'/content'
    def byte_range(start,size):
        end=start+size-1
        for rep in range(4):
            try:
                with requests.get(url,headers={'Range':f'bytes={start}-{end}'},stream=True,timeout=(20,90)) as r:
                    if r.status_code in (429,403):raise PermissionError(r.status_code)
                    assert r.status_code==206 and r.headers['Content-Range']==f"bytes {start}-{end}/{entry['size']}"
                    out=r.content
                    assert len(out)==size
                    return out
            except PermissionError:raise
            except Exception:
                if rep>=3:raise
                time.sleep(5+rep*5)
    footer=C/('tail_'+series)
    if not footer.exists():footer.write_bytes(byte_range(entry['size']-65536,65536))
    with zipfile.ZipFile(io.BytesIO(footer.read_bytes())) as z:
        idx=z.infolist()
        print(series,len(idx),idx[0].filename,flush=True)
        base=entry['size']-65536
        assert min(t.header_offset for t in idx)==-base
    rows=[]
    for day in seq:
        v,=[x for x in idx if x.filename.endswith(str(day.date())+'.csv')]
        start=base+v.header_offset
        assert v.compress_type==8 and v.flag_bits==0
        dst=C/(v.filename+'.deflate')
        if not dst.exists():
            data=byte_range(start,30+len(v.filename)+v.compress_size)
            n,l=struct.unpack('<HH',data[26:30])
            assert data[:4]==b'PK\x03\x04' and data[30:30+n].decode()==v.filename and l==0
            payload=data[30+n:]
            assert len(payload)==v.compress_size
            check(v,payload)
            dst.write_bytes(payload)
        raw=check(v,dst.read_bytes())
        print(day.date(),len(raw),flush=True)
        rows.append(dict(date=day,archive=entry['key'],member=v.filename,offset=start,size=v.compress_size,crc32=f'{v.CRC:08x}',sha256=hashlib.sha256(raw).hexdigest()))
    pd.DataFrame(rows).to_csv(HERE/('members_'+series+'_extra.csv'),index=False)
if __name__=='__main__':
    for k in sys.argv[1:]:
        if k=='m2014':selected(k,pd.date_range('2014-03-01','2014-03-14'))
        if k=='2020':selected(k,pd.date_range('2020-03-06','2020-03-08'))
