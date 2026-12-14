"""Pin the KML linked by the public MH370-CAPTION file at the archived peer analysis date."""
from caption import *
hash_target=next(v['sha256'] for v in listed() if v['path'].endswith('/tracking_MH370-CAPTION.net.kml'))
refs=['a5636e748d69d8b9879ba4d8eb6f2a2cd82b8c77','132b9ca2a61c2b121b15c7c17ab8b050e31b675d','70ffd2a56d6530d018a35eefe07b0f4d7392ddc1','ffe0542f5fde5facb45ab889c743929883214c83','93809905ab82199eb5630ab3477df71f19a0715e','dd83657be8291324703785109dad339bb9efd45c']
refs.extend(["a6ac82d1c5905ff4ba5f57c76fffdc03a6a30783","e30cacf486ca4a52d5c574b0607c60222631dcf7","eba0d79cff669181c07e1df3d7aa050969a0b0c3","57f2059b2a85402246f31acbdb4995ad7962ed25","ddcdb15052c1004c71a429559ee21d5e01ab05de"])
def run():
    assert any(i.text=='https://trise5631.github.io/tracking_MH370-CAPTION.net.kml' for i in load(40).iter('href'))
    found=False; log=[]
    for idx,ref in enumerate(refs):
        url='https://raw.githubusercontent.com/trise5631/trise5631.github.io/'+ref+'/tracking_MH370-CAPTION.net.kml'
        path=CACHE/('at_'+ref)
        if not path.exists():
            r=a.requests.get(url,timeout=30);r.raise_for_status()
            assert len(r.content)<2_000_000
            path.write_bytes(r.content)
        b=path.read_bytes()
        h=hashlib.sha256(b).hexdigest()
        last=re.findall(r'2026-12-\d+ \d+:\d+',b.decode('utf8'))[-1]
        print(ref[:9],h==hash_target,len(b),last)
        if idx==0:(CACHE/'ship5').write_bytes(b)
        log.append(dict(commit=ref,timestamp=last,bytes=len(b),sha256=h,match=h==hash_target))
        if h==hash_target:
            (CACHE/'ship4').write_bytes(b)
            found=True
            break
    a.pd.DataFrame(log).to_csv(HERE/'live.csv',index=False)
    assert found
if __name__=='__main__':run()
