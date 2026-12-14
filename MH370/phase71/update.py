"""Incremental positions, no claim about vehicle swaths."""
from pathlib import Path
import sys,hashlib,requests,xml.etree.ElementTree as ET
P71=Path(__file__).resolve().parent
C=P71/'.cache';C.mkdir(exist_ok=True)
sys.path.insert(0,str(P71.parent/'phase34'))
import tracks as tr
import numpy as np,pandas as pd
REF='d65b819e3e46421684cdf0a01d624551bb74deb0'
def snapshot(ref):
    assert len(ref)==40 and all(k in '0123456789abcdef' for k in ref)
    url='https://raw.githubusercontent.com/trise5631/trise5631.github.io/'+ref+'/tracking_MH370-CAPTION.net.kml'
    f=C/ref
    if not f.exists():
        r=requests.get(url,timeout=35);r.raise_for_status()
        assert len(r.content)<3_000_000
        f.write_bytes(r.content)
    blob=f.read_bytes()
    assert b'<!DOCTYPE' not in blob.upper() and b'<!ENTITY' not in blob.upper()
    xml=ET.fromstring(blob)
    for node in xml.iter():node.tag=node.tag.split('}')[-1]
    return xml,dict(ref=ref,url=url,sha256=hashlib.sha256(blob).hexdigest(),nbytes=len(blob))
def main(ref=REF):
    root,meta=snapshot(ref)
    old=tr.m.load
    tr.m.load=lambda j:root if j==6 else old(j)
    d=tr.raw(6)
    base=tr.raw(4)
    baseline=tr.raw(5)
    assert d.iloc[:len(base)].equals(base) and d.iloc[:len(baseline)].equals(baseline)
    meta.update(n=len(d),first=str(d.utc.iloc[0]),last=str(d.utc.iloc[-1]),added=len(d)-len(base),since19=len(d)-len(baseline))
    print(meta,flush=True)
    tag=ref[:9]
    pd.DataFrame([meta]).to_csv(P71/f'info_{tag}.csv',index=False)
    print(d.tail(4).to_string(index=False),flush=True)
    regions=dict(np.load(P71.parent/'phase65'/'.cache'/'grid.npz'))
    out=[];memo={}
    for mode in ['published','adjacent','circles','all_speeds','slow4']:
        for radius in tr.RADS:
            historical=np.logical_or.reduce([tr.burn(j,mode,radius) for j in [1,2,3]])
            first=historical|tr.burn(4,mode,radius);latest=historical|tr.burn(6,mode,radius)
            increment=latest&~first
            mask=latest[regions['j'],regions['i']]
            if mode=='published' and radius==5.5:
                assert np.array_equal(first[regions['j'],regions['i']],regions['ships'])
            memo[f'{mode}_{radius}']=mask
            out.append(dict(mode=mode,radius=radius,old=tr.m.sumkm(first),new=tr.m.sumkm(latest),
              added=tr.m.sumkm(increment),lost=tr.m.sumkm(first&~latest),
              plan=tr.m.sumkm(increment&tr.common()['plan']),
              inside40=regions['a'][increment[regions['j'],regions['i']]].sum()))
    t=pd.DataFrame(out)
    np.savez_compressed(C/f'ship_{tag}.npz',**memo)
    print(t.query('radius==5.5').round(2).to_string(index=False))
    t.to_csv(P71/f'comparison_{tag}.csv',index=False,float_format='%.7f')
if __name__=='__main__':main(*(sys.argv[1:] or [REF]))
