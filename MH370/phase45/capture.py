"""Retrieve the nearest available historic communications-element lists."""
from orb import *
def available():
    for i in range(2):
        for rec in a.js(f'cat{i}')[1:]:
            assert rec[2].split('://')[-1].split('/')[0].split(':')[0] in ('celestrak.com','www.celestrak.com')
            yield 'tle%d_%s'%(i,rec[1][:8]),'https://web.archive.org/web/'+rec[1]+'id_/'+rec[2]
if __name__=='__main__':
    a.harvest(dict(available()),'captures',sys.argv[1:])
    for k,u in available():
        print(k,[l.strip() for l in a.read(k).splitlines() if 'VESSEL' in l or 'FM42' in l or 'FM43' in l or 'AIS' in l])
