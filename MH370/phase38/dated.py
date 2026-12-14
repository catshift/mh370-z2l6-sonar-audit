"""Archived public Earth-resources satellite elements close to March 2014."""
from orbits import *
def records():
    for rec in a.js('way0')[1:]:
        if not '201312'<=rec[1][:6]<='201406':continue
        assert rec[2].split('://')[-1].split('/')[0].split(':')[0] in ('celestrak.com','www.celestrak.com')
        yield 'tle'+rec[1][:8],'https://web.archive.org/web/'+rec[1]+'id_/'+rec[2]
if __name__=='__main__':a.harvest(dict(records()),'dated',sys.argv[1:])
