"""Identify cited quantitative plots, keep external graphics in the local cache."""
from abyssal import *
def records():
    for t in read('case').select('img[src]'):
        link=urljoin(URL,t['src'])
        if not link.startswith('https://millardr.github.io/assets/abyssal/'):continue
        key=link.split('/')[-1].split('.')[0]
        if any(c in key for c in ['-zones','-contacts','-massif','-stepwise','-coverage','-terrain-pod','-escarpment','-app-vs-pipeline','-families','-fuel','-nonsteady','-probe-']):yield key,link
if __name__=='__main__':a.harvest(dict(records()),'figures',sys.argv[1:])
