"""World Bank Light Every Night, DMSP smooth, time and footprint audit."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase18'))
import archive as ar
import pandas as pd
ar.CACHE=HERE/'.cache'
def index():
    x=ar.ls(ar.WB,'F','index',True)
    print([s for s in x if '2014' in s],x[:3])
    for k in x:
        if '2014' not in k:continue
        v=ar.ls(ar.WB,k+k[:3]+'20140307','list'+k[:3])
        print(k,len(v),v[:3])
if __name__=='__main__':index()
