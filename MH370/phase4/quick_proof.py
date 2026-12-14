"""No non-standard packages. Supply a folder containing the 7 ENGLISH-NAMED original CSVs
(three trajectories, three score tables and Isotope_day_interpolate.csv) in Herbert V4.
The large CSVs are sorted by particle ID, with two records per day. Only a small subset is read.
"""
from pathlib import Path
from math import sqrt,inf,isfinite,ceil
import csv,sys
def read_track(path,uid,ndays):
    with path.open('rb') as f:
        end=f.seek(0,2)
        f.seek(0);f.readline()
        lo,hi=f.tell(),end
        def id_in(b):return int(b.split(b',',1)[0].strip(b'"'))
        while hi-lo>4000:
            f.seek((lo+hi)//2);f.readline()
            start=f.tell();line=f.readline()
            if not line or id_in(line)>=uid:hi=start
            else:lo=f.tell()
        f.seek(lo)
        samples=[]
        for line in f:
            i=id_in(line)
            if i<uid:continue
            if i>uid:break
            q=next(csv.reader([line.decode()]))
            seconds=int(float(q[4]))
            if seconds%86400:continue
            if samples:assert seconds==t+86400
            t=seconds
            samples.append(float(q[3]) if q[3] not in ('','NA','NaN') else float('nan'))
            if len(samples)==ndays:break
        assert len(samples)==ndays
        return samples
def cost(x,y,radius=3):
    while x and not isfinite(x[-1]):x=x[:-1]
    if not all(map(isfinite,x)):return inf
    n,m=len(x),len(y)
    w=[[inf]*(m+1) for _ in range(n+1)]
    w[0][0]=0.
    for i in range(1,n+1):
        for j in range(1,m+1):
            if min(n-m,0)-radius<=i-j<=max(n-m,0)+radius:
                w[i][j]=(x[i-1]-y[j-1])**2+min(w[i-1][j],w[i][j-1],w[i-1][j-1])
    return sqrt(w[n][m])
def check(folder):
    with (folder/'Isotope_day_interpolate.csv').open(encoding='utf-8-sig') as f:
        ref=[float(row['temp']) for row in csv.DictReader(f)]
    assert len(ref)==155
    for tag,table,length,ids in [('Apr5','Jan17',116,[1,2,234,15186,37771,43452,49071,50000]),
                    ('Jan17','Apr5',194,[1,2,6300,9797,16524,32564,36103,42639,50000]),
                    ('Feb25','Feb25',155,[1,2410,2632,3003,3306,7228,50000])]:
        with (folder/f'DTWscore_from{table}.csv').open(encoding='utf-8-sig') as f:
            it=csv.reader(f);next(it)
            scores={int(i):float(s) for i,s in it}
        file=folder/f'All_Drifters_Simulated_Trajectories_from{tag}.csv'
        for uid in ids:
            x=read_track(file,uid,ceil(length/3))
            result=cost(x,ref[:52])
            match=scores[uid]==result or abs(scores[uid]-result)<5.01e-9
            print(tag,table,uid,round(result,9),scores[uid],match)
            if tag!='Feb25':assert match
if __name__=='__main__':check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'.cache')
