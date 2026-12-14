"""Preserve virtual endpoint of a pre-discovery track. Compare FL and speed schedule on identical inputs."""
from link91 import *
def fitcase(i,fl,slow=0.,step=20.,balanced=False):
    k=(int(i),float(fl),float(slow))
    p=adjust(k,True,balanced)
    q=eval91(k,'joint' if balanced else 'ray',p,step)
    h=row(k)[3]
    lo,hi=np.asarray(h.limits()[1]).T
    q['boundary']=bool(np.any((p-lo<.00002)|(hi-p<.00002)))
    q['fl']=fl;q['slow']=slow
    return q
def run():
    rows=[]
    for i,slow in [(7161,0.),(8689,0.),(8689,.035),(4284,0.)]:
        for fl in range(280,351,5):
            b=fitcase(i,fl,slow)
            rows.append(b)
        z=pd.concat(rows,ignore_index=True)
        z.to_csv(P91/'altitudes.csv',index=False,float_format='%.12g')
        print(z[['tid','fl','slow','over','miss','combined','revised_gap','boundary']].tail(15).round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
