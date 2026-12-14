"""Test nominal pressure levels and an interpolation root. The ray is conditional and the fuel is a proxy."""
from altitude91 import *
from scipy.optimize import brentq
def run():
    z=[]
    for i,slow in [(7161,0.),(8689,0.),(8689,.035)]:
        for fl in [300,302,303,304,305,310]:
            b=fitcase(i,fl,slow,step=5.,balanced=True)
            b['interpolated']=False
            z.append(b)
        def f(fl):
            y=fitcase(i,fl,slow,step=5.)
            return y.over.iloc[0]
        root=brentq(f,299.,311.,xtol=.0005)
        w=fitcase(i,root,slow,step=5.)
        w['interpolated']=True
        print('continuous',i,slow,root,w.over.iloc[0],w.combined.iloc[0],flush=True)
        z.append(w)
    d=pd.concat(z,ignore_index=True)
    d['ref']=d.index
    d.to_csv(P91/'fine.csv',index=False,float_format='%.14g')
    print(d[['ref','tid','slow','fl','revised_score','over','miss','revised_gap','leg','bend','boundary']].round(4).to_string(index=False))
if __name__=='__main__':run()
