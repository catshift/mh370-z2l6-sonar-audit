"""Reconcile shell growth, date assignment and isotope-to-SST conversion as separate steps."""
import numpy as np, pandas as pd, zipfile
from xml.etree import ElementTree as ET
from herbert import CACHE,HOME
def tables():
    with zipfile.ZipFile(CACHE/'Lepas supplemental Commons.docx') as z:
        x=ET.fromstring(z.read('word/document.xml'))
    def rows(tb):
        return [[''.join(c.itertext()).strip() for c in row.findall('./{*}tc')] for row in tb.findall('./{*}tr')]
    a=x.findall('.//{*}body/{*}tbl')
    lab=np.array([r[1:5] for r in rows(a[0]) if r[0].isdigit()],float)
    g1=np.array([r[2:4] for r in rows(a[-1]) if 'A2' in r[1]],float)
    assert len(lab)==45 and len(g1)==77
    assert np.allclose(g1[[0,-1]],[[.5,-1.60],[18.18,-.89]])
    return lab,g1
# Blamart and Bassinot (2016), Malaysian report appendix 2.6B tables 6, 7 and 9.
# Direct transcription in micrometres, and -100 times the delta-18-O value in permil.
def profiles():
    g3x=[0,350,600,950,1200,1450,1800,2300,2600,2800,3000,3300,3550,3800,4050,4300,4750,5000,5250,5500,6000,6250,6500,6750,7000,
         7050,7230,7460,7690,7920,8150,8380,8610,8840,9070,9300,9500,9700,9900,10000,10100,10300,10300,10600,10900,11200,11500,11750,12250,12750,13000,13500,13750,14000,14250]
    g3d=[147,142,150,145,140,125,116,102,96,93,93,88,94,91,89,99,98,102,104,111,103,101,92,87,86,87,92,91,88,83,80,89,81,80,84,90,105,95,87,80,78,102,98,98,94,96,93,95,111,103,92,121,129,106,102]
    g4x=[300,870,1700,2425,3120,4225,5120,5970,7380,8375,9840,10780,11350,12130,12980,13190,13530,13620,14040]
    g4d=[113,119,124,96,140,131,123,133,143,117,119,116,116,127,111,96,100,113,107]
    g2x=[250,750,1250,1750,2000,2250,2500,2750,3250,3500,3750]
    g2d=[181,158,154,144,160,178,159,152,175,154,152]
    yield 'G1',*tables()[1].T
    for tag,x,d in [('G2',g2x,g2d),('G3',g3x,g3d),('G4',g4x,g4d)]:
        yield tag,np.array(x)/1000.,np.array(d)/-100.
def eq2(delta,water=.4):return 19.-4.63*(delta-(water-.27))
def s10(length):return np.exp((length+5.333)/6.7041)
def age(x,kind):
    if kind=='S9':return s10(-.58+1.16*x)
    if kind=='empirical':return s10(1.5625*x)
    if kind=='linear45':return 45*x/18.18
    if kind=='linear154':return 154*x/18.18
    if kind=='fast':return x/.75
    raise ValueError(kind)
def chronology():
    lab,g1=tables()
    x,delta=g1.T
    results=[]
    for i,name in [(2,'b-f'),(3,'b-c')]:
        slope,b=np.polyfit(lab[:,i],lab[:,0],1)
        results.append(dict(axis=name,n=len(lab),min_mm=lab[:,i].min(),max_mm=lab[:,i].max(),
                    slope=slope,intercept=b,r2=np.corrcoef(lab[:,i],lab[:,0])[0,1]**2,
                    extrapolated_mm=slope*x[-1]+b,age=s10(slope*x[-1]+b)))
    pd.DataFrame(results).to_csv(HOME/'regression.csv',index=False,float_format='%.7f')
    a=pd.read_csv(CACHE/'Isotope_day2.csv').dropna()
    daily=pd.read_csv(CACHE/'Isotope_day_interpolate.csv')
    days=a['days2-25'].to_numpy(dtype=int)
    trial=age(x,'empirical').astype(int)
    assert trial[0]==trial[1]==2
    # The first day can be a synthetic origin. Keep all measurements, including both at day 2.
    days_rebuilt=np.r_[0,np.unique(trial)]
    assert np.array_equal(days_rebuilt,days)
    g=pd.DataFrame({'day':trial,'distance':x,'isotope':delta,'eq2_C':eq2(delta)}).groupby('day').mean()
    g['file_C']=a.temp.to_numpy()[1:]
    g['linear_group']=np.polyval(np.polyfit(g.isotope,g.file_C,1),g.isotope)
    print('archive vs isotope',np.polyfit(g.isotope,g.file_C,1),
        'rmse',np.sqrt(np.mean((g.file_C-g.linear_group)**2)),flush=True)
    raw=pd.DataFrame({'day':days,'observed_file_C':a.temp.to_numpy(),'daily_file_C':daily.temp.to_numpy()[days]})
    raw=raw.join(g[['distance','eq2_C','linear_group']],on='day')
    raw.to_csv(HOME/'chronology_check.csv',index=False,float_format='%.6f')
    implied=[(6.7041*np.log(trial+i)-5.333)/x for i in [0,1]]
    change=daily.temp.to_numpy()-np.interp(np.arange(155),days,a.temp.to_numpy())
    print('multiplier interval',np.max(implied[0]),np.min(implied[1]),'max interpolation change',abs(change).max(),np.argmax(abs(change)))
    stats=[]
    for tag,w,ds in profiles():
        temp=eq2(ds)
        stats.append(dict(tag=tag,n=len(w),first_mm=w[0],last_mm=w[-1],
            early_C=temp[w<=2].mean(),late_C=temp[w>=w[-1]-1].mean() if tag!='G2' else np.nan,
            first_C=temp[0],last_C=temp[-1],diff_C=temp[-1]-temp[0] if tag!='G2' else np.nan,
            s9_age=age(w,'S9')[-1] if tag!='G2' else np.nan,
            s9_span=np.ptp(age(w,'S9')) if tag!='G2' else np.nan,
            alt_age=age(w,'empirical')[-1] if tag!='G2' else np.nan,
            alt_span=np.ptp(age(w,'empirical')) if tag!='G2' else np.nan))
    stats=pd.DataFrame(stats)
    print(stats.round(3).to_string(index=False))
    stats.to_csv(HOME/'shells.csv',index=False,float_format='%.5f')
    print('nominal scutum length 25mm',age(25,'S9'))
if __name__=='__main__':chronology()
