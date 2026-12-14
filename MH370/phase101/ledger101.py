"""Exhaustive accounting of the nonzero constant-code square centres on the native GA mosaic."""
from pathlib import Path
import sys
P101=Path(__file__).resolve().parent
sys.path[:0]=[str(P101.parent/p) for p in ['phase81','phase98']]
from blue81 import *
from swath98 import centre
def direct(stack,key,x,y):
    f=stack.enter_context(rio.open(ga.tif(key)))
    t=f.transform
    i=np.floor((x-t.c)/t.a).astype(int);j=np.floor((y-t.f)/t.e).astype(int)
    ok=np.where((i>=0)&(i<f.width)&(j>=0)&(j<f.height))[0]
    value=np.zeros(len(x),int);flat=np.zeros(len(x),bool)
    group=(i[ok]//512)+(100000*(j[ok]//512))
    for g in np.unique(group):
        k=ok[group==g];l=(g%100000)*512-4;b=(g//100000)*512-4
        pic=ga.readij(f,l+np.arange(520),b+np.arange(520))
        fi=core.calc(pic)[1]
        value[k]=pic[j[k]-b,i[k]-l]
        flat[k]=fi[j[k]-b,i[k]-l]
    keep=(value>=1)&(value<=255)
    assert np.all(flat<=keep)
    return keep,flat
def registry():
    p=core.read('Go')
    m=p[:,3]>=9
    z=p[m];alt=np.load(core.C80/'alt_Go.npz')['alt'][m]
    _,x,y,a=core.geometry('Go',z)
    s,c=sc(x,y)
    w=c-centre(s)
    keep=alt==0
    _,_,_,label9=core.runs(z[keep])
    ids=np.full(len(z),-1,int);ids[keep]=label9
    table=pd.read_csv(ROOT/'phase80'/'plates.csv.gz').query('sensor=="Go" and series=="single"')
    sites=pd.read_csv(ROOT/'phase82'/'index.csv')
    main=np.isin(ids,table.loc[table.id.isin(sites.id),'code'])
    assert main.sum()==119486 and (z[main,2]==243).all()
    q=pd.read_csv(ROOT/'phase85'/'lookup.csv')
    dist=abs(s[:,None]-q.s.values)
    block=np.where((dist.min(1)<=2.5)&(abs(w)<=1.1),dist.argmin(1)+1,0)
    assert np.all(block[main]>0)
    directmask=np.zeros(len(z),int);texture=np.zeros(len(z),int)
    with ga.ExitStack() as stack:
        for key in ['AUV','DHJ','Tow']:
            seen,flat=direct(stack,key,x,y)
            directmask|=seen*core.ga.flag(key)
            texture|=(seen&~flat)*core.ga.flag(key)
    assert np.array_equal(directmask,alt)
    mode=np.select([main,texture>0,~keep,block>0,abs(w+3.2)<=1.1],
        ['main','other_variable','other_constant','six_extra','parallel'],default='outside')
    d=pd.DataFrame(dict(code=z[:,2],n=1,area=a,strict=a*(z[:,3]>=21),mode=mode,
                block=block,other=alt,texture=texture,s=s,c=c,w=w,label=ids))
    q=d.groupby(['code','mode','block','other','texture']).agg(n=('n','size'),km2=('area','sum'),strict=('strict','sum'),
                s1=('s','min'),s2=('s','max'),d1=('w','min'),d2=('w','max')).reset_index()
    q.to_csv(P101/'ledger.csv',index=False,float_format='%.10g')
    print(q[q.code==243].groupby('mode')[['n','km2','strict']].sum().round(6))
    print(q.groupby(['code']).agg(n=('n','sum'),area=('km2','sum')).nlargest(10,'area'))
    print(q.query('code==243 and mode=="outside"').round(4).to_string(index=False))
    f=d[keep].groupby('label').agg(s=('s','mean'),c=('c','mean'),offset=('w','mean'),s_min=('s','min'),s_max=('s','max'),
          tag=('mode',lambda h:h.value_counts().index[0]),block=('block','max'),size=('n','sum')).reset_index()
    u=table.merge(f,left_on='code',right_on='label',validate='1:1')
    assert np.all(u['count']==u['size'])
    u['colour']=sample(frames()['purple'],*uv(u.cx.values,u.cy.values))
    u[['id','value','count','km2','km2_21','x','y','rad','s','c','offset','s_min','s_max','tag','block','colour']].to_csv(
          P101/'sites.csv',index=False,float_format='%.10g')
    print(u.query('value==243 and tag!="main"').groupby(['tag','block']).agg(area=('km2','sum'),rad=('rad','max'),s=('s','mean')).round(5))
    print(q.query('code==243 and mode=="other_variable"').round(4).to_string(index=False))
if __name__=='__main__':registry()
