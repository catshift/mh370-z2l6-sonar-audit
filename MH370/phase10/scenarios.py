"""Join the kinematic examples to the 2014-2017 display mask, not a detectability test."""
from regions import *
def visible(m,x,y):
    rx=np.rint((x-m.x[0])/st.step).astype('i8')
    ry=np.rint((m.y[0]-y)/st.step).astype('i8')
    ok=(rx>=0)&(rx<st.width)&(ry>=0)&(ry<st.height)
    z=ry[ok]*st.width+rx[ok]
    seen=np.zeros(len(x),bool)
    seen[ok]=(m.antiderivative(z+1)==m.antiderivative(z))
    return seen
def surroundings(a):
    import geodata as gd
    from types import SimpleNamespace
    m=st.Measure(0)
    out=[]
    for row in a[a.bothBlank].itertuples():
        info=dict(row=row.row,site=row.site,case=row.case,alt=row.alt,r=row.r)
        for r in [25,50,100,200,500,2000]:
            region=circle(row.lon,-row.south,r/1852.)
            t,v=m.calc(region)
            info['share'+str(r)]=t/v if v>0 else np.nan
        if info['share500']>0.:
            with gd.ExitStack() as stack:
                p=SimpleNamespace(x=row.lon,y=-row.south,rad_m=150)
                info.update(gd.local_masks(gd.opens(stack),p))
        out.append(info)
    pd.DataFrame(out).to_csv(ROOT/'kinematic_local.csv',index=False,float_format='%.8f')
def main():
    a=pd.read_csv(ROOT.parent/'phase8/continuations.csv.gz')
    a['row']=a.index
    xx,yy=a.lon.values,-a.south.values
    a['s'],a['r']=arc.offset(xx,yy)
    p=sh.points(*base.xy(xx,yy))
    for j in range(3):a['seen'+str(j)]=visible(st.Measure(j),xx,yy)
    a['seenAll']=a.seen0&a.seen1&a.seen2
    a['seenAny']=a.seen0|a.seen1|a.seen2
    a['traced']=sh.contains(cov('OI18'),p)
    a['edge']=sh.distance(p,cov('OI18').boundary)
    a['bothBlank']=~(a.seenAny|a.traced)
    a['off2']=a.bothBlank&(a.edge>=2.)
    a['plus25']=abs(a.r)>25
    a['plus15']=abs(a.r)>15
    a['plus10']=abs(a.r)>10
    a.to_csv(ROOT/'kinematic.csv.gz',index=False,float_format='%.8f',compression=dict(method='gzip',mtime=0))
    b=a.groupby(['site','case','alt']).agg(n=('s','size'),max_nm=('from_centre','max'),low=('r','min'),high=('r','max'),
            gt10=('plus10','sum'),gt15=('plus15','sum'),gt25=('plus25','sum'),seen=('seen0','sum'),
            all3=('seenAll','sum'),any3=('seenAny','sum'),blank_both=('bothBlank','sum'),off2=('off2','sum')).reset_index()
    b.to_csv(ROOT/'kinematic.csv',index=False,float_format='%.7f')
    surroundings(a)
    print(b.query('alt==6.096').round(2).to_string(index=False))
    print(b.groupby(['site','case'])[['n','gt15','seen','blank_both','off2']].sum())
if __name__=='__main__':main()
