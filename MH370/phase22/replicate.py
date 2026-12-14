"""Apply the frozen detector to additional nights using phase 21's shared cutout cache."""
from expand import *
from scipy.spatial import cKDTree
import footprint as fp
import passes as pa
import spots
def extra():
    pa.describe(OUT)
    spots.detect(OUT)
    a=fp.evaluate(OUT)
    fp.summarize(a,OUT)
def compare():
    folders=[HERE,OUT]
    m=[];spots_all=[]
    for j,path in enumerate(folders):
        z=pd.read_csv(path/'nights.csv')
        a=pd.read_csv(path/'observed.csv.gz')
        c=pd.read_csv(path/'spots.csv.gz')
        assert set(c.delta)<=set(z.delta)
        z['sample_set']='extension' if j else 'initial'
        z['date']=z.id.str.slice(5,13)
        z['era']=np.where(z.date<'20180101','2012-17','2018-20')
        z['angle']=np.where(z.delta%16==0,'repeat','adjacent')
        m.append(a.merge(z[['delta','sample_set','date','era','angle']],on='delta'))
        spots_all.append(c.merge(z[['delta','sample_set','date','era','angle']],on='delta'))
    a=pd.concat(m,ignore_index=True)
    q=pd.concat(spots_all,ignore_index=True)
    assert not set(m[0].delta)&set(m[1].delta)
    # Mixed sensitivity: dark & clean coverage as denominator, clear peak as numerator.
    dark=a[a.quality=='dark'].copy()
    nums=['strong','contrast','match_pair']
    pure=a[a.quality=='pure'].set_index(['delta','zone','radius'])
    for k in nums:
        dark[k]=pure[k].reindex(pd.MultiIndex.from_frame(dark[['delta','zone','radius']])).fillna(0).to_numpy()
    dark['quality']='peak_clear'
    a=pd.concat([a,dark],ignore_index=True)
    a=a[(a.delta!=0)&(a.quality!='valid')]
    rows=[]
    for name,b in [('initial',a[a.sample_set=='initial']),('extension',a[a.sample_set=='extension']),
        ('extension12',a[(a.era=='2012-17')&(a.sample_set=='extension')]),
        ('extension18',a[(a.era=='2018-20')&(a.sample_set=='extension')]),
        ('pooled_repeat',a[a.angle=='repeat']),('pooled_all',a)]:
        for threshold in [.5,.8,.95]:
            use=b[b.coverage>=threshold]
            for key,g in use.groupby(['zone','radius','quality']):
                assert g.delta.is_unique
                row=dict(group=name,zone=key[0],km=key[1],quality=key[2],min_cover=threshold,
                      n=len(g),area=g.area.iloc[0],exposure=g.covered.sum(),coverage=g.coverage.mean(),
                      raw=(g.hits>0).sum() if key[2]!='peak_clear' else np.nan)
                for lbl in nums:
                    row[lbl]=(g[lbl]>0).sum()
                    row[lbl+'_total']=int(g[lbl].sum())
                rows.append(row)
    x=pd.DataFrame(rows)
    pa.write(x,OUT/'validation.csv')
    print(x.query("zone=='last_any_6' and min_cover==.8 and km==1")
          [['group','quality','n','area','raw','strong','contrast','match_pair']].round(2).to_string(index=False))
    print(x.query("group=='extension' and min_cover==.8 and quality=='dark' and (zone=='disk' or zone in ['last_any_6','last_any_10'])")
          [['zone','km','n','strong','contrast','match_pair','raw']].to_string(index=False))
    # Individual counterexamples, all dark, no coverage cut. Compare peak centroid and local pair approximation.
    r=q.query('delta==0 and km<1').iloc[0]
    lights=q[q.raw&q.clean&(q.excess>=r.excess)&(q.snr>=r.snr)].copy()
    weights=lights.ratio.clip(0,1)/(1+lights.ratio.clip(0,1))
    for h,cap in [('last',6),('last',10),('all',6),('all',10)]:
        b=pd.read_csv(OUT.parent/'phase19'/f'overpass_{h}.csv.gz')
        u=b[b.score<=cap]
        p=u[['px','py']].to_numpy()
        tree=cKDTree(fp.s.xyz(*p.T))
        for tag,w in [('peak',0.),('pair',weights)]:
            x=lights.x+(lights.x2-lights.x)*w
            y=lights.y+(lights.y2-lights.y)*w
            dist,k=tree.query(fp.s.xyz(x,y),k=min(4,len(p)))
            ds=fp.s.geod(x.to_numpy()[:,None],y.to_numpy()[:,None],p[k,0],p[k,1])
            nm=f'{h}{cap}_{tag}'
            lights[nm]=ds.min(axis=1)
            if h=='last' and cap==6 and tag=='peak':
                pick=u.iloc[k[np.arange(len(k)),ds.argmin(axis=1)]]
                lights['case']=pick.case.to_numpy()
                lights['southern_arc']=pick.south.to_numpy()
                lights['score']=pick.score.to_numpy()
    pa.write(lights,OUT/'bright.csv.gz','%.10g')
    print(lights.nsmallest(9,'last6_peak')[['date','x','y','good','peak','snr','last6_peak','last6_pair','case','score']].round(4).to_string(index=False))
if __name__=='__main__':
    if 'compare' not in sys.argv:extra()
    compare()
