"""Predeclared tests on regions, locations and known contacts. Fractions, not detection rates."""
from visibility import *
def groups():
    z=grid()
    for label,lt in [('box',z['box']),('control',~z['box'])]:
        yield label,lt
        for v,m in [('flat',z['slope_native']<2),('steep',z['slope_native']>=10),('high',z['plotted']>=.9),
                     ('low',z['patch_dark']),('single',z['multi']<=20),('stereo',z['multi']>=380)]:
            yield label+'_'+v,lt&m
    lab,n=label_components(z['patch_dark'])
    for j,k in enumerate(np.argsort(np.bincount(lab.ravel()))[-2:-7:-1],1):yield 'patch'+str(j),lab==k
    for tag,x,y in selected():
        if tag.startswith(('L','S')):continue
        dx,dy=data.scales(y)
        i=((z['x']-x)*dx)**2
        j=((z['y']-y)*dy)**2
        yield tag,i[None,:]+j[:,None]<=1000**2
def label_components(mask):
    return label(mask,generate_binary_structure(2,1))
def measures(locs,z,rays):
    i,j=locs
    w=z['area'][i,j]*.0025
    dd=z['dark'][i,j]*w
    vv=z['valid'][i,j]*w
    single=(z['dark'][i,j]-z['multi_dark'][i,j])*w
    for k,r in enumerate(LENGTH):
        row=rays[k][:,i,j]
        # Retain a common subset across all 20 directions.
        ok=np.isfinite(row).all(0)
        for h in (50,100,150):
            hit=row>h
            n=hit[:16].sum(0)
            out=dict(distance=r,height=h,km=vv.sum(),km_ok=vv[ok].sum(),low=dd.sum(),low_ok=dd[ok].sum(),single=single[ok].sum())
            for tag,m in [('fraction',n/16),('any',n>0),('many',n>=8),('all',n==16),
                ('opposed',np.sum(hit[:8]&hit[8:16],axis=0)/8),
                ('any53',hit[16]|hit[17]),('both53',hit[16]&hit[17]),
                ('any30',hit[18]|hit[19]),('both30',hit[18]&hit[19]),
                ('both_axes',hit[16]&hit[17]&hit[18]&hit[19])]:
                v=ok*m
                out[tag]=ratio(np.sum(v*vv),out['km_ok'])
                out[tag+'_lo']=ratio(np.sum(v*dd),out['low_ok'])
                out[tag+'_single']=ratio(np.sum(v*single),out['single'])
            yield out
def summarize():
    z=grid()
    q=[(k,np.where(mask&(z['valid']>0))) for k,mask in groups() if mask.any()]
    rows=[]
    for smooth,step in [(1,25),(3,25),(1,50)]:
        rays=load(smooth,step)
        for tag,ab in q:
            if (step>25 or smooth>1) and tag.startswith('control'):continue
            rows.extend(dict(tag=tag,smooth=smooth,step=step,**r) for r in measures(ab,z,rays))
        print('done',smooth,step,flush=True)
    b=pd.DataFrame(rows)
    b.to_csv(HERE51/'visibility.csv',index=False,float_format='%.9f')
    a=b.query('smooth==1 and step==25 and distance==1000 and height==100')
    print(a[a.tag.str.startswith(('D','T','patch'))|a.tag.isin(['box','box_high','box_steep','control_steep','C5'])][['tag','km_ok','low_ok','fraction','fraction_lo','any_lo','many_lo','any53_lo','both53_lo','both30_lo']].round(4).to_string(index=False))
if __name__=='__main__':summarize()
