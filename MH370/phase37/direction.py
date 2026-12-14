"""Sensitivity of dark-side first moment to masks, brightness, window and center."""
from profiles import *
def base():
    q=pd.read_csv(HERE/'profiles.csv.gz')
    return q
def compare():
    data=[]
    q=base()
    for (inner,outer,aspect),group in q.groupby(['inner','outer','aspect']):
        g=group[group.complete]
        orig=g[g.source=='target'].set_index('figure')
        for label,subset in [('P4_5',(g.scene==4)&(g.rating==5)),('P4_4',(g.scene==4)&(g.rating==4)),
                 ('P4_low',(g.scene==4)&(g.rating<4)),('other_5',(g.scene<4)&(g.rating==5)),
                 ('other_4',(g.scene<4)&(g.rating==4)),('other_low',(g.scene<4)&(g.rating<4)),
                 ('5',g.rating==5),('4',g.rating==4),('low',g.rating<4)]:
            for key,w in g[subset].groupby('source'):
                a=w.set_index('figure')
                b=orig.reindex(a.index)
                ang=np.degrees(np.arctan2(a.dx.mean(),a.dy.mean()))%360
                data.append(dict(inner=inner,outer=outer,aspect=aspect,group=label,kind=key,n=len(w),
                    darker_left=(a.lr>0).sum(),darker_than_target=(a.lr>b.lr).sum(),
                    contrast_20=(abs(a.contrast-b.contrast)<=.2*b.contrast).sum(),
                    contrast_50=(abs(a.contrast-b.contrast)<=.5*b.contrast).sum(),
                    avg_contrast=a.contrast.mean(),left_minus_right=a.lr.mean(),mean_dx=a.dx.mean(),
                    mean_dy=a.dy.mean(),bearing=ang,deficit=a.dark.mean(),
                    **{'abs_'+k:abs(a['diff_'+k]).median() for k in ['shadow','wind_to','stokes_to','apparent_shadow']}))
    z=pd.DataFrame(data)
    z.to_csv(HERE/'directions.csv',index=False,float_format='%.8f')
    m=z.query("inner==3 and outer==10 and aspect=='angular' and (kind=='target' or kind=='match')")
    print(m[['group','kind','n','darker_left','contrast_20','contrast_50','avg_contrast','left_minus_right','bearing','abs_shadow','abs_wind_to']].round(1).to_string(index=False))
    print(z.query("group=='P4_5' and kind=='target'")[['inner','outer','aspect','darker_left','left_minus_right','bearing']].round(2).to_string(index=False))
def jitter():
    t=base().query("inner==3 and outer==10 and aspect=='angular' and source=='target'")
    rows=[]
    for v in t.itertuples():
        r=records()[v.figure]
        z=im(r.xref).astype('f4')
        valid,blank=background(v.figure)
        for i in range(-2,3):
            for j in range(-2,3):
                p=patch(z,valid,int(v.x)+i,int(v.y)+j,(3,10),v.bg,v.mad,r.y)
                if p['complete']:
                    rows.append(dict(figure=v.figure,scene=v.scene,obj=v.obj,rating=v.rating,i=i,j=j,
                                az=p['az'],lr=p['lr'],west=-p['dx'],north=p['dy']))
    b=pd.DataFrame(rows)
    b.to_csv(HERE/'jitter.csv.gz',index=False,float_format='%.7f',compression={'method':'gzip','mtime':0})
    f=b.query('scene==4 and rating==5')
    print(f.groupby('figure').lr.agg(['min','mean','max']).round(2).to_string())
    print('jitter west',sum(f.lr>0),'/',len(f))
if __name__=='__main__':compare();jitter()
