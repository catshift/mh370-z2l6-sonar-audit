"""Measure what changes with axes, thresholds, scene, aspect, overlap and contrast."""
from shape import *
def moments(q,key):
    z=np.exp(2j*np.deg2rad(q[key]))
    x=z.mean()
    return dict(mean=axis(x),strength=abs(x),north=np.real(x),within30=(abs(diff(q[key],0))<=30).mean(),
               mean_crest0=abs(diff(q[key],q.crest0)).mean(),mean_crest1=abs(diff(q[key],q.crest1)).mean(),
               closer0=(abs(diff(q[key],q.crest0))<abs(diff(q[key],q.crest1))).mean())
def main():
    a=pd.read_csv(HERE/'axes.csv.gz')
    data=[]
    for (radius,frac,source),b in a.query("source!='repeat' and not ui").groupby(['radius','threshold','source']):
        for name,w in [('all',b),('P4',b[b.scene==4]),('other',b[b.scene<4]),
                  ('P4_5',b[(b.scene==4)&(b.rating==5)]),('P4_4',b[(b.scene==4)&(b.rating==4)]),
                  ('P4_low',b[(b.scene==4)&(b.rating<4)]),('long',b[b.order>.5]),
                  ('omit',b[~b.figure.isin([61,62,63,69,71])])]:
            for key in ['axis','square','sea']:
                d=dict(radius=radius,threshold=frac,source=source,group=name,kind=key,n=len(w),**moments(w,key))
                data.append(d)
    t=pd.DataFrame(data)
    t.to_csv(HERE/'robust.csv',index=False,float_format='%.7f')
    f=t.query("radius==12 and threshold==.25 and group in ['P4','other','omit','long'] and (source=='target' or source=='match') and kind!='sea'")
    print(f[['source','group','kind','n','mean','strength','north','within30','mean_crest0','mean_crest1','closer0']].round(2).to_string(index=False))
    x=a.query('radius==12 and threshold==.25')
    pairs=x[x.source=='repeat'].merge(x[x.source=='target'],on='figure',suffixes=('_other','_self'))
    pairs['offset']=diff(pairs.axis_other,pairs.axis_self)
    pairs[['figure','view_other','axis_other','axis_self','offset']].to_csv(HERE/'repeat.csv',index=False,float_format='%.7f')
    print('repeat',abs(pairs.offset).describe().round(2).to_dict())
    p=t.query("source=='target' and kind=='axis' and group in ['P4','all','other']")
    print('sensitivity',p.groupby('group')[['north','mean_crest0','mean_crest1']].agg(['min','max']).round(3).to_string())
    # Permute axis at screenshot-group level by a common rotation. Descriptive reference only.
    z=x[(x.source=='target')&~x.ui].set_index('figure')
    rng=np.random.default_rng(30002)
    rows=[]
    for kind in ['axis','square']:
        for group,d in [('P4',z[z.scene==4]),('other',z[z.scene!=4]),('all',z),('long',z[z.order>.5])]:
            pts=pd.DataFrame(dict(a=np.exp(2j*np.deg2rad(d[kind])),grp=d.index.map(lambda k:{61:60,62:60,63:60,69:68,71:70}.get(k,k))))
            m=pts.groupby('grp').a.sum().to_numpy()
            real=m.sum()/len(d)
            rand=np.concatenate([np.abs(np.sum(m[None,:]*np.exp(2j*np.pi*rng.uniform(size=(2500,len(m)))),axis=1))/len(d) for _ in range(40)])
            rows.append(dict(group=group,kind=kind,n=len(d),families=len(m),R=abs(real),obs_north=real.real,
                             n_draws=len(rand),at_least_R=int((rand>=abs(real)).sum()),p95=np.quantile(rand,.95)))
    pd.DataFrame(rows).to_csv(HERE/'rotations.csv',index=False,float_format='%.8f')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
if __name__=='__main__':main()
