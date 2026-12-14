"""Report proper scores under multiple weightings and fixed campaign splits."""
from hindcast import *
def summary():
    out=[];extreme=[]
    for tag in ['base','exact','half']:
        a=pd.read_csv(HERE/(tag+'.csv.gz'))
        assert a.valid.min()>0 and len(a)==2680
        g=a[a.obs>150].copy()
        g['run']=tag;extreme.append(g)
        for depth in [2.5,15]:
            d=a[a.depth==depth]
            for scope,mask in [('all',d.index==d.index),('east',d.campaign.isin(['a12','b13'])),('later',~d.campaign.isin(['a12','b13']))]:
                group=d.loc[mask]
                for product in ['both','20','23']:
                    sel=group if product=='both' else group[group['product']==int(product)]
                    for method,t in sel.groupby('method'):
                        m=t.groupby('seq').mean(numeric_only=True)
                        assert len(m)==t.seq.nunique()
                        for weight in ['pair','cluster','campaign']:
                            if weight=='cluster':r=m.groupby('cluster').mean()
                            elif weight=='campaign':r=t.groupby('campaign').mean(numeric_only=True)
                            else:r=m
                            keys=['obs','frac','q50','coverage','ma','crps','log_crps','center_err','p1','p5','p100','pphr','p150']
                            out.append(dict(run=tag,depth=depth,subset=scope,version=product,weight=weight,
                                    method=method,count=len(r),**r[keys].mean().to_dict()))
    pd.concat(extreme).to_csv(HERE/'extreme.csv',index=False,float_format='%.8f')
    v=pd.DataFrame(out)
    v.to_csv(HERE/'scores.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    s=v.query("depth==15 and version=='both' and run=='base' and weight=='cluster'")
    print('mean CRPS',s.pivot(index='method',columns='subset',values='crps').round(2).to_string())
    u=v.query("depth==15 and version=='both' and weight=='cluster' and subset=='all'")
    print(u.pivot(index='method',columns='run',values='log_crps').round(3).to_string())
    print('first by campaign')
    f=v.query("version=='both' and run=='base' and subset=='all'")
    print(f.pivot(index='method',columns=['depth','weight'],values='crps').round(2).to_string())
    a=pd.read_csv(HERE/'base.csv.gz')
    h=a[a.depth==15].groupby(['campaign','cluster','method']).mean(numeric_only=True).reset_index()
    c=h.groupby(['campaign','method']).mean(numeric_only=True)
    c.to_csv(HERE/'campaign.csv',float_format='%.8f')
    print(c.loc[(slice(None),'K250'),['obs','q50','crps','center_err','coverage']].round(2).to_string())
    rows=[]
    # Unweighted campaign omissions and connected-component omissions.
    for key in ('campaign','cluster'):
        for dropped in h[key].unique():
            u=h[h[key]!=dropped].groupby('method')[['crps','log_crps','center_err','coverage']].mean()
            for name,t in u.iterrows():
                rows.append(dict(unit=key,omitted=dropped,method=name,**t.to_dict()))
    pd.DataFrame(rows).to_csv(HERE/'omissions.csv',index=False,float_format='%.9f')
if __name__=='__main__':summary()
