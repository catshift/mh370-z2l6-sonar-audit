"""Resolve time-step dependence and report comparable weighted means."""
from hindcast import *
def main():
    rows=[];count=0
    for tag,dh in [('base',6),('exact',6),('half',3),('dt4',1.5),('dt16',.375),('dt64',.09375)]:
        d=pd.read_csv(HERE/(tag+'.csv.gz'))
        count+=d.draws.sum();assert (d.frac==1).all()
        x=d[d.depth==15]
        for label,k in x.groupby('method'):
            for sub,keep in [('all',k.index==k.index),('early',k.campaign.isin(['a12','b13'])),('late',~k.campaign.isin(['a12','b13']))]:
                g=k[keep].groupby(['cluster']).mean(numeric_only=True)
                names=['obs','q50','crps','log_crps','coverage','center_err','p1','pphr','p150']
                rows.append(dict(tag=tag,dt_hours=dh,method=label,subset=sub,groups=len(g),**g[names].mean().to_dict()))
    print('total draws',count)
    t=pd.DataFrame(rows);t.to_csv(HERE/'step.csv',index=False,float_format='%.8f')
    print(t.query("tag=='dt64' and subset=='all'").round(3).to_string(index=False))
    v=pd.read_csv(HERE/'omissions.csv')
    m=v.query("unit=='campaign'").pivot(index='omitted',columns='method',values='crps')
    print(m[['E20','K25','K250','G5']].round(2).to_string())
    q=pd.read_csv(HERE/'dt64.csv.gz')
    a=q[q.method=='E20'].groupby(['cluster','campaign'])[['obs','q50','center_err','coverage']].mean()
    print(a.groupby('campaign').mean().round(2))
if __name__=='__main__':main()
