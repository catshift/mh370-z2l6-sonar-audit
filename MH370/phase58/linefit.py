"""Do the two separated spots imply one continuous candidate band? Test extrapolation from outside the target."""
from noise import *
from scipy.stats import theilslopes
def course_limits():
    with rio.open(data.tif('Tow')) as f:
        v=targets57()
        r=v.iloc[31];s=v.iloc[32]
        w=raw(f,r,12,5400)
        e,n=data.scales(r.y)
        delta=dict(x=e*(s.x-r.x),y=n*(s.y-r.y))
        cross,along=axes57(delta,53.)
        print('Q11 against Q10',cross,along,flush=True)
        q=[]
        for c in [51,52,53,54,55]:
            for method,values in values58(w):
                for ctr in range(-3000,3600,100):
                    est,score=predict58(w,values,c,along=350,center=ctr)
                    local=score[330:401]
                    q.append(dict(center=ctr,angle=c,method=method,near=10*(local.argmax()-70),local=max(local),**est))
    a=pd.DataFrame(q);a.to_csv(P58/'along.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    b=a[(a.angle==53)&(a.method=='median')]
    print(b[b.center%400==0][['center','est','cyc','peak','near','local']].round(2).to_string(index=False))
    rows=[]
    for (angle,method),d in a.groupby(['angle','method']):
        cr,al=axes57(delta,angle)
        for tag,filter in [('all',np.ones(len(d),bool)),('withhold',(d.center<=-700)|(d.center>=1400)),('near',d.center.between(-500,1100))]:
            for how in ('est','cyc','near'):
                v=d[filter].copy();fit=v[how]
                z=(v.local if how=='near' else v.peak)>.35
                ok=z&fit.between(-700,0)
                if sum(ok)<4:continue
                out=theilslopes(fit[ok],v.center[ok])
                yhat=out.intercept+out.slope*v.center[ok]
                rows.append(dict(angle=angle,method=method,where=tag,measure=how,n=len(v),resolved=z.sum(),same=ok.sum(),
                     Q10=out.intercept,Q11=out.intercept+out.slope*al-cr,slope=out.slope,axis=angle+np.degrees(np.arctan(out.slope)),
                     residual=np.median(abs(yhat-fit[ok]))))
    z=pd.DataFrame(rows)
    z.to_csv(P58/'lines.csv',index=False,float_format='%.8f')
    print(z[(z.angle==53)&(z.method=='median')].round(3).to_string(index=False))
if __name__=='__main__':course_limits()
