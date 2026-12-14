"""Fixed circles across two terrain models, with both full-direction and two-ray missingness."""
from joint import *
def sites():
    for row in pd.read_csv(BASE/'centers.csv').itertuples():yield row.tag,row.x,row.y
    for lab,x,y in selected():
        if lab.startswith(('T','D','C')):yield lab,x,y
    v=pd.read_csv(S52/'ranking.csv')
    for r in v[(v.metric=='two_sides')&(v['rank']<=5)].itertuples():
        yield r.model[:2]+r.region[0]+str(r.rank),r.x,r.y
def near(z,x,y):
    e,n=data.scales(y)
    cols=abs((z['x']-x)*e)<=1005
    rows=abs((z['y']-y)*n)<=1005
    i,j=np.where(rows[:,None]&cols[None,:])
    dx=G.inv(np.full(len(i),x),np.full(len(i),y),z['x'][j],z['y'][i])[2]
    return i[dx<=1000],j[dx<=1000]
def run():
    z=grid()
    models={k:modelset(k) for k in ['ga','gmrt','north20','blur']}
    shot=[];pairs=[];controls=[]
    for tag,x,y in sites():
        i,j=near(z,x,y)
        w=z['area'][i,j]/400.
        vv=w*z['valid'][i,j]
        low=w*z['dark'][i,j]
        single=w*(z['dark'][i,j]-z['multi_dark'][i,j])
        views={k:r[:,:,i,j] for k,r in models.items()}
        for idx,r in enumerate(LENGTH):
            q={k:p[idx] for k,p in views.items()}
            for h in (50,100,125,150,200):
                mask={}
                for k,m in q.items():
                    good=np.isfinite(m)
                    block=m>h
                    ok=good.all(0)
                    both=block[16]&block[17]
                    op=good[16]&good[17]
                    any1=block[:16].mean(0)
                    hit=block[:8]&block[8:16]
                    mask[k]=(ok,both,op,block,hit)
                    shot.append(dict(tag=tag,model=k,distance=r,height=h,total=vv.sum(),ok=vv[ok].sum(),d=low.sum(),d_ok=low[ok].sum(),
                        single=single.sum(),s_ok=single[ok].sum(),any_low=low[ok&block[:16].any(0)].sum(),
                        shots=low[ok]@any1[ok],opp=low[ok]@hit.mean(0)[ok],low53=low[ok&both].sum(),
                        single53=single[ok&both].sum(),pair_ok=single[op].sum(),pair_min=single[both].sum(),
                        pair_max=single[(block[16]|~good[16])&(block[17]|~good[17])].sum()))
                ok1,b1,p1,u1,e1=mask['ga']
                for k in ('gmrt','north20','blur'):
                    ok2,b2,p2,u2,e2=mask[k]
                    ok=ok1&ok2;op=p1&p2
                    both=b1&b2
                    a30=u1[18]&u1[19]&u2[18]&u2[19]
                    pairs.append(dict(tag=tag,gmrt=k,distance=r,height=h,km=vv.sum(),ok=vv[ok].sum(),
                        low=low.sum(),low_ok=low[ok].sum(),single=single.sum(),single_ok=single[ok].sum(),
                        first=single[ok&b1].sum(),second=single[ok&b2].sum(),
                        joint=single[ok&both].sum(),all_dark=low[ok&both].sum(),either=single[ok&(b1|b2)].sum(),
                        single_pair=single[op].sum(),joint_pair=single[op&both].sum(),
                        heading30=single[ok&a30].sum(),two=single[ok&a30&both].sum(),
                        average=single[ok]@((e1&e2).mean(0)[ok]),either_side=single[ok&(u1[16]|u1[17])&(u2[16]|u2[17])].sum()))
        controls.append(dict(tag=tag,lon=x,lat=y,km=vv.sum(),multi=z['multi'][i,j]@w,low=low.sum(),single=single.sum(),cells=len(i),
                depth=np.nanmedian(z['depth'][i,j]),slope=np.nanmedian(z['slope_native'][i,j]),mb=np.nanmedian(z['mb'][i,j])))
    b=pd.DataFrame(pairs);s=pd.DataFrame(shot)
    for name,q in [('both',b),('one',s)]:q.to_csv(BASE/(name+'.csv.gz'),index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    pd.DataFrame(controls).to_csv(BASE/'references.csv',index=False,float_format='%.8f')
    a=b[b.tag.isin(('R01','R02','R03','R07','R12','R13','D01','D03','T2','T3'))&(b.gmrt=='gmrt')&(b.distance==1000)&(b.height==100)]
    print(a[['tag','ok','low_ok','single_ok','first','second','joint','joint_pair','average','heading30']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
