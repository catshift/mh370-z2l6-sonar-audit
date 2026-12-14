"""Two conditional paths with identical transition times. Export time samples and inspect both telephone and handshake groups."""
from replay_energy import *
import json
sys.path.insert(0,str(ROOT30.parent))
import figstyle as fs
from figstyle import ink,teal,rust,muted
TARGETS=[('chart',390),('2110_chart',330)]
def examples():
    a=pd.read_csv(ROOT30/'joined.csv.gz')
    b=pd.read_csv(ROOT30/'levels.csv')
    z=[]
    paths=[]
    ts=[]
    markers=[]
    for code,fl in TARGETS:
        c=dict(trials())[code]
        r=next(a[(a.component==0)&(a.scenario==code)&(a.fl==fl)].itertuples())
        f=b[(b.component==0)&(b.scenario==code)&(b.fl==fl)].iloc[0]
        anchor=points().query("component==0 and fl==@fl")[['t','x','y','fl']].to_numpy()
        p=np.array([[getattr(r,k) for k in c.spec()[0]]])
        dd,q,w=calc(c,p,anchor,detail=True,short=False,step=15.)
        path,h=replay(r,c,anchor[0])
        path=path.assign(scenario=code)
        paths.append(path)
        t=path[path.seconds.isin(TT)].copy()
        assert len(t)==7
        dt,bf=n.link(TT,*[t[k].to_numpy() for k in ['lon','lat']],np.where(TT==TT[-1],6.096,t.km),
                      t.u.to_numpy(),t.v.to_numpy())
        ts.extend([dict(code=code,utc=E[i],residual_us=v,frequency_hz=df if i<6 else np.nan,
                        lon=t.lon.iloc[i],lat=t.lat.iloc[i],gs=t.gs_kt.iloc[i]) for i,(v,df) in enumerate(zip(dt-n.BT,bf-n.BF))])
        v=dict(scenario=code,fl=fl,lon=r.lon,south=r.south,score=r.score,dense=dd.score.iloc[0],kg=f.kg,
                 kg_min=f.standard,lean=f.lean,rich=f.rich,mach=r.mach,turn=r.turn,angle=r.angle,
                 x22=r.x22,y22=r.y22,x55=anchor[0,1],y55=anchor[0,2],call1=h['call_dense'],call2=r.call2)
        z.append(v)
        # Include the radar reference only as a predicted state, not a measurement.
        pts=[[r.x02,r.y02],[r.x22,r.y22]]+q['h'][0,::-1,:2].tolist()[1:]+path[['lon','lat']].to_numpy().tolist()
        marks=dict(label='conditional flight at 00:19 UTC, no impact forecast',motion=code,flight_level=fl)
        markers.append(dict(type='Feature',properties=marks,geometry=dict(type='LineString',coordinates=pts)))
        markers.append(dict(type='Feature',properties=marks,geometry=dict(type='Point',coordinates=[r.lon,-r.south])))
    df=pd.DataFrame(z)
    t=pd.DataFrame(ts)
    d=km(*df[['lon','south']].to_numpy())
    print('distance km',d)
    print(t.pivot(index='utc',columns='code',values='residual_us').round(2))
    store(df,'pair.csv')
    store(t,'signals.csv')
    store(pd.concat(paths,ignore_index=True),'pair_paths.csv.gz')
    (ROOT30/'conditional.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=markers),allow_nan=False,separators=(',',':'))+'\n')
    return df,paths,t,d
def draw():
    df,paths,t,d=examples()
    f=fs.start('28–30','模型比较    /    时刻均为 UTC','同一个光源，两条航路的末次位置相隔约 %d 公里'%round(d),
        '两例都假定亮点来自 MH370，采用相同的偏置和大转弯时刻。两例的高度、速度和后续转向不同，图中末点均为 00:19 的飞行位置。',8.9)
    left=fs.axes(f,[.078,.155,.31,.518],'both')
    left.set_ylim(-40,8);left.set_xlim(83,101)
    left.set_xticks([85,90,95,100]);left.set_xticklabels(['85°E','90°E','95°E','100°E'])
    left.set_yticks([-40,-30,-20,-10,0]);left.set_yticklabels(['40°S','30°S','20°S','10°S','0°'])
    fs.note(f,.055,.727,'A   航迹示意，横向放大',13,ink,True)
    fs.note(f,.456,.727,'B   模型时延减去实测值，单位为微秒',13,ink,True)
    right=fs.axes(f,[.49,.409,.45,.258])
    right.set_ylim(-70,75);right.set_yticks([-60,-30,0,30,60])
    right.axhline(0,lw=1,color=muted)
    right.set_xticks(range(6));right.set_xticklabels(['19:41','20:41','21:41','22:41','00:11','00:19'])
    right.bar(range(6),[58.]*5+[124.],.94,bottom=[-29.]*5+[-62.],color='#e6ecee',zorder=1)
    ss=np.linspace(33.8,39.5,90);x=n.guess(ss)
    left.plot(x,-ss,color=muted,ls=(0,(4,2)),lw=1.2)
    fs.label(left,84,-34.3,'第七弧',10,muted)
    fs.note(f,.456,.312,'C   过境后的速度及估算余油',13,ink,True)
    for k,(p,col,title) in enumerate(zip(paths,[teal,rust],['维持真航迹','21:10 左转约 6°'])):
        r=df.iloc[k]
        left.plot(p.lon,p.lat,lw=2.3,color=col,zorder=4,ls='-' if k==0 else (0,(4,2)))
        sel=p[p.seconds.isin(TT[:-1])]
        left.scatter(sel.lon,sel.lat,color=col,s=16,zorder=5)
        left.scatter(r.lon,-r.south,s=62,color=col,edgecolors='white',zorder=7)
        fs.label(left,r.lon+.7,-r.south-.8,'%.2f°S'%r.south,10,col,True)
        q=t[(t.code==r.scenario)&t.residual_us.notna()]
        right.bar(np.arange(len(q))-.16+k*.32,q.residual_us,width=.29,color=col,zorder=3)
        yy=.25-k*.069
        fs.note(f,.457,yy,title,12,col,True)
        fs.note(f,.617,yy,'FL%d    M %.3f'%(r.fl,r.mach),11,ink)
        fs.note(f,.784,yy,'余油差  %+.0f kg'%r.kg,11,col,True)
    fs.note(f,.487,.365,'浅灰带表示计算采用的误差尺度，末次为 ±62，前五次为 ±29。',10,muted)
    left.scatter(*orb.L0,marker='*',s=122,color='#db942b',zorder=8)
    fs.label(left,86.7,4.6,'18:55 光源',10,ink,True)
    left.plot([90.1,93.6],[5.2,orb.L0[1]],color='#bb8229',lw=1.)
    pivot=paths[1][paths[1].seconds==11400.].iloc[0]
    left.scatter(pivot.lon,pivot.lat,marker='D',s=35,color=rust,edgecolor='white',zorder=7)
    fs.label(left,pivot.lon+.8,pivot.lat-.4,'21:10',10,rust,True)
    fs.note(f,.055,.068,'假定 18:28 余油 33.52 吨，推定 00:17:30 耗尽。油耗上下浮动 2% 已大于两例各自的余油差。图中的小圆点为测距或电话时刻。',10.7,muted)
    fs.save(f,ROOT30/'pair')
if __name__=='__main__':draw()
