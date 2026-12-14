"""Check all four verified wrecks, crosswalking the 43 GA contact records to the reports."""
import hashlib,re
from geodata import environment,phase1
from figures import *
def catalogue():
    src=(HOME.parent/'phase3'/'ga_contacts.geojson').read_bytes()
    assert hashlib.sha256(src).hexdigest()=='bbbc06127de5b0901fc6957a455df7498d1b490ef51169a18343a0374d6fc644'
    records={r['properties']['OBJECTID']:r['properties'] for r in json.loads(src)['features']}
    q=controls().set_index('name')
    raw=pd.read_csv(HOME/'response.csv')
    cases=[];measure=[]
    with ExitStack() as st:
        r=phase1(st)
        for j,oid in enumerate((805,1164,1168,1229),1):
            a=records[oid]
            name=a['CONTACT_RE']
            if j>1:assert a['CONTACT_DE'].upper().startswith('SHIPWRECK#'+str(j))
            p=q.loc[name]
            assert j>2 or p.ref==f'IOS-{j:03d}'
            key=re.findall(r'(201[456][01][0-9][0-3][0-9]_[0-2]\d[0-5]\d[0-5]\d)',a['ACOUSTIC_S'])
            assert len(key)==1
            cases.append(dict(ship=j,oid=oid,name=name,x=p.x,y=p.y,contact_length=p.length,contact_width=p.width,
                              flag=p.revisit,source=p.origin,filename_date=key[0],raw_time=a['TIME'],
                              method='nearest to museum' if j==1 else 'GA description',**environment(r,p.x,p.y)))
            for rad in (40,75,120):
                w=raw[(raw.name==name)&(raw.radius_m==rad)&raw.metric.isin(['mean3','pair40'])].copy()
                w['ship']=j
                measure.append(w)
    df=pd.DataFrame(cases)
    tests=pd.concat(measure,ignore_index=True)
    df.to_csv(HOME/'wrecks.csv',index=False,float_format='%.8f')
    tests.to_csv(HOME/'wreck_response.csv',index=False,float_format='%.7f')
    return df,tests
def panels(df,tests):
    f=start('06   /   校正样本','GA   ·   5 m 侧扫拼图   ·   北向上','四处已确认的沉船，只有一处通过双图门槛',
            '每列是一处船址，青圈半径 75 m。两幅图的强点要相距 40 m 以内。即使实物已由潜器确认，图上也可能看不出来。',11.0)
    with ExitStack() as st:
        raw=opens(st)
        for p in df.itertuples():
            x=.056+(p.ship-1)*.225
            note(f,x,.735,f'0{p.ship}   '+['历史沉船','历史沉船','钢质渔船','木质渔船'][p.ship-1],14,ink,True)
            subset=tests[(tests.ship==p.ship)&(tests.radius_m==75)].set_index('sensor')
            sensor='AUV' if p.ship<4 else 'DHJ'
            v=subset.loc['AUV+Tow' if p.ship<4 else 'Tow+DHJ']
            for j,k in enumerate(['Tow',sensor]):
                ax=f.add_axes([x,.454-.266*j,.211,.257])
                row=subset.loc[k]
                chip(ax,raw[k],p.x,p.y,270,100)
                ax.add_patch(Circle((0,0),75,lw=1.15,edgecolor='#47ffeb',fill=False))
                ax.plot(0,0,'+',color='#47ffeb',mew=1.4,ms=9)
                ax.plot(row.dx_m,row.dy_m,'x',color='#ffb538',mew=1.7,ms=8)
                label(ax,-243,229,dict(AUV='AUV',Tow='深拖',DHJ='DHJ')[k]+f'   {row.score:.2f}',10,'white',True,
                      va='center',bbox=dict(facecolor=ink,alpha=.9,pad=2.3,edgecolor='none'))
            tag=f'配对 {v.score:.2f}' if v.valid>=.70 else f'有效范围仅 {100*v.valid:.1f}%'
            note(f,x,.158,tag,12,teal if v.score>=2.5 else rust,True)
            note(f,x,.125,['配对未达 2.50','达到筛查门槛','两幅最强点错开','没有 AUV 覆盖'][p.ship-1],10.5,muted)
    note(f,.055,.080,'十字为官方标记，橙叉为圈内各自最强点，橙色底表示无图。各图亮度单独拉伸。第 4 处以 DHJ 补查。4 个案例不足以估计飞机残骸的检出率。',9.6,muted)
    note(f,.055,.048,'Source: Governments of Australia, Malaysia and the People’s Republic of China, 2018. Geoscience Australia Phase 2. CC BY 4.0.  裁切及标注',9,muted)
    save(f,HOME/'four_ships')
if __name__=='__main__':
    d,r=catalogue()
    panels(d,r)
    print(r[(r.radius_m==75)&r.sensor.isin(['AUV','Tow','AUV+Tow','Tow+DHJ'])][['ship','sensor','score','valid','dx_m','dy_m','local_rank']].round(3).to_string(index=False))
