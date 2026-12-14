from ga_moz import *
from figstyle import *
def plot():
    q=pd.read_csv(HOME/'ga_moz_summary.csv',dtype={'variant':str})
    t=q.query('reference=="ga" and radius==25 and variant=="all" and band!="all"')
    f=start('05   /   发现地点复核','莫桑比克海岸    ·    2015 年 12 月至 2016 年 2 月',
        '改用澳方标点后，早到与晚到的差异仍然明显',
        '每百万次投放中首次在标点 25 km 内触岸的次数。上排为发现日前全部时间，下排只取最后 30 天。两排刻度不同。',10.4)
    for i,(site,title) in enumerate([('daghatane','2 号    Daghatane Beach'),('paluma','3 号    Paluma Sandbank')]):
        z=t[t.site==site].sort_values('band')
        x=.082+i*.465
        note(f,x,.73,title,14,ink,True)
        xx=np.arange(3)
        for k,(bottom,cols,colors,lim) in enumerate([(.505,['all_hits'],[blue],1180),(.195,['last30','fine_late30'],[teal,amber],115)]):
            ax=axes(f,[x,bottom,.383,.171])
            for dx,col,c in zip([0.] if not k else [-.188,.188],cols,colors):
                v=1e6*z[col]/z.releases
                ax.bar(xx+dx,v,.35 if k else .56,color=c)
                for p,yy in zip(xx+dx,v):
                    label(ax,p,yy+.03*lim,f'{yy:.1f}',11,ink,True,ha='center')
            ax.set(ylim=(0,lim),xticks=xx)
            ax.set_xticklabels([p.replace('-','–')+'°S' for p in z.band])
    note(f,.082,.414,'下排绿色采用原始格点，橙色在最后 61 天同时加密海流与风浪。2 号从北到南依次减少，3 号的中段略高于北段。',11,muted)
    note(f,.055,.097,'在发现当天仍漂在标点附近的检验中，两处均没有同一条轨迹同时通过两种格点。地名和标点都缺少实测拾获坐标。',11,ink,True)
    note(f,.055,.048,'来源  Geoscience Australia 2017    ·    同一组 1,800 万次模拟，更换检验位置。频次与实际残片发现率和失事概率有别。',10,muted)
    save(f,HOME/'ga_mozambique')
if __name__=='__main__':plot()
