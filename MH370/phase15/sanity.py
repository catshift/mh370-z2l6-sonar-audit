"""Small independent diagnostics of geological controls. No attribution of unknown sites."""
from known import *
def main():
    rows=[];days=[]
    a=ships()
    with rasterio.open(next((ROOT.parent/'phase2').glob('*150m*tif')))as grid:
        proj=Transformer.from_crs(4326,grid.crs,always_xy=True)
        rev=Transformer.from_crs(grid.crs,4326,always_xy=True)
        for r in pd.read_csv(ROOT/'geological.csv').query('baseline').itertuples():
            x,y=proj.transform(r.lon,r.lat)
            i,j=grid.index(x,y)
            z=-grid.read(1,window=rasterio.windows.Window(j-51,i-51,103,103),masked=True).filled(np.nan)
            row,col=np.indices(z.shape)
            u,w=rasterio.transform.xy(grid.transform,(row+i-51).ravel(),(col+j-51).ravel())
            lon,lat=rev.transform(u,w)
            d=G.inv(lon,lat,np.full(len(u),r.lon),np.full(len(u),r.lat))[2].reshape(z.shape)
            for radius in [150.,300.,500.,800.,1000.,2000.,5000.]:
                m=(d<=radius)&np.isfinite(z)
                e=abs(z-r.reported)
                info=dict(tag=r.tag,radius=radius,cells=m.sum(),under10=(m&(e<10)).sum(),under50=(m&(e<50)).sum())
                if m.any():info.update(min_z=z[m].min(),max_z=z[m].max(),best_err=e[m].min(),median_err=np.median(e[m]))
                rows.append(info)
            if r.tag[0]!='P':continue
            date='2018-04-04' if r.tag=='P12' else '2018-04-10'
            k=a[a.leg==3].copy()
            k['km']=G.inv(k.lon.values,k.lat.values,np.full(len(k),r.lon),np.full(len(k),r.lat))[2]/1000.
            for day,v in k.groupby(k.utc.dt.strftime('%Y-%m-%d')):
                inside=v.km<=1.
                days.append(dict(tag=r.tag,date=day,same=day==date,n=len(v),min_km=v.km.min(),km1=inside.sum(),
                  first=v.utc[inside].min(),last=v.utc[inside].max()))
    d=pd.DataFrame(rows);t=pd.DataFrame(days)
    d.to_csv(ROOT/'terrain_check.csv',index=False,float_format='%.6f')
    t.to_csv(ROOT/'daily_check.csv',index=False,float_format='%.6f')
    print(d[(d.radius.isin([300,800,1000,2000]))&(d.cells>0)].round(1).to_string(index=False))
    print(t[t.km1>0].to_string(index=False))
if __name__=='__main__':main()
