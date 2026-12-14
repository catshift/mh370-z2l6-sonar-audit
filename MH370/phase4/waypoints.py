"""Use georeferenced Movie S1 positions only as model-consistency checks, never as observed waypoints."""
from shell_match import np,pd,HOME,d
def check():
    movie=pd.read_csv(HOME/'movie_points.csv')
    reports=[]
    for model in ['fast','proxy']:
        z=np.load(HOME/f'replay_{model}.npz')
        X,Y=z['xy'].transpose(2,0,1).astype(float)
        dist=d.hav(X[:,-1],Y[:,-1],55.5,-21.1)
        for idx,m in movie.query('trusted').groupby('id'):
            k=np.searchsorted(z['t'],354+m.k.to_numpy())
            a=d.hav(X[:,k],Y[:,k],m.lon.values[None,:],m.lat.values[None,:])
            for r in [50,150,220,300,500,700]:
                valid=dist<=r
                if not valid.any():continue
                q=a[valid]
                assert np.isfinite(q).all()
                rms=np.sqrt(np.mean(q*q,axis=1))
                i=np.argmin(rms)
                reports.append(dict(model=model,id=idx,n_days=len(k),first_date=m.date.iloc[0],end_radius=r,n=len(q),
                    first_min=q[:,0].min(),first_median=np.median(q[:,0]),first_near150=(q[:,0]<=150).sum(),
                    first_near300=(q[:,0]<=300).sum(),rms_min=rms.min(),rms_median=np.median(rms),
                    id_min=z['id'][valid][i],lat_min=z['lat'][valid][i]))
    u=pd.DataFrame(reports)
    u.to_csv(HOME/'waypoint_checks.csv',index=False,float_format='%.5f')
    print(u.query('id==2632 and end_radius<=300').round(1).to_string(index=False))
if __name__=='__main__':check()
