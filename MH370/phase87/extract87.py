"""Derived tables only. Source R. Pinho, 10.5281/zenodo.25169855, CC BY 4.0."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase72'))
from archive72 import entry
def extract():
    j=json.loads(entry(87,'audit_results.json'))
    a=j['model_a_dnb']['peak_pixel']
    nights=[];peaks=[]
    for u in [j['target_granule_census']]+j['model_b_nights']:
        day=int(u['granule'][14:17])
        if u['spot_lunar_zenith_deg']<=90:continue
        assert len(u['sources'])==u.get('n_sources_total',len(u['sources']))
        nights.append(dict(day=day,**{k:v for k,v in u.items() if k in
              ('granule','spot_vza_deg','spot_lunar_zenith_deg','corridor_area_km2','noise_sig_nw','spot_max_snr_3km')}))
        for s in u['sources']:
            peaks.append(dict(day=day,**{k:v for k,v in s.items() if k in
                ('lat','lon','snr','excess_nw','sum3_nw','f_wing','max_nbr4_snr','p_opt_ac_w')}))
    n=pd.DataFrame(nights).sort_values('day')
    assert len(n)==15 and n.day.is_unique and 66 in n.day.values
    n.to_csv(P/'nights.csv',index=False)
    pd.DataFrame(peaks).to_csv(P/'peaks.csv',index=False)
    df=pd.read_csv(P.parent/'phase18'/'cutout.csv.gz')
    # Three distinct consecutive observations per sampling column. Reprojection
    # may duplicate a detector sample. Choose the three nearest along the local rows.
    rows=[]
    for c in (-1,0,1):
        d=df[df['sample']==1311+c].groupby('rad',as_index=False)[['lon','lat','row','col']].mean()
        d=d.loc[(d.row-1831.5).abs().nsmallest(3).index].sort_values('row')
        for r,x in zip((-1,0,1),d.itertuples()):
            rows.append(dict(drow=r,dcol=c,VNP02=a['patch_3x3_nw'][r+1][c+1],WB=x.rad,
                      grid_row=x.row,grid_col=x.col,lat=x.lat,lon=x.lon))
    pd.DataFrame(rows).to_csv(P/'same.csv',index=False)
    pd.DataFrame([{k:a[k] for k in ['row','col','lat','lon','scan_tai93_s','bg_mu_nw','bg_sig_nw','snr',
            'excess_peak_nw','excess_3x3_nw','f_wing_raw']}]).to_csv(P/'targetA.csv',index=False)
if __name__=='__main__':extract()
