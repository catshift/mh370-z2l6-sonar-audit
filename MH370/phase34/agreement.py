"""Aggregate time-window control. Proposal bounds are an approximation, not the contract."""
from tracks import *
def check():
    plan=common()['plan']
    data=[]
    with np.load(CACHE/'ships.npz') as b:old=b['previous'];dec=b['dec']
    for mode in MODES:
        for r in RADS:
            for off in (0,6,8):
                if off!=0 and mode!='published':continue
                a,b=[burn(j,mode,r,off) for j in [2,3]]
                c=a|b
                area=m.sumkm(c&plan)
                data.append(dict(mode=mode,radius=r,UTCplus=off,
                    first=m.sumkm(a&plan),second=m.sumkm(b&plan),both=m.sumkm(a&b&plan),
                    total=area,delta=area-7571,outside=m.sumkm(c&~plan),
                    lead_outside_dates=m.sumkm((old&~c)&plan) if r==5.5 and mode=='published' else np.nan))
    t=pd.DataFrame(data)
    print(t.query("mode=='published' or radius==5.5").round(2).to_string(index=False))
    t.to_csv(HERE/'contract.csv',index=False,float_format='%.7f')
    # How much of the blurred impression overlaid the earlier data? Avoid assigning it to the AUV.
    d=common()
    f,o=principal()
    rows=[]
    for r in RADS:
        for j in (4,5):
            a=burn(j,'published',r);prev=np.logical_or.reduce([burn(k,'published',r) for k in [1,2,3]])
            base=~prev&(d['frac']<.01)
            rows.append(dict(radius=r,leg=j,all_km2=m.sumkm(a),proposal=m.sumkm(a&plan),old_atsb=m.sumkm(a*d['frac']),
                old_trace=m.sumkm(a&d['traced']),old_any=m.sumkm(a*(d['traced']+(~d['traced'])*d['frac'])),
                new_footprint=m.sumkm(a*(~prev)*(~d['traced'])*(1-d['frac'])),
                gap_interior=m.sumkm(a&base&(~d['traced'])),new_if_week=m.sumkm(a*o*(~prev)*(~f)*(1-d['frac'])),
                off_chart=m.sumkm(a&~o)))
    t=pd.DataFrame(rows);t.to_csv(HERE/'december.csv',index=False,float_format='%.7f')
    print(t.round(1).to_string(index=False))
def skipped():
    # Inspect the reported timing of chords near selected locations.
    v,_=compare_pts()
    rows=[]
    for j in [-1,-2,-3,1,2,3,4,5]:
        a=raw(j)
        use,l=segments(j,'published')
        xy=np.column_stack(m.metre(a.lon.to_numpy(),a.lat.to_numpy()))
        k=selected(j,'published')[0].index.to_numpy()
        assert len(k)==len(use)
        for h in v.itertuples():
            pt=sh.Point(*m.metre(h.x,h.y));ds=sh.distance(pt,use)/1000.
            i=int(np.argmin(ds))
            end=k[i];start=k[i-1] if sh.length(use[i]) else end
            near=sh.distance(pt,sh.points(xy[start:end+1]))/1e3
            rows.append(dict(leg=j,id=h.id,km=ds[i],from_utc=a.utc.iloc[start],to_utc=a.utc.iloc[end],
                duration_h=(a.utc.iloc[end]-a.utc.iloc[start]).total_seconds()/3600,length_km=sh.length(use[i])/1e3,
                skipped=end-start-1 if end>start else 0,nearest_reported=near.min()))
    t=pd.DataFrame(rows);t.to_csv(HERE/'links.csv',index=False,float_format='%.7f')
    print(t.query("id in ['Pinho_C','weekB','B0006'] and km<20").to_string(index=False,float_format='%.2f'))
if __name__=='__main__':check();skipped()
