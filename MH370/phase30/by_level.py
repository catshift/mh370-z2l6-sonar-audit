"""Avoid evaluating energy only at the altitude selected by satellite residuals."""
from replay_energy import *
def main():
    cases=pd.read_csv(ROOT30/'joined.csv.gz')
    a=cases[cases.component.isin([0,126])&cases.scenario.isin(
        ['flex','chart','186','2110','2110_chart','2110_climb','climb','chart_climb','no_offset','short','long','fan','2110_fan'])]
    anchors=points().set_index(['component','fl'],drop=False)
    d=dict(trials())
    rows=[]
    for ix in range(0,len(a),26):
        b=a.iloc[ix:ix+26]
        z=[replay(r,d[r.scenario],anchors.loc[(r.component,r.fl)][['t','x','y','fl']].to_numpy()) for r in b.itertuples()]
        u=pd.DataFrame([rec for _,rec in z]);paths=[p for p,_ in z]
        for name in ['standard','lean','rich','no_temp','curve','via_range','table']:
            f=fuel.burn(paths,fuel.budget_options()[name])
            u[name]=f.eq_min
            if name=='standard':
                u['kg']=f.surplus;u['gap']=f.gap;u['outside']=f.outside
        rows.append(u)
    v=pd.concat(rows,ignore_index=True)
    store(v,'levels.csv')
    b=pd.read_csv(ROOT30/'budget.csv')
    m=b.merge(v,on=['component','scenario','fl'],suffixes=['','_new'],validate='one_to_one')
    assert abs(m.standard-m.standard_new).max()<.00001
    for limit in [5.,10.,15.]:
        w=v[(v.standard.abs()<=limit)&(v.gap<=.01)].sort_values('score').drop_duplicates(['component','scenario'])
        if limit==5.:
            print(w[w.component==0][['scenario','fl','south','score','standard','kg','gap']].round(3).to_string(index=False))
    print(v.query("component==0 and fl==380 and scenario in ['chart','186','2110_chart']").round(3).to_string(index=False))
if __name__=='__main__':main()
