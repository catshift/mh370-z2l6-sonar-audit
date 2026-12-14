"""Vary 18:02 priors and path choices. Keep baseline tests separate from the 18:22 constrained tests."""
from early import *
PRIMARY=['base','shift','base_adjust','shift_adjust','late_mix_adjust']
def tests():
    out={}
    for key in PRIMARY+['later','first_out','first_out_shift','first_later','fall','slow','slow_adjust','mix','mix_adjust',
             'late_mix','late_shift','late_shift_adjust','S_NCEP','X_NCEP_adjust','X_FL400_adjust','shift_plusT','shift_book']:
        for form in ['fixed','ramp','bend']:
            out[key+'_'+form]=baseline(key,shape=form)
    for key in PRIMARY:
        spec=baseline(key)
        n=spec.n
        for typ,kwargs in dict(fan=dict(start='fan'),precise=dict(pos=.5),wide=dict(pos=4.),weak=dict(ks=20.,bs=2.5),
                  faster=dict(speed_scale=25.),freer=dict(speed_scale=100.),bearing=dict(geo=False),distance=dict(extra_nm=3.),
                  short=dict(change=430.),later_time=dict(time=189.),near22=dict(n=replace(n,along=8.,cross=8.)),
                  ref22=dict(n=replace(n,along=4.,cross=4.,detection='map43')),freq0=dict(n=replace(n,r_hz=0.)),
                  noA=dict(n=replace(n,readings='skipA')),withT=dict(n=replace(n,readings='plusT')),
                  recovery=dict(n=replace(n,dur=175.)),bias0=dict(n=replace(n,c=replace(n.c,plus=0))),
                  low=dict(n=replace(n,fl0=280.)),high=dict(n=replace(n,fl0=350.))).items():
            out[key+'_'+typ]=replace(spec,**kwargs)
    for key in ['base','shift','shift_adjust','late_mix_adjust']:
        spec=baseline(key)
        for t in EVENTS:
            if t!='2314':
                out[key+'_hold'+t]=replace(spec,n=replace(spec.n,c=replace(spec.n.c,hold=t)))
    return out
def main():
    ps=tests()
    cache=CACHE/'early';cache.mkdir(exist_ok=True)
    sets=[];specs=[]
    st=time.time()
    src=digest()+hashlib.sha256((ROOT/'early.py').read_bytes()).hexdigest()
    for k,e in ps.items():
        y=asdict(e);n=y.pop('n');c=n.pop('c')
        specs.append(dict(case=k,**y,**{'n_'+j:v for j,v in n.items()},**{'s_'+j:v for j,v in c.items()}))
        profile=k in [j+'_ramp' for j in PRIMARY+['late_mix','fall','slow','mix']]+['shift_adjust_bend','base_bend','shift_fixed']
        hash=hashlib.sha256((src+str(e)+str(profile)+'v1').encode()).hexdigest()[:16]
        file=cache/(hash+'.csv')
        if not file.is_file():
            q=best(solveearly(e)).copy()
            q['grid']=False
            if profile:
                g=solveearly(e,np.arange(22.,41.001,.25),seeds=2,iterations=20,profile=True)
                g['grid']=True;q=pd.concat([q,g],ignore_index=True)
            q.to_csv(file.with_suffix('.tmp'),index=False)
            file.with_suffix('.tmp').replace(file)
        a=pd.read_csv(file).copy()
        a['case']=k
        b=best(a).iloc[0]
        print(k,len(a),round(time.time()-st,1),b['mode'],round(b.south,3),round(b.score,2),flush=True)
        sets.append(a)
    pd.DataFrame(specs).to_csv(ROOT/'early_cases.csv',index=False)
    z=pd.concat(sets,ignore_index=True)
    z.to_csv(ROOT/'early_all.csv.gz',index=False,float_format='%.7f',compression=dict(method='gzip',mtime=0))
    best(z,('case',)).sort_values('case').to_csv(ROOT/'early_best.csv',index=False,float_format='%.7f')
    print(len(ps),len(z),time.time()-st)
if __name__=='__main__':main()
