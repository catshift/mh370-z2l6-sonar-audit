"""After inspecting fixed-CL results, test a bounded feedback thought experiment. No route command."""
from functools import partial
from fall92 import *
def rule(sine,v,beta,older,extra,bank,demand):
    # A simple flight-path-angle command that steepens if slow.
    # 'demand' is in degrees. No altitude, navigation or sonar in this law.
    angle=np.arcsin(sine)
    goal=-(demand+np.clip(.45*(155-v),0,22))*sat.R
    lift=np.cos(angle)+(goal-angle)*v/(f.GRAV*6.)
    return np.clip(np.clip(lift,.10,1.2999)*f.GRAV/beta,.02,.90)
def grid():
    a=pd.DataFrame(itertools.product([0,1],np.arange(9)*.01,[0.],[5.,10.,15.,20.,25.,30.]),
          columns=['older','extra','bank','cl'])
    a['case']=a.index+1000
    return a
def trial(dt=.5,ramp=5.):
    a=grid()
    b,_=simulate(a,dt=dt,limit=1000.,ramp=ramp,rhs=partial(field,law=rule))
    b.rename(columns={'cl':'goal_deg'},inplace=True)
    p=b[b.within&b.down]
    print('ramp',ramp,'step',dt,'pass',b.within.sum(),'down',len(p),'worst work err',abs(b.work_error).max(),flush=True)
    print(p.groupby(['older','extra']).agg({'case':'size','km':['min','max'],'fpm':'min'}).round(2).to_string(),flush=True)
    print('no extra minimax CAS',b[b.extra==0].groupby('older').cas_hi.min().round(3).values,flush=True)
    return b
if __name__=='__main__':
    z=pd.concat([trial(.5,r) for r in [5.,2.,10.]])
    z.to_csv(P/'response.csv',index=False,float_format='%.12g')
