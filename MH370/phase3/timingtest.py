import drift as d
base=d.rate
from proxy import proxy
d.setup()
d.angles={'proxyL':(.012,20)}
d.rate=proxy
d.simulate('timing_proxy',3000,300,.5,292015)
d.angles={'wind3L':(.03,20)}
d.rate=base
d.simulate('timing_fast',3000,300,.5,290715)
