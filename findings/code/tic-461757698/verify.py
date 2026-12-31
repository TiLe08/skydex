"""Reproduce the two widths, timing and controls from the derived measurements."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

base = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(base / (name+'.csv'),dtype={'source_id':str})

e = read('events')
assert len(e)==3 and e.cycle.is_unique
period, epoch = np.polyfit(e.cycle,e.btjd,1)
def offset(time, delay=0, p=period):
    return (time-epoch-delay+p/2)%p-p/2

print('A epoch BTJD and period',epoch,period)
print('A durations (h)',e.duration_h.to_list(),'residuals (min)',1440*offset(e.btjd.to_numpy()))
print('A offsets (pixels)',np.hypot(e.dx,e.dy).to_list())
c = read('control')
core = c[abs(offset(c.btjd,period/2))<1/24]
print('Half-period test, count and median flux loss',len(core),core.loss.median())
h = read('ground')
assert ((h.n>=2)&(h.amp<.16)).all()
h['dt'] = offset(h.t-1802.5,13.88)
u = h[abs(h.dt)<1].sort_values('dt')

def fit(t,y,err):
    def residual(params):
        center,half,ingress,depth,base = params
        shape = np.clip((half-abs(t-center))/(half*ingress),0,1)
        return (base-depth*shape-y)/err
    return least_squares(residual,[0,.46,.95,.4,1],bounds=([-.3,.2,.1,.1,.95],[.3,.8,1,.7,1.05]),loss='soft_l1').x

p = fit(u.dt.values,u.flux.values,u.err.values)
delay = 13.88+p[0]
print('Ground B interval (d), duration (h), phase',delay,p[1]*48,delay/period)
rng = np.random.default_rng(490)
boots = []
for _ in range(120):
    v=u.iloc[rng.integers(len(u),size=len(u))]
    boots.append(fit(v.dt.values,v.flux.values,v.err.values)[1]*48)
print('Ground B duration 5th and 95th bootstrap percentiles',np.percentile(boots,[5,95]))
w = read('windows')
b = w[w.sector==12]
# Normalize losses by an arbitrary scale. Free fitted depth and baseline.
s = fit(offset(b.btjd.to_numpy(),13.88),1-b.loss.to_numpy()/800,.01)
print('TESS B interval (d), duration (h)',13.88+s[0],s[1]*48)
print('TESS B vs ground B centre difference, minutes',(s[0]-p[0])*1440)
print('TESS B first and last hours sampled',24*offset(b.btjd,delay).min(),24*offset(b.btjd,delay).max())
low = h[h.flux<.8]
cycles = np.rint((low.t-1802.5-epoch-np.where(abs(offset(low.t-1802.5))<.125,0,delay))/period)
print('Deep nights in even and odd cycles',sum(cycles%2==0),sum(cycles%2==1))
for shift in [0,period/4]:
    ta = abs(offset(low.t-1802.5,shift))*24
    tb = abs(offset(low.t-1802.5,delay+shift))*24
    print('Nights, low, in A, in B, shift',len(h),len(low),sum(ta<3),sum(tb<p[1]*24),shift)
g = read('gaia')
g['rel'] = 10**(-.4*(g.g_mag-g.groupby('source_id').g_mag.transform('median')))
g['hB'] = 24*offset(g.g_obs_time-1802.5,delay)
for t in g[g.source_id=='5998833190887565952'].nsmallest(2,'rel').g_obs_time:
    print(g[abs(g.g_obs_time-t)<.001][['source_id','rel','hB']])
w['hours'] = 24*offset(w.btjd,np.where(w.kind=='A',0,delay))
w = w[abs(w.hours)<12].copy()
w['bin'] = np.rint(w.hours*2)
med = w.groupby(['kind','bin'],as_index=False)[['hours','loss']].median()
chart = pd.DataFrame(dict(series='Eclipse '+med.kind,x=med.hours,y=-med.loss)).round(6)
file = base/'chart.csv'
if file.is_file():
    pd.testing.assert_frame_equal(pd.read_csv(file),chart,rtol=0,atol=1e-6)
    print('Chart reproduced',len(chart))
else:
    chart.to_csv(file,index=False)
