"""Reproduce the eclipse solutions with Python 3, NumPy and pandas."""
from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(base / (name + '.csv'), dtype={'source_id': str})

d = read('events')
long_pair = d.partial.any()
assert len(d) == (3 if long_pair else 27)
assert not d.duplicated(['kind', 'cycle']).any()
t = d.btjd.to_numpy()
x = np.column_stack([np.ones(len(t)), d.cycle, d.kind.eq('B').astype(int)])
assert np.linalg.matrix_rank(x) == 3
ep, per, off = p = np.linalg.lstsq(x, t, rcond=None)[0]
width = d.groupby('kind').duration_h.median()
print('Epoch BTJD, period and offset in days',p)
print('Gaps',off,per-off,'phase',off/per,'duration hours',width.to_dict())
print('Span and hours past midpoint',np.ptp(t),24*(off-per/2))
print('Image offsets, pixels',np.percentile(np.hypot(d.dx,d.dy),[50,100]))
if not long_pair:
    loo = []
    for k in d.sector.unique():
        m = d.sector != k
        loo.append(np.linalg.lstsq(x[m],t[m],rcond=None)[0][1])
    print('Omit one sector, day range',min(loo),max(loo))
    print('RMS, minutes',1440*np.mean((t-x@p)**2)**.5)
    for kind, a in d.groupby('kind'):
        print(kind,len(a),'period',np.polyfit(a.cycle,a.btjd,1)[0])

def phases(frame, time, period=per):
    dt = (time.to_numpy()[:,None]-ep-[0,off]+period/2)%period-period/2
    which = abs(dt).argmin(axis=1)
    frame['kind'] = np.array(['A','B'])[which]
    frame['hours'] = dt[np.arange(len(frame)),which]*24
    frame['inside'] = frame.hours.abs() <= frame.kind.map(width)/2

g = read('gaia')
main = '4307007639821008384' if long_pair else '5884015108670210944'
g['rel'] = 10**(-.4*(g.g_mag-g.groupby('source_id').g_mag.transform('median')))
phases(g,g.g_obs_time-1802.5)
host = g[g.source_id == main]
print(host.nsmallest(4,'rel')[['g_obs_time','kind','hours','rel','inside']])
for epoch in host.nsmallest(2,'rel').g_obs_time:
    print('Simultaneous G flux within 0.001 day of',epoch)
    print(g[abs(g.g_obs_time-epoch)<.001][['source_id','rel']])

h = read('ground')
assert ((h.n>=2)&(h.amp<.16)).all()
phases(h,h.t-1802.5)
low = h[h.flux<.80].copy()
print('Retained nights, deep nights, deep in eclipse',len(h),len(low),low.inside.sum())
print('Largest deep offset, hours',low.hours.abs().max())
phases(low,low.t-1802.5-per/4)
print('Deep nights after shifting both windows a quarter cycle',low.inside.sum())
if long_pair:
    # Each trial connects the two A events and anchors B at its observed date.
    matches = {}
    for cycles in range(1,81):
        trial = np.ptp(t)/cycles
        # B is 21 selected cycles later than the reference epoch.
        b = t[d.kind.eq('B')][0]-ep
        dt = (low.t.to_numpy()[:,None]-1802.5-ep-[0,b]+trial/2)%trial-trial/2
        matches[cycles] = (abs(dt)*48 <= width.loc[['A','B']].to_numpy()).any(axis=1).sum()
    print('Most deep nights predicted',sorted(matches.items(),key=lambda z:-z[1])[:6])
    cov = read('coverage')
    for divisor in [1,2,3]:
        for name, anchor in [('A',ep),('B',ep+off)]:
            trial = per/divisor
            n = np.rint((cov.btjd-anchor)/trial)
            center = anchor+n*trial
            core = cov[abs(cov.btjd-center)<1/24]
            for k, s in core.groupby(n.loc[core.index]):
                print(divisor,name,round(anchor+k*trial,4),len(s),round(s.loss.median(),1))
    z = read('ztf')
    phases(z,z.hjd-2457000)
    print('ZTF >0.2 mag by fit quality and eclipse')
    print(z[z.dm>.2].groupby([z.chi<3,'inside']).size())
    print('Partial event shifted by five minutes, period shift',5/1440/22)

w = read('windows')
phases(w,w.btjd)
w = w[w.hours.abs() < (9 if long_pair else 5)].copy()
w['bin'] = np.rint(w.hours*(3 if long_pair else 6))
med = w.groupby(['kind','bin'],as_index=False)[['hours','loss']].median()
chart = pd.DataFrame(dict(series='Eclipse '+med.kind,x=med.hours,y=-med.loss)).round(6)
file = base/'chart.csv'
if file.is_file():
    pd.testing.assert_frame_equal(pd.read_csv(file),chart,rtol=0,atol=1e-6)
    print('Chart reproduced',len(chart))
else:
    chart.to_csv(file,index=False)
