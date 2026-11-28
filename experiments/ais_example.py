# File: ais_example.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Reproduce the Australian Institute of Sport exploratory skewness diagnostic.

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA = Path(__file__).resolve().parent.parent / 'data' / 'ais.csv'
DF = pd.read_csv(DATA)
B = 20_000
R = 40_000
BATCH = 4_000


def pearson_median_skewness(x, axis=-1):
    return 3*(x.mean(axis=axis) - np.median(x,axis=axis))/x.std(axis=axis, ddof=1)


x = DF['pcBfat'].to_numpy(dtype=float)
observed = pearson_median_skewness(x)
moment = stats.skew(x,bias=False)
shape,_,_ = stats.skewnorm.fit(x)
print('pooled: n=%d, Pearson median skewness=%.6f, moment skewness=%.6f' % (len(x),observed,moment))
print('fitted skew-normal shape (descriptive): %.6f' % shape)

rng = np.random.default_rng(20261119)
boot = np.array([pearson_median_skewness(x[rng.integers(len(x),size=len(x))]) for _ in range(B)])
print('bootstrap percentile 95%% interval (B=%d): %s' % (B, np.round(np.percentile(boot,[2.5,97.5]),3)))
for group in ('f','m'):
    y = DF.loc[DF['sex']==group,'pcBfat'].to_numpy(dtype=float)
    print('%s: n=%d, median skewness=%.6f, moment skewness=%.6f' %
          (group,len(y),pearson_median_skewness(y),stats.skew(y,bias=False)))

# alpha = delta/sqrt(1-delta**2). The two endpoints delta=+/-1 are half normals.
# For delta<0, the distribution of sample gammahat is the sign reversal of
# that at |delta|, so P_delta(gammahat>=t)=P_|delta|(gammahat<=-t).
# Common random numbers between grid points improve comparisons but do not
# turn a finite grid into a uniform hypothesis test.
deltas = np.r_[np.arange(0,10,dtype=float)/10,np.arange(91,101,dtype=float)/100]
assert len(deltas)==20 and deltas[-1]==1.
positive_counts=np.zeros(len(deltas),dtype=np.int64)
negative_counts=np.zeros(len(deltas),dtype=np.int64)
rng = np.random.default_rng(20261120)
for start in range(0,R,BATCH):
    n=min(BATCH,R-start)
    u=np.abs(rng.standard_normal((n,len(x))))
    v=rng.standard_normal((n,len(x)))
    for j,delta in enumerate(deltas):
        z=delta*u + np.sqrt(max(0,1-delta*delta))*v
        skew=pearson_median_skewness(z,axis=1)
        positive_counts[j]+=np.count_nonzero(skew>=observed)
        negative_counts[j]+=np.count_nonzero(skew<=-observed)
print('Shape grid delta (n=%d, R=%d per shape):'% (len(x),R))
for j,delta in enumerate(deltas):
    print('delta=%4.2f positive-tail=%.5f negative-shape-tail=%.5f'% (
        delta,positive_counts[j]/R,negative_counts[j]/R))
idx=int(np.argmax(positive_counts))
idxneg=1+int(np.argmax(negative_counts[1:]))
max_count=int(max(positive_counts.max(),negative_counts.max()))
print('positive-grid max: delta=%.2f, tail=%.5f'%(deltas[idx],positive_counts[idx]/R))
print('negative-grid max: delta=-%.2f, tail=%.5f'%(deltas[idxneg],negative_counts[idxneg]/R))
print('full signed-grid max tail=%.5f, MC SE at that grid point=%.5f'%(
    max_count/R, np.sqrt((max_count/R)*(1-max_count/R)/R)))
print('Not a calibrated p-value; other shape values and multiplicity are not controlled.')
