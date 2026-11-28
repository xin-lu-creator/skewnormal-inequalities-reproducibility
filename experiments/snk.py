# File: snk.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Reproduce the numerical one-, two-, and three-standard-deviation coverage table.

import numpy as np
from scipy.stats import skewnorm, norm, halfnorm
A=np.concatenate([np.linspace(0,3,601)[1:],np.linspace(3,30,541)[1:],np.geomspace(30,1e5,200)])
for k in (1,2,3):
    vals=[]
    for a in A:
        d=a/np.sqrt(1+a*a); mu=d*np.sqrt(2/np.pi); sd=np.sqrt(1-mu*mu)
        vals.append(skewnorm.cdf(mu+k*sd,a)-skewnorm.cdf(mu-k*sd,a))
    v=np.array(vals); i=v.argmin(); j=v.argmax()
    mh=np.sqrt(2/np.pi); sh=np.sqrt(1-2/np.pi); half=halfnorm.cdf(mh+k*sh)-halfnorm.cdf(max(mh-k*sh,0))
    print("k=%d: normal %.5f | min %.5f at alpha=%.3f | max %.5f at alpha=%.3f | half-normal limit %.5f"%(k,2*norm.cdf(k)-1,v[i],A[i],v[j],A[j],half))
