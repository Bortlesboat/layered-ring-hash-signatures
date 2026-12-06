import sys, time
from math import log2
from ring_exact import RingExact
import ring_mc
# regression: per-edge and shared numbers unchanged by the rewrite
X=RingExact(509,4,6,6,nmax=3); print('per-edge regression', [round(-log2(X.coverage(q,{2})[2]),3) for q in (2,8,24)], 'expect [35.38, 30.396, 25.483]')
X=RingExact(509,4,6,6,nmax=3,shared=True); print('shared regression  ', [round(-log2(X.coverage(q,{2})[2]),3) for q in (2,8,24)], 'expect [35.348, 30.262, 25.09]')
m,D,c,g,E=509,11,4,6,6; half=[pow((m+1)//2,i,m) for i in range(D)]
print('## shared chains, halving offsets', half[:5], flush=True)
for q,n in [(2,300000),(8,200000),(24,80000)]:
    mc=ring_mc.estimate((m,D,c,g,E,half,True),q,n)
    print(f'  q={q:2d} sampled {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f})  layerwise {-log2(X.coverage(q,{2})[2]):.3f}', flush=True)
