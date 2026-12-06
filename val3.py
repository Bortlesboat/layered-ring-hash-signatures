import sys, time
from math import log2
from ring import Ring
from ring_exact import RingExact
import ring_mc
# unchanged per-edge results must be reproduced
for (m,D,c,g,E,ref) in [(509,11,4,6,6,{2:35.481,8:30.488,24:25.461}),(131,11,2,4,3,{8:23.185,16:19.562,32:15.091}),(509,17,2,6,4,{4:41.903,16:36.135})]:
    X=RingExact(m,c,g,E,nmax=3); ng=(D+1)//g
    print('per-edge m',m,'D',D,{q:(round(-log2(X.coverage(q,{ng})[ng]),3),'sampled',v) for q,v in ref.items()})
for (m,D,c,g,E,cases) in [(509,11,4,6,6,[(2,300000),(8,200000),(24,80000)]), (509,17,2,6,4,[(4,200000),(16,80000)]), (131,11,2,4,3,[(8,200000),(32,60000)])]:
    ng=(D+1)//g
    X2 = RingExact(m,c,g,E,nmax=2,shared=True); X3 = RingExact(m,c,g,E,nmax=3,shared=True)
    print(f'## shared chains m={m} D={D} c={c} g={g} E={E}', flush=True)
    for q,n in cases:
        t=time.time()
        mc = ring_mc.estimate((m,D,c,g,E,None,True), q, n)
        a2 = -log2(X2.coverage(q,{ng})[ng]); a3 = -log2(X3.coverage(q,{ng})[ng])
        print(f'  q={q:2d}  sampled {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f})   layerwise nmax2 {a2:.3f}  nmax3 {a3:.3f}   ({time.time()-t:.0f}s)', flush=True)
