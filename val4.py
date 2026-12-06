import sys, time
from math import log2
from ring_exact import RingExact
import ring_mc
for (m,D,c,g,E,cases) in [(509,11,4,6,6,[(2,300000),(8,200000),(24,80000)]), (509,17,2,6,4,[(4,200000),(16,80000)])]:
    ng=(D+1)//g
    X3 = RingExact(m,c,g,E,nmax=3,shared=True)
    for name, offs in (('tripling', [pow(3,i,m) for i in range(D)]), ('x5', [pow(5,i,m) for i in range(D)])):
        print(f'## shared chains, {name} offsets, m={m} D={D} c={c} g={g} E={E}', flush=True)
        for q,n in cases:
            t=time.time()
            mc = ring_mc.estimate((m,D,c,g,E,offs,True), q, n)
            a3 = -log2(X3.coverage(q,{ng})[ng])
            print(f'  q={q:2d}  sampled {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f})   layerwise {a3:.3f}   ({time.time()-t:.0f}s)', flush=True)
