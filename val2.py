import sys, time
from math import log2
from ring import Ring
from ring_exact import RingExact
import ring_mc
for (m,D,c,g,E,cases) in [(131,11,2,4,3,[(16,150000),(32,80000)]),
                          (509,11,4,6,6,[(2,400000),(8,250000),(24,100000)]),
                          (509,17,2,6,4,[(4,250000),(16,100000)])]:
    R = Ring(m,D,c,g,E); ng=(D+1)//g
    X2 = RingExact(m,c,g,E,nmax=2); X3 = RingExact(m,c,g,E,nmax=3)
    print(f'## m={m} D={D} c={c} g={g} E={E}: first-use {R.first_use_bits:.2f}', flush=True)
    for q,n in cases:
        t=time.time()
        mc = ring_mc.estimate((m,D,c,g,E,None), q, n)
        a2 = -log2(X2.coverage(q,{ng})[ng]); a3 = -log2(X3.coverage(q,{ng})[ng])
        print(f'  q={q:2d}  sampled {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f}, top1% {mc[2]:.2f})   layerwise nmax2 {a2:.3f}  nmax3 {a3:.3f}   ({time.time()-t:.0f}s)', flush=True)
