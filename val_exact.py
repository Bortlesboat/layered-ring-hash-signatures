import sys, time
from math import log2
from ring import Ring
from ring_exact import RingExact
import ring_mc
def order2(p):
    x,n=2,1
    while x!=1: x=x*2%p; n+=1
    return n
print('order of 2 mod 131:', order2(131), ' mod 509:', order2(509))
for (m,D,c,g,E,n) in [(131,11,2,4,3,1500000),(509,11,2,4,3,1500000),(509,11,4,6,6,1500000),(509,17,4,6,6,800000),(131,17,1,6,2,800000)]:
    R = Ring(m,D,c,g,E); ng=(D+1)//g
    X2 = RingExact(m,c,g,E,nmax=2); X3 = RingExact(m,c,g,E,nmax=3)
    print(f'## m={m} D={D} c={c} g={g} E={E}: first-use {R.first_use_bits:.2f}')
    for q in (1,2,4,8,16,32):
        t=time.time()
        mc = ring_mc.estimate((m,D,c,g,E,None), q, n)
        a2 = -log2(X2.coverage(q,{ng})[ng]); a3 = -log2(X3.coverage(q,{ng})[ng])
        print(f'  q={q:2d}  sampled {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f}, top1% {mc[2]:.2f})   layerwise nmax2 {a2:.3f}  nmax3 {a3:.3f}   ({time.time()-t:.0f}s)', flush=True)
