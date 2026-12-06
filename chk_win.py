import sys, time
from math import log2
import numpy as np
import ring_opt as O
from ring_exact import RingExact
def bits_before_retry(m,D,c,g,E,h,nmax):
    X = RingExact(m,c,g,E,nmax=nmax); ng=(D+1)//g
    col = [X.coverage(q,{ng},m)[ng] for q in O.QGRID]
    lc = np.interp(np.arange(1,201), O.QGRID, np.log2(col))
    return -log2(float((O.PMF[h][:200]*2.0**lc).sum())), {q: round(-log2(v),1) for q,v in zip(O.QGRID,col) if q in (1,2,4,8,12,16,24,32)}
for (m,D,c,g,E,h) in [(2029,43,4,4,7,37),(1019,43,4,4,7,38)]:
    for nmax in (1,2,3):
        t=time.time(); b,cur = bits_before_retry(m,D,c,g,E,h,nmax)
        print(f'm={m} D={D} c={c} g={g} E={E} h={h} nmax={nmax}: bits before retry {b:.2f}  curve {cur}  ({time.time()-t:.0f}s)', flush=True)
