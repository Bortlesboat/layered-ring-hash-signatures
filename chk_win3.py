import sys, time
from math import log2
import numpy as np
import ring_opt as O
from ring_exact import RingExact
import shrincs_search as S, shrincs_search2 as S2
M=S.M
m,D,c,g,E,h = 2029,39,6,5,11,38
for nmax in (2,3):
    t=time.time(); X = RingExact(m,c,g,E,nmax=nmax,shared=True); ng=(D+1)//g
    col = [X.coverage(q,{ng},m)[ng] for q in O.QGRID if q <= 200]
    qg = [q for q in O.QGRID if q <= 200]
    lc = np.interp(np.arange(1,201), qg, np.log2(col))
    lam = 2.0**(40-h)
    from math import lgamma, log, exp
    pm = np.array([exp(-lam + q*log(lam) - lgamma(q+1)) for q in range(1,201)])
    b = -log2(float((pm*2.0**lc).sum()))
    print(f'nmax={nmax}: bits before retry {b:.2f}', {q: round(-log2(v),1) for q,v in zip(qg,col) if q in (1,2,4,8,12,16,24,32)}, f'({time.time()-t:.0f}s)', flush=True)
z = 129.0 - b
build = m*(c+2) + D*m*(c+1) + (m-1)
hs, hg, hv = S2.ht_wc(38,4,32,1,494)
base = M.spx_metrics(**S.BIP)
sg = hg + build + 2**z + 7; sv = 4 + hv + 2 + ng*E + D*(c+1) + 1 + 11
print('retry bits (nmax=3, 1.0 margin):', round(z,2), ' tries', round(2**z))
print('ring build', build, ' hypertree sign', hg, ' total sign', round(sg), round(sg/base['sg'],3), ' verify', sv, round(sv/base['sv'],3))
print('size by hand', 1 + hs + 4 + 16*(11 + D + 1), ' tree part', hs, ' bottom key', 4 + 16*(11+D+1))
