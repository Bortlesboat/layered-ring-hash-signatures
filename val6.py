import sys, time
from math import log2
from ring_exact import RingExact
import ring_mc
m,D,c,g,E=2029,11,4,6,6
X=RingExact(m,c,g,E,nmax=3,shared=True)
sched={'halving':[pow((m+1)//2,i,m) for i in range(D)], 'doubling':[pow(2,i,m) for i in range(D)]}
print(f'## width {m}, {D} layers, one chain per node', flush=True)
for q,n in [(8,400000),(32,160000)]:
    row=[]
    for name,offs in sched.items():
        t=time.time(); mc=ring_mc.estimate((m,D,c,g,E,offs,True),q,n)
        row.append(f'{name} {mc[0]:.3f} (halves {mc[1][0]:.3f}/{mc[1][1]:.3f}, top1% {mc[2]:.2f}, {time.time()-t:.0f}s)')
    print(f'  q={q:2d}  ' + '   '.join(row) + f'   layerwise {-log2(X.coverage(q,{2})[2]):.3f}', flush=True)
