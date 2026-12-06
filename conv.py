import sys, time
import ring_is
params=(1019,47,4,6,6,None)
for q,n in ((12,300000),(24,160000)):
    for pi,alpha in ((0.6,None),(0.8,0.2),(0.45,0.3)):
        t=time.time()
        b,h,top=ring_is.estimate(params,q,n,seed=7+int(pi*100),pi=pi,alpha=alpha)
        print(f'q={q} pi={pi} alpha={alpha}: bits {b:.2f} halves {h[0]:.2f}/{h[1]:.2f} top0.1% {top:.2f} ({time.time()-t:.0f}s)',flush=True)
