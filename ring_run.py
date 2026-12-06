import sys, time, json
from ring import Ring
import ring_is
cfgs = json.loads(sys.argv[1]); qs = json.loads(sys.argv[2]); n = int(sys.argv[3])
for name, params in cfgs.items():
    params = tuple(params)
    R = Ring(*params)
    print(f'## {name}: values {R.values}, build {R.build_cost():,}, first-use {R.first_use_bits:.2f} bits, patterns/group {R.N}', flush=True)
    for q in qs:
        t = time.time()
        bits, halves, top = ring_is.estimate(params, q, n, seed=q)
        print(f'  q={q:2d}  bits {bits:7.2f}  halves {halves[0]:.2f}/{halves[1]:.2f}  top0.1% {top:.2f}  ({time.time()-t:.0f}s)', flush=True)
