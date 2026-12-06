#!/usr/bin/env python3
"""Monte Carlo over signature histories: mean fraction of targets a forger can sign."""
import sys, time, random
from math import log2
import multiprocessing
# fork, so that scripts calling estimate() at top level also work where the default is spawn
Pool = multiprocessing.get_context('fork').Pool
from ring import Ring

def _run(args):
    params, q, n, seed = args
    R = Ring(*params)
    rng = random.Random(seed)
    vals = []
    for _ in range(n):
        vals.append(R.covered([R.sample(rng) for _ in range(q)]))
    return vals

def estimate(params, q, n, seed=0, procs=2):
    R = Ring(*params)
    with Pool(procs) as pool:
        parts = pool.map(_run, [(params, q, n // procs, seed * 1000 + i) for i in range(procs)])
    vals = [v for p in parts for v in p]
    tot = R.total
    mean = sum(vals) / len(vals) / tot
    half = [sum(p) / len(p) / tot for p in parts]
    srt = sorted(vals)
    top1 = sum(srt[-max(1, len(vals) // 100):]) / sum(vals)      # share of the mean from the top 1%
    return -log2(mean), [-log2(h) for h in half], top1, log2(srt[len(srt) // 2] or 1)

if __name__ == '__main__':
    params = (1019, 47, 4, 6, 12, None, True)
    R = Ring(*params)
    print('values', R.values, 'build', R.build_cost(), 'first-use bits', round(R.first_use_bits, 2), 'N', R.N)
    for q in (1, 2, 4, 10, 20):
        t = time.time()
        bits, halves, top1, med = estimate(params, q, 400)
        print(q, round(bits, 2), [round(h, 2) for h in halves], 'top1% share', round(top1, 3),
              'median log2 count', round(med, 1), 'secs', round(time.time() - t, 1))
