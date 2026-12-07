#!/usr/bin/env python3
"""Joint search with the ring bottom key: smallest stateless signature with signing at most
BUDGET x the BIP's and per-attempt forgery <= 2^-128 after 2^40 signatures.
Defaults match the paper: one chain per node (SHARED=0 for a chain per edge), 1.0 bit of
margin, coverage from the layer-by-layer count with two signatures tracked on the route
(final_nums.py re-checks the chosen sets, with three where memory allows).  The count does
not depend on the offset schedule; it was validated against sampling with halving offsets.
The default grid is the paper's: widths the largest suitable primes below 2^9..2^16, chain
lengths 2..6, block sizes 3..6, block sums up to 12, hypertree heights 28..50.
Env vars: HMIN, HMAX, NGV, CS, GS, EMAX (largest block sum), NMAX (signatures tracked), KLO,
KHI (ring widths below 2^KLO..2^(KHI-1)), WIDTHS (explicit list instead), PROCS,
REUSE=1 to reuse a compatible curve cache (it does not depend on the budget).
Usage: python3 ring_opt.py [/path/to/SPHINCS-Parameters] [budget_factor]
Progress and the per-height winners go to stderr, the overall winners to stdout."""
import sys, time, json
from math import log2, exp, lgamma, log, log1p, sqrt
from multiprocessing import Pool
import numpy as np
import shrincs_search as S
import shrincs_search2 as S2
from ring_exact import RingExact
M = S.M
SHARED = __import__('os').environ.get('SHARED', '1') not in ('', '0')
MARGIN = float(__import__('os').environ.get('MARGIN', '1.0'))            # bits held back for the approximations in the layer-by-layer count
QGRID = list(range(1, 13)) + [14, 16, 18, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96, 128, 160, 200,
         256, 320, 400, 512, 640, 800, 1024, 1280, 1600, 2048, 2560, 3200, 4096, 5120, 6400]
QMAX = 6400
HS = list(range(int(__import__('os').environ.get('HMIN', '28')), int(__import__('os').environ.get('HMAX', '50')) + 1))
NMAX = int(__import__('os').environ.get('NMAX', '2'))                 # signatures tracked on the route
NGMAX_VALUES = int(__import__('os').environ.get('NGV', '84'))       # most chain-carrying values considered

def order2(p):
    x, n = 2, 1
    while x != 1:
        x = x * 2 % p; n += 1
    return n

def good_prime_below(n):
    p = n - 1
    while True:
        if all(p % d for d in range(2, int(sqrt(p)) + 1)) and order2(p) == p - 1:
            return p
        p -= 1

MS = [good_prime_below(1 << k) for k in range(int(__import__("os").environ.get("KLO","9")), int(__import__("os").environ.get("KHI","17")))]
if __import__("os").environ.get("WIDTHS"):       # explicit widths: the largest suitable prime at or below each
    MS = sorted({good_prime_below(int(x) + 1) for x in __import__("os").environ["WIDTHS"].split(",")})

def lpmf(h, q):
    lam = 2.0**(40 - h)                      # Poisson form of Bin(2^40, 2^-h)
    return -lam + q * log(lam) - lgamma(q + 1)

PMF = {h: np.array([exp(lpmf(h, q)) for q in range(1, QMAX + 1)]) for h in HS}

def curves(args):
    c, g, E = args
    X = RingExact(MS[0], c, g, E, nmax=NMAX, shared=SHARED)
    ngs = set(range(1, NGMAX_VALUES // g + 1))
    out = {}
    for m in MS:
        tab = np.zeros((len(QGRID), max(ngs) + 1))
        values = X.coverage_batch([(q, m) for q in QGRID], ngs)
        for qi, cov in enumerate(values):
            for ng, v in cov.items():
                tab[qi, ng] = v
        out[m] = tab
    return (c, g, E, X.N), out

# Increment when curve semantics or the stored representation change.
CURVE_CACHE_VERSION = 1


def curve_cache_identity(grid):
    return dict(version=CURVE_CACHE_VERSION, shared=SHARED, widths=MS,
                grid=grid, nmax=NMAX, ngmax_values=NGMAX_VALUES, qgrid=QGRID)


def main():
    import os
    factor = S.BUDGET_FACTOR
    base = M.spx_metrics(**S.BIP)
    budget = factor * base['sg']
    cs = [int(x) for x in os.environ.get('CS', '2,3,4,5,6').split(',')]
    gs = [int(x) for x in os.environ.get('GS', '3,4,5,6').split(',')]
    grid = [(c, g, E) for c in cs for g in gs
            for E in range(max(1, g * c // 5), min(int(os.environ.get('EMAX', '12')), g * c * 5 // 8) + 1)]
    t = time.time()
    import pickle
    cache = 'curves_cache_shared.pkl' if SHARED else 'curves_cache.pkl'
    identity = curve_cache_identity(grid)
    res = None
    if os.path.exists(cache) and os.environ.get('REUSE'):
        with open(cache, 'rb') as f:
            saved = pickle.load(f)
        if isinstance(saved, dict) and saved.get('identity') == identity:
            res = saved['curves']
        else:
            print('Curve cache settings differ or lack metadata; rebuilding.', file=sys.stderr)
    if res is None:
        with Pool(int(os.environ.get('PROCS', os.cpu_count() or 2))) as pool:
            res = pool.map(curves, grid)
        with open(cache, 'wb') as f:
            pickle.dump(dict(identity=identity, curves=res), f)
    print(f'{len(grid)} depth codes x {len(MS)} widths {MS} evaluated in {time.time()-t:.0f}s', file=sys.stderr, flush=True)
    qs = np.arange(1, QMAX + 1)
    by_h = {h: [] for h in HS}
    for (c, g, E, N), per_m in res:
        for m, tab in per_m.items():
            k_top = (m - 1).bit_length()
            for ng in range(1, tab.shape[1]):
                col = tab[:, ng]
                if not (col > 0).all():
                    continue
                lc = np.interp(qs, QGRID, np.log2(col))            # log2 C(q), q = 1..QMAX
                D = ng * g - 1
                size = 4 + 16 * (k_top + D + 1)
                build = m * (c + 2) + D * m * ((c if SHARED else 2 * c) + 1) + (m - 1)
                if build > budget:
                    continue
                sv = 2 + ng * E + D * (c + 1) + 1 + k_top
                for h in HS:
                    lam = 2.0**(40 - h)
                    if (lam + 4 * sqrt(lam)) / m > 0.15:      # outside the range the count was checked in
                        continue
                    tot = float((PMF[h] * 2.0**lc).sum())
                    if tot <= 0:
                        continue
                    bits = -log2(tot)
                    z = max(0.0, 128 + MARGIN - bits)
                    if z > 22:
                        continue
                    sg = build + 2.0**z + S.C_MSG
                    if sg <= budget:
                        by_h[h].append((size, sg, sv, ('RING', m, D, c, g, E, round(z, 2), round(bits, 2),
                                                        round(log2(m) + D + ng * log2(N), 1))))
    best = {}
    for h in HS:
        tw, wc = S2.ht_options(h, budget)
        wc = S2.pareto(wc)
        opts = S2.pareto(by_h[h])
        for dd in (2, 3):
            sub = [o for o in wc if o[3][2] == dd]
            for cap_name, cap in (('verify <= BIP', base['sv']), ('any verify', None)):
                r = S.best_pair(sub, opts, budget, cap)
                if r:
                    print(f'   {dd}-layer h={h} [{cap_name}] {r[0]} B sign {r[1]/base["sg"]:.2f}x verify {r[2]/base["sv"]:.2f}x {r[3]} {r[4]}', file=sys.stderr, flush=True)
        for cap_name, cap in (('verify <= BIP', base['sv']), ('any verify', None)):
            r = S.best_pair(wc, opts, budget, cap)
            if r:
                print(f'h={h} [{cap_name}] {r[0]} B sign {r[1]/base["sg"]:.2f}x verify {r[2]/base["sv"]:.2f}x {r[3]} {r[4]}', file=sys.stderr, flush=True)
                if cap_name not in best or r[:2] < best[cap_name][:2]:
                    best[cap_name] = r
    print(f"BIP: {base['size']+1} B, sign {base['sg']:,}, verify {base['sv']:,}; budget {factor}x; margin {MARGIN} bits")
    for cap_name, r in best.items():
        print(f"=== ring bottom key, {cap_name} ===\n   size {r[0]} B  sign {r[1]/base['sg']:.2f}x  verify {r[2]/base['sv']:.2f}x ({r[2]:,} C)"
              f"\n   hypertree {r[3]}\n   bottom key {r[4]}  (m, layers, chain, group, sum, retry bits, bits before retry, first-use bits)")

if __name__ == '__main__':
    main()
