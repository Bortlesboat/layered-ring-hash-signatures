#!/usr/bin/env python3
"""Importance-sampled estimate of the ring scheme's per-attempt forgery probability.

Plain Monte Carlo fails here: the mean is carried by rare histories in which earlier
signatures happen to line up with the target's route.  So fix a random target route T,
draw each earlier signature from a mixture of (a) the true uniform distribution and
(b) walks steered to pass through T's nodes or its sibling nodes and, while on T, to keep
following it; reweight by the exact likelihood ratio.  The estimate is unbiased; the
mixture keeps every weight below 1/(1-pi).
"""
import sys, random, time
from math import log2
import multiprocessing
# fork, so that scripts calling estimate() at top level also work where the default is spawn
Pool = multiprocessing.get_context('fork').Pool
from ring import Ring

RHOS = (0.5, 0.8, 0.95, 0.995)


def route_count(R, sigs, tn, tb):
    """Depth patterns on route (tn nodes, tb bits) that the history lets a forger open."""
    m, D, c, g, E, X, k = R.m, R.D, R.c, R.g, R.E, R.X, R.k
    edge = [dict() for _ in range(D)]
    bottom_a = -1
    onpath = [set() for _ in range(D + 1)]
    for path, bits, dep in sigs:
        for i in range(D):
            onpath[i].add(path[i])
            key = (path[i], 1 - bits[i])
            if edge[i].get(key, -1) < dep[i]:
                edge[i][key] = dep[i]
        onpath[D].add(path[D])
        if path[D] == tn[D] and dep[D] > bottom_a:
            bottom_a = dep[D]
    if bottom_a < 0:
        return 0
    known = [None] * (D + 1)
    known[D] = onpath[D]
    for i in range(D - 1, -1, -1):
        kn, below, x, ed = set(onpath[i]), known[i + 1], X[i], edge[i]
        for ch in below:
            for j in (ch, (ch - x) % m):
                if j not in kn and (j in below or (j, 0) in ed) \
                        and (((j + x) % m) in below or (j, 1) in ed):
                    kn.add(j)
        known[i] = kn
    arr = [1 if e <= bottom_a else 0 for e in range(E + 1)]
    if D % g == 0:
        arr = [arr[E]] + [0] * E
    for p in range(D - 1, -1, -1):
        j, b, x = tn[p], tb[p], X[p]
        sib = (j + x) % m if b == 0 else j
        a = c if sib in known[p + 1] else edge[p].get((j, 1 - b), -1)
        if a < 0:
            return 0
        new = [0] * (E + 1)
        for s, v in enumerate(arr):
            if v:
                for e in range(min(a, E - s) + 1):
                    new[s + e] += v
        arr = new
        if p % g == 0:
            arr = [arr[E]] + [0] * E
    if not arr[0]:
        return 0
    kn = [set() for _ in range(k + 1)]
    kn[0] = set(known[0]) | R.pad
    for path, _, _ in sigs:
        for l in range(k):
            kn[l].add((path[0] >> l) ^ 1)
    for l in range(k):
        for idx in list(kn[l]):
            if (idx ^ 1) in kn[l]:
                kn[l + 1].add(idx >> 1)
    if all(((tn[0] >> l) ^ 1) in kn[l] for l in range(k)):
        return arr[0]
    return 0


def steered_sample(R, rng, tn, tb, ts, pi, alpha, beta):
    """One signature from the mixture, and its weight P/Q."""
    m, D, X = R.m, R.D, R.X
    if rng.random() >= pi:
        path, bits, dep = R.sample(rng)
    else:
        rho = RHOS[rng.randrange(len(RHOS))]
        if rng.random() < alpha:
            l = 0 if rng.random() < beta else rng.randrange(1, D + 1)
            node = tn[l]
        else:
            l = rng.randrange(1, D + 1)
            node = ts[l]
        path = [0] * (D + 1)
        bits = [0] * D
        path[l] = node
        for i in range(l - 1, -1, -1):
            b = rng.getrandbits(1)
            bits[i] = b
            path[i] = (path[i + 1] - b * X[i]) % m
        for i in range(l, D):
            if path[i] == tn[i]:
                b = tb[i] if rng.random() < rho else 1 - tb[i]
            else:
                b = rng.getrandbits(1)
            bits[i] = b
            path[i + 1] = (path[i] + b * X[i]) % m
        dep = []
        for _ in range(R.ng):
            dep.extend(R._codeword(rng))
    # density ratio R/P for this walk
    tot = 0.0
    lam_on = [beta] + [(1 - beta) / D] * D
    lam_sib = 1.0 / D
    for rho in RHOS:
        s2 = 1.0
        acc = 0.0
        # layer D can anchor too (empty suffix)
        if path[D] == tn[D]:
            acc += alpha * lam_on[D]
        if path[D] == ts[D]:
            acc += (1 - alpha) * lam_sib
        for i in range(D - 1, -1, -1):
            if path[i] == tn[i]:
                s2 *= 2 * rho if bits[i] == tb[i] else 2 * (1 - rho)
                acc += alpha * lam_on[i] * s2
            if i >= 1 and path[i] == ts[i]:
                acc += (1 - alpha) * lam_sib * s2
        tot += acc
    ratio = m * tot / len(RHOS)
    return (path, bits, dep), 1.0 / ((1 - pi) + pi * ratio)


def _run(args):
    params, q, n, seed, pi, alpha, beta = args
    R = Ring(*params)
    rng = random.Random(seed)
    D, X, m = R.D, R.X, R.m
    norm = float(R.N ** R.ng)
    vals = []
    for _ in range(n):
        tn = [rng.randrange(R.m)]
        tb = [rng.getrandbits(1) for _ in range(D)]
        ts = [-1]
        for i in range(D):
            tn.append((tn[i] + tb[i] * X[i]) % m)
            ts.append((tn[i] + (1 - tb[i]) * X[i]) % m)     # sibling node at layer i+1
        sigs, w = [], 1.0
        for _ in range(q):
            s, wi = steered_sample(R, rng, tn, tb, ts, pi, alpha, beta)
            sigs.append(s)
            w *= wi
        cnt = route_count(R, sigs, tn, tb)
        vals.append(w * cnt / norm if cnt else 0.0)
    return vals


def estimate(params, q, n, seed=0, pi=None, alpha=None, beta=0.35, procs=2):
    if pi is None:
        pi = 0.9 if q == 1 else 0.6
    if alpha is None:
        alpha = min(0.6, max(0.08, 2.0 / (q * pi)))
    with Pool(procs) as pool:
        parts = pool.map(_run, [(params, q, n // procs, seed * 1000 + i, pi, alpha, beta)
                                for i in range(procs)])
    vals = [v for p in parts for v in p]
    mean = sum(vals) / len(vals)
    halves = [sum(p) / len(p) for p in parts]
    srt = sorted(vals)
    top = sum(srt[-max(1, len(vals) // 1000):]) / sum(vals) if mean else 0
    return -log2(mean), [-log2(h) if h else float('inf') for h in halves], top


if __name__ == '__main__':
    # 1. toy scale: importance sampling against plain Monte Carlo (which converges here)
    import ring_mc
    toy = (13, 11, 2, 4, 4, None)
    R = Ring(*toy)
    print('toy first-use bits', round(R.first_use_bits, 3))
    for q in (1, 3, 6):
        a = ring_mc.estimate(toy, q, 200000)
        b = estimate(toy, q, 40000)
        print(f'q={q}: plain MC {a[0]:.3f} {[round(x,3) for x in a[1]]} | steered {b[0]:.3f} '
              f'{[round(x,3) for x in b[1]]} top0.1% {b[2]:.2f}')
