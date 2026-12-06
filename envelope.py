#!/usr/bin/env python3
"""Back-of-envelope estimate of the ring's coverage, as a sanity check on ring_exact.py.

Picture: a forged target must start where an earlier signature started and follow its route
at every layer.  Inside a block the fixed-sum rule means one signature on the route opens
only its own depth pattern, so the cheap targets are the ones whose route is shared by a
*bundle* of k >= 2 signatures: the forger takes the deepest reveal at each layer.

Bundle estimate (closed form, counts only signatures that share the target's whole route):

    C(q)  >=  sum_k  binom(q, k) * (1 / (m 2^D))^k * (M_k / N)^(blocks)

    N    depth patterns per block
    M_k  mean number of patterns that are coordinate-wise <= the maximum of k random patterns
         (M_1 = 1)

It ignores every other source of help: signatures that join or leave part-way, a sibling that
becomes computable because a signature sits on it, reveals through the sibling's other parent,
and the top-tree neighbour.  All of those only add coverage, so the bundle estimate is an
upper limit on the security in bits and the layer-by-layer count must come out below it.
"""
import sys
from math import comb, log2

import numpy as np


def codewords(c, g, E):
    out = []

    def rec(pre, left):
        r = g - len(pre)
        if r == 0:
            if left == 0:
                out.append(pre)
            return
        for e in range(min(c, left) + 1):
            if left - e <= (r - 1) * c:
                rec(pre + (e,), left - e)
    rec((), E)
    return np.array(out, dtype=np.int64)


def count_under(bounds, c, E):
    """Rows of `bounds` are per-coordinate caps; returns, per row, the number of patterns with
    every coordinate <= its cap and sum E."""
    arr = np.zeros((len(bounds), E + 1))
    arr[:, 0] = 1.0
    for i in range(bounds.shape[1]):
        new = np.zeros_like(arr)
        for e in range(c + 1):
            ok = (bounds[:, i] >= e)[:, None]
            new[:, e:] += arr[:, :E + 1 - e] * ok
        arr = new
    return arr[:, E]


def dominated_mean(c, g, E, k, samples=200000, seed=1):
    """M_k: mean number of patterns under the coordinate-wise maximum of k random patterns."""
    W = codewords(c, g, E)
    if k == 1:
        return 1.0
    rng = np.random.default_rng(seed)
    if len(W) ** k <= samples:                      # exact
        idx = np.stack(np.meshgrid(*[np.arange(len(W))] * k, indexing='ij'), -1).reshape(-1, k)
    else:
        idx = rng.integers(len(W), size=(samples, k))
    return float(count_under(W[idx].max(axis=1), c, E).mean())


def bundle_terms(m, D, c, g, E, q, kmax=5, M=None):
    """log2 of each bundle size's contribution to C(q)."""
    N = len(codewords(c, g, E))
    ng = (D + 1) // g
    M = M or {k: dominated_mean(c, g, E, k) for k in range(1, kmax + 1)}
    out = {}
    for k in range(1, min(q, kmax) + 1):
        out[k] = log2(comb(q, k)) - k * (log2(m) + D) + ng * (log2(M[k]) - log2(N))
    return out


def bundle_bits(m, D, c, g, E, q, kmax=5, M=None):
    t = bundle_terms(m, D, c, g, E, q, kmax, M)
    return -log2(sum(2.0 ** v for v in t.values()))


# ---------------------------------------------------------------- block estimate
#
# The count shows that whole-route bundles are not the cheap histories.  Three things matter
# at least as much, and all of them fit in one block of g layers:
#   * a signature that LEAVES the route sits on the sibling and frees that layer outright;
#   * another signature JOINS the route part-way (chance 1/(2m) per signature per layer);
#   * a signature off the route frees one layer (it sits on the sibling) or reveals the
#     sibling's shared chain through its other parent.
# The estimate below writes those events out by hand for one block: every way the signatures
# on the route can leave, at most one join per block (first order in q/m), full depth patterns
# drawn at random, and at most kmax signatures on the route.  Help from signatures off the
# route is independent from layer to layer, so it is folded into the pattern count exactly.
# It shares no code with ring_exact.py: no partial sums, no transfer matrices over layers, and
# no term for a sibling computable from two known children.

def count_under_soft(bounds, soft, c, E):
    """As count_under, but a depth e above the cap at coordinate i still counts with weight
    soft[i][e] (the chance that a signature off the route supplies it)."""
    arr = np.zeros((len(bounds), E + 1))
    arr[:, 0] = 1.0
    for i in range(bounds.shape[1]):
        new = np.zeros_like(arr)
        for e in range(c + 1):
            w = np.where(bounds[:, i] >= e, 1.0, soft[i][e])[:, None]
            new[:, e:] += arr[:, :E + 1 - e] * w
        arr = new
    return arr[:, E]


def block_kernel(m, c, g, E, q, kmax=3, last=False, samples=3000, seed=7, shared=True,
                 use=('leave', 'join', 'free', 'reveal')):
    """K[k][k2]: chance that a block is covered and k2 signatures are on the route at its end,
    given k on the route at its start.  In the last block coordinate g is the bottom secret."""
    W = codewords(c, g, E)
    N = len(W)
    rng = np.random.default_rng(seed)
    cw = W[rng.integers(N, size=(samples, kmax + 1))]          # [sample, signature, coordinate]
    steps = g - 1 if last else g                               # coordinates that have a step
    a = 1.0 / (2 * m)
    marg = np.bincount(W[:, 0], minlength=c + 1) / N           # law of one coordinate
    tail = marg[::-1].cumsum()[::-1]                           # P(depth >= e)
    K = np.zeros((kmax + 1, kmax + 2))

    def soft_for(strays):
        f = a if 'free' in use else 0.0
        r = a if ('reveal' in use and shared) else 0.0
        row = [1 - (1 - f - r * tail[e]) ** strays for e in range(c + 1)]
        return [row if i < steps else [0.0] * (c + 1) for i in range(g)]

    def exits(first):
        """(coordinate where it leaves or None, probability) for a signature present from
        coordinate `first` (1-based)."""
        out, p = [], 1.0
        for d in range(first, steps + 1):
            if 'leave' in use:
                out.append((d, p / 2))
            p /= 2
        out.append((None, p))
        return out

    def add(bounds, first, d, depths):
        stop = g if d is None else d - 1
        if stop >= first:
            seg = slice(first - 1, stop)
            bounds[:, seg] = np.maximum(bounds[:, seg], depths[:, seg])
        if d is not None:
            bounds[:, d - 1] = c

    def scripts(k, j, bounds, p, stay):
        if j == k:
            yield bounds, p, stay
            return
        for d, pd in exits(1):
            b = bounds.copy()
            add(b, 1, d, cw[:, j])
            yield from scripts(k, j + 1, b, p * pd, stay + (d is None))

    for k in range(1, kmax + 1):
        strays = max(q - k, 0)
        soft = soft_for(strays)
        frac = lambda b: count_under_soft(b, soft, c, E).mean() / N
        join = 'join' in use and strays > 0
        p_none = (1 - a) ** (strays * steps) if join else 1.0
        p_one = strays * a * (1 - a) ** (strays * steps - 1) if join else 0.0
        for bounds, p, stay in scripts(k, 0, np.full((samples, g), -1), 1.0, 0):
            K[k, stay] += p * p_none * frac(bounds)
            for i in range(1, steps + 1) if join else ():       # one join, at layer i
                for d, pd in (exits(i + 1) if i < g else [(None, 1.0)]):
                    b = bounds.copy()
                    if i < g:
                        add(b, i + 1, d, cw[:, kmax])
                    K[k, stay + (d is None)] += p * p_one * pd * frac(b)
    return K[:, :kmax + 1]                                     # more than kmax on the route: dropped


def block_estimate(m, D, c, g, E, q, kmax=3, **kw):
    """(C(q), interior block kernel).  States are 0..kmax signatures on the route; a route with
    nobody on it at a block boundary is counted as lost."""
    ng = (D + 1) // g
    K = block_kernel(m, c, g, E, q, kmax, last=False, **kw)
    Kb = block_kernel(m, c, g, E, q, kmax, last=True, **kw)
    v = np.array([comb(q, k) * m ** -float(k) * (1 - 1 / m) ** (q - k) if 0 < k <= q else 0.0
                  for k in range(kmax + 1)])
    for _ in range(ng - 1):
        v = v @ K
    return float((v @ Kb).sum()), K


# ---------------------------------------------------------------- the quick version
#
# Per block, with x = q / (2m) the chance per layer that some other signature lands on a given
# node, the kernel is linear to first order:  K(x) = A + x B.
#   A: what the signatures already on the route do by themselves (stay together, or one leaves
#      and frees a layer);
#   B: one outside event in the block (a join, a freed layer, a reveal through the other parent).
# A and B depend only on the depth code (c, g, E), so they are computed once (a few seconds)
# and every later estimate is a small matrix power:
#
#     C(q)  ~  [q/m, (q/m)^2 / 2]  .  K(x)^(blocks - 1)  .  K_last(x)

_AB = {}


def quick_tables(c, g, E, kmax=2, samples=20000):
    key = (c, g, E, kmax)
    if key not in _AB:
        out = []
        for last in (False, True):
            A = block_kernel(10**9, c, g, E, 0, kmax, last, samples)
            x0 = 1e-6
            B = (block_kernel(10**9, c, g, E, int(2e9 * x0), kmax, last, samples) - A) / x0
            out.append((A[1:, 1:], B[1:, 1:]))
        _AB[key] = out
    return _AB[key]


def quick_bits(m, D, c, g, E, q, kmax=2):
    """Security in bits against a target after q signatures under one bottom key."""
    (A, B), (Al, Bl) = quick_tables(c, g, E, kmax)
    x = max(q - 1, 0) / (2 * m)          # the others; one signature is the one being followed
    v = np.array([comb(q, k) / float(m) ** k if k <= q else 0.0 for k in range(1, kmax + 1)])
    v = v @ np.linalg.matrix_power(A + x * B, (D + 1) // g - 1)
    return -log2(float((v @ (Al + x * Bl)).sum()))


if __name__ == '__main__':
    import time
    from ring_exact import RingExact
    sets = [('validation instance', 509, 11, 4, 6, 6, (2, 8, 24)),
            ('1x set', 1019, 44, 6, 5, 12, (1, 2, 4, 8, 16, 32)),
            ('8x set', 16381, 44, 4, 5, 8, (1, 2, 8, 32, 128, 256))]
    for name, m, D, c, g, E, qs in sets:
        N = len(codewords(c, g, E))
        ng = (D + 1) // g
        t = time.time()
        (A, B), _ = quick_tables(c, g, E)
        t_tab = time.time() - t
        print(f'## {name}: m={m} D={D} c={c} g={g} E={E}  N={N} ({log2(N):.2f} bits)')
        print(f'   block costs in bits ({t_tab:.1f}s to tabulate):  alone, exact match {-log2(A[0, 0]):.1f}'
              f'   pair stays {-log2(A[1, 1]):.1f}   pair, one leaves {-log2(A[1, 0]):.1f}'
              f'   join, per unit of q/2m {-log2(B[0, 1]):.1f}')
        X = RingExact(m, c, g, E, nmax=3, shared=True)
        for q in qs:
            t = time.time()
            est = quick_bits(m, D, c, g, E, q)
            ms = (time.time() - t) * 1e3
            cnt = -log2(X.coverage(q, {ng}, m)[ng])
            print(f'   q={q:4d}  quick {est:7.2f} ({ms:.2f} ms)   count, 3 tracked {cnt:7.2f}'
                  f'   whole-route bundles only {bundle_bits(m, D, c, g, E, q, kmax=2, M={1: 1.0, 2: A[1, 1] * N * 4.0 ** g}):7.2f}',
                  flush=True)
