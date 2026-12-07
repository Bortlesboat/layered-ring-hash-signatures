#!/usr/bin/env python3
"""Layer-by-layer calculation of the ring scheme's coverage probability C(q).

C(q): chance that a uniformly random target (start node, branch bits, depth pattern) can be
signed from what q independent earlier signatures in the same bottom key revealed.

Model.  Relative to the target's route, an earlier signature is at each layer either ON the
route or not.  From ON it takes the target's branch with probability 1/2 (revealing the
target's sibling at its own depth) or the other branch (it then sits on the target's
sibling, which becomes fully computable).  A signature that is not on the route lands on the
route's next node with probability 1/(2m) per layer and on the sibling with probability
1/(2m).  A target is covered when, at every layer, its sibling is fully computable or some
signature taking the same step revealed it at least as deep as the target needs; the bottom
secret must have been revealed deep enough by a signature that ends on the route; and some
signature must start at the target's start node or its top-tree neighbour.

Approximations (large ring): positions of signatures off the route are treated as uniform
and independent per layer; a value computable only by combining two signatures that both
miss the route's nodes is treated as an independent event with a stationary probability
(pc = tau * tau in _weights); at most NMAX signatures are tracked on the route at once.
Depth patterns are exact: every signature and the target use a uniform fixed-sum codeword
per group of g positions.
"""
import sys
from functools import lru_cache
from math import comb, log2

import numpy as np
from scipy import sparse


class RingExact:
    def __init__(self, m, c, g, E, nmax=2, shared=False):
        """shared: one chain per node feeding both parents.  A stray signature that passes the
        sibling's other parent then also reveals the sibling, at its own depth."""
        self.m, self.c, self.g, self.E, self.nmax, self.shared = m, c, g, E, nmax, shared
        cnt = [[0] * (E + 1) for _ in range(g + 1)]
        cnt[0][0] = 1
        for r in range(1, g + 1):
            for s in range(E + 1):
                cnt[r][s] = sum(cnt[r - 1][s - e] for e in range(min(c, s) + 1))
        self.cnt, self.N = cnt, cnt[g][E]
        # states: (target partial sum, sorted partial sums of the signatures on the route)
        self.states, self.index = [], {}

        def gen(n, lo, cur):
            if len(cur) == n:
                yield tuple(cur)
                return
            for s in range(lo, E + 1):
                yield from gen(n, s, cur + [s])
        for n in range(nmax + 1):
            for sums in gen(n, 0, []):
                for st in range(E + 1):
                    self.index[(st, sums)] = len(self.states)
                    self.states.append((st, sums))
        self.S = len(self.states)
        self.n_of = np.array([len(s[1]) for s in self.states])
        self.start = [self.index[(0, (0,) * n)] for n in range(nmax + 1)]
        self._build()

    def _draw(self, r, s):
        """[(depth, prob)] for the next coordinate of a codeword with r coordinates left
        (this one included) and partial sum s."""
        tot = self.cnt[r][self.E - s]
        if tot == 0:
            return []
        return [(d, self.cnt[r - 1][self.E - s - d] / tot)
                for d in range(min(self.c, self.E - s) + 1) if self.cnt[r - 1][self.E - s - d]]

    def _on_outcomes(self, r, sums, step):
        """Distribution over (deepest same-step reveal or -1, anyone left the route,
        new sums of those still on the route)."""
        out = {}

        def rec(i, p, mx, ex, new):
            if i == len(sums):
                key = (mx, ex, tuple(sorted(new)))
                out[key] = out.get(key, 0.0) + p
                return
            for d, pd in self._draw(r, sums[i]):
                if step:
                    rec(i + 1, p * pd * 0.5, max(mx, d), ex, new + [sums[i] + d])   # same step
                    rec(i + 1, p * pd * 0.5, mx, True, new)                          # leaves
                else:
                    rec(i + 1, p * pd, max(mx, d), ex, new + [sums[i] + d])
        rec(0, 1.0, -1, False, [])
        return out

    def _build(self):
        g, E, N, cnt, nmax, c = self.g, self.E, self.N, self.cnt, self.nmax, self.c
        # A0[u][j][pd+1]: no stray sits on the sibling; pd = deepest stray reveal of the sibling
        # through its other parent (-1 none; only used with shared chains).
        # A1[u][j]: a stray sits on the sibling.  j = strays joining the route at the next layer.
        npd = c + 2 if self.shared else 1
        self.npd = npd
        self.A0 = [[[None] * npd for _ in (0, 1)] for _ in range(g)]
        self.A1 = [[None, None] for _ in range(g)]
        self.Bot = None
        for u in range(g):
            r = g - u
            last = (u == g - 1)
            pre = [cnt[u + 1][s] * cnt[g - u - 1][E - s] / N for s in range(E + 1)]
            acc = {}                                 # (row, col, least pd index needed) -> prob, for j = 0
            bot = np.zeros(self.S)
            for si, (st, sums) in enumerate(self.states):
                tdraw = self._draw(r, st)
                if not tdraw:
                    continue
                for (mx, ex, new), p_on in self._on_outcomes(r, sums, True).items():
                    for e, pe in tdraw:
                        need = 0 if (ex or mx >= e) else e + 1    # pd index -> depth pd - 1
                        ti = self.start[len(new)] if last else self.index[(st + e, new)]
                        key = (si, ti, need)
                        acc[key] = acc.get(key, 0.0) + p_on * pe
                if last:                                    # bottom position variant
                    for (mx, ex, new), p_on in self._on_outcomes(r, sums, False).items():
                        for e, pe in tdraw:
                            if mx >= e:
                                bot[si] += p_on * pe
            # one more signature joins the route at the next layer: add its partial sum
            jr, jc, jv = [], [], []
            for ti, (st2, sums2) in enumerate(self.states):
                if len(sums2) + 1 > nmax:
                    continue
                if last:
                    if ti == self.start[len(sums2)]:
                        jr.append(ti); jc.append(self.start[len(sums2) + 1]); jv.append(1.0)
                else:
                    for s2 in range(E + 1):
                        if pre[s2]:
                            jr.append(ti); jc.append(self.index[(st2, tuple(sorted(sums2 + (s2,))))]); jv.append(pre[s2])
            join = sparse.csr_matrix((jv, (jr, jc)), shape=(self.S, self.S))
            keys = np.array(list(acc.keys()), dtype=np.int64).reshape(-1, 3)
            vals = np.array(list(acc.values()))
            rows, cols, needs = keys[:, 0], keys[:, 1], keys[:, 2]
            mk = lambda ok: sparse.csr_matrix((vals[ok], (rows[ok], cols[ok])), shape=(self.S, self.S))
            base1 = mk(np.ones(len(vals), bool))
            self.A1[u][0], self.A1[u][1] = base1, base1 @ join
            for pd in range(npd):
                b0 = mk(needs <= pd)
                self.A0[u][0][pd], self.A0[u][1][pd] = b0, b0 @ join
            if last:
                self.Bot = bot
        # marginal distribution of one codeword coordinate, as a cdf
        pm = [cnt[g - 1][E - d] / N if d <= E else 0.0 for d in range(c + 1)]
        self.Fd = np.cumsum(pm)

    def _weights(self, q, m=None):
        """Probabilities of the stray-signature events at one layer, per state.
        Returns w1[j][state] (a stray sits on the sibling) and w0[j][pd][state]."""
        mm = m or self.m
        a = 1.0 / (2 * mm)
        b = a if self.shared else 0.0            # stray passes the sibling's other parent, away from it
        npd = self.npd
        # chance the sibling is computable without any signature passing through it: both of
        # its children "touched" (raw value known, or, with shared chains, chain revealed).
        x = 1 - (1 - 1.0 / mm)**q
        rho = x
        for _ in range(60):
            tau = 1 - (1 - rho) * (1 - x) if self.shared else rho
            rho = 1 - (1 - x) * (1 - tau * tau)
        tau = 1 - (1 - rho) * (1 - x) if self.shared else rho
        pc = tau * tau
        w1 = [np.zeros(self.S), np.zeros(self.S)]
        w0 = [[np.zeros(self.S) for _ in range(npd)] for _ in (0, 1)]
        for n in range(self.nmax + 1):
            k = q - n
            if k < 0:
                continue
            sel = self.n_of == n
            for j in (0, 1):
                if j > k:
                    continue
                base = comb(k, j) * a**j
                kk = k - j
                nosib = (1 - 2 * a)**kk * (1 - pc)
                w1[j][sel] = base * ((1 - a)**kk - nosib)
                none = (1 - 2 * a - b)**kk * (1 - pc)
                w0[j][0][sel] = base * none
                prev = none
                for pd in range(1, npd):          # deepest stray reveal equals depth pd - 1
                    cur = (1 - 2 * a - b + b * self.Fd[pd - 1])**kk * (1 - pc)
                    w0[j][pd][sel] = base * (cur - prev)
                    prev = cur
        return w1, w0

    def kernels(self, q, m=None):
        """K[n_in][n_out] for an interior group; kb[n_in] for the last group (ends at the
        bottom secret)."""
        w1, w0 = self._weights(q, m)
        nmax, g = self.nmax, self.g
        V = np.zeros((nmax + 1, self.S))
        for n in range(nmax + 1):
            V[n, self.start[n]] = 1.0
        kb = None
        for u in range(g):
            if u == g - 1:
                kb = V @ self.Bot
            nxt = np.zeros_like(V)
            for j in (0, 1):
                nxt += (self.A1[u][j].T @ (V * w1[j]).T).T
                for pd in range(self.npd):
                    nxt += (self.A0[u][j][pd].T @ (V * w0[j][pd]).T).T
            V = nxt
        K = V[:, self.start]
        return K, kb

    def coverage(self, q, groups, m=None):
        """{number of groups: C(q)} for each group count in `groups` (D + 1 = groups * g)."""
        m, nmax = m or self.m, self.nmax
        K, kb = self.kernels(q, m)
        init = np.zeros(nmax + 1)
        for n in range(min(nmax, q) + 1):
            pn = comb(q, n) * (1 / m)**n * (1 - 1 / m)**(q - n)
            init[n] = pn * (1.0 if n else 1 - (1 - 1 / (m - 1))**q)
        out, v = {}, init.copy()
        for ng in range(1, max(groups) + 1):
            if ng in groups:
                out[ng] = float(v @ kb)
            v = v @ K
        return out

    def coverage_batch(self, cases, groups, chunk=32):
        """Coverage for ordered (q, width) cases, sharing sparse-matrix traversal.

        Chunking bounds dense working arrays; the estimate targets 8 MiB per
        chunk, not total process RSS (model construction can dominate memory).
        The scalar path remains available for comparison and large states.
        Floating-point summation order may differ from coverage().
        """
        if chunk < 1:
            raise ValueError("chunk must be positive")
        groups = set(groups)
        cases = list(cases)
        if not groups:
            raise ValueError("groups must not be empty")
        # Weights (including stacked copies), V/nxt and multiply temporaries.
        bytes_per_case = 8 * self.S * (4 * (1 + self.npd) + 6 * (self.nmax + 1))
        chunk = min(chunk, max(1, (8 * 1024 * 1024) // bytes_per_case))
        if chunk == 1:
            return [self.coverage(q, groups, m) for q, m in cases]
        out = []
        for off in range(0, len(cases), chunk):
            current = cases[off:off + chunk]
            B, N = len(current), self.nmax + 1
            weights = [self._weights(q, m) for q, m in current]
            w1 = np.stack([w[0] for w in weights])
            w0 = np.stack([w[1] for w in weights])
            del weights
            # Flatten case and starting-state axes for each sparse multiply.
            V = np.zeros((B, N, self.S))
            for n in range(N):
                V[:, n, self.start[n]] = 1.0
            for u in range(self.g):
                if u == self.g - 1:
                    kb = V @ self.Bot
                nxt = np.zeros_like(V)
                for j in (0, 1):
                    W = (V * w1[:, j, None, :]).reshape(B * N, self.S)
                    nxt += (self.A1[u][j].T @ W.T).T.reshape(B, N, self.S)
                    for pd in range(self.npd):
                        W = (V * w0[:, j, pd, None, :]).reshape(B * N, self.S)
                        nxt += (self.A0[u][j][pd].T @ W.T).T.reshape(B, N, self.S)
                V = nxt
            K = V[:, :, self.start]
            v = np.zeros((B, N))
            for i, (q, m) in enumerate(current):
                for n in range(min(self.nmax, q) + 1):
                    pn = comb(q, n) * (1 / m)**n * (1 - 1 / m)**(q - n)
                    v[i, n] = pn * (1.0 if n else 1 - (1 - 1 / (m - 1))**q)
            result = [{} for _ in current]
            for ng in range(1, max(groups) + 1):
                if ng in groups:
                    values = np.einsum('bi,bi->b', v, kb)
                    for i, value in enumerate(values):
                        result[i][ng] = float(value)
                v = np.einsum('bi,bij->bj', v, K)
            out.extend(result)
        return out


if __name__ == '__main__':
    X = RingExact(1019, 4, 6, 6)
    print('states', X.S)
    for q in (1, 2, 3, 4, 6, 8, 12, 16, 24):
        print(q, round(-log2(X.coverage(q, {8})[8]), 2))
