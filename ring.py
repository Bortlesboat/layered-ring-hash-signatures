#!/usr/bin/env python3
"""Layered-ring few-time signature: exact forgeable-target count for a given history.

Scheme (forward-computation model, as in the BGS paper's coverage experiment):
  * layers 0..D, each a ring of m nodes, m odd (an odd prime in the paper);
  * bottom node (D, j) = H(end of a c-step chain from secret s_j);
  * node (i, j) = H(chain end of child (i+1, j), chain end of child (i+1, j + X_i));
    with shared=True (the paper's choice) each node has ONE c-step chain whose end feeds
    both parents; with shared=False every child->parent edge has its own chain;
  * offsets halve each layer, X_i = 2^-i mod m (an explicit list can be passed instead,
    for experiments with other schedules);
  * a plain Merkle tree over layer 0 (padded to 2^k with public dummy leaves) gives the
    public value.
A signature picks a start node and one branch bit per layer.  At each layer it reveals the
sibling's chain value at a chosen depth e (0..c, the number of steps left to the chain
end), and at the bottom the secret chain at a chosen depth, plus the top-tree siblings.
The D+1 depths are split into consecutive groups of g; each group must sum to E.

covered(sigs) returns how many of the m * 2^D * N^(groups) possible targets could be
signed using only values computable forwards from what the signatures in `sigs` revealed.
"""
import random
from math import log2


class Ring:
    def __init__(self, m, D, c, g, E, offsets=None, shared=False):
        """m nodes per layer (any size; the top tree is padded to a power of two with
        public dummy leaves).  offsets None: halving, X_i = 2^-i mod m; or an explicit list."""
        # shared: one chain per node, its end feeding both parents (else one chain per edge)
        self.shared = shared
        assert (D + 1) % g == 0 and 0 <= E <= g * c
        k = (m - 1).bit_length()
        self.k, self.m, self.D, self.c, self.g, self.E = k, m, D, c, g, E
        self.ng = (D + 1) // g
        if offsets is None:
            assert m % 2, 'halving offsets need an odd width'
            offsets = [pow((m + 1) // 2, i, m) for i in range(D)]
        self.X = list(offsets)
        self.pad = set(range(m, 1 << k))
        assert len(self.X) == D and all(x % self.m for x in self.X)
        # cnt[r][s]: ways for r depths in 0..c to sum to s
        cnt = [[0] * (E + 1) for _ in range(g + 1)]
        cnt[0][0] = 1
        for r in range(1, g + 1):
            for s in range(E + 1):
                cnt[r][s] = sum(cnt[r - 1][s - e] for e in range(min(c, s) + 1))
        self.cnt = cnt
        self.N = cnt[g][E]
        self.total = self.m * (1 << D) * self.N ** self.ng
        self.first_use_bits = log2(self.total)
        self.values = k + D + 1                       # hash values in a signature

    def build_cost(self):
        """Hash calls to regenerate the whole structure (as the BGS paper counts them)."""
        m, D, c = self.m, self.D, self.c
        return m * (c + 2) + D * m * ((c if self.shared else 2 * c) + 1) + (m - 1)

    def _codeword(self, rng):
        out, s = [], self.E
        for r in range(self.g, 0, -1):
            x = rng.randrange(self.cnt[r][s])
            for e in range(min(self.c, s) + 1):
                w = self.cnt[r - 1][s - e]
                if x < w:
                    break
                x -= w
            out.append(e)
            s -= e
        return out

    def sample(self, rng):
        """One uniformly random signature: (path nodes, branch bits, depths)."""
        m = self.m
        j = rng.randrange(m)
        path, bits = [j], []
        for i in range(self.D):
            b = rng.getrandbits(1)
            bits.append(b)
            j = (j + b * self.X[i]) % m
            path.append(j)
        dep = []
        for _ in range(self.ng):
            dep.extend(self._codeword(rng))
        return path, bits, dep

    def covered(self, sigs):
        m, D, c, g, E, X, k = self.m, self.D, self.c, self.g, self.E, self.X, self.k
        edge = [dict() for _ in range(D)]             # (parent, side) -> deepest reveal
        bottom = {}
        onpath = [set() for _ in range(D + 1)]
        sh = self.shared

        def ek(i, j, side):                      # which chain a sibling reveal sits on
            return ((j + side * X[i]) % m) if sh else (j, side)
        for path, bits, dep in sigs:
            for i in range(D):
                onpath[i].add(path[i])
                key = ek(i, path[i], 1 - bits[i])
                if edge[i].get(key, -1) < dep[i]:
                    edge[i][key] = dep[i]
            onpath[D].add(path[D])
            if bottom.get(path[D], -1) < dep[D]:
                bottom[path[D]] = dep[D]
        # nodes whose raw value is computable
        known = [None] * (D + 1)
        known[D] = set(onpath[D])
        for i in range(D - 1, -1, -1):
            kn, below, x, ed = set(onpath[i]), known[i + 1], X[i], edge[i]
            for ch in (below | ed.keys() if sh else below):
                for j in (ch, (ch - x) % m):
                    if j not in kn and (j in below or ek(i, j, 0) in ed) \
                            and (((j + x) % m) in below or ek(i, j, 1) in ed):
                        kn.add(j)
            known[i] = kn
        # count covered suffixes, bottom-up; arr[s] = ways with current-group depth sum s
        cur = {}
        for j, a in bottom.items():
            arr = [0] * (E + 1)
            for e in range(min(a, E) + 1):
                arr[e] = 1
            cur[j] = arr
        if D % g == 0:
            cur = {j: [a[E]] + [0] * E for j, a in cur.items() if a[E]}
        for p in range(D - 1, -1, -1):
            x, ed, below, new = X[p], edge[p], known[p + 1], {}
            for ch, arr in cur.items():
                for b in (0, 1):
                    j = ch if b == 0 else (ch - x) % m
                    sib = (j + x) % m if b == 0 else j
                    a = c if sib in below else ed.get(ek(p, j, 1 - b), -1)
                    if a < 0:
                        continue
                    tgt = new.get(j)
                    if tgt is None:
                        tgt = new[j] = [0] * (E + 1)
                    for s, v in enumerate(arr):
                        if v:
                            for e in range(min(a, E - s) + 1):
                                tgt[s + e] += v
            cur = new
            if p % g == 0:
                cur = {j: [a[E]] + [0] * E for j, a in cur.items() if a[E]}
        if not cur:
            return 0
        # top tree: which start nodes have all their siblings computable
        kn = [set() for _ in range(k + 1)]
        kn[0] = set(known[0]) | self.pad
        for path, _, _ in sigs:
            for l in range(k):
                kn[l].add((path[0] >> l) ^ 1)
        for l in range(k):
            for idx in list(kn[l]):
                if (idx ^ 1) in kn[l]:
                    kn[l + 1].add(idx >> 1)
        return sum(a[0] for j, a in cur.items()
                   if all(((j >> l) ^ 1) in kn[l] for l in range(k)))


def brute_force(R, sigs):
    """Independent check: explicit closure over every value, then enumerate all targets."""
    import itertools
    m, D, c, g, E, X, k, sh = R.m, R.D, R.c, R.g, R.E, R.X, R.k, R.shared

    def ek(i, j, side):
        return ('chain', i, (j + side * X[i]) % m) if sh else ('edge', i, j, side)
    K = set(('top', 0, idx) for idx in R.pad)
    for path, bits, dep in sigs:
        K.add(('sec', path[D], c - dep[D]))
        for i in range(D):
            K.add(ek(i, path[i], 1 - bits[i]) + (c - dep[i],))
        for l in range(k):
            K.add(('top', l, (path[0] >> l) ^ 1))
    while True:
        before = len(K)
        for v in list(K):
            if v[0] == 'sec':
                K.add(('sec', v[1], v[2] + 1) if v[2] < c else ('node', D, v[1]))
            elif v[0] in ('edge', 'chain'):
                if v[-1] < c:
                    K.add(v[:-1] + (v[-1] + 1,))
            elif v[0] == 'node':
                _, i, j = v
                if i > 0:                       # raw value starts the chain(s) into its parents
                    K.add(ek(i - 1, j, 0) + (0,))
                    K.add(ek(i - 1, (j - X[i - 1]) % m, 1) + (0,))
                else:
                    K.add(('top', 0, j))
            elif v[0] == 'top':
                _, l, idx = v
                if l < k and ('top', l, idx ^ 1) in K:
                    K.add(('top', l + 1, idx >> 1))
        for i in range(D):
            for j in range(m):
                if ek(i, j, 0) + (c,) in K and ek(i, j, 1) + (c,) in K:
                    K.add(('node', i, j))
        if len(K) == before:
            break
    words = [w for w in itertools.product(range(c + 1), repeat=g) if sum(w) == E]
    count = 0
    for j0 in range(m):
        if not all(('top', l, (j0 >> l) ^ 1) in K for l in range(k)):
            continue
        for bits in itertools.product((0, 1), repeat=D):
            path = [j0]
            for i in range(D):
                path.append((path[-1] + bits[i] * X[i]) % m)
            for ws in itertools.product(words, repeat=R.ng):
                dep = [e for w in ws for e in w]
                if ('sec', path[D], c - dep[D]) in K and all(
                        ek(i, path[i], 1 - bits[i]) + (c - dep[i],) in K for i in range(D)):
                    count += 1
    return count


if __name__ == '__main__':
    rng = random.Random(1)
    checked = 0
    for (m, D, c, g, E, offs) in [(5, 3, 2, 2, 2, None), (5, 5, 1, 3, 1, None), (7, 3, 2, 4, 3, None),
                                  (7, 5, 1, 2, 1, [1, 3, 5, 6, 3]), (5, 3, 3, 4, 5, [1, 3, 1]),
                                  (7, 5, 2, 3, 2, None), (3, 3, 2, 2, 2, None), (11, 5, 1, 3, 1, None),
                                  (13, 3, 2, 4, 3, None), (5, 5, 2, 3, 3, None)]:
      for shared in (False, True):
        R = Ring(m, D, c, g, E, offs, shared)
        for q in (1, 2, 3, 4, 6, 9, 14):
            for _ in range(8):
                sigs = [R.sample(rng) for _ in range(q)]
                a, b = R.covered(sigs), brute_force(R, sigs)
                assert a == b, (m, D, c, g, E, shared, q, a, b)
                assert q != 1 or a == 1 or shared   # tiny shared rings wrap, so one signature can cover more
                checked += 1
    print('fast counter matches brute force on', checked, 'random histories')
