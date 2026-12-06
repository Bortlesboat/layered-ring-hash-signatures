import sys
from collections import Counter
def measure(p, lam, kmax=40):
    X = [pow(lam, i, p) for i in range(kmax)]
    full = (1 << p) - 1
    rot = lambda S, x: ((S << x) | (S >> (p - x))) & full
    # L: layers before two routes from one node can land on the same node
    S, L = 1, 0
    for k in range(kmax):
        T = rot(S, X[k])
        if S & T: break
        S |= T; L += 1
    # J: layers before a signature one offset away from the route can be one offset away again
    R = (1 << X[0]) | (1 << (p - X[0])); J = None
    for j in range(1, kmax):
        x = X[j - 1]
        R = (R | rot(R, x) | rot(R, p - x)) & ~1          # distance 0 means it joined the route
        if (R >> X[j]) & 1 or (R >> (p - X[j])) & 1:
            J = j; break
    return L, J
for p in (1019, 2029):
    res = {lam: measure(p, lam) for lam in range(2, p - 1)}
    print(f'p={p}: doubling {res[2]}, tripling {res[3]}, x5 {res[5]}')
    print('  collision-free layers L, count of multipliers:', sorted(Counter(v[0] for v in res.values()).items()))
    print('  neighbour-free layers J, count of multipliers:', sorted(Counter(v[1] for v in res.values()).items()))
    best = sorted(res.items(), key=lambda kv: (-min(kv[1]), -sum(kv[1])))[:8]
    print('  best by min(L, J):', best)
    Lmax = max(v[0] for v in res.values())
    print('  multipliers with the longest collision-free run:', [(l, v) for l, v in res.items() if v[0] == Lmax][:12])
