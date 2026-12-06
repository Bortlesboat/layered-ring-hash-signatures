import sys, time, json
from math import log2, exp, lgamma, log, log1p
from ring import Ring
import ring_is
import shrincs_search as S
M = S.M

QS = [1, 2, 3, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28]

def lpmf(h, q, Q=2**40):
    return sum(log(Q - i) for i in range(q)) - lgamma(q + 1) - h * q * log(2) + (Q - q) * log1p(-2.0**-h)

def combine(h, bits_at):
    """-log2 sum_q pmf(q) C(q), log-linear interpolation between sampled q, flat beyond the last."""
    qs = sorted(bits_at)
    tot = 0.0
    for q in range(1, 200):
        if q <= qs[0]: b = bits_at[qs[0]]
        elif q >= qs[-1]:
            b = bits_at[qs[-1]] - (q - qs[-1]) * max(0.0, (bits_at[qs[-2]] - bits_at[qs[-1]]) / (qs[-1] - qs[-2]))
        else:
            lo = max(x for x in qs if x <= q); hi = min(x for x in qs if x >= q)
            b = bits_at[lo] if lo == hi else bits_at[lo] + (bits_at[hi] - bits_at[lo]) * (q - lo) / (hi - lo)
        tot += exp(lpmf(h, q)) * 2.0**-max(b, 0)
    return -log2(tot)

def bgs_curve(K, L, r, b, u, c, E, qmax=60):
    t = 2**L; f = M._bgs_local(c, E, 24)
    in_owner = M._binomial_rows(qmax, 1 / t); in_first = M._binomial_rows(qmax, 1 / 2**u)
    out = {}
    for q in range(1, qmax + 1):
        step = [None]
        for j in range(1, q + 1):
            row = [0.0] * (q + 1); rest = in_owner[q - j]
            for v in range(1, j + 1):
                a = in_owner[j][v] * (f[j][v] if j <= 24 else 1.0)
                if a:
                    for extra, pr in enumerate(rest): row[v + extra] += a * pr
            step.append(row)
        vec = [0.0] + [1.0] * q
        for _ in range(r):
            vec = [0.0] + [sum(step[j][j2] * vec[j2] for j2 in range(1, q + 1)) for j in range(1, q + 1)]
        out[q] = -log2(sum(in_first[q][j] * vec[j] for j in range(1, q + 1)))
    return out

if __name__ == '__main__':
    which = sys.argv[1]; n = int(sys.argv[2])
    if which == 'bgs':
        cur = bgs_curve(1, 6, 8, 0, 2, [3, 4, 4, 4, 4, 4, 5], 11)
        fm = M.bgs_fts_metrics(38, 1, 6, 8, 0, 2, [3, 4, 4, 4, 4, 4, 5], 11, 71680)
        print('## BGS-CC (58 values): build+search', fm['sg'], ' first-use', round(cur[1], 2))
        print('  ' + '  '.join(f'q={q}:{cur[q]:.1f}' for q in QS))
        for h in (40, 38, 36): print(f'  combined before retries, h={h}: {combine(h, cur):.2f}')
        json.dump({str(k): v for k, v in cur.items()}, open('results/curve_bgs.json', 'w'))
    else:
        cfgs = json.loads(which)
        for name, params in cfgs.items():
            params = tuple(params); R = Ring(*params)
            print(f'## {name}: values {R.values}, build {R.build_cost():,}, first-use {R.first_use_bits:.2f}', flush=True)
            cur = {}
            for q in QS:
                t = time.time()
                bits, halves, top = ring_is.estimate(params, q, n, seed=q + 100)
                cur[q] = bits
                print(f'  q={q:2d} bits {bits:7.2f} halves {halves[0]:.1f}/{halves[1]:.1f} top0.1% {top:.2f} ({time.time()-t:.0f}s)', flush=True)
            for h in (40, 38, 36): print(f'  combined before retries, h={h}: {combine(h, cur):.2f}')
            json.dump(cur, open('results/curve_' + name.replace(' ', '_') + '.json', 'w'))
