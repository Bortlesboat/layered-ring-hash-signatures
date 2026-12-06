import sys
from math import comb, log2
from fractions import Fraction
import numpy as np
from scipy.stats import binom
import shrincs_search as S
M = S.M
Q = 2**40

def indep_bits(h, cov, rmax=400):
    """Independent recomputation: scipy binomial pmf, exact rational cover."""
    r = np.arange(1, rmax + 1)
    pm = binom.pmf(r, Q, 2.0**-h)
    return -log2(sum(float(p) * float(cov(int(x))) for x, p in zip(r, pm) if p > 0))

fors = lambda k, a: (lambda r: (1 - Fraction(2**a - 1, 2**a)**r)**k)
pors = lambda k, t: (lambda r: Fraction(comb(min(r*k, t), k), comb(t, k)))

print('BIP FORS(10,13) h=45       :', round(indep_bits(45, fors(10, 13)), 3))
print('A  FORS(10,13)+15 h=40     :', round(indep_bits(40, fors(10, 13)) + 15, 3))
print('B  PORS(10,2^14*10)+4 h=40 :', round(indep_bits(40, pors(10, 10 * 2**14)) + 4, 3))
print('fixed FORS(8,14)+14 h=45   :', round(indep_bits(45, fors(8, 14)) + 14, 3))
print('fixed PORS(10,12)+5 h=45   :', round(indep_bits(45, pors(10, 10 * 2**12)) + 5, 3))
print('any-v PORS(11,12)+5 h=42   :', round(indep_bits(42, pors(11, 11 * 2**12)) + 5, 3))

# BGS-CC winners: recompute the paper's coverage bound with the repo's evaluator
for name, h, args in [
    ('C  BGS h=40', 40, (1, 6, 7, 0, 5, [3, 4, 4, 5, 4, 4, 3], 11, 155648)),
    ('fixed BGS h=45', 45, (1, 6, 6, 0, 3, [3, 4, 4, 4, 4, 4, 5], 11, 17920)),
    ('any-v BGS h=36', 36, (1, 6, 9, 0, 4, [2, 4, 4, 4, 4, 4, 5], 11, 136192)),
]:
    print(name, 'cover bits', round(M.bgs_cover_bits(h, *args, 40), 3),
          'counter-exhaustion bits', round(M.bgs_counter_bits(args[0], args[2], args[5], args[6], args[7], 40), 1),
          'fts', M.bgs_fts_metrics(h, *args))

# my PORS accounting against the repo's W+C_P+FP at the repo's own mmax
ref = M.scheme_metrics('W+C_P+FP', 40, 4, 10, 14, 16, 240)
hs, hg, hv = S.hypertree(40, 4, 16, 0)
t = 10 * 2**14
p = [p for m, p, _ in S.octopus_cdf(t, 10) if m == ref['mmax']][0]
sub = t.bit_length() - 1
mine_sg = hg + 2*t + (2**sub - 1) + (t - 2**sub) + 7 / p
print('repo P+FP', ref['size'], ref['sg'], ref['sv'], 'mmax', ref['mmax'],
      '| mine', hs + 16*(10 + ref['mmax']), round(mine_sg), 4 + hv + 10 + ref['mmax'])

# sizes by hand
print('A size', 1 + 16 + 4*(10*16 + 30*16 + 4) + 16*10*14)
print('B size', 1 + 16 + 4*(10*16 + 30*16 + 4) + 16*(10 + 111))
print('C size', 1 + 16 + 4*(10*16 + 29*16 + 4) + 4 + 16*(5 + 7*7))
# grinding breakdown for A and B
print('A grind C: msg', 7 * 2**15, 'wots', 4 * 16285, ' B grind tries 2^16.78 ->', round(7 * 2**16.78))
