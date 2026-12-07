"""Measure complete curves(), including construction, in fresh processes.

Usage: SPHINCS_PARAMETERS=/path/to/SPHINCS-Parameters python3 benchmark_curves.py
Requires the README's pinned external cost-model dependency. No cache is used.
"""
import json
import os
import resource
import statistics
import subprocess
import sys
import time


def worker(mode, args):
    import ring_opt as r
    r.MS = [509, 1019, 2039, 4093]
    r.NMAX, r.SHARED, r.NGMAX_VALUES = 2, True, 84
    if mode == 'scalar':
        r.RingExact.coverage_batch = lambda self, cases, groups: [
            self.coverage(q, groups, m) for q, m in cases]
    t = time.perf_counter()
    result = r.curves(tuple(args))
    elapsed = time.perf_counter() - t
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux reports KiB.
    mib = rss / (1024**2 if sys.platform == 'darwin' else 1024)
    print(json.dumps(dict(seconds=elapsed, peak_rss_mib=mib,
                          tables={str(m): tab.tolist() for m, tab in result[1].items()})))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        worker(sys.argv[2], [int(v) for v in sys.argv[3:]])
        return
    import numpy as np
    for args in [(2, 3, 2), (4, 6, 6), (6, 6, 12)]:
        samples = {'scalar': [], 'batch': []}
        for round_no in range(4):
            order = ['scalar', 'batch'] if round_no % 2 == 0 else ['batch', 'scalar']
            pair = {}
            for mode in order:
                output = subprocess.check_output([sys.executable, __file__, '--worker', mode,
                                                  *map(str, args)], env=os.environ)
                pair[mode] = json.loads(output)
                samples[mode].append({k: v for k, v in pair[mode].items() if k != 'tables'})
            for m in pair['scalar']['tables']:
                np.testing.assert_allclose(pair['batch']['tables'][m],
                                           pair['scalar']['tables'][m], rtol=2e-13, atol=0)
        medians = {mode: statistics.median(s['seconds'] for s in rows)
                   for mode, rows in samples.items()}
        print(json.dumps(dict(args=args, samples=samples, median_seconds=medians,
                              speedup=medians['scalar']/medians['batch'])), flush=True)


if __name__ == '__main__':
    main()
