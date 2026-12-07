"""Bounded real-curve regressions; only external hypertree scoring is stubbed."""
import contextlib
import importlib
import io
import os
import pickle
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np

# Load SciPy before any test patches sys.modules. patch.dict restores the module table on
# exit, which would otherwise unload SciPy's extension modules after the first test, and
# newer NumPy refuses to load an extension module twice in one process.
import ring_exact  # noqa: F401


class SerialPool:
    def __init__(self, *args): pass
    def __enter__(self): return self
    def __exit__(self, *args): pass
    def map(self, fn, args): return list(map(fn, args))


class CurveCacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.cwd = os.getcwd()
        os.chdir(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(os.chdir, self.cwd)
        s = types.SimpleNamespace(M=types.SimpleNamespace(spx_metrics=lambda **kw: dict(sg=1, sv=1, size=1)),
                                  BIP={}, BUDGET_FACTOR=1, best_pair=lambda *a: None)
        s2 = types.SimpleNamespace(ht_options=lambda *a: ([], []), pareto=lambda x: x)
        self.enter_patch(patch.dict(sys.modules, shrincs_search=s, shrincs_search2=s2))
        self.enter_patch(patch.dict(os.environ, dict(SHARED='1', CS='2', GS='3', EMAX='1', HMIN='50', HMAX='50', WIDTHS='11', NMAX='1', NGV='6', REUSE='1')))
        import ring_opt
        self.r = importlib.reload(ring_opt)
        self.enter_patch(patch.object(self.r, 'Pool', SerialPool))
        self.enter_patch(patch.object(self.r, 'QGRID', [1, 2]))
        self.enter_patch(contextlib.redirect_stdout(io.StringIO()))
        self.enter_patch(contextlib.redirect_stderr(io.StringIO()))

    def enter_patch(self, cm):
        value = cm.__enter__()
        self.addCleanup(cm.__exit__, None, None, None)
        return value

    def run_cache(self):
        self.r.main()
        with open('curves_cache_shared.pkl', 'rb') as f:
            saved = pickle.load(f)
        # Also understand upstream's old format so its failure is behavioral.
        return saved['curves'] if isinstance(saved, dict) else saved

    def test_changed_width_matches_cold_run(self):
        first = self.run_cache()
        self.r.MS = [13]
        warm = self.run_cache()
        with patch.dict(os.environ, REUSE=''):
            cold = self.run_cache()
        self.assertEqual(list(warm[0][1]), [13])
        np.testing.assert_array_equal(warm[0][1][13], cold[0][1][13])
        self.assertNotEqual(first[0][1][11][0, 1], cold[0][1][13][0, 1])

    def test_compatible_budget_change_skips_computation(self):
        self.run_cache()
        self.r.S.BUDGET_FACTOR = 2
        with patch.object(self.r, 'curves', side_effect=AssertionError('cache miss')):
            self.run_cache()

    def test_each_curve_setting_invalidates(self):
        self.run_cache()
        for attr, value in [('NMAX', 2), ('NGMAX_VALUES', 9), ('QGRID', [1, 2, 3]),
                            ('SHARED', False), ('CURVE_CACHE_VERSION', 2)]:
            self.run_cache()
            with self.subTest(setting=attr), patch.object(self.r, attr, value, create=True), patch.object(self.r, 'curves', wraps=self.r.curves) as compute:
                self.r.main()
                self.assertGreater(compute.call_count, 0)
        for key, value in [('CS', '3'), ('GS', '4'), ('EMAX', '2')]:
            self.run_cache()
            with self.subTest(setting=key), patch.dict(os.environ, {key: value}), patch.object(self.r, 'curves', wraps=self.r.curves) as compute:
                self.r.main()
                self.assertGreater(compute.call_count, 0)

    def test_legacy_cache_rebuilt(self):
        old = self.run_cache()
        with open('curves_cache_shared.pkl', 'wb') as f:
            pickle.dump(old, f)
        with patch.object(self.r, 'curves', wraps=self.r.curves) as compute:
            self.run_cache()
            self.assertGreater(compute.call_count, 0)


if __name__ == '__main__': unittest.main()
