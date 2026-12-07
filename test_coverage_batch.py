"""Compare batching with the unchanged scalar probability model."""
import random
import unittest
from unittest.mock import patch
import numpy as np
from ring_exact import RingExact


class CoverageBatchTests(unittest.TestCase):
    def compare(self, model, cases, groups, chunk):
        expected = [model.coverage(q, groups, m) for q, m in cases]
        actual = model.coverage_batch(cases, groups, chunk)
        self.assertEqual([list(v) for v in actual], [list(v) for v in expected])
        np.testing.assert_allclose([list(v.values()) for v in actual],
                                   [list(v.values()) for v in expected], rtol=2e-13, atol=0)

    def test_modes_and_chunk_boundaries(self):
        cases = [(0, 11), (1, 13), (2, 509), (6400, 509), (1, 13)]
        for shared in (False, True):
            for nmax in (0, 1, 2, 3):
                model = RingExact(11, 2, 3, 2, nmax=nmax, shared=shared)
                for chunk in (1, 2, 3, 32):
                    with self.subTest(shared=shared, nmax=nmax, chunk=chunk):
                        self.compare(model, cases, {1, 2, 7, 28}, chunk)

    def test_default_chunk_tail(self):
        model = RingExact(509, 2, 3, 2, shared=True)
        self.compare(model, [(q, 509) for q in range(33)], {1, 7, 28}, 32)

    def test_randomized_models(self):
        rng = random.Random(73)
        for _ in range(24):
            c, g = rng.randint(1, 4), rng.randint(2, 5)
            E = rng.randint(1, min(c * g, 6))
            model = RingExact(11, c, g, E, nmax=rng.randint(0, 2),
                              shared=bool(rng.getrandbits(1)))
            cases = [(rng.choice([0, 1, 2, 3, 8, 32, 128]),
                      rng.choice([11, 13, 509, 1019])) for _ in range(7)]
            for chunk in (1, 3, 32):
                self.compare(model, cases, {1, 2, 5, 14}, chunk)

    def test_sparse_dispatch_is_amortized(self):
        model = RingExact(11, 2, 3, 1, shared=True)
        cases = [(1, 11), (2, 13), (3, 509), (4, 1019)]
        matrix_type = type(model.A1[0][0].T)
        original = matrix_type.__matmul__
        calls = []

        def counted(matrix, rhs):
            calls.append(1)
            return original(matrix, rhs)

        with patch.object(matrix_type, '__matmul__', counted):
            for q, m in cases:
                model.coverage(q, {1, 3}, m)
            scalar_calls = len(calls)
            calls.clear()
            model.coverage_batch(cases, {1, 3})
            self.assertGreater(len(calls), 0)
            self.assertEqual(scalar_calls, 4 * len(calls))

    def test_empty_and_invalid_arguments(self):
        model = RingExact(11, 2, 3, 1)
        self.assertEqual(model.coverage_batch([], {1}), [])
        with self.assertRaises(ValueError):
            model.coverage_batch([(1, 11)], {1}, chunk=0)
        with self.assertRaises(ValueError):
            model.coverage_batch([(1, 11)], set())

    def test_large_state_fallback(self):
        model = RingExact(11, 2, 3, 1)
        # Exercise the guard without allocating an enormous model.
        with patch.object(model, 'S', 10**7), patch.object(model, 'coverage', return_value={1: 0}) as scalar:
            self.assertEqual(model.coverage_batch([(1, 11), (2, 13)], {1}), [{1: 0}, {1: 0}])
            self.assertEqual(scalar.call_count, 2)


if __name__ == '__main__':
    unittest.main()
