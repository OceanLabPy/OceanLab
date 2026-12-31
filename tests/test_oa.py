import unittest

import numpy as np

from OceanLab import scaloa, vectoa


class TestErrorFraction(unittest.TestCase):
    def setUp(self):
        zero = np.zeros(1)
        grid = np.ones((1, 1))
        self.scalar = (zero, zero, zero, zero, np.ones(1), 1.0, 1.0)
        self.vector = (grid, grid, zero, zero, zero, np.ones(1), 1.0, 1.0)

    def test_invalid_fraction(self):
        for func, args in ((scaloa, self.scalar), (vectoa, self.vector)):
            for err in (-0.1, 1.0, 10, np.inf, np.nan, None):
                with self.subTest(func=func.__name__, err=err):
                    with self.assertRaisesRegex(ValueError, "0 <= err < 1"):
                        func(*args, err=err)

    def test_valid_fraction(self):
        for err in (0.0, 0.1, np.nextafter(1.0, 0.0)):
            with self.subTest(err=err):
                value, error = scaloa(*self.scalar, err=err)
                np.testing.assert_allclose(value, [[1 - err]])
                np.testing.assert_allclose(error, [err])
                psi = vectoa(*self.vector, err=err)
                np.testing.assert_allclose(psi, [[np.exp(-2) / (1 + err)]])
