import unittest

import numpy as np

from resistsim import acid_fraction, peb_1d
from resistsim.development import (Developer, develop_pattern, dissolution_rate,
                                   open_frame, remaining_thickness)


class DevelopmentTests(unittest.TestCase):
    grid = [-2, -1, 0, 1]
    d = Developer(film_nm=1, time_s=1, dark_nm_s=0, fast_nm_s=2)

    def test_rate_normalization(self):
        d = Developer(exponent=2, dark_nm_s=1, fast_nm_s=17)
        np.testing.assert_allclose(dissolution_rate([0, .5, 1], d), [1, 8, 17])
        self.assertTrue(np.all(np.diff(dissolution_rate(np.linspace(0, 1), d)) > 0))

    def test_no_time_or_no_rate(self):
        for d in [Developer(time_s=0), Developer(fast_nm_s=0, dark_nm_s=0)]:
            np.testing.assert_allclose(remaining_thickness([0, .5, 1], d), [30]*3)
        self.assertIsNone(develop_pattern(self.grid, [0]*4, d)['center_clear_s'])

    def test_signed_interpolation(self):
        m = develop_pattern(self.grid, [0, 0, 1, 0], self.d)
        self.assertEqual(m['edges_nm'], [-.5, .5])
        self.assertEqual(m['remaining_nm'], [1, 1, 0, 1])
        self.assertEqual(m['cd_nm'], 1)
        self.assertEqual(m['center_clear_s'], .5)

    def test_periodic_and_disconnected(self):
        self.assertEqual(develop_pattern(self.grid, [0, 1, 1, 1], self.d)['cd_nm'], 3)
        self.assertEqual(develop_pattern(self.grid, [1, 0, 1, 0], self.d)['cd_nm'], 1)
        self.assertEqual(develop_pattern(self.grid, [1, 1, 0, 1], self.d)['state'], 'closed')

    def test_just_cleared(self):
        d = Developer(film_nm=2, time_s=1, dark_nm_s=0, fast_nm_s=2)
        self.assertEqual(develop_pattern(self.grid, [0, 0, 1, 0], d)['cd_nm'], 0)
        m = develop_pattern(self.grid, [1]*4, d)
        self.assertEqual((m['state'], m['cd_nm'], m['edges_nm']), ('merged', 4, None))

    def test_dark_loss(self):
        d = Developer(dark_nm_s=1, fast_nm_s=1, time_s=3)
        np.testing.assert_allclose(remaining_thickness([0, .5, 1], d), [27]*3)

    def test_invalid_grid_or_profile(self):
        for x, f in [([-2, -1, 0], [0]*3), ([-2, -1, 0, 2], [0]*4),
                     (self.grid, [0]), (self.grid, [0, 0, 0, np.nan]),
                     (self.grid, [0, 0, 0, 1.01])]:
            with self.assertRaises(ValueError):
                develop_pattern(x, f, self.d)

    def test_invalid_parameters(self):
        for params in [dict(time_s=-1), dict(film_nm=0), dict(exponent=1),
                       dict(dark_nm_s=3), dict(time_s=True), dict(inflection=np.nan)]:
            with self.assertRaises(ValueError):
                Developer(**params)

    def test_uniform_bake_agrees_with_existing_solver(self):
        doses = [0, 1, 10, 20, 100]
        result = open_frame(doses, Developer(), temperature_c=95, bake_s=60,
                            dill_c=.05, quencher=.1, ea_kcal_mol=30, k_ref=.05,
                            reference_temperature_c=100)
        for dose, fraction in zip(doses, result['deprotected']):
            acid = acid_fraction(np.ones(32), dose, .05)
            f = peb_1d(acid, .25, 60, 95, 30, .05, diff_len_nm=5,
                       quencher=.1, n_steps=200)
            np.testing.assert_allclose(f, fraction, atol=1e-11)
        self.assertTrue(np.all(np.diff(result['remaining_nm']) <= 0))
