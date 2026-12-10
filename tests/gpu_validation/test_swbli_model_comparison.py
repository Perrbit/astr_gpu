"""Check the frozen shock used for the three-model SWBLI comparison."""

import unittest

import numpy as np

from generate_air5_oblique_shock_states import normal_flux
from prepare_swbli_model_comparison import comparison_jumps


class ComparisonJumpTest(unittest.TestCase):
    def test_same_geometry_and_upstream_primitives(self):
        geometry, states = comparison_jumps()
        self.assertEqual(set(states), {"perfect", "single", "double"})
        n = np.asarray(geometry["normal"])
        self.assertAlmostEqual(float(n @ n), 1.)
        self.assertGreater(geometry["x_wall_m"], geometry["x_top_m"])
        for name, case in states.items():
            with self.subTest(model=name):
                q1, q2 = np.array(case["q"])
                p1, p2 = case["pressure_Pa"]
                t1, t2 = case["temperature_K"]
                self.assertEqual(p1, 20000.)
                self.assertEqual(t1, 1500.)
                self.assertGreater(p2, p1)
                self.assertGreater(t2, t1)
                self.assertGreater(q2[0], q1[0])
                self.assertLess(q2[2], 0.)
                self.assertEqual(len(q1), {"perfect": 5, "single": 10, "double": 11}[name])
                np.testing.assert_allclose(q1[1:4] / q1[0], [geometry["velocity_m_s"], 0., 0.],
                                           rtol=1.e-14, atol=0.)
                f1, f2 = normal_flux(q1, p1, n), normal_flux(q2, p2, n)
                scale = np.maximum(1., np.maximum(abs(f1), abs(f2)))
                self.assertLess(np.max(abs(f2 - f1) / scale), 2.e-12)
                if name != "perfect":
                    np.testing.assert_allclose(q1[5:10] / q1[0], q2[5:10] / q2[0], atol=0., rtol=1.e-14)
        self.assertNotAlmostEqual(states["single"]["pressure_Pa"][1], states["double"]["pressure_Pa"][1])


if __name__ == "__main__":
    unittest.main()
