"""Public callback and symbolic density endpoints."""

import math
import unittest

import rssn


class RootAndDensityTests(unittest.TestCase):
    def test_reciprocal_tail_is_not_a_numerical_root(self):
        # #404. Saturate at the pole itself. This keeps callbacks finite
        # so the first-error policy cannot mask false convergence.
        with rssn.Session() as s:
            for pole in (0.0, 1.0):
                def reciprocal(x, pole=pole):
                    return 1e100 if x == pole else 1.0 / (x - pole)

                with self.subTest(pole=pole):
                    with self.assertRaisesRegex(rssn.RssnError, "Failed to find numerical root"):
                        s.call_value(
                            "num_analysis_solve_root_scaled",
                            [pole + 0.001, 1e-2], [100], 1.0, 1.0, 100000, reciprocal,
                        )

            with s.call_value(
                "num_analysis_solve_root_scaled",
                [1.57, 1e-2], [100], 1.0, 1.0, 100000, math.tan,
            ) as answer:
                fields = dict(answer.json()["record"]["fields"])
                self.assertTrue(fields["converged"]["variant"]["payload"][0]["bool"])
                self.assertLess(abs(math.tan(fields["value"]["float"])), 1e-2)

    def test_continuous_density_limits_at_support_boundaries(self):
        # #446. No halved finite value or unevaluated division by a zero power.
        with rssn.Session() as s:
            for request, expected in [
                ("pdf(exponential(1),0)", "1"),
                ("pdf(pareto(2,1),2)", "1/2"),
                ("pdf(gamma_dist(1,3),0)", "3"),
                ("pdf(chi_squared(2),0)", "1/2"),
                ("pdf(weibull(1,2),0)", "1/2"),
                ("pdf(gamma_dist(1/2,1),0)", "oo"),
                ("pdf(chi_squared(1),0)", "oo"),
                ("pdf(weibull(1/2,2),0)", "oo"),
                ("pdf(beta_dist(2,1/2),1)", "oo"),
                ("pdf(f_dist(1,5),0)", "oo"),
                ("pdf(gamma_dist(3/2,1),0)", "0"),
            ]:
                with self.subTest(request=request):
                    answer = s.compute(request)
                    self.assertTrue(answer.reduced)
                    self.assertEqual(answer.text, expected)
                    self.assertNotIn("mismatch", answer.diagnostic_codes)
