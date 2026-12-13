"""Public host routes for numerical and cancellation boundary cases."""

import math
import unittest

import rssn


class NumericalBoundaryTests(unittest.TestCase):
    def test_optional_bell_counts_keep_good_neighbors(self):
        # #420: the integer input and the tensor of optional output values
        # cross different codecs. Overflow is local to the offending index.
        with rssn.Session() as session:
            with rssn.num_combinatorics_bell_batch(
                [5, 219, 0, 218, 5], checked=True, session=session
            ) as counts:
                values = list(counts.tensor())
            self.assertEqual(len(values), 5)
            self.assertEqual(values[0], 52.0)
            self.assertTrue(math.isnan(values[1]))
            self.assertEqual(values[2], 1.0)
            self.assertTrue(math.isfinite(values[3]) and values[3] > 1e300)
            self.assertEqual(values[4], 52.0)

    def test_normalised_sinc_contract_matches_checked_facade(self):
        self.assertIn("sin(pi*x)/(pi*x)", rssn.num_sinc.__doc__)
        self.assertNotIn("unnormalised", rssn.num_sinc.__doc__.lower())
        with rssn.Session() as session:
            for x, expected in [(0.0, 1.0), (0.5, 2 / math.pi), (1.0, 0.0)]:
                with self.subTest(x=x):
                    with rssn.num_sinc(x, checked=True, session=session) as result:
                        self.assertAlmostEqual(result.float(), expected, places=14)

    def test_cancellation_survives_batch_dispatch_and_reset(self):
        with rssn.Session() as session, rssn.CancelToken() as token, rssn.Config() as cfg:
            cfg.time_limit_ms(5000).cancel_token(token)
            self.assertFalse(token.is_cancelled)
            token.cancel()
            self.assertTrue(token.is_cancelled)
            with self.assertRaises(rssn.RssnError) as failure:
                session.compute("1 + 1", cfg)
            self.assertEqual(failure.exception.status, rssn.Status.CANCELLED)
            token.reset()
            self.assertEqual(session.compute("1 + 1", cfg).text, "2")
            cfg.time_limit_ms(0).cancel_token(None)
            token.cancel()
            self.assertEqual(session.compute("1 + 2", cfg).text, "3")

    def test_invalid_backend_does_not_change_default(self):
        with rssn.Session() as session:
            previous = session.current_backend()
            self.assertIn("interpreter", session.available_backends())
            for selector in ("not-an-rssn-backend", "INTERPRETER"):
                with self.subTest(selector=selector):
                    with self.assertRaises(rssn.RssnError):
                        session.open_backend(selector)
                    with self.assertRaises(rssn.RssnError):
                        session.set_default_backend(selector)
                    self.assertEqual(session.current_backend(), previous)
