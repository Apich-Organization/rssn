"""Unit tests for Python proof, PolySign, interchange, and open-extension bindings."""

from __future__ import annotations

import unittest

import rssn


class ProofAndExtensionTests(unittest.TestCase):
    def test_polysign_and_context_roundtrip(self) -> None:
        res = rssn.prove_poly_sign(
            terms=[{"exponents": [[0, 4]], "num": 1, "den": 1}, {"exponents": [], "num": 1, "den": 1}],
            num_vars=1,
            relation=">",
        )
        self.assertTrue(res["proven"])
        self.assertEqual(res["strategy"], "SOS")

        with rssn.ProofContext() as ctx:
            ctx.assume_real("x").assume_comparison("x", ">", 0).assume_analytic("c1", "K")
            self.assertEqual(
                ctx.decide_branch({"kind": "comparison", "lhs": "x", "rel": ">", "rhs": "0"}),
                "ProvenTrue",
            )
            schwarz = ctx.check_interchange("schwarz", function="K", var_a="x", var_b="y")
            self.assertFalse(schwarz["verified"])  # C1 alone does not justify mixed partials.
            ctx.assume_predicate("C2Binary", "K")
            schwarz = ctx.check_interchange("schwarz", function="K", var_a="x", var_b="y")
            self.assertTrue(schwarz["verified"])

    def test_open_operator_and_custom_commutativity(self) -> None:
        with rssn.Session() as s:
            s.register_operator(rssn.OperatorSpec(name="py_outer", arity=1))
            s.register_operator(rssn.OperatorSpec(name="py_inner", arity=1))
            s.register_commutativity(
                "py_comm",
                "py_outer",
                "py_inner",
                [{"kind": "custom", "name": "PyCommutes", "args": ["py_outer", "py_inner"]}],
            )
            with rssn.ProofContext() as ctx:
                ctx.assume_real("x").assume_predicate("PyCommutes", "py_outer", "py_inner")
                ctx.add_commutativity_axiom(
                    "py_comm",
                    "py_outer",
                    "py_inner",
                    [{"kind": "custom", "name": "PyCommutes", "args": ["py_outer", "py_inner"]}],
                )
                cfg = rssn.Config().with_context(ctx)
                term = s.parse("py_outer(py_inner(x))")
                ans = s.compute(term, cfg)
                self.assertEqual(ans.text, "py_inner(py_outer(x))")


if __name__ == "__main__":
    unittest.main()
