"""Installed Python tests of the BMHV gamma-algebra scheme."""

import unittest

from symbolica import S
from symbolica.community import tensor as sp


class InstalledBmhvSchemeTests(unittest.TestCase):
    def setUp(self):
        self.d = S("installed_bmhv::d")
        self.dh = S("installed_bmhv::dh")
        self.full = sp.Representation.mink(self.d)
        self.bar = sp.Representation.mink(4)
        self.hat = sp.Representation.mink(self.dh)
        self.spin = sp.Representation.bis(4)
        self.gamma5 = sp.TensorExpression.gamma5(4)
        self.bmhv = dict(
            color=False,
            epsilon=True,
            gamma_scheme="bmhv",
            bmhv_dimension=self.d,
            bmhv_hat_dimension=self.dh,
        )

    def word(self, dim, labels, *, gamma5_at=()):
        rep = sp.Representation.mink(dim)
        gamma = sp.TensorExpression.dirac_gamma(dim)
        factors = []
        for position, label in enumerate(labels):
            if position in gamma5_at:
                factors.append(self.gamma5(sp.AUTO, sp.AUTO))
            factors.append(gamma(sp.AUTO, sp.AUTO, rep(label)))
        return sp.trace(self.spin, *factors)

    def test_keywords_are_validated(self):
        word = self.word(self.dh, ["mu", "mu"])
        with self.assertRaisesRegex(ValueError, "bmhv_dimension"):
            word.simplify_algebra(color=False, gamma_scheme="bmhv")
        with self.assertRaisesRegex(ValueError, "gamma_scheme='bmhv'"):
            word.simplify_algebra(
                color=False, bmhv_dimension=self.d, bmhv_hat_dimension=self.dh
            )
        with self.assertRaisesRegex(ValueError, "gamma_scheme='bmhv'"):
            word.simplify_algebra(
                color=False,
                gamma_scheme="anticommuting_gamma5_pairs",
                bmhv_dimension=self.d,
                bmhv_hat_dimension=self.dh,
            )
        with self.assertRaisesRegex(ValueError, "bmhv_four_dimensional"):
            word.simplify_algebra(
                color=False,
                gamma_scheme="four_dimensional",
                bmhv_four_dimensional=[],
            )
        with self.assertRaisesRegex(ValueError, "gamma_scheme"):
            word.simplify_algebra(color=False, gamma_scheme="unknown")
        for option, value in (
            ("gamma_scheme", "bmhv"),
            ("bmhv_dimension", self.d),
            ("bmhv_hat_dimension", self.dh),
            ("bmhv_four_dimensional", []),
        ):
            with (
                self.subTest(disabled_option=option),
                self.assertRaisesRegex(ValueError, f"{option} requires gamma=True"),
            ):
                word.simplify_algebra(color=False, gamma=False, **{option: value})
        with self.assertRaisesRegex(ValueError, "different symbols"):
            word.simplify_algebra(**{**self.bmhv, "bmhv_hat_dimension": self.d})
        with self.assertRaisesRegex(ValueError, "bmhv_four_dimensional"):
            word.simplify_algebra(**self.bmhv, bmhv_four_dimensional=[self.d + 1])
        # Empty bmhv_four_dimensional is accepted with gamma_scheme='bmhv'.
        self.assertEqual(
            word.simplify_algebra(**self.bmhv, bmhv_four_dimensional=[]),
            word.simplify_algebra(**self.bmhv),
        )
        # The explicit default is the four-dimensional scheme.
        self.assertEqual(
            word.simplify_algebra(color=False, gamma_scheme="four_dimensional"),
            word.simplify_algebra(color=False),
        )

    def test_bmhv_respects_evaluate_traces_false_and_chains_output(self):
        collected = self.word(self.d, ["mu", "mu"])
        gamma = sp.TensorExpression.dirac_gamma(self.d)
        explicit_cycle = gamma("a", "b", self.full("mu")) * gamma(
            "b", "a", self.full("mu")
        )
        for label, extra in (
            ("evaluate_traces_false", {"gamma_evaluate_traces": False}),
            ("chains_output", {"gamma_output": "chains"}),
        ):
            with self.subTest(kind="collected", mode=label):
                self.assertEqual(
                    collected.simplify_algebra(**self.bmhv, **extra), collected
                )
            with self.subTest(kind="explicit_cycle", mode=label):
                reduced = explicit_cycle.simplify_algebra(**self.bmhv, **extra)
                self.assertIn("spenso::trace(", reduced.to_expression().format_plain())

    def test_gamma5_commutes_with_hatted_gammas(self):
        # tr(g5 ghat^mu g5 ghat^nu) = +4 ghat^(mu nu) in BMHV,
        # unevaluated under four_dimensional, and -4 ghat^(mu nu) under
        # anticommuting_gamma5_pairs.
        word = self.word(self.dh, ["mu", "nu"], gamma5_at=(0, 1))
        hat_metric = sp.TensorExpression.g(self.hat)
        self.assertEqual(word.simplify_algebra(**self.bmhv), 4 * hat_metric("mu", "nu"))
        self.assertEqual(
            word.simplify_algebra(color=False, gamma_scheme="four_dimensional"),
            word,
        )
        self.assertEqual(
            word.simplify_algebra(
                color=False, gamma_scheme="anticommuting_gamma5_pairs"
            ),
            -4 * hat_metric("mu", "nu"),
        )

    def test_pure_full_trace_uses_four_plus_dh(self):
        # Every Dirac matrix in a BMHV word lives in 4 + dh dimensions, so
        # tr(gamma^mu gamma_mu) = 4*(4 + dh).
        word = self.word(self.d, ["mu", "mu"])
        pending = word.simplify_algebra(**self.bmhv, max_steps_per_domain=0)
        self.assertEqual(pending, word)
        self.assertEqual(
            pending.simplify_algebra(**self.bmhv).to_expression(),
            4 * (4 + self.dh),
        )

    def test_axial_trace_of_full_gammas_projects_to_the_barred_epsilon(self):
        labels = ["mu", "nu", "rho", "sigma"]
        word = self.word(self.d, labels)
        gamma = sp.TensorExpression.dirac_gamma(self.d)
        axial = sp.trace(
            self.spin,
            *(gamma(sp.AUTO, sp.AUTO, self.full(label)) for label in labels),
            self.gamma5(sp.AUTO, sp.AUTO),
        )
        reduced = axial.simplify_algebra(**self.bmhv)
        projected = reduced.bmhv_physical_projection(self.d, self.dh)
        epsilon = sp.TensorExpression.levi_civita(self.bar, rank=4)
        self.assertEqual(projected, 4 * epsilon(*labels))
        # An even word of full gammas evaluates in 4 + dh dimensions; the
        # physical projection turns the full metrics into barred metrics.
        even = word.simplify_algebra(**self.bmhv).bmhv_physical_projection(
            self.d, self.dh
        )
        expected = sp.trace(
            self.spin,
            *(
                sp.TensorExpression.dirac_gamma(4)(sp.AUTO, sp.AUTO, self.bar(label))
                for label in labels
            ),
        ).simplify_algebra(color=False)
        self.assertEqual(even, expected)

    def test_projection_refuses_summed_hatted_indices_and_keeps_the_tag(self):
        hat_metric = sp.TensorExpression.g(self.hat)("a", "b")
        full_metric = sp.TensorExpression.g(self.full)("mu", "nu")
        bar_metric = sp.TensorExpression.g(self.bar)("mu", "nu")
        self.assertEqual(
            hat_metric.bmhv_physical_projection(self.d, self.dh).to_expression(), 0
        )
        self.assertEqual(
            (self.dh * full_metric).bmhv_physical_projection(self.d, self.dh),
            self.dh * bar_metric,
        )
        gamma = sp.TensorExpression.dirac_gamma(self.dh)
        chain = gamma("i", "k", self.hat("a")) * gamma("k", "j", self.hat("a"))
        with self.assertRaisesRegex(ValueError, "still summed"):
            chain.bmhv_physical_projection(self.d, self.dh)
        t_hat = sp.TensorName("installed_bmhv::t_hat")(self.hat)("a")
        with self.assertRaisesRegex(ValueError, "still summed"):
            (t_hat * t_hat).bmhv_physical_projection(self.d, self.dh)
        with self.assertRaisesRegex(ValueError, "different symbols"):
            full_metric.bmhv_physical_projection(self.d, self.d)
        with self.assertRaisesRegex(ValueError, "single symbol"):
            full_metric.bmhv_physical_projection(self.d + 1, self.dh)

    def test_four_dimensional_vectors(self):
        p = sp.TensorName.vector("installed_bmhv::p")
        q = sp.TensorName.vector("installed_bmhv::q")
        gamma = sp.TensorExpression.dirac_gamma(self.d)
        chain = (
            gamma("i", "k", self.full("mu"))
            * self.gamma5("k", "j")
            * p(self.full)("mu")
        )
        declared = chain.simplify_algebra(
            **self.bmhv, bmhv_four_dimensional=[S("installed_bmhv::p")]
        )
        bar_slash = sp.TensorExpression.dirac_gamma(4)(
            "i", "k", self.bar("mu")
        ) * self.gamma5("k", "j")
        expected = (bar_slash * p(self.bar)("mu")).simplify_algebra(color=False)
        self.assertEqual(declared, expected)
        dot = (p(self.full)("mu") * q(self.full)("mu")).simplify_algebra(
            **self.bmhv, bmhv_four_dimensional=[S("installed_bmhv::p")]
        )
        self.assertEqual(
            dot, (p(self.bar)("mu") * q(self.bar)("mu")).simplify_algebra(color=False)
        )
        with self.assertRaises(ValueError):
            chain.simplify_algebra(
                color=False, bmhv_four_dimensional=[S("installed_bmhv::p")]
            )


if __name__ == "__main__":
    unittest.main()
