"""Installed Python tests of the BMHV gamma-algebra scheme."""

import unittest

from symbolica import E, S
from symbolica.community import tensor as sp


class InstalledBmhvSchemeTests(unittest.TestCase):
    def setUp(self):
        self.d = S("installed_bmhv::d")
        self.dh = S("installed_bmhv::dh")
        self.full = sp.Representation.mink(self.d)
        self.bar = self.full.slice(0, 4)
        self.hat = self.full.slice(4, self.dh)
        # The native four-dimensional space of physically projected results.
        self.four = sp.Representation.mink(4)
        self.spin = sp.Representation.bis(4)
        self.gamma5 = sp.TensorExpression.gamma5(4)
        self.bmhv = {
            "color": False,
            "epsilon": True,
            "gamma_scheme": "bmhv",
            "bmhv_dimension": self.d,
            "bmhv_hat_dimension": self.dh,
        }

    def word(self, rep, labels, *, gamma5_at=()):
        gamma = sp.TensorExpression.dirac_gamma(rep.dimension)
        factors = []
        for position, label in enumerate(labels):
            if position in gamma5_at:
                factors.append(self.gamma5(sp.AUTO, sp.AUTO))
            factors.append(gamma(sp.AUTO, sp.AUTO, rep(label)))
        return sp.trace(self.spin, *factors)

    def test_keywords_are_validated(self):
        word = self.word(self.hat, ["mu", "mu"])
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
        collected = self.word(self.full, ["mu", "mu"])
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
        word = self.word(self.hat, ["mu", "nu"], gamma5_at=(0, 1))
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
        word = self.word(self.full, ["mu", "mu"])
        pending = word.simplify_algebra(**self.bmhv, max_steps_per_domain=0)
        self.assertEqual(pending, word)
        self.assertEqual(
            pending.simplify_algebra(**self.bmhv).to_expression(),
            4 * (4 + self.dh),
        )

    def test_axial_trace_of_full_gammas_projects_to_the_barred_epsilon(self):
        labels = ["mu", "nu", "rho", "sigma"]
        word = self.word(self.full, labels)
        gamma = sp.TensorExpression.dirac_gamma(self.d)
        axial = sp.trace(
            self.spin,
            *(gamma(sp.AUTO, sp.AUTO, self.full(label)) for label in labels),
            self.gamma5(sp.AUTO, sp.AUTO),
        )
        reduced = axial.simplify_algebra(**self.bmhv)
        projected = reduced.bmhv_physical_projection(self.d, self.dh)
        epsilon = sp.TensorExpression.levi_civita(self.four, rank=4)
        self.assertEqual(projected, 4 * epsilon(*labels))
        # An even word of full gammas evaluates in 4 + dh dimensions; the
        # physical projection turns the full metrics into native metrics.
        even = word.simplify_algebra(**self.bmhv).bmhv_physical_projection(
            self.d, self.dh
        )
        expected = sp.trace(
            self.spin,
            *(
                sp.TensorExpression.dirac_gamma(4)(sp.AUTO, sp.AUTO, self.four(label))
                for label in labels
            ),
        ).simplify_algebra(color=False)
        self.assertEqual(even, expected)

    def test_projection_refuses_summed_hatted_indices_and_keeps_the_tag(self):
        hat_metric = sp.TensorExpression.g(self.hat)("a", "b")
        full_metric = sp.TensorExpression.g(self.full)("mu", "nu")
        bar_metric = sp.TensorExpression.g(self.bar)("mu", "nu")
        four_metric = sp.TensorExpression.g(self.four)("mu", "nu")
        self.assertEqual(
            hat_metric.bmhv_physical_projection(self.d, self.dh).to_expression(), 0
        )
        self.assertEqual(
            (self.dh * full_metric).bmhv_physical_projection(self.d, self.dh),
            self.dh * four_metric,
        )
        self.assertEqual(
            bar_metric.bmhv_physical_projection(self.d, self.dh), four_metric
        )
        gamma = sp.TensorExpression.dirac_gamma(self.hat.dimension)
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
        bar_slash = sp.TensorExpression.dirac_gamma(self.bar.dimension)(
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

    def test_slices_keep_their_provenance(self):
        d, dh = self.d, self.dh
        self.assertEqual(self.bar.dimension, E("spenso::slice(installed_bmhv::d,0,4)"))
        self.assertEqual(
            self.hat.dimension,
            E("spenso::slice(installed_bmhv::d,4,installed_bmhv::dh)"),
        )
        # A slice has the size of a native space without being one.
        self.assertNotEqual(self.bar, self.four)
        self.assertNotEqual(self.hat, sp.Representation.mink(dh))
        self.assertEqual(sp.TensorExpression.g(self.bar).shape, (4, 4))
        self.assertEqual(sp.TensorExpression.g(self.hat).shape, (dh, dh))
        # Slice and composite dimension expressions are accepted dimensions.
        self.assertEqual(sp.Representation.mink(self.bar.dimension), self.bar)
        self.assertEqual(sp.Representation.mink(d - 4).dimension, d - 4)
        # Nested slices compose onto the root; a full slice is the space itself.
        self.assertEqual(self.bar.slice(1, 3), self.full.slice(1, 3))
        self.assertEqual(self.hat.slice(1, 2), self.full.slice(5, 2))
        self.assertEqual(self.bar.slice(0, 4), self.bar)
        self.assertEqual(self.full.slice(0, d), self.full)
        for offset, length in ((2, 3), (0, 5), (4, 1)):
            with (
                self.subTest(offset=offset, length=length),
                self.assertRaisesRegex(ValueError, "invalid dimension"),
            ):
                self.bar.slice(offset, length)
        with self.assertRaisesRegex(ValueError, "invalid dimension"):
            self.full.slice(self.bar.dimension, 1)
        with self.assertRaisesRegex(ValueError, "invalid dimension"):
            sp.Representation.mink(E("spenso::slice(4,2,3)"))
        with self.assertRaisesRegex(ValueError, "invalid dimension"):
            sp.Representation.mink(E("installed_bmhv::f(installed_bmhv::d)"))

    def test_projection_between_slices(self):
        proj = sp.TensorExpression.proj
        name = sp.TensorName.proj()
        embedding = proj(self.full("mu"), self.bar("x"))
        self.assertEqual(embedding.rank, 2)
        self.assertEqual(embedding.name.to_expression(), name.to_expression())
        self.assertEqual(self.full.proj("mu", self.bar, "x"), embedding)
        self.assertEqual(proj(self.full, self.bar)("mu", "x"), embedding)
        self.assertEqual(proj(self.full, self.bar).shape, (self.d, 4))
        # Equal subspaces give the metric and disjoint ones zero.
        self.assertEqual(
            proj(self.bar("x"), self.bar("y")),
            sp.TensorExpression.g(self.bar("x"), self.bar("y")),
        )
        self.assertEqual(proj(self.bar("x"), self.hat("y")).to_expression(), 0)
        self.assertEqual(proj(self.bar, self.hat).to_expression(), 0)
        # A dualizable space pairs ports of complementary variance, as a metric.
        cof = sp.Representation.cof(S("installed_bmhv::n"))
        part = cof.slice(0, 2)
        self.assertEqual(proj(cof.dual()("a"), part("b")).rank, 2)
        self.assertEqual(cof.proj("a", part, "b"), proj(cof.dual()("a"), part("b")))
        for left, right in ((cof("a"), part("b")), (cof.dual()("a"), part.dual()("b"))):
            with (
                self.subTest(left=left),
                self.assertRaisesRegex(ValueError, "complementary variance"),
            ):
                proj(left, right)
        with self.assertRaisesRegex(ValueError, "complementary variance"):
            cof.proj("a", part.dual(), "b")
        # Contracting with a vector of the full space restricts the vector.
        k = sp.TensorName.vector("installed_bmhv::k")
        self.assertEqual((embedding * k(self.full)("mu")).contract(), k(self.bar)("x"))
        # Spaces of different provenance are not subspaces of one space.
        for left, right in (
            (self.four("x"), self.full("mu")),
            (self.bar("x"), sp.Representation.mink(self.dh)("y")),
            (sp.Representation.euc(self.d).slice(0, 4)("x"), self.full("mu")),
        ):
            with (
                self.subTest(left=left),
                self.assertRaisesRegex(
                    ValueError, "subspaces of one representation space"
                ),
            ):
                proj(left, right)
        with self.assertRaisesRegex(TypeError, "TensorExpression.proj"):
            name(self.full, self.bar)

    def test_bmhv_keeps_joined_projections_and_projects_them(self):
        joined = sp.TensorExpression.proj(
            self.full("mu"), self.bar("x")
        ) * sp.TensorExpression.proj(self.bar("x"), self.full("nu"))
        # The barred part of the full metric stays a pair of projections.
        self.assertEqual(joined.simplify_algebra(**self.bmhv), joined)
        four_metric = sp.TensorExpression.g(self.four)("mu", "nu")
        bar_embedding = sp.TensorExpression.proj(self.full("mu"), self.bar("nu"))
        self.assertEqual(
            bar_embedding.bmhv_physical_projection(self.d, self.dh), four_metric
        )
        hat_embedding = sp.TensorExpression.proj(self.full("mu"), self.hat("nu"))
        self.assertEqual(
            hat_embedding.bmhv_physical_projection(self.d, self.dh).to_expression(), 0
        )
        # A free full index of a gamma matrix is split through both projections;
        # the physical projection keeps the barred part as a native gamma matrix.
        gamma = sp.TensorExpression.dirac_gamma(self.d)("i", "j", self.full("mu"))
        split = gamma.simplify_algebra(**self.bmhv)
        self.assertIn("spenso::Π", split.to_expression().format_plain())
        self.assertEqual(
            split.bmhv_physical_projection(self.d, self.dh),
            sp.TensorExpression.dirac_gamma(4)(
                "i", "j", self.four("mu")
            ).simplify_algebra(color=False),
        )


if __name__ == "__main__":
    unittest.main()
