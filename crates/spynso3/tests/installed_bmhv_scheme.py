"""The BMHV scheme of the gamma algebra in the installed extension."""

import unittest

from symbolica import S
from symbolica.community import tensor as sp


class BmhvSchemeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, cls.dh = S("installed_bmhv::d", "installed_bmhv::dh")
        cls.bmhv = {
            "color": False,
            "epsilon": True,
            "gamma_scheme": "bmhv",
            "bmhv_dimension": cls.d,
            "bmhv_hat_dimension": cls.dh,
        }
        cls.spin = sp.Representation.bis(4)
        cls.full, cls.bar, cls.hat = (
            sp.Representation.mink(x) for x in (cls.d, 4, cls.dh)
        )
        cls.gamma5 = sp.TensorExpression.gamma5(4)

    def word(self, dimension, labels, gamma5_at=()):
        gamma = sp.TensorExpression.dirac_gamma(dimension)
        rep = sp.Representation.mink(dimension)
        factors = []
        for position, label in enumerate(labels):
            if position in gamma5_at:
                factors.append(self.gamma5(sp.AUTO, sp.AUTO))
            factors.append(gamma(sp.AUTO, sp.AUTO, rep(label)))
        return sp.trace(self.spin, *factors)

    def test_keywords_are_validated(self):
        word = self.word(self.dh, ["mu", "mu"])
        with self.assertRaises(ValueError):
            word.simplify_algebra(color=False, gamma_scheme="bmhv")
        with self.assertRaises(ValueError):
            word.simplify_algebra(
                color=False, bmhv_dimension=self.d, bmhv_hat_dimension=self.dh
            )
        with self.assertRaises(ValueError):
            word.simplify_algebra(color=False, gamma_scheme="larin")
        with self.assertRaises(ValueError):
            word.simplify_algebra(
                color=False,
                gamma=False,
                **{k: v for k, v in self.bmhv.items() if k != "color"},
            )
        with self.assertRaises(ValueError):
            word.simplify_algebra(**{**self.bmhv, "bmhv_hat_dimension": self.d})
        # The explicit default is the four-dimensional scheme.
        self.assertEqual(
            word.simplify_algebra(color=False, gamma_scheme="four_dimensional"),
            word.simplify_algebra(color=False),
        )

    def test_gamma5_commutes_with_hatted_gammas(self):
        # tr(g5 ghat^mu g5 ghat^nu) = +4 ghat^(mu nu) (bug B1 of the default scheme gives -4).
        word = self.word(self.dh, ["mu", "nu"], gamma5_at=(0, 1))
        hat_metric = sp.TensorExpression.g(self.hat)
        self.assertEqual(word.simplify_algebra(**self.bmhv), 4 * hat_metric("mu", "nu"))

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
        # An even word of full gammas keeps its d-dimensional value; the projection
        # makes the metrics barred.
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
        with self.assertRaises(ValueError):
            chain.bmhv_physical_projection(self.d, self.dh)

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
