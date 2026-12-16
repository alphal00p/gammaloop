"""Installed Python entry points for dimensionally continued gamma five."""

import unittest

from symbolica import E, S
from symbolica.community import tensor as sp


class GammaFiveSchemeTests(unittest.TestCase):
    def setUp(self):
        self.d = S("installed_gamma5::d")
        self.space = sp.Representation.mink(self.d)
        self.spin = sp.Representation.bis(4)
        self.g5 = sp.TensorExpression.gamma5(4)

    def gamma(self, label):
        return sp.TensorExpression.dirac_gamma(self.d)(
            sp.AUTO, sp.AUTO, self.space(label)
        )

    def test_ndr_reduces_open_words_and_retains_ambiguous_odd_traces(self):
        settings = {"color": False, "gamma_scheme": "ndr"}
        endpoints = (self.spin("i"), self.spin("j"))
        matrix = self.gamma("mu")
        word = sp.chain(*endpoints, self.g5, matrix, self.g5)
        ordinary = sp.chain(*endpoints, matrix)
        self.assertEqual(
            word.simplify_algebra(**settings),
            -ordinary.simplify_algebra(**settings),
        )
        even = sp.trace(self.spin, self.g5, matrix, self.g5, matrix)
        self.assertEqual(even.simplify_algebra(**settings).to_expression(), -4 * self.d)
        odd = sp.trace(self.spin, self.g5, *(self.gamma(s) for s in "abcd"))
        self.assertEqual(odd.simplify_algebra(**settings), odd)

    def test_larin_bare_insertions_keep_dimensional_terms(self):
        settings = {"color": False, "gamma_scheme": "larin", "epsilon": True}
        current = sp.TensorExpression.larin_axial_current(self.d)
        matrix = sp.TensorExpression.larin_pseudoscalar(self.d)
        self.assertEqual((current.rank, matrix.rank), (3, 2))
        d = self.d
        antisymmetric_norm = d * (d - 1) * (d - 2) * (d - 3)
        axial = current(sp.AUTO, sp.AUTO, self.space("mu"))
        for factor, expected in [
            (axial, -2 * antisymmetric_norm / 3),
            (matrix, antisymmetric_norm / 6),
        ]:
            with self.subTest(factor=factor):
                trace = sp.trace(self.spin, factor, factor)
                result = trace.simplify_algebra(**settings).to_expression()
                self.assertEqual((result - expected).expand(), 0)

    def test_kks_keeps_the_caller_reading_point_in_dimension_d(self):
        axial = [self.g5, *(self.gamma(s) for s in "pqrs")]
        ordinary = sp.kks_trace(self.spin, *axial, reading_point=0).to_expression()
        word = [self.g5, self.gamma("a"), self.gamma("a"), *axial[1:]]
        first = sp.kks_trace(self.spin, *word, reading_point=0).to_expression()
        between = sp.kks_trace(self.spin, *word, reading_point=2).to_expression()
        self.assertNotEqual(ordinary, 0)
        self.assertEqual((first - self.d * ordinary).expand(), 0)
        self.assertEqual((between - (8 - self.d) * ordinary).expand(), 0)
        self.assertNotEqual((first - between).expand(), 0)
        cyclic = sp.trace(self.spin, *axial)
        self.assertEqual(
            cyclic.simplify_algebra(color=False, gamma_scheme="kks"), cyclic
        )
        with self.assertRaises((ValueError, IndexError)):
            sp.kks_trace(self.spin, *word, reading_point=len(word))

    def test_kks_zero_keeps_its_free_lorentz_axis(self):
        self.assertEqual(sp.kks_trace(self.spin, reading_point=0).to_expression(), 4)
        result = sp.kks_trace(self.spin, self.gamma("mu"), reading_point=0)
        self.assertEqual(result.to_expression(), 0)
        self.assertEqual(result.axes, (self.space("mu"),))

    def test_kks_named_spinor_labels_follow_the_supplied_loop(self):
        gamma = sp.TensorExpression.dirac_gamma(self.d)
        loop = [
            gamma("i", "j", self.space("mu")),
            gamma("j", "i", self.space("nu")),
        ]
        with_labels = sp.kks_trace(self.spin, *loop, reading_point=1)
        with_open_axes = sp.kks_trace(
            self.spin, self.gamma("mu"), self.gamma("nu"), reading_point=1
        )
        self.assertEqual(with_labels, with_open_axes)
        with self.assertRaisesRegex(ValueError, "spinor labels"):
            sp.kks_trace(self.spin, loop[0], loop[0], reading_point=0)

    def test_scheme_selection_respects_trace_evaluation_and_pass_budget(self):
        matrix = self.gamma("mu")
        trace = sp.trace(self.spin, self.g5, matrix, self.g5, matrix)
        for scheme in ("ndr", "larin", "kks"):
            for policy in (
                {"gamma_evaluate_traces": False},
                {"gamma_output": "chains"},
                {"max_steps_per_domain": 0},
            ):
                with self.subTest(scheme=scheme, policy=policy):
                    self.assertEqual(
                        trace.simplify_algebra(
                            color=False, gamma_scheme=scheme, **policy
                        ),
                        trace,
                    )

    def test_epsilon_convention_scales_minkowski_identities_and_preserves_invariants(
        self,
    ):
        mink4 = sp.Representation.mink(4)
        g4 = sp.TensorExpression.dirac_gamma(4)
        eps4 = sp.TensorExpression.levi_civita(mink4, rank=4)("a", "b", "c", "e")
        euc3 = sp.TensorExpression.levi_civita(sp.Representation.euc(3), rank=3)(
            "i", "j", "k"
        )
        word4 = [self.g5, *(g4(sp.AUTO, sp.AUTO, mink4(s)) for s in "abce")]
        trace4 = sp.trace(self.spin, *word4)
        trace4_sq = trace4 * trace4
        larin_pseudo = sp.TensorExpression.larin_pseudoscalar(self.d)
        d = self.d
        expected_larin = d * (d - 1) * (d - 2) * (d - 3) / 6

        conventions = [
            ("imaginary_minus", E("1"), 1),
            ("imaginary_plus", E("-1"), 1),
            ("real_plus", E("-1i"), -1),
            ("real_minus", E("1i"), -1),
        ]
        for name, linear, pair_sign in conventions:
            with self.subTest(epsilon_convention=name):
                self.assertEqual(
                    trace4.simplify_algebra(color=False, epsilon_convention=name),
                    4 * linear * eps4,
                )
                self.assertEqual(
                    (eps4 * eps4)
                    .simplify_algebra(
                        gamma=False,
                        color=False,
                        epsilon=True,
                        epsilon_convention=name,
                    )
                    .to_expression(),
                    24 * pair_sign,
                )
                self.assertEqual(
                    (euc3 * euc3)
                    .simplify_algebra(
                        gamma=False,
                        color=False,
                        epsilon=True,
                        epsilon_convention=name,
                    )
                    .to_expression(),
                    6,
                )
                self.assertEqual(
                    trace4_sq.simplify_algebra(
                        color=False, epsilon=True, epsilon_convention=name
                    ).to_expression(),
                    384,
                )
                larin_res = sp.trace(
                    self.spin, larin_pseudo, larin_pseudo
                ).simplify_algebra(
                    color=False,
                    gamma_scheme="larin",
                    epsilon=True,
                    epsilon_convention=name,
                )
                self.assertEqual(
                    (larin_res.to_expression() - expected_larin).expand(), 0
                )
                self.assertEqual(
                    sp.kks_trace(
                        self.spin, *word4, reading_point=0, epsilon_convention=name
                    ),
                    4 * linear * eps4,
                )

        with self.assertRaisesRegex(ValueError, "epsilon_convention"):
            sp.kks_trace(
                self.spin, *word4, reading_point=0, epsilon_convention="invalid"
            )


if __name__ == "__main__":
    unittest.main()
