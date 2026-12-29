use idenso::cook::{CookMode, CookSettings};
use idenso::shorthands::UndoShorthands;
use idenso::tensor::SymbolicTensor;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::slot::SlotMatcher;
use symbolica::poly::series::SeriesDepth;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol, ZeroTestSettings},
    function, symbol,
};

use crate::DiagramError;

/// Whether `atom` may contain an Idenso tensor shorthand (`chain`, `trace`,
/// `dot`, or a compact-representation vector contraction), pruning opaque
/// scalar-metadata subtrees while keeping `spenso::dot` visible.
fn has_tensor_shorthand(atom: AtomView<'_>) -> bool {
    let mut matcher = SlotMatcher::default();
    let mut found = false;
    atom.visitor(&mut |node| {
        if let AtomView::Fun(fun) = node {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return false;
            }
            if head == SPENSO_TAG.chain
                || head == SPENSO_TAG.trace
                || head == SPENSO_TAG.dot
                || matcher.compact_representation(node).is_some()
            {
                found = true;
                return false;
            }
        }
        !found
    });
    found
}

/// Raw-`Atom` boundary helper that pulls scalar factors (in particular the UV
/// rescaling variable `scale`) out of `spenso::bracket(...)` wrappers via
/// [`SymbolicTensor::expose_scale_from_brackets`]. Already-admitted tensors
/// call [`SymbolicTensor::expose_scale_from_brackets`] directly so they
/// preserve their retained regional metadata.
pub(crate) fn expose_scale_from_brackets(
    atom: AtomView<'_>,
    scale: Symbol,
) -> Result<Atom, DiagramError> {
    if !atom.contains_symbol(SPENSO_TAG.bracket) || !atom.contains_symbol(scale) {
        return Ok(atom.to_owned());
    }
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let mut error = None;
    let rewritten = atom.replace_map(|node, _, output| {
        if error.is_some() {
            return;
        }
        let AtomView::Fun(fun) = node else { return };
        let head = fun.get_symbol();
        if SPENSO_TAG.is_scalar_metadata(head) {
            **output = node.to_owned();
            return;
        }
        if head != SPENSO_TAG.bracket || fun.get_nargs() != 1 || !node.contains_symbol(scale) {
            return;
        }
        let payload = fun.iter().next().expect("bracket has one argument");
        let cooked = match cooking.try_cook(payload) {
            Ok(cooked) => cooked,
            Err(err) => {
                error = Some(DiagramError::UvPowerCounting(err.to_string()));
                return;
            }
        };
        let was_cooked = cooked.as_view() != payload;
        let exposed = match SymbolicTensor::infer(cooked)
            .and_then(|tensor| tensor.expose_scale_from_bracket_payload(scale))
        {
            Ok(exposed) => {
                let expr = exposed.into_expression();
                if was_cooked {
                    cooking.uncook(expr.as_view())
                } else {
                    expr
                }
            }
            Err(err) => {
                error = Some(DiagramError::UvPowerCounting(err.to_string()));
                return;
            }
        };
        **output = exposed;
    });
    error.map_or(Ok(rewritten), Err)
}

/// Unfold Idenso tensor shorthands (`trace`, `chain`, Schoonschip contractions,
/// and `dot`/`g`/`♭` inner products) before UV rescaling so momentum factors
/// sit outside tensor calls and non-linear heads such as `♭` cannot mask their
/// scaling.
pub(crate) fn expand_shorthands(atom: AtomView<'_>) -> Result<Atom, DiagramError> {
    if !has_tensor_shorthand(atom) {
        return Ok(atom.to_owned());
    }
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking
        .try_cook(atom)
        .map_err(|error| DiagramError::UvPowerCounting(error.to_string()))?;
    cooked
        .undo_shorthands::<AbstractIndex>()
        .map_err(|error| DiagramError::UvPowerCounting(error.to_string()))
}

/// Momentum power counting shared by FeynKit diagrams and GammaLoop UV analysis.
///
/// The momentum head is explicit so consumers share the algorithm without
/// depending on each other's symbol registries.
pub trait DOD: AtomCore {
    /// Rescales momentum of edge `eid`, and computes the leading scaling.
    fn edge_dod(&self, momentum: Symbol, eid: usize) -> Result<i32, DiagramError> {
        let scale = symbol!("feynkit_graph::uv_rescale");
        let arguments = symbol!("feynkit_graph::uv_args___");
        let expanded = expand_shorthands(self.as_atom_view())?;
        expanded
            .replace(function!(momentum, eid, arguments))
            .with(function!(momentum, eid, arguments) / scale)
            .trailing_exponent(scale)
    }

    /// Rescales all momenta, and computes the leading scaling.
    fn all_dod(&self, momentum: Symbol) -> Result<i32, DiagramError> {
        let scale = symbol!("feynkit_graph::uv_rescale");
        let arguments = symbol!("feynkit_graph::uv_args___");
        let expanded = expand_shorthands(self.as_atom_view())?;
        expanded
            .replace(function!(momentum, arguments))
            .with(function!(momentum, arguments) / scale)
            .replace(function!(symbol!("UFO::P"), arguments))
            .with(function!(symbol!("UFO::P"), arguments) / scale)
            .replace(function!(symbol!("UFO::PSlash"), arguments))
            .with(function!(symbol!("UFO::PSlash"), arguments) / scale)
            .trailing_exponent(scale)
    }

    /// Return the negative leading exponent of `self` as the inverse UV scale
    /// `scale` tends to zero, or `None` if `self` vanishes identically.
    ///
    /// For an expression whose momenta were rescaled as `p -> p / scale`, the
    /// lowest power `scale^k` of its series yields `Some(-k)`, the UV degree of
    /// divergence. The expansion depth is relative to that lowest power, so
    /// only its coefficient is computed, however far the lowest power lies
    /// from `scale^0`. Scale factors inside `spenso::bracket(...)` payloads
    /// are exposed first, so that the expansion does not treat them as opaque
    /// functions of `scale`.
    ///
    /// Cancellations that the series expansion performs lower the degree, as
    /// in `(q+1)^2 - q^2`. Series coefficients stay unexpanded, however, so a
    /// coefficient that vanishes only after expansion, such as
    /// `(a+1)^2 - a^2 - 2*a - 1`, remains nonzero in Symbolica's series
    /// representation. In a sum or a numerator, such an unexpanded zero still
    /// counts as a surviving power, so the degree bounds the true UV degree
    /// from above. Inside a denominator, the bound does not hold: in
    /// `1/(log(2) + log(3) - log(6) + t)`, the unexpanded zero keeps the
    /// denominator nonzero at `t^0`, masks the pole, and understates the
    /// degree.
    ///
    /// `None` requires an exact zero: either the expression is zero, or its
    /// series is empty and Symbolica's exact zero test proves it vanishes.
    ///
    /// # Errors
    ///
    /// Returns [`DiagramError::UvPowerCounting`] if a bracket payload cannot be
    /// cooked or inferred as a tensor, if the series expansion fails, if the
    /// series is empty without an exact zero proof (Symbolica stops deepening
    /// a relative expansion at a fixed order, before a lowest power that lies
    /// further away), or if the leading exponent is non-integral or does not
    /// fit in an `i32`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_graph::{DOD, DiagramError};
    /// use symbolica::{parse, symbol};
    ///
    /// let t = symbol!("t");
    /// // With `q -> q/t`, the numerator `q^2 + q` has degree 2 ...
    /// assert_eq!(parse!("1/t^2 + 1/t").leading_scaling(t)?, Some(2));
    /// // ... the leading powers of `(q+1)^2 - q^2` cancel, leaving degree 1 ...
    /// assert_eq!(parse!("(1/t+1)^2 - 1/t^2").leading_scaling(t)?, Some(1));
    /// // ... a high convergent order is found directly ...
    /// assert_eq!(parse!("t^4*(1+t)").leading_scaling(t)?, Some(-4));
    /// // ... an expression that vanishes identically has no leading power ...
    /// assert_eq!(parse!("(1/t+1)^2 - 1/t^2 - 2/t - 1").leading_scaling(t)?, None);
    /// // ... and an unexpanded zero coefficient bounds the degree from above.
    /// let unexpanded = parse!("((a+1)^2 - a^2 - 2*a - 1)/t^3 + 1");
    /// assert_eq!(unexpanded.leading_scaling(t)?, Some(3));
    /// # Ok::<(), DiagramError>(())
    /// ```
    fn leading_scaling(&self, scale: Symbol) -> Result<Option<i32>, DiagramError> {
        let exposed = expose_scale_from_brackets(self.as_atom_view(), scale)?;
        if exposed.is_zero() {
            return Ok(None);
        }
        let series = exposed
            .series(scale, Atom::Zero, SeriesDepth::relative(1))
            .map_err(|error| DiagramError::UvPowerCounting(error.to_string()))?;
        // A relative expansion deepens until it reaches the lowest nonzero
        // power of `scale`, but returns an empty series once it gives up at a
        // fixed order. Only an exact zero test tells a vanishing expression
        // from one whose lowest power lies further away.
        if series.is_zero() {
            let exact = ZeroTestSettings::new()
                .treat_floats_as_exact(true)
                .numerical_samples(0);
            if exposed.check_zero_with(&exact).is_true() {
                return Ok(None);
            }
            return Err(DiagramError::UvPowerCounting(
                "the relative series in the UV scale is empty, \
                 but the expression is not proven to vanish"
                    .to_owned(),
            ));
        }
        let degree = series.get_trailing_exponent();
        if degree.is_integer()
            && let Some(value) = degree.numerator().to_i64().and_then(i64::checked_neg)
            && let Ok(value) = i32::try_from(value)
        {
            return Ok(Some(value));
        }
        Err(DiagramError::UvPowerCounting(format!(
            "non-integral or out-of-range scaling exponent {degree}"
        )))
    }

    /// Return the negative leading exponent as the inverse UV scale `scale`
    /// tends to zero, counting an identically vanishing expression as `0`.
    ///
    /// This follows the series convention of [`DOD::leading_scaling`],
    /// including its treatment of unexpanded zero coefficients, and maps its
    /// `Ok(None)`, an expression proven to vanish identically, to `0`. Use
    /// [`DOD::leading_scaling`] to distinguish the vanishing case.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`DOD::leading_scaling`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_graph::{DOD, DiagramError};
    /// use symbolica::atom::Atom;
    /// use symbolica::{parse, symbol};
    ///
    /// let t = symbol!("t");
    /// assert_eq!(parse!("t^2/(1+t)").trailing_exponent(t)?, -2);
    /// assert_eq!(Atom::Zero.trailing_exponent(t)?, 0);
    /// # Ok::<(), DiagramError>(())
    /// ```
    fn trailing_exponent(&self, scale: Symbol) -> Result<i32, DiagramError> {
        Ok(self.leading_scaling(scale)?.unwrap_or(0))
    }
}

impl<T: AtomCore> DOD for T {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symbols;
    use feynkit_kinematics::symbols as kinematics_symbols;
    use symbolica::atom::FunctionBuilder;
    use symbolica::parse;

    #[test]
    fn leading_scaling_finds_the_lowest_surviving_power() {
        let t = symbol!("dod_t");
        // Rescale the momentum `dod_q -> dod_q / dod_t`, as UV power counting does.
        let rescaled = |expression: Atom| {
            expression
                .replace(parse!("dod_q"))
                .with(parse!("dod_q/dod_t"))
        };
        let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(parse!("dod_q+dod_m"))
            .finish()
            .pow(-1);
        for (label, expression, expected) in [
            ("zero", Atom::Zero, None),
            (
                "cancelling to zero",
                parse!("(dod_q+1)^2-dod_q^2-2*dod_q-1"),
                None,
            ),
            (
                "cancelling leading order",
                parse!("(dod_q+1)^2-dod_q^2"),
                Some(1),
            ),
            ("high convergent order", parse!("dod_t^4"), Some(-4)),
            ("convergent momentum power", parse!("1/dod_q^4"), Some(-4)),
            ("bracket payload", bracket, Some(-1)),
            (
                "factorized binomials",
                parse!("(dod_q+1)^3*(dod_q^-2+dod_q^-5)*(dod_q^2-dod_m*dod_q)^2"),
                Some(5),
            ),
        ] {
            let expression = rescaled(expression);
            assert_eq!(expression.leading_scaling(t).unwrap(), expected, "{label}");
            assert_eq!(
                expression.trailing_exponent(t).unwrap(),
                expected.unwrap_or(0),
                "{label}"
            );
        }

        assert!(matches!(
            parse!("dod_t^(1/2)").leading_scaling(t),
            Err(DiagramError::UvPowerCounting(_))
        ));
    }

    /// Series coefficients stay unexpanded, so a coefficient that vanishes
    /// only after expansion keeps its power, which bounds the degree of this
    /// sum from above.
    #[test]
    fn leading_scaling_keeps_unexpanded_zero_coefficients() {
        let t = symbol!("dod_t");
        let expression = parse!("((dod_a+1)^2-dod_a^2-2*dod_a-1)/dod_t^3+1");
        assert_eq!(expression.leading_scaling(t).unwrap(), Some(3));
        assert_eq!(expression.trailing_exponent(t).unwrap(), 3);
    }

    /// The relative expansion gives up with an empty series before it reaches
    /// the lowest power `dod_t^-4`. Without an exact zero proof, that is an
    /// error rather than a vanishing expression of degree 0.
    #[test]
    fn leading_scaling_rejects_an_unresolved_empty_series() {
        let t = symbol!("dod_t");
        let expression = parse!("dod_t^-4100*(1/(1+dod_t^4096)-1)");
        assert!(matches!(
            expression.leading_scaling(t),
            Err(DiagramError::UvPowerCounting(_))
        ));
        assert!(matches!(
            expression.trailing_exponent(t),
            Err(DiagramError::UvPowerCounting(_))
        ));
    }

    #[test]
    fn test_dod() {
        let momentum = kinematics_symbols::momentum();
        let (e1, e2) = (1, 2);
        let q1 = function!(momentum, e1, Atom::Zero);
        let q2 = function!(momentum, e2, Atom::Zero);
        let atom = (&q1 * &q2 + &q2) / (&q1 * &q1);
        let atom2 = Atom::num(1) / (&q1 * &q1 + symbol!("feynkit_graph::m"));
        let atom3 = &q1 * &q2 + &q2;

        assert_eq!(-1, atom.edge_dod(momentum, e1).unwrap());
        assert_eq!(1, atom.edge_dod(momentum, e2).unwrap());
        assert_eq!(-2, atom2.edge_dod(momentum, e1).unwrap());
        assert_eq!(1, atom3.edge_dod(momentum, e1).unwrap());
        assert_eq!(1, atom3.edge_dod(momentum, e2).unwrap());
        assert_eq!(2, atom3.all_dod(momentum).unwrap());
        assert_eq!(0, (&q1 / &q1).all_dod(momentum).unwrap());
        let ufo = function!(symbol!("UFO::P"), 1, 1) * function!(symbol!("UFO::PSlash"), 2, 1, 1);
        assert_eq!(2, ufo.all_dod(momentum).unwrap());
    }

    #[test]
    fn dod_handles_native_idenso_shorthands() {
        let momentum = kinematics_symbols::momentum();
        let parse = |source: &str| symbols::parse_expression(source, "gammalooprs", None).unwrap();

        let slashed = parse("𝑖*gamma(bis(4,hedge(2,1)),bis(4,hedge(1,1)),Q(1,mink(4)))");
        assert_eq!(1, slashed.edge_dod(momentum, 1).unwrap());
        assert_eq!(0, slashed.edge_dod(momentum, 2).unwrap());
        assert_eq!(1, slashed.all_dod(momentum).unwrap());

        let linear = parse("gamma(bis(4,i),bis(4,j),2*Q(1,mink(4))+P(0,mink(4)))");
        assert_eq!(1, linear.edge_dod(momentum, 1).unwrap());
        assert_eq!(1, linear.all_dod(momentum).unwrap());

        let chain = parse(
            "chain(bis(4,hedge(2,1)),bis(4,hedge(1,1)),gamma(in,out,Q(1,mink(4))),gamma(in,out,Q(2,mink(4))))",
        );
        assert_eq!(1, chain.edge_dod(momentum, 1).unwrap());
        assert_eq!(1, chain.edge_dod(momentum, 2).unwrap());
        assert_eq!(2, chain.all_dod(momentum).unwrap());

        let trace = parse("trace(bis(4),gamma(in,out,Q(1,mink(4))),gamma(in,out,Q(1,mink(4))))");
        assert_eq!(2, trace.edge_dod(momentum, 1).unwrap());
        assert_eq!(2, trace.all_dod(momentum).unwrap());

        let dot_sq = parse("spenso::dot(Q(1,mink(4)),P(0,mink(4)))^2");
        assert_eq!(2, dot_sq.edge_dod(momentum, 1).unwrap());

        let inv_metric = parse("1/(g(Q(1,mink(4)),Q(1,mink(4)))+m^2)");
        assert_eq!(-2, inv_metric.edge_dod(momentum, 1).unwrap());

        // Bare inverse and inverse-of-sum powers materialize inside `bracket(...)^-1`,
        // whose scale factor must be exposed without losing contraction scope.
        let bare_inv_dot = parse("1/spenso::dot(Q(1,mink(4)),P(0,mink(4)))");
        assert_eq!(-1, bare_inv_dot.edge_dod(momentum, 1).unwrap());
        assert_eq!(-1, bare_inv_dot.all_dod(momentum).unwrap());

        let inv_sum_dot = parse("1/spenso::dot(Q(1,mink(4))+P(0,mink(4)),Q(1,mink(4)))");
        assert_eq!(-2, inv_sum_dot.edge_dod(momentum, 1).unwrap());
        assert_eq!(-2, inv_sum_dot.all_dod(momentum).unwrap());

        // Non-linear symmetric heads such as `♭` must unfold before rescaling so
        // a vanishing momentum-dependent coefficient cannot mask a negative degree.
        let flat_scaled = parse("♭(Q(1,mink(4))/Q(1,cind(0))^2,P(0,mink(4)))");
        let flat_explicit =
            parse("Q(1,mink(4,mu))*P(0,mink(4,nu))*♭(mink(4,mu),mink(4,nu))/Q(1,cind(0))^2");
        assert_eq!(
            flat_scaled.edge_dod(momentum, 1).unwrap(),
            flat_explicit.edge_dod(momentum, 1).unwrap()
        );
        assert_eq!(-1, flat_scaled.edge_dod(momentum, 1).unwrap());
        assert_eq!(-1, flat_scaled.all_dod(momentum).unwrap());

        // Opaque `Scalar` metadata heads containing shorthand-like payloads must be
        // pruned instead of failing shorthand materialization.
        let meta = symbol!("feynkit_graph::dod_opaque_meta"; Scalar);
        let opaque = meta.call(SPENSO_TAG.dot.call((
            Atom::var(symbol!("feynkit_graph::dod_x")),
            Atom::var(symbol!("feynkit_graph::dod_y")),
        ))) * parse("Q(1,mink(4,mu))");
        assert_eq!(1, opaque.edge_dod(momentum, 1).unwrap());
        assert_eq!(1, opaque.all_dod(momentum).unwrap());

        // Independent dummy contractions reusing the same index name inside a
        // bracketed inverse must stay separate when exposing the UV scale rather
        // than colliding and cancelling out the momentum-dependent terms.
        let qi = parse("Q(1,mink(4,i))");
        let ai = parse("P(0,mink(4,i))");
        let bi = parse("P(1,mink(4,i))");
        let ci = parse("P(2,mink(4,i))");
        let colliding = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg((Atom::one() + &qi * &bi) * &ai * &ci - (Atom::one() + &qi * &ci) * &ai * &bi)
            .finish()
            .pow(-1);
        assert_eq!(-1, colliding.edge_dod(momentum, 1).unwrap());
        assert_eq!(-1, colliding.all_dod(momentum).unwrap());
    }
}
