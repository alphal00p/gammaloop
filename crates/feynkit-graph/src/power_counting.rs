use idenso::cook::{CookMode, CookSettings};
use idenso::shorthands::UndoShorthands;
use idenso::tensor::SymbolicTensor;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::slot::SlotMatcher;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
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

    /// Return the negative leading exponent as an inverse UV scale tends to zero.
    fn trailing_exponent(&self, scale: Symbol) -> Result<i32, DiagramError> {
        let exposed = expose_scale_from_brackets(self.as_atom_view(), scale)?;
        let series = exposed
            .series(scale, Atom::Zero, 1)
            .map_err(|error| DiagramError::UvPowerCounting(error.to_string()))?;
        let degree = series.get_trailing_exponent();
        if degree.is_integer()
            && let Some(value) = degree.numerator().to_i64().and_then(i64::checked_neg)
            && let Ok(value) = i32::try_from(value)
        {
            return Ok(value);
        }
        Err(DiagramError::UvPowerCounting(format!(
            "non-integral or out-of-range scaling exponent {degree}"
        )))
    }
}

impl<T: AtomCore> DOD for T {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symbols;
    use feynkit_kinematics::symbols as kinematics_symbols;
    use symbolica::atom::FunctionBuilder;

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
