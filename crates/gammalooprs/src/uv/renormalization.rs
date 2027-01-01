use std::collections::{BTreeMap, BTreeSet};
use std::{fmt, ops::Deref};

use color_eyre::Result;
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings};
use linnet::half_edge::involution::EdgeIndex;
use spenso::structure::IndexedStructure;
use spenso::structure::representation::{LibraryRep, Minkowski};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::CoefficientView;
use thiserror::Error;
use vakint::NumericalEvaluationResult;

use crate::utils::GS;
use crate::uv::approx::integrated::Integrated;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RenormalizationStats {
    /// The nodes of the whole forest, also for the value of a subgraph.
    pub forest_node_count: usize,
}

/// Which values to read off the forest of a graph.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum RenormalizationScope {
    /// The value of the graph.
    #[default]
    Graph,
    /// The value of the graph and the counterterm of each subgraph that the forest
    /// subtracts.
    GraphAndSubgraphs,
}

/// Why a counterterm cannot be given in the requested form.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum RenormalizationPartError {
    /// The parts were computed with [`RenormalizationScope::Graph`].
    #[error("the counterterms of the subgraphs were not requested")]
    SubgraphsNotRequested,
    /// No forest node ends at these edges: they form no divergent subgraph, or
    /// the prescription leaves it unsubtracted.
    #[error(
        "the forest subtracts no subgraph with the edges {requested}; it subtracts {subtracted}"
    )]
    NotSubtracted {
        requested: String,
        subtracted: String,
    },
    /// ε stands in a denominator with other terms or in a non-integer power, or ε, d or dh
    /// in a function or in a power whose exponent is no number, or the value contains a
    /// rational polynomial that is stored as one number.
    #[error("cannot split this expression into Laurent coefficients")]
    NotLaurent,
    /// The value contains an infinity or an indeterminate such as `0/0`. Such a
    /// number can absorb a power of ε beside it.
    #[error("the value contains an infinite or undefined number")]
    NotFinite,
    /// The settings switch the subtraction or its integrated counterterms off, so
    /// each value would be zero.
    #[error("{part}: the settings generate no integrated counterterms")]
    NotGenerated { part: String },
}

/// The counterterms that one forest gives.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RenormalizationParts {
    /// The sum over the forest nodes that no other node extends, times the global
    /// numerator, projector and overall factor of the graph.
    ///
    /// This is the counterterm of the graph if the graph itself is subtracted. If it
    /// converges or has an edge outside every loop, it is the sum of the counterterms
    /// of its largest subtracted subgraphs, without the rest of the graph.
    pub graph: RenormalizationPart,
    /// The counterterm of each subtracted subgraph by its edges, disconnected
    /// unions included, or `None` if it was not requested.
    ///
    /// The value of a subgraph has no factor of the graph. It is written in the
    /// loop momenta of the whole graph, so the momenta that flow into the
    /// subgraph are combinations of `K(i)`, the momentum of the edge with
    /// `lmb_id = i`, and of the external momenta `P(j)`.
    pub subgraphs: Option<BTreeMap<BTreeSet<EdgeIndex>, RenormalizationPart>>,
}

impl RenormalizationParts {
    /// The counterterm of the subgraph with exactly these internal edges.
    ///
    /// # Errors
    ///
    /// Fails if the subgraphs were not requested, or if the forest subtracts no
    /// such subgraph. This is not the same as a counterterm with the value zero.
    pub fn subgraph(
        &self,
        edges: impl IntoIterator<Item = EdgeIndex>,
    ) -> Result<&RenormalizationPart, RenormalizationPartError> {
        let subgraphs = self
            .subgraphs
            .as_ref()
            .ok_or(RenormalizationPartError::SubgraphsNotRequested)?;
        let edges = edges.into_iter().collect::<BTreeSet<_>>();
        subgraphs
            .get(&edges)
            .ok_or_else(|| RenormalizationPartError::NotSubtracted {
                requested: edge_list(&edges),
                subtracted: if subgraphs.is_empty() {
                    "none".to_owned()
                } else {
                    let subtracted = subgraphs.keys().map(edge_list).collect::<Vec<_>>();
                    subtracted.join(", ")
                },
            })
    }
}

fn edge_list(edges: &BTreeSet<EdgeIndex>) -> String {
    let edges = edges.iter().map(ToString::to_string).collect::<Vec<_>>();
    format!("{{{}}}", edges.join(","))
}

/// The integrated counterterm of a graph or of one of its subgraphs.
///
/// With [`PolePart`](crate::uv::ApproximationType::PolePart) the value is `-K Rbar`: minus
/// the pole part (`K` keeps the negative powers of ε) after the subtraction of the
/// subdivergences. This is the counterterm as it is inserted into the rest of the graph.
///
/// With `MUV`, which is the default of the settings (the command `renormalize` uses
/// `PolePart` instead), and with `IR` and `OS`, it is only the integrated finite part
/// that is added back: minus the powers of ε from 0 on of the integrated subtraction
/// term. The local term that belongs to it is not in the value, and the two auxiliary
/// masses of the expansion are set equal, so this is not what one puts back into a larger
/// graph. With `OS` it is only the vacuum part; the on-shell mass term stays in the local
/// term.
///
/// The value of a graph has its global factors on top. They multiply these projected
/// values and are not projected again; see [`RenormalizationParts::graph`].
#[derive(Clone, Debug)]
pub struct RenormalizationPart {
    pub(crate) expression: Atom,
    pub stats: RenormalizationStats,
    // The public expression uses uncooked labels; its producer retains the
    // corresponding cooked interface for subsequent tensor operations.
    structure: IndexedStructure,
}

impl RenormalizationPart {
    pub fn expression(&self) -> &Atom {
        &self.expression
    }

    pub fn into_expression(self) -> Atom {
        self.expression
    }

    /// The coefficients by their power of ε, lowest first.
    ///
    /// The powers run without a gap from the leading pole to the highest one, and 0 is
    /// always among them. A coefficient counts as zero if its terms cancel in an expansion;
    /// one that is zero only by another identity, such as ζ(2) = π²/6, stays. Outside an
    /// index slot, as after closing two ports with a metric, d is replaced by 4 - 2ε and dh
    /// by -2ε.
    ///
    /// This splits the stored expression, which can be incomplete: the forest cuts off
    /// positive powers, and a pole in a factor of the graph moves this cut to the constant
    /// term or lower. Traces and pairs of gamma matrices that the projector closes are not
    /// evaluated and can still give a d.
    ///
    /// # Errors
    ///
    /// Fails if ε stands in a denominator with other terms, also if it would cancel. So
    /// a projector with 1/(d - 1) is refused, and a factor 1/ε is not. Fails too for a
    /// non-integer power of ε, for a rational polynomial that is stored as one number, for
    /// an infinite or undefined number, and for ε, d or dh in a function or in a power whose
    /// exponent is no number, also where the dimensions cancel.
    ///
    /// With d = 4 - 2ε a factor can become zero and take along what stands beside it. Zero
    /// times something defined is zero, also in (d - 4 + 2ε)/(d - 1). Before the replacement
    /// only these are looked for: infinite or undefined numbers, negative powers of a base
    /// that becomes zero, rational polynomials in one number, and functions and powers with
    /// ε, d or dh as above. An argument without ε, d and dh that vanishes only after an
    /// expansion, such as log(0) written in this way, is not seen beside a factor that
    /// becomes zero.
    pub fn laurent_coefficients(&self) -> Result<BTreeMap<i64, Atom>, RenormalizationPartError> {
        laurent_coefficients(&self.expression)
    }

    pub(crate) fn new(
        expression: Atom,
        structure: IndexedStructure,
        forest_node_count: usize,
    ) -> Self {
        Self {
            expression,
            stats: RenormalizationStats { forest_node_count },
            structure,
        }
    }

    /// Recover the producer's tensor boundary without inferring the assembled sum.
    pub fn cooked_tensor(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        Ok(SymbolicTensor::from_produced_indexed_parts(
            cooking.try_cook(self.expression.as_view())?,
            self.structure.clone(),
        )?)
    }
}

/// See [`RenormalizationPart::laurent_coefficients`].
pub(crate) fn laurent_coefficients(
    expression: &Atom,
) -> Result<BTreeMap<i64, Atom>, RenormalizationPartError> {
    if !is_finite(expression) {
        return Err(RenormalizationPartError::NotFinite);
    }
    if let Some(refusal) = hidden_refusal(expression) {
        return Err(refusal);
    }
    let expression = Integrated::dimensionally_regularized(expression);
    let split =
        NumericalEvaluationResult::epsilon_coefficients(expression.as_view(), GS.dim_epsilon)
            .map_err(|_| RenormalizationPartError::NotLaurent)?;
    let mut coefficients = BTreeMap::from([(0, Atom::Zero)]);
    for (power, coefficient) in split {
        // Terms that cancel must not survive as an unexpanded sum. This can make a
        // denominator zero too.
        let coefficient = coefficient.expand();
        if !is_finite(&coefficient) {
            return Err(RenormalizationPartError::NotFinite);
        }
        if !coefficient.is_zero() {
            coefficients.insert(power, coefficient);
        }
    }
    let powers = coefficients.keys().copied();
    for power in powers.clone().fold(0, i64::min)..=powers.fold(0, i64::max) {
        coefficients.entry(power).or_insert(Atom::Zero);
    }
    Ok(coefficients)
}

/// Refuses what must not disappear before the split: with d = 4 - 2ε a factor can become
/// zero, and it takes along what stands beside it.
fn hidden_refusal(expression: &Atom) -> Option<RenormalizationPartError> {
    let slot = LibraryRep::from(Minkowski {}).symbol();
    let replaced = |view: AtomView<'_>| {
        let mut dimensions = [GS.dim, GS.dim_hat].into_iter();
        dimensions
            .any(|dimension| view.contains_symbol(dimension))
            .then(|| Integrated::dimensionally_regularized(&view.to_owned()))
    };
    let mut refusal = None;
    expression.visitor(&mut |view| {
        if refusal.is_some() || view.get_symbol() == Some(slot) {
            return false;
        }
        // A replacement or a split does not look into a rational polynomial in one number.
        let packed = matches!(view, AtomView::Num(number)
            if matches!(number.get_coeff_view(), CoefficientView::RationalPolynomial(_)));
        let opaque = match view {
            AtomView::Fun(_) => true,
            AtomView::Pow(power) => !matches!(power.get_exp(), AtomView::Num(_)),
            _ => false,
        };
        // A dimension in an index slot stays.
        let dimensional = || {
            view.contains_symbol(GS.dim_epsilon)
                || replaced(view).is_some_and(|new| new.as_view() != view)
        };
        if packed || opaque && dimensional() {
            refusal = Some(RenormalizationPartError::NotLaurent);
        } else if let AtomView::Pow(power) = view {
            let (base, exponent) = power.get_base_exp();
            // A denominator can be zero only after the expansion. A positive integer power is
            // as finite as its base, which is visited next.
            if !i64::try_from(exponent).is_ok_and(|exponent| exponent > 0) {
                let base = replaced(base).unwrap_or_else(|| base.to_owned()).expand();
                if !is_finite(&base.pow(exponent)) {
                    refusal = Some(RenormalizationPartError::NotFinite);
                }
            }
        }
        true
    });
    refusal
}

/// False if the expression contains an infinite or undefined number, exact or decimal.
fn is_finite(expression: &Atom) -> bool {
    let mut finite = true;
    expression.visitor(&mut |view| {
        if let AtomView::Num(number) = view {
            finite &= match number.get_coeff_view() {
                CoefficientView::Infinity(_) | CoefficientView::Indeterminate => false,
                CoefficientView::Float(real, imaginary) => {
                    real.is_finite() && imaginary.is_finite()
                }
                _ => true,
            };
        }
        finite
    });
    finite
}

impl Deref for RenormalizationPart {
    type Target = Atom;

    fn deref(&self) -> &Self::Target {
        &self.expression
    }
}

impl fmt::Display for RenormalizationPart {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.expression.fmt(f)
    }
}

impl PartialEq for RenormalizationPart {
    fn eq(&self, other: &Self) -> bool {
        self.expression == other.expression && self.structure == other.structure
    }
}

impl Eq for RenormalizationPart {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Graph;
    use crate::graph::parse::IntoGraph;
    use crate::initialisation;
    use crate::model::Model;
    use crate::numerator::aind::Aind;
    use crate::utils;
    use crate::uv::approx::integrated::tests::exact_one_loop_constants;
    use crate::uv::settings::{AlphaLoopSettings, MATADSettings, VakintSettings};
    use crate::uv::{ApproximationType, RenormalizationPrescriptionSettings, UVgenerationSettings};
    use idenso::{bis, gamma};
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, mink};
    use symbolica::atom::Symbol;
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::float::Float;
    use symbolica::{function, symbol};

    /// Minimal subtraction with exact constants.
    fn exact_poles() -> UVgenerationSettings {
        UVgenerationSettings {
            softct: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                ..Default::default()
            },
            vakint: VakintSettings {
                matad: MATADSettings {
                    substitute_hpls: false,
                    direct_numerical_substition: false,
                    ..Default::default()
                },
                alphaloop: AlphaLoopSettings {
                    susbstitute_masters: false,
                },
                ..Default::default()
            },
            ..Default::default()
        }
    }

    /// A graph of massless propagators `1/q^2`, times 3. Only the value of the graph
    /// has this factor, the value of a subgraph has not.
    fn massless_graph(edges: &str, model: &Model) -> Result<Graph> {
        format!(
            r#"digraph massless {{
                graph [num=1 projector=1 overall_factor=3];
                edge [particle=scalar_0 num=1]; node [num=1]; ext [style=invis];
                {edges}
            }}"#
        )
        .into_graph(model)
    }

    fn massless_parts(edges: &str) -> Result<RenormalizationParts> {
        initialisation::test_initialise()?;
        let model = utils::load_generic_model("scalars");
        let scope = RenormalizationScope::GraphAndSubgraphs;
        massless_graph(edges, &model)?.renormalization_parts(&model, &exact_poles(), scope)
    }

    fn edges(edges: &[usize]) -> impl Iterator<Item = EdgeIndex> {
        edges.iter().copied().map(EdgeIndex::from)
    }

    /// One loop in Minkowski space, d^dk/(2 pi)^d of 1/(k^2 (k+p)^2), has the pole
    /// i/(16 pi^2) 1/ε.
    fn loop_factor() -> Atom {
        Atom::i() / (Atom::num(16) * Atom::var(Symbol::PI).pow(2))
    }

    /// `part` is exactly the sum of `expected`, power by power.
    fn assert_coefficients(part: &RenormalizationPart, expected: &[(i64, Atom)]) -> Result<()> {
        let mut coefficients = part.laurent_coefficients()?;
        assert!(coefficients.contains_key(&0));
        for (power, value) in expected {
            let coefficient = coefficients.remove(power).unwrap_or_default();
            let difference = (exact_one_loop_constants(&coefficient) - value).expand();
            assert!(
                difference.is_zero(),
                "ε^{power}: {coefficient} is not {value}"
            );
        }
        for (power, coefficient) in coefficients {
            let coefficient = exact_one_loop_constants(&coefficient).expand();
            assert!(
                coefficient.is_zero(),
                "ε^{power}: {coefficient} is not zero"
            );
        }
        Ok(())
    }

    const BUBBLE: &str = "ext -> A [id=0]; B -> ext [id=1];
        A -> B [id=2 lmb_id=0]; A -> B [id=3];";

    #[test]
    fn the_massless_bubble_fixes_the_sign_and_the_loop_factor() -> Result<()> {
        let parts = massless_parts(BUBBLE)?;
        let pole = -loop_factor();
        assert_coefficients(&parts.graph, &[(-1, &pole * Atom::num(3))])?;
        assert_coefficients(parts.subgraph(edges(&[3, 2]))?, &[(-1, pole)])
    }

    // Edge 3 carries k, edge 5 carries q, edges 6 and 7 are the inner bubble. The
    // numerator q^2 makes the subgraph {4,...,8} logarithmic, so its value is a
    // number and does not depend on the momenta of the graph around it.
    const NESTED: &str = r#"ext -> A [id=0]; C -> ext [id=1];
        C [num="spenso::dot(Q(8,spenso::mink(4)),Q(8,spenso::mink(4)))"];
        A -> C [id=2]; D -> A [id=3 lmb_id=0]; C -> D [id=4];
        D -> E [id=5 lmb_id=1]; E -> F [id=6 lmb_id=2]; E -> F [id=7]; F -> C [id=8];"#;

    #[test]
    fn a_subgraph_has_the_counterterm_of_the_same_graph_alone() -> Result<()> {
        let nested = massless_parts(NESTED)?;
        let alone = massless_parts(
            r#"ext -> C [id=0]; D -> ext [id=1];
               C [num="spenso::dot(Q(6,spenso::mink(4)),Q(6,spenso::mink(4)))"];
               C -> D [id=2];
               D -> E [id=3 lmb_id=0]; E -> F [id=4 lmb_id=1]; E -> F [id=5]; F -> C [id=6];"#,
        )?;
        // Poles only, in units of i/(16 pi^2) per loop.
        // With G(a,b) the massless one-loop integral of 1/(q^(2a) (q+k)^(2b)),
        // G(1,1) G(1+ε,1) - G(1,1)/ε = 1/(2ε^2) + 5/(2ε) - 1/ε^2 - 2/ε, the
        // logarithms of k cancel, and the counterterm is minus this.
        let square = loop_factor().pow(2);
        let expected = [(-2, &square / Atom::num(2)), (-1, -&square / Atom::num(2))];
        let alone_expected = expected.clone().map(|(power, c)| (power, c * Atom::num(3)));
        assert_coefficients(&alone.graph, &alone_expected)?;
        assert_coefficients(nested.subgraph(edges(&[4, 5, 6, 7, 8]))?, &expected)?;
        assert_coefficients(nested.subgraph(edges(&[6, 7]))?, &[(-1, -loop_factor())])
    }

    #[test]
    fn the_counterterm_of_disjoint_subgraphs_is_the_product() -> Result<()> {
        let parts = massless_parts(
            "ext -> A [id=0]; D -> ext [id=1]; B -> C [id=4];
             A -> B [id=2 lmb_id=0]; A -> B [id=3]; C -> D [id=5 lmb_id=1]; C -> D [id=6];",
        )?;
        let bubble = [(-1, -loop_factor())];
        assert_coefficients(parts.subgraph(edges(&[2, 3]))?, &bubble)?;
        assert_coefficients(parts.subgraph(edges(&[5, 6]))?, &bubble)?;
        let product = loop_factor().pow(2);
        assert_coefficients(&parts.graph, &[(-2, &product * Atom::num(3))])?;
        assert_coefficients(parts.subgraph(edges(&[2, 3, 5, 6]))?, &[(-2, product)])
    }

    // The bubble {5,6} with q5.q6 = (k^2 - q5^2 - q6^2)/2 has the pole k^2/(2ε).
    // Its outer momentum is that of edge 4, which is the loop momentum K(0) of
    // the whole graph, defined on edge 3.
    #[test]
    fn a_subgraph_is_written_in_the_loop_momenta_of_the_graph() -> Result<()> {
        let parts = massless_parts(
            r#"ext -> A [id=0]; B -> ext [id=1];
               C [num="spenso::dot(Q(5,spenso::mink(4)),Q(6,spenso::mink(4)))"];
               A -> B [id=2]; D -> A [id=3 lmb_id=0]; B -> C [id=4];
               C -> D [id=5 lmb_id=1]; C -> D [id=6];"#,
        )?;
        let k = function!(GS.loop_mom, 0, mink!(GS.dim));
        let square = function!(SPENSO_TAG.dot, &k, &k);
        assert_coefficients(
            parts.subgraph(edges(&[5, 6]))?,
            &[(-1, -loop_factor() * square / Atom::num(2))],
        )
    }

    #[test]
    fn a_missing_subgraph_is_an_error_and_not_a_zero() -> Result<()> {
        let parts = massless_parts(BUBBLE)?;
        let error = parts.subgraph(edges(&[2])).unwrap_err().to_string();
        assert!(
            error.contains("{e2}") && error.contains("{e2,e3}"),
            "{error}"
        );
        // The massless triangle converges.
        let mut parts = massless_parts(
            "ext -> A [id=0]; B -> ext [id=1]; C -> ext [id=2];
             A -> B [id=3 lmb_id=0]; B -> C [id=4]; C -> A [id=5];",
        )?;
        let error = parts.subgraph(edges(&[3, 4, 5])).unwrap_err().to_string();
        assert!(error.ends_with("it subtracts none"), "{error}");
        parts.subgraphs = None;
        assert_eq!(
            parts.subgraph(edges(&[3, 4, 5])),
            Err(RenormalizationPartError::SubgraphsNotRequested)
        );

        let model = utils::load_generic_model("scalars");
        for (subtract_uv, generate_integrated) in [(true, false), (false, true)] {
            let settings = UVgenerationSettings {
                subtract_uv,
                generate_integrated,
                ..exact_poles()
            };
            let scope = RenormalizationScope::GraphAndSubgraphs;
            let error = massless_graph(BUBBLE, &model)?
                .renormalization_parts(&model, &settings, scope)
                .unwrap_err();
            let part = "graph massless".to_owned();
            assert_eq!(
                error.downcast_ref(),
                Some(&RenormalizationPartError::NotGenerated { part })
            );
        }
        Ok(())
    }

    #[test]
    fn laurent_coefficients_are_complete_or_refused() -> Result<()> {
        initialisation::test_initialise()?;
        let epsilon = Atom::var(GS.dim_epsilon);
        let a = Atom::var(symbol!("renormalization_test::a"));
        let port = function!(GS.loop_mom, 0, mink!(GS.dim, 1));
        // The terms in 1/ε^2 cancel only after the expansion.
        let value = (&a + &epsilon).pow(2) / epsilon.pow(3) * &port
            - Atom::num(2) * &a * &port / epsilon.pow(2);
        let expected = [
            (-3, (a.pow(2) * &port).expand()),
            (-2, Atom::Zero),
            (-1, port.clone()),
            (0, Atom::Zero),
        ];
        assert_eq!(laurent_coefficients(&value)?, BTreeMap::from(expected));
        assert_eq!(
            laurent_coefficients(&Atom::Zero)?,
            BTreeMap::from([(0, Atom::Zero)])
        );

        for value in [
            &a / (Atom::one() + &epsilon) / &epsilon,
            epsilon.pow(Atom::num((-1, 2))),
            function!(Symbol::LOG, &epsilon) / epsilon.pow(2),
            // Each is one number for Symbolica, a rational polynomial.
            epsilon.set_coefficient_ring(GS.dim_epsilon),
            Atom::var(GS.dim).set_coefficient_ring(GS.dim) / &epsilon,
            Atom::var(GS.dim_hat).set_coefficient_ring(GS.dim_hat) / &epsilon,
        ] {
            let refused = Err(RenormalizationPartError::NotLaurent);
            assert_eq!(laurent_coefficients(&value), refused);
        }
        for undefined in [
            Atom::num(Coefficient::Indeterminate),
            Atom::num(Coefficient::Infinity(None)),
            Atom::num(Float::with_val(53, f64::INFINITY)),
            Atom::num(Float::with_val(53, f64::NAN)),
        ] {
            let refused = Err(RenormalizationPartError::NotFinite);
            assert_eq!(laurent_coefficients(&(&a / &epsilon + undefined)), refused);
        }
        // With d = 4 - 2ε both become zero, the second one only after the expansion of its
        // coefficient.
        let zero = Atom::var(GS.dim) - Atom::num(4) + Atom::num(2) * &epsilon;
        let four = Atom::var(GS.dim) - Atom::var(GS.dim_hat);
        let late_zero = (&a + Atom::one()) * &four - Atom::num(4) * &a - Atom::num(4);
        for vanishing in [&zero, &late_zero] {
            assert_eq!(
                laurent_coefficients(&(vanishing.pow(-1) + &a / &epsilon)),
                Err(RenormalizationPartError::NotFinite)
            );
        }
        // Zero times something defined is zero.
        for defined in [
            (Atom::one() + &epsilon).pow(-1),
            (Atom::var(GS.dim) - Atom::one()).pow(-1),
            epsilon.pow(Atom::num((1, 2))),
        ] {
            assert_eq!(
                laurent_coefficients(&(&zero * defined))?,
                BTreeMap::from([(0, Atom::Zero)])
            );
        }
        // A zero factor does not hide what is undefined beside it.
        let f = |argument: Atom| function!(symbol!("renormalization_test::f"), argument, 2);
        // Also without a zero factor, the dimensions may not stand in a function or in a power
        // whose exponent is no number, even if they cancel.
        for cancelling in [f(four.clone()), a.pow(&four), four.pow(&a)] {
            assert_eq!(
                laurent_coefficients(&(cancelling / &epsilon)),
                Err(RenormalizationPartError::NotLaurent)
            );
        }
        for (beside, refusal) in [
            (
                f(Atom::num(Coefficient::Infinity(None))),
                RenormalizationPartError::NotFinite,
            ),
            (late_zero.pow(-1), RenormalizationPartError::NotFinite),
            // In the base of a positive power it is found too.
            (
                (&a + late_zero.pow(-1)).pow(2),
                RenormalizationPartError::NotFinite,
            ),
            (f(zero.pow(-1)), RenormalizationPartError::NotLaurent),
            (
                late_zero.pow(&epsilon - Atom::one()),
                RenormalizationPartError::NotLaurent,
            ),
        ] {
            let hidden = &zero * beside / &epsilon;
            assert_eq!(laurent_coefficients(&hidden), Err(refusal), "{hidden}");
        }
        // The first entry is the leading pole, also if a lower power cancels.
        let cancelling = (&a + Atom::one()).pow(2) - &a * (&a + Atom::num(2)) - Atom::one();
        assert_eq!(
            laurent_coefficients(&(cancelling / epsilon.pow(2) + &a / &epsilon))?,
            BTreeMap::from([(-1, a.clone()), (0, Atom::Zero)])
        );

        // d = 4 - 2ε and dh = -2ε outside an index slot; the slot keeps its d.
        let finite = Atom::num(-2) * &port;
        assert_eq!(
            laurent_coefficients(&(Atom::var(GS.dim) * &port / &epsilon))?,
            BTreeMap::from([(-1, Atom::num(4) * &port), (0, finite.clone())])
        );
        assert_eq!(
            laurent_coefficients(&(Atom::var(GS.dim_hat) * &port / &epsilon))?,
            BTreeMap::from([(0, finite)])
        );
        Ok(())
    }

    #[test]
    fn cooked_tensor_recovers_the_producer_open_ports() -> Result<()> {
        initialisation::test_initialise()?;
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let start = bis!(4, Atom::from(Aind::Hedge(0, 0)));
        let end = bis!(4, Atom::from(Aind::Hedge(1, 0)));
        // An integration's private contraction, owned by its producer scope.
        let index = mink!(
            4,
            function!(
                AbstractIndex::scope_symbol(),
                Atom::var(symbol!("renormalization_test::retained_scope")),
                Atom::from(Aind::Dummy(2))
            )
        );
        let raw = chain!(start, end, gamma!(index.clone())) * GS.emr_vec(EdgeIndex::from(0), index);
        let source = SymbolicTensor::infer_indexed(cooking.try_cook(raw.as_view())?)?;
        // A vanishing part cannot reveal its ports through its expression.
        for value in [source.clone(), source.with_produced_expression(Atom::Zero)?] {
            let part = RenormalizationPart::new(
                cooking.uncook(value.expression().as_view()),
                value.structure().clone(),
                1,
            );
            let recovered = part.cooked_tensor()?;
            assert_eq!(recovered.structure(), value.structure());
            assert_eq!(recovered.expression(), value.expression());
        }
        Ok(())
    }
}
