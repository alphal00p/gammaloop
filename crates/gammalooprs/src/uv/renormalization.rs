use std::collections::{BTreeMap, BTreeSet};
use std::{fmt, ops::Deref};

use color_eyre::Result;
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings};
use linnet::half_edge::involution::EdgeIndex;
use spenso::structure::IndexedStructure;
use spenso::structure::representation::{LibraryRep, Minkowski};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::{function, parse, symbol, try_parse};
use thiserror::Error;
use vakint::symbols::S as VS;
use vakint::{LoopNormalizationFactor, NumericalEvaluationResult, vakint_symbol};

use crate::graph::Graph;
use crate::utils::{GS, W_};
use crate::uv::approx::integrated::Integrated;
use crate::uv::hedge_poset::Wood;
use crate::uv::settings::VakintSettings;
use crate::uv::{ApproximationType, SchemeInventory, UVgenerationSettings};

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
    /// A divergent component is not subtracted by its pole part.
    #[error("{part}: the component {component} has the scheme {scheme}, not PolePart")]
    OtherScheme {
        part: String,
        component: String,
        scheme: ApproximationType,
    },
    /// The check knows the poles only for vakint's three named normalizations and for an
    /// additional normalization that is a nonzero rational number, real or complex.
    #[error(
        "{part}: with this {setting} the check says nothing about the value; it knows only \
         vakint's three named normalizations and, as additional normalization, a nonzero \
         rational number, real or complex, such as -1, 1/2 or `1i`"
    )]
    Normalization { part: String, setting: &'static str },
    /// The graph itself is not subtracted: it has divergent subgraphs, and it converges
    /// itself or has an edge outside every loop, such as two bubbles joined by a line.
    /// Its value is then the sum of the counterterms of its largest subtracted
    /// subgraphs, times the graph's own factors.
    #[error("{part}: a term is the counterterm of its edges {end} only")]
    PartialSupport { part: String, end: String },
    /// The value cannot be split into powers of ε.
    #[error("{part}: the value has no coefficients to check")]
    NoCoefficients {
        part: String,
        source: Box<RenormalizationPartError>,
    },
    /// A pole contains something that cancels in a complete and exact subtraction. A
    /// factor of the graph can bring it in too.
    #[error("{part}: the coefficient of ε^{power} is not confirmed as local, it contains {names}")]
    NotLocal {
        part: String,
        power: i64,
        names: String,
    },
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

/// What a value is the counterterm of, for [`RenormalizationPart::check_local`].
#[derive(Clone, Debug)]
pub(crate) struct PartOrigin {
    name: String,
    /// The value still has the labels of its histories.
    marked: bool,
    /// Why the value is not the complete pole of `name`, if it is not.
    refusal: Option<RenormalizationPartError>,
}

/// What decides for all values of one forest whether they are complete poles.
pub(crate) struct PartOrigins<'a> {
    graph: &'a Graph,
    settings: &'a UVgenerationSettings,
    /// The internal edges that the wood is built from, and their divergent components.
    edges: BTreeSet<EdgeIndex>,
    inventory: SchemeInventory,
    unsuitable: Option<&'static str>,
}

impl<'a> PartOrigins<'a> {
    pub(crate) fn new(graph: &'a Graph, settings: &'a UVgenerationSettings) -> Result<Self> {
        let filter = Wood::filter(graph);
        Ok(Self {
            graph,
            settings,
            edges: graph.paired_edges(&filter).into_iter().collect(),
            inventory: graph.uv_scheme_inventory(&filter, settings)?,
            unsuitable: unknown_normalization(&settings.vakint),
        })
    }

    /// The origin of the value of the graph, a sum over forest nodes with the
    /// supports `ends`.
    pub(crate) fn graph(&self, ends: impl IntoIterator<Item = BTreeSet<EdgeIndex>>) -> PartOrigin {
        self.part(format!("graph {}", self.graph.name), &self.edges, ends)
    }

    /// The origin of the counterterm of the subgraph with the internal edges `edges`.
    pub(crate) fn subgraph(&self, edges: &BTreeSet<EdgeIndex>) -> PartOrigin {
        let name = format!("subgraph {} of {}", edge_list(edges), self.graph.name);
        self.part(name, edges, [edges.clone()])
    }

    fn part(
        &self,
        name: String,
        edges: &BTreeSet<EdgeIndex>,
        ends: impl IntoIterator<Item = BTreeSet<EdgeIndex>>,
    ) -> PartOrigin {
        let part = name.clone();
        let components = self
            .inventory
            .components
            .iter()
            .filter(|component| component.edges.iter().all(|edge| edges.contains(edge)))
            .collect::<Vec<_>>();
        let other = components
            .iter()
            .find(|component| component.resolution.scheme != ApproximationType::PolePart);
        let settings = self.settings;
        let refusal = if !settings.subtract_uv || !settings.generate_integrated {
            Some(RenormalizationPartError::NotGenerated { part })
        } else if let Some(other) = other {
            Some(RenormalizationPartError::OtherScheme {
                part,
                component: edge_list(&other.edges),
                scheme: other.resolution.scheme,
            })
        } else if let Some(setting) = self.unsuitable {
            Some(RenormalizationPartError::Normalization { part, setting })
        } else {
            // Without a divergent component the forest is its root and the value is zero.
            ends.into_iter()
                .find(|end| end != edges && !(end.is_empty() && components.is_empty()))
                .map(|end| RenormalizationPartError::PartialSupport {
                    part,
                    end: edge_list(&end),
                })
        };
        PartOrigin {
            name,
            marked: settings.add_marker && settings.keep_marker,
            refusal,
        }
    }
}

/// The setting, if any, with a normalization that [`RenormalizationPart::check_local`] does
/// not know. Vakint's named ones begin at ε^0 for every loop number.
fn unknown_normalization(settings: &VakintSettings) -> Option<&'static str> {
    let normalization = settings.true_settings().integral_normalization_factor;
    if matches!(normalization, LoopNormalizationFactor::Custom(_)) {
        return Some("vakint.normalization");
    }
    // Vakint keeps its `𝑖` as a name until the end.
    let factor = try_parse!(&settings.additional_normalization)
        .map(|factor| factor.replace(VS.cmplx_i).with(Atom::i()))
        .unwrap_or_default();
    let rational = matches!(factor.as_view(), AtomView::Num(number)
        if matches!(number.get_coeff_view(), CoefficientView::Natural(..) | CoefficientView::Large(..)));
    (!rational || factor.is_zero()).then_some("vakint.additional_normalization")
}

pub(crate) fn edge_list<'a>(edges: impl IntoIterator<Item = &'a EdgeIndex>) -> String {
    let edges = edges
        .into_iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>();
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
    origin: PartOrigin,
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

    /// Looks for what a complete subtraction with exact constants does not leave in the
    /// poles of a counterterm.
    ///
    /// This is a logarithm, the auxiliary mass, the renormalization scale, two different
    /// powers of π in the value, a dependence on π that cannot be split into integer powers,
    /// such as √π, 1/(1 + π²) or f(π), a constant of the vacuum integrals other than √3 and
    /// zeta values, or a decimal number. ζ(2) and ζ(4) are written as π²/6 and π⁴/90 first.
    /// Every power of ε is searched, because a factor of the graph can move a pole to a
    /// higher power.
    ///
    /// A refusal does not prove a wrong subtraction. The reason can also be a factor of
    /// the graph such as log(2), rounding, or an identity that the check does not know.
    /// Terms are compared after an expansion only, not by colour or gamma algebra. The
    /// auxiliary mass cancels because the expansion compensates it. Where it does not, a
    /// quadratic divergence can need a local counterterm proportional to mUV²/ε, and this
    /// is reported too.
    ///
    /// A clean answer does not prove a complete subtraction:
    ///
    /// - A missing subtraction can leave no logarithm. For example, a term with one scale
    ///   and only a simple pole has its first logarithm in the finite part.
    /// - The numbers in a pole are not tested. A leftover ζ(5) or √3, or a wrong power of π
    ///   that all terms share, is not seen.
    /// - With `add_marker`, each `CT(...)` is taken for a label of the history and is not
    ///   searched.
    /// - It is not tested that a pole is a polynomial in the momenta and masses.
    /// - A projector that removes the terms with a logarithm hides it in the value of the
    ///   graph, but not in the values of the subgraphs.
    ///
    /// # Settings
    ///
    /// Each divergent component contained in the part must resolve to `PolePart`, also
    /// after presets and overrides. For exact constants up to three loops, use the
    /// vakint normalization `MSbar` and turn `alphaloop.susbstitute_masters`,
    /// `matad.substitute_hpls` and `matad.direct_numerical_substition` off. With the
    /// default settings decimal numbers can stand in the poles from three loops on, and
    /// with MATAD alone from two loops on. At four loops a right pole can be refused: it can
    /// contain ζ(4) beside rational numbers, and FMFT and MATAD use different names for the
    /// same constants.
    ///
    /// `normalization` must be one of vakint's three named ones, and
    /// `additional_normalization` a nonzero rational number, real or complex, such as -1, 1/2
    /// or `1i`. The check refuses every other factor without judging it, because one that
    /// does not begin at ε^0 can change which logarithms the poles contain.
    ///
    /// # Errors
    ///
    /// Every error names the graph or subgraph. [`NotLocal`] gives the lowest power that
    /// is not confirmed and all that was found there. The other errors say that the check
    /// cannot proceed: another scheme than `PolePart`, no integrated counterterms, another
    /// normalization than described above, a value without
    /// [coefficients](Self::laurent_coefficients), or a graph with divergent subgraphs that
    /// converges itself or has an edge outside every loop, such as two bubbles joined by a
    /// line.
    ///
    /// [`NotLocal`]: RenormalizationPartError::NotLocal
    ///
    /// # Example
    ///
    /// ```no_run
    /// # use gammalooprs::uv::{RenormalizationPartError, RenormalizationParts};
    /// # fn check(parts: &RenormalizationParts) -> Result<(), RenormalizationPartError> {
    /// for part in parts.subgraphs.iter().flat_map(|parts| parts.values()) {
    ///     part.check_local()?;
    /// }
    /// parts.graph.check_local()
    /// # }
    /// ```
    pub fn check_local(&self) -> Result<(), RenormalizationPartError> {
        if let Some(refusal) = &self.origin.refusal {
            return Err(refusal.clone());
        }
        let no_coefficients = |error| RenormalizationPartError::NoCoefficients {
            part: self.origin.name.clone(),
            source: Box::new(error),
        };
        // Each loop gives the same power of π, so up to three loops a right value has only
        // one.
        let mut powers_of_pi = BTreeSet::new();
        // Every power is a pole times a factor of the graph, so all have to be local.
        for (power, mut coefficient) in self.laurent_coefficients().map_err(no_coefficients)? {
            if self.origin.marked {
                // Terms of different histories cancel only without their labels.
                coefficient = coefficient
                    .replace(function!(GS.ct_marker, W_.a_))
                    .with(Atom::one());
            }
            let coefficient = split_scale_logarithm(&exact_vacuum_constants(&coefficient)).expand();
            // Equal constants can stand as a difference in a denominator.
            if !is_finite(&coefficient) {
                return Err(no_coefficients(RenormalizationPartError::NotFinite));
            }
            let mut names = nonlocal_names(&coefficient);
            let split =
                NumericalEvaluationResult::epsilon_coefficients(coefficient.as_view(), Symbol::PI);
            match split {
                Ok(split) => powers_of_pi.extend(split.into_iter().map(|(power, _)| power)),
                Err(_) => {
                    names.insert(
                        "a dependence on π that cannot be split into integer powers".to_owned(),
                    );
                }
            }
            if powers_of_pi.len() > 1 {
                names.insert("a second power of π".to_owned());
            }
            if !names.is_empty() {
                return Err(RenormalizationPartError::NotLocal {
                    part: self.origin.name.clone(),
                    power,
                    names: names.into_iter().collect::<Vec<_>>().join(", "),
                });
            }
        }
        Ok(())
    }

    pub(crate) fn new(
        expression: Atom,
        structure: IndexedStructure,
        forest_node_count: usize,
        origin: PartOrigin,
    ) -> Self {
        Self {
            expression,
            stats: RenormalizationStats { forest_node_count },
            structure,
            origin,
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

/// Everything in a coefficient that an exact local pole does not contain.
fn nonlocal_names(coefficient: &Atom) -> BTreeSet<String> {
    let name = |symbol: Symbol| {
        let scale = [GS.m_uv_vacuum, GS.m_uv_expansion, GS.mu_r_sq].contains(&symbol);
        let constant = symbol == symbol!("gammalooprs::cl2")
            || symbol.get_namespace() == vakint::NAMESPACE && symbol != vakint_symbol!("Zeta");
        (scale || constant || symbol == Symbol::LOG).then(|| symbol.get_name().to_owned())
    };
    let mut names = coefficient
        .get_all_symbols(true)
        .into_iter()
        .filter_map(name)
        .collect::<BTreeSet<_>>();
    coefficient.visitor(&mut |view| {
        if let AtomView::Num(number) = view
            && let CoefficientView::Float(..) = number.get_coeff_view()
        {
            names.insert("a decimal number".to_owned());
        }
        true
    });
    names
}

/// Writes the constants that exact vacuum integrals leave in one form each, so
/// that they cancel after an expansion of the sum.
///
/// MATAD and AlphaLoop keep functions such as `PolyGamma(1,1)` and use several
/// names for one constant. All replacements are exact, and every other symbol
/// stays as it is.
///
/// # Example
///
/// ```
/// use gammalooprs::initialisation::initialise;
/// use gammalooprs::uv::renormalization::exact_vacuum_constants;
/// use symbolica::parse;
///
/// # fn main() -> color_eyre::Result<()> {
/// initialise()?;
/// let constant = parse!("vakint::PolyGamma(0,1) + vakint::EulerGamma*vakint::Gamma(1)");
/// assert!(exact_vacuum_constants(&constant).is_zero());
/// # Ok(())
/// # }
/// ```
pub fn exact_vacuum_constants(expression: &Atom) -> Atom {
    expression
        .replace(parse!("vakint::Gamma(1)"))
        .with(Atom::one())
        .replace(parse!("vakint::PolyGamma(0,1)"))
        .with(-parse!("vakint::EulerGamma"))
        .replace(parse!("vakint::PolyGamma(1,1)"))
        .with(Atom::var(Symbol::PI).pow(2) / Atom::num(6))
        .replace(parse!("vakint::PolyGamma(2,1)"))
        .with(-Atom::num(2) * parse!("vakint::Zeta(3)"))
        .replace(parse!("vakint::PolyGamma(3,1)"))
        .with(Atom::var(Symbol::PI).pow(4) / Atom::num(15))
        .replace(parse!("vakint::Zeta(2)"))
        .with(Atom::var(Symbol::PI).pow(2) / Atom::num(6))
        .replace(parse!("vakint::Zeta(4)"))
        .with(Atom::var(Symbol::PI).pow(4) / Atom::num(90))
        .replace(parse!("vakint::Sqrt(3)"))
        .with(parse!("3^(1/2)"))
        // MATAD uses om1 = exp(i*pi/3), HI = Im(H), and cl2 = Cl2(pi/3).
        // H(1,0;z) = -Li2(z) - log(z)*log(1-z); the log product is real at om1.
        .replace(parse!("vakint::HI(1,0,vakint::om1)"))
        .with(-parse!("vakint::cl2"))
        // restore_numerator uses this caller symbol for the same Vakint constant.
        .replace(parse!("vakint::cl2"))
        .with(parse!("gammalooprs::cl2"))
        // MATAD's FORM output and master expansions use both exact zeta notations.
        .replace(parse!("vakint::z3"))
        .with(parse!("vakint::Zeta(3)"))
        // Inverting Sqrt(3) produces a separate positive rational-base radical.
        // Put it over the same base so exact coefficient collection can cancel it.
        .replace(parse!("(1/3)^(1/2)"))
        .with(parse!("3^(1/2)") / Atom::num(3))
}

/// Splits the logarithm of mUV²/μ², so that it cancels against the logarithms of
/// mUV and μ² in the same sum.
///
/// This needs mUV > 0 and μ² > 0. Only this ratio is split, which Vakint restores;
/// every other logarithm stays as it is.
///
/// # Example
///
/// ```
/// use gammalooprs::initialisation::initialise;
/// use gammalooprs::utils::GS;
/// use gammalooprs::uv::renormalization::split_scale_logarithm;
/// use symbolica::atom::{Atom, AtomCore, Symbol};
/// use symbolica::function;
///
/// # fn main() -> color_eyre::Result<()> {
/// initialise()?;
/// let ratio = Atom::var(GS.m_uv_vacuum).pow(2) / Atom::var(GS.mu_r_sq);
/// let split = split_scale_logarithm(&function!(Symbol::LOG, ratio));
/// let mass = function!(Symbol::LOG, GS.m_uv_vacuum);
/// assert_eq!(split, Atom::num(2) * mass - function!(Symbol::LOG, GS.mu_r_sq));
/// # Ok(())
/// # }
/// ```
pub fn split_scale_logarithm(expression: &Atom) -> Atom {
    expression
        .replace(function!(
            Symbol::LOG,
            Atom::var(GS.m_uv_vacuum).pow(2) / Atom::var(GS.mu_r_sq)
        ))
        .with(
            Atom::num(2) * function!(Symbol::LOG, GS.m_uv_vacuum)
                - function!(Symbol::LOG, GS.mu_r_sq),
        )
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
    use crate::graph::parse::IntoGraph;
    use crate::initialisation;
    use crate::model::Model;
    use crate::numerator::aind::Aind;
    use crate::settings::global::GenerationSettings;
    use crate::utils;
    use crate::uv::RenormalizationPrescriptionSettings;
    use crate::uv::approx::CutStructure;
    use crate::uv::settings::{AlphaLoopSettings, MATADSettings};
    use idenso::{bis, gamma};
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, mink};
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::float::Float;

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
        massless_parts_with(edges, &exact_poles())
    }

    fn massless_parts_with(
        edges: &str,
        settings: &UVgenerationSettings,
    ) -> Result<RenormalizationParts> {
        initialisation::test_initialise()?;
        let model = utils::load_generic_model("scalars");
        let scope = RenormalizationScope::GraphAndSubgraphs;
        massless_graph(edges, &model)?.renormalization_parts(&model, settings, scope)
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
            let difference = (exact_vacuum_constants(&coefficient) - value).expand();
            assert!(
                difference.is_zero(),
                "ε^{power}: {coefficient} is not {value}"
            );
        }
        for (power, coefficient) in coefficients {
            let coefficient = exact_vacuum_constants(&coefficient).expand();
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
    fn every_pole_of_a_complete_subtraction_is_local() -> Result<()> {
        let parts = massless_parts(NESTED)?;
        for part in parts.subgraphs.iter().flat_map(|parts| parts.values()) {
            assert_eq!(part.check_local(), Ok(()));
        }
        assert_eq!(parts.graph.check_local(), Ok(()));
        // Poles in units of i/(16 pi^2) per loop, with G(a,b) as in the test of the
        // two-loop subgraph:
        // G(1,1) G(1+ε,1) G(1+2ε,1) - G(1,1) G(1+ε,1)/ε + (1/(2ε^2) - 1/(2ε)) G(1,1)
        // has the poles 1/(6ε^3) - 1/(2ε^2) + 2/(3ε).
        let cube = loop_factor().pow(3);
        let expected = [(-3, (-1, 6)), (-2, (1, 2)), (-1, (-2, 3))]
            .map(|(power, number)| (power, &cube * Atom::num(number) * Atom::num(3)));
        assert_coefficients(&parts.graph, &expected)
    }

    #[test]
    fn a_pole_without_one_of_its_histories_is_not_local() -> Result<()> {
        initialisation::test_initialise()?;
        let model = utils::load_generic_model("scalars");
        let graph = massless_graph(NESTED, &model)?;
        let settings = GenerationSettings {
            uv: exact_poles(),
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let mut forest = Wood::new(cuts, &graph, &model, &settings)?.unfold();
        forest.integrate(&graph, &model, utils::vakint()?, &settings.uv)?;
        let subgraph = edges(&[4, 5, 6, 7, 8]).collect::<BTreeSet<_>>();
        // The two-loop pole, and the pole after the subtraction of the bubble.
        let histories = forest.histories(&graph).remove(&subgraph).unwrap();
        assert_eq!(histories.len(), 2);
        let sum = |nodes: &[_]| {
            let origin = PartOrigin {
                name: edge_list(&subgraph),
                marked: false,
                refusal: None,
            };
            forest.sum_of_nodes(nodes.iter().copied(), None, origin, &graph, &settings.uv)
        };
        assert_eq!(sum(&histories)?.check_local(), Ok(()));
        for remaining in histories {
            let error = sum(&[remaining])?.check_local().unwrap_err();
            let RenormalizationPartError::NotLocal { part, power, names } = &error else {
                panic!("{error}");
            };
            assert_eq!((part.as_str(), *power), ("{e4,e5,e6,e7,e8}", -1));
            assert!(names.contains("log"), "{names}");
        }
        Ok(())
    }

    #[test]
    fn markers_do_not_keep_terms_from_cancelling() -> Result<()> {
        let settings = UVgenerationSettings {
            add_marker: true,
            ..exact_poles()
        };
        let parts = massless_parts_with(NESTED, &settings)?;
        assert!(parts.graph.contains_symbol(GS.ct_marker));
        for part in parts.subgraphs.iter().flat_map(|parts| parts.values()) {
            assert_eq!(part.check_local(), Ok(()));
        }
        assert_eq!(parts.graph.check_local(), Ok(()));
        Ok(())
    }

    /// The definition of `MSbar`, as a normalization that can be changed.
    const MSBAR: &str = "(2*𝜋)^(-4*n_loops)*exp(eps*n_loops*log_mu_sq)*𝜋^(eps*n_loops)
        *exp(eps*n_loops*EulerGamma)";

    fn normalizations(normalization: &str, additional: &str) -> UVgenerationSettings {
        let mut settings = exact_poles();
        settings.vakint.normalization = normalization.to_owned();
        settings.vakint.additional_normalization = additional.to_owned();
        settings
    }

    #[test]
    fn poles_are_local_in_each_named_normalization() -> Result<()> {
        for named in ["MSbar", "FMFTandMATAD", "pySecDec"] {
            let parts = massless_parts_with(NESTED, &normalizations(named, "1"))?;
            for part in parts.subgraphs.iter().flat_map(|parts| parts.values()) {
                assert_eq!(part.check_local(), Ok(()), "{named}");
            }
            assert_eq!(parts.graph.check_local(), Ok(()), "{named}");
        }
        Ok(())
    }

    #[test]
    fn an_additional_number_does_not_stop_the_check() -> Result<()> {
        initialisation::test_initialise()?;
        for number in ["1", "-1", "1i", "-2/3", "vakint::𝑖"] {
            let settings = normalizations("MSbar", number);
            assert_eq!(unknown_normalization(&settings.vakint), None, "{number}");
        }
        Ok(())
    }

    #[test]
    fn a_custom_normalization_is_not_checked() -> Result<()> {
        // A factor ε takes the logarithm out of the pole of the two-loop subgraph. What is
        // left looks like a local pole, but it is wrong.
        let settings = normalizations(&format!("{MSBAR}*eps"), "1");
        let parts = massless_parts_with(NESTED, &settings)?;
        assert_eq!(
            parts.subgraph(edges(&[4, 5, 6, 7, 8]))?.check_local(),
            Err(RenormalizationPartError::Normalization {
                part: "subgraph {e4,e5,e6,e7,e8} of massless".to_owned(),
                setting: "vakint.normalization"
            })
        );
        for normalization in [
            MSBAR,
            // Vakint simplifies this to the same factor ε.
            &format!("{MSBAR}*(eps+log(pi^2)-2*log(pi))"),
            "1+*",
            "0",
        ] {
            let settings = normalizations(normalization, "1");
            let refused = Some("vakint.normalization");
            assert_eq!(unknown_normalization(&settings.vakint), refused);
        }
        // Symbolica reads a bare `i` as a variable.
        for additional in ["1+ε", "𝜋", "2^(1/2)", "0.5", "i", "coeff(ε)", "1+*", "0"] {
            let settings = normalizations("MSbar", additional);
            let refused = Some("vakint.additional_normalization");
            assert_eq!(unknown_normalization(&settings.vakint), refused);
        }
        Ok(())
    }

    // A factor 1 + (π^2/12) ε^2 per loop in the one- and two-loop integrals alone, as
    // from one of two evaluators, leaves no logarithm. It adds π^2/24 to the simple pole.
    // With 4/3 more in the bracket this is all of the simple pole, which then has only one
    // power of π, but not the one of the other poles.
    #[test]
    fn a_leftover_pi_squared_is_named() -> Result<()> {
        for square in ["𝜋^2/12", "(4/3+𝜋^2/12)"] {
            let mut settings = exact_poles();
            settings.vakint.normalization =
                format!("{MSBAR}*(1+{square}*eps^2)^(n_loops-3/2*(n_loops-1)*(n_loops-2))");
            let mut graph = massless_parts_with(NESTED, &settings)?.graph;
            // The check does not look at a value with a custom normalization.
            assert!(graph.origin.refusal.take().is_some());
            let error = graph.check_local().unwrap_err().to_string();
            assert!(error.contains("ε^-1") && error.contains("π"), "{error}");
        }
        Ok(())
    }

    // The check has to look for unsubtracted components where the wood looks for
    // divergent ones, whether that includes a dummy edge or not.
    #[test]
    fn an_unsubtracted_component_with_a_dummy_edge_is_seen() -> Result<()> {
        initialisation::test_initialise()?;
        let model = utils::load_generic_model("scalars");
        let mut graph = massless_graph(BUBBLE, &model)?;
        graph.underlying[EdgeIndex::from(3)].is_dummy = true;
        let scope = RenormalizationScope::GraphAndSubgraphs;
        let mut settings = exact_poles();
        let subtracted = graph.renormalization_parts(&model, &settings, scope)?;
        assert_eq!(subtracted.graph.check_local(), Ok(()));
        settings.renormalization_prescription.log_divergent = ApproximationType::Unsubtracted;
        let unsubtracted = graph.renormalization_parts(&model, &settings, scope)?;
        assert_eq!(
            unsubtracted.graph.check_local().is_err(),
            subtracted.subgraph(edges(&[2, 3])).is_ok()
        );
        Ok(())
    }

    #[test]
    fn zeta_values_have_one_form() -> Result<()> {
        initialisation::test_initialise()?;
        for relation in [
            parse!("vakint::PolyGamma(1,1) - vakint::Zeta(2)"),
            parse!("vakint::PolyGamma(2,1) + 2*vakint::Zeta(3)"),
            parse!("vakint::PolyGamma(3,1) - 6*vakint::Zeta(4)"),
        ] {
            assert!(
                exact_vacuum_constants(&relation).expand().is_zero(),
                "{relation}"
            );
        }
        Ok(())
    }

    #[test]
    fn a_planted_scale_or_decimal_is_named() -> Result<()> {
        let parts = massless_parts(BUBBLE)?;
        let part = parts.subgraph(edges(&[2, 3]))?;
        let mass = GS.m_uv_vacuum.get_name().to_owned();
        for (planted, name) in [
            (Atom::var(GS.m_uv_vacuum), mass.clone()),
            // Without `add_marker` this function is no label of a history.
            (function!(GS.ct_marker, GS.m_uv_vacuum), mass),
            (
                Atom::num(Float::with_val(53, 0.5)),
                "a decimal number".into(),
            ),
            (parse!("vakint::cl2"), "gammalooprs::cl2".into()),
            (
                parse!("1/(1+𝜋^2)"),
                "a dependence on π that cannot be split into integer powers".into(),
            ),
            (
                parse!("𝜋^(1/2)"),
                "a dependence on π that cannot be split into integer powers".into(),
            ),
        ] {
            let mut part = part.clone();
            part.expression *= planted;
            let error = part.check_local().unwrap_err().to_string();
            assert!(error.contains("subgraph {e2,e3} of massless"), "{error}");
            assert!(error.contains("ε^-1") && error.contains(&name), "{error}");
        }

        // Two powers of π in one number for Symbolica, a rational polynomial.
        let mut packed = part.clone();
        let number = parse!("1+𝜋^2").set_coefficient_ring(Symbol::PI);
        packed.expression = number / Atom::var(GS.dim_epsilon);
        assert_eq!(
            packed.check_local(),
            Err(RenormalizationPartError::NoCoefficients {
                part: "subgraph {e2,e3} of massless".to_owned(),
                source: Box::new(RenormalizationPartError::NotLaurent),
            })
        );

        // In a factor of order ε the logarithm stands at the power 0.
        let mut evanescent = part.clone();
        evanescent.expression *= Atom::var(GS.dim_hat) * function!(Symbol::LOG, GS.m_uv_vacuum);
        let error = evanescent.check_local().unwrap_err().to_string();
        assert!(error.contains("ε^0") && error.contains("log"), "{error}");

        for (factor, source) in [
            (
                (Atom::one() + Atom::var(GS.dim_epsilon)).pow(-1),
                RenormalizationPartError::NotLaurent,
            ),
            // Two names of one constant.
            (
                parse!("1/(vakint::z3-vakint::Zeta(3))"),
                RenormalizationPartError::NotFinite,
            ),
        ] {
            let mut part = part.clone();
            part.expression *= factor;
            assert_eq!(
                part.check_local(),
                Err(RenormalizationPartError::NoCoefficients {
                    part: "subgraph {e2,e3} of massless".to_owned(),
                    source: Box::new(source),
                })
            );
        }
        Ok(())
    }

    #[test]
    fn a_value_that_is_no_complete_pole_is_refused() -> Result<()> {
        // The graph converges, its bubble {5,6} does not.
        let source = "ext -> A [id=0]; B -> ext [id=1];
            A -> B [id=2]; D -> A [id=3 lmb_id=0]; B -> C [id=4];
            C -> D [id=5 lmb_id=1]; C -> D [id=6];";
        let parts = massless_parts(source)?;
        assert_eq!(parts.subgraph(edges(&[5, 6]))?.check_local(), Ok(()));
        let part = "graph massless".to_string();
        let end = "{e5,e6}".to_string();
        assert_eq!(
            parts.graph.check_local(),
            Err(RenormalizationPartError::PartialSupport {
                part: part.clone(),
                end: end.clone()
            })
        );

        let model = utils::load_generic_model("scalars");
        let mut settings = exact_poles();
        settings.renormalization_prescription.log_divergent = ApproximationType::Unsubtracted;
        let check = |settings: &UVgenerationSettings| -> Result<_> {
            let parts = massless_graph(source, &model)?.renormalization_parts(
                &model,
                settings,
                RenormalizationScope::Graph,
            )?;
            Ok(parts.graph.check_local())
        };
        assert_eq!(
            check(&settings)?,
            Err(RenormalizationPartError::OtherScheme {
                part: part.clone(),
                component: end,
                scheme: ApproximationType::Unsubtracted
            })
        );
        settings.generate_integrated = false;
        assert_eq!(
            check(&settings)?,
            Err(RenormalizationPartError::NotGenerated { part })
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
                PartOrigin {
                    name: "test".into(),
                    marked: false,
                    refusal: None,
                },
            );
            let recovered = part.cooked_tensor()?;
            assert_eq!(recovered.structure(), value.structure());
            assert_eq!(recovered.expression(), value.expression());
        }
        Ok(())
    }
}
