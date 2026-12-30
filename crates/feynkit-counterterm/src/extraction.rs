//! The one-loop extraction chain.

use std::collections::{BTreeMap, HashMap};

use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::{DiagramError, EdgeId, FeynmanDiagram, symbols};
use feynkit_model::{LineForm, Model, UnreadNumerator};
use feynkit_tensor::TensorReducer;
use idenso::color::ColorSimplifySettings;
use idenso::dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::tensor::{AlgebraSettings, SymbolicTensor};
use idenso::{CookMode, CookSettings};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetOps};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibrarySlot, Minkowski, RepName};
use spenso::structure::slot::IsAbstractSlot;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::symbol;

use crate::symbols::{SYMBOLS, power_of};
use crate::{
    CountertermLaurent, CountertermRequest, ExtractionError, LaurentKey, OverallFactor,
    VacuumIntegral,
};

/// The symbolic counterterm extraction of a Feynman diagram (report
/// 02_method sec:m-K and sec:m-algorithm, 03_setup eq:uv-expansion to
/// eq:extraction): the scheme's symbols and the auxiliary mass.
///
/// [`extract`](Self::extract) runs, for the forest element of a
/// [`CountertermRequest`]:
///
/// 1. the Taylor operator `T` to the superficial degree of divergence with the
///    auxiliary mass `M_UV` on every line (FeynKit's `uv_expansion_of`, which
///    has no `gamma5` gate), the graph's overall factor included;
/// 2. the tensor reduction first, on the integrand as generated (report
///    sec:m-K, the tag at any loop order): every occurrence of the loop momentum
///    (slashes, barred and hatted components, scalar products of compact
///    barred or hatted vectors, Levi-Civita arguments) is written through its
///    full components and the embeddings
///    ([`BmhvSpaces::embed_in_full_space`]), and the loop momentum's monomials
///    are reduced in `d` dimensions by FeynKit's unchanged [`TensorReducer`];
///    bosonic `k^2` and `k.p` stay unsplit, and no `d` is ever tagged;
/// 3. the Dirac, colour and Levi-Civita algebra in Idenso's BMHV scheme, once:
///    the embeddings close into barred and hatted metrics or zero, the full
///    pairs left by the reduction are contracted in `d` along an arc without a
///    chiral matrix and split otherwise, and every closed hatted cycle gives
///    `dh` (eq:tensor-red-split). The result does not depend on how the
///    integrand is written (see [`CountertermLaurent`]);
/// 4. the vacuum integrals `int (k^2)^a / (k^2 - M_UV^2)^b` in closed form exact
///    in `eps` ([`VacuumIntegral`], MS-bar measure);
/// 5. `dh -> -2 eta` and `d -> 4 - 2 eps` on scalar factors only (a factor with
///    a representation, such as `mink(d, mu)` or `dot(p(mink(dh)), q(mink(dh)))`,
///    is never rewritten), the coupling values of the request, and the Laurent
///    series in `eps` to the requested depth.
///
/// # Examples
///
/// The evanescent toy subgraph of report sec:m-beyond, `int (q-hat)^2 /
/// ((l^2 - m^2)(q^2 - m^2))` on the s-channel bubble of `phi^4`, gives
/// `N_0 = qhat^2/3`, `N_1 = q^2/6 - m^2` and poles free of `M_UV`; see the
/// integration test `tests/toy_subgraph.rs` for the complete calculation.
///
/// ```
/// use feynkit_counterterm::CountertermExtractor;
/// use idenso::dirac::BmhvSpaces;
/// use symbolica::symbol;
///
/// let spaces = BmhvSpaces::new(symbol!("ext_doc::d"), symbol!("ext_doc::dh"))?;
/// let extractor = CountertermExtractor::new(spaces, symbol!("ext_doc::eps"), symbol!("ext_doc::eta"));
/// assert_eq!(extractor.epsilon().get_name(), "ext_doc::eps");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct CountertermExtractor {
    spaces: BmhvSpaces,
    epsilon: Symbol,
    tag: Symbol,
    uv_mass: Atom,
    scale: Atom,
}

impl CountertermExtractor {
    /// An extractor with the BMHV spaces `d`, `dh`, the regulator `eps` and
    /// the tag `eta`; the auxiliary mass is `feynkit_counterterm::mUV` and the
    /// renormalisation scale `feynkit_counterterm::mu` until set.
    ///
    /// # Examples
    ///
    /// See [`CountertermExtractor`].
    pub fn new(spaces: BmhvSpaces, epsilon: Symbol, tag: Symbol) -> Self {
        Self {
            spaces,
            epsilon,
            tag,
            uv_mass: Atom::var(symbol!("feynkit_counterterm::mUV")),
            scale: Atom::var(symbol!("feynkit_counterterm::mu")),
        }
    }

    /// The extractor declared by a model's regularisation block (`dimension`,
    /// `hat_dimension`, `epsilon`, `evanescent_tag`, `renormalization_scale`).
    ///
    /// # Errors
    ///
    /// [`ExtractionError::MissingSymbol`] if the block or one of the first four
    /// symbols is missing; [`ExtractionError::Bmhv`] if `d` and `dh` coincide.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::{CountertermExtractor, ExtractionError};
    /// use feynkit_model::Model;
    ///
    /// // phi^4 declares no regularisation block.
    /// assert!(matches!(
    ///     CountertermExtractor::from_model(&Model::phi4()),
    ///     Err(ExtractionError::MissingSymbol(_))
    /// ));
    /// ```
    pub fn from_model(model: &Model) -> Result<Self, ExtractionError> {
        let regularization = model
            .regularization()
            .ok_or(ExtractionError::MissingSymbol("regularization"))?;
        let d = regularization
            .dimension
            .ok_or(ExtractionError::MissingSymbol("dimension"))?;
        let dh = regularization
            .hat_dimension
            .ok_or(ExtractionError::MissingSymbol("hat_dimension"))?;
        let tag = regularization
            .evanescent_tag
            .ok_or(ExtractionError::MissingSymbol("evanescent_tag"))?;
        let mut extractor = Self::new(BmhvSpaces::new(d, dh)?, regularization.epsilon, tag);
        if let Some(scale) = regularization.renormalization_scale {
            extractor.scale = Atom::var(scale);
        }
        Ok(extractor)
    }

    /// Use `uv_mass` as the auxiliary mass `M_UV`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::CountertermExtractor;
    /// use idenso::dirac::BmhvSpaces;
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let spaces = BmhvSpaces::new(symbol!("uvm_doc::d"), symbol!("uvm_doc::dh"))?;
    /// let extractor = CountertermExtractor::new(spaces, symbol!("uvm_doc::eps"), symbol!("uvm_doc::eta"))
    ///     .with_uv_mass(Atom::var(symbol!("uvm_doc::M")));
    /// assert_eq!(extractor.uv_mass(), &Atom::var(symbol!("uvm_doc::M")));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn with_uv_mass(mut self, uv_mass: Atom) -> Self {
        self.uv_mass = uv_mass;
        self
    }

    /// Use `scale` as the renormalisation scale `mu` of the MS-bar measure.
    ///
    /// # Examples
    ///
    /// See [`Self::with_uv_mass`].
    #[must_use]
    pub fn with_renormalization_scale(mut self, scale: Atom) -> Self {
        self.scale = scale;
        self
    }

    /// The BMHV spaces `d`, `dh`.
    ///
    /// # Examples
    ///
    /// See [`CountertermExtractor`].
    pub fn spaces(&self) -> &BmhvSpaces {
        &self.spaces
    }

    /// The regulator `eps`.
    ///
    /// # Examples
    ///
    /// See [`CountertermExtractor`].
    pub fn epsilon(&self) -> Symbol {
        self.epsilon
    }

    /// The evanescent tag `eta`.
    ///
    /// # Examples
    ///
    /// See [`CountertermExtractor`].
    pub fn tag(&self) -> Symbol {
        self.tag
    }

    /// The auxiliary mass `M_UV`.
    ///
    /// # Examples
    ///
    /// See [`Self::with_uv_mass`].
    pub fn uv_mass(&self) -> &Atom {
        &self.uv_mass
    }

    /// The renormalisation scale `mu`.
    ///
    /// # Examples
    ///
    /// See [`Self::with_uv_mass`].
    pub fn renormalization_scale(&self) -> &Atom {
        &self.scale
    }

    /// The algebra settings of the scheme: BMHV Dirac algebra with traces
    /// evaluated, colour with explicit `N_c`, Levi-Civita pairs.
    fn algebra_settings(&self) -> AlgebraSettings {
        AlgebraSettings {
            gamma: Some(
                GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(self.spaces)),
            ),
            color: Some(ColorSimplifySettings {
                substitute_cof_dimension_invariants: true,
                ..Default::default()
            }),
            epsilon: true,
            ..Default::default()
        }
    }

    /// Extract the local ultraviolet data of `diagram` (see
    /// [`CountertermExtractor`] for the steps and [`CountertermLaurent`] for the
    /// result and its conventions).
    ///
    /// # Errors
    ///
    /// [`ExtractionError::NotImplemented`] beyond loop order one (see
    /// [`CountertermRequest`]); [`ExtractionError::UnsupportedPropagator`] if the
    /// model file gives an inner line that enters the integral another
    /// denominator than its particle's mass (with the power zero the denominator
    /// does not enter); [`ExtractionError::UnreadPropagatorNumerator`] if an
    /// inner line has a form in the numerator that is not calculated with, and
    /// the request has no numerator of its own;
    /// [`ExtractionError::UnexpectedDenominator`] if a
    /// denominator after `T` is not the vacuum propagator of the loop momentum
    /// (a forest element that is not one-particle irreducible);
    /// [`ExtractionError::LoopMomentumLeft`] if the reduction leaves the loop
    /// momentum outside `k^2`; the diagram's, Idenso's and the reducer's errors.
    ///
    /// # Examples
    ///
    /// See [`CountertermExtractor`] and `tests/toy_subgraph.rs`.
    pub fn extract(
        &self,
        diagram: &FeynmanDiagram,
        request: &CountertermRequest,
    ) -> Result<CountertermLaurent, ExtractionError> {
        let selected = request
            .forest_element()
            .cloned()
            .unwrap_or_else(|| diagram.momentum_subgraph());
        let basis = diagram.momentum_basis_of(&selected)?;
        let loops = basis.loop_edges.len();
        request.check_implemented(loops)?;
        if let Some(numerator) = request.numerator() {
            check_numerator(numerator)?;
        }
        let max_eps_power = request.max_eps_power(loops);
        let empty = || {
            CountertermLaurent::from_coefficients(loops, self.epsilon, self.tag, max_eps_power, [])
        };
        let Some(loop_edge) = basis.loop_edges.first() else {
            return empty();
        };
        check_lines(diagram, &selected, request)?;
        // The degree of the graph counts its own numerators and powers. For those of a request the expansion decides.
        let own = request.numerator().is_none() && request.edge_powers().is_empty();
        if own && diagram.superficial_degree_of_divergence_of(&selected, 4)? < 0 {
            return empty();
        }
        let d = self.spaces.full();
        let full = Minkowski {}.new_rep(d);
        let loop_momentum = symbols::momentum().call((loop_edge.0, full.to_symbolic([])));

        // 1. Taylor operator, in the scheme's full dimension.
        let expanded = diagram.uv_expansion_of(
            &selected,
            &self.uv_mass,
            4,
            request.numerator(),
            request.edge_powers(),
        )?;
        if expanded.is_zero() {
            return empty();
        }
        let expanded = decode_index_labels(&expanded);
        let expanded = self.to_full_dimension(&expanded);
        self.check_dimensions(&expanded)?;
        let integrand = self.vacuum_propagators(&expanded, &loop_momentum)?;
        let integrand = match request.overall_factor() {
            OverallFactor::Included => {
                integrand
                    * evaluate_overall_factor(diagram.overall_factor().as_view())
                    * decode_index_labels(diagram.numerator_prefactor().expression())
            }
            OverallFactor::Omitted => integrand,
        };

        // 2. Loop momenta through their full components and the embeddings,
        // reduction in d: before any Dirac algebra, so that the tag does not
        // depend on whether a loop momentum is written as a slash pair, a
        // scalar product or in reduced form.
        let settings = self.algebra_settings();
        let integrand = SymbolicTensor::infer(integrand.expand())?;
        let embedded = self
            .spaces
            .embed_in_full_space(&integrand, [loop_momentum.clone()])?;
        let reduced = self.reduce(&embedded, &loop_momentum)?;
        let reduced = SymbolicTensor::infer(reduced.expression().expand())?;
        check_split_cost(reduced.expression(), d, request.max_split_gammas())?;

        // 3. The algebra in the BMHV scheme, once (the reduced integrand is
        // expanded: it simplifies several times faster than nested sums). The
        // Lorentz algebra (gamma matrices, Levi-Civita tensors) and the colour
        // algebra act on disjoint factors and run one after the other: Idenso's
        // shared planner does not terminate on some sums with the colour and
        // Levi-Civita identities enabled together (a quark triangle with three
        // external gluons of the one-family Standard Model).
        let reduced = reduced.simplify_algebra(&AlgebraSettings {
            color: None,
            ..settings
        })?;
        let reduced = reduced.simplify_algebra(&AlgebraSettings {
            gamma: None,
            epsilon: false,
            ..self.algebra_settings()
        })?;

        // 4. and 5. Vacuum integrals, substitutions on scalars, Laurent series.
        let integrated = self.integrate(reduced.expression(), &loop_momentum, request)?;
        let coefficients = self.laurent_coefficients(&integrated, loops, max_eps_power)?;
        let coefficients = coefficients
            .into_iter()
            .map(|(key, value)| {
                // The tensor structure is already in the scheme's canonical
                // form; only the pole coefficients, the local data, are
                // brought to canonical dummies, so that equal terms with
                // differently named dummies cancel (the M_UV terms). The
                // coefficients of eps^k, k >= 0, are kept as produced (their
                // canonicalisation dominated the cost of large graphs).
                if key.eps >= 0 {
                    return Ok((key, SymbolicTensor::infer(value.expand())?));
                }
                let canonical = SymbolicTensor::infer(value)?.canonize()?;
                let canonical = SymbolicTensor::infer(canonical.expression().expand())?;
                Ok((
                    key,
                    canonical.simplify_algebra(&AlgebraSettings {
                        color: None,
                        ..self.algebra_settings()
                    })?,
                ))
            })
            .collect::<Result<Vec<_>, ExtractionError>>()?;
        CountertermLaurent::from_coefficients(
            loops,
            self.epsilon,
            self.tag,
            max_eps_power,
            coefficients,
        )
    }

    /// FeynKit writes the scalar products of the Taylor-expanded propagators in
    /// its own dimension symbol; the scheme's full dimension replaces it.
    fn to_full_dimension(&self, expression: &Atom) -> Atom {
        let rest = symbol!("feynkit_counterterm::rest___");
        let mink = Minkowski {}.new_rep(symbols::dimension()).to_symbolic([]);
        let AtomView::Fun(mink) = mink.as_view() else {
            unreachable!("a representation is a function");
        };
        let head = mink.get_symbol();
        expression
            .replace(
                FunctionBuilder::new(head)
                    .add_arg(Atom::var(symbols::dimension()))
                    .add_arg(Atom::var(rest))
                    .finish()
                    .to_pattern(),
            )
            .with(
                FunctionBuilder::new(head)
                    .add_arg(Atom::var(self.spaces.full()))
                    .add_arg(Atom::var(rest))
                    .finish()
                    .to_pattern(),
            )
    }

    /// Refuse an integrand with a Minkowski representation whose dimension is
    /// neither `4` nor one of the scheme's symbols, with the full names: the
    /// symbols passed are then not the model's own, and the reduction or the
    /// scheme would fail later with a misleading message.
    fn check_dimensions(&self, expression: &Atom) -> Result<(), ExtractionError> {
        let head = minkowski_head();
        let allowed = [
            Atom::num(4),
            Atom::var(self.spaces.full()),
            Atom::var(self.spaces.hat()),
        ];
        let mut foreign = None;
        expression.as_view().visitor(&mut |node| {
            if foreign.is_some() {
                return false;
            }
            if let AtomView::Fun(function) = node
                && function.get_symbol() == head
            {
                if let Some(dimension) = function.iter().next()
                    && !allowed.iter().any(|known| known.as_view() == dimension)
                {
                    foreign = Some(match dimension {
                        AtomView::Var(var) => var.get_symbol().get_name().to_string(),
                        other => other.to_string(),
                    });
                }
                return false;
            }
            true
        });
        match foreign {
            Some(found) => Err(ExtractionError::ForeignDimension {
                found,
                full: self.spaces.full().get_name().to_string(),
                hat: self.spaces.hat().get_name().to_string(),
            }),
            None => Ok(()),
        }
    }

    /// Replace every `denom(edge, k, M^2, k^2 - M^2)` by the scalar
    /// `vacuum_propagator^-1`, after checking that it is the vacuum
    /// propagator of the loop momentum.
    fn vacuum_propagators(
        &self,
        expression: &Atom,
        loop_momentum: &Atom,
    ) -> Result<Atom, ExtractionError> {
        let mass_squared = self.uv_mass.pow(Atom::num(2));
        let expected = (FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(loop_momentum)
            .add_arg(loop_momentum)
            .finish()
            - &mass_squared)
            .expand();
        let mut unexpected = None;
        let replaced = expression.replace_map(|node, _, out| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == symbols::denominator()
            {
                let arguments = function.iter().collect::<Vec<_>>();
                let ok = arguments.len() == 4
                    && arguments[2].to_owned().expand() == mass_squared.expand()
                    && (arguments[3].to_owned() - &expected).expand() == Atom::Zero;
                if ok {
                    **out = Atom::var(SYMBOLS.vacuum_propagator).pow(Atom::num(-1));
                } else if unexpected.is_none() {
                    unexpected = Some(node.to_canonical_string());
                }
            }
        });
        match unexpected {
            Some(denominator) => Err(ExtractionError::UnexpectedDenominator(denominator)),
            None => Ok(replaced),
        }
    }

    /// Reduce every monomial of the loop momentum in `d` dimensions with
    /// FeynKit's reducer: per expanded term, the factors that contain the loop
    /// momentum (full components and full scalar products, after
    /// [`BmhvSpaces::embed_in_full_space`]) are reduced together, the other
    /// factors are spectators.
    fn reduce(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        loop_momentum: &Atom,
    ) -> Result<SymbolicTensor<PartialStructure>, ExtractionError> {
        let reducer = TensorReducer::new(Atom::var(self.spaces.full()))
            .with_integrated_vector(loop_momentum.clone())?;
        let head = function_symbol(loop_momentum);
        let mut cache = HashMap::<Atom, Atom>::new();
        let mut terms = Vec::new();
        for term in sum_terms(tensor.expression()) {
            let mut monomial = Atom::one();
            let mut spectators = Atom::one();
            for factor in product_factors(term) {
                if contains_vector(factor, head, loop_momentum) {
                    monomial *= factor;
                } else {
                    spectators *= factor;
                }
            }
            // The reduction of `k^(a_1) ... k^(a_n) (k.p)...` depends on the
            // free indices only through their names: reduce once per pattern,
            // with the indices replaced by placeholders, and rename back.
            let (pattern, renaming) = self.index_pattern(&monomial, head, loop_momentum);
            let reduced = match cache.get(&pattern) {
                Some(reduced) => reduced.clone(),
                None => {
                    let reduced = reducer
                        .reduce(&reducer.admit(pattern.clone())?)?
                        .into_expression()?
                        .into_expression();
                    cache.insert(pattern, reduced.clone());
                    reduced
                }
            };
            terms.push(spectators * replace_literally(&reduced, &renaming));
        }
        Ok(SymbolicTensor::infer(Atom::add_many(&terms))?)
    }

    /// The monomial with the indices of the loop momentum's full components
    /// replaced by placeholders (in order of appearance) and the replacements
    /// that restore them.
    fn index_pattern(
        &self,
        monomial: &Atom,
        head: Symbol,
        loop_momentum: &Atom,
    ) -> (Atom, Vec<(Atom, Atom)>) {
        let mut indices: Vec<Atom> = Vec::new();
        monomial.as_view().visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == head
                && contains_vector(node, head, loop_momentum)
            {
                // A full component `k(..., mink(d, index))`.
                if let Some(AtomView::Fun(slot)) = function.iter().last()
                    && slot.get_nargs() == 2
                    && let Some(index) = slot.iter().nth(1)
                    && !indices.iter().any(|known| known.as_view() == index)
                {
                    indices.push(index.to_owned());
                }
                return false;
            }
            true
        });
        let placeholders = (0..indices.len())
            .map(|n| Atom::var(symbol!(&format!("feynkit_counterterm::slot{n}"))))
            .collect::<Vec<_>>();
        let forward = indices
            .iter()
            .cloned()
            .zip(placeholders.iter().cloned())
            .collect::<Vec<_>>();
        let backward = placeholders.into_iter().zip(indices).collect::<Vec<_>>();
        (replace_literally(monomial, &forward), backward)
    }

    /// Replace `(k^2)^a vacuum_propagator^b` by the rational factor of
    /// [`VacuumIntegral`] (the universal factor is applied with the series),
    /// substitute `d`, `dh` and the coupling values on scalar factors, and
    /// return the sum of `scalar * tensor` terms.
    fn integrate(
        &self,
        expression: &Atom,
        loop_momentum: &Atom,
        request: &CountertermRequest,
    ) -> Result<Atom, ExtractionError> {
        let square = FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(loop_momentum)
            .add_arg(loop_momentum)
            .finish();
        let metric_square = ETS.metric_literal(loop_momentum, loop_momentum);
        let head = function_symbol(loop_momentum);
        let mass_squared = self.uv_mass.pow(Atom::num(2));
        // Literal replacements, never patterns: a symbol named `g_` would be a
        // wildcard.
        let scalar_replacements = [
            (
                Atom::var(self.spaces.full()),
                Atom::num(4) - Atom::num(2) * Atom::var(self.epsilon),
            ),
            (
                Atom::var(self.spaces.hat()),
                Atom::num(-2) * Atom::var(self.tag),
            ),
        ];
        let couplings = request.coupling_values().to_vec();
        let mut terms = Vec::new();
        for term in sum_terms(&expression.expand()) {
            let (mut a, mut b) = (0u32, 0u32);
            let mut scalar = Atom::one();
            let mut tensor = Atom::one();
            for factor in product_factors(term) {
                let (base, exponent) = match factor {
                    AtomView::Pow(power) => {
                        let (base, exponent) = power.get_base_exp();
                        (base, i64::try_from(exponent).ok())
                    }
                    view => (view, Some(1)),
                };
                if let AtomView::Var(var) = base
                    && var.get_symbol() == SYMBOLS.vacuum_propagator
                {
                    b += exponent
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(|| {
                            ExtractionError::LoopMomentumLeft(factor.to_canonical_string())
                        })?;
                    continue;
                }
                if base == square.as_view() || base == metric_square.as_view() {
                    a += exponent
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(|| {
                            ExtractionError::LoopMomentumLeft(factor.to_canonical_string())
                        })?;
                    continue;
                }
                if contains_vector(factor, head, loop_momentum) {
                    return Err(ExtractionError::LoopMomentumLeft(
                        term.to_canonical_string(),
                    ));
                }
                if has_representation(factor) {
                    tensor *= factor;
                } else {
                    scalar *= factor;
                }
            }
            if b == 0 {
                // Scaleless: zero in dimensional regularisation.
                continue;
            }
            let rational = VacuumIntegral::new(a, b)?.rational_factor(self.epsilon, &mass_squared);
            let scalar = replace_literally(
                &replace_literally(&scalar, &scalar_replacements),
                &couplings,
            );
            terms.push(scalar * rational * tensor);
        }
        Ok(Atom::add_many(&terms))
    }

    /// The coefficients `c[r, k]` of the Laurent series of `integrated` times
    /// the universal factor of the vacuum integrals.
    fn laurent_coefficients(
        &self,
        integrated: &Atom,
        loops: usize,
        max_eps_power: i32,
    ) -> Result<BTreeMap<LaurentKey, Atom>, ExtractionError> {
        let shift = i32::try_from(loops).expect("loop counts are small");
        let depth = u32::try_from(max_eps_power + shift).unwrap_or(0);
        let mass_squared = self.uv_mass.pow(Atom::num(2));
        let universal = VacuumIntegral::universal_series(
            self.epsilon,
            &mass_squared,
            &self.scale.pow(Atom::num(2)),
            depth,
        );
        let series = (integrated * universal)
            .series(self.epsilon, Atom::Zero, i64::from(max_eps_power))
            .map_err(|error| ExtractionError::Series(error.to_string()))?
            .to_atom();
        // Shift the poles to non-negative powers to read the coefficients.
        let shifted = (series * Atom::var(self.epsilon).pow(Atom::num(i64::from(shift)))).expand();
        let mut coefficients = BTreeMap::<LaurentKey, Atom>::new();
        for (monomial, coefficient) in
            shifted.coefficient_list::<u32>(&[Atom::var(self.epsilon), Atom::var(self.tag)])
        {
            // A coefficient that still depends on `eps` or `eta` holds a negative
            // power of one of them: a coupling value with a pole, which the depth
            // of the expansion and the keys do not account for.
            if coefficient.contains_symbol(self.epsilon) || coefficient.contains_symbol(self.tag) {
                return Err(ExtractionError::Series(format!(
                    "a negative power of {} or {} beyond the loop poles (a coupling value with a \
                     pole is not supported at this loop order): {monomial} * {coefficient}",
                    Atom::var(self.epsilon),
                    Atom::var(self.tag)
                )));
            }
            let (mut eps, mut tag) = (0i64, 0i64);
            for factor in product_factors(monomial.as_view()) {
                if let Some(power) = power_of(factor, self.epsilon) {
                    eps += power;
                } else if let Some(power) = power_of(factor, self.tag) {
                    tag += power;
                } else {
                    return Err(ExtractionError::Series(format!(
                        "unexpected monomial {monomial}"
                    )));
                }
            }
            let key = LaurentKey {
                tag: u32::try_from(tag).expect("tag powers are non-negative"),
                eps: i32::try_from(eps).expect("eps powers are small") - shift,
            };
            if key.eps > max_eps_power {
                continue;
            }
            let entry = coefficients.entry(key).or_insert(Atom::Zero);
            *entry = &*entry + coefficient;
        }
        Ok(coefficients)
    }
}

/// Replace every occurrence of each `from` by its `to`, matching atoms
/// literally (a symbol whose name ends in `_` is not a wildcard here). The
/// replacements are simultaneous: a replaced part is not visited again.
fn replace_literally(expression: &Atom, replacements: &[(Atom, Atom)]) -> Atom {
    if replacements.is_empty() {
        return expression.clone();
    }
    expression.replace_map(|node, _, out| {
        if let Some((_, to)) = replacements.iter().find(|(from, _)| from.as_view() == node) {
            **out = to.clone();
        }
    })
}

/// The diagram's own index labels (`hedge(..)`, `vertex(..)`) of an
/// expression taken from a diagram. Diagram numerators keep Idenso's
/// reversible index encoding (`NumeratorInterface::admit`); the extraction
/// works on, and returns, the decoded labels, as
/// `NumeratorInterface::export` does. Plain labels are left unchanged.
fn decode_index_labels(expression: &Atom) -> Atom {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
        .uncook(expression.as_view())
}

/// Refuse a forest element with an inner line whose denominator in the model
/// file is not the one of the particle's mass: every line is calculated with
/// `P^2 - M^2`, whatever the file says. A width in the file is not calculated.
/// If the diagram's own numerators are used, a form in them that is not
/// calculated with is refused too.
///
/// Only what enters the integral is refused: nothing of a line that the
/// forest element cuts, and no denominator of a line with the power zero.
fn check_lines(
    diagram: &FeynmanDiagram,
    selected: &SuBitGraph,
    request: &CountertermRequest,
) -> Result<(), ExtractionError> {
    let model = diagram.model();
    let inner = selected.intersection(&diagram.internal_subgraph());
    for (pair, edge, data) in diagram.underlying().iter_edges_of(&inner) {
        if !pair.is_paired() {
            continue;
        }
        let particle = model
            .particle_by_id(data.data.particle)
            .map_err(DiagramError::from)?;
        let found = match model.line_form(particle).map_err(DiagramError::from)? {
            LineForm::Mass | LineForm::MassAndWidth => None,
            LineForm::Other {
                propagator,
                denominator,
            } => Some(format!("the denominator {denominator} in {propagator}")),
            LineForm::Missing => {
                Some("no propagator, neither its own nor one of its antiparticle,".to_owned())
            }
        };
        let power = request.edge_powers().get(&EdgeId(edge.0)).copied();
        if let Some(found) = found
            && power.unwrap_or(data.data.propagator_power as isize) != 0
        {
            return Err(ExtractionError::UnsupportedPropagator {
                edge: edge.0,
                particle: particle.name.clone(),
                found,
            });
        }
        if request.numerator().is_none()
            && let Some(UnreadNumerator {
                part,
                numerator,
                propagator,
            }) = model
                .unread_in_numerator(particle)
                .map_err(DiagramError::from)?
        {
            return Err(ExtractionError::UnreadPropagatorNumerator {
                edge: edge.0,
                particle: particle.name.clone(),
                part,
                numerator,
                propagator,
            });
        }
    }
    Ok(())
}

/// Refuse a supplied numerator whose index slots cannot form a tensor
/// network: per term of its expansion, a slot (representation, dimension,
/// index and orientation) that occurs more than twice, or twice in a
/// representation that is not self-dual (e.g. two upper colour indices
/// `cof(3, i)`; the contraction is `cof(3, i)` with `dind(cof(3, i))`).
/// Spenso panics on such a structure; the check turns it into an error.
fn check_numerator(numerator: &Atom) -> Result<(), ExtractionError> {
    for term in sum_terms(&numerator.expand()) {
        let mut slots: Vec<(Atom, bool, usize)> = Vec::new();
        let mut visit = |node: AtomView<'_>| -> bool {
            let AtomView::Fun(_) = node else {
                return true;
            };
            let Ok(slot) = LibrarySlot::<AbstractIndex>::try_from(node) else {
                return true;
            };
            let self_dual = slot.rep_name().is_self_dual();
            match slots.iter_mut().find(|(known, ..)| known.as_view() == node) {
                Some((_, _, count)) => *count += 1,
                None => slots.push((node.to_owned(), self_dual, 1)),
            }
            false
        };
        for factor in product_factors(term) {
            match factor {
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    let copies = i64::try_from(exponent).unwrap_or(1).max(1);
                    for _ in 0..copies {
                        base.visitor(&mut visit);
                    }
                }
                view => view.visitor(&mut visit),
            }
        }
        if let Some((slot, self_dual, count)) = slots
            .iter()
            .find(|(_, self_dual, count)| *count > 2 || (*count == 2 && !self_dual))
        {
            let reason = if *self_dual {
                format!("occurs {count} times")
            } else {
                format!(
                    "occurs {count} times with the same orientation in a representation that \
                     is not self-dual (contract an index with its dual, dind(...))"
                )
            };
            return Err(ExtractionError::InvalidNumerator(format!(
                "the index slot {} {reason} in the term {}",
                slot.to_canonical_string(),
                truncated(term)
            )));
        }
    }
    Ok(())
}

/// Refuse a term of the reduced integrand that would split more than `limit`
/// full gamma matrices into barred and hatted parts: a term that needs the
/// scheme (a `gamma5`, a projector, or a barred or hatted gamma next to a full
/// one) with more full gamma matrices (a contracted pair counted once, a slash
/// once) than `limit`. Conservative: the count is per term, not per word.
fn check_split_cost(expression: &Atom, full: Symbol, limit: usize) -> Result<(), ExtractionError> {
    for term in sum_terms(expression) {
        let mut full_indices: Vec<Atom> = Vec::new();
        let mut full_slashes = 0usize;
        let mut other_spaces = false;
        let mut chiral = false;
        term.visitor(&mut |node| {
            let AtomView::Fun(function) = node else {
                return true;
            };
            let symbol = function.get_symbol();
            if [AGS.gamma5, AGS.projp, AGS.projm].contains(&symbol) {
                chiral = true;
                return false;
            }
            if symbol != AGS.gamma {
                return true;
            }
            let Some(argument) = function.iter().last() else {
                return false;
            };
            match minkowski_slot(argument) {
                Some((dimension, index)) if dimension == Atom::var(full).as_view() => match index {
                    Some(index) => {
                        if !full_indices.iter().any(|known| known.as_view() == index) {
                            full_indices.push(index.to_owned());
                        }
                    }
                    None => full_slashes += 1,
                },
                Some(_) => other_spaces = true,
                None => {}
            }
            false
        });
        let units = full_indices.len() + full_slashes;
        if (chiral || other_spaces) && units > limit {
            return Err(ExtractionError::SplitLimit {
                units,
                limit,
                term: truncated(term),
            });
        }
    }
    Ok(())
}

/// The head of FeynKit's Minkowski representation `mink`.
fn minkowski_head() -> Symbol {
    let mink = Minkowski {}.new_rep(symbols::dimension()).to_symbolic([]);
    match mink.as_view() {
        AtomView::Fun(mink) => mink.get_symbol(),
        _ => unreachable!("a representation is a function"),
    }
}

/// The dimension of the Minkowski slot `mink(D, i)` or of the compact vector
/// `p(..., mink(D))` that is the argument of a gamma matrix, with the index of
/// a slot.
fn minkowski_slot(argument: AtomView<'_>) -> Option<(AtomView<'_>, Option<AtomView<'_>>)> {
    let head = minkowski_head();
    let (slot, is_slot) = match argument {
        AtomView::Fun(function) if function.get_symbol() == head => (function, true),
        AtomView::Fun(vector) => match vector.iter().last()? {
            AtomView::Fun(slot) if slot.get_symbol() == head => (slot, false),
            _ => return None,
        },
        _ => return None,
    };
    let dimension = slot.iter().next()?;
    Some((dimension, if is_slot { slot.iter().nth(1) } else { None }))
}

/// At most 200 characters of a term, for error messages.
fn truncated(term: AtomView<'_>) -> String {
    let text = term.to_canonical_string();
    if text.chars().count() > 200 {
        format!("{}...", text.chars().take(200).collect::<String>())
    } else {
        text
    }
}

/// The head of a rank-one vector.
fn function_symbol(vector: &Atom) -> Symbol {
    match vector.as_view() {
        AtomView::Fun(function) => function.get_symbol(),
        _ => unreachable!("vectors are functions"),
    }
}

/// Whether `factor` contains an occurrence of the vector `vector` (same head
/// and leading arguments, any last argument).
fn contains_vector(factor: AtomView<'_>, head: Symbol, vector: &Atom) -> bool {
    let AtomView::Fun(reference) = vector.as_view() else {
        return false;
    };
    let leading = reference
        .iter()
        .take(reference.get_nargs() - 1)
        .collect::<Vec<_>>();
    let mut found = false;
    factor.visitor(&mut |node| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = node
            && function.get_symbol() == head
            && function.get_nargs() == reference.get_nargs()
            && function
                .iter()
                .take(leading.len())
                .eq(leading.iter().copied())
        {
            found = true;
            return false;
        }
        true
    });
    found
}

/// Whether `factor` contains a Spenso representation (an index slot or a
/// compact vector), i.e. is part of the tensor structure.
fn has_representation(factor: AtomView<'_>) -> bool {
    let mut found = false;
    factor.visitor(&mut |node| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = node
            && function.get_symbol().has_tag(&SPENSO_TAG.representation)
        {
            found = true;
            return false;
        }
        true
    });
    found
}

fn sum_terms(expression: &Atom) -> Vec<AtomView<'_>> {
    match expression.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view if view == Atom::Zero.as_view() => Vec::new(),
        view => vec![view],
    }
}

fn product_factors(term: AtomView<'_>) -> Vec<AtomView<'_>> {
    match term {
        AtomView::Mul(product) => product.iter().collect(),
        view => vec![view],
    }
}
