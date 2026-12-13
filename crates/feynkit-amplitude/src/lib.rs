//! Diagram-backed symbolic amplitudes, independent of any integration runtime.
//!
//! Expressions are amputated, unintegrated Feynman-rule operators. External
//! wavefunctions are represented by labeled open tensor ports. Squaring keeps
//! the two copies distinct until explicit spin and color completeness sums.

#![forbid(unsafe_code)]

mod color;
mod spin;

pub use color::{ColorRepresentation, ColorSum, ColorSumError};
pub use spin::{AxialReference, SpinSum, SpinSumError};

use feynkit_graph::expressions;
use feynkit_graph::{DiagramError, ExternalState, FeynmanDiagram, symbols};
use feynkit_kinematics::symbols as kinematics_symbols;
use feynkit_model::{Model, ModelError, ParameterType, ParticleId};
use idenso::dirac::GammaSimplifySettings;
use idenso::representations::Bispinor;
use idenso::tensor::SymbolicTensor;
use idenso::tensor::inference::TensorInferenceError;
use idenso::{CookMode, CookSettings};
use linnet::half_edge::involution::HedgePair;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibrarySlot, Minkowski};
use spenso::structure::slot::{DualSlotTo, IsAbstractSlot, ParseableAind};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::id::{Pattern, Replacement};
use symbolica::{function, symbol};
use thiserror::Error;

/// Invalid diagram collection or unsupported external-state operation.
#[derive(Debug, Error)]
pub enum AmplitudeError {
    #[error("an amplitude needs at least one diagram")]
    Empty,
    #[error("diagram '{0}' belongs to a different model")]
    DifferentModel(String),
    #[error("diagram '{0}' has incompatible external states or tensor ports")]
    DifferentExternals(String),
    #[error("diagram '{0}' is already sewn; construct an amplitude from unsewn diagrams")]
    SewnDiagram(String),
    #[error(
        "diagram '{0}' is a selection-only cross-section diagram: a spectator cut selected it, and it has no physical cut to construct an amplitude from"
    )]
    SelectionOnlyDiagram(String),
    #[error("cannot identify external tensor ports in diagram '{0}': {1}")]
    ExternalPorts(String, String),
    #[error("external leg {0} does not exist")]
    UnknownLeg(usize),
    #[error("{kind} states of external leg {index} have already been summed")]
    AlreadySummed { kind: &'static str, index: usize },
    #[error(
        "covariant polarization sums on colored massless vector legs {0:?} keep unphysical states that cancel only against ghosts; give all but one of them a reference"
    )]
    CovariantColoredVectors(Vec<usize>),
    #[error("invalid tensor expression: {0}")]
    Tensor(String),
    #[error("invalid squared-amplitude pairing: {0}")]
    InvalidPairing(String),
    #[error(transparent)]
    Diagram(#[from] DiagramError),
    #[error(transparent)]
    Model(#[from] ModelError),
    #[error(transparent)]
    Spin(#[from] SpinSumError),
    #[error(transparent)]
    Color(#[from] ColorSumError),
}

impl From<TensorInferenceError> for AmplitudeError {
    fn from(error: TensorInferenceError) -> Self {
        Self::Tensor(error.to_string())
    }
}

impl From<idenso::tensor::composition::TensorCompositionError> for AmplitudeError {
    fn from(error: idenso::tensor::composition::TensorCompositionError) -> Self {
        Self::Tensor(error.to_string())
    }
}

impl From<idenso::AdjointError> for AmplitudeError {
    fn from(error: idenso::AdjointError) -> Self {
        Self::Tensor(error.to_string())
    }
}

/// Choices shared by every term. Model-declared real parameters and physical
/// momenta are real automatically; extra scalar assumptions are explicit.
#[derive(Clone, Debug)]
pub struct AmplitudeOptions {
    pub dimension: Dimension,
    pub real: Vec<Atom>,
}

impl Default for AmplitudeOptions {
    fn default() -> Self {
        Self {
            dimension: Dimension::Concrete(4),
            real: Vec::new(),
        }
    }
}

/// Resolved class relation for a constrained amplitude square.
///
/// Classes identify already-selected, weighted terms; they do not infer orders from symbolic
/// expressions. Ordered pairs include both orientations of every off-diagonal interference.
/// Class identifiers remain stable when selection removes every term of a class: that class
/// contributes zero, and its surviving partner does not become unrestricted.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SquaredPairing {
    class_count: usize,
    term_classes: Vec<usize>,
    allowed: BTreeSet<(usize, usize)>,
}

impl SquaredPairing {
    /// Validate class references and symmetry. Duplicate pairs denote the same relation entry
    /// and are counted once. The amplitude constructor separately checks the number of terms.
    pub fn new(
        class_count: usize,
        term_classes: impl IntoIterator<Item = usize>,
        allowed_ordered_pairs: impl IntoIterator<Item = (usize, usize)>,
    ) -> Result<Self, AmplitudeError> {
        let term_classes: Vec<_> = term_classes.into_iter().collect();
        if let Some(&class) = term_classes.iter().find(|&&class| class >= class_count) {
            return Err(AmplitudeError::InvalidPairing(format!(
                "term class {class} is outside {class_count} classes"
            )));
        }
        let allowed: BTreeSet<_> = allowed_ordered_pairs.into_iter().collect();
        for &(left, right) in &allowed {
            if left >= class_count || right >= class_count {
                return Err(AmplitudeError::InvalidPairing(format!(
                    "pair ({left}, {right}) is outside {class_count} classes"
                )));
            }
            if !allowed.contains(&(right, left)) {
                return Err(AmplitudeError::InvalidPairing(format!(
                    "pair ({left}, {right}) has no reverse pair"
                )));
            }
        }
        Ok(Self {
            class_count,
            term_classes,
            allowed,
        })
    }

    pub fn class_count(&self) -> usize {
        self.class_count
    }

    pub fn term_classes(&self) -> &[usize] {
        &self.term_classes
    }

    pub fn allowed_pairs(&self) -> &BTreeSet<(usize, usize)> {
        &self.allowed
    }

    fn class_sums(
        &self,
        terms: &[SymbolicTensor<PartialStructure>],
    ) -> Result<BTreeMap<usize, SymbolicTensor<PartialStructure>>, AmplitudeError> {
        let mut classes = BTreeMap::<usize, SymbolicTensor<PartialStructure>>::new();
        for (&class, term) in self.term_classes.iter().zip(terms) {
            let sum = match classes.remove(&class) {
                Some(sum) => sum.try_add(term)?,
                None => term.clone(),
            };
            classes.insert(class, sum);
        }
        Ok(classes)
    }
}

/// A physical external state, independent of a diagram's half-edge numbering.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AmplitudeLeg {
    pub index: usize,
    pub particle: ParticleId,
    /// The [`DiagramEdge::effective_mass`](feynkit_graph::DiagramEdge::effective_mass) of
    /// the leg's edge, which its spin sum uses: its mass override, otherwise the
    /// particle's model mass, with a massless particle's mass written as `0`. Implicit and
    /// explicitly stated equal masses therefore describe the same external state.
    pub mass: Atom,
    pub state: ExternalState,
    pub slots: Vec<LibrarySlot<AbstractIndex>>,
    pub tensor_index: AbstractIndex,
}

impl AmplitudeLeg {
    /// Physical incoming/outgoing momentum, with the external leg's stable label.
    pub fn momentum(&self) -> Atom {
        kinematics_symbols::external_momentum().call(self.index)
    }

    /// Common bare label for this leg's spin and color ports.
    pub fn index_atom(&self) -> Atom {
        self.tensor_index.to_atom()
    }

    fn color_slot(&self) -> Option<LibrarySlot<AbstractIndex>> {
        self.slots
            .iter()
            .copied()
            .find(|s| s.rep_name() != Bispinor {}.into() && s.rep_name() != Minkowski {}.into())
    }
}

/// A coherent sum of weighted, amputated diagram operators.
///
/// Source diagrams and individual terms remain available. Overall factors are
/// applied exactly once; the diagnostic automorphism order is not another weight.
#[derive(Clone, Debug)]
pub struct Amplitude {
    diagrams: Vec<Arc<FeynmanDiagram>>,
    terms: Vec<SymbolicTensor<PartialStructure>>,
    legs: Vec<AmplitudeLeg>,
    options: AmplitudeOptions,
    conjugated: bool,
    pairing: Option<SquaredPairing>,
}

impl Amplitude {
    pub fn from_diagram(diagram: impl Into<Arc<FeynmanDiagram>>) -> Result<Self, AmplitudeError> {
        Self::from_diagrams([diagram.into()])
    }

    pub fn from_diagrams(
        diagrams: impl IntoIterator<Item = Arc<FeynmanDiagram>>,
    ) -> Result<Self, AmplitudeError> {
        Self::new(diagrams, AmplitudeOptions::default())
    }

    pub fn new(
        diagrams: impl IntoIterator<Item = Arc<FeynmanDiagram>>,
        options: AmplitudeOptions,
    ) -> Result<Self, AmplitudeError> {
        let diagrams: Vec<_> = diagrams.into_iter().collect();
        let first = diagrams.first().ok_or(AmplitudeError::Empty)?;
        let fingerprint = first.model().fingerprint();
        let mut terms = Vec::with_capacity(diagrams.len());
        let mut legs = Vec::new();
        for diagram in &diagrams {
            diagram.validate()?;
            if !Arc::ptr_eq(&first.model_arc(), &diagram.model_arc())
                && diagram.model().fingerprint() != fingerprint
            {
                return Err(AmplitudeError::DifferentModel(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                ));
            }
            let (term, external) = Self::diagram_term(diagram, &options)?;
            if terms.is_empty() {
                legs = external;
            } else if legs != external {
                return Err(AmplitudeError::DifferentExternals(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                ));
            }
            terms.push(term);
        }
        Ok(Self {
            diagrams,
            terms,
            legs,
            options,
            conjugated: false,
            pairing: None,
        })
    }

    /// Attach a resolved collection policy. Raw-list constructors remain unrestricted.
    /// Terms and their classes must have the same order after selection or grouping.
    pub fn with_pairing(mut self, pairing: SquaredPairing) -> Result<Self, AmplitudeError> {
        if pairing.term_classes.len() != self.terms.len() {
            return Err(AmplitudeError::InvalidPairing(format!(
                "{} term classes for {} amplitude terms",
                pairing.term_classes.len(),
                self.terms.len()
            )));
        }
        self.pairing = Some(pairing);
        Ok(self)
    }

    pub fn pairing(&self) -> Option<&SquaredPairing> {
        self.pairing.as_ref()
    }

    pub fn diagrams(&self) -> &[Arc<FeynmanDiagram>] {
        &self.diagrams
    }
    pub fn terms(&self) -> &[SymbolicTensor<PartialStructure>] {
        &self.terms
    }
    pub fn legs(&self) -> &[AmplitudeLeg] {
        &self.legs
    }
    pub fn model(&self) -> &Model {
        self.diagrams[0].model()
    }
    pub fn dimension(&self) -> Dimension {
        self.options.dimension
    }
    pub fn is_conjugated(&self) -> bool {
        self.conjugated
    }

    /// The coherent retained amplitude. A transferred pairing constrains only its square.
    pub fn expression(&self) -> Result<SymbolicTensor<PartialStructure>, AmplitudeError> {
        let (first, rest) = self.terms.split_first().ok_or(AmplitudeError::Empty)?;
        rest.iter()
            .try_fold(first.clone(), |sum, term| Ok(sum.try_add(term)?))
    }

    /// Open tensor slots in physical external-leg order, retaining graph identities.
    pub fn structure(&self) -> PartialStructure {
        PartialStructure::from_logical_slots(
            self.legs
                .iter()
                .flat_map(|leg| &leg.slots)
                .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind))),
        )
    }

    /// Dirac adjunction preserves physical leg identities, including across
    /// diagrams with different open-fermion-chain pairings. Color conjugation
    /// and reversal of complex scalar coefficients are delegated to Idenso.
    pub fn conjugate(&self) -> Result<Self, AmplitudeError> {
        let mut result = self.clone();
        for leg in &mut result.legs {
            leg.slots = leg.slots.iter().map(|slot| slot.dual()).collect();
            leg.slots.sort();
        }
        let interface = result.structure();
        let settings = GammaSimplifySettings {
            gamma0: true,
            evaluate_traces: false,
            ..GammaSimplifySettings::default()
        };
        result.terms = self
            .terms
            .iter()
            .map(|term| {
                let adjoint = term.dirac_adjoint(true)?;
                let adjoint = self.apply_reality(&adjoint)?;
                // Physical leg labels and their declared order belong to the
                // amplitude. The shared scheduler owns gamma/metric cleanup.
                adjoint
                    .with_produced_parts(adjoint.expression().clone(), interface.clone(), |slot| {
                        slot
                    })
                    .and_then(|value| {
                        value.simplify_algebra(&idenso::tensor::AlgebraSettings {
                            gamma: Some(settings),
                            epsilon: settings.output == idenso::dirac::GammaOutput::Reduced,
                            ..Default::default()
                        })
                    })
                    .and_then(|value| {
                        value.contract(idenso::tensor::ContractSettings {
                            collect_chains: false,
                            collect_traces: false,
                            ..Default::default()
                        })
                    })
                    .map_err(|error| AmplitudeError::Tensor(error.to_string()))
            })
            .collect::<Result<_, AmplitudeError>>()?;
        result.conjugated = !self.conjugated;
        Ok(result)
    }

    pub fn squared(&self) -> Result<SquaredAmplitude, AmplitudeError> {
        // Keep a consistent ket/bra convention even when called on the adjoint.
        let amplitude = if self.conjugated {
            self.conjugate()?
        } else {
            self.clone()
        };
        let adjoint = amplitude.conjugate()?;
        // Loop variables in two independent loop integrals must not be identified.
        let bra = |expression: SymbolicTensor<PartialStructure>| {
            let bra = expression.wrap_indices(Self::bra(), false)?;
            let bra = bra.map_produced_expression(&HashMap::new(), |node| {
                let AtomView::Fun(function) = node else {
                    return Ok(None);
                };
                if function.get_symbol() != kinematics_symbols::loop_momentum() {
                    return Ok(None);
                }
                let mut arguments = function.iter();
                let Some(index) = arguments.next() else {
                    return Ok(None);
                };
                Ok::<_, TensorInferenceError>(Some(
                    FunctionBuilder::new(function.get_symbol())
                        .add_arg(Self::bra().call(index))
                        .add_args(arguments)
                        .finish(),
                ))
            })?;
            Ok::<_, AmplitudeError>(bra)
        };
        let coherent = || -> Result<SymbolicTensor<PartialStructure>, AmplitudeError> {
            Ok(amplitude
                .expression()?
                .multiply(&bra(adjoint.expression()?)?)?)
        };
        let expression = if let Some(pairing) = &amplitude.pairing {
            // Terms already include their overall factors. Sum each class before multiplying,
            // and retain both ordered cross terms rather than assuming a real interference.
            let ket = pairing.class_sums(&amplitude.terms)?;
            let bra = pairing
                .class_sums(&adjoint.terms)?
                .into_iter()
                .map(|(class, expression)| Ok((class, bra(expression)?)))
                .collect::<Result<BTreeMap<_, _>, AmplitudeError>>()?;
            let mut products = pairing
                .allowed
                .iter()
                .filter_map(|(left, right)| Some(ket.get(left)?.multiply(bra.get(right)?)));
            match products.next() {
                Some(first) => products.try_fold(first?, |sum, product| {
                    Ok::<_, AmplitudeError>(sum.try_add(&product?)?)
                })?,
                // No allowed interference survives: a zero with the interface of the square.
                None => {
                    let square = coherent()?;
                    square.with_produced_expression(Atom::Zero)?
                }
            }
        } else {
            coherent()?
        };
        Ok(SquaredAmplitude {
            amplitude,
            expression,
            spin_summed: BTreeSet::new(),
            covariant_colored: BTreeSet::new(),
            color_summed: BTreeSet::new(),
        })
    }

    fn bra() -> Symbol {
        symbol!("feynkit_amplitude::bra")
    }

    fn apply_reality(
        &self,
        expression: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, AmplitudeError> {
        let conjugate = symbol!("spenso::conj");
        let mut rules = Vec::new();
        for parameter in self
            .model()
            .parameters()
            .iter()
            .filter(|p| p.parameter_type == ParameterType::Real)
        {
            let real = Atom::var(symbol!(&format!("UFO::{}", parameter.name)));
            // Model and user assumptions identify exact expressions. Their
            // names may end in underscores without becoming pattern wildcards.
            rules.push(Replacement::new(
                Pattern::Literal(conjugate.call(&real)),
                Pattern::Literal(real),
            ));
        }
        for real in &self.options.real {
            rules.push(Replacement::new(
                Pattern::Literal(conjugate.call(real)),
                Pattern::Literal(real.clone()),
            ));
        }
        let args = symbol!("feynkit_amplitude::args___");
        for head in [
            kinematics_symbols::external_momentum(),
            kinematics_symbols::loop_momentum(),
        ] {
            let vector = head.call(args);
            rules.push(Replacement::new(
                conjugate.call(&vector).to_pattern(),
                vector,
            ));
        }
        // The metric is real. Compact products of the known physical momentum
        // families are real even though arbitrary user tensor products need not be.
        let left = symbol!("feynkit_amplitude::left___");
        let right = symbol!("feynkit_amplitude::right___");
        for p in [
            kinematics_symbols::external_momentum(),
            kinematics_symbols::loop_momentum(),
        ] {
            for q in [
                kinematics_symbols::external_momentum(),
                kinematics_symbols::loop_momentum(),
            ] {
                let dot = function!(SPENSO_TAG.dot, p.call(left), q.call(right));
                rules.push(Replacement::new(conjugate.call(&dot).to_pattern(), dot));
            }
        }
        let dimension = self.options.dimension.to_symbolic();
        rules.push(Replacement::new(
            Pattern::Literal(conjugate.call(&dimension)),
            Pattern::Literal(dimension),
        ));
        Ok(if self.options.real.is_empty() {
            expression.map_produced_expression(&HashMap::new(), |node| {
                let rewritten = node.replace_multiple(&rules);
                Ok::<_, TensorInferenceError>((rewritten.as_view() != node).then_some(rewritten))
            })?
        } else {
            // User assumptions may name arbitrary tensor expressions.
            expression.with_checked_expression(expression.expression().replace_multiple(rules))?
        })
    }

    fn diagram_term(
        diagram: &FeynmanDiagram,
        options: &AmplitudeOptions,
    ) -> Result<(SymbolicTensor<PartialStructure>, Vec<AmplitudeLeg>), AmplitudeError> {
        if diagram.is_selection_only() {
            return Err(AmplitudeError::SelectionOnlyDiagram(
                diagram.name().unwrap_or("<unnamed>").to_owned(),
            ));
        }
        if !diagram.cuts().is_empty() {
            return Err(AmplitudeError::SewnDiagram(
                diagram.name().unwrap_or("<unnamed>").to_owned(),
            ));
        }
        // The prefactor is written independently of the numerator fragments.
        let prefactor = diagram
            .numerator_prefactor()
            .claim_private_indices(symbols::numerator_prefactor_scope())?;
        let numerator = diagram
            .numerator()?
            .multiply(&prefactor)?
            .with_lorentz_dimension(options.dimension)?;
        let ports = numerator
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| {
                let PartialIndex::Explicit(index) = slot.aind else {
                    return Err(AmplitudeError::ExternalPorts(
                        diagram.name().unwrap_or("<unnamed>").to_owned(),
                        "physical external ports need explicit leg identities".into(),
                    ));
                };
                Ok(slot.rep().slot::<AbstractIndex, _>(index))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let mut legs = BTreeMap::new();
        let mut identified = 0;
        for (pair, _, edge) in diagram.underlying().iter_edges() {
            let Some(external) = &edge.data.external else {
                continue;
            };
            let HedgePair::Unpaired { hedge, .. } = pair else {
                return Err(AmplitudeError::SewnDiagram(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                ));
            };
            let old_index = symbols::hedge_index().call((hedge.0, 1));
            let mut leg = AmplitudeLeg {
                index: external.index,
                particle: edge.data.particle,
                mass: edge.data.effective_mass(diagram.model())?,
                state: external.state,
                slots: Vec::new(),
                tensor_index: AbstractIndex::try_from(old_index.as_view())
                    .map_err(|e| AmplitudeError::Tensor(e.to_string()))?,
            };
            for slot in ports
                .iter()
                .filter(|s| cooking.uncook(s.aind.to_atom().as_view()) == old_index)
            {
                leg.tensor_index = slot.aind;
                leg.slots.push(*slot);
                identified += 1;
            }
            leg.slots.sort();
            let particle = diagram.model().particle_by_id(leg.particle)?;
            let expected = usize::from(particle.spin != 1) + usize::from(particle.color != 1);
            if leg.slots.len() != expected || legs.insert(leg.index, leg).is_some() {
                return Err(AmplitudeError::ExternalPorts(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                    "missing, duplicate, or unsupported external slots".into(),
                ));
            }
        }
        if identified != ports.len() {
            return Err(AmplitudeError::ExternalPorts(
                diagram.name().unwrap_or("<unnamed>").to_owned(),
                "unassigned open tensor slots".into(),
            ));
        }
        let basis = diagram.loop_momentum_basis();
        let mut momentum_rules = Vec::new();
        let args = symbol!("feynkit_amplitude::momentum_args___");
        for (position, edge) in basis.external_edges.iter().enumerate() {
            let external = diagram
                .edges()
                .find(|(id, _, _)| id == edge)
                .and_then(|(_, _, e)| e.external.as_ref())
                .expect("validated external basis edge");
            momentum_rules.push(Replacement::new(
                function!(kinematics_symbols::external_momentum(), position, args).to_pattern(),
                function!(
                    kinematics_symbols::external_momentum(),
                    external.index,
                    args
                ),
            ));
        }
        let denominator = diagram.denominator_of_in_dimension(
            &diagram.internal_subgraph(),
            &BTreeMap::new(),
            options.dimension,
        )?;
        let [a, b, c, d] = ["den_edge_", "den_momentum_", "den_mass_", "den_value_"]
            .map(|s| symbol!(&format!("feynkit_amplitude::{s}")));
        let denominator = denominator
            .replace(function!(symbols::denominator(), a, b, c, d))
            .with(d);
        let factor = expressions::evaluate_overall_factor(diagram.overall_factor().as_view());
        // Overall factors and coupling definitions come from user input.
        let numerator = numerator.with_checked_expression(
            diagram
                .model()
                .expand_couplings(&(factor * numerator.expression() / denominator)),
        )?;
        let numerator = basis.route_tensor(&numerator)?;
        let numerator = numerator.map_produced_expression(&HashMap::new(), |node| {
            if !matches!(node, AtomView::Fun(function) if function.get_symbol() == kinematics_symbols::external_momentum()) {
                return Ok(None);
            }
            let mapped = node.replace_multiple(&momentum_rules);
            Ok::<_, TensorInferenceError>((mapped.as_view() != node).then_some(mapped))
        })?;
        let legs = legs.into_values().collect::<Vec<_>>();
        let interface = PartialStructure::from_logical_slots(
            legs.iter()
                .flat_map(|leg| &leg.slots)
                .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind))),
        );
        let numerator =
            numerator
                .with_produced_parts(numerator.expression().clone(), interface, |slot| slot)?;
        Ok((numerator, legs))
    }
}

/// The resolved allowed interference of an amplitude and its adjoint, with independent ports.
/// Without a pairing policy this is the full coherent product.
#[derive(Clone, Debug)]
pub struct SquaredAmplitude {
    amplitude: Amplitude,
    expression: SymbolicTensor<PartialStructure>,
    spin_summed: BTreeSet<usize>,
    /// Colored massless vector legs closed with the covariant `-g` sum.
    covariant_colored: BTreeSet<usize>,
    color_summed: BTreeSet<usize>,
}

impl SquaredAmplitude {
    pub fn from_diagram(diagram: impl Into<Arc<FeynmanDiagram>>) -> Result<Self, AmplitudeError> {
        Amplitude::from_diagram(diagram)?.squared()
    }
    pub fn amplitude(&self) -> &Amplitude {
        &self.amplitude
    }
    pub fn expression(&self) -> &SymbolicTensor<PartialStructure> {
        &self.expression
    }
    pub fn spin_summed(&self) -> &BTreeSet<usize> {
        &self.spin_summed
    }
    pub fn color_summed(&self) -> &BTreeSet<usize> {
        &self.color_summed
    }

    /// Close selected physical spin ports. Repeated sums are errors, preventing
    /// accidental repeated averaging. References/spin vectors use unindexed momenta.
    ///
    /// A massless vector leg without a reference gets the covariant sum `-g`.
    /// Using it requires a gauge-invariant amplitude and the corresponding Ward
    /// identity. Multiple covariant colored-vector sums retain unphysical
    /// contributions that require external ghosts. Across all sums of this
    /// square, at most one colored massless vector leg may omit its reference;
    /// more is an [`AmplitudeError::CovariantColoredVectors`] error.
    /// Multiple QED photons can use covariant sums under their Ward identities.
    /// This guard uses the model's color representations; it does not establish
    /// gauge invariance for a custom model or an incomplete set of diagrams.
    pub fn sum_spins(
        &self,
        legs: &[usize],
        average_initial: bool,
        references: &BTreeMap<usize, Atom>,
        spin_vectors: &BTreeMap<usize, Atom>,
    ) -> Result<Self, AmplitudeError> {
        let mut result = self.clone();
        for &index in references.keys().chain(spin_vectors.keys()) {
            if !legs.contains(&index) {
                return Err(AmplitudeError::UnknownLeg(index));
            }
        }
        for &index in legs {
            let leg = self.leg(index)?;
            if !result.spin_summed.insert(index) {
                return Err(AmplitudeError::AlreadySummed {
                    kind: "spin",
                    index,
                });
            }
            let particle = self.amplitude.model().particle_by_id(leg.particle)?;
            if particle.spin == 3
                && particle.color.unsigned_abs() != 1
                && leg.mass.is_zero()
                && !references.contains_key(&index)
            {
                result.covariant_colored.insert(index);
            }
            let sum = SpinSum::new(particle, self.amplitude.model())?
                .with_mass(leg.mass.clone())?
                .with_dimension(&self.amplitude.dimension().to_symbolic())?
                .averaged(average_initial && leg.state == ExternalState::Incoming);
            let [ket, bra] = [
                leg.index_atom(),
                leg.tensor_index.scoped(Amplitude::bra()).to_atom(),
            ];
            let column = (leg.state == ExternalState::Incoming) != particle.is_antiparticle();
            let indices = if column { [ket, bra] } else { [bra, ket] };
            // Scalars contribute one; unsupported spins still report an error.
            let expression = sum.expression(
                &leg.momentum(),
                indices,
                references.get(&index),
                spin_vectors.get(&index),
            )?;
            let completeness =
                if references.contains_key(&index) || spin_vectors.contains_key(&index) {
                    // These raw user vectors have not passed tensor admission.
                    SymbolicTensor::infer(expression)?
                } else {
                    let ports = leg
                        .slots
                        .iter()
                        .filter(|slot| {
                            slot.rep_name() == Bispinor {}.into()
                                || slot.rep_name() == Minkowski {}.into()
                        })
                        .flat_map(|slot| {
                            [leg.tensor_index, leg.tensor_index.scoped(Amplitude::bra())]
                                .map(|index| slot.rep().slot(PartialIndex::Explicit(index)))
                        });
                    SymbolicTensor::from_produced_parts(
                        expression,
                        PartialStructure::from_logical_slots(ports),
                    )?
                };
            result.expression = result.expression.multiply(&completeness)?;
        }
        if result.covariant_colored.len() > 1 {
            return Err(AmplitudeError::CovariantColoredVectors(
                result.covariant_colored.into_iter().collect(),
            ));
        }
        Ok(result)
    }

    /// Close selected color ports using their actual dual representations.
    pub fn sum_colors(
        &self,
        legs: &[usize],
        average_initial: bool,
    ) -> Result<Self, AmplitudeError> {
        let mut result = self.clone();
        for &index in legs {
            let leg = self.leg(index)?;
            if !result.color_summed.insert(index) {
                return Err(AmplitudeError::AlreadySummed {
                    kind: "color",
                    index,
                });
            }
            let particle = self.amplitude.model().particle_by_id(leg.particle)?;
            ColorSum::new(particle)?;
            if let Some(slot) = leg.color_slot() {
                let mut left = slot.dual();
                left.aind = leg.tensor_index;
                let mut right = slot;
                right.aind = leg.tensor_index.scoped(Amplitude::bra());
                let completeness = SymbolicTensor::from_produced_parts(
                    ETS.metric(left.to_atom(), right.to_atom()),
                    PartialStructure::from_logical_slots(
                        [left, right]
                            .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind))),
                    ),
                )?;
                result.expression = result.expression.multiply(&completeness)?;
                if average_initial && leg.state == ExternalState::Incoming {
                    result.expression = result.expression.with_produced_expression(
                        result.expression.expression() / Atom::num(particle.color.unsigned_abs()),
                    )?;
                }
            }
        }
        Ok(result)
    }

    fn leg(&self, index: usize) -> Result<&AmplitudeLeg, AmplitudeError> {
        self.amplitude
            .legs
            .iter()
            .find(|l| l.index == index)
            .ok_or(AmplitudeError::UnknownLeg(index))
    }
}

#[cfg(test)]
mod pairing_tests {
    use super::*;
    use symbolica::parse;

    // Reuse the scalar DOT boundary from the existing generator amplitude tests. Each source
    // numerator stays factorized; only derived scalar squares are expanded for exact comparison.
    fn scalars(terms: &[(&str, i64)]) -> Amplitude {
        let model = Arc::new(
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
        );
        Amplitude::from_diagrams(terms.iter().map(|(term, factor)| {
            Arc::new(
                FeynmanDiagram::from_dot(
                    Arc::clone(&model),
                    &format!(
                        r#"digraph {{
                        a [num="amplitude_pairing_test::{term}"];
                        ext [style=invis];
                        ext -> a [particle="H"];
                        a -> ext [particle="H"];
                        a -> ext [particle="H"];
                    }}"#
                    ),
                )
                .unwrap()
                .with_overall_factor(Atom::num(*factor)),
            )
        }))
        .unwrap()
    }

    #[test]
    fn pairing_validates_references_symmetry_and_term_count() {
        for invalid in [
            SquaredPairing::new(2, [2], []),
            SquaredPairing::new(2, [0], [(0, 2), (2, 0)]),
            SquaredPairing::new(2, [0, 1], [(0, 1)]),
            SquaredPairing::new(0, [0], []),
        ] {
            assert!(matches!(invalid, Err(AmplitudeError::InvalidPairing(_))));
        }
        let pairing = SquaredPairing::new(2, [0, 1], [(0, 1), (1, 0), (0, 1)]).unwrap();
        assert_eq!(pairing.class_count(), 2);
        assert_eq!(pairing.term_classes(), &[0, 1]);
        assert_eq!(pairing.allowed_pairs().len(), 2);
        assert!(matches!(
            scalars(&[("a", 1)]).with_pairing(pairing),
            Err(AmplitudeError::InvalidPairing(_))
        ));
        assert!(SquaredPairing::new(0, [], []).is_ok());
        // The existing empty-amplitude error remains independent of the pairing relation.
        assert!(matches!(
            Amplitude::from_diagrams([]),
            Err(AmplitudeError::Empty)
        ));
    }

    #[test]
    fn constrained_square_preserves_oriented_complex_interference_and_class_sums() {
        // The two a occurrences and b share one class; c is its partner. Two d occurrences
        // share a diagonal class. Every overall factor and ordered interference occurs once.
        let amplitude = scalars(&[("a", 2), ("a", 5), ("b", 3), ("c", 7), ("d", 11), ("d", 2)])
            .with_pairing(
                SquaredPairing::new(4, [1, 1, 1, 3, 2, 2], [(1, 3), (3, 1), (2, 2)]).unwrap(),
            )
            .unwrap();
        let expected = parse!(
            "49*amplitude_pairing_test::a*spenso::conj(amplitude_pairing_test::c)\
             +21*amplitude_pairing_test::b*spenso::conj(amplitude_pairing_test::c)\
             +49*amplitude_pairing_test::c*spenso::conj(amplitude_pairing_test::a)\
             +21*amplitude_pairing_test::c*spenso::conj(amplitude_pairing_test::b)\
             +169*amplitude_pairing_test::d*spenso::conj(amplitude_pairing_test::d)"
        );
        let square = amplitude.squared().unwrap();
        assert!(
            (square.expression().expression() - &expected)
                .expand()
                .is_zero(),
            "every scalar coefficient, including forbidden diagonals, must agree exactly"
        );
        assert_eq!(square.amplitude().pairing(), amplitude.pairing());
        let coherent = parse!(
            "7*amplitude_pairing_test::a+3*amplitude_pairing_test::b\
             +7*amplitude_pairing_test::c+13*amplitude_pairing_test::d"
        );
        assert_eq!(amplitude.expression().unwrap().expression(), &coherent);
        let adjoint = amplitude.conjugate().unwrap();
        assert_eq!(adjoint.pairing(), amplitude.pairing());
        assert_eq!(adjoint.clone().pairing(), amplitude.pairing());
        assert_eq!(
            adjoint
                .conjugate()
                .unwrap()
                .expression()
                .unwrap()
                .expression(),
            &coherent
        );
        assert!(
            (adjoint.squared().unwrap().expression().expression() - &expected)
                .expand()
                .is_zero()
        );
    }

    #[test]
    fn a_removed_partner_contributes_zero_without_restoring_unrestricted_pairing() {
        let relation = [(1, 3), (3, 1)];
        let amplitude = scalars(&[("a", 2)])
            .with_pairing(SquaredPairing::new(4, [1], relation).unwrap())
            .unwrap();
        assert!(!amplitude.expression().unwrap().is_zero());
        assert!(amplitude.squared().unwrap().expression().is_zero());
        assert_eq!(amplitude.pairing().unwrap().allowed_pairs().len(), 2);
        let empty_relation = scalars(&[("a", 2)])
            .with_pairing(SquaredPairing::new(1, [0], []).unwrap())
            .unwrap();
        assert!(empty_relation.squared().unwrap().expression().is_zero());
    }

    #[test]
    fn raw_lists_remain_unrestricted_and_keep_full_interference() {
        let amplitude = scalars(&[("a", 2), ("b", 3)]);
        assert!(amplitude.pairing().is_none());
        let expected = parse!(
            "(2*amplitude_pairing_test::a+3*amplitude_pairing_test::b)\
             *(2*spenso::conj(amplitude_pairing_test::a)\
             +3*spenso::conj(amplitude_pairing_test::b))"
        );
        assert!(
            (amplitude.squared().unwrap().expression().expression() - &expected)
                .expand()
                .is_zero()
        );
        let constrained = amplitude
            .with_pairing(SquaredPairing::new(2, [0, 1], [(0, 0), (0, 1), (1, 0), (1, 1)]).unwrap())
            .unwrap();
        assert!(
            (constrained.squared().unwrap().expression().expression() - &expected)
                .expand()
                .is_zero()
        );
    }

    #[test]
    fn constrained_bra_uses_the_existing_independent_loop_scope() {
        let model = Arc::new(
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
        );
        let diagram = FeynmanDiagram::from_dot(
            model,
            r#"digraph triangle {
            ext [style=invis];
            ext -> a [id=0, particle="H"];
            b -> ext [id=1, particle="H"];
            c -> ext [id=2, particle="H"];
            a -> b [id=3, particle="H", lmb_id=0];
            b -> c [id=4, particle="H"];
            c -> a [id=5, particle="H"];
        }"#,
        )
        .unwrap();
        let amplitude = Amplitude::from_diagram(diagram).unwrap();
        let unrestricted = amplitude.squared().unwrap();
        let constrained = amplitude
            .with_pairing(SquaredPairing::new(1, [0], [(0, 0)]).unwrap())
            .unwrap()
            .squared()
            .unwrap();
        assert_eq!(constrained.expression(), unrestricted.expression());
        assert!(
            constrained
                .expression()
                .expression()
                .contains(parse!("gammalooprs::K(0,spenso::mink(4))"))
        );
        assert!(constrained.expression().expression().contains(parse!(
            "gammalooprs::K(feynkit_amplitude::bra(0),spenso::mink(4))"
        )));
    }
}
