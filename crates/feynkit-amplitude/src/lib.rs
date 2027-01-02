//! Diagram-backed symbolic amplitudes, independent of any integration runtime.
//!
//! Expressions are amputated, unintegrated Feynman-rule operators. External
//! wavefunctions are represented by labeled open tensor ports. Squaring keeps
//! the two copies distinct until explicit spin and color completeness sums.

#![forbid(unsafe_code)]

mod color;
mod spin;

pub use color::{ColorSum, ColorSumError};
pub use feynkit_graph::ColorRepresentation;
pub use spin::{AxialReference, SpinSum, SpinSumError};

use feynkit_graph::expressions;
use feynkit_graph::{DiagramError, DiagramFactor, ExternalState, FeynmanDiagram, symbols};
use feynkit_kinematics::symbols as kinematics_symbols;
use feynkit_model::{Model, ModelError, ParameterType, ParticleId};
use idenso::dirac::{GammaOutput, GammaSimplifySettings};
use idenso::representations::Bispinor;
use idenso::tensor::inference::TensorInferenceError;
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{CookMode, CookSettings};
use linnet::half_edge::involution::HedgePair;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibrarySlot, Minkowski};
use spenso::structure::slot::{DualSlotTo, IsAbstractSlot, ParseableAind};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::{Debug, Formatter, Result as FmtResult};
use std::sync::{Arc, Mutex, OnceLock};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::id::{Pattern, Replacement};
use symbolica::{function, symbol};
use thiserror::Error;

/// The step that [`FeynmanDiagram::refuse_split_indices`] names here.
const STEP: &str = "an amplitude";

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

/// Weighted operators, either constructed with the amplitude or on demand.
#[derive(Clone, Debug)]
enum AmplitudeTerms {
    Eager(Arc<[SymbolicTensor<PartialStructure>]>),
    Deferred(Arc<LazyTerms>),
}

/// On-demand operators shared by every clone of a deferred amplitude.
struct LazyTerms {
    /// The amplitude these terms are the adjoint of. Without one, terms come from
    /// the source diagrams. Retaining the parent applies each adjunction exactly as
    /// the eager amplitude does, including to an already conjugated amplitude.
    adjoint_of: Option<Amplitude>,
    /// Individually requested terms.
    slots: Vec<OnceLock<SymbolicTensor<PartialStructure>>>,
    /// The complete contiguous collection, once requested.
    all: OnceLock<Vec<SymbolicTensor<PartialStructure>>>,
    /// Coordinates first-time publication between individual slots and the bulk
    /// slice so concurrent readers always observe identical collision histories.
    publish: Mutex<()>,
}

impl LazyTerms {
    fn new(len: usize, adjoint_of: Option<Amplitude>) -> Self {
        Self {
            adjoint_of,
            slots: (0..len).map(|_| OnceLock::new()).collect(),
            all: OnceLock::new(),
            publish: Mutex::new(()),
        }
    }

    fn cached(&self, index: usize) -> Option<&SymbolicTensor<PartialStructure>> {
        match self.all.get() {
            Some(all) => all.get(index),
            None => self.slots.get(index)?.get(),
        }
    }

    fn materialized_count(&self) -> usize {
        match self.all.get() {
            Some(all) => all.len(),
            None => self
                .slots
                .iter()
                .filter(|slot| slot.get().is_some())
                .count(),
        }
    }
}

/// Report progress only: formatting must not construct or print the terms.
impl Debug for LazyTerms {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.debug_struct("LazyTerms")
            .field("len", &self.slots.len())
            .field("materialized", &self.materialized_count())
            .finish_non_exhaustive()
    }
}

/// A coherent sum of weighted, amputated diagram operators.
///
/// Source diagrams and individual terms remain available. Overall factors are
/// applied exactly once; the diagnostic automorphism order is not another weight.
///
/// [`Self::new`] constructs every term immediately. [`Self::new_deferred`] constructs
/// terms when they are read; clones share the terms constructed so far.
#[derive(Clone)]
pub struct Amplitude {
    diagrams: Arc<[Arc<FeynmanDiagram>]>,
    terms: AmplitudeTerms,
    legs: Vec<AmplitudeLeg>,
    options: AmplitudeOptions,
    conjugated: bool,
    pairing: Option<Arc<SquaredPairing>>,
}

impl Debug for Amplitude {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.debug_struct("Amplitude")
            .field("diagrams", &self.diagrams.len())
            .field("terms", &self.terms)
            .field("legs", &self.legs.len())
            .field("conjugated", &self.conjugated)
            .field("has_pairing", &self.pairing.is_some())
            .finish_non_exhaustive()
    }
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
        let diagrams: Arc<[_]> = diagrams.into_iter().collect();
        let first = diagrams.first().ok_or(AmplitudeError::Empty)?;
        let mut terms = Vec::with_capacity(diagrams.len());
        let mut legs = Vec::new();
        for diagram in diagrams.iter() {
            diagram.validate()?;
            Self::check_model(diagram, first)?;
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
            terms: AmplitudeTerms::Eager(terms.into()),
            legs,
            options,
            conjugated: false,
            pairing: None,
        })
    }

    /// Construct an amplitude whose diagram operators are built when they are read.
    ///
    /// The terms equal those of [`Self::new`]. Construction checks every diagram's
    /// model, cuts, and external states, and builds the first term to establish the
    /// physical legs. The remaining operators are built by [`Self::term`],
    /// [`Self::try_terms`], and the methods that read the complete amplitude.
    ///
    /// # Errors
    ///
    /// Rejects an empty collection, a first diagram without a valid operator, and any
    /// diagram which is sewn, selection-only, from another model, has other external
    /// states, or has a barred or hatted index outside its projector; see
    /// [`FeynmanDiagram::refuse_split_indices`]. Failures specific to the operator of a
    /// later diagram, such as incompatible tensor ports or a barred or hatted index in the
    /// definition of a coupling, are reported when that term is read.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_amplitude::{Amplitude, AmplitudeOptions};
    /// use feynkit_graph::FeynmanDiagram;
    /// use feynkit_model::Model;
    /// use std::error::Error;
    /// use std::sync::Arc;
    ///
    /// # fn main() -> Result<(), Box<dyn Error>> {
    /// let diagram = Arc::new(FeynmanDiagram::from_dot(
    ///     Arc::new(Model::phi3()),
    ///     r#"digraph {
    ///         ext [style=invis];
    ///         ext -> a [particle="phi"];
    ///         a -> ext [particle="phi"];
    ///         a -> ext [particle="phi"];
    ///     }"#,
    /// )?);
    /// let diagrams = [Arc::clone(&diagram), diagram];
    /// let deferred = Amplitude::new_deferred(diagrams.clone(), AmplitudeOptions::default())?;
    /// let eager = Amplitude::new(diagrams, AmplitudeOptions::default())?;
    /// // Reading one term does not construct the others.
    /// assert_eq!(deferred.term(1)?, eager.term(1)?);
    /// assert_eq!(deferred.term(2)?, None);
    /// assert_eq!(deferred.try_terms()?, eager.terms());
    /// # Ok(()) }
    /// ```
    pub fn new_deferred(
        diagrams: impl IntoIterator<Item = Arc<FeynmanDiagram>>,
        options: AmplitudeOptions,
    ) -> Result<Self, AmplitudeError> {
        let diagrams: Arc<[_]> = diagrams.into_iter().collect();
        let first = diagrams.first().ok_or(AmplitudeError::Empty)?;
        let externals = Self::external_states(first)?;
        for diagram in diagrams.iter() {
            Self::check_model(diagram, first)?;
            diagram.refuse_split_indices(STEP, Some(DiagramFactor::Projector))?;
            if Self::external_states(diagram)? != externals {
                return Err(AmplitudeError::DifferentExternals(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                ));
            }
        }
        first.validate()?;
        let (term, legs) = Self::diagram_term(first, &options)?;
        let mut terms = LazyTerms::new(diagrams.len(), None);
        terms.slots[0] = OnceLock::from(term);
        Ok(Self {
            diagrams,
            terms: AmplitudeTerms::Deferred(Arc::new(terms)),
            legs,
            options,
            conjugated: false,
            pairing: None,
        })
    }

    fn check_model(diagram: &FeynmanDiagram, first: &FeynmanDiagram) -> Result<(), AmplitudeError> {
        if !Arc::ptr_eq(&first.model_arc(), &diagram.model_arc())
            && diagram.model().fingerprint() != first.model().fingerprint()
        {
            return Err(AmplitudeError::DifferentModel(
                diagram.name().unwrap_or("<unnamed>").to_owned(),
            ));
        }
        Ok(())
    }

    fn check_unsewn(diagram: &FeynmanDiagram) -> Result<(), AmplitudeError> {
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
        Ok(())
    }

    /// Graph-level external states of an unsewn diagram in leg order, without their
    /// tensor ports.
    fn external_states(
        diagram: &FeynmanDiagram,
    ) -> Result<Vec<(usize, ParticleId, ExternalState)>, AmplitudeError> {
        Self::check_unsewn(diagram)?;
        let mut states = Vec::new();
        for (pair, _, edge) in diagram.underlying().iter_edges() {
            let Some(external) = &edge.data.external else {
                continue;
            };
            if !matches!(pair, HedgePair::Unpaired { .. }) {
                return Err(AmplitudeError::SewnDiagram(
                    diagram.name().unwrap_or("<unnamed>").to_owned(),
                ));
            }
            states.push((external.index, edge.data.particle, external.state));
        }
        states.sort_unstable_by_key(|(index, _, _)| *index);
        Ok(states)
    }

    /// Attach a resolved collection policy. Raw-list constructors remain unrestricted.
    /// Terms and their classes must have the same order after selection or grouping.
    pub fn with_pairing(mut self, pairing: SquaredPairing) -> Result<Self, AmplitudeError> {
        if pairing.term_classes.len() != self.diagrams.len() {
            return Err(AmplitudeError::InvalidPairing(format!(
                "{} term classes for {} amplitude terms",
                pairing.term_classes.len(),
                self.diagrams.len()
            )));
        }
        self.pairing = Some(Arc::new(pairing));
        Ok(self)
    }

    pub fn pairing(&self) -> Option<&SquaredPairing> {
        self.pairing.as_deref()
    }

    /// Source diagrams, one for every term. Reading them does not construct terms.
    pub fn diagrams(&self) -> &[Arc<FeynmanDiagram>] {
        &self.diagrams
    }

    /// Weighted operators of all diagrams. Prefer [`Self::try_terms`] for an amplitude
    /// from [`Self::new_deferred`].
    ///
    /// # Panics
    ///
    /// Panics if a deferred term cannot be constructed.
    pub fn terms(&self) -> &[SymbolicTensor<PartialStructure>] {
        self.try_terms()
            .expect("deferred amplitude terms failed to materialize")
    }

    /// Weighted operators of all diagrams, constructing the deferred ones.
    ///
    /// See [`Self::new_deferred`] for an example.
    ///
    /// # Errors
    ///
    /// Reports the first deferred term which cannot be constructed, or whose external
    /// ports differ from those of the first diagram. Eager amplitudes always succeed.
    pub fn try_terms(&self) -> Result<&[SymbolicTensor<PartialStructure>], AmplitudeError> {
        let lazy = match &self.terms {
            AmplitudeTerms::Eager(terms) => return Ok(terms),
            AmplitudeTerms::Deferred(lazy) => lazy,
        };
        if let Some(all) = lazy.all.get() {
            return Ok(all);
        }
        let mut all = (0..self.diagrams.len())
            .map(|index| Ok(self.term_or_construct(index, lazy)?.into_owned()))
            .collect::<Result<Vec<_>, AmplitudeError>>()?;
        let _guard = lazy
            .publish
            .lock()
            .expect("amplitude term publication lock");
        if let Some(published) = lazy.all.get() {
            return Ok(published);
        }
        // Adopt any individual slot published concurrently while building so
        // `term(i)` and `try_terms()[i]` always share identical collision history.
        for (slot, entry) in lazy.slots.iter().zip(&mut all) {
            if let Some(existing) = slot.get() {
                *entry = existing.clone();
            }
        }
        Ok(lazy.all.get_or_init(|| all))
    }

    /// Weighted operator of one diagram, or `None` outside [`Self::diagrams`].
    ///
    /// A deferred amplitude constructs and retains only this term. See
    /// [`Self::new_deferred`] for an example.
    ///
    /// # Errors
    ///
    /// Reports a deferred term which cannot be constructed, or whose external ports
    /// differ from those of the first diagram. Eager amplitudes always succeed.
    pub fn term(
        &self,
        index: usize,
    ) -> Result<Option<&SymbolicTensor<PartialStructure>>, AmplitudeError> {
        let lazy = match &self.terms {
            AmplitudeTerms::Eager(terms) => return Ok(terms.get(index)),
            AmplitudeTerms::Deferred(lazy) => lazy,
        };
        let Some(slot) = lazy.slots.get(index) else {
            return Ok(None);
        };
        if let Some(term) = lazy.cached(index) {
            return Ok(Some(term));
        }
        let built = match self.term_or_construct(index, lazy)? {
            Cow::Borrowed(term) => return Ok(Some(term)),
            Cow::Owned(term) => term,
        };
        let _guard = lazy
            .publish
            .lock()
            .expect("amplitude term publication lock");
        if let Some(term) = lazy.cached(index) {
            return Ok(Some(term));
        }
        Ok(Some(slot.get_or_init(|| built)))
    }

    /// Weighted operator of one diagram without retaining it, or `None` outside
    /// [`Self::diagrams`].
    ///
    /// A term already retained, eagerly or by [`Self::term`] and [`Self::try_terms`],
    /// is borrowed. Any other is constructed for this call only, so browsing many
    /// diagrams of a deferred amplitude does not accumulate their operators.
    ///
    /// # Errors
    ///
    /// As for [`Self::term`].
    pub fn compute_term(
        &self,
        index: usize,
    ) -> Result<Option<Cow<'_, SymbolicTensor<PartialStructure>>>, AmplitudeError> {
        match &self.terms {
            AmplitudeTerms::Eager(terms) => Ok(terms.get(index).map(Cow::Borrowed)),
            AmplitudeTerms::Deferred(lazy) if index < lazy.slots.len() => {
                self.term_or_construct(index, lazy).map(Some)
            }
            AmplitudeTerms::Deferred(_) => Ok(None),
        }
    }

    /// Read a deferred term, without retaining a newly constructed one.
    fn term_or_construct<'a>(
        &'a self,
        index: usize,
        lazy: &'a LazyTerms,
    ) -> Result<Cow<'a, SymbolicTensor<PartialStructure>>, AmplitudeError> {
        if let Some(term) = lazy.cached(index) {
            return Ok(Cow::Borrowed(term));
        }
        if let Some(source) = &lazy.adjoint_of {
            let term = match &source.terms {
                AmplitudeTerms::Eager(terms) => Cow::Borrowed(&terms[index]),
                AmplitudeTerms::Deferred(lazy) => source.term_or_construct(index, lazy)?,
            };
            return Ok(Cow::Owned(self.adjoint_term(&term)?));
        }
        let diagram = &self.diagrams[index];
        diagram.validate()?;
        let (term, external) = Self::diagram_term(diagram, &self.options)?;
        if self.legs != external {
            return Err(AmplitudeError::DifferentExternals(
                diagram.name().unwrap_or("<unnamed>").to_owned(),
            ));
        }
        Ok(Cow::Owned(term))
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
        let (first, rest) = self
            .try_terms()?
            .split_first()
            .ok_or(AmplitudeError::Empty)?;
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
    ///
    /// The adjoint of a deferred amplitude is itself deferred: it constructs no terms, and
    /// reading its terms reports any failure.
    pub fn conjugate(&self) -> Result<Self, AmplitudeError> {
        let mut result = self.clone();
        for leg in &mut result.legs {
            leg.slots = leg.slots.iter().map(|slot| slot.dual()).collect();
            leg.slots.sort();
        }
        result.conjugated = !self.conjugated;
        result.terms = match &self.terms {
            AmplitudeTerms::Eager(terms) => AmplitudeTerms::Eager(
                terms
                    .iter()
                    .map(|term| result.adjoint_term(term))
                    .collect::<Result<_, _>>()?,
            ),
            AmplitudeTerms::Deferred(_) => AmplitudeTerms::Deferred(Arc::new(LazyTerms::new(
                self.diagrams.len(),
                Some(self.clone()),
            ))),
        };
        Ok(result)
    }

    /// Adjoint of one `source` term, with the ports of this conjugated amplitude.
    fn adjoint_term(
        &self,
        source: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, AmplitudeError> {
        let settings = GammaSimplifySettings {
            gamma0: true,
            evaluate_traces: false,
            ..GammaSimplifySettings::default()
        };
        let adjoint = self.apply_reality(&source.dirac_adjoint(true)?)?;
        // Physical leg labels and their declared order belong to the
        // amplitude. The shared scheduler owns gamma/metric cleanup.
        adjoint
            .with_produced_parts(adjoint.expression().clone(), self.structure(), |slot| slot)
            .and_then(|value| {
                value.simplify_algebra(&AlgebraSettings {
                    gamma: Some(settings),
                    epsilon: settings.output == GammaOutput::Reduced,
                    ..Default::default()
                })
            })
            .and_then(|value| {
                value.contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
            })
            .map_err(|error| AmplitudeError::Tensor(error.to_string()))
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
                .try_mul(&bra(adjoint.expression()?)?)?)
        };
        let expression = if let Some(pairing) = &amplitude.pairing {
            // Terms already include their overall factors. Sum each class before multiplying,
            // and retain both ordered cross terms rather than assuming a real interference.
            let ket = pairing.class_sums(amplitude.try_terms()?)?;
            let bra = pairing
                .class_sums(adjoint.try_terms()?)?
                .into_iter()
                .map(|(class, expression)| Ok((class, bra(expression)?)))
                .collect::<Result<BTreeMap<_, _>, AmplitudeError>>()?;
            let mut products = pairing
                .allowed
                .iter()
                .filter_map(|(left, right)| Some(ket.get(left)?.try_mul(bra.get(right)?)));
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

    /// The aggregate numerator times its global prefactor.
    fn weighted_numerator(
        diagram: &FeynmanDiagram,
    ) -> Result<Cow<'_, SymbolicTensor<PartialStructure>>, AmplitudeError> {
        let numerator = diagram.numerator()?;
        let prefactor = diagram.numerator_prefactor();
        // A scalar unit carries no live bindings, so it leaves the numerator unchanged.
        if prefactor.is_scalar() && prefactor.expression() == &Atom::one() {
            return Ok(Cow::Borrowed(numerator));
        }
        // The prefactor is written independently of the numerator fragments.
        let prefactor = prefactor.claim_private_indices(symbols::numerator_prefactor_scope())?;
        Ok(Cow::Owned(numerator.try_mul(&prefactor)?))
    }

    fn diagram_term(
        diagram: &FeynmanDiagram,
        options: &AmplitudeOptions,
    ) -> Result<(SymbolicTensor<PartialStructure>, Vec<AmplitudeLeg>), AmplitudeError> {
        Self::check_unsewn(diagram)?;
        diagram.refuse_split_indices(STEP, Some(DiagramFactor::Projector))?;
        diagram.validate_denominators(&diagram.internal_subgraph(), &BTreeMap::new())?;
        let numerator =
            Self::weighted_numerator(diagram)?.with_lorentz_dimension(options.dimension)?;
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
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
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
        diagram.refuse_split_couplings(&numerator, STEP)?;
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
            result.expression = result.expression.try_mul(&completeness)?;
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
                result.expression = result.expression.try_mul(&completeness)?;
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

#[cfg(test)]
mod deferred_tests {
    use super::*;
    use feynkit_graph::{
        DiagramEdge, DiagramEndpoint, DiagramError, DiagramHalfEdge, DiagramSpectatorCut,
        DiagramVertex, ExternalLeg, NumeratorInterface,
    };
    use spenso::structure::representation::RepName;
    use std::ptr;
    use std::thread;
    use symbolica::parse;

    impl Amplitude {
        fn materialized_count(&self) -> usize {
            match &self.terms {
                AmplitudeTerms::Eager(terms) => terms.len(),
                AmplitudeTerms::Deferred(lazy) => lazy.materialized_count(),
            }
        }
    }

    fn standard_model() -> Arc<Model> {
        Arc::new(
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
        )
    }

    /// Quark-gluon vertex between the given half-edges.
    fn quark_vertex(outgoing: usize, incoming: usize, gluon: usize) -> String {
        format!(
            "UFO::GC_11*spenso::gamma(spenso::bis(4,hedge({outgoing},1)),spenso::bis(4,hedge({incoming},1)),spenso::mink(4,hedge({gluon},1)))\
             *spenso::t(spenso::coad(8,hedge({gluon},1)),spenso::cof(3,hedge({outgoing},1)),spenso::dind(spenso::cof(3,hedge({incoming},1))))"
        )
    }

    /// Massless quark propagator numerator along fermion flow.
    fn quark_line(edge: usize, source: usize, target: usize) -> String {
        format!(
            "spenso::gamma(spenso::bis(4,hedge({target},1)),spenso::bis(4,hedge({source},1)),spenso::mink(4,edge({edge},1)))*Q({edge},spenso::mink(4,edge({edge},1)))\
             *spenso::g(spenso::cof(3,hedge({target},1)),spenso::dind(spenso::cof(3,hedge({source},1))))"
        )
    }

    /// `b g -> b g` with open spin and color ports: both tree channels and a
    /// one-loop self energy, weighted by distinct complex factors.
    fn compton(model: &Arc<Model>) -> Vec<Arc<FeynmanDiagram>> {
        let direct = format!(
            r#"a [num="{}"]; c [num="{}"];
            ext -> a:0 [id=0, particle="b"];
            ext -> a:1 [id=1, particle="g"];
            c:2 -> ext [id=2, particle="b"];
            c:3 -> ext [id=3, particle="g"];
            a:4 -> c:5 [id=4, particle="b", num="{}"];"#,
            quark_vertex(4, 0, 1),
            quark_vertex(2, 5, 3),
            quark_line(4, 4, 5),
        );
        let crossed = format!(
            r#"a [num="{}"]; c [num="{}"];
            ext -> a:0 [id=0, particle="b"];
            ext -> c:1 [id=1, particle="g"];
            c:2 -> ext [id=2, particle="b"];
            a:3 -> ext [id=3, particle="g"];
            a:4 -> c:5 [id=4, particle="b", num="{}"];"#,
            quark_vertex(4, 0, 3),
            quark_vertex(2, 5, 1),
            quark_line(4, 4, 5),
        );
        let self_energy = format!(
            r#"a [num="{}"]; d [num="{}"]; e [num="{}"]; c [num="{}"];
            ext -> a:0 [id=0, particle="b"];
            ext -> a:1 [id=1, particle="g"];
            c:2 -> ext [id=2, particle="b"];
            c:3 -> ext [id=3, particle="g"];
            a:4 -> d:5 [id=4, particle="b", num="{}"];
            d:6 -> e:7 [id=5, particle="b", num="{}"];
            d:8 -> e:9 [id=6, particle="g", lmb_id=0, num="-spenso::g(spenso::mink(4,hedge(8,1)),spenso::mink(4,hedge(9,1)))*spenso::g(spenso::coad(8,hedge(8,1)),spenso::coad(8,hedge(9,1)))"];
            e:10 -> c:11 [id=7, particle="b", num="{}"];"#,
            quark_vertex(4, 0, 1),
            quark_vertex(6, 5, 8),
            quark_vertex(10, 7, 9),
            quark_vertex(2, 11, 3),
            quark_line(4, 4, 5),
            quark_line(5, 6, 7),
            quark_line(7, 10, 11),
        );
        [
            (direct, "2"),
            (crossed, "3*1𝑖*deferred_test::w"),
            (self_energy, "-5"),
        ]
        .into_iter()
        .map(|(edges, factor)| {
            Arc::new(
                FeynmanDiagram::from_dot(
                    Arc::clone(model),
                    &format!("digraph {{ ext [style=invis]; {edges} }}"),
                )
                .unwrap()
                .with_overall_factor(parse!(factor)),
            )
        })
        .collect()
    }

    /// The deferred and eager amplitudes of the same three diagrams, in a
    /// nondefault dimension and with an additional reality assumption.
    fn pair() -> (Amplitude, Amplitude) {
        let diagrams = compton(&standard_model());
        let options = AmplitudeOptions {
            dimension: symbol!("deferred_test::D").into(),
            real: vec![parse!("deferred_test::w")],
        };
        (
            Amplitude::new_deferred(diagrams.clone(), options.clone()).unwrap(),
            Amplitude::new(diagrams, options).unwrap(),
        )
    }

    fn phi(edges: &str) -> Arc<FeynmanDiagram> {
        Arc::new(
            FeynmanDiagram::from_dot(
                Arc::new(Model::phi3()),
                &format!("digraph {{ edge [particle=\"phi\"]; ext [style=invis]; {edges} }}"),
            )
            .unwrap(),
        )
    }

    /// The sewn scalar bubble with its physical cut.
    fn sewn() -> Arc<FeynmanDiagram> {
        let diagram = phi("ext -> a [is_cut=0]; b -> ext [is_cut=0]; a -> b [lmb_id=0]; b -> a;");
        assert!(!diagram.cuts().is_empty());
        diagram
    }

    /// The sewn scalar bubble selected by a spectator cut only.
    fn selection_only() -> Arc<FeynmanDiagram> {
        let model = Arc::new(Model::phi3());
        let rule = model.vertex_rule_id(&model.vertex_rules()[0].name).unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "selection-only");
        let a = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let b = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let mut initial = DiagramEdge::new(particle, false);
        initial.external = Some(ExternalLeg {
            name: "p".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        builder.add_edge(a, b, initial).unwrap();
        let cut = [(); 2].map(|()| DiagramHalfEdge {
            edge: builder
                .add_edge(a, b, DiagramEdge::new(particle, false))
                .unwrap(),
            endpoint: DiagramEndpoint::Target,
        });
        let diagram = builder
            .spectator_cuts(vec![DiagramSpectatorCut {
                cut: cut.to_vec(),
                left_spectators: vec![0],
                right_spectators: vec![],
            }])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        assert!(diagram.is_selection_only());
        Arc::new(diagram)
    }

    fn assert_same_terms(deferred: &Amplitude, eager: &Amplitude) {
        assert_eq!(deferred.legs(), eager.legs());
        assert_eq!(deferred.structure(), eager.structure());
        assert_eq!(deferred.is_conjugated(), eager.is_conjugated());
        assert_eq!(deferred.try_terms().unwrap(), eager.terms());
        assert_eq!(deferred.expression().unwrap(), eager.expression().unwrap());
    }

    #[test]
    fn deferred_terms_are_built_individually_and_match_the_eager_amplitude() {
        fn assert_shareable<T: Send + Sync>(_: &T) {}

        let (deferred, eager) = pair();
        assert_shareable(&deferred);
        assert_eq!(deferred.materialized_count(), 1);
        assert_eq!(eager.materialized_count(), 3);
        assert_eq!(deferred.legs(), eager.legs());
        assert!(deferred.legs().iter().all(|leg| !leg.slots.is_empty()));

        assert_eq!(deferred.term(2).unwrap(), Some(&eager.terms()[2]));
        assert_eq!(deferred.materialized_count(), 2);
        // A repeated read and a clone reuse the retained term.
        let shared = deferred.clone();
        assert!(ptr::eq(
            deferred.term(2).unwrap().unwrap(),
            shared.term(2).unwrap().unwrap()
        ));
        assert_eq!(deferred.term(3).unwrap(), None);
        assert_eq!(eager.term(3).unwrap(), None);
        // Formatting reports progress without constructing terms.
        assert!(format!("{deferred:?}").contains("materialized: 2"));
        assert_eq!(deferred.materialized_count(), 2);

        assert_same_terms(&deferred, &eager);
        assert_eq!(shared.materialized_count(), 3);
        for (index, expected) in eager.terms().iter().enumerate() {
            let term = deferred.term(index).unwrap().unwrap();
            assert_eq!(term, expected);
            assert_eq!(
                term.explicit_indices().unwrap().collect::<Vec<_>>(),
                expected.explicit_indices().unwrap().collect::<Vec<_>>()
            );
        }
        assert_eq!(
            pair().0.squared().unwrap().expression(),
            eager.squared().unwrap().expression()
        );
    }

    #[test]
    fn computed_terms_are_not_retained() {
        let (deferred, eager) = pair();
        assert_eq!(
            deferred.compute_term(2).unwrap().as_deref(),
            Some(&eager.terms()[2])
        );
        assert_eq!(deferred.materialized_count(), 1);
        assert!(deferred.compute_term(3).unwrap().is_none());
        assert!(eager.compute_term(3).unwrap().is_none());
        // A retained term is borrowed rather than rebuilt.
        let retained = deferred.term(2).unwrap().unwrap();
        assert!(matches!(
            deferred.compute_term(2).unwrap(),
            Some(Cow::Borrowed(term)) if ptr::eq(term, retained)
        ));
        let adjoint = deferred.conjugate().unwrap();
        assert_eq!(
            adjoint.compute_term(1).unwrap().as_deref(),
            Some(&eager.conjugate().unwrap().terms()[1])
        );
        assert_eq!(adjoint.materialized_count(), 0);
        assert_eq!(deferred.materialized_count(), 2);
    }

    #[test]
    fn deferred_adjoints_stay_lazy_and_match_every_eager_adjunction() {
        let (deferred, eager) = pair();
        let adjoint = deferred.conjugate().unwrap();
        let expected = eager.conjugate().unwrap();
        assert!(adjoint.is_conjugated());
        assert_eq!(adjoint.materialized_count(), 0);
        assert_eq!(deferred.materialized_count(), 1);
        assert_ne!(adjoint.legs(), deferred.legs());
        assert_eq!(adjoint.legs(), expected.legs());

        assert_eq!(adjoint.term(1).unwrap(), Some(&expected.terms()[1]));
        assert_eq!(adjoint.materialized_count(), 1);
        assert_eq!(deferred.materialized_count(), 1);
        assert_eq!(adjoint.term(3).unwrap(), None);

        // The double adjoint repeats both algebraic steps instead of assuming
        // that their spelling returns to the source term.
        let double = adjoint.conjugate().unwrap();
        assert!(!double.is_conjugated());
        assert_eq!(double.materialized_count(), 0);
        assert_same_terms(&double, &expected.conjugate().unwrap());

        assert_same_terms(&adjoint, &expected);
        let fresh = pair().0.conjugate().unwrap();
        let square = fresh.squared().unwrap();
        let expected = expected.squared().unwrap();
        assert_eq!(square.expression(), expected.expression());
        assert_eq!(fresh.materialized_count(), 0);
    }

    #[test]
    fn deferred_pairings_count_diagrams_without_building_terms() {
        let (deferred, eager) = pair();
        assert!(matches!(
            deferred
                .clone()
                .with_pairing(SquaredPairing::new(1, [0], [(0, 0)]).unwrap()),
            Err(AmplitudeError::InvalidPairing(_))
        ));
        let pairing = SquaredPairing::new(2, [0, 0, 1], [(0, 1), (1, 0)]).unwrap();
        let deferred = deferred.with_pairing(pairing.clone()).unwrap();
        let eager = eager.with_pairing(pairing.clone()).unwrap();
        assert_eq!(deferred.materialized_count(), 1);
        assert_eq!(deferred.pairing(), Some(&pairing));
        assert_eq!(deferred.conjugate().unwrap().pairing(), Some(&pairing));
        assert_eq!(
            deferred.squared().unwrap().expression(),
            eager.squared().unwrap().expression()
        );
    }

    #[test]
    fn deferred_construction_rejects_incompatible_diagrams() {
        let new = |diagrams: Vec<_>| Amplitude::new_deferred(diagrams, Default::default());
        let vertex = phi("ext -> a; a -> ext; a -> ext;");
        assert!(matches!(new(vec![]), Err(AmplitudeError::Empty)));
        // Equal models from separate allocations are compatible.
        assert!(new(vec![vertex.clone(), phi("ext -> a; a -> ext; a -> ext;")]).is_ok());

        let higgs = FeynmanDiagram::from_dot(
            standard_model(),
            r#"digraph { edge [particle="H"]; ext [style=invis];
                ext -> a; a -> ext; a -> ext; }"#,
        )
        .unwrap();
        assert!(matches!(
            new(vec![vertex.clone(), Arc::new(higgs)]),
            Err(AmplitudeError::DifferentModel(_))
        ));
        for diagrams in [vec![sewn()], vec![vertex.clone(), sewn()]] {
            assert!(matches!(new(diagrams), Err(AmplitudeError::SewnDiagram(_))));
        }
        for diagrams in [
            vec![selection_only()],
            vec![vertex.clone(), selection_only()],
        ] {
            assert!(matches!(
                new(diagrams),
                Err(AmplitudeError::SelectionOnlyDiagram(_))
            ));
        }
        // Another leg count, and the same count with other states.
        for edges in [
            "ext -> a; a -> b; a -> b; b -> ext;",
            "ext -> a; ext -> a; a -> ext;",
        ] {
            assert!(matches!(
                new(vec![vertex.clone(), phi(edges)]),
                Err(AmplitudeError::DifferentExternals(_))
            ));
        }
        // The same states of other particles.
        let model = standard_model();
        let [photon, gluon] = ["a", "g"].map(|boson| {
            let dot = format!(
                r#"digraph {{ ext [style=invis];
                    ext -> a [particle="b"]; a -> ext [particle="b"];
                    a -> ext [particle="{boson}"]; }}"#
            );
            Arc::new(FeynmanDiagram::from_dot(Arc::clone(&model), &dot).unwrap())
        });
        assert!(matches!(
            new(vec![photon, gluon]),
            Err(AmplitudeError::DifferentExternals(_))
        ));
    }

    /// An amplitude has the denominator `P^2 - M^2` for every line.
    #[test]
    fn a_line_with_another_denominator_is_refused_when_its_term_is_read() {
        const STANDARD_MODEL: &str = include_str!("../../feynkit-model/tests/fixtures/sm.json");
        let compton_with = |model: &str| compton(&Arc::new(Model::from_json(model).unwrap()));
        let gluon = r#"^2",
    "name": "g_propFeynman""#;
        assert_eq!(STANDARD_MODEL.matches(gluon).count(), 1);
        let squared = compton_with(&STANDARD_MODEL.replace(gluon, &gluon.replace("^2", "^4")));
        // Only the third diagram has an internal gluon.
        let deferred = Amplitude::new_deferred(squared.clone(), Default::default()).unwrap();
        assert!(deferred.term(1).unwrap().is_some());
        for result in [
            deferred.term(2).map(drop),
            deferred.expression().map(drop),
            Amplitude::new(squared, Default::default()).map(drop),
        ] {
            let error = result.unwrap_err().to_string();
            assert!(
                error.contains("edge 6 ")
                    && error.contains("of particle 'g' has the denominator '(P(idx(1,1)))^4'"),
                "{error}"
            );
        }
        // The edges of these diagrams have their own numerators, so the file need not have the line.
        let entries = STANDARD_MODEL.split("}, {").collect::<Vec<_>>();
        let others = (entries.iter().copied())
            .filter(|entry| !entry.contains(r#""b_prop"#) && !entry.contains(r#""b~_prop"#))
            .collect::<Vec<_>>();
        assert_eq!(others.len(), entries.len() - 2);
        let stated = compton_with(&others.join("}, {"));
        assert_eq!(
            Amplitude::new(stated, Default::default()).unwrap().terms(),
            Amplitude::new(compton(&standard_model()), Default::default())
                .unwrap()
                .terms()
        );
    }

    #[test]
    fn incompatible_tensor_ports_are_reported_when_the_term_is_read() {
        // The external states agree, but the internal edges shift the half-edge
        // labels which identify the ports.
        let diagrams = vec![
            phi("ext -> a [id=0]; a -> ext [id=1]; a -> ext [id=2];"),
            phi("a -> b [id=0]; b -> c [id=1]; c -> a [id=2];
                 ext -> a [id=3]; b -> ext [id=4]; c -> ext [id=5];"),
        ];
        assert!(matches!(
            Amplitude::new(diagrams.clone(), Default::default()),
            Err(AmplitudeError::DifferentExternals(_))
        ));
        let deferred = Amplitude::new_deferred(diagrams, Default::default()).unwrap();
        assert!(deferred.term(0).unwrap().is_some());
        let adjoint = deferred.conjugate().unwrap();
        for amplitude in [&deferred, &adjoint] {
            for error in [
                amplitude.term(1).map(drop),
                amplitude.try_terms().map(drop),
                amplitude.expression().map(drop),
                amplitude.squared().map(drop),
            ] {
                assert!(matches!(error, Err(AmplitudeError::DifferentExternals(_))));
            }
        }
        // A failed read retains nothing and can be repeated.
        assert_eq!(deferred.materialized_count(), 1);
        assert!(matches!(
            deferred.term(1),
            Err(AmplitudeError::DifferentExternals(_))
        ));
    }

    #[test]
    fn split_indices_are_refused() {
        let hatted = Dimension::from(symbols::dimension())
            .slice(4, symbol!("split_indices_test::dim_hat"))
            .unwrap();
        let slot = Minkowski {}.new_rep(hatted).to_symbolic([Atom::num(1)]);
        let momentum = |edge: i64| kinematics_symbols::momentum().call((edge, slot.clone()));
        let split = momentum(0) * momentum(1);
        let numerator = SymbolicTensor::infer(split.clone()).unwrap();
        // A zero whose only trace of the hatted space is its open port.
        let port = NumeratorInterface(vec![slot.clone()]);
        let zero = NumeratorInterface::admit(Atom::Zero, Some(port)).unwrap();
        let plain = compton(&standard_model()).remove(0);
        let diagram = || (*plain).clone();
        // An amplitude does not read the projector.
        let projected = diagram().with_projector(numerator.clone());
        assert_eq!(
            Amplitude::from_diagram(projected).unwrap().terms(),
            Amplitude::from_diagram(diagram()).unwrap().terms()
        );
        for split in [
            diagram().with_numerator_prefactor(numerator),
            diagram().with_numerator_prefactor(zero),
            diagram().with_overall_factor(split),
        ] {
            for refused in [
                Amplitude::from_diagram(split.clone()),
                Amplitude::new_deferred(
                    [Arc::clone(&plain), Arc::new(split)],
                    AmplitudeOptions::default(),
                ),
            ] {
                assert!(matches!(
                    refused,
                    Err(AmplitudeError::Diagram(DiagramError::SplitIndices { .. }))
                ));
            }
        }
    }

    /// The diagrams name the coupling, whose definition is a hatted scalar product.
    #[test]
    fn split_indices_in_couplings_are_refused() {
        let momentum = "gammalooprs::Q(0,spenso::mink(spenso::slice(gammalooprs::dim,4,split_indices_test::dim_hat)))";
        let json = include_str!("../../feynkit-model/tests/fixtures/sm.json");
        let coupling = r#""expression": "1𝑖*UFO::{}::G","#;
        assert_eq!(json.matches(coupling).count(), 1);
        let json = json.replace(
            coupling,
            &format!(r#""expression": "UFO::{{}}::G*spenso::dot({momentum},{momentum})","#),
        );
        let diagrams = compton(&Arc::new(Model::from_json(&json).unwrap()));
        for diagram in &diagrams {
            diagram
                .refuse_split_indices(STEP, None)
                .expect("the coupling is a name");
        }
        for refused in [
            Amplitude::from_diagram(Arc::clone(&diagrams[0])),
            Amplitude::new(diagrams.clone(), AmplitudeOptions::default()),
            Amplitude::new_deferred(diagrams.clone(), AmplitudeOptions::default()),
        ] {
            assert!(matches!(
                refused,
                Err(AmplitudeError::Diagram(DiagramError::SplitIndices { place, step: STEP, .. }))
                    if place == "the expanded couplings"
            ));
        }
    }

    #[test]
    fn unit_prefactors_leave_the_numerator_unchanged() {
        for diagram in compton(&standard_model()) {
            let numerator = diagram.numerator().unwrap();
            let product = numerator
                .try_mul(
                    &diagram
                        .numerator_prefactor()
                        .claim_private_indices(symbols::numerator_prefactor_scope())
                        .unwrap(),
                )
                .unwrap();
            let weighted = Amplitude::weighted_numerator(&diagram).unwrap();
            assert!(matches!(weighted, Cow::Borrowed(_)));
            assert_eq!(weighted.expression(), product.expression());
            assert_eq!(
                weighted.explicit_indices().unwrap().collect::<Vec<_>>(),
                product.explicit_indices().unwrap().collect::<Vec<_>>()
            );
            // The physical interface is imposed on the final term.
            let options = AmplitudeOptions::default();
            let mut ports =
                [weighted.as_ref(), &product].map(|tensor| tensor.structure().logical_slots());
            ports.iter_mut().for_each(|ports| ports.sort());
            assert_eq!(ports[0], ports[1]);

            let scaled = (*diagram)
                .clone()
                .with_numerator_prefactor(SymbolicTensor::infer(Atom::num(7)).unwrap());
            assert!(matches!(
                Amplitude::weighted_numerator(&scaled).unwrap(),
                Cow::Owned(_)
            ));
            let (unit, _) = Amplitude::diagram_term(&diagram, &options).unwrap();
            let (scaled, _) = Amplitude::diagram_term(&scaled, &options).unwrap();
            assert!(
                (scaled.expression() - unit.expression() * Atom::num(7))
                    .expand()
                    .is_zero()
            );

            // Both checked and algebraic rewrites of a contraction to one carry
            // no live explicit indices, so the scalar unit prefactor is skipped.
            let port =
                Minkowski {}
                    .new_rep(4)
                    .to_symbolic([function!(symbols::edge_index(), 0, 1)]);
            let carrier = SymbolicTensor::infer(
                function!(kinematics_symbols::momentum(), 0, &port)
                    * function!(kinematics_symbols::momentum(), 0, &port),
            )
            .unwrap();
            for unit in [
                carrier.with_checked_expression(Atom::one()).unwrap(),
                carrier.with_algebra_result(Atom::one()).unwrap(),
            ] {
                let with_unit = (*diagram).clone().with_numerator_prefactor(unit.clone());
                let weighted_unit = Amplitude::weighted_numerator(&with_unit).unwrap();
                assert!(matches!(weighted_unit, Cow::Borrowed(_)));
                let explicit_unit = numerator
                    .try_mul(
                        &unit
                            .claim_private_indices(symbols::numerator_prefactor_scope())
                            .unwrap(),
                    )
                    .unwrap();
                assert_eq!(weighted_unit.expression(), explicit_unit.expression());
                assert_eq!(
                    weighted_unit
                        .explicit_indices()
                        .unwrap()
                        .collect::<Vec<_>>(),
                    explicit_unit
                        .explicit_indices()
                        .unwrap()
                        .collect::<Vec<_>>()
                );
            }
        }
    }

    #[test]
    fn concurrent_individual_and_bulk_conjugate_reads_share_live_indices() {
        let model = standard_model();
        let diagrams = compton(&model);
        for _ in 0..8 {
            let deferred = Amplitude::new_deferred(diagrams.clone(), AmplitudeOptions::default())
                .unwrap()
                .conjugate()
                .unwrap();
            let (single, bulk) = thread::scope(|scope| {
                let left = scope.spawn(|| deferred.term(1).unwrap().unwrap().clone());
                let right = scope.spawn(|| deferred.try_terms().unwrap()[1].clone());
                (left.join().unwrap(), right.join().unwrap())
            });
            assert_eq!(single, bulk);
            assert_eq!(
                single.explicit_indices().unwrap().collect::<Vec<_>>(),
                bulk.explicit_indices().unwrap().collect::<Vec<_>>()
            );
            assert_eq!(
                deferred
                    .term(1)
                    .unwrap()
                    .unwrap()
                    .explicit_indices()
                    .unwrap()
                    .collect::<Vec<_>>(),
                bulk.explicit_indices().unwrap().collect::<Vec<_>>()
            );
        }
    }
}
