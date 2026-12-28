//! One entry point for the UV counterterm of a graph in GammaLoop's own
//! hedge-poset forest, split by the powers of the evanescent tag and of the
//! regulator, with one record per forest element.
//!
//! [`evaluate_forest`] calls the orchestrator's driver (admission of the
//! Lorentz scheme, the classified spinneys, the wood, the integration and the
//! assembly of the renormalization part) and reads the per-support values
//! from the integrated forests it returns; nothing is integrated twice. The
//! check flags, statistics, capabilities and the numerator record are in
//! [`crate::uv::records`].

use std::{collections::BTreeMap, time::Instant};

use eyre::Result;
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
};

use crate::{
    graph::{Graph, LMBext},
    model::Model,
    settings::global::OrientationPattern,
    utils::{GS, W_},
    uv::{
        ApproximationType, UVOrchestrator, UVgenerationSettings, UltravioletGraph,
        approx::{
            OrientationProjection,
            integrated::{DimensionAtTruncation, scalar_dimension_in, series_guarded},
        },
        bmhv_routing,
        hedge_poset::Forests as HedgePosetForests,
        admission::{AdmissionContext, ValidatedLoops},
        lorentz::{DirectOption, LorentzCtx, LorentzError, UncoveredKey},
        multiplet_guard::HeadVocabulary,
        records::{C12Witness, ForestChecks, ForestStats, c12_witness, checks_on_canonical_keys},
        settings::CTIdentifier,
        uv_graph::SpinneyClass,
    },
};

/// The records a [`ForestRequest`] asks for.
///
/// ```
/// use gammalooprs::uv::evaluation::RecordLevel;
///
/// assert_eq!(RecordLevel::default(), RecordLevel::None);
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RecordLevel {
    /// The graph's keys only.
    #[default]
    None,
    /// The keys and one [`ElementRecord`] per spinney of the graph.
    Elements,
    /// [`Self::Elements`] and the numerator record at tag zero of the graph
    /// and of every ghost-number-one element
    /// ([`ForestEvaluation::numerators_at_tag_zero`]), and the graph's keys
    /// before their canonical form ([`ForestEvaluation::raw_keys`]).
    ElementsAndNumerators,
}

/// What [`evaluate_forest`] computes besides the graph's keys.
///
/// ```
/// use gammalooprs::uv::evaluation::{ForestRequest, RecordLevel};
///
/// let request = ForestRequest { records: RecordLevel::Elements };
/// assert_eq!(ForestRequest::default().records, RecordLevel::None);
/// # let _ = request;
/// ```
#[derive(Debug, Clone, Default)]
pub struct ForestRequest {
    /// The records to return.
    pub records: RecordLevel,
}

/// Laurent keys: `(r, k)` holds the coefficient of `eta^r epsilon^-k`.
///
/// ```
/// use gammalooprs::uv::evaluation::LaurentKeys;
/// use symbolica::atom::Atom;
///
/// // eta/(72 eps^2) - 5 eta/(432 eps)
/// let keys = LaurentKeys::from([((1, 2), Atom::num((1, 72))), ((1, 1), Atom::num((-5, 432)))]);
/// assert_eq!(keys[&(1, 2)], Atom::num((1, 72)));
/// ```
pub type LaurentKeys = BTreeMap<(u32, u32), Atom>;

/// The written form of the keys of a [`ForestEvaluation`] (its graph keys
/// and its element values), so that a consumer of the keys can tell the two
/// forms apart without reading them. Records carry [`KeyForm::label`].
///
/// ```
/// use gammalooprs::uv::evaluation::KeyForm;
///
/// assert_eq!(KeyForm::Raw.label(), "raw");
/// assert_eq!(KeyForm::BMHV_CANONICAL.label(), "bmhv_canonical/1");
/// assert!(KeyForm::BMHV_CANONICAL.is_canonical());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeyForm {
    /// As the forest's assembly writes them: equal values may be written
    /// differently (dummy labels of the run). The keys of the conventional
    /// scheme, and every `raw_keys`.
    Raw,
    /// A canonical form of the scheme, named and versioned: two keys equal as
    /// values are equal as expressions. The version changes whenever the
    /// written form changes.
    Canonical {
        /// The form's name.
        name: &'static str,
        /// The form's version.
        version: u32,
    },
}

impl KeyForm {
    /// The canonical form of the BMHV scheme (`LorentzCtx::canonical_keys`):
    /// compact vectors of embeddings and Levi-Civita tensors in components,
    /// Idenso's BMHV algebra, dot products, dummy labels made canonical per
    /// monomial with the scalar products kept. Its version changes with every
    /// change of that written form.
    pub const BMHV_CANONICAL: KeyForm = KeyForm::Canonical {
        name: "bmhv_canonical",
        version: 1,
    };

    /// The BMHV keys in building blocks ([`crate::uv::blocks`]): the key
    /// `(r, k)` is the coefficient of `eta^r eps^-k`; full external objects
    /// by their barred and hatted parts; couplings in the model's input
    /// parameters; the Levi-Civita tensor `gammalooprs::levi_civita` with
    /// `levi_civita(0,1,2,3) = +1`. Version 2: every group invariant written
    /// as its number for the model's SU(N) (`blocks::numeric_group_invariants`,
    /// the last step) and colour factors in a basis of their open slots
    /// (`blocks::colour_in_basis`).
    pub const BMHV_BLOCKS: KeyForm = KeyForm::Canonical {
        name: "bmhv_blocks",
        version: 2,
    };

    /// The keys of the direct (coloured-vertex) method in the BMHV scheme, written by the
    /// same writer as [`Self::BMHV_BLOCKS`] (building blocks, couplings in the
    /// model's input parameters, numeric group invariants): no evanescent tag,
    /// so every key is `(0, k)`; `k >= 1` the coefficient of `eps^-k` of the
    /// graph's counterterm `-K [Rbar G]` (open pole, hatted parts kept), and at
    /// a ghost-number-one root `(0, 0)` the projected constant `-P [Rbar G]_0`
    /// with the sign of the poles, certified by
    /// [`ForestEvaluation::direct`].
    pub const BMHV_DIRECT: KeyForm = KeyForm::Canonical {
        name: "bmhv_direct",
        version: 1,
    };

    /// `raw`, or `<name>/<version>` of a canonical form.
    ///
    /// ```
    /// use gammalooprs::uv::evaluation::KeyForm;
    ///
    /// assert_eq!(KeyForm::Canonical { name: "x", version: 2 }.label(), "x/2");
    /// ```
    pub fn label(&self) -> String {
        match self {
            Self::Raw => "raw".to_owned(),
            Self::Canonical { name, version } => format!("{name}/{version}"),
        }
    }

    /// Whether the keys are in a canonical form.
    ///
    /// ```
    /// use gammalooprs::uv::evaluation::KeyForm;
    ///
    /// assert!(!KeyForm::Raw.is_canonical());
    /// ```
    pub fn is_canonical(&self) -> bool {
        matches!(self, Self::Canonical { .. })
    }
}

/// Whether the projected constant `(0, 0)` of a direct record is complete
/// (the direct method's completeness certificate).
///
/// ```
/// use gammalooprs::uv::evaluation::ConstantCertificate;
///
/// assert_eq!(ConstantCertificate::Complete.label(), "complete");
/// assert_eq!(ConstantCertificate::ZeroConvergentRoot.label(), "zero_convergent_root");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConstantCertificate {
    /// A ghost-number-one graph whose top is a coloured forest element: its
    /// `epsilon^0` window was complete (option A: every pair of the root kept
    /// through `epsilon^0`; option C: every root coefficient's projected
    /// constant at `epsilon^0`, or its complete product), so a missing
    /// `(0, 0)` key MEANS zero.
    Complete,
    /// A ghost-number-zero graph: a pole-only readout, no constant computed.
    NotRequested,
    /// A ghost-number-one graph whose top has a negative degree: not a forest
    /// element, no root counterterm; its poles and constant are zero by the
    /// definition the tagged method shares (the root is not subtracted).
    ZeroConvergentRoot,
    /// Any other ghost-number-one graph (no coloured top element was
    /// evaluated): no constant; a consumer refuses it.
    Incomplete,
}

impl ConstantCertificate {
    /// The certificate as written in a record.
    pub fn label(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::NotRequested => "not_requested",
            Self::ZeroConvergentRoot => "zero_convergent_root",
            Self::Incomplete => "incomplete",
        }
    }
}

/// The direct method's readout of a graph beside its keys: the sub-option
/// and the completeness certificate of the projected constant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DirectReadout {
    /// The sub-option (`A` or `C`).
    pub option: DirectOption,
    /// Whether the projected constant `(0, 0)` is complete.
    pub constant: ConstantCertificate,
    /// Option C's counts and requested orders (`None` under option A).
    pub option_c: Option<OptionCReadout>,
}

/// Option C's instrumentation of one graph (records).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct OptionCReadout {
    /// The root coefficients whose split by `P` was not certified and that
    /// kept a complete product (option A's window): the fallbacks.
    pub fallbacks: u64,
    /// The counts by channel at the ghost-number-one root's pairs.
    pub root: RootChannels,
    /// The largest order of `epsilon` through which a scalar integral was
    /// requested, over every node of the forest (`None`: none requested).
    pub scalar_order_max: Option<i64>,
    /// The same at the root's pairs only.
    pub root_scalar_order_max: Option<i64>,
    /// The largest Laurent order of a master integral required, and the
    /// largest number of orders beyond a master's leading power
    /// ([`IntegralRequests::master_order_max`]).
    pub master_order_max: Option<(i64, i64)>,
}

impl OptionCReadout {
    /// Option C's readout from the census of its evaluation; a census that did not run is refused
    /// (never "0 fallbacks, no requests" in place of a count that was not taken).
    pub fn from_census(requests: Option<&IntegralRequests>) -> eyre::Result<Self> {
        let requests = requests
            .ok_or_else(|| eyre::eyre!("option C: the integral-request census was not running"))?;
        Ok(Self {
            fallbacks: requests.root.fallbacks,
            root: requests.root,
            scalar_order_max: requests.scalar_order_max(),
            root_scalar_order_max: requests.root_scalar_order_max(),
            master_order_max: requests.master_order_max,
        })
    }
}

/// Option C's counts at the ghost-number-one root pairs of a graph (per
/// channel): the coefficients whose split by `P` is certified (`certified`),
/// each giving a planned pole readout of the whole coefficient (`pole`) and a
/// planned constant readout of its projection (`constant`, skipped when the
/// projection is zero: `zero_constant`); the coefficients whose split is NOT
/// certified, kept in a complete product (`fallbacks`); those kept complete
/// because of a depth margin (`margin`); the planned readouts and complete
/// products whose window is empty (no request, `empty`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RootChannels {
    /// Coefficients split by `P` (certified).
    pub certified: u64,
    /// Planned pole readouts (the whole coefficient through `1/eps`), counted when planned; those
    /// whose window is empty requested nothing and are counted again in `empty`.
    pub pole: u64,
    /// Planned constant readouts (`P c` at `eps^0` only), counted as `pole`.
    pub constant: u64,
    /// Certified coefficients with `P c = 0` (no constant alias).
    pub zero_constant: u64,
    /// Coefficients whose split is not certified: a complete product
    /// through `eps^0` (option A's window), COUNTED.
    pub fallbacks: u64,
    /// Coefficients kept complete because the root's cut is above `1/eps`
    /// (a depth margin).
    pub margin: u64,
    /// Planned readouts and complete products whose window is empty (no
    /// request).
    pub empty: u64,
    /// Certified coefficients whose projection has a higher valuation in
    /// `eps` than the whole coefficient (mixed hatted/physical: the split
    /// requests less than one complete window).
    pub mixed: u64,
}

impl RootChannels {
    /// The sum of two counts.
    pub fn add(&mut self, other: &Self) {
        self.certified += other.certified;
        self.pole += other.pole;
        self.constant += other.constant;
        self.zero_constant += other.zero_constant;
        self.fallbacks += other.fallbacks;
        self.margin += other.margin;
        self.empty += other.empty;
        self.mixed += other.mixed;
    }
}

/// The integral requests of one forest evaluation: option C's
/// instrumentation (in its records) and, when asked for
/// ([`set_integral_request_census`]), the same for every BMHV scheme, for the comparison
/// of the requested orders on matched scalar problems. Collected when the
/// aliases of a node are made (the planned windows, independent of the memo).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct IntegralRequests {
    /// Per scalar problem (the integral's canonical form and the loop
    /// monomial's exponents): the largest order of `epsilon` through which
    /// the integral was requested, over every node of the forest.
    pub scalar: BTreeMap<String, i64>,
    /// The same at the pairs of the graph's top only (the root).
    pub root_scalar: BTreeMap<String, i64>,
    /// Option C's counts by channel at the ghost-number-one root pairs.
    pub root: RootChannels,
    /// The largest Laurent order of a master integral that Vakint's RustRed
    /// finalization required during the evaluation, and the largest number
    /// of orders beyond a master's leading power (`vakint::census`); `None`
    /// when no master was required.
    pub master_order_max: Option<(i64, i64)>,
}

impl IntegralRequests {
    /// The largest order requested over the forest (`None`: no request).
    pub fn scalar_order_max(&self) -> Option<i64> {
        self.scalar.values().copied().max()
    }

    /// The largest order requested at the root's pairs.
    pub fn root_scalar_order_max(&self) -> Option<i64> {
        self.root_scalar.values().copied().max()
    }
}

/// The direct method's support-level checks of one coloured element ("C1 on
/// each coloured element's `P[.]_0`, before and after mass identification"):
/// the graph's checks read only the identified graph keys, while a coloured
/// child's constant is sewn into its parent.
#[derive(Debug, Clone, PartialEq)]
pub struct DirectElementChecks {
    /// The element's support (internal edges).
    pub support: Vec<usize>,
    /// C1 on the value after the identification `mUVexp -> mUV` and the
    /// exact-zero step, the projected constant `(0, 0)` read; the value read
    /// with the graph's dependent external momentum eliminated (as the graph
    /// keys are written; the recorded element value stays in edge momenta).
    pub checks: ForestChecks,
    /// C1 on the value BEFORE the identification, the constant read, without
    /// the auxiliary-mass flag: the expansion and vacuum masses are the IR
    /// rearrangement's expected monomials there; a logarithm, a master
    /// constant or a float is a forbidden remainder.
    pub checks_before_mass_identification: ForestChecks,
    /// The exact-zero step on the identified value.
    pub exact_zero: crate::uv::exact_zero::ExactZeroReport,
    /// The exact-zero step on the value BEFORE the identification: a zero group
    /// of a pole removed (no false flag), a flagged group of the constant
    /// retained and named with its terms and the reader's outcome (a defect
    /// that the identification hides is reported here).
    pub exact_zero_before_mass_identification: crate::uv::exact_zero::ExactZeroReport,
    /// The master constants found in the keys [`Self::checks`] reads (after
    /// the exact-zero step), admitted or not: evidence only.
    pub master_constants_found: crate::uv::admission::MasterConstantsFound,
    /// The same, in the keys [`Self::checks_before_mass_identification`] reads.
    pub master_constants_found_before_mass_identification: crate::uv::admission::MasterConstantsFound,
}

impl DirectElementChecks {
    /// THE support-level checks of one coloured element (one function for both
    /// mass states): C1 and the exact-zero step on its value after the
    /// identification (`after`) and before it (`before`), each with the rule of
    /// its state ([`crate::uv::exact_zero::MassState`]), a constant admitted
    /// only under `admission`, the element's context (its support's loops and
    /// ghost number; the SAME for both states).
    pub(crate) fn of_element(
        lorentz: &LorentzCtx,
        support: Vec<usize>,
        after: &LaurentKeys,
        before: &LaurentKeys,
        admission: AdmissionContext,
    ) -> Self {
        use crate::uv::exact_zero::{MassState, remove_zero_remainders_at};
        let ctx = Some(admission);
        let (cleaned, exact_zero) = remove_zero_remainders_at(lorentz, after, MassState::Identified, ctx);
        let (cleaned_before, exact_zero_before_mass_identification) =
            remove_zero_remainders_at(lorentz, before, MassState::BeforeIdentification, ctx);
        let found = |keys: &LaurentKeys| {
            crate::uv::admission::master_constants_found_in(keys, crate::uv::admission::reads_key(true))
        };
        Self {
            support,
            checks: MassState::Identified.checks(&cleaned, true, ctx),
            checks_before_mass_identification: MassState::BeforeIdentification
                .checks(&cleaned_before, true, ctx),
            exact_zero,
            exact_zero_before_mass_identification,
            master_constants_found: found(&cleaned),
            master_constants_found_before_mass_identification: found(&cleaned_before),
        }
    }

    /// Whether both states are clean.
    pub fn is_clean(&self) -> bool {
        self.checks.is_clean() && self.checks_before_mass_identification.is_clean()
    }

    /// The retained groups of both states (each labelled with its state).
    pub fn retained(&self) -> Vec<crate::uv::exact_zero::RetainedGroup> {
        self.exact_zero
            .retained
            .iter()
            .chain(&self.exact_zero_before_mass_identification.retained)
            .cloned()
            .collect()
    }
}

/// One spinney (forest element) of the graph.
///
/// ```
/// use gammalooprs::uv::{ApproximationType, evaluation::ElementRecord};
///
/// // The elements a role rule skipped: divergent, without a counterterm.
/// fn skipped(elements: &[ElementRecord]) -> Vec<&ElementRecord> {
///     elements
///         .iter()
///         .filter(|element| element.prescription == Some(ApproximationType::Unsubtracted))
///         .collect()
/// }
/// # let _ = skipped;
/// ```
#[derive(Debug, Clone)]
pub struct ElementRecord {
    /// The edge ids of the graph's internal edges in the spinney, ascending
    /// (its identity).
    pub support: Vec<usize>,
    /// Its loop count.
    pub loops: usize,
    /// Its degree of divergence, counted on the numerator mapped by the
    /// Lorentz scheme.
    pub dod: i32,
    /// `1` if it contains a vertex of an insertion role, else `0`.
    pub ghost_number: u8,
    /// Its boundary and internal particle content and the roles of its vertices.
    pub ct_identifier: CTIdentifier,
    /// Its prescription: the classifier's for a subtracted support,
    /// `Unsubtracted` for a divergent support that a prescription rule skips
    /// (a rule on the roles of its vertices), `None` for a convergent support
    /// (a negative degree of the support or of one of its connected
    /// components), which is never subtracted.
    pub prescription: Option<ApproximationType>,
    /// The keys of its counterterm `Z(gamma) = -K T Rbar gamma`, before the
    /// graph's projector, prefactor and overall factor, with the expansion
    /// mass identified with the vacuum mass (canonical under the BMHV scheme,
    /// as [`ForestEvaluation::keys`]); `None` for a support that is not
    /// subtracted (convergent or `Unsubtracted`), which has no counterterm.
    pub value: Option<LaurentKeys>,
    /// [`Self::value`] with the expansion mass (`mUVexp`) kept apart from the
    /// vacuum mass (`mUV`). With correct children a support whose every line
    /// has a mass `m_e` depends on the masses only through
    /// `m_e^2 + mUV^2 - mUVexp^2` (the child mass check).
    pub value_before_mass_identification: Option<LaurentKeys>,
    /// [`Self::value`] before the numeric step of the colour group (the
    /// group invariants `cas`, `idx`, `gram`, ... as symbols;
    /// `LorentzCtx::canonical_keys_with_symbolic_colour`): FOR DISPLAY; NOT
    /// CANONICAL; NEVER COMPARED. Conventional scheme: [`Self::value`].
    pub value_symbolic_colour: Option<LaurentKeys>,
}

/// The UV counterterm of a graph by keys, and its element records.
///
/// ```
/// use gammalooprs::uv::evaluation::ForestEvaluation;
///
/// // The highest pole of the graph's counterterm.
/// fn highest_pole(evaluation: &ForestEvaluation) -> Option<u32> {
///     evaluation.keys.keys().map(|(_, k)| *k).max()
/// }
/// # let _ = highest_pole;
/// ```
#[derive(Debug, Clone)]
pub struct ForestEvaluation {
    /// The keys of `Z(G) = -K T Rbar G`, the renormalization part of the
    /// hedge-poset orchestrator (with the graph's projector, prefactor,
    /// overall factor and colour algebra). Under the BMHV scheme in the
    /// scheme's canonical form (Idenso's BMHV algebra, dot products, dummy
    /// labels canonical per monomial): keys equal as values are equal as
    /// expressions whatever the dummy labels of the run, and the checks
    /// ([`Self::checks`]) read terms that cancel as cancelled.
    pub keys: LaurentKeys,
    /// [`Self::keys`] before the numeric step of the colour group (group
    /// invariants as symbols; `LorentzCtx::canonical_keys_with_symbolic_colour`):
    /// FOR DISPLAY; NOT CANONICAL; NEVER COMPARED. Conventional scheme:
    /// [`Self::keys`].
    pub keys_symbolic_colour: LaurentKeys,
    /// One record per non-empty spinney when requested.
    pub elements: Vec<ElementRecord>,
    /// [`Self::keys`] with the expansion mass kept apart from the vacuum mass,
    /// when records are requested and the whole graph is a subtracted
    /// support whose assembly reproduces [`Self::keys`] once the masses are
    /// identified (the graph's projector, prefactor and overall factor
    /// applied to its element value, without the colour simplification);
    /// `None` otherwise, in particular for every graph whose colour
    /// simplification changes the assembly (as a colour structure of QCD or
    /// the Standard Model does): D2A and C9b before the identification are
    /// then not available from the records.
    pub keys_before_mass_identification: Option<LaurentKeys>,
    /// The numerator record at tag zero ([`RecordLevel::ElementsAndNumerators`]):
    /// `(support, numerator)` for the whole graph first, then for every
    /// ghost-number-one element; each numerator after the scheme's algebra,
    /// at `eta = 0` and without its hatted terms
    /// (`LorentzCtx::numerator_at_tag_zero`). A ghost-number-one numerator in
    /// the hatted ideal gives zero (Lemma E with Dirac traces).
    pub numerators_at_tag_zero: Vec<(Vec<usize>, Atom)>,
    /// Flags of the graph's pole keys (auxiliary mass, logarithm, master
    /// constant, floating-point number), evaluated on the keys in the
    /// scheme's canonical form (`LorentzCtx::canonical_keys`), so a term that
    /// cancels as a value raises no flag.
    pub checks: ForestChecks,
    /// The master constants found in the keys [`Self::checks`] reads, on the
    /// same keys, by C1's own predicate, admitted or not
    /// ([`crate::uv::admission::master_constants_found_in`]): per key `"r,k"`,
    /// the sorted distinct atoms (`"zeta(3)"`). Evidence only: nothing decides
    /// on it; the record writes it only when non-empty.
    pub master_constants_found: crate::uv::admission::MasterConstantsFound,
    /// The witness C12 of the ordinary graph and its ordinary children
    /// (tagged keys; hatted objects in a child's pole atom), evaluated on
    /// canonical keys; empty without element records.
    pub c12: C12Witness,
    /// Size and wall time of the evaluation.
    pub stats: ForestStats,
    /// [`Self::keys`] as the forest's assembly writes them, before the
    /// canonical form, at [`RecordLevel::ElementsAndNumerators`]; `None`
    /// otherwise. Under the BMHV scheme their dummy labels depend on the run,
    /// and terms equal as values may stand apart (an auxiliary-mass term that
    /// cancels only after the embedding pairs are identified, for instance).
    pub raw_keys: Option<LaurentKeys>,
    /// The form of [`Self::keys`], of the element values and of
    /// [`Self::keys_before_mass_identification`]: [`KeyForm::BMHV_CANONICAL`]
    /// under the BMHV scheme, [`KeyForm::Raw`] in the conventional scheme.
    pub key_form: KeyForm,
    /// What the exact reduction removed from the pole keys before C1
    /// ([`crate::uv::exact_zero::remove_zero_remainders`]): run only when a
    /// pole key raises a flag of C1 in canonical form; empty otherwise.
    pub exact_zero: crate::uv::exact_zero::ExactZeroReport,
    /// What the key writer left uncovered, per site (`graph keys`, `element
    /// <support> value`, `element <support> value before the mass
    /// identification`) and key: the colour signatures without a basis and the
    /// full Minkowski slots outside the building blocks (the lists it also logs;
    /// `LorentzCtx::canonical_keys_reporting`). Empty in the conventional scheme.
    pub uncovered: Vec<(String, UncoveredKey)>,
    /// The external momentum (index `i` of `P(i)`, the order of the record's
    /// legs) that the loop-momentum basis of the evaluation eliminates by
    /// momentum conservation (`multiplet_guard::eliminated_external_momentum`).
    pub momentum_eliminated: Option<usize>,
    /// The direct method's sub-option and the completeness certificate of the
    /// projected constant `(0, 0)`; `None` under every other setting.
    pub direct: Option<DirectReadout>,
    /// The direct method's support-level checks of every coloured element
    /// (records at the element level only); empty under every other setting.
    pub direct_element_checks: Vec<DirectElementChecks>,
    /// The integral requests of the evaluation (scalar problems and the
    /// orders requested; option C's counts by channel): under option C
    /// always, under every other BMHV method when the census was asked for
    /// ([`set_integral_request_census`]); `None` otherwise. Never written into
    /// a record of the tagged method.
    pub integral_requests: Option<IntegralRequests>,
    /// The repeated Lorentz indices that the algebra of the direct method left before the poles were cut, each proved
    /// harmless or contracted ([`crate::uv::open_contractions`]); a record states them only when there are any.
    pub open_contractions: crate::uv::open_contractions::OpenContractions,
}

/// Empty the process-wide memo of scalar vacuum integrals of the BMHV
/// pipeline, so that the evaluations that follow request every integral from
/// Vakint (a comparison of the master orders requested by two methods in one
/// process). No effect on any value.
pub fn clear_scalar_integral_memo() {
    crate::uv::approx::coefficient_alias::clear_scalar_memo();
}

/// Ask for the integral-request census ([`ForestEvaluation::integral_requests`])
/// of every forest evaluation of this thread, under every BMHV scheme (option
/// C collects it always): the comparison of the requested orders on matched
/// scalar problems.
pub fn set_integral_request_census(on: bool) {
    crate::uv::approx::coefficient_alias::set_census_requested(on);
}

/// Whether the integral-request census is asked for on this thread ([`set_integral_request_census`]; the drop guard
/// of `gammaloop-request-census` turns it off again).
pub fn integral_request_census_asked() -> bool {
    crate::uv::approx::coefficient_alias::census_requested()
}

/// The UV counterterm of `graph` by keys of the evanescent tag (BMHV) and of
/// the regulator, through the hedge-poset orchestrator (which admits the
/// Lorentz scheme first).
///
/// # Errors
///
/// A refusal of the scheme's admission ([`LorentzError`]), a failure of the
/// forest, [`LorentzError::NotPolynomialInTag`] when a coefficient is not
/// a polynomial in the tag, or a scalar dimension left in a key.
///
/// # Examples
///
/// ```
/// use gammalooprs::{
///     graph::Graph,
///     model::Model,
///     uv::{
///         UVgenerationSettings,
///         evaluation::{ForestRequest, RecordLevel, evaluate_forest},
///     },
/// };
///
/// // The keys of a graph and the value of each subtracted element.
/// fn report(graph: &mut Graph, model: &Model, settings: &UVgenerationSettings) -> eyre::Result<()> {
///     let request = ForestRequest { records: RecordLevel::Elements };
///     let evaluation = evaluate_forest(graph, model, settings, &request)?;
///     for ((r, k), coefficient) in &evaluation.keys {
///         println!("eta^{r} eps^-{k}: {coefficient}");
///     }
///     for element in evaluation.elements.iter().filter(|element| element.value.is_some()) {
///         println!("edges {:?}: {} loops, degree {}", element.support, element.loops, element.dod);
///     }
///     Ok(())
/// }
/// # let _ = report;
/// ```
pub fn evaluate_forest(
    graph: &mut Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    request: &ForestRequest,
) -> Result<ForestEvaluation> {
    evaluate_forest_with_depth(graph, model, settings, request, 0)
}

/// [`evaluate_forest`] with the forest's vacuum integrals computed
/// `depth_margin` orders of `epsilon` beyond the forest's own depth rule
/// (conventional: `L + 1` terms for every node of an `L`-loop forest; BMHV:
/// the poles of the root exactly, see `orchestrator::apply_depth_margin`).
/// Pole keys that do not change between margins 0 and 1 are converged in
/// depth (the depth-convergence check).
///
/// ```
/// use gammalooprs::{
///     graph::Graph,
///     model::Model,
///     uv::{UVgenerationSettings, evaluation::{ForestRequest, evaluate_forest_with_depth}},
/// };
///
/// // Whether the pole keys of a graph are converged in the depth of its integrals.
/// fn converged(graph: &Graph, model: &Model, settings: &UVgenerationSettings) -> eyre::Result<bool> {
///     let poles = |margin| -> eyre::Result<Vec<_>> {
///         let mut graph = graph.clone();
///         let request = ForestRequest::default();
///         let evaluation = evaluate_forest_with_depth(&mut graph, model, settings, &request, margin)?;
///         Ok(evaluation.keys.into_iter().filter(|((_, k), _)| *k >= 1).collect())
///     };
///     Ok(poles(0)? == poles(1)?)
/// }
/// # let _ = converged;
/// ```
///
/// # Errors
///
/// As [`evaluate_forest`].
/// `graph` with every coupling symbol `UFO::<coupling>` of its vertex, edge
/// and global numerators replaced by the coupling's expression in the
/// model's input parameters ([`Model::expand_parameters`], exact). A
/// coupling whose expression holds a regulator is refused: under BMHV such a
/// coupling never reaches the forest (the scheme's admission refuses it), so
/// one here is a bug of the caller, never a value to approximate.
/// The number of top-level summands of `value`.
fn atom_terms(value: &Atom) -> usize {
    match value.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    }
}

/// Whether a coupling depends on the regulator: a Laurent block whose
/// expression holds its variable (a block of the order `eps^0` alone, a
/// finite counterterm, is its expression).
pub(crate) fn regulated(coupling: &crate::model::Coupling) -> bool {
    coupling
        .laurent
        .as_ref()
        .is_some_and(|laurent| coupling.expression.contains_symbol(laurent.variable()))
}

/// A coupling whose expression in the model's input parameters (internal
/// parameters expanded) holds the evanescent tag, the hatted dimension, the
/// full dimension or the regulator (`symbols`, from
/// `LorentzCtx::symbols_refused_in_couplings`), used in a numerator of `graph`
/// (vertex, edge or global), refused by name
/// (`LorentzError::CouplingWithForestSymbol`): written into the numerator, its
/// tag would be counted in the key index `r` (closed hatted cycles) as if the
/// forest had made it, and a dimension or the regulator hidden in an internal
/// parameter escapes the admission's literal check. The treatment of tagged
/// couplings (the remainders `E*`, `hatDelta*` of the next order carry `eta^n`)
/// is not defined yet: fail closed, whatever `--symbolic-couplings` says (the
/// forest itself writes every coupling in the input parameters). A coupling
/// that only the model lists, outside the graph, is not refused. With `weights`
/// (the direct method) the graph's projector and overall factor are scanned
/// too; the tagged method's scan is unchanged.
pub(crate) fn refuse_couplings_with_forest_symbols(
    graph: &Graph,
    model: &Model,
    symbols: &[Symbol],
    weights: bool,
) -> Result<()> {
    if symbols.is_empty() {
        return Ok(());
    }
    let mut numerators: Vec<&Atom> = graph
        .underlying
        .iter_nodes()
        .map(|(_, _, vertex)| &vertex.num.value)
        .collect();
    numerators.extend(
        graph
            .underlying
            .iter_edges()
            .map(|(_, _, data)| &data.data.num.value),
    );
    numerators.push(&graph.global_prefactor.num);
    if weights {
        numerators.push(&graph.global_prefactor.projector);
        numerators.push(&graph.overall_factor);
    }
    for coupling in model.couplings() {
        let name = symbolica::symbol!(format!("UFO::{}", coupling.name));
        if !numerators
            .iter()
            .any(|numerator| numerator.contains_symbol(name))
        {
            continue;
        }
        let expanded = model.expand_parameters(&coupling.expression)?;
        if let Some(symbol) = symbols
            .iter()
            .find(|symbol| expanded.contains_symbol(**symbol))
        {
            return Err(eyre::Report::new(
                crate::uv::LorentzError::CouplingWithForestSymbol {
                    graph: graph.name.clone(),
                    coupling: coupling.name.clone(),
                    symbol: symbol.get_stripped_name().to_owned(),
                    expression: coupling.expression.to_string(),
                },
            ));
        }
    }
    Ok(())
}

/// Open (append) the workflow trace of the BMHV pipeline: one JSON line per
/// stage of every forest node (format `gammaloop.workflow_trace/1`).
pub fn open_workflow_trace(path: &std::path::Path) -> Result<()> {
    crate::uv::approx::prefactor::open_workflow_trace(path)
}

/// Dump the objects of every stage of every forest node of the graph `graph`
/// (as Symbolica canonical text, one file per node, stage and direction) into
/// `dir`.
pub fn open_workflow_dump(graph: &str, dir: &std::path::Path) -> Result<()> {
    crate::uv::approx::prefactor::open_workflow_dump(graph, dir)
}

pub fn couplings_in_parameters(graph: &mut Graph, model: &Model) -> Result<()> {
    let mut replacements = Vec::new();
    for coupling in model.couplings() {
        if regulated(coupling) {
            continue;
        }
        let expanded = model.expand_parameters(&coupling.expression)?;
        replacements.push(symbolica::id::Replacement::new(
            Atom::var(symbolica::symbol!(format!("UFO::{}", coupling.name))).to_pattern(),
            expanded.to_pattern(),
        ));
    }
    let laurent: Vec<Symbol> = model
        .couplings()
        .iter()
        .filter(|coupling| regulated(coupling))
        .map(|coupling| symbolica::symbol!(format!("UFO::{}", coupling.name)))
        .collect();
    let rewrite = |value: &Atom| -> Result<Atom> {
        if let Some(symbol) = laurent
            .iter()
            .find(|symbol| value.contains_symbol(**symbol))
        {
            return Err(eyre::eyre!(
                "the coupling {} has a Laurent block in the regulator and cannot be written in the \
                 input parameters inside the BMHV forest",
                symbol.get_name()
            ));
        }
        Ok(value.replace_multiple(&replacements))
    };
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.num.value = rewrite(&vertex.num.value)?;
    }
    let edges: Vec<_> = graph
        .underlying
        .iter_edges()
        .map(|(_, edge, _)| edge)
        .collect();
    for edge in edges {
        let value = rewrite(&graph.underlying[edge].num.value)?;
        graph.underlying[edge].num.value = value;
    }
    graph.global_prefactor.num = rewrite(&graph.global_prefactor.num)?;
    Ok(())
}

/// The four-dimensional external space on the Feynman rules of `graph`: the projector on every vertex and line
/// numerator and on the global numerator and projector ([`crate::uv::external_space::ExternalProjector::apply`]).
fn external_space_on_rules(
    graph: &mut Graph,
    projector: &crate::uv::external_space::ExternalProjector,
) -> Result<()> {
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.num.value = projector.apply(&vertex.num.value)?;
    }
    let edges: Vec<_> = graph
        .underlying
        .iter_edges()
        .map(|(_, edge, _)| edge)
        .collect();
    for edge in edges {
        let value = projector.apply(&graph.underlying[edge].num.value)?;
        graph.underlying[edge].num.value = value;
    }
    graph.global_prefactor.num = projector.apply(&graph.global_prefactor.num)?;
    graph.global_prefactor.projector = projector.apply(&graph.global_prefactor.projector)?;
    Ok(())
}

/// `P_ext` on keys under the four-dimensional external space (`projector` `Some`); unchanged otherwise. Returns the
/// keys and the number of dropped terms.
fn external_space_on_keys(
    projector: Option<&crate::uv::external_space::ExternalProjector>,
    keys: LaurentKeys,
) -> Result<(LaurentKeys, usize)> {
    match projector {
        Some(projector) => projector.project_keys(&keys),
        None => Ok((keys, 0)),
    }
}

/// Read the raw element in the graph's independent external momenta. Apply the substitution
/// before writing the Lorentz building blocks so sums expand in components.
pub(super) fn independent_element_keys(
    lorentz: &LorentzCtx,
    value: &Atom,
    external_momenta: &[symbolica::id::Replacement],
    dimensions: &[Symbol],
    guard: Option<&KeyValueGuard>,
    projector: Option<&crate::uv::external_space::ExternalProjector>,
    site: &'static str,
) -> Result<LaurentKeys> {
    let replaced = value.replace_multiple(external_momenta);
    let keys = lorentz
        .canonical_keys_reporting(&guarded_keys(
            &replaced,
            lorentz.evanescent_tag(),
            dimensions,
            guard,
            site,
        )?)?
        .0;
    Ok(external_space_on_keys(projector, keys)?.0)
}

pub fn evaluate_forest_with_depth(
    graph: &mut Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    request: &ForestRequest,
    depth_margin: u32,
) -> Result<ForestEvaluation> {
    // The direct method's loop normalisation, before the graph's trace and anything else
    crate::uv::lorentz::admit_direct_normalisation(settings)?;
    // a forest evaluation while an integral-request census runs on this thread
    // (a nested evaluation) is refused, whatever its own scheme and census
    // request: its scalar requests and its master orders would enter the outer
    // census
    if crate::uv::approx::coefficient_alias::census_running() {
        return Err(eyre::eyre!(
            "NestedCensusRefused: graph {}: a forest evaluation while an integral-request census runs on this thread",
            graph.name
        ));
    }
    let started = Instant::now();
    // BMHV with `loop_momentum_rule`: the forest of a copy of the graph with
    // the rule's basis (`bmhv_routing`); the values do not depend on it.
    let mut rerouted;
    let graph = match bmhv_routing::rule_basis_of(graph, model, settings)? {
        Some(lmb) => {
            rerouted = graph.clone();
            rerouted.loop_momentum_basis = lmb;
            &mut rerouted
        }
        None => graph,
    };
    // BMHV: the Feynman rules with every coupling written in the model's
    // input parameters, so that terms which differ by a number merge.
    crate::uv::approx::prefactor::trace_graph(&graph.name);
    // behind a guard, like the census below: an early return leaves no count on the thread
    let open_contractions = crate::uv::open_contractions::Counting::start();
    let index_guards = crate::uv::index_guards::Watch::start(&graph.name);
    // option C's instrumentation (and the census when asked for): a fresh one
    // per evaluation, taken at its end
    let census = settings.lorentz_scheme.bmhv_settings().is_some()
        && (settings.lorentz_scheme.direct_option() == Some(DirectOption::C)
            || crate::uv::approx::coefficient_alias::census_requested());
    // the census behind a guard: a nested census is refused, and an early return ends it (no census
    // is left on the thread)
    let census_guard = if census {
        Some(crate::uv::approx::coefficient_alias::CensusGuard::start()?)
    } else {
        None
    };
    if settings.lorentz_scheme.bmhv_settings().is_some() {
        let used = bmhv_routing::external_momentum_edges(graph, &graph.loop_momentum_basis);
        let (admitted, any) = bmhv_routing::external_momentum_edges_min(graph)?;
        crate::uv::approx::prefactor::trace_line(
            "feynman_rules",
            started.elapsed().as_secs_f64(),
            (0, 0),
            (0, 0),
            None,
            serde_json::json!({
                "edges_with_external_momentum": used,
                "edges_with_external_momentum_min": admitted,
                "edges_with_external_momentum_min_any_basis": any,
                "external_space": LorentzCtx::new(settings, model)?.external_space().name(),
            }),
            -1,
        );
    }
    let mut in_parameters;
    let graph = if settings.lorentz_scheme.bmhv_settings().is_some() {
        // The scheme's admission first (a coupling with a power of the
        // regulator is refused by name, `CouplingWithEpsilon`, before the
        // couplings are written in parameters), then the couplings that hold
        // the tag or the hatted dimension.
        settings
            .lorentz_scheme
            .admit_graph(graph, model, settings)?;
        refuse_couplings_with_forest_symbols(
            graph,
            model,
            &LorentzCtx::new(settings, model)?.symbols_refused_in_couplings(),
            settings.lorentz_scheme.direct_option().is_some(),
        )?;
        in_parameters = graph.clone();
        couplings_in_parameters(&mut in_parameters, model)?;
        // Four-dimensional external space: the hatted occurrences of the true external momenta and of the open
        // indices of the external legs are zero in the Feynman rules; the forest nodes do the same for what their
        // routing adds (`Integrated::run`). Under the direct method only on a graph of ghost number one.
        let rules_lorentz = LorentzCtx::new(settings, model)?;
        if let Some(projector) = rules_lorentz.external_projector(&in_parameters) {
            let ghost_one = !in_parameters
                .support_roles(&in_parameters.full_filter(), model)
                .is_disjoint(&rules_lorentz.insertion_roles());
            crate::uv::external_space::refuse_on_ghost_zero(
                rules_lorentz.external_space(),
                rules_lorentz.is_direct(),
                u8::from(ghost_one),
            )?;
            external_space_on_rules(&mut in_parameters, &projector)?;
        }
        if crate::uv::approx::prefactor::dumping() {
            let objects: Vec<(String, Atom)> = in_parameters
                .underlying
                .iter_nodes()
                .map(|(_, _, vertex)| {
                    (
                        format!("vertex {}", vertex.name.value),
                        vertex.num.value.clone(),
                    )
                })
                .chain(
                    in_parameters
                        .underlying
                        .iter_edges()
                        .map(|(_, edge, data)| {
                            (
                                format!("edge {}", usize::from(edge)),
                                data.data.num.value.clone(),
                            )
                        }),
                )
                .collect();
            let refs: Vec<(String, &Atom)> = objects.iter().map(|(l, a)| (l.clone(), a)).collect();
            crate::uv::approx::prefactor::dump_objects("feynman_rules", "out", Some(-1), &refs);
        }
        &mut in_parameters
    } else {
        graph
    };
    // The direct method reads only a full root: a graph whose top is not a forest element but which
    // holds a divergent proper spinney is refused by name before its forest is computed.
    if LorentzCtx::new(settings, model)?.is_direct() {
        refuse_unread_proper_terminal(graph, model, settings)?;
    }
    let pattern = OrientationPattern::default();
    let (part, forests) = UVOrchestrator::HedgePoset.renormalization_part_and_forests(
        graph,
        model,
        OrientationProjection::new(&[], &pattern),
        settings,
        depth_margin,
    )?;
    let forests = forests.expect("the hedge-poset orchestrator returns its forests");
    let lorentz = LorentzCtx::new(settings, model)?;
    let tag = lorentz.evanescent_tag();
    let dimensions = lorentz.scalar_dimensions();
    let guard = KeyValueGuard::of(&lorentz, model);
    // Under BMHV the keys are given in the scheme's canonical form (embedding
    // pairs closed, dummies labelled per monomial), so that they compare and
    // sum as values and the checks read terms that cancel as cancelled.
    let raw_keys = guarded_keys(
        &part.expression,
        tag,
        &dimensions,
        guard.as_ref(),
        "graph keys",
    )?;
    let keys_clock = Instant::now();
    let mut uncovered: Vec<(String, UncoveredKey)> = Vec::new();
    let (mut keys, mut keys_symbolic_colour, keys_uncovered) =
        lorentz.canonical_keys_reporting(&raw_keys)?;
    // Four-dimensional external space: the hatted occurrences of the true external objects were zero from the
    // Feynman rules on; `P_ext` drops the hatted parts of their full occurrences (exact, `uv::external_space`), on
    // the graph keys here and on every element's keys below.
    let external_projector = lorentz.external_projector(graph);
    let key_terms_dropped_by_p_ext;
    (keys, key_terms_dropped_by_p_ext) = external_space_on_keys(external_projector.as_ref(), keys)?;
    (keys_symbolic_colour, _) = external_space_on_keys(external_projector.as_ref(), keys_symbolic_colour)?;
    if let Some(guard) = guard.as_ref() {
        guard.check_heads(&keys, "graph keys")?;
    }
    uncovered.extend(
        keys_uncovered
            .into_iter()
            .map(|entry| ("graph keys".to_owned(), entry)),
    );
    crate::uv::approx::prefactor::trace_line(
        "keys",
        keys_clock.elapsed().as_secs_f64(),
        (
            raw_keys.values().map(atom_terms).sum(),
            keys.values().map(atom_terms).sum(),
        ),
        (
            raw_keys.values().map(|v| v.as_view().get_byte_size()).sum(),
            keys.values().map(|v| v.as_view().get_byte_size()).sum(),
        ),
        None,
        serde_json::json!({
            "key_form": lorentz.key_form().label(),
            "keys": keys.len(),
            "external_space": lorentz.external_space().name(),
            "key_terms_dropped_by_p_ext": key_terms_dropped_by_p_ext,
            "colour_zero_by_reduction_cumulative": crate::uv::blocks::COLOUR_ZERO_BY_REDUCTION
                .load(std::sync::atomic::Ordering::Relaxed),
        }),
        -1,
    );

    let mut elements = Vec::new();
    // C12 (ii) reads every ordinary child before the building-block split
    // (`records::c12_witness`): the keys as the forest returns them.
    let mut before_blocks: BTreeMap<Vec<usize>, LaurentKeys> = BTreeMap::new();
    let mut c12 = C12Witness::default();
    let mut checks_seconds = 0.0;
    // the time spent writing element values in the keys' normal form (trace stage `element_keys`)
    let (mut element_seconds, mut element_values) = (0.0f64, 0usize);
    let mut canonical_fallbacks = 0;
    let mut keys_before_mass_identification = None;
    let mut numerators_at_tag_zero = Vec::new();
    let mut direct_element_checks = Vec::new();
    if request.records != RecordLevel::None {
        let root = graph.full_filter();
        // the graph's ghost number by the rule of an element's (below: THE predicate `admission::ghost_of`, the roles
        // of its vertices against the insertion roles), for the whole graph: (i) of C12 applies to every ghost-zero
        // graph, whether or not the whole graph is an element of its forest (it is one only with a local dod >= 0)
        let graph_ordinary =
            crate::uv::admission::ghost_of(graph, &root, model, &lorentz) == crate::uv::admission::Ghost::Zero;
        // C3's numerator record has no meaning in the direct method: not produced
        let with_numerators =
            request.records == RecordLevel::ElementsAndNumerators && !lorentz.is_direct();
        let empty = graph.underlying.empty_subgraph::<SuBitGraph>();
        let mut internal = graph
            .underlying
            .iter_edges()
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<Vec<_>>();
        internal.sort_unstable();
        // the graph's external edges' momenta in its independent external momenta, as the graph
        // keys are written (the elimination the direct method's element-level checks read)
        let external_momenta: Vec<symbolica::id::Replacement> = graph.replacement_impl(
            |edge, loop_part, external_part| {
                symbolica::id::Replacement::new(
                    symbolica::atom::FunctionBuilder::new(GS.emr_mom)
                        .add_arg(usize::from(edge))
                        .add_arg(Atom::var(W_.x___))
                        .finish()
                        .to_pattern(),
                    (loop_part + external_part).to_pattern(),
                )
            },
            &root,
            &graph.loop_momentum_basis,
            GS.loop_mom,
            GS.external_mom,
            &[Atom::var(W_.x___)],
            &[Atom::var(W_.x___)],
            |pair: &linnet::half_edge::involution::HedgePair| !pair.is_paired(),
            false,
        );
        // an element's value with the graph's dependent external momentum eliminated, in canonical
        // keys after `P_ext`: read by the direct method's element-level checks and, on the whole
        // graph, by C12 (i)
        let eliminated = |value: &Atom, site: &'static str| {
            independent_element_keys(
                &lorentz,
                value,
                &external_momenta,
                &dimensions,
                guard.as_ref(),
                external_projector.as_ref(),
                site,
            )
        };
        // the whole graph's value before the mass identification, kept for C12 (i) when the
        // graph's ghost number is zero (`records::c12_witness`; the tagged method only)
        let mut root_raw: Option<Atom> = None;
        if with_numerators {
            let numerator = graph.numerator(&root, &empty).get_single_atom()?;
            numerators_at_tag_zero
                .push((internal.clone(), lorentz.numerator_at_tag_zero(numerator)?));
        }
        for spinney in graph.spinneys(&root) {
            if spinney.filter.is_empty() {
                continue;
            }
            let mut support = graph
                .underlying
                .iter_edges_of(&spinney.filter)
                .filter(|(pair, _, _)| pair.is_paired())
                .map(|(_, edge, _)| usize::from(edge))
                .collect::<Vec<_>>();
            support.sort_unstable();
            let loops = graph.n_loops(&spinney.filter);
            let dod = if lorentz.is_bmhv() {
                graph.compute_dod_with(&spinney.filter, &|numerator| {
                    lorentz.numerator_dimensions(numerator)
                })
            } else {
                graph.compute_dod(&spinney.filter)
            };
            let roles = graph.support_roles(&spinney.filter, model);
            // the element's ghost number by THE predicate of the graph's direct readout and of C1's context, and its
            // admission context: its support's loops (as `loops` above) and that ghost number
            let element_ghost = crate::uv::admission::ghost_of(graph, &spinney.filter, model, &lorentz);
            let ghost_number = element_ghost.number();
            let element_admission = AdmissionContext::new(
                &lorentz,
                ValidatedLoops::of_support(graph, &spinney.filter),
                element_ghost,
            );
            let mut ct_identifier = graph.ct_identifier(&spinney.filter, model);
            ct_identifier.vertex_roles = Some(roles);
            let filter: SuBitGraph = spinney.filter.clone();
            let classified = graph.classify_spinney_in(
                spinney,
                &root,
                model,
                settings,
                &graph.loop_momentum_basis,
            )?;
            let (prescription, value, value_before_mass_identification, value_symbolic_colour) =
                match classified {
                    SpinneyClass::Subtracted(classified) => {
                        let raw = forests.counterterm_for_support_in(&filter, &lorentz)?;
                        if support == internal {
                            keys_before_mass_identification = root_keys_before_mass_identification(
                                graph,
                                settings,
                                &lorentz,
                                &raw,
                                &keys,
                                guard.as_ref(),
                            )?;
                        }
                        let element_clock = Instant::now();
                        let identified = identify_masses(&raw);
                        let identified_keys = guarded_keys(
                            &identified,
                            tag,
                            &dimensions,
                            guard.as_ref(),
                            "element value",
                        )?;
                        let (mut value, mut symbolic, value_uncovered) =
                            lorentz.canonical_keys_reporting(&identified_keys)?;
                        if let Some(guard) = guard.as_ref() {
                            guard.check_heads(&value, "element value")?;
                        }
                        let site = format!("element {support:?} value");
                        uncovered.extend(
                            value_uncovered
                                .into_iter()
                                .map(|entry| (site.clone(), entry)),
                        );
                        // the same key writer on the same keys: written once when the
                        // mass identification changes nothing
                        let (before, mut value_before_mass_identification) = if identified == raw {
                            (identified_keys, value.clone())
                        } else {
                            let before = guarded_keys(
                                &raw,
                                tag,
                                &dimensions,
                                guard.as_ref(),
                                "element value before the mass identification",
                            )?;
                            let (before_value, _, before_uncovered) =
                                lorentz.canonical_keys_reporting(&before)?;
                            if let Some(guard) = guard.as_ref() {
                                guard.check_heads(
                                    &before_value,
                                    "element value before the mass identification",
                                )?;
                            }
                            let site =
                                format!("element {support:?} value before the mass identification");
                            uncovered.extend(
                                before_uncovered
                                    .into_iter()
                                    .map(|entry| (site.clone(), entry)),
                            );
                            (before, before_value)
                        };
                        // the direct method: C1 and the exact-zero step on a coloured element, in
                        // both mass states, on its value with the graph's dependent external
                        // momentum eliminated, as the graph keys are written (the edge momenta of
                        // the external edges obey momentum conservation, which the value written in
                        // both of them does not show); the recorded value stays in edge momenta and
                        // loses the zero groups found (below). Four-dimensional external space: C1
                        // and the exact-zero step read the element's keys after `P_ext`, in both
                        // mass states, as the graph keys are read (canonical, momentum eliminated,
                        // then projected); under the full space there is no projector and the keys
                        // are unchanged. The groups found are removed from the unprojected value
                        // below, which is projected afterwards: a group is a set of whole terms
                        // sharing one non-local factor and `P_ext` keeps or drops whole terms
                        if lorentz.is_direct()
                            && classified.renormalization_scheme == ApproximationType::ColouredPolePart
                        {
                            let after = eliminated(
                                &identified,
                                "element value (external momenta eliminated)",
                            )?;
                            let before_keys = if identified == raw {
                                after.clone()
                            } else {
                                eliminated(
                                    &raw,
                                    "element value before the mass identification (external momenta eliminated)",
                                )?
                            };
                            let element_checks = DirectElementChecks::of_element(
                                &lorentz,
                                support.clone(),
                                &after,
                                &before_keys,
                                element_admission,
                            );
                            // the recorded value, its display and the value before the
                            // identification lose the zero groups of their state (one rule, the
                            // graph keys' at the end of the forest); a group's factor is the same
                            // with and without the dependent external momentum eliminated, and its
                            // sum is zero under momentum conservation
                            let removed = &element_checks.exact_zero.removed_groups;
                            if !removed.is_empty() {
                                value = crate::uv::exact_zero::without_removed_groups(
                                    &value,
                                    removed,
                                    Some(element_admission),
                                );
                                symbolic = crate::uv::exact_zero::without_removed_groups(
                                    &symbolic,
                                    removed,
                                    Some(element_admission),
                                );
                            }
                            let removed_before =
                                &element_checks.exact_zero_before_mass_identification.removed_groups;
                            if !removed_before.is_empty() {
                                value_before_mass_identification =
                                    crate::uv::exact_zero::without_removed_groups_at(
                                        &value_before_mass_identification,
                                        removed_before,
                                        crate::uv::exact_zero::MassState::BeforeIdentification,
                                        Some(element_admission),
                                    );
                            }
                            direct_element_checks.push(element_checks);
                        }
                        element_seconds += element_clock.elapsed().as_secs_f64();
                        element_values += 1;
                        if ghost_number == 0 && support != internal {
                            before_blocks.insert(support.clone(), before);
                        }
                        if ghost_number == 0 && support == internal && !lorentz.is_direct() {
                            root_raw = Some(raw);
                        }
                        (
                            Some(classified.renormalization_scheme),
                            Some(value),
                            Some(value_before_mass_identification),
                            Some(symbolic),
                        )
                    }
                    SpinneyClass::Unsubtracted => {
                        (Some(ApproximationType::Unsubtracted), None, None, None)
                    }
                    SpinneyClass::Convergent => (None, None, None, None),
                };
            if with_numerators && ghost_number == 1 && support != internal {
                let numerator = graph.numerator(&filter, &empty).get_single_atom()?;
                numerators_at_tag_zero
                    .push((support.clone(), lorentz.numerator_at_tag_zero(numerator)?));
            }
            // Four-dimensional external space: `P_ext` on the element's keys as on the graph's (its own open slots on
            // internal half-edges and the momenta of internal edges are never touched)
            let (value, value_before_mass_identification, value_symbolic_colour) =
                match external_projector.as_ref() {
                    Some(projector) => {
                        let project = |keys: Option<LaurentKeys>| -> Result<Option<LaurentKeys>> {
                            keys.map(|k| projector.project_keys(&k).map(|(k, _)| k)).transpose()
                        };
                        (
                            project(value)?,
                            project(value_before_mass_identification)?,
                            project(value_symbolic_colour)?,
                        )
                    }
                    None => (value, value_before_mass_identification, value_symbolic_colour),
                };
            elements.push(ElementRecord {
                support,
                loops,
                dod,
                ghost_number,
                ct_identifier,
                prescription,
                value,
                value_before_mass_identification,
                value_symbolic_colour,
            });
        }
        elements.sort_by(|a, b| (a.loops, &a.support).cmp(&(b.loops, &b.support)));
        let checks_started = Instant::now();
        // C12 reads the evanescent tag, which the direct method does not produce: not run there
        // (the record writes the witness as not computed)
        if !lorentz.is_direct() {
            c12 = c12_witness(
                &lorentz,
                &keys,
                &internal,
                &elements,
                &before_blocks,
                || match root_raw.as_ref() {
                    Some(raw) => eliminated(
                        raw,
                        "whole graph value for C12 (i) (external momenta eliminated)",
                    ),
                    None => Err(eyre::eyre!(
                        "C12 (i): no whole graph value before the mass identification"
                    )),
                },
                graph_ordinary,
                &mut canonical_fallbacks,
            );
        }
        let c12_seconds = checks_started.elapsed().as_secs_f64();
        checks_seconds += c12_seconds;
        // the cost of the witness C12 (trace stage `c12`)
        crate::uv::approx::prefactor::trace_line(
            "c12",
            c12_seconds,
            (0, 0),
            (0, 0),
            None,
            serde_json::json!({
                "ordinary_children_examined": c12.ordinary_children_examined,
                "failures": c12.failures.len(),
            }),
            -1,
        );
        numerators_at_tag_zero[usize::from(with_numerators)..]
            .sort_by(|a, b| (a.0.len(), &a.0).cmp(&(b.0.len(), &b.0)));
    }
    crate::uv::approx::prefactor::trace_line(
        "element_keys",
        element_seconds,
        (0, 0),
        (0, 0),
        None,
        serde_json::json!({"element_values": element_values}),
        -1,
    );
    // Every check of the records reads canonical keys (C1 here, C12 above).
    let integral_requests = census_guard.and_then(|guard| guard.finish());
    let mut direct = direct_readout(graph, model, &lorentz, &forests);
    // a zero certified by the definition of a convergent root is checked against the keys the
    // forest assembled
    if let Some(readout) = direct
        && readout.constant == ConstantCertificate::ZeroConvergentRoot
        && !keys.is_empty()
    {
        return Err(eyre::eyre!(
            "graph {}: certified zero_convergent_root, but the forest assembled the keys {:?}",
            graph.name,
            keys.keys().collect::<Vec<_>>()
        ));
    }
    if let Some(readout) = direct.as_mut()
        && readout.option == DirectOption::C
    {
        readout.option_c = Some(
            OptionCReadout::from_census(integral_requests.as_ref())
                .map_err(|error| eyre::eyre!("graph {}: {error}", graph.name))?,
        );
    }
    let checks_started = Instant::now();
    // a graph whose typed loop count differs from its loop momentum basis stops the run here
    let (checks, master_constants_found, exact_zero) = c1_on_forest_keys(
        graph,
        model,
        &lorentz,
        &mut keys,
        DisplayKeys(&mut keys_symbolic_colour),
        &mut canonical_fallbacks,
    )
    .map_err(|error| eyre::eyre!("graph {}: {error}", graph.name))?;
    checks_seconds += checks_started.elapsed().as_secs_f64();
    let stats = ForestStats {
        forest_nodes: part.stats.forest_node_count,
        elements: elements.len(),
        wall_seconds: started.elapsed().as_secs_f64(),
        checks_seconds,
        canonical_fallbacks,
    };
    index_guards.finish()?;
    Ok(ForestEvaluation {
        keys,
        keys_symbolic_colour,
        elements,
        keys_before_mass_identification,
        numerators_at_tag_zero,
        checks,
        master_constants_found,
        c12,
        stats,
        raw_keys: (request.records == RecordLevel::ElementsAndNumerators).then_some(raw_keys),
        key_form: lorentz.key_form(),
        exact_zero,
        uncovered,
        momentum_eliminated: crate::uv::multiplet_guard::eliminated_external_momentum(graph),
        direct,
        direct_element_checks,
        integral_requests,
        open_contractions: open_contractions.finish(),
    })
}

/// The display keys of a forest (`keys_symbolic_colour`, before the numeric step of the colour group) as an argument
/// of [`c1_on_forest_keys`]: a newtype, so that a swap with the canonical keys does not compile (P's LIMIT, closed).
pub(crate) struct DisplayKeys<'a>(pub(crate) &'a mut LaurentKeys);

/// The check flags on the read keys of a forest of `graph` (the step of [`evaluate_forest_with_depth`] after the keys
/// are in canonical form): the flags and the master constants found on the canonical keys
/// ([`checks_on_canonical_keys`]) under the graph's admission context (its VALIDATED loop count,
/// [`ValidatedLoops::of_graph`], and its ghost number, `admission::ghost_of`, both from the graph itself, never from
/// a key or a text), and under BMHV, when a flag is raised, the exact reduction's removal of zero groups
/// ([`crate::uv::exact_zero::remove_zero_remainders`], under the same context) with the display keys losing the same
/// groups, then the flags again. `keys` and the display keys are replaced only when a group is removed.
///
/// # Errors
///
/// [`crate::uv::admission::LoopCountsDiffer`]: the run stops.
pub(crate) fn c1_on_forest_keys(
    graph: &Graph,
    model: &Model,
    lorentz: &LorentzCtx,
    keys: &mut LaurentKeys,
    display: DisplayKeys<'_>,
    canonical_fallbacks: &mut usize,
) -> std::result::Result<
    (
        ForestChecks,
        crate::uv::admission::MasterConstantsFound,
        crate::uv::exact_zero::ExactZeroReport,
    ),
    crate::uv::admission::LoopCountsDiffer,
> {
    let root = graph.full_filter();
    let admission = Some(AdmissionContext::new(
        lorentz,
        ValidatedLoops::of_graph(graph)?,
        crate::uv::admission::ghost_of(graph, &root, model, lorentz),
    ));
    let (mut checks, mut master_constants_found) =
        checks_on_canonical_keys(lorentz, keys, admission, canonical_fallbacks);
    // C1 on values: groups of flagged terms (open spinor lines whose forms the
    // canonical form does not identify) decided by the exact reduction.
    let mut exact_zero = crate::uv::exact_zero::ExactZeroReport::default();
    if !checks.is_clean() && lorentz.is_bmhv() {
        let (cleaned, report) = crate::uv::exact_zero::remove_zero_remainders(lorentz, keys, admission);
        if !report.removed.is_empty() {
            *keys = cleaned;
            // the display keys (before the numeric colour step) lose the same groups
            *display.0 =
                crate::uv::exact_zero::without_removed_groups(display.0, &report.removed_groups, admission);
            (checks, master_constants_found) =
                checks_on_canonical_keys(lorentz, keys, admission, canonical_fallbacks);
        }
        exact_zero = report;
    }
    Ok((checks, master_constants_found, exact_zero))
}

/// The direct method's readout of `graph` (`None` under every other setting): a
/// ghost-zero graph has a pole-only readout. A ghost-one graph's constant is
/// `complete` only when the EVALUATED forest holds the coloured element of
/// every internal edge and its achieved window reaches `epsilon^0`
/// ([`HedgePosetForests::direct_root_window`]: option A's product cut, one
/// order more than B\*'s; option C's planned readouts, the projected constant
/// at one order past the cut: never from a classification of a forest that was
/// not computed). Without that element a top of negative degree has zero keys
/// by definition (a divergent proper spinney was refused at the entry), any
/// other top none (`incomplete`).
fn direct_readout(
    graph: &Graph,
    model: &Model,
    lorentz: &LorentzCtx,
    forests: &HedgePosetForests,
) -> Option<DirectReadout> {
    let option = lorentz.direct_option()?;
    let root = graph.full_filter();
    // THE ghost predicate of the element records and of C1's context
    if crate::uv::admission::ghost_of(graph, &root, model, lorentz) == crate::uv::admission::Ghost::Zero {
        return Some(DirectReadout {
            option,
            constant: ConstantCertificate::NotRequested,
            option_c: None,
        });
    }
    let constant = match forests.direct_root_window(graph) {
        Some(window) if window >= 0 => ConstantCertificate::Complete,
        Some(_) => ConstantCertificate::Incomplete,
        None => {
            let lorentz_dod = graph
                .compute_dod_with(&root, &|numerator| lorentz.numerator_dimensions(numerator));
            if lorentz_dod < 0 {
                ConstantCertificate::ZeroConvergentRoot
            } else {
                ConstantCertificate::Incomplete
            }
        }
    };
    Some(DirectReadout {
        option,
        constant,
        option_c: None,
    })
}

/// The direct method reads only a full root: a graph whose top is not a forest
/// element (a negative degree, or not one-particle irreducible) but whose
/// forest holds a divergent proper spinney is refused
/// ([`LorentzError::ConvergentRootWithDivergentChild`]). The spinneys are the
/// wood's (`classified_spinneys`: those the forest subtracts).
fn refuse_unread_proper_terminal(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<()> {
    let root = graph.full_filter();
    let paired_edges = |filter: &SuBitGraph| {
        let mut edges = graph
            .underlying
            .iter_edges_of(filter)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<Vec<_>>();
        edges.sort_unstable();
        edges
    };
    let internal = paired_edges(&root);
    let mut proper = None;
    for spinney in graph.classified_spinneys(&root, model, settings, &graph.loop_momentum_basis)? {
        if spinney.filter().is_empty() {
            continue;
        }
        if paired_edges(spinney.filter()) == internal {
            return Ok(());
        }
        proper.get_or_insert_with(|| spinney.filter().string_label());
    }
    match proper {
        Some(child) => Err(LorentzError::ConvergentRootWithDivergentChild {
            graph: graph.name.clone(),
            child,
        }
        .into()),
        None => Ok(()),
    }
}

/// `value` with the expansion mass identified with the vacuum mass, as the
/// root of the forest does for the graph's keys.
fn identify_masses(value: &Atom) -> Atom {
    if !value.contains_symbol(GS.m_uv_expansion) {
        return value.clone();
    }
    value
        .replace(GS.m_uv_expansion)
        .with(Atom::var(GS.m_uv_vacuum))
}

/// The graph's keys before the mass identification, from the whole graph's
/// element value `raw`: the root's projector, prefactor and overall factor
/// and the external-momentum replacements of the forest's assembly applied,
/// returned only when, with the masses identified, they reproduce `keys`
/// (the assembly also simplifies colour, which this does not).
fn root_keys_before_mass_identification(
    graph: &Graph,
    settings: &UVgenerationSettings,
    lorentz: &LorentzCtx,
    raw: &Atom,
    keys: &LaurentKeys,
    guard: Option<&KeyValueGuard>,
) -> Result<Option<LaurentKeys>> {
    let (tag, dimensions) = (lorentz.evanescent_tag(), lorentz.scalar_dimensions());
    let dimensions = dimensions.as_slice();
    let replacements = graph.integrand_replacement(
        &graph.full_filter(),
        &graph.loop_momentum_basis,
        &[Atom::var(W_.x___)],
    );
    let factor = &graph.global_prefactor.projector
        * &graph.global_prefactor.num
        * settings
            .lorentz_scheme
            .root_overall_factor(&graph.overall_factor)
            .as_ref();
    let assembled = crate::uv::index_guards::expand(
        "keys",
        (raw * factor).replace_multiple(&replacements).as_view(),
    )?;
    let before = lorentz.canonical_keys(&guarded_keys(
        &assembled,
        tag,
        dimensions,
        guard,
        "graph keys before the mass identification",
    )?)?;
    // Four-dimensional external space: `P_ext` as on the graph keys, which these are compared with
    let (before, _) = external_space_on_keys(lorentz.external_projector(graph).as_ref(), before)?;
    if let Some(guard) = guard {
        guard.check_heads(&before, "graph keys before the mass identification")?;
    }
    let has_exp_mass = before
        .values()
        .any(|value| value.contains_symbol(GS.m_uv_expansion));
    let identified = if !has_exp_mass {
        let mut kept = before.clone();
        kept.retain(|_, value| !value.is_zero());
        kept
    } else {
        lorentz.canonical_keys(
            &before
                .iter()
                .map(|(key, value)| (*key, identify_masses(value).expand()))
                .filter(|(_, value)| !value.is_zero())
                .collect::<LaurentKeys>(),
        )?
    };
    let agrees = identified.len() == keys.len()
        && identified.iter().all(|(key, value)| {
            keys.get(key)
                .is_some_and(|expected| (value - expected).expand().is_zero())
        });
    Ok(agrees.then_some(before))
}

/// The keys `(r, k)` of `value`: the coefficient of `epsilon^-k` (every pole
/// and the finite part, `k = 0`) split by the powers `r` of `tag`. `value` is
/// a counterterm after its pole part was taken: a scalar dimension symbol of
/// `dimensions` left in it is refused (`DimensionAtTruncation`), never
/// rewritten (`d K X` is not `K (d X)`).
fn laurent_keys(value: &Atom, tag: Option<Symbol>, dimensions: &[Symbol]) -> Result<LaurentKeys> {
    if let Some(detail) = scalar_dimension_in(value, dimensions) {
        return Err(eyre::Report::new(DimensionAtTruncation {
            site: "forest_keys",
            detail,
        }));
    }
    let expanded = crate::uv::index_guards::expand("keys", value.as_view())?;
    if expanded.is_zero() {
        return Ok(LaurentKeys::new());
    }
    // Fast linear-pass Laurent extraction when `epsilon` appears only as bare
    // powers `eps` or `eps^n` (exact match with `series_guarded(..., 0, ...)`
    // without invoking Symbolica's general Puiseux series engine).
    let eps = GS.dim_epsilon;
    let mut by_k: BTreeMap<u32, Vec<Atom>> = BTreeMap::new();
    let mut fast_ok = true;
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        v => vec![v],
    };
    'terms: for term in terms {
        if !term.contains_symbol(eps) {
            by_k.entry(0).or_default().push(term.to_owned());
            continue;
        }
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(prod) => prod.iter().collect(),
            v => vec![v],
        };
        let mut eps_pow = 0i64;
        let mut rest: Vec<AtomView<'_>> = Vec::with_capacity(factors.len());
        for factor in factors {
            match factor {
                AtomView::Var(v) if v.get_symbol() == eps => {
                    let Some(next) = eps_pow.checked_add(1) else {
                        fast_ok = false;
                        break 'terms;
                    };
                    eps_pow = next;
                }
                AtomView::Pow(p)
                    if matches!(p.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == eps) =>
                {
                    if let Ok(e) = i64::try_from(p.get_base_exp().1)
                        && let Some(next) = eps_pow.checked_add(e)
                    {
                        eps_pow = next;
                    } else {
                        fast_ok = false;
                        break 'terms;
                    }
                }
                _ if factor.contains_symbol(eps) => {
                    fast_ok = false;
                    break 'terms;
                }
                _ => rest.push(factor),
            }
        }
        if eps_pow <= 0 {
            // the fast path's own pole refusal, typed as `pole_order`'s
            let Some(k) = eps_pow.checked_neg().and_then(|n| u32::try_from(n).ok()) else {
                return Err(feynkit_renorm::exact_int::ExactIntError::new(
                    "uv::evaluation::laurent_keys",
                    "a pole order beyond u32 (fast path)",
                    eps_pow,
                )
                .into());
            };
            let coeff = if rest.is_empty() {
                Atom::num(1)
            } else if rest.len() == 1 {
                rest[0].to_owned()
            } else {
                Atom::mul_many(rest)
            };
            by_k.entry(k).or_default().push(coeff);
        }
    }
    let mut keys = LaurentKeys::new();
    if fast_ok {
        for (k, cs) in by_k {
            let coefficient = Atom::add_many(cs);
            if coefficient.is_zero() {
                continue;
            }
            for (r, part) in tag_powers(&coefficient, tag)? {
                if !part.is_zero() {
                    let entry = keys.entry((r, k)).or_insert(Atom::Zero);
                    *entry = (&*entry + part).expand();
                }
            }
        }
        keys.retain(|_, value| !value.is_zero());
        return Ok(keys);
    }
    let series = series_guarded(&expanded, 0, dimensions)?;
    for (power, coefficient) in series.terms() {
        if coefficient.is_zero() {
            continue;
        }
        let Some(k) = pole_order(&power)? else {
            continue;
        };
        for (r, part) in tag_powers(&coefficient.expand(), tag)? {
            if !part.is_zero() {
                let entry = keys.entry((r, k)).or_insert(Atom::Zero);
                *entry = (&*entry + part).expand();
            }
        }
    }
    keys.retain(|_, value| !value.is_zero());
    Ok(keys)
}

/// The guard on key values (BMHV): a key value holds no regulator symbol, no
/// symbol named like the evanescent tag (the tag itself belongs to the index
/// `r`; a symbol of another namespace with the tag's name would pass the
/// split unseen) and no coupling symbol of the model (under BMHV every
/// coupling is written in the model's input parameters before the forest; a
/// coupling left would carry its own regulator or tag past the split).
/// Scalar dimensions are refused by [`laurent_keys`] itself. The conventional
/// scheme has no guard (its keys hold couplings as symbols).
pub(crate) struct KeyValueGuard {
    regulators: Vec<Symbol>,
    tag_name: Option<String>,
    couplings: std::collections::HashSet<Symbol>,
    /// The function heads a key value in the canonical form may hold ([`HeadVocabulary`]).
    heads: HeadVocabulary,
}

impl KeyValueGuard {
    /// The guard of the BMHV scheme for `model`; `None` for the
    /// conventional scheme.
    pub(crate) fn of(lorentz: &LorentzCtx, model: &Model) -> Option<Self> {
        if !lorentz.is_bmhv() {
            return None;
        }
        Some(Self {
            regulators: lorentz.regulator_symbols(),
            // the model's tag name in both BMHV methods: a direct key holding a symbol named like
            // it is refused
            tag_name: lorentz
                .guard_tag()
                .map(|tag| tag.get_stripped_name().to_owned()),
            couplings: model
                .couplings()
                .iter()
                .map(|coupling| symbolica::symbol!(format!("UFO::{}", coupling.name)))
                .collect(),
            heads: HeadVocabulary::of(
                model,
                crate::uv::blocks::ColourGroup::of_model(model)
                    .ok()
                    .flatten()
                    .is_some(),
            ),
        })
    }

    /// `Ok` unless a key of `keys` (in the scheme's canonical form) holds a
    /// function head outside the vocabulary of key values, or a label that is
    /// not `UFO::lab(<integer>, <integer>)` (`LorentzError::KeyValueHead`,
    /// naming the site, the key and the head).
    pub(crate) fn check_heads(&self, keys: &LaurentKeys, site: &'static str) -> Result<()> {
        for (&(r, k), value) in keys {
            if let Some(refused) = self.heads.refused_head(value) {
                return Err(eyre::Report::new(LorentzError::KeyValueHead {
                    site,
                    r,
                    k,
                    head: refused.head,
                    why: refused.why,
                }));
            }
        }
        Ok(())
    }

    /// `Ok` unless a key of `keys` holds a refused symbol
    /// (`LorentzError::KeyValueSymbol`, naming the site, the key and the
    /// symbol).
    pub(crate) fn check(&self, keys: &LaurentKeys, site: &'static str) -> Result<()> {
        for (&(r, k), value) in keys {
            let refused = |what: &'static str, symbol: Symbol| {
                eyre::Report::new(LorentzError::KeyValueSymbol {
                    site,
                    r,
                    k,
                    what,
                    symbol: symbol.get_name().to_owned(),
                })
            };
            // one walk over the value: its symbols (functions excluded)
            let mut symbols: Vec<Symbol> = value.get_all_symbols(false).into_iter().collect();
            symbols.sort_by(|a, b| a.get_name().cmp(b.get_name()));
            for symbol in symbols {
                if self.regulators.contains(&symbol) {
                    return Err(refused("the regulator", symbol));
                }
                if self.couplings.contains(&symbol) {
                    return Err(refused("a coupling of the model", symbol));
                }
                if self
                    .tag_name
                    .as_deref()
                    .is_some_and(|name| symbol.get_stripped_name() == name)
                {
                    return Err(refused("a symbol named like the evanescent tag", symbol));
                }
            }
        }
        Ok(())
    }
}

/// [`laurent_keys`] followed by the [`KeyValueGuard`] (when given) at `site`.
fn guarded_keys(
    value: &Atom,
    tag: Option<Symbol>,
    dimensions: &[Symbol],
    guard: Option<&KeyValueGuard>,
    site: &'static str,
) -> Result<LaurentKeys> {
    let keys = laurent_keys(value, tag, dimensions)?;
    if let Some(guard) = guard {
        guard.check(&keys, site)?;
    }
    Ok(keys)
}

/// `Some(k)` of a non-positive integer power `-k` of `epsilon` (`k` in `u32`); `None` for a positive integer power,
/// an `O(epsilon)` term beyond the finite part, which the keys do not hold. Any other power is REFUSED by name:
/// if a power that is not an integer, or a pole beyond `u32`, were dropped from the keys, no check would catch the
/// dropped pole.
///
/// A POSITIVE power that is not an integer is refused too, where it was skipped before. This is INTENDED: a fractional
/// power of `epsilon` is never read, whatever its sign. At depth 0 Symbolica's series returns no positive order, so no
/// honest run reaches this refusal.
fn pole_order(
    power: &Rational,
) -> std::result::Result<Option<u32>, feynkit_renorm::exact_int::ExactIntError> {
    const SITE: &str = "uv::evaluation::pole_order";
    if !power.is_integer() {
        return Err(feynkit_renorm::exact_int::ExactIntError::new(
            SITE,
            "a power of epsilon that is not an integer",
            power,
        ));
    }
    if !power.is_negative() && !power.is_zero() {
        return Ok(None);
    }
    let Some(n) = power.numerator().to_i64() else {
        return Err(feynkit_renorm::exact_int::ExactIntError::new(
            SITE,
            "a pole order beyond 64 bits",
            power,
        ));
    };
    Ok(Some(feynkit_renorm::exact_int::narrow(
        SITE,
        "a pole order",
        -i128::from(n),
    )?))
}

/// `value` as a polynomial in `tag`: `(r, coefficient of tag^r)`.
fn tag_powers(value: &Atom, tag: Option<Symbol>) -> Result<Vec<(u32, Atom)>> {
    let Some(tag) = tag else {
        return Ok(vec![(0, value.clone())]);
    };
    let not_polynomial = || LorentzError::NotPolynomialInTag {
        term: value.to_canonical_string(),
    };
    let terms = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ => vec![value.clone()],
    };
    let mut powers: BTreeMap<u32, Atom> = BTreeMap::new();
    for term in terms {
        let factors = match term.as_view() {
            AtomView::Mul(product) => product.iter().map(|factor| factor.to_owned()).collect(),
            _ => vec![term.clone()],
        };
        let mut r = 0u32;
        let mut rest = Atom::num(1);
        for factor in factors {
            match factor.as_view() {
                AtomView::Var(variable) if variable.get_symbol() == tag => r += 1,
                AtomView::Pow(power) if matches!(power.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == tag) =>
                {
                    let exponent =
                        i64::try_from(power.get_base_exp().1).map_err(|_| not_polynomial())?;
                    r += u32::try_from(exponent).map_err(|_| not_polynomial())?;
                }
                _ if factor.contains_symbol(tag) => return Err(not_polynomial().into()),
                _ => rest *= factor,
            }
        }
        let entry = powers.entry(r).or_insert(Atom::Zero);
        *entry = &*entry + rest;
    }
    Ok(powers.into_iter().collect())
}

#[cfg(test)]
mod tests {
    use symbolica::{
        atom::{Atom, AtomCore},
        symbol,
    };

    use super::{laurent_keys, refuse_couplings_with_forest_symbols};
    use crate::{
        graph::{Graph, parse::IntoFinalizedRuntimeGraph},
        initialisation::test_initialise,
        model::Model,
        utils::GS,
        uv::{approx::integrated::DimensionAtTruncation, lorentz::LorentzError},
    };

    fn tag() -> symbolica::atom::Symbol {
        symbol!("uv_evaluation_test::eta")
    }

    fn hat() -> symbolica::atom::Symbol {
        symbol!("uv_evaluation_test::dh")
    }

    fn epsilon() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    /// The keys of a counterterm with the square of an open sum.
    #[test]
    fn one_name_for_two_sums_in_the_keys_is_refused() -> eyre::Result<()> {
        use crate::uv::{
            open_contractions_tests::direct,
            open_places_tests::{Case, algebra, bar, check, square},
        };
        test_initialise()?;
        let lorentz = direct()?;
        let read = algebra(&lorentz);
        check(&[Case::new(
            "the keys of a counterterm",
            "keys",
            &read,
            |one| {
                let keys = laurent_keys(&(square(one, bar) / epsilon()), None, &[])?;
                Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
            },
        )])
    }

    /// The keys split a polynomial in the tag by its powers and the poles.
    #[test]
    fn keys_split_powers_of_the_tag_and_of_the_regulator() {
        test_initialise().unwrap();
        let eta = Atom::var(tag());
        let x = Atom::var(symbol!("uv_evaluation_test::x"));
        let value =
            (&eta * &x / epsilon().pow(2) + eta.pow(2) / &epsilon() + Atom::num(3)).expand();
        let keys = laurent_keys(&value, Some(tag()), &[GS.dim, hat()]).unwrap();
        assert_eq!(
            keys.keys().copied().collect::<Vec<_>>(),
            [(0, 0), (1, 2), (2, 1)]
        );
        assert_eq!(keys[&(1, 2)], x);
        assert_eq!(keys[&(2, 1)], Atom::num(1));
    }

    /// A negative or non-integer power of the tag is not a key.
    #[test]
    fn keys_refuse_a_coefficient_that_is_not_polynomial_in_the_tag() {
        test_initialise().unwrap();
        let eta = Atom::var(tag());
        for value in [
            Atom::one() / (&eta * epsilon()),
            eta.pow(Atom::num((1, 2))) / epsilon(),
        ] {
            let error = laurent_keys(&value, Some(tag()), &[GS.dim, hat()]).unwrap_err();
            assert!(
                matches!(
                    error.downcast_ref::<LorentzError>(),
                    Some(LorentzError::NotPolynomialInTag { .. })
                ),
                "{value}: {error:?}"
            );
        }
    }

    /// A scalar `d` or `dh` left after the pole part is refused, not
    /// rewritten as `4 - 2 eps` (a scalar `d` in a Lorentz slot is not).
    #[test]
    fn keys_refuse_a_scalar_dimension_after_the_pole_part() {
        test_initialise().unwrap();
        for dimension in [GS.dim, hat()] {
            let value = Atom::var(dimension) / epsilon();
            let error = laurent_keys(&value, Some(tag()), &[GS.dim, hat()]).unwrap_err();
            assert!(
                error.downcast_ref::<DimensionAtTruncation>().is_some(),
                "{value}: {error:?}"
            );
        }
    }

    /// A key value holds no regulator, no symbol named like the evanescent tag
    /// and no coupling of the model; each refused by name (`KeyValueSymbol`)
    /// with its site and key; a clean value passes.
    #[test]
    fn key_values_hold_no_regulator_tag_or_coupling() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("uv_evaluation_test::x"));
        let coupling = symbol!("UFO::GC_TEST");
        let guard = super::KeyValueGuard {
            regulators: vec![GS.dim_epsilon, symbol!("UFO::eps")],
            tag_name: Some(tag().get_stripped_name().to_owned()),
            couplings: [coupling].into_iter().collect(),
            heads: crate::uv::multiplet_guard::HeadVocabulary::empty(),
        };
        let keys = |value: Atom| super::LaurentKeys::from([((1, 2), value)]);
        guard
            .check(&keys(x.clone() * Atom::var(symbol!("UFO::gX"))), "test")
            .expect("a value in input parameters passes");
        for (value, what, name) in [
            (
                &x * Atom::var(coupling),
                "a coupling of the model",
                "UFO::GC_TEST",
            ),
            (&x * epsilon(), "the regulator", GS.dim_epsilon.get_name()),
            (
                &x * Atom::var(symbol!("UFO::eps")),
                "the regulator",
                "UFO::eps",
            ),
            (
                &x * Atom::var(symbol!("other_namespace::eta")),
                "a symbol named like the evanescent tag",
                "other_namespace::eta",
            ),
        ] {
            let error = guard.check(&keys(value.clone()), "test").unwrap_err();
            assert!(
                matches!(
                    error.downcast_ref::<LorentzError>(),
                    Some(LorentzError::KeyValueSymbol { site: "test", r: 1, k: 2, what: w, symbol })
                        if *w == what && symbol == name
                ),
                "{value}: {error:?}"
            );
        }
    }

    /// The coupling guard of the direct method is tested ON ITS GRAPH ADMISSION
    /// ([`crate::uv::UvLorentzScheme::admit_graph`], which the forest
    /// evaluation calls first), with the graph's ORIGINAL couplings (graph (c')
    /// as loaded: its vertex numerators hold `UFO::GC_HATDELTA1`, not yet
    /// written in the input parameters): a clean control (`GC_HATDELTA1 = gX
    /// (1 + gX)`) is admitted, and `GC_HATDELTA1 = gX (1 + eta)` (the tag,
    /// found once the coupling is expanded) is refused by name
    /// (`CouplingWithForestSymbol`); without the scan in `admit_graph` the
    /// refused case is admitted (the evaluation's second scan, after the
    /// admission, is not run here).
    #[test]
    fn the_direct_graph_admission_refuses_a_coupling_with_the_tag() {
        use crate::uv::{
            ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings, UVgenerationSettings,
            UvLorentzScheme,
            lorentz::{BmhvDirectSettings, DirectOption},
        };
        test_initialise().unwrap();
        let dot = include_str!("../../tests/resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");
        let mut settings = UVgenerationSettings {
            lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
                direct_option: DirectOption::A,
                bmhv: BmhvSchemeSettings::default(),
                publication_manifest_sha256: None,
            }),
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                ..Default::default()
            },
            ..Default::default()
        };
        settings.vakint.evaluation_methods = vec!["rustred".into()];
        for (expression, refused) in [("gX*(1+gX)", false), ("gX*(1+eta)", true)] {
            let mut value: serde_json::Value = serde_json::from_str(include_str!(
                "../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
            ))
            .unwrap();
            let coupling = value["couplings"]
                .as_array_mut()
                .unwrap()
                .iter_mut()
                .find(|coupling| coupling["name"] == "GC_HATDELTA1")
                .unwrap();
            coupling["expression"] = expression.into();
            let model = Model::from_json(&value.to_string()).unwrap();
            let mut graphs: Vec<Graph> = dot.into_finalized_runtime_graph(&model).unwrap();
            assert_eq!(graphs.len(), 1);
            let mut graph = graphs.remove(0);
            // the vertex rule named by each vertex's `int_id` (as `uv_bmhv_direct.rs` restores it)
            let mut rules = std::collections::HashMap::new();
            for line in dot.lines().map(str::trim) {
                let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
                    continue;
                };
                if !line[..open].contains("->") {
                    let rest = &line[start + 8..];
                    rules.insert(line[..open].trim().to_owned(), rest[..rest.find('"').unwrap()].to_owned());
                }
            }
            for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
                if let Some(rule) = rules.get(&vertex.name.value) {
                    vertex.vertex_rule = Some(model.vertex_rule_id(rule).unwrap());
                }
            }
            assert!(
                graph
                    .underlying
                    .iter_nodes()
                    .any(|(_, _, vertex)| vertex.num.value.to_string().contains("GC_HATDELTA1")),
                "the graph's original couplings"
            );
            let outcome = settings.lorentz_scheme.admit_graph(&graph, &model, &settings);
            if refused {
                assert!(
                    matches!(
                        &outcome,
                        Err(LorentzError::CouplingWithForestSymbol { coupling, symbol, .. })
                            if coupling == "GC_HATDELTA1" && symbol == "eta"
                    ),
                    "{expression}: the graph admission refuses the expanded tag by name: {outcome:?}"
                );
            } else {
                outcome.unwrap_or_else(|refusal| panic!("{expression}: the clean control is refused: {refusal}"));
            }
        }
    }

    /// The coupling guard's scan of the graph's projector and overall factor
    /// (`weights`, the direct method's admission). Through the admission a
    /// coupling never reaches it in a weight (both BMHV methods' weight check
    /// refuses every symbol but the regulator, pi and e first:
    /// `uv_bmhv_direct.rs`, `direct_coupling_guard_and_the_public_entry`), so
    /// the scan is tested on the graph directly: graph (c') of the toy with
    /// `GC_CTFIN = gX (1 + eta)` in the projector or the overall factor is
    /// refused by name with `weights`, and the weights are not read without
    /// (the tagged method's scan).
    #[test]
    fn the_coupling_guard_scans_the_weights_of_a_direct_graph() {
        test_initialise().unwrap();
        let mut value: serde_json::Value = serde_json::from_str(include_str!(
            "../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
        ))
        .unwrap();
        let coupling = value["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|coupling| coupling["name"] == "GC_CTFIN")
            .unwrap();
        coupling["expression"] = "gX*(1+eta)".into();
        let model = Model::from_json(&value.to_string()).unwrap();
        let tag = model
            .regularization()
            .and_then(|regularization| regularization.evanescent_tag)
            .expect("the toy model's tag");
        let dot = include_str!("../../tests/resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");
        for (what, rewritten) in [
            (
                "the projector",
                dot.replace("  projector = \"1\";", "  projector = \"UFO::GC_CTFIN\";"),
            ),
            (
                "the overall factor",
                dot.replace(
                    "  overall_factor = \"1\";",
                    "  overall_factor = \"UFO::GC_CTFIN\";",
                ),
            ),
        ] {
            assert_ne!(rewritten, dot, "{what}: the fixture was rewritten");
            let graph: Graph = rewritten.as_str().into_finalized_runtime_graph(&model).unwrap();
            let refused = refuse_couplings_with_forest_symbols(&graph, &model, &[tag], true)
                .expect_err("the direct scan reads the weights");
            assert!(
                matches!(
                    refused.downcast_ref::<LorentzError>(),
                    Some(LorentzError::CouplingWithForestSymbol { coupling, symbol, .. })
                        if coupling == "GC_CTFIN" && symbol == "eta"
                ),
                "{what}: the scan names GC_CTFIN and 'eta': {refused:?}"
            );
            refuse_couplings_with_forest_symbols(&graph, &model, &[tag], false)
                .expect("without `weights` (the tagged method's scan) the weights are not read");
        }
    }

    /// `laurent_keys` distinguishes positive integer powers (dropped) from
    /// non-integer powers (`eps^(-1/2)`) and pole orders exceeding `u32`
    /// (`eps^-(2^40)`, `eps^(i64::MIN)`), refusing the invalid cases cleanly
    /// without overflow.
    #[test]
    fn laurent_keys_refuses_non_integer_and_out_of_u32_pole_orders() {
        test_initialise().unwrap();
        let eps = Atom::var(GS.dim_epsilon);
        let half = Atom::num(-1) / Atom::num(2);
        let frac = eps.pow(&half);
        assert!(
            laurent_keys(&frac, None, &[]).is_err(),
            "eps^(-1/2) must be refused"
        );
        let huge_pole = eps.pow(Atom::num(-(1i64 << 40)));
        assert!(
            laurent_keys(&huge_pole, None, &[]).is_err(),
            "eps^-(2^40) must be refused"
        );
        let min_pole = eps.pow(Atom::num(i64::MIN));
        assert!(
            laurent_keys(&min_pole, None, &[]).is_err(),
            "eps^(i64::MIN) must be refused without negation overflow"
        );
        let valid = Atom::num(3) * eps.pow(Atom::num(-2)) + Atom::num(5) * eps.pow(Atom::num(4));
        let keys = laurent_keys(&valid, None, &[]).expect("valid poles + positive powers succeed");
        assert_eq!(keys.get(&(0, 2)), Some(&Atom::num(3)));
        assert_eq!(keys.len(), 1);
    }

    /// the reference of `laurent_keys_fast_path_equals_the_series_reference`,
    /// the SERIES path of [`laurent_keys`] written out on the same input, never
    /// through `laurent_keys` and with no copy of its fast loop: Symbolica's
    /// series of `value.expand()` in `epsilon` at depth 0 (`series_guarded`),
    /// each term read by the series path's own rule (a power of `epsilon` that
    /// is not an integer is refused; a positive power, an `O(epsilon)` term, is
    /// not a key; `k = -power`; a zero coefficient is dropped), split by the
    /// powers of the tag as that path splits them (`tag_powers`).
    fn series_reference(
        value: &Atom,
        tag_symbol: Option<symbolica::atom::Symbol>,
        dimensions: &[symbolica::atom::Symbol],
    ) -> super::LaurentKeys {
        let expanded = value.expand();
        let series = super::series_guarded(&expanded, 0, dimensions)
            .unwrap_or_else(|refusal| panic!("{value}: the reference series: {refusal}"));
        let mut keys = super::LaurentKeys::new();
        for (power, coefficient) in series.terms() {
            assert!(
                power.is_integer(),
                "{value}: a power that is not an integer: {power}"
            );
            if coefficient.is_zero() || !(power.is_negative() || power.is_zero()) {
                continue;
            }
            let k = power
                .numerator()
                .to_i64()
                .and_then(i64::checked_neg)
                .and_then(|order| u32::try_from(order).ok())
                .unwrap_or_else(|| panic!("{value}: a pole order beyond u32: {power}"));
            let parts = super::tag_powers(&coefficient.expand(), tag_symbol)
                .unwrap_or_else(|refusal| panic!("{value}: the tag split: {refusal}"));
            for (r, part) in parts {
                if !part.is_zero() {
                    let entry = keys.entry((r, k)).or_insert(Atom::Zero);
                    *entry = (&*entry + part).expand();
                }
            }
        }
        keys.retain(|_, kept| !kept.is_zero());
        keys
    }

    /// the operand of the fast loop's OWN refusal in `outcome` (site
    /// `uv::evaluation::laurent_keys`, "(fast path)"); anything else fails.
    fn fast_path_refusal(outcome: eyre::Result<super::LaurentKeys>, case: &str) -> String {
        let report = outcome.expect_err(case);
        let refusal = report
            .downcast_ref::<feynkit_renorm::exact_int::ExactIntError>()
            .unwrap_or_else(|| panic!("{case}: not the typed refusal: {report}"));
        assert_eq!(
            refusal.site, "uv::evaluation::laurent_keys",
            "{case}: {refusal}"
        );
        assert!(refusal.reason.ends_with("(fast path)"), "{case}: {refusal}");
        refusal.operand.clone()
    }

    /// on inputs whose `epsilon` appears only as bare powers, the production
    /// [`laurent_keys`] (its fast loop) gives exactly the keys of
    /// [`series_reference`] on the SAME input: the complete maps `(r, k) ->
    /// coefficient`, the same keys and every value equal (the difference
    /// expands to zero); both equal the keys written by hand. The cases hold
    /// the poles `epsilon^-1` to `epsilon^-3`, finite terms, positive powers
    /// (`epsilon`, `epsilon^2`: no key in either path), poles that cancel
    /// between two terms (absent in both), coefficients with symbols and
    /// rationals, and one case split by the tag.
    ///
    /// The fast path is taken, witnessed with no production change by its OWN
    /// typed refusal (site `uv::evaluation::laurent_keys`, "(fast path)"; the
    /// series path refuses at `pole_order`'s site instead): (a) the same input
    /// plus one term `w epsilon^-(2^32)` is refused there, with that term's
    /// power: the fast loop reached that term and accepted every term Symbolica
    /// orders before it (the loop stops at its first refusal and the order is
    /// Symbolica's: (a) alone says nothing of the terms after it); (b) each
    /// term of the expanded input times `epsilon^-(2^33)`, a single term, so no
    /// order, is refused there: the fast loop accepts the factors of every term
    /// (its `epsilon` factor merged into one power). A term the loop does not
    /// accept sends the input to the series path with a pole of order `2^32`
    /// or more: the test then fails, it never passes.
    #[test]
    fn laurent_keys_fast_path_equals_the_series_reference() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("uv_evaluation_test::x"));
        let y = Atom::var(symbol!("uv_evaluation_test::y"));
        let w = Atom::var(symbol!("uv_evaluation_test::w"));
        let eta = Atom::var(tag());
        let eps = epsilon();
        let p = |n: i64| eps.pow(Atom::num(n));
        let dims = [GS.dim, hat()];
        let keys =
            |entries: Vec<((u32, u32), Atom)>| entries.into_iter().collect::<super::LaurentKeys>();
        let cases = [
            (
                "poles to three, a finite term, positive powers",
                Atom::num((3, 7)) * &x * &y * p(-3) - Atom::num((5, 2)) * y.pow(2) * p(-2)
                    + &x * p(-1)
                    + Atom::num((11, 13))
                    + Atom::num(4) * &x * &eps
                    + Atom::num(2) * &y * p(2),
                None,
                keys(vec![
                    ((0, 0), Atom::num((11, 13))),
                    ((0, 1), x.clone()),
                    ((0, 2), Atom::num(-5) / Atom::num(2) * y.pow(2)),
                    ((0, 3), Atom::num((3, 7)) * &x * &y),
                ]),
            ),
            (
                "poles that cancel between two terms",
                (p(-1) + &x) * (p(-1) - &x) - p(-2) + (&x + &y) * p(-1) - &x * p(-1) + &y * p(-3),
                None,
                keys(vec![
                    ((0, 0), Atom::num(-1) * x.pow(2)),
                    ((0, 1), y.clone()),
                    ((0, 3), y.clone()),
                ]),
            ),
            (
                "split by the tag, a tagged pole that cancels",
                &eta * &x * p(-3) + Atom::num((2, 3)) * eta.pow(2) * &y * p(-2) + &x * p(-2)
                    - &eta * &y * p(-1)
                    + &eta * p(-1) * (&y + Atom::num(1))
                    - &eta * p(-1)
                    + Atom::num(7)
                    + eta.pow(2) * &x * &eps,
                Some(tag()),
                keys(vec![
                    ((0, 0), Atom::num(7)),
                    ((0, 2), x.clone()),
                    ((1, 3), x.clone()),
                    ((2, 2), Atom::num((2, 3)) * &y),
                ]),
            ),
        ];
        let agree = |left: &super::LaurentKeys, right: &super::LaurentKeys| {
            left.keys().eq(right.keys())
                && left
                    .iter()
                    .all(|(key, value)| (value - &right[key]).expand().is_zero())
        };
        for (name, value, case_tag, expected) in cases {
            let fast = laurent_keys(&value, case_tag, &dims)
                .unwrap_or_else(|refusal| panic!("{name}: {refusal}"));
            let reference = series_reference(&value, case_tag, &dims);
            assert!(
                agree(&fast, &reference),
                "{name}: fast {fast:?}, series {reference:?}"
            );
            assert!(
                agree(&reference, &expected),
                "{name}: series {reference:?}, by hand {expected:?}"
            );
            // witness (a): the same input plus one term `w epsilon^-(2^32)`
            let witness = &value + &w * p(-(1i64 << 32));
            assert_eq!(
                fast_path_refusal(laurent_keys(&witness, case_tag, &dims), name),
                (-(1i64 << 32)).to_string(),
                "{name}: the refused term is `w epsilon^-(2^32)`"
            );
            // witness (b): each term of the expanded input alone, times `epsilon^-(2^33)`
            let expanded = value.expand();
            let terms: Vec<Atom> = match expanded.as_view() {
                symbolica::atom::AtomView::Add(sum) => {
                    sum.iter().map(|term| term.to_owned()).collect()
                }
                _ => vec![expanded.clone()],
            };
            assert!(
                terms.len() >= expected.len(),
                "{name}: the terms of the input"
            );
            for term in &terms {
                let single = term * p(-(1i64 << 33));
                fast_path_refusal(laurent_keys(&single, case_tag, &dims), name);
            }
        }
    }
}

#[cfg(test)]
mod exact_int_sites {
    //! Exact integers: `pole_order` refuses a power it cannot read instead of
    //! dropping its term.
    use super::*;

    #[test]
    fn a_pole_order_is_exact_or_refused() {
        assert_eq!(pole_order(&Rational::from((-2, 1))).unwrap(), Some(2));
        assert_eq!(pole_order(&Rational::from((0, 1))).unwrap(), Some(0));
        // an O(epsilon) term is beyond the finite part: not a key, by design
        assert_eq!(pole_order(&Rational::from((1, 1))).unwrap(), None);
        // these terms must not be dropped silently
        let e = pole_order(&Rational::from((-1, 2))).unwrap_err();
        assert_eq!(e.site, "uv::evaluation::pole_order");
        assert!(pole_order(&Rational::from((1, 2))).is_err());
        assert!(pole_order(&Rational::from((-(1i64 << 40), 1))).is_err());
        let beyond = symbolica::domains::integer::Integer::from(-(1i128 << 70));
        assert!(pole_order(&Rational::from(beyond)).is_err());
    }
}
