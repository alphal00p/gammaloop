//! What [`crate::uv::evaluation::evaluate_forest`] reports besides the keys:
//! the check flags of the pole keys, the size and wall time of the
//! evaluation, and the loop counts of vacuum integral that the loaded data
//! cover.
//!
//! The flags read the keys only; they never change a value. A pole key of a
//! subtracted graph is a polynomial in the external momenta and masses with
//! rational coefficients (and `pi` from the loop normalisation): an auxiliary
//! mass, a logarithm, a master constant or a floating-point number in it
//! means a child, a depth or a vacuum integral is wrong.
//!
//! The witness C12 (no tag and no hatted object in an ordinary sector) is a
//! record, never a refusal ([`C12Witness`]): the ordinary elements whose
//! value carries a power of the evanescent tag, and the ordinary proper
//! children whose pole atom carries a hatted object, found by projecting the
//! canonical value onto its hatted part after the scheme's algebra. Every
//! check here is evaluated on canonical keys.

use std::collections::BTreeMap;

use eyre::Result;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
};

use crate::{
    utils::GS,
    uv::{
        admission::{self, AdmissionContext, MasterConstantsFound},
        evaluation::{ElementRecord, LaurentKeys},
        lorentz::LorentzCtx,
    },
};

/// Flags of the pole keys (`k >= 1`) of a forest evaluation.
///
/// ```
/// use gammalooprs::uv::records::ForestChecks;
/// use symbolica::{atom::Atom, parse};
///
/// let local = std::collections::BTreeMap::from([((1, 2), parse!("p^2/72"))]);
/// assert!(ForestChecks::of_keys(&local).is_clean());
/// let with_log = std::collections::BTreeMap::from([((1, 1), parse!("log(x)"))]);
/// assert!(ForestChecks::of_keys(&with_log).logarithm);
/// # let _ = Atom::Zero;
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ForestChecks {
    /// A pole key holds the vacuum mass `mUV` or the expansion mass `mUVexp`.
    pub auxiliary_mass: bool,
    /// A pole key holds a logarithm.
    pub logarithm: bool,
    /// A read key holds a master constant ([`admission::is_master_constant`]:
    /// `EulerGamma`, a zeta value, a RustRed constant, a head of Vakint's
    /// exact constants) that is not ADMITTED in it
    /// ([`admission::raises_master_constant`]): admitted is only what
    /// `feynkit_renorm::constants::KEY_ADMISSIONS` lists for the context's
    /// scheme, ghost number and validated loop count at the key `(r, k)`,
    /// LINEARLY only, on the key as written; without a context nothing is
    /// admitted.
    pub master_constant: bool,
    /// A pole key holds a floating-point number.
    pub float: bool,
}

impl ForestChecks {
    /// The flags of the pole keys `(r, k)`, `k >= 1`, of `keys` (the finite
    /// keys `k = 0` are not local in general and are not read), with NO
    /// constant admitted (no admission context: keys without their graph are
    /// read as at any order).
    ///
    /// ```
    /// use gammalooprs::uv::records::ForestChecks;
    /// use symbolica::parse;
    ///
    /// let keys = std::collections::BTreeMap::from([((0, 0), parse!("log(x)"))]);
    /// assert!(ForestChecks::of_keys(&keys).is_clean());
    /// let zeta = symbolica::transcendental::zeta();
    /// let keys = std::collections::BTreeMap::from([((0, 1), zeta.call(3))]);
    /// assert!(ForestChecks::of_keys(&keys).master_constant);
    /// ```
    pub fn of_keys(keys: &BTreeMap<(u32, u32), Atom>) -> Self {
        Self::of_keys_in(keys, false, None)
    }

    /// [`Self::of_keys`], and with `read_constant` also the key `(0, 0)`: the
    /// direct method's projected constant, local by the scheme (C1 on the
    /// constant; an auxiliary mass or a logarithm left in it is flagged). A
    /// master constant raises no flag in the key `(r, k)` only where `ctx`
    /// admits it there ([`admission::raises_master_constant`]).
    ///
    /// ```
    /// use gammalooprs::uv::records::ForestChecks;
    /// use symbolica::parse;
    ///
    /// let keys = std::collections::BTreeMap::from([((0, 0), parse!("log(x)"))]);
    /// assert!(!ForestChecks::of_keys_in(&keys, true, None).is_clean());
    /// ```
    pub fn of_keys_in(
        keys: &BTreeMap<(u32, u32), Atom>,
        read_constant: bool,
        ctx: Option<AdmissionContext>,
    ) -> Self {
        let read = admission::reads_key(read_constant);
        let mut checks = Self::default();
        for ((r, k), value) in keys {
            if read(*r, *k) {
                checks.flag(value, ctx, (*r, *k));
            }
        }
        checks
    }

    /// The flags of ONE value read as the key `key` under `ctx` (`None`:
    /// nothing admitted), whatever `key` is: the per-key rule of C1, for the
    /// exact reduction's grouping ([`crate::uv::exact_zero`]).
    ///
    /// ```
    /// use gammalooprs::uv::records::ForestChecks;
    ///
    /// let zeta = symbolica::transcendental::zeta();
    /// assert!(ForestChecks::of_value(&zeta.call(3), None, (0, 0)).master_constant);
    /// ```
    pub fn of_value(value: &Atom, ctx: Option<AdmissionContext>, key: (u32, u32)) -> Self {
        let mut checks = Self::default();
        checks.flag(value, ctx, key);
        checks
    }

    /// No flag is set.
    ///
    /// ```
    /// use gammalooprs::uv::records::ForestChecks;
    ///
    /// assert!(ForestChecks::default().is_clean());
    /// ```
    pub fn is_clean(&self) -> bool {
        *self == Self::default()
    }

    fn flag(&mut self, value: &Atom, ctx: Option<AdmissionContext>, key: (u32, u32)) {
        if value.contains_symbol(GS.m_uv_vacuum) || value.contains_symbol(GS.m_uv_expansion) {
            self.auxiliary_mass = true;
        }
        value.visitor(&mut |view| {
            match view {
                AtomView::Fun(function) if function.get_symbol() == Symbol::LOG => {
                    self.logarithm = true;
                }
                AtomView::Num(number)
                    if matches!(number.get_coeff_view(), CoefficientView::Float(_, _)) =>
                {
                    self.float = true;
                }
                _ => {}
            }
            true
        });
        if admission::raises_master_constant(value, ctx, key) {
            self.master_constant = true;
        }
    }
}

/// Whether `symbol` is one of the FUNCTION heads of Vakint's exact constants
/// ([`vakint_constant_heads`]), by identity (read by
/// [`admission::is_master_constant`]).
pub(crate) fn is_vakint_constant_head(symbol: Symbol) -> bool {
    VAKINT_CONSTANT_HEADS.contains(&symbol)
}

static VAKINT_CONSTANT_HEADS: std::sync::LazyLock<Vec<Symbol>> =
    std::sync::LazyLock::new(vakint_constant_heads);

/// The FUNCTION heads of Vakint's exact master-integral constants, as Vakint's
/// constant registry accepts them as function terminals
/// (`vakint::inspection::constants::builtin_definition`, its `AtomView::Fun`
/// branch): the real and imaginary projections of the HPLs, GPLs and
/// polylogarithms at the sixth roots of unity, `HR`, `HI`, `GPLReal`,
/// `GPLImag`, `PolylogReal`, `PolylogImag` (`vakint::hpl::is_projection_symbol`),
/// the multiple zeta values `MZV`, Vakint's `Zeta` and `Sqrt`, and Symbolica's
/// `zeta` and `polylog`. Symbolica's `log` and `sqrt`, which the registry
/// also accepts (of a positive rational, of an integer), are left out: they
/// are heads of the model's couplings as well. A pole key holding one of these
/// heads holds a constant of a master integral that did not cancel.
///
/// ```
/// let heads = gammalooprs::uv::records::vakint_constant_heads();
/// assert!(heads.contains(&vakint::symbols::S.hi));
/// assert_eq!(heads.len(), 11);
/// ```
pub fn vakint_constant_heads() -> Vec<Symbol> {
    let s = &vakint::symbols::S;
    vec![
        s.hr,
        s.hi,
        s.gpl_real,
        s.gpl_imag,
        s.polylog_real,
        s.polylog_imag,
        s.mzv,
        s.zeta,
        s.sqrt,
        symbolica::transcendental::zeta(),
        symbolica::transcendental::polylog(),
    ]
}

/// Size and wall time of one forest evaluation. Per-stage times are the
/// `vakint::stage_timing` tracing events of the forest's stages (enable that
/// target at INFO in the caller's subscriber); no other timer is kept.
///
/// ```
/// use gammalooprs::uv::records::ForestStats;
///
/// let stats = ForestStats::default();
/// assert_eq!(stats.forest_nodes, 0);
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ForestStats {
    /// Operation nodes of the unfolded forest.
    pub forest_nodes: usize,
    /// Element records returned.
    pub elements: usize,
    /// Wall time of the evaluation in seconds.
    pub wall_seconds: f64,
    /// Wall time in seconds of the checks of the records (C1 and C12 on
    /// canonical keys), included in [`Self::wall_seconds`].
    pub checks_seconds: f64,
    /// Checks that read the keys as written because their canonical form could
    /// not be computed (C1 then keeps the flags of the keys as written, C12
    /// lists the element): a superset, nothing is hidden. Zero normally.
    pub canonical_fallbacks: usize,
}

/// What the forest's vacuum integrals can reach with the data loaded in
/// GammaLoop's Vakint.
///
/// ```
/// use gammalooprs::uv::records::Capabilities;
///
/// let capabilities = Capabilities { max_vacuum_loops: 3 };
/// assert!(capabilities.max_vacuum_loops >= 1);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Capabilities {
    /// The highest loop count of a vacuum integral that RustRed reduces: three
    /// with the data shipped in Vakint, four or five with external data, zero
    /// when vacuum data are forbidden.
    pub max_vacuum_loops: usize,
}

/// The [`Capabilities`] of GammaLoop's Vakint (`crate::utils::vakint`).
///
/// ```no_run
/// let capabilities = gammalooprs::uv::records::capabilities()?;
/// println!("vacuum integrals up to {} loops", capabilities.max_vacuum_loops);
/// # Ok::<(), eyre::Report>(())
/// ```
///
/// # Errors
///
/// When GammaLoop's Vakint cannot be initialised.
pub fn capabilities() -> Result<Capabilities> {
    Ok(capabilities_of(crate::utils::vakint()?))
}

/// The [`Capabilities`] of `vakint`, read off its RustRed data
/// ([`vakint::Vakint::rustred_max_vacuum_loops`]): one to three loops from
/// the shipped data, four and five loops when their external data are
/// loaded; zero when the engine forbids or cannot read vacuum data.
pub(crate) fn capabilities_of(vakint: &vakint::Vakint) -> Capabilities {
    let max_vacuum_loops = vakint.rustred_max_vacuum_loops().unwrap_or(0);
    Capabilities { max_vacuum_loops }
}

/// The witness C12 of an evaluation (no tag and no hatted object in an
/// ordinary sector), evaluated on canonical keys
/// (`LorentzCtx::canonical_keys`). A record, never a refusal: a tagged or
/// hatted ordinary child is legitimate in a model that 2.10 does not admit
/// (unprojected fermion vertices, a hatted ordinary vertex). Ordinary means
/// ghost number zero (no vertex of an insertion role). Both lists are empty
/// when no element records were requested.
///
/// ```
/// use gammalooprs::uv::records::C12Witness;
///
/// let witness = C12Witness::default();
/// assert!(witness.is_clean());
/// let tagged = C12Witness { tagged_ordinary: vec![vec![2, 5]], ..Default::default() };
/// assert!(!tagged.is_clean());
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct C12Witness {
    /// (i) and the tag half of (ii): the supports of the ordinary elements
    /// (the whole graph and its children) with a non-zero key `(r, k)`,
    /// `r >= 1`; the whole graph also when it is ordinary and one of the
    /// graph's keys has `r >= 1`. The whole graph's element value is read,
    /// like the graph's keys, in the graph's independent external momenta
    /// (see [`C12Case::WholeGraph`]). In the order of the element records,
    /// the whole graph last.
    pub tagged_ordinary: Vec<Vec<usize>>,
    /// The hatted half of (ii): the supports of the ordinary proper children
    /// (in ghost-zero and ghost-one parents alike) whose pole atom has a
    /// non-zero hatted part after the scheme's algebra
    /// (`LorentzCtx::hatted_part`), in the order of the element records. A
    /// child re-written on `W` shows here: its pole has no tag but a hatted
    /// object. The pole atom is read BEFORE the building-block split of the
    /// key writer (`bmhv_blocks` writes a full square
    /// `Q.Q = Qbar.Qbar + Qhat.Qhat`, so that the in-place pole
    /// `(Q^2 - Qbar^2) gbar` and the same pole re-written on `W`,
    /// `Qhat^2 gbar`, are one value in the written element records: the
    /// split form cannot tell them apart, the form before it can).
    pub hatted_ordinary_children: Vec<Vec<usize>>,
    /// Whether the witness was computed: the forest's elements were
    /// evaluated (`RecordLevel::Elements` or more). Without them nothing was
    /// examined and the lists say nothing.
    pub computed: bool,
    /// (i) applies: the whole graph is ordinary (ghost number zero), by the
    /// roles of all its vertices (the rule of an element's ghost number),
    /// whether or not the whole graph is an element of its forest (it is one
    /// only with a local degree of divergence `>= 0`). `false` only for a
    /// ghost-one graph.
    pub graph_ordinary: bool,
    /// (ii): the ordinary proper children with a value that were examined.
    /// None: (ii) is vacuous for this graph (valid, marked).
    pub ordinary_children_examined: usize,
    /// Every failure: the half of C12 it fails, the support and, where one
    /// key is at fault, the key `(r, k)`. A failure is written, never a stop.
    pub failures: Vec<C12Failure>,
}

/// The two cases of the witness C12: (i) on the whole graph, (ii) on its
/// ordinary proper children. Every check ([`C12Check`]) belongs to one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum C12Case {
    /// (i): an ordinary graph has keys with `r = 0` only. Read on the whole
    /// graph's element value when it has one (before the graph's projector,
    /// prefactor, overall factor and the mass identification), in the
    /// graph's independent external momenta as the graph's keys are written:
    /// the momenta of the external edges obey momentum conservation, which a
    /// value written in all of them does not show.
    WholeGraph,
    /// (ii): the pole of every ordinary proper child, read before the
    /// building-block split, holds no tag and no hatted object.
    ProperChild,
}

/// Declares [`C12Check`] and its list [`C12Check::ALL`] from ONE table, so
/// that a check cannot exist without being listed, with its name and case
/// stated beside it.
macro_rules! c12_checks {
    ($($(#[doc = $doc:literal])* $check:ident => ($name:literal, $case:ident),)+) => {
        /// What a failure of the witness C12 fails ([`C12Failure::check`]):
        /// its case ([`C12Check::case`]) and the name the record writes
        /// ([`C12Check::name`]). The case is a property of the check, never
        /// read off its name.
        ///
        /// ```
        /// use gammalooprs::uv::records::{C12Case, C12Check};
        ///
        /// assert_eq!(C12Check::ChildHatted.name(), "ii_hatted");
        /// assert_eq!(C12Check::ChildHatted.case(), C12Case::ProperChild);
        /// assert_eq!(C12Check::GraphTagged.case(), C12Case::WholeGraph);
        /// assert_eq!(C12Check::ALL.len(), 5);
        /// ```
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
        pub enum C12Check {
            $($(#[doc = $doc])* $check,)+
        }

        impl C12Check {
            /// Every check, in the order of the table.
            pub const ALL: &'static [C12Check] = &[$(C12Check::$check,)+];

            /// The name the record writes (`check` of a failure in `c12`).
            pub fn name(self) -> &'static str {
                match self {
                    $(C12Check::$check => $name,)+
                }
            }

            /// The case of C12 the check belongs to.
            pub fn case(self) -> C12Case {
                match self {
                    $(C12Check::$check => C12Case::$case,)+
                }
            }
        }
    };
}

c12_checks! {
    /// `i`: an ordinary graph with a key `r >= 1` (or whose keys have no
    /// canonical form, in its external edges' momenta or in its independent
    /// external momenta: taken as tagged).
    GraphTagged => ("i", WholeGraph),
    /// `ii_tag`: an ordinary proper child with a key `r >= 1`.
    ChildTagged => ("ii_tag", ProperChild),
    /// `ii_no_canonical_form`: the scheme's algebra could not decide on an
    /// ordinary proper child (its tag or its hatted part).
    ChildNoCanonicalForm => ("ii_no_canonical_form", ProperChild),
    /// `ii_no_keys_before_split`: an ordinary proper child without its keys
    /// before the building-block split (fail closed).
    ChildNoKeysBeforeSplit => ("ii_no_keys_before_split", ProperChild),
    /// `ii_hatted`: an ordinary proper child whose pole has a hatted part.
    ChildHatted => ("ii_hatted", ProperChild),
}

/// One failure of the witness C12 ([`C12Witness::failures`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct C12Failure {
    /// The check that fails: its case and the name the record writes
    /// ([`C12Check::case`], [`C12Check::name`]).
    pub check: C12Check,
    /// The support (internal edges) of the element.
    pub support: Vec<usize>,
    /// The key `(r, k)` at fault, when one is named.
    pub key: Option<(u32, u32)>,
}

impl C12Witness {
    /// (ii) examined no ordinary child: the witness holds but says nothing on
    /// (ii) for this graph.
    ///
    /// ```
    /// use gammalooprs::uv::records::C12Witness;
    ///
    /// assert!(C12Witness { computed: true, ..Default::default() }.is_vacuous());
    /// ```
    pub fn is_vacuous(&self) -> bool {
        self.ordinary_children_examined == 0
    }

    /// Whether case `case` fails: a failure of a check of that case is
    /// recorded ([`C12Check::case`]).
    ///
    /// ```
    /// use gammalooprs::uv::records::{C12Case, C12Check, C12Failure, C12Witness};
    ///
    /// let witness = C12Witness {
    ///     failures: vec![C12Failure { check: C12Check::ChildHatted, support: vec![6, 7], key: Some((0, 1)) }],
    ///     ..Default::default()
    /// };
    /// assert!(witness.fails(C12Case::ProperChild));
    /// assert!(!witness.fails(C12Case::WholeGraph));
    /// ```
    pub fn fails(&self, case: C12Case) -> bool {
        self.failures
            .iter()
            .any(|failure| failure.check.case() == case)
    }

    /// Neither list holds a support.
    ///
    /// ```
    /// use gammalooprs::uv::records::C12Witness;
    ///
    /// assert!(C12Witness::default().is_clean());
    /// ```
    pub fn is_clean(&self) -> bool {
        self.tagged_ordinary.is_empty() && self.hatted_ordinary_children.is_empty()
    }
}

/// The flags of the pole keys `keys` of a forest evaluation, evaluated on
/// their canonical form (`LorentzCtx::canonical_keys`). The canonical form
/// only removes terms (it brings no auxiliary mass, logarithm, master
/// constant or float), so clean keys are clean in canonical form, and the
/// canonical form is computed only when a flag is raised on the keys as
/// written: a term that cancels as a value then raises no flag. When the
/// canonical form cannot be computed, the flags of the keys as written are
/// kept (a superset: nothing is hidden) and `fallbacks` is counted up. A
/// master constant is admitted only under `ctx`
/// ([`admission::raises_master_constant`]). The evidence
/// ([`admission::master_constants_found_in`]) is read on the SAME keys as the
/// flags (as written, canonical, or the fallback) and on C1's read set.
pub(crate) fn checks_on_canonical_keys(
    lorentz: &LorentzCtx,
    keys: &LaurentKeys,
    ctx: Option<AdmissionContext>,
    fallbacks: &mut usize,
) -> (ForestChecks, MasterConstantsFound) {
    let constant = lorentz.is_direct();
    let found = |keys: &LaurentKeys| admission::master_constants_found_in(keys, admission::reads_key(constant));
    let checks = ForestChecks::of_keys_in(keys, constant, ctx);
    if checks.is_clean() {
        return (checks, found(keys));
    }
    match lorentz.canonical_keys(keys) {
        Ok(canonical) => (ForestChecks::of_keys_in(&canonical, constant, ctx), found(&canonical)),
        Err(_) => {
            *fallbacks += 1;
            (checks, found(keys))
        }
    }
}

/// The first key `(r, k)` of `keys` with `r >= 1` and a non-zero value in
/// canonical form (computed only when the keys as written hold one: the
/// canonical form brings no tag): `Ok(None)` when there is none. `Err(())`
/// when the canonical form cannot be computed (counted in `fallbacks`; the
/// keys are then taken as tagged).
fn tagged_key(
    lorentz: &LorentzCtx,
    keys: &LaurentKeys,
    fallbacks: &mut usize,
) -> Result<Option<(u32, u32)>, ()> {
    let first = |keys: &LaurentKeys| {
        keys.iter()
            .find(|((r, _), value)| *r >= 1 && !value.is_zero())
            .map(|(key, _)| *key)
    };
    if first(keys).is_none() {
        return Ok(None);
    }
    match lorentz.canonical_keys(keys) {
        Ok(canonical) => Ok(first(&canonical)),
        Err(_) => {
            *fallbacks += 1;
            Err(())
        }
    }
}

/// The witness C12 of `elements` (sorted element records of a graph whose
/// internal edges are `internal`) and of the graph's keys `graph_keys`. Each
/// element is read through its pole atom as inserted (the masses apart); the
/// tags are read on canonical keys and the hatted part is a value
/// (`LorentzCtx::hatted_part`) of the child's keys before the building-block
/// split, `before_blocks[support]` (the keys as the forest returns them,
/// masses apart; see [`C12Witness::hatted_ordinary_children`]). An ordinary
/// proper child with a value but without its keys before the split is
/// listed (fail closed), as is a value whose canonical form cannot be
/// computed (it may hold a tag or a hatted object; counted in `fallbacks`).
/// Every ordinary proper child with a value is counted as examined; every
/// failure is written with its support and, where one key is at fault, the
/// key. (i) applies when `graph_ordinary` (the graph's ghost number is zero,
/// computed by the caller from the roles of all the graph's vertices) or when
/// a ghost-zero element has the whole graph's support (fail closed); it reads
/// the root element's value when there is one, else the graph's keys. The
/// root element's value is written in the momenta of the graph's external
/// edges; a tag found there is read again on `root_in_independent_momenta`
/// (the same value in the same mass state with the graph's dependent external
/// momentum eliminated, as the graph's keys are written; called only then)
/// and is kept, with its key as found, unless it is zero there: a form that
/// cannot be computed keeps it (counted in `fallbacks`: fail closed). A root
/// without a tag left is read as a root without a tag: (i) reads the graph's
/// keys.
#[allow(clippy::too_many_arguments)]
pub(crate) fn c12_witness(
    lorentz: &LorentzCtx,
    graph_keys: &LaurentKeys,
    internal: &[usize],
    elements: &[ElementRecord],
    before_blocks: &BTreeMap<Vec<usize>, LaurentKeys>,
    root_in_independent_momenta: impl Fn() -> Result<LaurentKeys>,
    graph_ordinary: bool,
    fallbacks: &mut usize,
) -> C12Witness {
    let mut witness = C12Witness {
        computed: true,
        graph_ordinary,
        ..C12Witness::default()
    };
    let failure = |check: C12Check, support: &[usize], key: Option<(u32, u32)>| C12Failure {
        check,
        support: support.to_vec(),
        key,
    };
    let mut root_tag: Option<Result<Option<(u32, u32)>, ()>> = None;
    for element in elements.iter().filter(|element| element.ghost_number == 0) {
        let is_root = element.support == internal;
        witness.graph_ordinary |= is_root;
        let Some(value) = element
            .value_before_mass_identification
            .as_ref()
            .or(element.value.as_ref())
        else {
            continue;
        };
        if is_root {
            root_tag = Some(match tagged_key(lorentz, value, fallbacks) {
                Ok(Some(key)) => match root_in_independent_momenta() {
                    Ok(independent) => match tagged_key(lorentz, &independent, fallbacks) {
                        Ok(None) => Ok(None),
                        Ok(Some(_)) | Err(()) => Ok(Some(key)),
                    },
                    Err(_) => {
                        *fallbacks += 1;
                        Ok(Some(key))
                    }
                },
                other => other,
            });
            continue;
        }
        witness.ordinary_children_examined += 1;
        match tagged_key(lorentz, value, fallbacks) {
            Ok(None) => {}
            Ok(Some(key)) => {
                witness.tagged_ordinary.push(element.support.clone());
                witness
                    .failures
                    .push(failure(C12Check::ChildTagged, &element.support, Some(key)));
            }
            Err(()) => {
                witness.tagged_ordinary.push(element.support.clone());
                witness.failures.push(failure(
                    C12Check::ChildNoCanonicalForm,
                    &element.support,
                    None,
                ));
            }
        }
        let Some(before) = before_blocks.get(&element.support) else {
            witness
                .hatted_ordinary_children
                .push(element.support.clone());
            witness.failures.push(failure(
                C12Check::ChildNoKeysBeforeSplit,
                &element.support,
                None,
            ));
            continue;
        };
        let mut hatted: Option<C12Failure> = None;
        for (key, coefficient) in before {
            match lorentz.hatted_part(coefficient) {
                Ok(part) if part.is_zero() => {}
                Ok(_) => {
                    hatted = Some(failure(C12Check::ChildHatted, &element.support, Some(*key)));
                    break;
                }
                Err(_) => {
                    *fallbacks += 1;
                    hatted = Some(failure(
                        C12Check::ChildNoCanonicalForm,
                        &element.support,
                        Some(*key),
                    ));
                    break;
                }
            }
        }
        if let Some(hatted) = hatted {
            witness
                .hatted_ordinary_children
                .push(element.support.clone());
            witness.failures.push(hatted);
        }
    }
    if witness.graph_ordinary {
        let tag = match root_tag {
            Some(Ok(None)) | None => tagged_key(lorentz, graph_keys, fallbacks),
            Some(found) => found,
        };
        match tag {
            Ok(None) => {}
            Ok(Some(key)) => {
                witness.tagged_ordinary.push(internal.to_vec());
                witness
                    .failures
                    .push(failure(C12Check::GraphTagged, internal, Some(key)));
            }
            Err(()) => {
                witness.tagged_ordinary.push(internal.to_vec());
                witness
                    .failures
                    .push(failure(C12Check::GraphTagged, internal, None));
            }
        }
    }
    witness
}
