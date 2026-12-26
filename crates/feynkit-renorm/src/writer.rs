//! The model writer: an [`OrderStore`] as a FeynKit model file of format
//! version 2 (port of the oracle's `hepkit_renorm.output`, schema `"v2"`).
//!
//! Two files are written from one store ([`write_model`], [`insertion_model`]):
//!
//! * the **renormalised model** (physical): `S_0`, `Delta_1`, `deltaS<L>`,
//!   `DeltaS<L>` and the bookkeeping-A breaking entries (`bd_*<L>`, `Sq<L>`),
//!   never the bookkeeping-B\* remainders;
//! * the **insertion model**: the renormalised model plus the remainders `E<L>` and `hatDelta<L>`, each its own
//!   operator per loop order (role `ct_finite` / `breaking`, `bookkeeping: "B"`, `insertion_only: true` in
//!   `extensions.hepkit_renorm.operators`): the single file a back-end generates the next order's graphs from.
//!   Its sha256 is [`WrittenModel::sha256`].
//!
//! # The file (as the oracle writes it)
//!
//! One particle per component of every written field (the native colour
//! factor stays native, every other group slot is written in components), the
//! antiparticle with `~`; propagators `i K^{-1}` of the tree action
//! ([`crate::rules::propagators`]); one vertex rule per (entry, leg class,
//! component tuple, coupling-order class): leg `k` is the `k`-th field of the
//! package's leg class, the rule is `i V` of [`crate::rules::vertex_rule`] with
//! every momentum kept (`P(mu, k)` = incoming momentum of leg `k`), colour
//! `T(a, i, jb)` = the package's `T(a, jb, i)`, `f(a, c, b)` = the package's
//! `f(a, b, c)`; Lorentz heads `Gamma`, `Gamma5`, `ProjM`, `ProjP`, `Metric`,
//! `P`, `Identity`, `Epsilon` (= minus the package's `eps`: `feynkit_model::levi_civita::file_sign`), `Bar(i)` /
//! `Hat(i)` wrappers on barred and hatted indices (the writer head table, [`heads`]). Couplings are
//! `i x exact number x parameters x eps^e x eta^r` with `d = 4 - 2 eps`,
//! printed canonically (terms and factors sorted by their text, numbers
//! first); a coupling of a loop entry (or with `eps` / `eta`) carries its
//! Laurent block. Coupling orders: one per gauge factor (`G<factor>`), `YUK`,
//! `POT`, the role orders `DELTA`, `SRC`, `CT` (loop order), `CTPOLE`,
//! `CTFIN`. A rule of the oracle and of this writer are compared as values
//! (the vertex group of a rule equals `i V` of the store), never as text.
//!
//! # The rules that the port adds (binding)
//!
//! * **Minimal form**. Every rule is written in its minimal form ([`crate::rules_min`]): the fewest Lorentz
//!   structures and couplings, full objects where the barred and the hatted part carry the same coefficient, no
//!   projector where a coupling is vector-like, never a "full minus barred" pair; an evanescent shape has a
//!   hatted object in every term where that costs no term. Each rule is checked against the assembled one (exact
//!   difference and explicit matrices); a rule that fails is written as assembled and named in
//!   `extensions.hepkit_renorm.rules_min_kept`. [`WrittenModel::check_hatted`] tests that the file is its own
//!   minimal form.
//! * **Inserted couplings.** An inserted vertex of loop order `l` has
//!   `GC = i (16 pi^2)^-l v`: the store's coefficients carry
//!   the loop factor `(1/(16 pi^2))^l` in package units, the writer multiplies
//!   by `i` and nothing else; every record of the engine is divided by its own
//!   loop normalisation.
//! * **External-only fields.** A BRST source is written `field_kind:
//!   "brst_source"`, `propagating: false` (format 2 on `origin/bmhv`: only the
//!   declared kind makes a field external-only). The kind of every particle is
//!   decided in ONE place, [`field_kind`]: a later kind for external-only
//!   fields that are not sources is a one-line change there.
//! * **One source.** The insertion model's header block
//!   (`extensions.hepkit_renorm.header`) carries the store's target `T`, the
//!   key window of every entry ([`crate::store::KeyWindow`]) and the store
//!   format; the driver records the file's sha256 in its manifest.
//! * **A BRST source without a vertex.** The oracle's `write_model` fails with
//!   a `KeyError` when a source's field has no vertex:
//!   here such a source is written (it is a particle whose `source_of` names
//!   the field's particle) and the field gets its particle from its propagator.
//! * **Antighost vertices** of the stored `src_A` coordinates of the remainders (`src_A~ -> src_A + d agh`): a
//!   hook ([`AntighostRule`], filled by the order-l remainders) that replaces each bookkeeping-B\* vertex entry
//!   of an insertion model by its image before the rules are written, as the oracle writer does
//!   (`with_antighost_images`), and records the images in
//!   `extensions.hepkit_renorm.insertion_model.antighost_images`.
//!
//! Not ported: schema `"v1"`, the internal-parameter form (`coefficient_parameters`) and the flavour layer of
//! several generations.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fmt::Write as _,
    sync::Arc,
};

use sha2::{Digest, Sha256};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
    domains::rational::Rational,
    symbol,
};
use thiserror::Error;

mod model_names;
mod params;

pub mod heads;
pub mod flavour_rows;
pub mod generations;
pub mod index_rules;
pub mod receipt;

use crate::{
    exact::{FieldArray, PrimeField},
    fields::{FieldInfo, FieldKind, FieldTable, Space},
    fingerprint::{FingerprintError, Fingerprinter, ISign, Samples},
    functional::{
        FunctionalError, LabelKind, LocalFunctional, canonical_relabel, coupling, heads,
        label_factor, label_kind, parameter, parameter_symbol,
    },
    groups::{GroupError, explicit::GroupEvaluator},
    rules::{Eliminate, Propagator, RuleError, is_vertex_class, propagators, vertex_rule},
    spec::{GaugeParameter, Model},
    store::{
        Bookkeeping, LaurentKey, OrderStore, Role, StoreEntry, StoreError, evanescent_tag,
        json::Json,
    },
};

/// The imaginary unit as the oracle prints it.
const I_TEXT: &str = "1\u{1d456}";

// ------------------------------------------------------------------------------------------ errors and options

/// Errors of the writer.
#[derive(Debug, Error)]
pub enum WriterError {
    /// The store.
    #[error(transparent)]
    Store(#[from] StoreError),
    /// A model with a symbolic multiplicity: the writer expands generations
    /// into components (`flavour_value`, the layout's flavour slots), which
    /// would give the multiplicity a value.
    #[error(transparent)]
    NumericFlavourTrace(#[from] crate::spec::NumericFlavourTrace),
    /// A functional.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// A vertex rule or a propagator.
    #[error(transparent)]
    Rule(#[from] RuleError),
    /// A fingerprint or a group evaluation.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// The group.
    #[error(transparent)]
    Group(#[from] GroupError),
    /// An entry the writer refuses (the message names the entry).
    #[error("entry {entry}: {reason}")]
    Entry {
        /// The entry.
        entry: String,
        /// What is wrong.
        reason: String,
    },
    /// Something the port does not write (named).
    #[error("not written: {0}")]
    Unsupported(String),
    /// Inconsistent options.
    #[error("options: {0}")]
    Options(String),
    /// The fields of the zero test of a vertex value disagree (`FieldsDisagree` by name when the
    /// standard and the independent pair do).
    #[error("the zero test of a vertex value: {0}")]
    Fields(crate::exact::FieldsRefusal),
    /// A form test failed (an evanescent rule with a full object).
    #[error("form: {0}")]
    Form(String),
    /// The consumer's gate refused the writer's decisions (`crate::certificate::verify`), or their producers'
    /// fields are not declared.
    #[error("certificate: {0}")]
    Certificate(String),
    /// A marker outside the writer head table ([`heads::WRITER_HEADS`]), refused at emission by name.
    #[error("WriterHeadNotInTable: {0}")]
    HeadNotInTable(String),
}

/// Per (orders, declared product) the expansion the index reduction wrote: (direction id, exact coordinate).
type Expansion = BTreeMap<(Vec<(String, i64)>, usize), Vec<(usize, Atom)>>;

/// The expected cells per (entry, particles, orders): (colour, Lorentz structure name before the
/// minimisation, value expanded).
type ExpectedCells = BTreeMap<(String, Vec<String>, Orders), Vec<(String, String, Atom)>>;

/// The expected contributions of a component mapped through the index reduction on their own: each declared product
/// replaced by its expansion in the written directions (the coordinates `index_reduce` certified), with the tags the
/// reduction writes.
fn expected_through_reduction(
    entry: &str,
    expected: Accumulator,
    expansion: &Expansion,
) -> Result<Accumulator, WriterError> {
    let mut out: Accumulator = Vec::new();
    for ((orders, colour, lname), coeff) in expected {
        let Some((c, p)) = colour
            .rsplit_once('\u{1}')
            .and_then(|(c, p)| Some((c.to_owned(), p.parse::<usize>().ok()?)))
        else {
            return Err(WriterError::Certificate(format!(
                "UnreconciledContribution: entry {entry}: an expected contribution without its declared product (refused)"
            )));
        };
        let Some(dirs) = expansion.get(&(orders.clone(), p)) else {
            return Err(WriterError::Certificate(format!(
                "UnreconciledContribution: entry {entry}: the declared product {p} of an expected contribution ({orders:?}) was not expanded by the reduction (refused)"
            )));
        };
        for (gid, num) in dirs {
            let tag = if c == "1" {
                format!("dir:{gid}")
            } else {
                format!("{c}|dir:{gid}")
            };
            let key = (orders.clone(), tag, lname.clone());
            let v = &coeff * num;
            match out.iter_mut().find(|(kk, _)| *kk == key) {
                Some((_, e)) => *e = &*e + &v,
                None => out.push((key, v)),
            }
        }
    }
    Ok(out)
}

/// Two sets of cells `(colour, Lorentz structure text, coupling expression)` equal by exact value: per colour, `sum
/// coupling x structure` with the couplings as polynomials ([`crate::rules_min::poly::parse`]) and the structures in
/// their full split ([`crate::rules_min::lorentz::split_structure`]); when a text of either side cannot be read so,
/// cell by cell by their texts (a rule the minimisation kept as it is).
fn same_rule_value(a: &[(String, String, String)], b: &[(String, String, String)]) -> bool {
    use crate::rules_min::{lorentz, poly};
    type RuleValue = BTreeMap<(String, lorentz::Mono), poly::Poly>;
    let value = |cells: &[(String, String, String)]| -> Result<RuleValue, String> {
        let mut out: RuleValue = BTreeMap::new();
        for (c, l, e) in cells {
            let g = poly::parse(e)?;
            for (m, k) in lorentz::split_structure(l)? {
                let x = out.entry((c.clone(), m)).or_default();
                *x = poly::add(x, &g, &k);
            }
        }
        out.retain(|_, p| !p.is_empty());
        Ok(out)
    };
    let texts = |cells: &[(String, String, String)]| -> Option<BTreeMap<(String, String), String>> {
        let mut m = BTreeMap::new();
        for (c, l, e) in cells {
            if m.insert((c.clone(), l.clone()), e.clone()).is_some() {
                return None;
            }
        }
        Some(m)
    };
    match (value(a), value(b)) {
        (Ok(x), Ok(y)) => x == y,
        _ => matches!((texts(a), texts(b)), (Some(x), Some(y)) if x == y),
    }
}

/// QUALIFICATION PLANT ONLY ([`crate::certificate::plant_final_cell`]): the first written cell of the first rule with
/// two written cells nulled (`wrong = false`) or given another coupling of the document, of another expression.
fn plant_final_cell(document: &mut Json, wrong: bool) {
    let cpl: Vec<(String, String)> = match document.get("couplings") {
        Some(Json::Array(xs)) => xs
            .iter()
            .filter_map(|x| match (x.get("name"), x.get("expression")) {
                (Some(Json::Str(n)), Some(Json::Str(e))) => Some((n.clone(), e.clone())),
                _ => None,
            })
            .collect(),
        _ => Vec::new(),
    };
    let Json::Object(top) = document else { return };
    let Some((_, Json::Array(rules))) = top.iter_mut().find(|(k, _)| k == "vertex_rules") else {
        return;
    };
    for rule in rules.iter_mut() {
        let Json::Object(fields) = rule else { continue };
        let Some((_, Json::Array(rows))) = fields.iter_mut().find(|(k, _)| k == "couplings") else {
            continue;
        };
        let written: usize = rows
            .iter()
            .map(|r| match r {
                Json::Array(r) => r.iter().filter(|g| matches!(g, Json::Str(_))).count(),
                _ => 0,
            })
            .sum();
        if written < 2 {
            continue;
        }
        for row in rows.iter_mut() {
            let Json::Array(row) = row else { continue };
            let Some(j) = row.iter().position(|g| matches!(g, Json::Str(_))) else {
                continue;
            };
            row[j] = if wrong {
                let expr = match &row[j] {
                    Json::Str(n) => cpl.iter().find(|(m, _)| m == n).map(|x| x.1.clone()),
                    _ => None,
                };
                cpl.iter()
                    .find(|(_, e)| Some(e) != expr.as_ref())
                    .map_or(Json::Null, |(n, _)| Json::str(n))
            } else {
                Json::Null
            };
            return;
        }
    }
}

fn entry_error(entry: &str, reason: impl Into<String>) -> WriterError {
    WriterError::Entry {
        entry: entry.to_owned(),
        reason: reason.into(),
    }
}

/// The names of the coupling orders.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrderNames {
    /// The order of a gauge factor; `{factor}` is replaced by its name.
    pub gauge: String,
    /// The Yukawa couplings.
    pub yukawa: String,
    /// The scalar self-couplings (at least two bilinears).
    pub potential: String,
    /// Breaking vertices.
    pub breaking: String,
    /// The number of source legs.
    pub source: String,
    /// The loop order of a counterterm or breaking vertex.
    pub loop_order: String,
    /// Singular counterterms.
    pub singular: String,
    /// Finite counterterms.
    pub finite: String,
    /// Marker of `b_d` of a pole entry (parameter form).
    pub bd_pole: String,
    /// Marker of the B* remainders (parameter form).
    pub remainder: String,
    /// Marker of `Sq<l>` (parameter form).
    pub quadratic: String,
}

impl Default for OrderNames {
    fn default() -> Self {
        Self {
            gauge: "G{factor}".into(),
            yukawa: "YUK".into(),
            potential: "POT".into(),
            breaking: "DELTA".into(),
            source: "SRC".into(),
            loop_order: "CT".into(),
            singular: "CTPOLE".into(),
            finite: "CTFIN".into(),
            bd_pole: "BDPOLE".into(),
            remainder: "REMB".into(),
            quadratic: "SQ".into(),
        }
    }
}

/// Which gauge factor is written as native colour.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum NativeColour {
    /// The unique SU(3) factor, if any.
    #[default]
    Auto,
    /// This factor (it must be SU(3)).
    Factor(String),
    /// Every factor in components.
    None,
}

/// The antighost rule of the remainders (filled by their producer): applied by an
/// insertion model to every bookkeeping-B\* vertex entry before its rules are
/// written. It returns the entry to write (the stored entry plus its antighost
/// classes, `src_A~ -> src_A + d agh` in the continuation of the stored
/// coordinate; the same object when the entry has no `src_A` class) and the
/// record of `extensions.hepkit_renorm.insertion_model.antighost_images`
/// (`{key: [{source_class, antighost_classes}]}`, `None` when nothing was
/// shifted). What the oracle's `with_antighost_images` does and what the
/// implementation needs: the documentation of `WriterOptions::antighost`.
pub trait AntighostRule: Send + Sync {
    /// The entry with its antighost images, and its record.
    fn images(
        &self,
        model: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), WriterError>;

    /// A check of every other entry the file writes (not bookkeeping B\*),
    /// called with the rule set; the default accepts.
    fn ordinary(&self, _model: &Model, _entry: &StoreEntry) -> Result<(), WriterError> {
        Ok(())
    }

    /// The rule's identity in the writer's composition: its kind and every parameter that changes what it writes
    /// (two rules that write differently have different identities). Required: a rule without one does not compile.
    fn identity(&self) -> String;
}

/// Options of [`write_model`] (the oracle's `WriterOptions` with
/// `schema = "v2"`).
#[derive(Clone)]
pub struct WriterOptions {
    /// The model name in the file (default `<model>_bmhv`, and
    /// `<model>_bmhv_bstar_insertions` for an insertion model).
    pub name: Option<String>,
    /// The native colour factor.
    pub native_colour: NativeColour,
    /// Parameter values by specification name (Feynman gauge: `xi = 1`).
    pub substitutions: Vec<(String, Rational)>,
    /// Write only entries up to this loop order.
    pub max_loop_order: Option<u32>,
    /// The order names.
    pub orders: OrderNames,
    /// The symbol of the regulator.
    pub regulator: String,
    /// The symbol of the evanescent tag.
    pub tag: String,
    /// The dimensions of the zero test of every component vertex.
    pub dimensions: Vec<usize>,
    /// Samples per dimension of that test.
    pub samples: usize,
    /// The symbol of `d`.
    pub dimension: String,
    /// The symbol of `d - 4`.
    pub hat_dimension: String,
    /// The renormalisation scale (`None` omits it).
    pub scale: Option<String>,
    /// Per entry: an object with an optional `definition` (text of the
    /// operator record) and further data for `extensions.hepkit_renorm.operators`.
    pub operators: Vec<(String, Json)>,
    /// `true` writes the insertion model.
    pub insertion_model: bool,
    /// Write evanescent entries in hatted form (binding; `false` only to
    /// reproduce the oracle's text in a comparison).
    pub hatted_form: bool,
    /// An evanescent entry of the STORE (role `breaking`, bookkeeping B\*) with a
    /// full Lorentz object (`g`, `gamma`, `sp`: "full minus barred") is REFUSED by
    /// name: the stored form must be hatted.
    /// `true` splits it explicitly instead (`g = gbar + ghat`, value-neutral;
    /// needed for the oracle's frozen stores, whose `Delta1` and `bd_` are full
    /// minus barred).
    pub split_full_objects: bool,
    /// The antighost rule of the remainders.
    pub antighost: Option<Arc<dyn AntighostRule>>,
    /// Write the flavour matrices in this mass-basis parametrisation (an output
    /// restriction; [`mass_basis`]).
    pub mass_basis: Option<MassBasis>,
    /// The internal-parameter form (DEFAULT, MODEL_REPRESENTATION 2): every
    /// counterterm and insertion coefficient as internal parameters on the
    /// all-order basis. `false`: the coupling form (that of `models/generated`).
    pub coefficient_parameters: bool,
    /// The all-order bases by ghost number for the parameter form (computed
    /// when absent: then the names are this crate's own, not the oracle's;
    /// pass the bases pinned to the oracle's manifest,
    /// [`crate::bases::AllOrderBasis::pin`]).
    pub bases: Option<BTreeMap<i32, Arc<crate::bases::AllOrderBasis>>>,
    /// The index layout (the multiplet design): the declared gauge factors are
    /// written as index spaces with the block `extensions.hepkit_renorm.index_model`
    /// ([`index_rules`]); `None` (the default) writes every factor in components
    /// or native, as before.
    pub index_layout: Option<index_rules::IndexLayout>,
}

/// The mass-basis parametrisation of the flavour matrices (the oracle's
/// `MassBasis`): every matrix of `diagonal` is `diag(y_1, ..., y_N)`, every
/// matrix of `mixed` is `V diag(y_1, ..., y_N)` with `V` (named by the second
/// element) a unitary matrix on the row index in the standard parametrisation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MassBasis {
    /// The diagonal matrices.
    pub diagonal: Vec<String>,
    /// `(matrix, unitary)` of the mixed matrices.
    pub mixed: Vec<(String, String)>,
}

impl MassBasis {
    fn to_json(&self) -> Json {
        Json::Object(vec![
            (
                "diagonal".into(),
                Json::Array(self.diagonal.iter().map(Json::str).collect()),
            ),
            (
                "mixed".into(),
                Json::Object(
                    self.mixed
                        .iter()
                        .map(|(y, v)| {
                            (
                                y.clone(),
                                Json::Object(vec![
                                    ("unitary".into(), Json::str(v)),
                                    ("side".into(), Json::str("row")),
                                ]),
                            )
                        })
                        .collect(),
                ),
            ),
        ])
    }
}

/// The mass basis of the flavour matrices of a model (the oracle's
/// `mass_basis`): per row multiplet the first matrix is diagonal, the others
/// are `V diag` with the unitary `unitary`; refused for two matrices on one
/// column multiplet, more than two on one row or more than one mixing matrix.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm")?;
/// let b = feynkit_renorm::writer::mass_basis(&model, "CKM")?;
/// assert_eq!((b.diagonal.clone(), b.mixed.clone()), (vec!["y_u".to_owned(), "y_e".to_owned()], vec![("y_d".to_owned(), "CKM".to_owned())]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn mass_basis(model: &Model, unitary: &str) -> Result<MassBasis, WriterError> {
    let mut rows: Vec<(String, Vec<String>)> = Vec::new();
    for m in model.flavour_matrices() {
        match rows.iter_mut().find(|(r, _)| *r == m.row) {
            Some((_, v)) => v.push(m.name.clone()),
            None => rows.push((m.row.clone(), vec![m.name.clone()])),
        }
    }
    let columns: Vec<&String> = model.flavour_matrices().iter().map(|m| &m.column).collect();
    let distinct: BTreeSet<&&String> = columns.iter().collect();
    if distinct.len() != columns.len() {
        return Err(WriterError::Unsupported(
            "a mass basis with two flavour matrices on one column multiplet".into(),
        ));
    }
    if rows.iter().any(|(_, v)| v.len() > 2) {
        return Err(WriterError::Unsupported(
            "a mass basis with more than two flavour matrices on one row multiplet".into(),
        ));
    }
    let diagonal = rows.iter().map(|(_, v)| v[0].clone()).collect();
    let mixed: Vec<(String, String)> = rows
        .iter()
        .flat_map(|(_, v)| v[1..].iter().map(|n| (n.clone(), unitary.to_owned())))
        .collect();
    if mixed.len() > 1 {
        return Err(WriterError::Unsupported(
            "a mass basis with more than one mixing matrix".into(),
        ));
    }
    Ok(MassBasis { diagonal, mixed })
}

impl Default for WriterOptions {
    fn default() -> Self {
        Self {
            name: None,
            native_colour: NativeColour::Auto,
            substitutions: Vec::new(),
            max_loop_order: None,
            orders: OrderNames::default(),
            regulator: "eps".into(),
            tag: "eta".into(),
            dimensions: vec![6, 8, 4],
            samples: 3,
            dimension: "d".into(),
            hat_dimension: "dh".into(),
            scale: Some("mu".into()),
            operators: Vec::new(),
            insertion_model: false,
            hatted_form: true,
            split_full_objects: false,
            antighost: None,
            mass_basis: None,
            coefficient_parameters: true,
            bases: None,
            index_layout: None,
        }
    }
}

impl std::fmt::Debug for WriterOptions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("WriterOptions")
            .field("name", &self.name)
            .field("substitutions", &self.substitutions)
            .field("insertion_model", &self.insertion_model)
            .field("hatted_form", &self.hatted_form)
            .field("antighost", &self.antighost.is_some())
            .field("coefficient_parameters", &self.coefficient_parameters)
            .finish_non_exhaustive()
    }
}

impl WriterOptions {
    /// EVERY option field in a canonical serialization, the options of the writer's composition. Exhaustive: a field
    /// added to the options and not named here does not compile (the destructuring below), and
    /// `tests/writer_certificate.rs::the_composition_binds_every_option_the_model_and_the_store` lists the 21 names.
    /// The antighost rule by its [`AntighostRule::identity`], each all-order basis by its content
    /// ([`basis_canonical`]), the operators' JSON by its text; the derived `Debug` of the option types (exhaustive by
    /// derivation).
    pub fn canonical(&self) -> serde_json::Value {
        let WriterOptions {
            name,
            native_colour,
            substitutions,
            max_loop_order,
            orders,
            regulator,
            tag,
            dimensions,
            samples,
            dimension,
            hat_dimension,
            scale,
            operators,
            insertion_model,
            hatted_form,
            split_full_objects,
            antighost,
            mass_basis,
            coefficient_parameters,
            bases,
            index_layout,
        } = self;
        serde_json::json!({
            "name": name,
            "native_colour": format!("{native_colour:?}"),
            "substitutions": substitutions.iter().map(|(n, r)| (n.clone(), r.to_string())).collect::<Vec<_>>(),
            "max_loop_order": max_loop_order,
            "orders": format!("{orders:?}"),
            "regulator": regulator,
            "tag": tag,
            "dimensions": dimensions,
            "samples": samples,
            "dimension": dimension,
            "hat_dimension": hat_dimension,
            "scale": scale,
            "operators": operators.iter().map(|(n, j)| (n.clone(), j.dumps(None, false))).collect::<Vec<_>>(),
            "insertion_model": insertion_model,
            "hatted_form": hatted_form,
            "split_full_objects": split_full_objects,
            "antighost": antighost.as_ref().map(|a| a.identity()),
            "mass_basis": mass_basis.as_ref().map(|MassBasis { diagonal, mixed }| serde_json::json!({"diagonal": diagonal, "mixed": mixed})),
            "coefficient_parameters": coefficient_parameters,
            "bases": bases.as_ref().map(|b| b.iter().map(|(g, basis)| (g.to_string(), basis_canonical(basis))).collect::<BTreeMap<_, _>>()),
            "index_layout": index_layout.as_ref().map(|index_rules::IndexLayout { declared }| declared.iter().cloned().collect::<Vec<_>>()),
        })
    }

    /// The options of the oracle's `counterterm_model`: Feynman gauge (the
    /// gauge parameter set to 1 when it is a parameter).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let o = feynkit_renorm::writer::WriterOptions::feynman_gauge(&model);
    /// assert_eq!(o.substitutions[0].0, "xi");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn feynman_gauge(model: &Model) -> Self {
        let mut o = Self::default();
        if let GaugeParameter::Parameter(name) = &model.spec().gauge_fixing {
            o.substitutions.push((name.clone(), Rational::from(1)));
        }
        o
    }

    /// [`Self::feynman_gauge`] in the coupling form (`coefficient_parameters =
    /// false`): the form of the committed `models/generated` files.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(!feynkit_renorm::writer::WriterOptions::couplings(&model).coefficient_parameters);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn couplings(model: &Model) -> Self {
        let mut o = Self::feynman_gauge(model);
        o.coefficient_parameters = false;
        o
    }
}

/// The `field_kind` of a particle in format 2: the ONE place where the kind is
/// decided (a BRST source is `"brst_source"`, which makes it external-only in
/// the generator of `origin/bmhv`; a later kind for external-only fields that
/// are not sources is a change of this function only).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// assert_eq!(feynkit_renorm::writer::field_kind(f.field("src_Q")?), "brst_source");
/// assert_eq!(feynkit_renorm::writer::field_kind(f.field("agh_G")?), "antighost");
/// assert_eq!(feynkit_renorm::writer::field_kind(f.field("Qbar")?), "field");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn field_kind(info: &FieldInfo) -> &'static str {
    match info.kind {
        FieldKind::Gauge
        | FieldKind::Fermion
        | FieldKind::FermionBar
        | FieldKind::Scalar
        | FieldKind::ScalarConj => "field",
        FieldKind::Ghost => "ghost",
        FieldKind::Antighost => "antighost",
        FieldKind::Auxiliary => "auxiliary",
        FieldKind::Source => "brst_source",
    }
}

/// An all-order basis by its content, canonical (exhaustive over its fields and its elements' fields: a field
/// added to either and not named here does not compile), as the sha256 of that text.
fn basis_canonical(b: &crate::bases::AllOrderBasis) -> String {
    let crate::bases::AllOrderBasis {
        ghost_number,
        hermitian,
        elements,
        pinned,
        forms,
        // the counts the elements were checked against: they follow from the model, the order and the forms
        targets: _,
    } = b;
    let elements: Vec<serde_json::Value> = elements
        .iter()
        .map(|e| {
            let crate::bases::AllOrderElement {
                name,
                digest,
                functional,
                leg_class,
                classes,
                sterile,
                form,
                degree,
                kind,
                hermiticity,
                flavour_legs,
                flavour,
            } = e;
            let mut canonical = serde_json::json!([
                name,
                digest,
                functional.density().expression().to_canonical_string(),
                leg_class,
                classes,
                sterile,
                form.to_string(),
                degree,
                kind,
                hermiticity,
                flavour_legs
            ]);
            // An element of a flavoured basis adds its structure (the print form of the word, as
            // `manifest_text`); none without flavour, so a numeric basis's text is unchanged
            if let (Some(s), Some(a)) = (flavour, canonical.as_array_mut()) {
                a.push(serde_json::Value::String(s.to_string()));
            }
            canonical
        })
        .collect();
    let mut canonical = serde_json::json!([ghost_number, hermitian, pinned, elements]);
    // a basis with a form left out says so; the text of a full one is unchanged
    if *forms != crate::bases::BasisForms::All
        && let Some(a) = canonical.as_array_mut()
    {
        a.push(serde_json::json!({"forms": forms.as_str()}));
    }
    crate::certificate::sha256_hex(canonical.to_string().as_bytes())
}

/// An entry in every field, canonical (exhaustive: a field added to [`StoreEntry`] and not named here does not
/// compile).
fn entry_canonical(e: &StoreEntry) -> serde_json::Value {
    let StoreEntry {
        name,
        loop_order,
        role,
        laurent,
        description,
        bookkeeping,
        vertex,
        coefficients,
    } = e;
    serde_json::json!({
        "name": name,
        "loop_order": loop_order,
        "role": format!("{role:?}"),
        "laurent": laurent
            .iter()
            .map(|(k, f)| serde_json::json!([format!("{k:?}"), f.density().expression().to_canonical_string()]))
            .collect::<Vec<_>>(),
        "description": description,
        "bookkeeping": format!("{bookkeeping:?}"),
        "vertex": vertex,
        "coefficients": coefficients
            .as_ref()
            .map(|c| c.iter().map(|(k, m)| serde_json::json!([format!("{k:?}"), m])).collect::<Vec<_>>()),
    })
}

/// The composition digest a writing of `store` with `options` is bound to (the scope of its records, its
/// invocation's `input_sha256`), computed without writing ([`insertion_model`] writes with its own options: the
/// insertion flag and name set).
///
/// # Errors
///
/// The writer's refusals of the inputs; a store whose text is refused (an entry outside the store's window).
pub fn composition_sha256(
    model: &Model,
    store: &OrderStore,
    options: &WriterOptions,
) -> Result<String, WriterError> {
    Writer::new(model, store, options)?.composition()
}

// ------------------------------------------------------------------------------------------ the written model

/// A written model: the document and what it was written from.
#[derive(Clone, Debug)]
pub struct WrittenModel {
    /// The JSON document (format version 2).
    pub document: Json,
    /// The entries as written (after the hatted form and the antighost
    /// images), by name: the reference for checks of the file.
    pub written: Vec<StoreEntry>,
    /// The pending index-model data of an index layout ([`index_rules::finish`]).
    pub index: Option<index_rules::IndexPending>,
    /// The writer's decisions VERIFIED: every group-zero, non-zero, declared-product and coordinate decision of
    /// this writing, bound to the composition, the layout and the emitted document.
    pub certificate: WriterCertificate,
}

/// The writer's decisions verified by the consumer's gate at the end of the writing.
#[derive(Clone, Debug)]
pub struct WriterCertificate {
    /// The records of the decisions (the one writer, `crate::certificate`).
    pub records: Vec<crate::certificate::Certificate>,
    /// What the gate found.
    pub report: crate::certificate::GateReport,
    /// The invocation record: input = the composition and layout (sha256), candidates, survivors, result = the
    /// emitted document's sha256, the records' number and sha256, the producers' fields.
    pub invocation: crate::certificate::Invocation,
}

impl WrittenModel {
    /// The file text (`json.dumps(indent=1, ensure_ascii=False)`, as the oracle
    /// writes model files).
    pub fn json_text(&self) -> String {
        self.document.dumps(Some(1), false)
    }

    /// The sha256 (hexadecimal) of [`Self::json_text`]: the identity of the
    /// file in the run's manifest.
    pub fn sha256(&self) -> String {
        Sha256::digest(self.json_text().as_bytes())
            .iter()
            .fold(String::new(), |mut s, b| {
                let _ = write!(s, "{b:02x}");
                s
            })
    }

    /// The particle names, in file order (the order-`l+1` model keeps the
    /// order-`l` table as a prefix: compare with `starts_with`).
    pub fn particle_table(&self) -> Vec<String> {
        match self.document.get("particles") {
            Some(Json::Array(ps)) => ps
                .iter()
                .filter_map(|p| match p.get("name") {
                    Some(Json::Str(s)) => Some(s.clone()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        }
    }

    /// The form test: the document is its own minimal form
    /// ([`crate::rules_min`]: the pass changes nothing and keeps no rule), and
    /// no rule of an evanescent operator (role `breaking`, or bookkeeping B\*)
    /// has a `PSlash` (a full slash). Returns the number of Lorentz structures
    /// of those rules.
    pub fn check_hatted(&self) -> Result<usize, WriterError> {
        let again = crate::rules_min::minimise_document(&self.document)
            .map_err(|e| WriterError::Form(e.to_string()))?;
        if let Some((n, why)) = again.kept.first() {
            return Err(WriterError::Form(format!(
                "rule {n} is not in minimal form: {why}"
            )));
        }
        if again.document != self.document {
            return Err(WriterError::Form(
                "the rules are not in their minimal form".into(),
            ));
        }
        crate::rules_min::evanescent_structures(
            &self.document,
            &self
                .written
                .iter()
                .filter(|e| evanescent_entry(e))
                .map(|e| e.name.clone())
                .collect(),
        )
        .map_err(WriterError::Form)
    }
}

/// True for the BRST source of a gauge field whose factor has an antighost.
fn gauge_source(model: &Model, field: &str) -> bool {
    let table = model.fields();
    let Some(info) = table.get(field) else {
        return false;
    };
    let Some(of) = info.source_of.as_deref() else {
        return false;
    };
    table.get(of).is_some_and(|g| g.kind == FieldKind::Gauge)
        && table.get(&format!("agh_{of}")).is_some()
}

/// An entry the file carries in hatted form: role `breaking` or bookkeeping B\*.
fn evanescent_entry(entry: &StoreEntry) -> bool {
    entry.role == Role::Breaking || entry.bookkeeping == Bookkeeping::B
}

/// The renormalised model (physical file) of a store.
pub fn write_model(
    model: &Model,
    store: &OrderStore,
    options: &WriterOptions,
) -> Result<WrittenModel, WriterError> {
    Writer::new(model, store, options)?.run()
}

/// The store a model file is written from: the order loop's store of the orders below completed by the tree action
/// `S0`, the tree breaking `Delta1` and the `b_d` images `bd_deltaS<l>`, `bd_DeltaS<l>` of every lower order `l` (the
/// composition of the port's gate `tests/model_file.rs::full_store`, whose file equals the run's component model by
/// vertex value; [`crate::order_loop::insertion_store`] writes the order loop's smaller insertion model, without
/// `deltaS<l>` and `bd_*`). Moved here from `feynkit-multiplet-writer` so that the model admission of the order step
/// writes the same file; at order 1 it is that command's composition unchanged.
///
/// # Errors
///
/// A lower order without `deltaS<l>` or `DeltaS<l>`; the store's refusals.
pub fn full_store(m: &Model, lower: &OrderStore) -> Result<OrderStore, String> {
    use crate::brst::Brst;
    let e = |x: &dyn std::fmt::Display| x.to_string();
    let brst = Brst::new(m);
    let mut out = OrderStore::new(lower.model(), lower.target())
        .map_err(|x| e(&x))?
        .with_generations(lower.generations().map(str::to_owned));
    for b in lower.basis() {
        out.add_basis(b.clone(), m.fields()).map_err(|x| e(&x))?;
    }
    let tree = brst.action().map_err(|x| e(&x))?.clone();
    out.add(
        StoreEntry::new(
            "S0",
            0,
            Role::Tree,
            [((0u32, 0i32), tree)],
            "the model's tree action",
        )
        .map_err(|x| e(&x))?,
    )
    .map_err(|x| e(&x))?;
    let breaking = brst.breaking().map_err(|x| e(&x))?.clone();
    out.add(
        StoreEntry::new(
            "Delta1",
            0,
            Role::Breaking,
            [((0u32, 0i32), breaking)],
            "the model's tree breaking",
        )
        .map_err(|x| e(&x))?,
    )
    .map_err(|x| e(&x))?;
    for entry in lower.entries() {
        out.add(entry.clone()).map_err(|x| e(&x))?;
        if let Some(cs) = lower.remainder_classes().get(&entry.name) {
            out.record_classes(&entry.name, cs, m.fields())
                .map_err(|x| e(&x))?;
        }
        if let Some(n) = lower.restoring_normalisation(&entry.name) {
            out.set_restoring_normalisation(&entry.name, n.clone())
                .map_err(|x| e(&x))?;
        }
    }
    for img in bd_images_with(m, &brst, lower)? {
        out.add(img).map_err(|x| e(&x))?;
    }
    Ok(out)
}

/// The `b_d` images `bd_deltaS<l>`, `bd_DeltaS<l>` of every order `l` of `lower` that has a `deltaS<l>`, in the order
/// [`full_store`] adds them (bookkeeping A, role breaking): `bd.apply` on every coefficient, linear, without a
/// loop-factor strip and without `brst::prune` (no record). THE construction of the images, shared by [`full_store`]
/// and the direct composition (`direct_closing::composition`); extracted verbatim from `full_store`, whose bytes it
/// keeps.
///
/// # Errors
///
/// A store without `deltaS<l>`; a lower order without `deltaS<l>` or `DeltaS<l>`; the store's refusals.
pub fn bd_images(m: &Model, lower: &OrderStore) -> Result<Vec<StoreEntry>, String> {
    bd_images_with(m, &crate::brst::Brst::new(m), lower)
}

fn bd_images_with(m: &Model, brst: &crate::brst::Brst, lower: &OrderStore) -> Result<Vec<StoreEntry>, String> {
    let e = |x: &dyn std::fmt::Display| x.to_string();
    let mut out = Vec::new();
    let bd = brst.b_d().map_err(|x| e(&x))?;
    let orders: BTreeSet<u32> = lower
        .entries()
        .iter()
        .filter(|x| x.name.starts_with("deltaS") && !x.name.ends_with("_eta"))
        .map(|x| x.loop_order)
        .collect();
    if orders.is_empty() {
        return Err("the store has no deltaS<l> (no lower order to complete; refused)".into());
    }
    for l in orders {
        for src in [format!("deltaS{l}"), format!("DeltaS{l}")] {
            let entry = lower
                .entry(&src)
                .ok_or_else(|| format!("the store has no {src}"))?;
            let mut keys: Vec<((u32, i32), LocalFunctional)> = Vec::new();
            for (k, f) in &entry.laurent {
                let image = bd.apply(m.fields(), f.density()).map_err(|x| e(&x))?;
                keys.push((*k, LocalFunctional::integrate(image).map_err(|x| e(&x))?));
            }
            let mut img = StoreEntry::new(
                &format!("bd_{src}"),
                l,
                Role::Breaking,
                keys,
                "b_d of its source",
            )
            .map_err(|x| e(&x))?;
            img.bookkeeping = Bookkeeping::A;
            out.push(img);
        }
    }
    Ok(out)
}

/// The insertion model of a store: [`write_model`] with
/// `insertion_model = true` (the remainders written as their own operators),
/// named `<name>_bstar_insertions`.
pub fn insertion_model(
    model: &Model,
    store: &OrderStore,
    options: &WriterOptions,
) -> Result<WrittenModel, WriterError> {
    let mut o = options.clone();
    o.insertion_model = true;
    o.name = Some(
        options
            .name
            .clone()
            .unwrap_or_else(|| format!("{}_bmhv", model.name()))
            + "_bstar_insertions",
    );
    Writer::new(model, store, &o)?.run()
}

/// The third prime of the writer's group values ([`Writer::group_only_values`]):
/// `find(2^29 + 2^18, STANDARD_SQUARES)`, below every prime of
/// [`crate::exact::PrimeSequence::standard`] (which starts at the two standard
/// primes and continues from `2^30 + 2^25`), used by no other code of the crate.
///
/// # Examples
///
/// ```
/// let p = feynkit_renorm::writer::confirmation_field().p();
/// assert!(p > (1 << 29) && p < (1 << 30));
/// assert_ne!(p, feynkit_renorm::exact::PrimeField::second().p());
/// ```
pub fn confirmation_field() -> PrimeField {
    PrimeField::find((1 << 29) + (1 << 18), &crate::exact::STANDARD_SQUARES)
}

// ------------------------------------------------------------------------------------------ symbols

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SymKind {
    Coupling,
    Parameter,
    GaugeParameter,
    Regulator,
    Constant,
    /// A writer symbol of the flavour layer (matrix entries, mass basis, mixing).
    Flavour,
}

#[derive(Clone, Debug)]
struct SymRecord {
    ufo: String,
    kind: SymKind,
    reference: String,
    order: Option<String>,
    /// Several coupling orders (a coefficient part of the parameter form).
    orders: Vec<(String, i64)>,
}

static ASSEMBLY_EPS: std::sync::LazyLock<Symbol> =
    std::sync::LazyLock::new(|| symbol!("feynkit_renorm_writer::eps"));
static PSLASH: std::sync::LazyLock<Symbol> =
    std::sync::LazyLock::new(|| symbol!("feynkit_renorm_writer::PSlash"));
static K2: std::sync::LazyLock<Symbol> =
    std::sync::LazyLock::new(|| symbol!("feynkit_renorm_writer::k2"));

/// The regulator while couplings are assembled.
fn eps() -> Symbol {
    *ASSEMBLY_EPS
}

// ------------------------------------------------------------------------------------------ numbers and scalars

/// `(re, im)` of an exact number atom.
fn complex_rational(view: AtomView) -> Option<(Rational, Rational)> {
    let AtomView::Num(n) = view else {
        return None;
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(a, b, c, d) => {
            Some((Rational::from((a, b)), Rational::from((c, d))))
        }
        CoefficientView::Large(re, im) => Some((re.to_rat(), im.to_rat())),
        _ => None,
    }
}

/// Python's `str(Fraction)`: `3/7`, `-2`, `0`.
fn rat_text(q: &Rational) -> String {
    let (n, d) = (q.numerator(), q.denominator());
    if d == 1i64 {
        format!("{n}")
    } else {
        format!("{n}/{d}")
    }
}

/// The oracle's `_number`: `(re)`, `(im)*1i` or `((re)+(im)*1i)`.
fn number_text(re: &Rational, im: &Rational) -> String {
    let (r, i) = (rat_text(re), rat_text(im));
    if im.is_zero() {
        format!("({r})")
    } else if re.is_zero() {
        format!("({i})*{I_TEXT}")
    } else {
        format!("(({r})+({i})*{I_TEXT})")
    }
}

/// The oracle's `_scalar_string` with `canonical = True`: numbers, symbols of
/// the table, sums (terms sorted by text), products (numbers first, then by
/// text), powers with a numeric exponent.
fn scalar_string(
    expr: AtomView,
    table: &HashMap<Symbol, SymRecord>,
) -> Result<String, WriterError> {
    Ok(match expr {
        AtomView::Num(_) => {
            let (re, im) = complex_rational(expr)
                .ok_or_else(|| WriterError::Unsupported(format!("number {expr}")))?;
            number_text(&re, &im)
        }
        AtomView::Var(v) => {
            let s = v.get_symbol();
            table.get(&s).map(|r| r.ufo.clone()).ok_or_else(|| {
                WriterError::Unsupported(format!("symbol {} has no UFO name", s.get_name()))
            })?
        }
        AtomView::Add(a) => {
            let mut terms: Vec<String> = a
                .iter()
                .map(|t| scalar_string(t, table))
                .collect::<Result<_, _>>()?;
            terms.sort();
            format!("({})", terms.join("+"))
        }
        AtomView::Mul(m) => {
            let mut factors: Vec<(bool, String)> = m
                .iter()
                .map(|f| Ok((!matches!(f, AtomView::Num(_)), scalar_string(f, table)?)))
                .collect::<Result<_, WriterError>>()?;
            factors.sort();
            factors
                .into_iter()
                .map(|(_, t)| t)
                .collect::<Vec<_>>()
                .join("*")
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            let (re, im) = complex_rational(e)
                .filter(|(_, im)| im.is_zero())
                .ok_or_else(|| WriterError::Unsupported(format!("symbolic exponent in {expr}")))?;
            debug_assert!(im.is_zero());
            format!("({})^({})", scalar_string(b, table)?, rat_text(&re))
        }
        AtomView::Fun(_) => {
            return Err(WriterError::Unsupported(format!(
                "cannot write {expr} in a coupling"
            )));
        }
    })
}

/// The factors of a product (or the atom itself).
fn factors_of(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Mul(m) => m.iter().collect(),
        v => vec![v],
    }
}

/// The terms of a sum (none for zero).
fn terms_of(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Add(a) => a.iter().collect(),
        AtomView::Num(n) if n.is_zero() => Vec::new(),
        v => vec![v],
    }
}

/// `{k: c_k}` of a Laurent polynomial in the assembly regulator.
fn laurent(expr: &Atom) -> BTreeMap<i64, Atom> {
    let e = eps();
    let expanded = expr.expand();
    let mut out: BTreeMap<i64, Atom> = BTreeMap::new();
    for term in terms_of(expanded.as_view()) {
        let mut k = 0i64;
        for fa in factors_of(term) {
            match fa {
                AtomView::Var(v) if v.get_symbol() == e => k = 1,
                AtomView::Pow(p) => {
                    let (b, x) = p.get_base_exp();
                    if matches!(b, AtomView::Var(v) if v.get_symbol() == e)
                        && let Some((re, _)) = complex_rational(x)
                    {
                        k = re.numerator().to_i64().unwrap_or(0);
                    }
                }
                _ => {}
            }
        }
        let c = (term.to_owned() / Atom::var(e).pow(Atom::num(k))).expand();
        let slot = out.entry(k).or_default();
        *slot = &*slot + &c;
    }
    out.into_iter()
        .map(|(k, c)| (k, c.expand()))
        .filter(|(_, c)| !c.is_zero())
        .collect()
}

/// The coupling orders of a scalar (product of powers of symbols).
fn orders_of(scalar: AtomView, table: &HashMap<Symbol, SymRecord>) -> BTreeMap<String, i64> {
    let mut out = BTreeMap::new();
    for fa in factors_of(scalar) {
        let (base, n) = match fa {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                (
                    b,
                    complex_rational(e)
                        .and_then(|(re, _)| re.numerator().to_i64())
                        .unwrap_or(1),
                )
            }
            v => (v, 1),
        };
        if let AtomView::Var(v) = base
            && let Some(r) = table.get(&v.get_symbol())
        {
            if let Some(o) = &r.order {
                *out.entry(o.clone()).or_insert(0) += n;
            }
            for (o, m) in &r.orders {
                *out.entry(o.clone()).or_insert(0) += m * n;
            }
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ printing structures

/// The oracle's `_Printer`: UFO strings of Lorentz and colour structures.
struct Printer<'a> {
    index: &'a HashMap<String, String>,
    colour: bool,
    propagator: bool,
    dummies: HashMap<String, String>,
    count: usize,
    /// The indices each head of the writer head table marks, row by row ([`heads::WRITER_HEADS`] order).
    marks: Vec<Vec<String>>,
    sign: i64,
}

type Piece = (String, Vec<String>, Vec<String>);

impl<'a> Printer<'a> {
    fn new(index: &'a HashMap<String, String>, colour: bool, propagator: bool) -> Self {
        Self {
            index,
            colour,
            propagator,
            dummies: HashMap::new(),
            count: 0,
            marks: vec![Vec::new(); heads::WRITER_HEADS.len()],
            sign: 1,
        }
    }

    fn dummy(&mut self, key: Option<String>) -> String {
        self.count += 1;
        let n = self.count;
        let tok = if self.colour {
            format!("-{n}")
        } else {
            format!("dummy({n})")
        };
        self.dummies
            .insert(key.unwrap_or_else(|| format!("#{n}")), tok.clone());
        tok
    }

    fn label(&mut self, lab: AtomView) -> String {
        let key = lab.to_canonical_string();
        if let Some(i) = self.index.get(&key) {
            return i.clone();
        }
        if let Some(d) = self.dummies.get(&key) {
            return d.clone();
        }
        self.dummy(Some(key))
    }

    /// Marks the indices `ix` by the head `head` of the writer head table (its ruled name; `None`: the full space,
    /// no mark). A marker the table does not hold is refused at emission, `WriterHeadNotInTable` by name. An index
    /// another row marks already is refused, `Unsupported` naming the index and both rows: a barred slot contracted
    /// with a hatted one is a term that vanishes, which the simplifier removes before anything is written; one that
    /// reaches the printer is never written with a single row's spelling.
    fn mark(&mut self, head: Option<&str>, ix: &[String]) -> Result<(), WriterError> {
        let Some(name) = head else {
            return Ok(());
        };
        let (r, _) = heads::row(name)?;
        for x in ix {
            if let Some(other) = heads::WRITER_HEADS
                .iter()
                .zip(&self.marks)
                .enumerate()
                .find_map(|(o, (h, m))| (o != r && m.contains(x)).then_some(h.name))
            {
                return Err(WriterError::Unsupported(format!(
                    "the index {x} is marked by both {other} and {name}: a barred slot contracted with a hatted \
                     one (such a term vanishes and is never written)"
                )));
            }
            if !self.marks[r].contains(x) {
                self.marks[r].push(x.clone());
            }
        }
        Ok(())
    }

    /// Whether some index is marked by the head `name` of the writer head table.
    fn marked(&self, name: &str) -> Result<bool, WriterError> {
        Ok(!self.marks[heads::row(name)?.0].is_empty())
    }

    fn pieces(&mut self, fa: AtomView) -> Result<Vec<Piece>, WriterError> {
        let h = heads();
        let AtomView::Fun(f) = fa else {
            return Err(WriterError::Unsupported(format!("structure factor {fa}")));
        };
        let s = f.get_symbol();
        let args: Vec<AtomView> = f.iter().collect();
        let piece = |h: &str, ix: Vec<String>, extra: Vec<String>| (h.to_owned(), ix, extra);
        if self.colour {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            return Ok(vec![if s == h.t {
                piece(
                    "T",
                    vec![ix[0].clone(), ix[2].clone(), ix[1].clone()],
                    vec![],
                )
            } else if s == h.f {
                // the transposed generators: the package's f is minus the reader's
                piece(
                    "f",
                    vec![ix[0].clone(), ix[2].clone(), ix[1].clone()],
                    vec![],
                )
            } else if s == h.dsym {
                piece("d", ix, vec![])
            } else if s == h.delta {
                piece("Identity", ix, vec![])
            } else {
                return Err(WriterError::Unsupported(format!(
                    "colour head {}",
                    s.get_name()
                )));
            }]);
        }
        let small = |a: AtomView| -> Result<i64, WriterError> {
            complex_rational(a)
                .and_then(|(re, _)| re.numerator().to_i64())
                .ok_or_else(|| WriterError::Unsupported(format!("momentum number {a}")))
        };
        // the ruled name of the head that marks the indices of `s` (writer head table, `heads::WRITER_HEADS`)
        let kind_of = |s: Symbol| -> Option<&'static str> {
            if s == h.gbar || s == h.gammabar || s == h.spbar {
                Some(heads::BAR)
            } else if s == h.ghat || s == h.gammahat || s == h.sphat {
                Some(heads::HAT)
            } else {
                None
            }
        };
        if s == h.p {
            let k = small(args[0])?;
            let mu = self.label(args[1]);
            return Ok(vec![piece(
                "P",
                vec![mu],
                if self.propagator {
                    vec![]
                } else {
                    vec![k.to_string()]
                },
            )]);
        }
        if s == h.sp || s == h.spbar || s == h.sphat {
            let k = small(args[0])?;
            let l = small(args[1])?;
            if k == l && !self.propagator {
                let (d1, d2) = (self.dummy(None), self.dummy(None));
                self.mark(kind_of(s), &[d1.clone(), d2.clone()])?;
                return Ok(vec![
                    piece("Metric", vec![d1.clone(), d2.clone()], vec![]),
                    piece("P", vec![d1], vec![k.to_string()]),
                    piece("P", vec![d2], vec![l.to_string()]),
                ]);
            }
            let d = self.dummy(None);
            self.mark(kind_of(s), std::slice::from_ref(&d))?;
            let extra = |x: i64| {
                if self.propagator {
                    vec![]
                } else {
                    vec![x.to_string()]
                }
            };
            return Ok(vec![
                piece("P", vec![d.clone()], extra(k)),
                piece("P", vec![d], extra(l)),
            ]);
        }
        if s == h.g || s == h.gbar || s == h.ghat {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            self.mark(kind_of(s), &ix)?;
            return Ok(vec![piece("Metric", ix, vec![])]);
        }
        if s == h.gamma || s == h.gammabar || s == h.gammahat {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            self.mark(kind_of(s), &ix[..1])?;
            return Ok(vec![piece("Gamma", ix, vec![])]);
        }
        if s == *PSLASH {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            return Ok(vec![piece("PSlash", ix, vec![])]);
        }
        let simple = if s == h.gamma5 {
            Some("Gamma5")
        } else if s == h.pl {
            Some("ProjM")
        } else if s == h.pr {
            Some("ProjP")
        } else {
            None
        };
        if let Some(name) = simple {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            return Ok(vec![piece(name, ix, vec![])]);
        }
        if s == h.delta {
            let spinor = label_kind(args[0]) == Some(LabelKind::Spinor);
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            return Ok(vec![piece(
                if spinor { "Identity" } else { "Metric" },
                ix,
                vec![],
            )]);
        }
        if s == h.eps {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            self.mark(Some(heads::BAR), &ix)?;
            // eps = file_sign * Epsilon (file_sign^2 = 1): THE function of the convention
            self.sign *= feynkit_model::levi_civita::file_sign();
            return Ok(vec![piece("Epsilon", ix, vec![])]);
        }
        Err(WriterError::Unsupported(format!(
            "Lorentz head {}",
            s.get_name()
        )))
    }

    /// The v2 text of `pieces`: a marked index is wrapped in the spelling of the table row that marks it (one row at
    /// most: [`Printer::mark`] refuses an index of two rows).
    fn render(&self, pieces: &[Piece]) -> String {
        let arg = |x: &String| -> String {
            heads::WRITER_HEADS
                .iter()
                .zip(&self.marks)
                .find(|(_, m)| m.contains(x))
                .map_or_else(|| x.clone(), |(h, _)| format!("{}({x})", h.spelling))
        };
        let out: Vec<String> = pieces
            .iter()
            .map(|(h, ix, extra)| {
                let mut a: Vec<String> = ix.iter().map(arg).collect();
                a.extend(extra.iter().cloned());
                format!("{h}({})", a.join(","))
            })
            .collect();
        if out.is_empty() {
            "1".to_owned()
        } else {
            out.join("*")
        }
    }
}

/// The factors of a product term with positive integer powers of function
/// heads written out (the oracle's `_factor_list`).
fn factor_list(term: AtomView) -> Result<Vec<Atom>, WriterError> {
    let mut out = Vec::new();
    for fa in factors_of(term) {
        if let AtomView::Pow(p) = fa {
            let (b, e) = p.get_base_exp();
            if matches!(b, AtomView::Fun(_)) {
                let n = complex_rational(e)
                    .and_then(|(re, _)| re.numerator().to_i64())
                    .filter(|&n| n >= 1)
                    .ok_or_else(|| {
                        WriterError::Unsupported(format!("power of a tensor head: {fa}"))
                    })?;
                for _ in 0..n {
                    out.push(b.to_owned());
                }
                continue;
            }
        }
        out.push(fa.to_owned());
    }
    Ok(out)
}

/// One product term split as the oracle's `_split_term` does.
struct Term {
    flavour: Atom,
    number: Atom,
    scalar: Atom,
    group: Atom,
    /// The factors of the declared factors of an index layout.
    declared: Vec<Atom>,
    colour: Vec<Atom>,
    lorentz: Vec<Atom>,
}

// ------------------------------------------------------------------------------------------ layout

/// Component slots, native colour, conjugation and names of the written fields.
struct Layout {
    native: Option<String>,
    expanded: HashMap<String, Vec<usize>>,
    dims: HashMap<String, Vec<usize>>,
    partner: BTreeMap<String, String>,
    particle_side: HashMap<String, bool>,
    flavoured: HashMap<String, bool>,
}

impl Layout {
    fn components(&self, name: &str) -> Vec<Vec<usize>> {
        let mut out = vec![Vec::new()];
        for &n in &self.dims[name] {
            out = out
                .into_iter()
                .flat_map(|c| {
                    (0..n).map(move |x| {
                        let mut c = c.clone();
                        c.push(x);
                        c
                    })
                })
                .collect();
        }
        out
    }

    fn particle_name(&self, name: &str, comps: &[usize]) -> String {
        let base = if self.particle_side[name] {
            name
        } else {
            self.partner[name].as_str()
        };
        let group = if self.flavoured[name] {
            comps.len() - 1
        } else {
            comps.len()
        };
        let mut suffix = String::new();
        if self.dims[name][..group].iter().any(|&n| n >= 10) {
            for c in &comps[..group] {
                let _ = write!(suffix, "_{}", c + 1);
            }
        } else {
            for c in &comps[..group] {
                let _ = write!(suffix, "{}", c + 1);
            }
        }
        for c in &comps[group..] {
            let _ = write!(suffix, "_{}", c + 1);
        }
        let out = format!("{base}{suffix}");
        if self.particle_side[name] || self.partner[name] == name {
            out
        } else {
            out + "~"
        }
    }
}

fn is_particle_side(table: &FieldTable, info: &FieldInfo) -> bool {
    if info.is_source() {
        let Some(of) = info.source_of.as_deref().and_then(|x| table.get(x)) else {
            return false;
        };
        return !is_particle_side(table, of);
    }
    matches!(
        info.kind,
        FieldKind::Gauge | FieldKind::Fermion | FieldKind::Ghost | FieldKind::Scalar
    )
}

fn conjugate_kinds(a: FieldKind, b: FieldKind) -> bool {
    let pairs = [
        (FieldKind::Fermion, FieldKind::FermionBar),
        (FieldKind::Ghost, FieldKind::Antighost),
        (FieldKind::Scalar, FieldKind::ScalarConj),
    ];
    pairs
        .iter()
        .any(|&(x, y)| (a, b) == (x, y) || (a, b) == (y, x))
}

fn spin(info: &FieldInfo) -> Result<i64, WriterError> {
    if matches!(info.kind, FieldKind::Ghost | FieldKind::Antighost) {
        return Ok(-1);
    }
    let lorentz = info.slots.iter().any(|s| s.space == Space::Lorentz);
    let spinor = info.slots.iter().any(|s| s.space == Space::Spinor);
    if lorentz && spinor {
        return Err(WriterError::Unsupported(format!(
            "{}: a vector-spinor field",
            info.name
        )));
    }
    Ok(if lorentz {
        3
    } else if spinor {
        2
    } else {
        1
    })
}

fn colour_code(info: &FieldInfo, native: Option<&str>) -> i64 {
    for s in &info.slots {
        if s.factor.is_some() && s.factor.as_deref() == native {
            return match s.rep.as_ref().map(|r| r.to_string()).as_deref() {
                Some("F") => 3,
                Some("Fbar") => -3,
                Some("A") => 8,
                _ => 1,
            };
        }
    }
    1
}

// ------------------------------------------------------------------------------------------ the writer

/// One cell `((colour, Lorentz name), coupling value)` of a rule.
type Cell = ((String, String), Atom);

/// Coupling orders of a rule, sorted by name.
type Orders = Vec<(String, i64)>;

/// The entries `(V_ij, conj(V_ij))` of a mixing matrix.
type Mixing = HashMap<(usize, usize), (Atom, Atom)>;

/// The value of a coupling under assembly, by (orders, colour, Lorentz name).
type Accumulator = Vec<((Vec<(String, i64)>, String, String), Atom)>;

/// The standard pair: the first two fields of [`crate::exact::decision_fields`],
/// the primes of the writer's reconstructions (group values, exact coordinates).
const STANDARD_PAIR: usize = 2;

/// The writer's group tables: per field of [`crate::exact::decision_fields`], in
/// its order, the field and its evaluators in the plus and the minus embedding.
type GroupTables = Vec<(PrimeField, GroupEvaluator, GroupEvaluator)>;

/// [`GroupTables`] of a model.
fn decision_groups(model: &Model) -> Result<GroupTables, WriterError> {
    let mut groups = Vec::new();
    for field in crate::exact::decision_fields().iter().map(|df| df.field.clone()) {
        let plus = GroupEvaluator::for_model(model, field.clone(), ISign::Plus)?;
        let minus = GroupEvaluator::for_model(model, field.clone(), ISign::Minus)?;
        groups.push((field, plus, minus));
    }
    Ok(groups)
}

/// The group-zero decision of the writer ([`Writer::group_zero`]) on its tables (plus embedding), by
/// [`crate::exact::decide_in_fields`]: zero only if zero in every field of [`crate::exact::decision_fields`], a
/// disagreement refused by name; not zero in the first field is final.
///
/// The value is split ONCE (the expansion and the split do not depend on the field)
/// and every group product's array is memoised per field in `memos` (one memo per
/// field of `groups`, in its order): the same decision at a fraction of the cost.
///
/// AT ITS BOUNDARY (`WriterGroupZero`): the decision is recorded under `identity` with `operand` by the one
/// writer (`crate::certificate::certify_in_fields`) while the writer's scope records.
fn group_zero_in(
    groups: &[(PrimeField, GroupEvaluator, GroupEvaluator)],
    memos: &mut [crate::groups::explicit::GroupMemo],
    value: &Atom,
    group_labels: &[Atom],
    identity: crate::certificate::Identity,
    operand: Option<crate::certificate::Operand>,
) -> Result<bool, WriterError> {
    let split = crate::groups::explicit::split_modulo_group(value, group_labels)?;
    crate::certificate::certify_in_fields(
        identity,
        "the value vanishes by the Lie algebra",
        crate::certificate::Disposition::Discarded,
        crate::certificate::Disposition::Kept,
        operand,
        &[],
        "the group tables of each field, plus embedding",
        |g, _| Ok(groups[g].1.vanishes_split(&split, &mut memos[g])?),
        WriterError::Fields,
    )
}

/// One product minus its expansion in the chosen directions, in field `g` of the writer's groups (both embeddings of
/// `i`: `x = re + i im` is `re + s im` in the plus and `re - s im` in the minus embedding, `s = field.i()`): true when
/// every component vanishes (`WriterCoordinates`).
fn expansion_vanishes(
    field: &PrimeField,
    g: usize,
    product: &IndexProduct,
    chosen: &[usize],
    used: &[usize],
    prods: &[IndexProduct],
    row: &[crate::index_model::Qi],
) -> Result<bool, WriterError> {
    let err = |e: crate::exact::ExactError| WriterError::Form(format!("WriterCoordinates: {e}"));
    let s = field.i().map_err(err)?;
    for minus in [false, true] {
        let coeffs: Vec<u64> = row
            .iter()
            .map(|x| -> Result<u64, WriterError> {
                let re = field.rational(&x.re).map_err(err)?;
                let im = field.mul(field.rational(&x.im).map_err(err)?, s);
                Ok(if minus {
                    field.sub(re, im)
                } else {
                    field.add(re, im)
                })
            })
            .collect::<Result<_, _>>()?;
        fn pick(p: &IndexProduct, g: usize, minus: bool) -> &[u64] {
            if minus {
                &p.values[g].1
            } else {
                &p.values[g].0
            }
        }
        let lhs = pick(product, g, minus);
        for (comp, &want) in lhs.iter().enumerate() {
            let mut got = 0u64;
            for (k, &c) in chosen.iter().enumerate() {
                let v = pick(&prods[used[c]], g, minus)[comp];
                got = field.add(got, field.mul(coeffs[k], v));
            }
            if got != want {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The writer's certificate ledger: the obligations enumerated BEFORE each decision, with the digest of each
/// candidate's operand (the consumer's replay), the candidates present in the output, the scope of the records.
#[derive(Default)]
struct Ledger {
    scope: String,
    obligations: Vec<crate::certificate::Identity>,
    operands: HashMap<crate::certificate::Identity, String>,
    kept: Vec<crate::certificate::Identity>,
}

/// A declared product of a vertex class (index layout): canonical bytes,
/// canonical network, exact values at every component of the declared slots.
struct IndexProduct {
    bytes: Vec<u8>,
    network: crate::index_model::ExplicitNetwork,
    /// Per field of [`crate::exact::decision_fields`], in its order: the values in
    /// both embeddings of `i` (the first two, the standard pair, are the input of
    /// the exact coordinates; all four decide zero and the imaginary directions).
    values: Vec<(Vec<u64>, Vec<u64>)>,
}

struct Writer<'m> {
    model: &'m Model,
    store: &'m OrderStore,
    options: &'m WriterOptions,
    table: HashMap<Symbol, SymRecord>,
    table_order: Vec<Symbol>,
    subs: Vec<(Atom, Atom)>,
    entries: Vec<StoreEntry>,
    auxiliary: Vec<StoreEntry>,
    native: Option<String>,
    layout: Option<Layout>,
    lorentz: Vec<(String, Json)>,
    lorentz_index: HashMap<(String, Vec<i64>), String>,
    couplings: Vec<Json>,
    coupling_index: HashMap<(String, Vec<(String, i64)>), String>,
    vertices: Vec<Json>,
    reverse_vertices: Vec<(String, Json)>,
    /// The EXPECTED cells per (entry, particles, orders): (colour, Lorentz structure name before the
    /// minimisation, value expanded), from the contributions recorded on their own ([`Self::expect`]).
    expected: ExpectedCells,
    /// The rule emitted for each (entry, particles, orders) group, by name (its address in the final document).
    vertex_names: BTreeMap<(String, Vec<String>, Orders), String>,
    reverse_particles: Vec<(String, Json)>,
    reverse_propagators: Vec<(String, Json)>,
    used_orders: BTreeSet<String>,
    mass_squared: HashMap<String, String>,
    /// (index of the field in [`crate::exact::decision_fields`], fingerprinter) per field and dimension
    fps: Vec<(usize, Fingerprinter<'m>)>,
    /// The group tables (plus and minus embedding) per field of
    /// [`crate::exact::decision_fields`], in its order: the first two (the
    /// standard pair, [`STANDARD_PAIR`]) reconstruct group values and exact
    /// coordinates; all of them decide zero.
    groups: Vec<(PrimeField, GroupEvaluator, GroupEvaluator)>,
    /// One memo of group products per field of `groups` ([`group_zero_in`]).
    group_memos: std::cell::RefCell<Vec<crate::groups::explicit::GroupMemo>>,
    /// The third prime of the group values' confirmation ([`Self::group_only_values`]).
    confirm: (PrimeField, GroupEvaluator, GroupEvaluator),
    pi_value: u64,
    antighost_images: Vec<(String, Json)>,
    flavour: FlavourParams,
    simp: crate::groups::builders::Simplifier,
    form: Option<params::ParamForm>,
    /// The index layout: its skeleton block, the declarations and the registry of directions.
    index: Option<(
        index_rules::IndexPending,
        crate::index_model::canon::Declarations,
    )>,
    index_ids: HashMap<Vec<u8>, usize>,
    /// The certificate ledger of this writing.
    ledger: std::cell::RefCell<Ledger>,
}

impl<'m> Writer<'m> {
    fn new(
        model: &'m Model,
        store: &'m OrderStore,
        options: &'m WriterOptions,
    ) -> Result<Self, WriterError> {
        model.refuse_flavour_trace(
            "writer (the component expansion of generations)",
            "writing the model file",
        )?;
        let flavour = FlavourParams::new(model, options)?;
        let (table, table_order) = symbol_table(model, options, &flavour)?;
        let mut subs = Vec::new();
        for (name, value) in &options.substitutions {
            let sym = table_order
                .iter()
                .find(|s| {
                    let r = &table[*s];
                    r.ufo == *name
                        && matches!(
                            r.kind,
                            SymKind::Coupling | SymKind::Parameter | SymKind::GaugeParameter
                        )
                })
                .ok_or_else(|| {
                    WriterError::Options(format!(
                        "cannot substitute the unknown parameter {name:?}"
                    ))
                })?;
            subs.push((Atom::var(*sym), Atom::num(value.clone())));
        }
        let mut entries = Vec::new();
        for e in store.select(options.max_loop_order, Some(true)) {
            if options.insertion_model || e.bookkeeping != Bookkeeping::B {
                entries.push(e.clone());
            }
        }
        let auxiliary: Vec<StoreEntry> = store
            .select(options.max_loop_order, Some(false))
            .into_iter()
            .cloned()
            .collect();
        for e in entries.iter().chain(&auxiliary) {
            e.check_window(store.target())?;
        }
        let native = native_factor(model, &options.native_colour)?;
        let index = match &options.index_layout {
            None => None,
            Some(lay) => {
                for f in &lay.declared {
                    let fa = model.group().factor(f).ok_or_else(|| {
                        WriterError::Options(format!("index layout: unknown gauge factor {f:?}"))
                    })?;
                    if fa.is_abelian() || native.as_deref() == Some(f.as_str()) {
                        return Err(WriterError::Options(format!(
                            "index layout: {f} is abelian or native, it cannot be declared"
                        )));
                    }
                }
                if options.coefficient_parameters {
                    return Err(WriterError::Options(
                        "index layout: only the coupling form is written".into(),
                    ));
                }
                let skeleton = index_rules::skeleton(model, lay, native.as_deref());
                let decl = crate::index_model::canon::Declarations::from_model(&skeleton);
                Some((
                    index_rules::IndexPending {
                        declared: lay.declared.clone(),
                        native: native.clone(),
                        skeleton,
                        directions: Vec::new(),
                    },
                    decl,
                ))
            }
        };
        // the zero test of a vertex value in every field of the one function: its sampling domain is
        // required: with no dimension or no sample no fingerprinter evaluates and every zero flag would keep
        // its start; refused before any evaluation
        if options.dimensions.is_empty() || options.samples == 0 {
            return Err(WriterError::Options(format!(
                "EmptySamplingDomain: the zero test of a vertex value needs a dimension and a sample (dimensions {:?}, samples {}) (refused)",
                options.dimensions, options.samples
            )));
        }
        let pi_value = 2 + u64::from(Sha256::digest(b"pi:0")[0]);
        let mut fps = Vec::new();
        for (i, df) in crate::exact::decision_fields().iter().enumerate() {
            for &d in &options.dimensions {
                fps.push((
                    i,
                    Fingerprinter::new(model, df.field.clone(), d)?
                        .with_constant(Symbol::PI, pi_value),
                ));
            }
        }
        let groups = decision_groups(model)?;
        let group_memos = std::cell::RefCell::new(
            (0..groups.len())
                .map(|_| crate::groups::explicit::GroupMemo::default())
                .collect(),
        );
        let third = confirmation_field();
        let confirm = (
            third.clone(),
            GroupEvaluator::for_model(model, third.clone(), ISign::Plus)?,
            GroupEvaluator::for_model(model, third, ISign::Minus)?,
        );
        let mut w = Writer {
            model,
            store,
            options,
            table,
            table_order,
            subs,
            entries,
            auxiliary,
            native,
            layout: None,
            lorentz: Vec::new(),
            lorentz_index: HashMap::new(),
            couplings: Vec::new(),
            coupling_index: HashMap::new(),
            vertices: Vec::new(),
            reverse_vertices: Vec::new(),
            expected: BTreeMap::new(),
            vertex_names: BTreeMap::new(),
            reverse_particles: Vec::new(),
            reverse_propagators: Vec::new(),
            used_orders: BTreeSet::new(),
            mass_squared: HashMap::new(),
            fps,
            groups,
            group_memos,
            confirm,
            pi_value,
            antighost_images: Vec::new(),
            flavour,
            simp: crate::groups::builders::simplifier(model),
            form: if options.coefficient_parameters {
                Some(params::ParamForm::new(model, options)?)
            } else {
                None
            },
            index,
            index_ids: HashMap::new(),
            ledger: std::cell::RefCell::new(Ledger::default()),
        };
        w.prepare_entries()?;
        Ok(w)
    }

    /// The hatted form of the evanescent entries and the antighost images of
    /// the remainders of an insertion model.
    fn prepare_entries(&mut self) -> Result<(), WriterError> {
        let fields = self.model.fields();
        // a stored decomposition is checked before anything is written from the store (both forms)
        self.store
            .check_decompositions(self.model, &crate::store::DECOMPOSITION_DIMENSIONS)?;
        let mut out = Vec::new();
        for e in std::mem::take(&mut self.entries) {
            let mut e = e;
            self.admit(&mut e)?;
            if self.options.insertion_model
                && e.bookkeeping == Bookkeeping::B
                && let Some(rule) = &self.options.antighost
            {
                let (image, record) = rule.images(self.model, &e)?;
                if image.name != e.name || image.keys() != e.keys() {
                    return Err(entry_error(
                        &e.name,
                        "the antighost rule changed the name or the keys of the entry",
                    ));
                }
                if let Some(r) = record {
                    self.antighost_images.push((e.name.clone(), r));
                }
                e = image;
            } else if e.bookkeeping != Bookkeeping::B
                && let Some(rule) = &self.options.antighost
            {
                rule.ordinary(self.model, &e)?;
            }
            out.push(e);
        }
        if let Some(mut form) = self.form.take() {
            let ctx = params::Ctx {
                model: self.model,
                store: self.store,
                table: &self.table,
                subs: &self.subs,
            };
            out = form.entries(&ctx, out)?;
            for (s, r) in &form.symbols {
                self.table.insert(*s, r.clone());
            }
            self.form = Some(form);
        }
        for e in out.iter_mut() {
            if self.options.hatted_form && evanescent_entry(e) {
                for f in e.laurent.values_mut() {
                    let split = f.density().split_lorentz(fields)?;
                    *f = LocalFunctional::integrate(split)?;
                }
            }
        }
        self.entries = out;
        Ok(())
    }

    /// The refusals and the explicit split of a store entry before it is
    /// written: a declared constant, a zeta head or a value failing the native
    /// check (by identity; declared constants are written from `c = 4`); a
    /// bookkeeping-B\* vertex entry of an insertion model with a class with a
    /// gauge BRST-source leg and no antighost rule (it would be written without
    /// its antighost vertices; the oracle applies the images); a full Lorentz
    /// object in an evanescent entry unless `split_full_objects`.
    fn admit(&self, e: &mut StoreEntry) -> Result<(), WriterError> {
        let fields = self.model.fields();
        let h = heads();
        // By identity, not by prefix (a model parameter merely named `zeta...` is a parameter): a declared
        // constant's store symbol, a call of a zeta head, or a value that fails the native check
        for (k, f) in &e.laurent {
            let value = f.density().expression();
            let declared: Vec<&str> = crate::constants::in_store(value).iter().map(|d| d.name).collect();
            let zeta_call = value
                .get_all_symbols(true)
                .into_iter()
                .any(crate::constants::is_zeta_head);
            let native = crate::constants::check_native(value, &format!("key {k:?}"));
            let what = match native {
                Err(error) => Some(error.to_string()),
                Ok(()) if !declared.is_empty() => Some(format!("key {k:?}: the declared constants {declared:?}")),
                Ok(()) if zeta_call => Some(format!("key {k:?}: a call of a zeta head")),
                Ok(()) => None,
            };
            if let Some(what) = what {
                return Err(entry_error(
                    &e.name,
                    format!("{what}: declared constants are written from c = 4 (four-loop package); refused"),
                ));
            }
        }
        if self.options.insertion_model
            && e.bookkeeping == Bookkeeping::B
            && e.vertex
            && self.options.antighost.is_none()
        {
            let sources: Vec<String> = e
                .leg_classes(fields)?
                .into_iter()
                .flatten()
                .filter(|x| gauge_source(self.model, x))
                .collect();
            if let Some(src) = sources.first() {
                return Err(entry_error(
                    &e.name,
                    format!(
                        "a class with the gauge BRST source {src}: its antighost vertices (src_A~ -> src_A + d agh) need the antighost rule (WriterOptions::antighost); refused rather than written without them"
                    ),
                ));
            }
        }
        if self.options.hatted_form && evanescent_entry(e) {
            let full = e.laurent.values().any(|f| {
                let x = f.density().expression();
                x.contains_symbol(h.g) || x.contains_symbol(h.gamma) || x.contains_symbol(h.sp)
            });
            if full {
                if !self.options.split_full_objects {
                    return Err(entry_error(
                        &e.name,
                        "an evanescent entry with a full Lorentz object (g, gamma, sp: \"full minus barred\"); the stored form must be hatted (or set split_full_objects to split it explicitly)",
                    ));
                }
                for f in e.laurent.values_mut() {
                    *f = LocalFunctional::integrate(f.density().split_lorentz(fields)?)?;
                }
            }
        }
        Ok(())
    }

    /// True for a model with flavour matrices (one flavour slot per flavoured field).
    fn flavoured(&self) -> bool {
        !self.model.flavour_matrices().is_empty()
    }

    /// The factors of a flavour factor as `(matrix or None for a delta,
    /// conjugated, (label, label))`.
    #[allow(clippy::type_complexity)]
    fn flavour_factors(
        &self,
        flavour: &Atom,
    ) -> Result<Vec<(Option<String>, bool, (String, String))>, WriterError> {
        let h = heads();
        let mut out = Vec::new();
        for fa in factor_list(flavour.as_view())? {
            let v = fa.as_view();
            if matches!(v, AtomView::Num(_)) {
                continue;
            }
            let AtomView::Fun(f) = v else {
                return Err(WriterError::Unsupported(format!(
                    "{fa} is not a flavour factor"
                )));
            };
            let (conj, head) = if f.get_symbol() == Symbol::CONJ {
                (
                    true,
                    f.iter().next().map(|x| x.to_owned()).unwrap_or_default(),
                )
            } else {
                (false, fa.clone())
            };
            let AtomView::Fun(hf) = head.as_view() else {
                return Err(WriterError::Unsupported(format!(
                    "{fa} is not a flavour factor"
                )));
            };
            let keys: Vec<String> = hf.iter().map(|x| x.to_canonical_string()).collect();
            if keys.len() != 2 {
                return Err(WriterError::Unsupported(format!(
                    "{fa} is not a flavour factor"
                )));
            }
            let pair = (keys[0].clone(), keys[1].clone());
            let sym = hf.get_symbol();
            if sym == h.delta {
                out.push((None, false, pair));
            } else if let Some(name) = self.flavour.matrix_of.get(&sym) {
                out.push((Some(name.clone()), conj, pair));
            } else {
                return Err(WriterError::Unsupported(format!(
                    "{fa} is not a flavour factor"
                )));
            }
        }
        Ok(out)
    }

    /// The component of a flavour factor at the open labels (the oracle's
    /// `_flavour_value`): the sum over the internal labels of the product of the
    /// letters and the deltas.
    #[allow(clippy::type_complexity)]
    fn flavour_value(
        &self,
        factors: &[(Option<String>, bool, (String, String))],
        open: &[String],
        comps: &[usize],
    ) -> Atom {
        let n = self.model.generations();
        let fixed: HashMap<&String, usize> = open.iter().zip(comps.iter().copied()).collect();
        let internal: Vec<&String> = factors
            .iter()
            .flat_map(|(_, _, (a, b))| [a, b])
            .filter(|k| !fixed.contains_key(k))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mut total = Atom::Zero;
        let count = n.pow(internal.len() as u32);
        for idx in 0..count {
            let mut at: HashMap<&String, usize> = fixed.clone();
            let mut rest = idx;
            for k in internal.iter().rev() {
                at.insert(k, rest % n);
                rest /= n;
            }
            let mut term = Atom::num(1);
            for (name, conj, (a, b)) in factors {
                match name {
                    None => {
                        if at[a] != at[b] {
                            term = Atom::Zero;
                            break;
                        }
                    }
                    Some(m) => {
                        let l = self
                            .flavour
                            .letters
                            .get(&(m.clone(), *conj, at[a], at[b]))
                            .cloned()
                            .unwrap_or_default();
                        term *= l;
                    }
                }
            }
            total += term;
        }
        total.expand()
    }

    fn vertex_classes(&self, entry: &StoreEntry) -> Result<Vec<Vec<String>>, WriterError> {
        let fields = self.model.fields();
        let mut classes = entry.leg_classes(fields)?;
        if entry.role == Role::Tree {
            classes.retain(|c| is_vertex_class(fields, c));
        }
        if entry.bookkeeping == Bookkeeping::B {
            // A part on a one-leg class is never inserted (recorded in the store header)
            classes.retain(|c| c.len() >= 2);
        }
        Ok(classes)
    }

    fn run(mut self) -> Result<WrittenModel, WriterError> {
        let model = self.model;
        // THE CONSUMER of the writer's decisions: one certified call; the producers' fields of the store
        let _one = crate::certificate::exclusive();
        let producers = crate::certificate::producer_fields().ok_or_else(|| {
            WriterError::Certificate(
                "ProducerFieldsMissing: the writer: the producers' fields of the store are not declared (refused)"
                    .to_owned(),
            )
        })?;
        // The writing's rest refuses at its source, in the gate (`finish`); the in-call plant's site
        let in_call = crate::certificate::ScopeGuard::hold_bound_at(
            crate::certificate::CallSite::WriterRunGate,
            &producers,
        );
        let scope = self.composition()?;
        self.ledger.borrow_mut().scope = scope;
        let tree = self.store.tree_action()?;
        let props = if tree.is_zero() {
            Vec::new()
        } else {
            propagators(model, &tree)?
        };
        let mut written = BTreeSet::new();
        for e in &self.entries {
            for c in self.vertex_classes(e)? {
                written.extend(c);
            }
        }
        let declared: BTreeSet<String> = self
            .options
            .index_layout
            .as_ref()
            .map(|l| l.declared.clone())
            .unwrap_or_default();
        self.layout = Some(layout(
            model,
            &written,
            &props,
            self.native.as_deref(),
            &declared,
        )?);
        let particles = self.particles()?;
        let prop_json = self.propagators(&props)?;
        let particles: Vec<Json> = particles
            .into_iter()
            .map(|p| self.with_mass_squared(p))
            .collect();
        let entries = self.entries.clone();
        for entry in &entries {
            for cls in self.vertex_classes(entry)? {
                self.vertex_class(entry, &cls)?;
            }
        }
        let document = self.document(particles, prop_json)?;
        // every rule in its minimal form, checked (crate::rules_min): the one form written
        let mut document = crate::rules_min::minimise_document(&document)
            .map_err(|e| WriterError::Form(e.to_string()))?
            .into_document();
        // QUALIFICATION PLANT ONLY (`plant_final_cell`): one of two cells of a final rule nulled or given another
        // coupling after the minimisation (never set in production)
        if let Some(wrong) = crate::certificate::planted_final_cell() {
            plant_final_cell(&mut document, wrong);
        }
        let certificate = self.gate(&document, &producers, in_call)?;
        // The FINAL matrix reconciled with the expected contributions
        self.reconcile(&document)?;
        Ok(WrittenModel {
            document,
            written: entries,
            index: self.index.take().map(|(p, _)| p),
            certificate,
        })
    }

    /// The composition this writing is bound to (CANONICAL): the input model (its specification in every field), the
    /// input store (its full text: the oracle's dialect, the one text that carries every record of a store, its basis
    /// and coefficient records included; the native text refuses those), every option ([`WriterOptions::canonical`],
    /// exhaustive), every entry written and every auxiliary entry in every field ([`entry_canonical`]); the sha256 of
    /// that JSON text.
    fn composition(&self) -> Result<String, WriterError> {
        let store = self.store.to_json()?;
        let text = serde_json::json!({
            "composition": "gamma5-writer-composition/2",
            "model": crate::certificate::sha256_hex(format!("{:?}", self.model.spec()).as_bytes()),
            "store": crate::certificate::sha256_hex(store.as_bytes()),
            "options": self.options.canonical(),
            "entries": self.entries.iter().map(entry_canonical).collect::<Vec<_>>(),
            "auxiliary": self.auxiliary.iter().map(entry_canonical).collect::<Vec<_>>(),
        })
        .to_string();
        Ok(crate::certificate::sha256_hex(text.as_bytes()))
    }

    /// An identity of this writing at `boundary` (its scope, the class, the candidate's key).
    fn wid(
        &self,
        boundary: crate::certificate::Boundary,
        cls: &[String],
        key: String,
    ) -> crate::certificate::Identity {
        let mut i = crate::certificate::Identity::new(
            boundary,
            &self.ledger.borrow().scope,
            "writer",
            boundary.name(),
            cls,
        );
        i.key = key;
        i
    }

    /// Registers an obligation BEFORE its decision, with its operand (the canonical text of the candidate); returns
    /// the operand the record carries.
    fn oblige(
        &self,
        id: &crate::certificate::Identity,
        operand_text: &str,
    ) -> crate::certificate::Operand {
        self.ledger.borrow_mut().obligations.push(id.clone());
        self.bind(id, operand_text)
    }

    /// Binds the operand of a registered candidate to the text its decision reads (the ledger keeps the digest the
    /// gate replays); returns the operand the record carries.
    fn bind(
        &self,
        id: &crate::certificate::Identity,
        operand_text: &str,
    ) -> crate::certificate::Operand {
        let mut l = self.ledger.borrow_mut();
        let op = crate::certificate::Operand::of_text(operand_text, std::slice::from_ref(&l.scope));
        l.operands.insert(id.clone(), op.sha256.clone());
        op
    }

    /// A candidate present in the output.
    fn keep(&self, id: &crate::certificate::Identity) {
        self.ledger.borrow_mut().kept.push(id.clone());
    }

    /// A cell of a component vertex as a candidate of the output, registered BEFORE its decision with the operand of
    /// its exact value (`value`: the cell's coupling expanded, the coefficient form's parameters replaced by their
    /// closed values; the zero form exactly when it vanishes).
    fn oblige_cell(
        &self,
        id: &crate::certificate::Identity,
        value: &Atom,
    ) -> crate::certificate::Operand {
        self.oblige(id, &value.to_canonical_string())
    }

    /// A cell dropped from the output with an exact witness (its operand the zero form, replayed by the gate).
    fn erase_cell(
        &self,
        id: crate::certificate::Identity,
        op: crate::certificate::Operand,
        witness: &str,
    ) {
        crate::certificate::certify_exact(
            id,
            "the cell's exact value is zero",
            crate::certificate::Disposition::Erased,
            crate::certificate::Verdict::Holds,
            Some(op),
            witness,
        );
    }

    /// THE CONSUMER'S GATE of the writing: the obligations enumerated before the decisions, the candidates kept, the
    /// records of the scope, the producers' fields of the store, the replay of every operand from the ledger; the
    /// invocation record bound to the composition and the emitted document. The writing's guard ends here
    /// ([`crate::certificate::ScopeGuard::finish`]): a record of another scope refuses `StrayRest`.
    fn gate(
        &self,
        document: &Json,
        producers: &[u64],
        in_call: crate::certificate::ScopeGuard,
    ) -> Result<WriterCertificate, WriterError> {
        let ledger = self.ledger.take();
        let records = in_call
            .finish(&ledger.scope)
            .map_err(|e| WriterError::Certificate(e.to_string()))?;
        let replay =
            |c: &crate::certificate::Certificate| ledger.operands.get(&c.identity).cloned();
        let report = crate::certificate::verify(
            &ledger.obligations,
            &ledger.kept,
            &records,
            producers,
            &replay,
            false,
        )
        .map_err(|e| WriterError::Certificate(e.to_string()))?;
        let rows = |ids: &[crate::certificate::Identity]| -> Vec<Vec<String>> {
            ids.iter()
                .map(|i| {
                    vec![
                        i.boundary.name().to_owned(),
                        i.class.join(" "),
                        i.key.clone(),
                    ]
                })
                .collect()
        };
        let mut producer_fields = producers.to_vec();
        producer_fields.sort_unstable();
        producer_fields.dedup();
        let invocation = crate::certificate::Invocation {
            boundary: crate::certificate::Boundary::WriterNonzero,
            input_sha256: ledger.scope.clone(),
            candidates: rows(&ledger.obligations),
            survivors: rows(&ledger.kept),
            result_sha256: crate::certificate::sha256_hex(
                document.dumps(Some(1), false).as_bytes(),
            ),
            records: records.len(),
            records_sha256: crate::certificate::records_sha256(&records),
            producer_fields,
        };
        Ok(WriterCertificate {
            records,
            report,
            invocation,
        })
    }

    fn layout(&self) -> &Layout {
        self.layout.as_ref().expect("layout")
    }

    /// Whether a group label belongs to a factor the index layout declares.
    fn declared_factor(&self, label: AtomView) -> bool {
        self.options
            .index_layout
            .as_ref()
            .is_some_and(|l| label_factor(label).is_some_and(|f| l.declared.contains(&f)))
    }

    // -------------------------------------------------------------------- particles

    fn particles(&mut self) -> Result<Vec<Json>, WriterError> {
        let table = self.model.fields();
        let mut names: Vec<String> = {
            let lay = self.layout();
            lay.partner
                .keys()
                .filter(|n| lay.particle_side[*n] || lay.partner[*n] == **n)
                .cloned()
                .collect()
        };
        names.sort_by_key(|n| table.order(n));
        let mut out = Vec::new();
        let mut pdg = 9_000_000i64;
        for name in names {
            for comps in self.layout().components(&name) {
                pdg += 1;
                out.push(self.particle(&name, &comps, pdg)?);
                let partner = self.layout().partner[&name].clone();
                if partner != name {
                    out.push(self.particle(&partner, &comps, -pdg)?);
                }
            }
        }
        Ok(out)
    }

    fn particle(&mut self, name: &str, comps: &[usize], code: i64) -> Result<Json, WriterError> {
        let table = self.model.fields();
        let info = table.field(name).map_err(FunctionalError::from)?;
        let lay = self.layout();
        let pname = lay.particle_name(name, comps);
        let anti = lay.particle_name(&lay.partner[name], comps);
        let slotc: Vec<(usize, usize)> = lay.expanded[name]
            .iter()
            .copied()
            .zip(comps.iter().copied())
            .collect();
        let native = lay.native.clone();
        let mut reps = Json::object();
        for s in &info.slots {
            if let (Some(f), Some(r)) = (&s.factor, &s.rep) {
                reps.set(f, Json::Str(r.to_string()));
            }
        }
        for (fac, q) in &info.charges {
            reps.set(fac, Json::Str(rat_text(q)));
        }
        let mut components = Json::object();
        for (s, c) in &slotc {
            let key = info.slots[*s]
                .factor
                .clone()
                .unwrap_or_else(|| "flavour".into());
            components.set(&key, Json::Int(*c as i64 + 1));
        }
        self.reverse_particles.push((
            pname.clone(),
            Json::Object(vec![
                ("field".into(), Json::str(name)),
                (
                    "components".into(),
                    Json::Array(
                        slotc
                            .iter()
                            .map(|(s, c)| {
                                Json::Array(vec![Json::Int(*s as i64), Json::Int(*c as i64)])
                            })
                            .collect(),
                    ),
                ),
                ("antiname".into(), Json::str(&anti)),
                ("pdg_code".into(), Json::Int(code)),
            ]),
        ));
        let mut rec = Json::Object(vec![
            ("pdg_code".into(), Json::Int(code)),
            ("name".into(), Json::str(&pname)),
            ("antiname".into(), Json::str(&anti)),
            ("spin".into(), Json::Int(spin(info)?)),
            (
                "color".into(),
                Json::Int(colour_code(info, native.as_deref())),
            ),
            ("mass".into(), Json::str("ZERO")),
            ("width".into(), Json::str("ZERO")),
            ("texname".into(), Json::str(&pname)),
            ("antitexname".into(), Json::str(&anti)),
            ("charge".into(), Json::Float(0.0)),
            ("ghost_number".into(), Json::Int(info.ghost_number.into())),
            ("lepton_number".into(), Json::Int(0)),
            ("y_charge".into(), Json::Int(0)),
            ("propagating".into(), Json::Bool(!info.is_source())),
            (
                "statistics".into(),
                Json::str(if info.odd { "fermionic" } else { "bosonic" }),
            ),
            ("field_kind".into(), Json::str(field_kind(info))),
            ("representations".into(), reps),
            (
                "multiplet".into(),
                Json::Object(vec![
                    ("name".into(), Json::str(name)),
                    ("components".into(), components),
                ]),
            ),
        ]);
        if let Some(of) = &info.source_of {
            let lay = self.layout();
            let target = if lay.dims.contains_key(of) {
                lay.particle_name(of, comps)
            } else {
                of.clone()
            };
            rec.set("source_of", Json::Str(target));
        }
        for (k, v) in self.hypercharge(info) {
            rec.set(&k, Json::Str(v));
        }
        Ok(rec)
    }

    /// `y_charge` = `2 q` of the unique U(1) factor; a chiral fermion has it on
    /// its physical chirality, 0 on the sterile partner.
    fn hypercharge(&self, info: &FieldInfo) -> Vec<(String, String)> {
        let u1: Vec<&str> = self
            .model
            .group()
            .factors()
            .iter()
            .filter(|f| f.is_abelian())
            .map(|f| f.name())
            .collect();
        if u1.len() != 1 {
            return Vec::new();
        }
        let q = info.charges.get(u1[0]).cloned().unwrap_or_default();
        let y = rat_text(&(q * Rational::from(2)));
        let spinor = info.slots.iter().any(|s| s.space == Space::Spinor);
        match info.chirality {
            Some(c) if spinor => {
                if c.to_string() == "L" {
                    vec![
                        ("y_charge".into(), y),
                        ("y_charge_right".into(), "0".into()),
                    ]
                } else {
                    vec![
                        ("y_charge".into(), "0".into()),
                        ("y_charge_right".into(), y),
                    ]
                }
            }
            _ => vec![("y_charge".into(), y)],
        }
    }

    fn with_mass_squared(&self, rec: Json) -> Json {
        let Some(Json::Str(name)) = rec.get("name") else {
            return rec;
        };
        let Some(m) = self.mass_squared.get(name) else {
            return rec;
        };
        let Json::Object(items) = rec else {
            return rec;
        };
        let mut out = Vec::new();
        for (k, v) in items {
            let is_mass = k == "mass";
            out.push((k, v));
            if is_mass {
                out.push(("mass_squared".into(), Json::str(m)));
            }
        }
        Json::Object(out)
    }

    // -------------------------------------------------------------------- propagators

    fn propagators(&mut self, props: &[Propagator]) -> Result<Vec<Json>, WriterError> {
        let table = self.model.fields();
        let by_fields: HashMap<(String, String), &Propagator> =
            props.iter().map(|p| (p.fields.clone(), p)).collect();
        let mut names: Vec<String> = self.layout().partner.keys().cloned().collect();
        names.sort_by_key(|n| table.order(n));
        let mut out = Vec::new();
        for name in names {
            let (partner, side) = {
                let lay = self.layout();
                (lay.partner[&name].clone(), lay.particle_side[&name])
            };
            if !side && partner != name {
                continue;
            }
            if table
                .field(&name)
                .map_err(FunctionalError::from)?
                .is_source()
            {
                continue;
            }
            let prop = by_fields
                .get(&(name.clone(), partner.clone()))
                .ok_or_else(|| {
                    WriterError::Unsupported(format!("no propagator of ({name}, {partner})"))
                })?;
            let mut strings = vec![(false, self.propagator_strings(prop, false)?)];
            if partner != name {
                strings.push((true, self.propagator_strings(prop, true)?));
            }
            let squared = self.squared_mass(prop)?;
            for comps in self.layout().components(&name) {
                for (rev, (num, den)) in &strings {
                    let particle = self
                        .layout()
                        .particle_name(if *rev { &partner } else { &name }, &comps);
                    if let Some(m) = &squared {
                        self.mass_squared.insert(particle.clone(), m.clone());
                    }
                    let pname = format!("{particle}_prop");
                    out.push(Json::Object(vec![
                        ("name".into(), Json::str(&pname)),
                        ("particle".into(), Json::str(&particle)),
                        ("numerator".into(), Json::str(num)),
                        ("denominator".into(), Json::str(den)),
                    ]));
                    self.reverse_propagators.push((
                        pname,
                        Json::Object(vec![
                            ("particle".into(), Json::str(&particle)),
                            (
                                "fields".into(),
                                Json::Array(vec![
                                    Json::str(&prop.fields.0),
                                    Json::str(&prop.fields.1),
                                ]),
                            ),
                            ("reversed".into(), Json::Bool(*rev)),
                        ]),
                    ));
                }
            }
        }
        Ok(out)
    }

    /// Numerator, denominator factors `(base, power)` and the leg index of a
    /// propagator written for its particle (`reverse`: the antiparticle).
    #[allow(clippy::type_complexity)]
    fn propagator_parts(
        &self,
        prop: &Propagator,
        reverse: bool,
    ) -> Result<(Atom, Vec<(Atom, i64)>, HashMap<String, String>), WriterError> {
        let h = heads();
        let table = self.model.fields();
        let (x, y) = (&prop.fields.0, &prop.fields.1);
        let (lx, ly) = (&prop.labels.0, &prop.labels.1);
        let mut value = substitute(&prop.value, &self.subs);
        value = value.replace_map(|view, _, out| {
            let AtomView::Fun(f) = view else { return };
            let s = f.get_symbol();
            let a: Vec<AtomView> = f.iter().collect();
            if s == h.gammahat && a.len() == 3 {
                **out = h.gamma.call((a[0], a[1], a[2])) - h.gammabar.call((a[0], a[1], a[2]));
            } else if s == h.sphat && a.len() == 2 {
                **out = h.sp.call((a[0], a[1])) - h.spbar.call((a[0], a[1]));
            } else if s == h.ghat && a.len() == 2 {
                **out = h.g.call((a[0], a[1])) - h.gbar.call((a[0], a[1]));
            }
        });
        if reverse {
            value = value.replace_map(|view, _, out| {
                let AtomView::Fun(f) = view else { return };
                if f.get_symbol() == h.p && f.get_nargs() == 2 {
                    let a: Vec<AtomView> = f.iter().collect();
                    if complex_rational(a[0]).is_some_and(|(re, _)| re.is_zero()) {
                        **out = -h.p.call((a[0], a[1]));
                    }
                }
            });
        }
        let mut internal = BTreeSet::new();
        for (labels, f) in [(lx, x), (ly, y)] {
            let info = table.field(f).map_err(FunctionalError::from)?;
            for (lab, sl) in labels.iter().zip(&info.slots) {
                if !matches!(sl.space, Space::Lorentz | Space::Spinor) {
                    internal.insert(lab.to_canonical_string());
                }
            }
        }
        // dummies relabelled canonically per term, so that terms that differ only
        // in their dummy labels cancel (the oracle's expressions are canonical)
        let keep: Vec<Atom> = lx.iter().chain(ly.iter()).cloned().collect();
        let mut relabelled = Atom::Zero;
        for t in terms_of(value.expand().as_view()) {
            relabelled += canonical_relabel(&t.to_owned(), &keep)?;
        }
        let value = strip_deltas(&relabelled.expand(), &internal)?.together();
        let value = pslash(&value);
        let (x_end, y_end) = if reverse {
            ("idx(1,1)", "idx(1,2)")
        } else {
            ("idx(1,2)", "idx(1,1)")
        };
        let mut index = HashMap::new();
        for l in lx {
            index.insert(l.to_canonical_string(), x_end.to_owned());
        }
        for l in ly {
            index.insert(l.to_canonical_string(), y_end.to_owned());
        }
        let mut num = Atom::num(1);
        let mut den: Vec<(Atom, i64)> = Vec::new();
        for fa in factors_of(value.as_view()) {
            if let AtomView::Pow(p) = fa {
                let (b, e) = p.get_base_exp();
                if let Some((re, _)) = complex_rational(e)
                    && re.is_negative()
                {
                    let n = (-re).numerator().to_i64().unwrap_or(1);
                    den.push((b.to_owned(), n));
                    continue;
                }
            }
            num *= fa.to_owned();
        }
        if den.len() == 1 && den[0].1 == 1 {
            let c = coefficient_of(&den[0].0.expand(), &h.sp.call((0, 0)));
            if complex_rational(c.as_view()).is_some_and(|(re, _)| re.is_negative()) {
                num = -num;
                den = vec![(-den[0].0.clone(), 1)];
            }
        }
        Ok((num, den, index))
    }

    fn propagator_strings(
        &self,
        prop: &Propagator,
        reverse: bool,
    ) -> Result<(String, String), WriterError> {
        let (num, den, index) = self.propagator_parts(prop, reverse)?;
        Ok((
            self.numerator_string(&num.expand(), &index)?,
            self.denominator_string(&den)?,
        ))
    }

    fn squared_mass(&self, prop: &Propagator) -> Result<Option<String>, WriterError> {
        let h = heads();
        let (_, den, _) = self.propagator_parts(prop, false)?;
        if den.len() != 1 || den[0].1 != 1 {
            return Err(WriterError::Unsupported(format!(
                "propagator denominator of {:?} is not a single k^2 - X",
                prop.fields
            )));
        }
        let base = den[0].0.expand();
        let k2 = coefficient_of(&base, &h.sp.call((0, 0)));
        let constant = base
            .replace(h.sp.call((0, 0)).to_pattern())
            .with(Atom::Zero.to_pattern())
            .expand();
        if constant.is_zero() {
            return Ok(None);
        }
        let mass = (-constant / k2).expand();
        let text = scalar_string(mass.as_view(), &self.table)?;
        if !matches!(mass.as_view(), AtomView::Var(_)) {
            return Err(WriterError::Unsupported(format!(
                "the squared mass {text} of {:?} is not a parameter",
                prop.fields
            )));
        }
        Ok(Some(text))
    }

    fn numerator_string(
        &self,
        expr: &Atom,
        index: &HashMap<String, String>,
    ) -> Result<String, WriterError> {
        if expr.is_zero() {
            return Err(WriterError::Unsupported("vanishing propagator".into()));
        }
        let mut parts = Vec::new();
        for term in terms_of(expr.as_view()) {
            let mut scal = Atom::num(1);
            let mut heads_ = Vec::new();
            for fa in factor_list(term)? {
                if matches!(fa.as_view(), AtomView::Fun(_)) {
                    heads_.push(fa);
                } else {
                    scal *= fa;
                }
            }
            let mut pr = Printer::new(index, false, true);
            let mut pieces = Vec::new();
            for hd in &heads_ {
                pieces.extend(pr.pieces(hd.as_view())?);
            }
            if pr.marks.iter().any(|m| !m.is_empty()) {
                return Err(WriterError::Unsupported(format!(
                    "barred or hatted propagator structures: {expr}"
                )));
            }
            let body = pr.render(&pieces);
            let s = scalar_string((scal * Atom::num(pr.sign)).as_view(), &self.table)?;
            parts.push(if body == "1" {
                s
            } else {
                format!("{s}*{body}")
            });
        }
        Ok(parts.join("+"))
    }

    fn denominator_string(&self, factors: &[(Atom, i64)]) -> Result<String, WriterError> {
        if factors.is_empty() {
            return Ok("1".into());
        }
        let h = heads();
        let mut table = self.table.clone();
        table.insert(
            *K2,
            SymRecord {
                ufo: "(P(idx(1,1)))^2".into(),
                kind: SymKind::Constant,
                reference: String::new(),
                order: None,
                orders: Vec::new(),
            },
        );
        let mut out = Vec::new();
        for (base, n) in factors {
            let base = base
                .replace(h.sp.call((0, 0)).to_pattern())
                .with(Atom::var(*K2).to_pattern())
                .expand();
            let text = scalar_string(base.as_view(), &table)?;
            out.push(if *n == 1 {
                format!("({text})")
            } else {
                format!("({text})^({n})")
            });
        }
        Ok(out.join("*"))
    }

    // -------------------------------------------------------------------- vertices

    fn written_role(&self, entry: &StoreEntry, cls: &[String]) -> &'static str {
        let table = self.model.fields();
        if entry.role == Role::Tree
            && cls
                .iter()
                .any(|f| table.get(f).is_some_and(|i| i.is_source()))
        {
            return "source";
        }
        entry.role.as_str()
    }

    fn role_orders(&self, entry: &StoreEntry, cls: &[String]) -> BTreeMap<String, i64> {
        let on = &self.options.orders;
        let table = self.model.fields();
        let mut out = BTreeMap::new();
        let nsrc = cls
            .iter()
            .filter(|f| table.get(f).is_some_and(|i| i.is_source()))
            .count();
        if nsrc > 0 {
            out.insert(on.source.clone(), nsrc as i64);
        }
        if entry.role == Role::Breaking {
            out.insert(on.breaking.clone(), 1);
        }
        if entry.loop_order > 0 {
            out.insert(on.loop_order.clone(), entry.loop_order.into());
        }
        if entry.role == Role::CtSingular {
            out.insert(on.singular.clone(), 1);
        }
        if entry.role == Role::CtFinite {
            out.insert(on.finite.clone(), 1);
        }
        if entry.loop_order > 0
            && let Some(form) = &self.form
            && let Some(m) = form.marker(entry, self.options)
        {
            out.insert(m.to_owned(), 1);
        }
        out
    }

    fn split_term(&self, term: AtomView) -> Result<Term, WriterError> {
        let h = heads();
        let mut t = Term {
            flavour: Atom::num(1),
            number: Atom::num(1),
            scalar: Atom::num(1),
            group: Atom::num(1),
            declared: Vec::new(),
            colour: Vec::new(),
            lorentz: Vec::new(),
        };
        let group_heads = [h.t, h.f, h.dsym, h.epsf];
        let tensor_heads = [
            h.g, h.gbar, h.ghat, h.eps, h.p, h.sp, h.spbar, h.sphat, h.gamma, h.gammabar,
            h.gammahat, h.gamma5, h.pl, h.pr, h.delta,
        ];
        let native = self.native.as_deref();
        let mut rest = Atom::num(1);
        for fa in factors_of(term) {
            if self.flavoured() && is_flavour_factor(fa) {
                t.flavour = &t.flavour * fa.to_owned();
            } else {
                rest *= fa.to_owned();
            }
        }
        for fa in factor_list(rest.as_view())? {
            match fa.as_view() {
                AtomView::Num(_) => t.number = &t.number * &fa,
                AtomView::Var(_) => t.scalar = &t.scalar * &fa,
                AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(_)) => {
                    t.scalar = &t.scalar * &fa
                }
                AtomView::Fun(f) => {
                    let s = f.get_symbol();
                    if group_heads.contains(&s) || s == h.delta {
                        let first = f.iter().next().ok_or_else(|| {
                            WriterError::Unsupported(format!("head without arguments: {fa}"))
                        })?;
                        match label_kind(first) {
                            Some(LabelKind::Lorentz | LabelKind::Spinor) => t.lorentz.push(fa),
                            Some(LabelKind::Flavour) => t.group = &t.group * &fa,
                            _ if self.declared_factor(first) => t.declared.push(fa),
                            _ if native.is_some() && label_factor(first).as_deref() == native => {
                                t.colour.push(fa)
                            }
                            _ => t.group = &t.group * &fa,
                        }
                    } else if tensor_heads.contains(&s) {
                        t.lorentz.push(fa);
                    } else {
                        return Err(WriterError::Unsupported(format!(
                            "cannot write the factor {fa}"
                        )));
                    }
                }
                _ => return Err(WriterError::Unsupported(format!("unexpected factor {fa}"))),
            }
        }
        t.colour.sort_by_key(|a| a.to_canonical_string());
        t.lorentz.sort_by_key(|a| a.to_canonical_string());
        Ok(t)
    }

    /// Exact `(re, im)` of `number x group` at every component of the open
    /// labels (row-major over the label dimensions): the values of `group`
    /// alone ([`Self::group_only_values`]: reconstructed on two primes,
    /// confirmed on a third), then multiplied EXACTLY by the term's `number`
    /// (an exact complex rational). (The product `number x group` itself is not
    /// reconstructed: a coefficient of loop order 2 exceeds the bound.)
    fn group_values(
        &self,
        number: &Atom,
        group: &Atom,
        open: &[Atom],
    ) -> Result<Vec<(Rational, Rational)>, WriterError> {
        let (nre, nim) = complex_rational(number.as_view()).ok_or_else(|| {
            WriterError::Unsupported(format!(
                "the number {number} of a term is not an exact complex rational"
            ))
        })?;
        Ok(self
            .group_only_values(group, open)?
            .into_iter()
            .map(|(gre, gim)| {
                (
                    nre.clone() * gre.clone() - nim.clone() * gim.clone(),
                    nre.clone() * gim + nim.clone() * gre,
                )
            })
            .collect())
    }

    /// Exact `(re, im)` of a product of group factors at every component of the open labels,
    /// reconstructed in each of two primes (both embeddings of `i`; the reconstruction is unique
    /// within `|numerator|, denominator <= 23,176` per part, the bound of the smaller prime
    /// `1,074,266,209`), the two reconstructions equal, and every reconstructed component CONFIRMED
    /// on a third prime ([`confirmation_field`], used nowhere else) that neither reconstruction
    /// saw: its images must equal the group product evaluated there, in both embeddings (an
    /// independent field in the decision). A disagreement is a refusal. Agreement of two
    /// reconstructions alone is not a proof (a value beyond the bound congruent to a small rational
    /// at both primes would pass); the third prime is the check of that case.
    fn group_only_values(
        &self,
        expr: &Atom,
        open: &[Atom],
    ) -> Result<Vec<(Rational, Rational)>, WriterError> {
        let mut result: Option<Vec<(Rational, Rational)>> = None;
        for (field, plus, minus) in &self.groups[..STANDARD_PAIR] {
            let a = plus.evaluate(expr, open)?;
            let b = minus.evaluate(expr, open)?;
            let mut vals = Vec::with_capacity(a.data().len());
            for (x, y) in a.data().iter().zip(b.data()) {
                let (re, im) = field
                    .split_gaussian(*x, *y)
                    .map_err(FingerprintError::Exact)?;
                vals.push((
                    field.reconstruct(re).map_err(FingerprintError::Exact)?,
                    field.reconstruct(im).map_err(FingerprintError::Exact)?,
                ));
            }
            match &result {
                None => result = Some(vals),
                Some(prev) if *prev == vals => {}
                Some(_) => {
                    return Err(WriterError::Unsupported(format!(
                        "group values of {expr} disagree between two primes (beyond the reconstruction bound)"
                    )));
                }
            }
        }
        let result = result.unwrap_or_default();
        // the confirmation on the third prime
        let (field, plus, minus) = &self.confirm;
        let a = plus.evaluate(expr, open)?;
        let b = minus.evaluate(expr, open)?;
        let i = field.i().map_err(FingerprintError::Exact)?;
        if a.data().len() != result.len() || b.data().len() != result.len() {
            return Err(WriterError::Unsupported(format!(
                "group values of {expr}: the third prime gives another number of components"
            )));
        }
        for ((re, im), (x, y)) in result.iter().zip(a.data().iter().zip(b.data())) {
            let r = field.rational(re).map_err(FingerprintError::Exact)?;
            let s = field.mul(field.rational(im).map_err(FingerprintError::Exact)?, i);
            if field.add(r, s) != *x || field.sub(r, s) != *y {
                return Err(WriterError::Unsupported(format!(
                    "group values of {expr}: the reconstruction ({re}, {im}) is not confirmed on the third prime {} (refused)",
                    field.p()
                )));
            }
        }
        Ok(result)
    }

    fn vertex_class(&mut self, entry: &StoreEntry, cls: &[String]) -> Result<(), WriterError> {
        let model = self.model;
        let table = model.fields();
        let remainder = entry.bookkeeping == Bookkeeping::B;
        let mut rules: Vec<(LaurentKey, crate::rules::VertexRule)> = Vec::new();
        for (k, f) in &entry.laurent {
            let mut rule = vertex_rule(model, f, cls, &[], Eliminate::None)?;
            let keep: Vec<Atom> = rule
                .legs
                .iter()
                .flat_map(|l| l.labels.iter().cloned())
                .collect();
            let value = readable(&substitute(&rule.value, &self.subs), &self.simp, &keep)?;
            let group_labels: Vec<Atom> = rule
                .legs
                .iter()
                .flat_map(|leg| {
                    let info = table.get(&leg.field);
                    leg.labels
                        .iter()
                        .zip(info.map(|i| i.slots.as_slice()).unwrap_or(&[]))
                        .filter(|(_, sl)| sl.factor.is_some())
                        .map(|(l, _)| l.clone())
                        .collect::<Vec<_>>()
                })
                .collect();
            // THE BOUNDARY (WriterGroupZero, a discard): the rule of key k is a candidate, registered
            // before its decision; dropped with an exact or a recorded decision, or kept in the output
            let rule_id = self.wid(
                crate::certificate::Boundary::WriterGroupZero,
                cls,
                format!("{}|{k:?}", entry.name),
            );
            let rule_op = self.oblige(&rule_id, &value.to_canonical_string());
            if crate::certificate::plant_skips(&rule_id) {
                continue; // the qualification plant of a silent drop only (never set in production)
            }
            let exact_zero = |op: crate::certificate::Operand, witness: &str| {
                crate::certificate::certify_exact(
                    rule_id.clone(),
                    "the value vanishes by the Lie algebra",
                    crate::certificate::Disposition::Erased,
                    crate::certificate::Verdict::Holds,
                    Some(op),
                    witness,
                )
            };
            if value.is_zero() {
                exact_zero(rule_op, "the rule's value is the zero expression");
                continue;
            }
            // `kept`: living() kept a part it decided non-zero; the parts carry distinct
            // coefficient parameters, so the value is then not zero and the second decision below
            // is skipped (it would say "not zero")
            let (value, kept) = match &self.form {
                Some(form) => {
                    let part_id = |part: &str| {
                        self.wid(
                            crate::certificate::Boundary::WriterGroupZero,
                            cls,
                            format!("{}|{k:?}|part {part}", entry.name),
                        )
                    };
                    form.living(
                        entry,
                        &value,
                        &group_labels,
                        &|part: &str, v: &Atom| {
                            self.oblige(&part_id(part), &v.to_canonical_string());
                        },
                        &|part: &str, v: &Atom, l: &[Atom]| {
                            let id = part_id(part);
                            if crate::certificate::plant_skips(&id) {
                                return Ok(true); // the plant of a silent drop only
                            }
                            let op = self.bind(&id, &v.to_canonical_string());
                            let zero = self.group_zero(id.clone(), Some(op), v, l)?;
                            if !zero {
                                self.keep(&id);
                            }
                            Ok(zero)
                        },
                    )?
                }
                None => (value, false),
            };
            if value.is_zero() {
                // The exact witness is bound to the RECOMPUTED residual (the value without the parts dropped by
                // their own records: the zero form here), after the part decisions; each dropped part is its own
                // registered candidate with its own record, which the gate verifies
                let residual = self.bind(&rule_id, &value.to_canonical_string());
                exact_zero(
                    residual,
                    "every part of the value was dropped by its own record (the parts' candidates)",
                );
                continue;
            }
            // the rule's own decision reads the value without the parts dropped by their records: its operand is
            // bound to that value
            if !kept {
                let op = self.bind(&rule_id, &value.to_canonical_string());
                if self.group_zero(rule_id.clone(), Some(op), &value, &group_labels)? {
                    continue;
                }
            }
            self.keep(&rule_id);
            if remainder && value.contains_symbol(heads().d) {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "the vertex rule of {cls:?} has an explicit d (an untagged eps in a bookkeeping-B* vertex)"
                    ),
                ));
            }
            rule.value = value;
            rules.push((*k, rule));
        }
        if rules.is_empty() {
            return Ok(());
        }
        let legs = rules[0].1.legs.clone();
        // open slots in leg order: (label, flavour slot?)
        let mut open: Vec<(Atom, bool)> = Vec::new();
        for leg in &legs {
            let info = table.field(&leg.field).map_err(FunctionalError::from)?;
            for &s in &self.layout().expanded[&leg.field] {
                open.push((
                    leg.labels[s].clone(),
                    matches!(info.slots[s].space, Space::Flavour { .. }),
                ));
            }
        }
        let open_slots: Vec<Atom> = open
            .iter()
            .filter(|(_, f)| !f)
            .map(|(l, _)| l.clone())
            .collect();
        let flavour_keys: Vec<String> = open
            .iter()
            .filter(|(_, f)| *f)
            .map(|(l, _)| l.to_canonical_string())
            .collect();
        // the index layout: the declared slots of the legs and the class's products
        let index_mode = self.index.is_some();
        let (leg_slots, decl_open) = match &self.options.index_layout {
            Some(lay) => {
                let lv: Vec<(String, Vec<Atom>)> = legs
                    .iter()
                    .map(|l| (l.field.clone(), l.labels.clone()))
                    .collect();
                index_rules::leg_slots(table, &lv, lay).map_err(|e| entry_error(&entry.name, e))?
            }
            None => (index_rules::LegSlots::default(), Vec::new()),
        };
        let has_decl = index_mode && !decl_open.is_empty();
        let mut prods: Vec<IndexProduct> = Vec::new();
        let mut prod_ids: HashMap<Vec<u8>, usize> = HashMap::new();
        // decomposed[k] = (terms, exact values per term over the components)
        let mut decomposed = Vec::new();
        for (_, rule) in &rules {
            let mut raw: Vec<AtomView> = terms_of(rule.value.as_view());
            raw.sort_by_key(|t| t.to_canonical_string());
            let mut terms = Vec::new();
            let mut values = Vec::new();
            let mut factors = Vec::new();
            let mut decls: Vec<Option<usize>> = Vec::new();
            for t in raw {
                let term = self.split_term(t)?;
                values.push(self.group_values(&term.number, &term.group, &open_slots)?);
                factors.push(self.flavour_factors(&term.flavour)?);
                if has_decl {
                    decls.push(Some(self.index_product(
                        entry,
                        cls,
                        &term,
                        &leg_slots,
                        &decl_open,
                        &mut prods,
                        &mut prod_ids,
                    )?));
                } else if !term.declared.is_empty() {
                    return Err(entry_error(
                        &entry.name,
                        format!("{cls:?}: declared group factors on legs without declared slots"),
                    ));
                } else {
                    decls.push(None);
                }
                terms.push(term);
            }
            decomposed.push((terms, values, factors, decls));
        }
        let mut leg_index = HashMap::new();
        let mut colour_index = HashMap::new();
        for (j, leg) in legs.iter().enumerate() {
            let info = table.field(&leg.field).map_err(FunctionalError::from)?;
            for (lab, s) in leg.labels.iter().zip(&info.slots) {
                let key = lab.to_canonical_string();
                if matches!(s.space, Space::Lorentz | Space::Spinor) {
                    leg_index.insert(key, format!("idx(1,{})", j + 1));
                } else if s.factor.is_some() && s.factor == self.native {
                    colour_index.insert(key, (j + 1).to_string());
                }
            }
        }
        let spins: Vec<i64> = cls
            .iter()
            .map(|f| spin(table.field(f).map_err(FunctionalError::from)?))
            .collect::<Result<_, _>>()?;
        let role = self.written_role(entry, cls);
        let base_orders = self.role_orders(entry, cls);
        let per_leg: Vec<Vec<Vec<usize>>> =
            cls.iter().map(|f| self.layout().components(f)).collect();
        // the dimensions of the open group slots (row-major index of the group values)
        let mut dims: Vec<usize> = Vec::new();
        let mut is_flavour_pos: Vec<bool> = Vec::new();
        for f in cls {
            let info = table.field(f).map_err(FunctionalError::from)?;
            let lay = self.layout();
            for (&s, &d) in lay.expanded[f].iter().zip(&lay.dims[f]) {
                let fl = matches!(info.slots[s].space, Space::Flavour { .. });
                is_flavour_pos.push(fl);
                if !fl {
                    dims.push(d);
                }
            }
        }
        let mut flavour_cache: HashMap<(usize, usize, Vec<usize>), Atom> = HashMap::new();
        // the operands of the non-zero candidates: each rule's canonical text (sha256), once per class
        let rule_digests: Vec<String> = rules
            .iter()
            .map(|(_, r)| crate::certificate::sha256_hex(r.value.to_canonical_string().as_bytes()))
            .collect();
        for choice in product(&per_leg) {
            let mut skip = false;
            for i in 0..cls.len() {
                for j in i + 1..cls.len() {
                    if cls[i] == cls[j] && choice[i] > choice[j] {
                        skip = true;
                    }
                }
            }
            if skip {
                continue;
            }
            let flat: Vec<usize> = choice.iter().flatten().copied().collect();
            let gflat: Vec<usize> = flat
                .iter()
                .zip(&is_flavour_pos)
                .filter(|(_, f)| !**f)
                .map(|(c, _)| *c)
                .collect();
            let fflat: Vec<usize> = flat
                .iter()
                .zip(&is_flavour_pos)
                .filter(|(_, f)| **f)
                .map(|(c, _)| *c)
                .collect();
            let offset = row_major(&gflat, &dims);
            let flavoured = self.flavoured();
            let mut fvalue = |k: usize, n: usize, this: &Self| -> Atom {
                flavour_cache
                    .entry((k, n, fflat.clone()))
                    .or_insert_with(|| {
                        this.flavour_value(&decomposed[k].2[n], &flavour_keys, &fflat)
                    })
                    .clone()
            };
            let comps: Vec<Vec<(usize, usize)>> = cls
                .iter()
                .zip(&choice)
                .map(|(f, c)| {
                    self.layout().expanded[f]
                        .iter()
                        .copied()
                        .zip(c.iter().copied())
                        .collect()
                })
                .collect();
            // THE BOUNDARY (WriterNonzero, a discard). EVERY rule of the entry at this component is a candidate, its
            // obligation derived from the rules and the component BEFORE any filter, with the operand of its exact
            // values (the exact zero form when every term's exact group and flavour values vanish here, else the
            // rule's canonical text and the component); then the decisions: an exact erasure witnessed exactly, every
            // other candidate decided in the fields. A candidate decided non-zero is KEPT only once its contribution
            // reached the cells of this component (below; each cell written or its erasure witnessed).
            let ids: Vec<crate::certificate::Identity> = rules
                .iter()
                .map(|(lk, _)| {
                    self.wid(
                        crate::certificate::Boundary::WriterNonzero,
                        cls,
                        format!("{}|{lk:?}|{choice:?}", entry.name),
                    )
                })
                .collect();
            let mut exact_zero = Vec::with_capacity(rules.len());
            for (n, d) in decomposed.iter().enumerate().take(rules.len()) {
                let mut any = false;
                for (t, v) in d.1.iter().enumerate() {
                    if (!v[offset].0.is_zero() || !v[offset].1.is_zero())
                        && (!flavoured || !fvalue(n, t, self).is_zero())
                    {
                        any = true;
                        break;
                    }
                }
                exact_zero.push(!any);
            }
            // the filter's reading (QUALIFICATION PLANT ONLY, `plant_erase`: a filter that reads a live candidate as
            // erased, the omission before registration)
            let erased: Vec<bool> = ids
                .iter()
                .zip(&exact_zero)
                .map(|(id, z)| *z || crate::certificate::plant_erases(id))
                .collect();
            let ops: Vec<crate::certificate::Operand> = ids
                .iter()
                .zip(&exact_zero)
                .enumerate()
                .map(|(n, (id, z))| {
                    let text = if *z {
                        crate::certificate::EXACT_ZERO_TEXT.to_owned()
                    } else {
                        format!("{}|{comps:?}", rule_digests[n])
                    };
                    self.oblige(id, &text)
                })
                .collect();
            let mut alive = Vec::new();
            for (n, (id, op)) in ids.into_iter().zip(ops).enumerate() {
                if crate::certificate::plant_skips(&id) {
                    continue; // the qualification plant of a silent drop only (never set in production)
                }
                if erased[n] {
                    crate::certificate::certify_exact(
                        id,
                        "the rule's value vanishes at this component",
                        crate::certificate::Disposition::Discarded,
                        crate::certificate::Verdict::Holds,
                        Some(op),
                        "the exact group values (and flavour values) of every term of the rule vanish at the component",
                    );
                    continue;
                }
                if self.nonzero(id.clone(), op, &rules[n].1.value, cls, &comps)? {
                    alive.push((n, id));
                }
            }
            if alive.is_empty() {
                continue;
            }
            let mut acc: Accumulator = Vec::new();
            // The EXPECTED contributions: every term of every candidate decided non-zero, recorded on their own (never
            // read back from the accumulator), mapped below through the index reduction to the cells they must reach,
            // and reconciled with the FINAL matrix after the minimisation ([`Self::reconcile`])
            let mut expected: Accumulator = Vec::new();
            let mut evanescent = false;
            // The candidates whose contribution reaches the cells
            let mut reached: BTreeSet<usize> = BTreeSet::new();
            for (n, id) in &alive {
                let n = *n;
                // QUALIFICATION PLANT ONLY (`plant_drop`): a kept candidate's contribution dropped after its decision,
                // the omission after `keep` (still expected)
                let dropped = crate::certificate::plant_drops(id);
                // QUALIFICATION PLANT ONLY (`plant_lose`): its contributions lost at their cells while it counts as
                // having reached them
                let lost = crate::certificate::plant_loses(id);
                let key = rules[n].0;
                let (terms, values, factors, decls) = &decomposed[n];
                for (t, term) in terms.iter().enumerate() {
                    let (re, im) = &values[t][offset];
                    if re.is_zero() && im.is_zero() {
                        continue;
                    }
                    let mut number = Atom::num(re.clone()) + Atom::i() * Atom::num(im.clone());
                    let mut orders = base_orders.clone();
                    for (o, m) in orders_of(term.scalar.as_view(), &self.table) {
                        *orders.entry(o).or_insert(0) += m;
                    }
                    if flavoured {
                        let fval = fvalue(n, t, self);
                        if fval.is_zero() {
                            continue;
                        }
                        number *= fval;
                        for (name, _, _) in &factors[t] {
                            if let Some(m) = name
                                && self.model.spec().yukawas.iter().any(|y| y.coupling == *m)
                            {
                                *orders
                                    .entry(self.options.orders.yukawa.clone())
                                    .or_insert(0) += 1;
                            }
                        }
                    }
                    let mut cpr = Printer::new(&colour_index, true, false);
                    let mut cp = Vec::new();
                    for fa in &term.colour {
                        cp.extend(cpr.pieces(fa.as_view())?);
                    }
                    let colour = cpr.render(&cp);
                    let (lname, ev, sign) =
                        self.lorentz_structure(&term.lorentz, &leg_index, &spins)?;
                    evanescent |= ev;
                    let (r, e) = key;
                    let d_value = Atom::num(4) - Atom::num(2) * Atom::var(eps());
                    let mut coeff = (Atom::i()
                        * number
                        * Atom::num(sign)
                        * &term.scalar
                        * Atom::var(eps()).pow(Atom::num(i64::from(e))))
                    .replace(Atom::var(heads().d).to_pattern())
                    .with(d_value.to_pattern());
                    if r > 0 {
                        coeff *= Atom::var(evanescent_tag()).pow(Atom::num(i64::from(r)));
                    }
                    if remainder && coeff.contains_symbol(eps()) {
                        return Err(entry_error(
                            &entry.name,
                            format!(
                                "a bookkeeping-B* coupling of {cls:?} contains eps (only the tag eta may appear)"
                            ),
                        ));
                    }
                    let okey: Vec<(String, i64)> = orders.into_iter().collect();
                    let colour = match decls[t] {
                        Some(p) => format!("{colour}\u{1}{p}"),
                        None => colour,
                    };
                    let k = (okey, colour, lname);
                    // The expected contribution, on its own
                    match expected.iter_mut().find(|(kk, _)| *kk == k) {
                        Some((_, v)) => *v = &*v + &coeff,
                        None => expected.push((k.clone(), coeff.clone())),
                    }
                    if dropped {
                        continue;
                    }
                    if lost {
                        reached.insert(n);
                        continue;
                    }
                    match acc.iter_mut().find(|(kk, _)| *kk == k) {
                        Some((_, v)) => *v = &*v + &coeff,
                        None => acc.push((k, coeff)),
                    }
                    reached.insert(n);
                }
            }
            let (acc, expected) = if has_decl {
                let (acc, expansion) = self.index_reduce(entry, cls, &choice, acc, &prods)?;
                // The expected contributions mapped through the reduction on their own
                let expected = expected_through_reduction(&entry.name, expected, &expansion)?;
                (acc, expected)
            } else {
                (acc, expected)
            };
            self.expect(entry, cls, &choice, expected);
            self.emit(entry, cls, &choice, &comps, role, acc, evanescent)?;
            // A candidate decided non-zero is present in the result only through its contribution to the cells (each
            // written, or its erasure witnessed exactly, in `emit`); one whose contribution reached no cell stays
            // unkept, and the gate refuses it (decided non-zero, absent from the result)
            for (n, id) in &alive {
                if reached.contains(n) {
                    self.keep(id);
                }
            }
        }
        Ok(())
    }

    /// The class-local index of the declared product of `term` (index layout):
    /// its canonical network and its exact values at every component of the
    /// declared slots.
    #[allow(clippy::too_many_arguments)]
    fn index_product(
        &self,
        entry: &StoreEntry,
        cls: &[String],
        term: &Term,
        legs: &index_rules::LegSlots,
        open: &[Atom],
        prods: &mut Vec<IndexProduct>,
        ids: &mut HashMap<Vec<u8>, usize>,
    ) -> Result<usize, WriterError> {
        let decl = &self.index.as_ref().expect("index layout").1;
        let views: Vec<AtomView> = term.declared.iter().map(|a| a.as_view()).collect();
        let net = index_rules::product_network(self.model, &views, legs)
            .map_err(|e| entry_error(&entry.name, e))?;
        let can = crate::index_model::canon::canonical(decl, &net)
            .map_err(|e| entry_error(&entry.name, e.to_string()))?;
        if can.is_zero() {
            return Err(entry_error(
                &entry.name,
                format!("a declared product vanishes canonically: {net:?}"),
            ));
        }
        let bytes = can.to_bytes();
        if let Some(&p) = ids.get(&bytes) {
            return Ok(p);
        }
        let product = term
            .declared
            .iter()
            .fold(Atom::num(1), |acc, f| acc * f.clone());
        let mut values = Vec::new();
        for (_, plus, minus) in &self.groups {
            let a = plus.evaluate(&product, open)?;
            let b = minus.evaluate(&product, open)?;
            values.push((a.data().to_vec(), b.data().to_vec()));
        }
        // zero in a field: both embeddings vanish; by exact::decide_in_fields (zero needs zero in
        // every field, a disagreement refused by name); AT ITS BOUNDARY (WriterIndexProduct, a
        // check): registered before the decision and recorded
        let id = self.wid(
            crate::certificate::Boundary::WriterIndexProduct,
            cls,
            format!(
                "{}|product {}",
                entry.name,
                crate::certificate::sha256_hex(&bytes)
            ),
        );
        let op = self.oblige(&id, &product.to_canonical_string());
        let vanishes = if crate::certificate::plant_skips(&id) {
            false // the qualification plant of an unrecorded decision only (never set in production)
        } else {
            crate::certificate::certify_in_fields(
                id,
                "the declared product vanishes by value",
                crate::certificate::Disposition::Discarded,
                crate::certificate::Disposition::Admitted,
                Some(op),
                &[],
                "the group tables of each field, both embeddings",
                |g, _| {
                    let (a, b) = &values[g];
                    Ok(a.iter().all(|x| *x == 0) && b.iter().all(|x| *x == 0))
                },
                WriterError::Fields,
            )?
        };
        if vanishes {
            return Err(entry_error(
                &entry.name,
                format!("a declared product vanishes by value: {product}"),
            ));
        }
        prods.push(IndexProduct {
            bytes: bytes.clone(),
            network: can.to_explicit(),
            values,
        });
        ids.insert(bytes, prods.len() - 1);
        Ok(prods.len() - 1)
    }

    /// The cells of one component choice re-expressed on the directions of
    /// each coupling-order class (index layout): the distinct products of the
    /// class in canonical order, a maximal independent subset by exact value,
    /// every product's cells moved to the directions with its exact
    /// coordinates; colour rows `dir:<id>` (`<native colour>|dir:<id>`).
    fn index_reduce(
        &mut self,
        entry: &StoreEntry,
        cls: &[String],
        choice: &[Vec<usize>],
        acc: Accumulator,
        prods: &[IndexProduct],
    ) -> Result<(Accumulator, Expansion), WriterError> {
        type Item = ((String, usize, String), Atom);
        let mut by_orders: BTreeMap<Orders, Vec<Item>> = BTreeMap::new();
        for ((orders, colour, lname), coeff) in acc {
            let (c, p) = colour
                .rsplit_once('\u{1}')
                .and_then(|(c, p)| Some((c.to_owned(), p.parse::<usize>().ok()?)))
                .ok_or_else(|| entry_error(&entry.name, "a cell without its declared product"))?;
            by_orders
                .entry(orders)
                .or_default()
                .push(((c, p, lname), coeff));
        }
        let mut out: Accumulator = Vec::new();
        // Per (orders, product) the directions and coordinates of its expansion, as written
        let mut expansion: Expansion = BTreeMap::new();
        for (orders, items) in by_orders {
            let mut used: Vec<usize> = items.iter().map(|((_, p, _), _)| *p).collect();
            used.sort_unstable();
            used.dedup();
            used.sort_by(|a, b| prods[*a].bytes.cmp(&prods[*b].bytes));
            // the exact coordinates: reconstructed from the standard pair
            let fields: Vec<PrimeField> = self.groups[..STANDARD_PAIR]
                .iter()
                .map(|(f, _, _)| f.clone())
                .collect();
            let values: Vec<Vec<(Vec<u64>, Vec<u64>)>> = (0..fields.len())
                .map(|g| used.iter().map(|p| prods[*p].values[g].clone()).collect())
                .collect();
            let (chosen, coords) = index_rules::exact_coordinates(&fields, &values)
                .map_err(|e| entry_error(&entry.name, e))?;
            // THE BOUNDARY (WriterCoordinates): every product used minus its expansion in the chosen
            // directions, with the exact coordinates, vanishes in EVERY field of decision_fields, both
            // embeddings of i (the coordinates were reconstructed from the standard pair only); registered
            // before the decisions, recorded, and a failure refused
            let expansions: Vec<(crate::certificate::Identity, crate::certificate::Operand)> = (0
                ..used.len())
                .map(|i| {
                    let id = self.wid(
                        crate::certificate::Boundary::WriterCoordinates,
                        cls,
                        format!(
                            "{}|{choice:?}|{orders:?}|expansion {}",
                            entry.name,
                            crate::certificate::sha256_hex(&prods[used[i]].bytes)
                        ),
                    );
                    let text = format!(
                        "{}|{:?}|{:?}",
                        crate::certificate::sha256_hex(&prods[used[i]].bytes),
                        chosen
                            .iter()
                            .map(|c| crate::certificate::sha256_hex(&prods[used[*c]].bytes))
                            .collect::<Vec<_>>(),
                        coords[i]
                    );
                    let op = self.oblige(&id, &text);
                    (id, op)
                })
                .collect();
            for (i, (id, op)) in expansions.into_iter().enumerate() {
                if crate::certificate::plant_skips(&id) {
                    continue; // the qualification plant of an unrecorded decision only
                }
                let holds = crate::certificate::certify_in_fields(
                    id,
                    "the product minus its expansion in the written directions vanishes (both embeddings)",
                    crate::certificate::Disposition::Erased,
                    crate::certificate::Disposition::Published,
                    Some(op),
                    &[],
                    "the group tables of each field, both embeddings",
                    |g, field| {
                        expansion_vanishes(
                            field,
                            g,
                            &prods[used[i]],
                            &chosen,
                            &used,
                            prods,
                            &coords[i],
                        )
                    },
                    WriterError::Fields,
                )?;
                if !holds {
                    return Err(entry_error(
                        &entry.name,
                        format!(
                            "WriterCoordinates: a declared product is not its expansion in the written directions ({orders:?})"
                        ),
                    ));
                }
            }
            // a direction whose values are all imaginary is written times -i (a real
            // tensor; its coordinates times i), so that no coupling ratio of a row
            // puts an i into a Lorentz structure of the minimal form
            let mut coords = coords;
            let mut gids: Vec<usize> = Vec::new();
            let imaginary_ids: Vec<(crate::certificate::Identity, crate::certificate::Operand)> =
                chosen
                    .iter()
                    .map(|&c| {
                        let id = self.wid(
                            crate::certificate::Boundary::WriterIndexProduct,
                            cls,
                            format!(
                                "{}|{choice:?}|{orders:?}|imaginary {}",
                                entry.name,
                                crate::certificate::sha256_hex(&prods[used[c]].bytes)
                            ),
                        );
                        let op = self
                            .oblige(&id, &crate::certificate::sha256_hex(&prods[used[c]].bytes));
                        (id, op)
                    })
                    .collect();
            for (k, &c) in chosen.iter().enumerate() {
                let prod = &prods[used[c]];
                // imaginary (real part zero, the value not zero) by exact::decide_in_fields: not
                // imaginary in the first field is final (a real part non-zero there is non-zero; a
                // value zero there was decided by index_product), imaginary there needs every
                // field; AT ITS BOUNDARY (WriterIndexProduct, a check: either verdict is written)
                let (id, op) = imaginary_ids[k].clone();
                let imaginary = if crate::certificate::plant_skips(&id) {
                    false // the qualification plant of an unrecorded decision only
                } else {
                    crate::certificate::certify_in_fields(
                        id,
                        "the direction's real part vanishes (it is imaginary)",
                        crate::certificate::Disposition::Admitted,
                        crate::certificate::Disposition::Admitted,
                        Some(op),
                        &[],
                        "the group tables of each field, both embeddings",
                        |g, field| {
                            let (plus, minus) = &prod.values[g];
                            Ok(plus.iter().any(|x| *x != 0)
                                && plus.iter().zip(minus).all(|(a, b)| *a == field.neg(*b)))
                        },
                        WriterError::Fields,
                    )?
                };
                if imaginary {
                    let decl = &self.index.as_ref().expect("index layout").1;
                    let mut net = prod.network.clone();
                    for t in net.terms.iter_mut() {
                        t.coef = t.coef.mul(&crate::index_model::Qi::i().neg());
                    }
                    let can = crate::index_model::canon::canonical(decl, &net)
                        .map_err(|e| entry_error(&entry.name, e.to_string()))?;
                    let scaled = IndexProduct {
                        bytes: can.to_bytes(),
                        network: can.to_explicit(),
                        values: Vec::new(),
                    };
                    gids.push(self.index_direction(&scaled));
                    for row in coords.iter_mut() {
                        row[k] = row[k].mul(&crate::index_model::Qi::i());
                    }
                } else {
                    gids.push(self.index_direction(prod));
                }
            }
            for (i, p) in used.iter().enumerate() {
                expansion.insert(
                    (orders.clone(), *p),
                    coords[i]
                        .iter()
                        .enumerate()
                        .filter(|(_, x)| !x.is_zero())
                        .map(|(k, x)| {
                            (
                                gids[k],
                                Atom::num(x.re.clone()) + Atom::i() * Atom::num(x.im.clone()),
                            )
                        })
                        .collect(),
                );
            }
            for ((c, p, lname), coeff) in items {
                let i = used.iter().position(|x| *x == p).expect("a used product");
                for (k, x) in coords[i].iter().enumerate() {
                    if x.is_zero() {
                        continue;
                    }
                    let tag = if c == "1" {
                        format!("dir:{}", gids[k])
                    } else {
                        format!("{c}|dir:{}", gids[k])
                    };
                    let num = Atom::num(x.re.clone()) + Atom::i() * Atom::num(x.im.clone());
                    let key = (orders.clone(), tag, lname.clone());
                    let v = &coeff * &num;
                    match out.iter_mut().find(|(kk, _)| *kk == key) {
                        Some((_, e)) => *e = &*e + &v,
                        None => out.push((key, v)),
                    }
                }
            }
        }
        Ok((out, expansion))
    }

    /// Records the expected cells of one component, by (entry, particles, orders), each value expanded.
    fn expect(
        &mut self,
        entry: &StoreEntry,
        cls: &[String],
        choice: &[Vec<usize>],
        expected: Accumulator,
    ) {
        let particles: Vec<String> = cls
            .iter()
            .zip(choice)
            .map(|(f, c)| self.layout().particle_name(f, c))
            .collect();
        for ((orders, colour, lname), value) in expected {
            self.expected
                .entry((entry.name.clone(), particles.clone(), orders))
                .or_default()
                .push((colour, lname, value.expand()));
        }
    }

    /// THE RECONCILIATION of the expected contributions with the FINAL matrix. Per component and orders group, the
    /// expected cells ([`Self::expect`]: every contribution of every candidate decided non-zero, mapped on its own
    /// through the index reduction) against the rule the final
    /// (minimised) document carries for that group, by exact value ([`same_rule_value`]: `sum coupling x colour x
    /// Lorentz`, the couplings as polynomials and the Lorentz structures in their full split, so a minimised rule is
    /// compared by what it is; a rule the minimisation could not read, kept as it is, cell by cell by its texts). A
    /// group without a rule must vanish (every expected cell the zero expression; under the parameter form, every cell
    /// closed to zero, as `emit` erases it). Refused by name (`UnreconciledContribution`): a lost contribution (also one
    /// whose cell another contribution occupies), a null or wrong final cell, a rule without expected contributions,
    /// an expected group without its rule.
    fn reconcile(&self, document: &Json) -> Result<(), WriterError> {
        let refuse = |what: String| {
            WriterError::Certificate(format!("UnreconciledContribution: {what} (refused)"))
        };
        let table = |key: &str, field: &str| -> BTreeMap<String, String> {
            match document.get(key) {
                Some(Json::Array(xs)) => xs
                    .iter()
                    .filter_map(|x| match (x.get("name"), x.get(field)) {
                        (Some(Json::Str(n)), Some(Json::Str(s))) => Some((n.clone(), s.clone())),
                        _ => None,
                    })
                    .collect(),
                _ => BTreeMap::new(),
            }
        };
        let lor = table("lorentz_structures", "structure");
        let cpl = table("couplings", "expression");
        let rules: BTreeMap<String, &Json> = match document.get("vertex_rules") {
            Some(Json::Array(rs)) => rs
                .iter()
                .filter_map(|r| match r.get("name") {
                    Some(Json::Str(n)) => Some((n.clone(), r)),
                    _ => None,
                })
                .collect(),
            _ => BTreeMap::new(),
        };
        // the Lorentz structures as the contributions named them (before the minimisation)
        let before: BTreeMap<&str, &str> = self
            .lorentz
            .iter()
            .filter_map(|(n, j)| match j.get("structure") {
                Some(Json::Str(s)) => Some((n.as_str(), s.as_str())),
                _ => None,
            })
            .collect();
        for (key, name) in &self.vertex_names {
            if !self.expected.contains_key(key) {
                return Err(refuse(format!(
                    "the rule {name} has no expected contributions"
                )));
            }
        }
        for (key, cells) in &self.expected {
            let (entry, particles, orders) = key;
            let Some(name) = self.vertex_names.get(key) else {
                let vanishes = cells.iter().all(|(_, _, v)| v.is_zero())
                    || self
                        .form
                        .as_ref()
                        .is_some_and(|f| cells.iter().all(|(_, _, v)| f.closed(v).is_zero()));
                if !vanishes {
                    return Err(refuse(format!(
                        "entry {entry} {particles:?} {orders:?}: the expected contributions do not vanish and no rule was written"
                    )));
                }
                continue;
            };
            let rule = rules
                .get(name)
                .ok_or_else(|| refuse(format!("the rule {name} is not in the final document")))?;
            let texts = |k: &str| -> Option<Vec<String>> {
                match rule.get(k) {
                    Some(Json::Array(xs)) => xs
                        .iter()
                        .map(|x| match x {
                            Json::Str(s) => Some(s.clone()),
                            _ => None,
                        })
                        .collect(),
                    _ => None,
                }
            };
            let (Some(colours), Some(lnames), Some(Json::Array(rows))) = (
                texts("color_structures"),
                texts("lorentz_structures"),
                rule.get("couplings"),
            ) else {
                return Err(refuse(format!("the rule {name} cannot be read")));
            };
            let mut fin: Vec<(String, String, String)> = Vec::new();
            for (i, row) in rows.iter().enumerate() {
                let Json::Array(row) = row else {
                    return Err(refuse(format!("the rule {name}: a coupling row")));
                };
                for (j, g) in row.iter().enumerate() {
                    match g {
                        Json::Null => {}
                        Json::Str(g) => {
                            let (Some(c), Some(l)) = (colours.get(i), lnames.get(j)) else {
                                return Err(refuse(format!(
                                    "the rule {name}: a cell outside its structures"
                                )));
                            };
                            let (Some(l), Some(e)) = (lor.get(l), cpl.get(g)) else {
                                return Err(refuse(format!(
                                    "the rule {name}: the structure {l} or the coupling {g} is not in the final document"
                                )));
                            };
                            fin.push((c.clone(), l.clone(), e.clone()));
                        }
                        _ => return Err(refuse(format!("the rule {name}: a cell {g:?}"))),
                    }
                }
            }
            let mut exp: Vec<(String, String, String)> = Vec::new();
            for (c, l, v) in cells {
                if v.is_zero() {
                    continue;
                }
                let l = before.get(l.as_str()).ok_or_else(|| {
                    refuse(format!(
                        "the rule {name}: an expected structure {l} unknown"
                    ))
                })?;
                exp.push((
                    c.clone(),
                    (*l).to_owned(),
                    scalar_string(v.as_view(), &self.table)?,
                ));
            }
            if !same_rule_value(&exp, &fin) {
                return Err(refuse(format!(
                    "the rule {name} (entry {entry} {particles:?} {orders:?}): its final matrix is not the sum of its expected contributions ({} expected cells, {} final cells)",
                    exp.len(),
                    fin.len()
                )));
            }
        }
        Ok(())
    }

    /// The registry id of a direction (its canonical network).
    fn index_direction(&mut self, prod: &IndexProduct) -> usize {
        if let Some(&g) = self.index_ids.get(&prod.bytes) {
            return g;
        }
        let (pending, _) = self.index.as_mut().expect("index layout");
        let g = pending.directions.len();
        pending.directions.push(prod.network.clone());
        self.index_ids.insert(prod.bytes.clone(), g);
        g
    }

    /// The group-zero decision of a value over its open group labels (an
    /// operator term or a whole vertex class dropped when it vanishes by the
    /// Lie algebra): the group tables of every field of
    /// [`crate::exact::decision_fields`] (plus embedding), zero only if zero in
    /// every field, a disagreement refused by name ([`WriterError::Fields`]).
    fn group_zero(
        &self,
        identity: crate::certificate::Identity,
        operand: Option<crate::certificate::Operand>,
        value: &Atom,
        group_labels: &[Atom],
    ) -> Result<bool, WriterError> {
        group_zero_in(
            &self.groups,
            &mut self.group_memos.borrow_mut(),
            value,
            group_labels,
            identity,
            operand,
        )
    }

    /// The exact zero test of a vertex value at the components (fingerprints in every dimension of the
    /// options, in every field of [`crate::exact::decision_fields`]: non-zero only if non-zero in
    /// every field, the fields disagreeing refused by name; `pi` at a fixed integer).
    ///
    /// AT ITS BOUNDARY (`WriterNonzero`): the outcome of every field is recorded under `identity` with
    /// `operand` (holds: dropped; fails: kept; the fields disagreeing: refused by name).
    fn nonzero(
        &self,
        identity: crate::certificate::Identity,
        operand: crate::certificate::Operand,
        value: &Atom,
        cls: &[String],
        comps: &[Vec<(usize, usize)>],
    ) -> Result<bool, WriterError> {
        use crate::certificate::{Disposition, Verdict};
        let numeric;
        let value = match &self.form {
            Some(form) if form.has_parameters(value) => {
                numeric = form.numeric(value);
                &numeric
            }
            _ => value,
        };
        let mut zero = vec![true; crate::exact::decision_fields().len()];
        // The dimensions each field actually evaluated (a flag no evaluation touched is no evidence)
        let mut evaluated: Vec<std::collections::BTreeSet<usize>> =
            vec![std::collections::BTreeSet::new(); zero.len()];
        for (i, fp) in &self.fps {
            if !zero[*i] {
                continue;
            }
            let smp = component_samples(fp, cls, comps, self.options.samples, 1)?;
            let values = fp.evaluate(value, &smp)?;
            if !values.is_empty() {
                evaluated[*i].insert(fp.dimension());
            }
            if values.iter().any(|&x| x != 0) {
                zero[*i] = false;
            }
        }
        if let Some(i) = evaluated
            .iter()
            .position(std::collections::BTreeSet::is_empty)
        {
            return Err(WriterError::Options(format!(
                "EmptySamplingDomain: field {i} of the zero test evaluated nothing (refused)"
            )));
        }
        let dims: Vec<usize> = evaluated
            .iter()
            .flatten()
            .copied()
            .collect::<std::collections::BTreeSet<usize>>()
            .into_iter()
            .collect();
        let _ = self.pi_value;
        let samples = format!(
            "fingerprints in the dimensions evaluated {dims:?}, {} samples per component",
            self.options.samples
        );
        let verdict = crate::exact::fields_verdict(&zero);
        crate::certificate::certify_outcomes(
            identity,
            "the rule's value vanishes at this component",
            match verdict {
                Ok(true) => Disposition::Discarded,
                _ => Disposition::Kept,
            },
            match &verdict {
                Ok(true) => Verdict::Holds,
                Ok(false) => Verdict::Fails,
                Err(r) => Verdict::Refused {
                    name: crate::certificate::RefusalName::from(r),
                    detail: r.to_string(),
                },
            },
            Some(operand),
            &zero,
            &dims,
            &samples,
        );
        let zero = verdict.map_err(WriterError::Fields)?;
        Ok(!zero)
    }

    fn lorentz_structure(
        &mut self,
        factors: &[Atom],
        leg_index: &HashMap<String, String>,
        spins: &[i64],
    ) -> Result<(String, bool, i64), WriterError> {
        let mut pr = Printer::new(leg_index, false, false);
        let mut pieces = Vec::new();
        for fa in factors {
            pieces.extend(pr.pieces(fa.as_view())?);
        }
        let text = pr.render(&pieces);
        let key = (text.clone(), spins.to_vec());
        if !self.lorentz_index.contains_key(&key) {
            let name = format!("L{}", self.lorentz.len() + 1);
            self.lorentz.push((
                name.clone(),
                Json::Object(vec![
                    ("name".into(), Json::str(&name)),
                    (
                        "spins".into(),
                        Json::Array(spins.iter().map(|s| Json::Int(*s)).collect()),
                    ),
                    ("structure".into(), Json::str(&text)),
                ]),
            ));
            self.lorentz_index.insert(key.clone(), name);
        }
        Ok((
            self.lorentz_index[&key].clone(),
            pr.marked(heads::HAT)?,
            pr.sign,
        ))
    }

    fn coupling(
        &mut self,
        expr: &Atom,
        orders: &[(String, i64)],
        laurent_block: bool,
    ) -> Result<String, WriterError> {
        let text = scalar_string(expr.as_view(), &self.table)?;
        let key = (text.clone(), orders.to_vec());
        let laurent_block =
            laurent_block || expr.contains_symbol(eps()) || expr.contains_symbol(evanescent_tag());
        if let Some(n) = self.coupling_index.get(&key) {
            return Ok(n.clone());
        }
        let name = format!("GC_{}", self.couplings.len() + 1);
        let mut rec = Json::Object(vec![
            ("name".into(), Json::str(&name)),
            ("expression".into(), Json::Str(text)),
            (
                "orders".into(),
                Json::Array(
                    orders
                        .iter()
                        .map(|(o, n)| Json::Array(vec![Json::str(o), Json::Int(*n)]))
                        .collect(),
                ),
            ),
            ("value".into(), Json::Null),
        ]);
        if laurent_block {
            let mut terms = Json::object();
            for (k, c) in laurent(expr) {
                terms.set(
                    &k.to_string(),
                    Json::Str(scalar_string(c.as_view(), &self.table)?),
                );
            }
            rec.set(
                "laurent",
                Json::Object(vec![
                    ("variable".into(), Json::str(&self.options.regulator)),
                    ("terms".into(), terms),
                ]),
            );
        }
        self.couplings.push(rec);
        for (o, _) in orders {
            self.used_orders.insert(o.clone());
        }
        self.coupling_index.insert(key, name.clone());
        Ok(name)
    }

    #[allow(clippy::too_many_arguments)]
    fn emit(
        &mut self,
        entry: &StoreEntry,
        cls: &[String],
        choice: &[Vec<usize>],
        comps: &[Vec<(usize, usize)>],
        role: &str,
        acc: Accumulator,
        evanescent: bool,
    ) -> Result<(), WriterError> {
        let particles: Vec<String> = cls
            .iter()
            .zip(choice)
            .map(|(f, c)| self.layout().particle_name(f, c))
            .collect();
        // THE BOUNDARY (WriterNonzero, a discard): every cell of this component is a candidate of the output,
        // registered BEFORE its decision with the operand of its exact value; KEPT once written into the vertex
        // (below), or dropped with an exact witness that its value is the zero form (the coupling expanding to zero;
        // an orders group whose every cell vanishes at the store entry's coefficients)
        type Candidate = (
            Cell,
            crate::certificate::Identity,
            crate::certificate::Operand,
            bool,
        );
        let mut by_orders: BTreeMap<Orders, Vec<Candidate>> = BTreeMap::new();
        for ((orders, colour, lname), expr) in acc {
            let expr = expr.expand();
            let value = match &self.form {
                Some(form) => form.closed(&expr),
                None => expr.clone(),
            };
            let id = self.wid(
                crate::certificate::Boundary::WriterNonzero,
                cls,
                format!("{}|{choice:?}|cell|{orders:?}|{colour}|{lname}", entry.name),
            );
            let op = self.oblige_cell(&id, &value);
            if crate::certificate::plant_skips(&id) {
                continue; // the qualification plant of a silently dropped cell only (never set in production)
            }
            if expr.is_zero() {
                self.erase_cell(id, op, "the cell's coupling expands to the zero expression");
                continue;
            }
            let zero = value.is_zero();
            by_orders
                .entry(orders)
                .or_default()
                .push((((colour, lname), expr), id, op, zero));
        }
        if self.form.is_some() {
            let vanishing: Vec<Orders> = by_orders
                .iter()
                .filter(|(_, cells)| cells.iter().all(|c| c.3))
                .map(|(o, _)| o.clone())
                .collect();
            for o in vanishing {
                for (_, id, op, _) in by_orders.remove(&o).unwrap_or_default() {
                    self.erase_cell(
                        id,
                        op,
                        "every cell of the orders group vanishes at the store entry's coefficients (the closed values, expanded)",
                    );
                }
            }
            if by_orders.is_empty() {
                return Ok(()); // vanishes at the coefficients of the store entry
            }
        }
        if by_orders.is_empty() {
            if self.options.mass_basis.is_some() {
                return Ok(()); // vanishes in the mass basis
            }
            return Err(entry_error(
                &entry.name,
                format!("component vertex {particles:?} is non-zero but its terms cancel"),
            ));
        }
        let laurent_block = entry.loop_order > 0 || entry.keys() != [(0, 0)];
        let base = format!(
            "{}_{}",
            entry.name,
            particles
                .iter()
                .map(|p| p.replace('~', "bar"))
                .collect::<Vec<_>>()
                .join("_")
        );
        let table = self.model.fields();
        let odd: Vec<Json> = cls
            .iter()
            .enumerate()
            .filter(|(_, f)| table.get(f).is_some_and(|i| i.odd))
            .map(|(k, _)| Json::Int(k as i64))
            .collect();
        let several = by_orders.len() > 1;
        for (n, (orders, entries)) in by_orders.into_iter().enumerate() {
            let mut colours: Vec<String> = Vec::new();
            let mut lorentz: Vec<String> = Vec::new();
            for (((c, l), _), ..) in &entries {
                if !colours.contains(c) {
                    colours.push(c.clone());
                }
                if !lorentz.contains(l) {
                    lorentz.push(l.clone());
                }
            }
            let mut matrix = Vec::new();
            for c in &colours {
                let mut row = Vec::new();
                for l in &lorentz {
                    match entries
                        .iter()
                        .find(|(((cc, ll), _), ..)| cc == c && ll == l)
                    {
                        Some(((_, e), ..)) => {
                            row.push(Json::Str(self.coupling(e, &orders, laurent_block)?))
                        }
                        None => row.push(Json::Null),
                    }
                }
                matrix.push(Json::Array(row));
            }
            let name = if several {
                format!("{base}_{}", n + 1)
            } else {
                base.clone()
            };
            if self.reverse_vertices.iter().any(|(k, _)| *k == name) {
                return Err(entry_error(
                    &entry.name,
                    format!("the vertex name {name} is not unique"),
                ));
            }
            self.vertices.push(Json::Object(vec![
                ("name".into(), Json::str(&name)),
                (
                    "particles".into(),
                    Json::Array(particles.iter().map(Json::str).collect()),
                ),
                (
                    "color_structures".into(),
                    Json::Array(colours.iter().map(Json::str).collect()),
                ),
                (
                    "lorentz_structures".into(),
                    Json::Array(lorentz.iter().map(Json::str).collect()),
                ),
                ("couplings".into(), Json::Array(matrix)),
                ("loop_order".into(), Json::Int(entry.loop_order.into())),
                ("role".into(), Json::str(role)),
                ("operator".into(), Json::str(&entry.name)),
                ("grassmann_order".into(), Json::Array(odd.clone())),
            ]));
            let mut record = Json::Object(vec![
                ("entry".into(), Json::str(&entry.name)),
                ("loop_order".into(), Json::Int(entry.loop_order.into())),
                ("role".into(), Json::str(role)),
                (
                    "fields".into(),
                    Json::Array(cls.iter().map(Json::str).collect()),
                ),
                (
                    "components".into(),
                    Json::Array(
                        comps
                            .iter()
                            .map(|leg| {
                                Json::Array(
                                    leg.iter()
                                        .map(|(s, c)| {
                                            Json::Array(vec![
                                                Json::Int(*s as i64),
                                                Json::Int(*c as i64),
                                            ])
                                        })
                                        .collect(),
                                )
                            })
                            .collect(),
                    ),
                ),
                (
                    "particles".into(),
                    Json::Array(particles.iter().map(Json::str).collect()),
                ),
                (
                    "orders".into(),
                    Json::Array(
                        orders
                            .iter()
                            .map(|(o, k)| Json::Array(vec![Json::str(o), Json::Int(*k)]))
                            .collect(),
                    ),
                ),
                (
                    "powers".into(),
                    Json::Array(
                        entry
                            .powers()
                            .into_iter()
                            .map(|p| Json::Int(p.into()))
                            .collect(),
                    ),
                ),
                ("evanescent".into(), Json::Bool(evanescent)),
            ]);
            if let Some(keys) = tagged_keys(entry) {
                record.set("keys", keys);
            }
            // The address of the rule of this (entry, particles, orders) group in the final document
            self.vertex_names.insert(
                (entry.name.clone(), particles.clone(), orders.clone()),
                name.clone(),
            );
            self.reverse_vertices.push((name, record));
            // The cells written into this vertex are present in the result
            for (_, id, _, _) in &entries {
                self.keep(id);
            }
        }
        Ok(())
    }

    // -------------------------------------------------------------------- document

    fn regularization(&self) -> Result<Json, WriterError> {
        let opt = self.options;
        let mut block = Json::Object(vec![
            ("scheme".into(), Json::str("BMHV")),
            ("epsilon".into(), Json::str(&opt.regulator)),
            ("evanescent_tag".into(), Json::str(&opt.tag)),
            ("dimension".into(), Json::str(&opt.dimension)),
            ("hat_dimension".into(), Json::str(&opt.hat_dimension)),
        ]);
        let mut names = vec![
            opt.regulator.clone(),
            opt.tag.clone(),
            opt.dimension.clone(),
            opt.hat_dimension.clone(),
        ];
        if let Some(s) = &opt.scale {
            block.set("renormalization_scale", Json::str(s));
            names.push(s.clone());
        }
        let params: BTreeSet<&String> = self
            .table
            .values()
            .filter(|s| s.kind != SymKind::Regulator)
            .map(|s| &s.ufo)
            .collect();
        let clash: BTreeSet<&String> = names
            .iter()
            .filter(|n| names.iter().filter(|m| m == n).count() > 1 || params.contains(n))
            .collect();
        if !clash.is_empty() {
            return Err(WriterError::Options(format!(
                "regularization symbols {clash:?} are not distinct or name parameters"
            )));
        }
        block.set("renormalization_scheme", Json::str("MSbar"));
        Ok(block)
    }

    fn parameter_records(&self) -> Vec<Json> {
        let mut params = vec![parameter_record("ZERO", "internal", 0.0, None, None)];
        let mut n = 0;
        for s in &self.table_order {
            let r = &self.table[s];
            if !matches!(
                r.kind,
                SymKind::Coupling | SymKind::Parameter | SymKind::GaugeParameter
            ) {
                continue;
            }
            if self.options.substitutions.iter().any(|(k, _)| *k == r.ufo) {
                continue;
            }
            n += 1;
            params.push(parameter_record(
                &r.ufo,
                "external",
                1.0,
                Some("HEPKITRENORM"),
                Some(n),
            ));
        }
        params.extend(self.flavour.externals.iter().cloned());
        params.extend(self.flavour.internals.iter().cloned());
        if let Some(form) = &self.form {
            params.extend(form.records.iter().cloned());
        }
        params
    }

    fn document(&mut self, particles: Vec<Json>, props: Vec<Json>) -> Result<Json, WriterError> {
        let model = self.model;
        let opt = self.options;
        let on = &opt.orders;
        let kind_of = |name: &str| -> &'static str {
            if *name == on.breaking {
                "insertion"
            } else if *name == on.source {
                "source"
            } else if *name == on.loop_order {
                "loop_counterterm"
            } else if *name == on.singular || *name == on.finite {
                "role"
            } else {
                "coupling"
            }
        };
        let mut orders = Vec::new();
        let mut reverse_orders = Json::object();
        for (k, name) in self.used_orders.iter().enumerate() {
            let kind = kind_of(name);
            let mut o = Json::Object(vec![
                ("name".into(), Json::str(name)),
                ("expansion_order".into(), Json::Int(99)),
                ("hierarchy".into(), Json::Int(k as i64 + 1)),
                ("kind".into(), Json::str(kind)),
            ]);
            if kind == "role" {
                o.set(
                    "role",
                    Json::str(if *name == on.singular {
                        "ct_singular"
                    } else {
                        "ct_finite"
                    }),
                );
            }
            orders.push(o);
            reverse_orders.set(name, Json::Object(vec![("kind".into(), Json::str(kind))]));
        }
        let known: BTreeSet<&str> = self
            .store
            .entries()
            .iter()
            .map(|e| e.name.as_str())
            .collect();
        let unknown: Vec<&String> = opt
            .operators
            .iter()
            .map(|(k, _)| k)
            .filter(|k| !known.contains(k.as_str()))
            .collect();
        if !unknown.is_empty() {
            return Err(WriterError::Options(format!(
                "WriterOptions.operators names entries that are not written and not in the store: {unknown:?}"
            )));
        }
        let mut operators = Vec::new();
        let mut annotations = Json::object();
        for e in &self.entries {
            let rules: Vec<Json> = self
                .vertices
                .iter()
                .filter(|v| v.get("operator") == Some(&Json::str(&e.name)))
                .filter_map(|v| v.get("name").cloned())
                .collect();
            let mut meta = opt
                .operators
                .iter()
                .find(|(k, _)| *k == e.name)
                .map(|(_, v)| v.clone())
                .unwrap_or_else(Json::object);
            let definition = match &mut meta {
                Json::Object(items) => {
                    let pos = items.iter().position(|(k, _)| k == "definition");
                    pos.map(|p| items.remove(p).1)
                }
                _ => None,
            };
            let mut record = Json::Object(vec![
                ("name".into(), Json::str(&e.name)),
                ("loop_order".into(), Json::Int(e.loop_order.into())),
                ("role".into(), Json::str(e.role.as_str())),
                ("description".into(), Json::str(&e.description)),
            ]);
            if let Some(d) = definition {
                let text = match d {
                    Json::Str(s) => s,
                    other => other.dumps(None, false),
                };
                record.set("definition", Json::Str(text));
            }
            record.set("vertex_rules", Json::Array(rules));
            operators.push(record);
            let mut ann = Json::Object(vec![(
                "laurent_powers".into(),
                Json::Array(
                    e.powers()
                        .into_iter()
                        .map(|p| Json::Int(p.into()))
                        .collect(),
                ),
            )]);
            if e.bookkeeping != Bookkeeping::Common {
                ann.set("bookkeeping", Json::str(e.bookkeeping.as_str()));
            }
            if e.bookkeeping == Bookkeeping::B && e.vertex {
                ann.set("insertion_only", Json::Bool(true));
            }
            if let Some(keys) = tagged_keys(e) {
                ann.set("laurent_keys", keys);
            }
            if let Json::Object(items) = meta {
                for (k, v) in items {
                    ann.set(&k, v);
                }
            }
            annotations.set(&e.name, ann);
        }
        let name = opt
            .name
            .clone()
            .unwrap_or_else(|| format!("{}_bmhv", model.name()));
        let mut reverse_parameters = Json::object();
        for s in &self.table_order {
            let r = &self.table[s];
            match r.kind {
                SymKind::Coupling | SymKind::Parameter | SymKind::GaugeParameter => {
                    if !opt.substitutions.iter().any(|(k, _)| *k == r.ufo) {
                        let kind = match r.kind {
                            SymKind::Coupling => "coupling",
                            SymKind::Parameter => "parameter",
                            _ => "gauge_parameter",
                        };
                        reverse_parameters.set(
                            &r.ufo,
                            Json::Array(vec![Json::str(kind), Json::str(&r.reference)]),
                        );
                    }
                }
                SymKind::Regulator => {
                    reverse_parameters.set(
                        &r.ufo,
                        Json::Array(vec![Json::str("regulator"), Json::str(&r.reference)]),
                    );
                }
                SymKind::Constant | SymKind::Flavour => {}
            }
        }
        let form_reverse = self
            .form
            .as_ref()
            .map(|f| f.reverse.clone())
            .unwrap_or_default();
        for (ufo, (kind, reference)) in form_reverse.iter().chain(&self.flavour.reverse) {
            reverse_parameters.set(
                ufo,
                Json::Array(vec![Json::str(kind), Json::str(reference)]),
            );
        }
        let reverse = Json::Object(vec![
            (
                "particles".into(),
                Json::Object(self.reverse_particles.clone()),
            ),
            (
                "vertices".into(),
                Json::Object(self.reverse_vertices.clone()),
            ),
            (
                "propagators".into(),
                Json::Object(self.reverse_propagators.clone()),
            ),
            ("parameters".into(), reverse_parameters),
            ("orders".into(), reverse_orders),
        ]);
        let mut ext = Json::Object(vec![
            ("writer".into(), Json::str("hepkit_renorm.output")),
            ("schema".into(), Json::str("v2")),
            (
                "conventions".into(),
                Json::str(
                    "vertex = i V (package leg order); grassmann_order = the odd legs in that order; P(mu,k) incoming momentum of leg k",
                ),
            ),
            ("reverse_map".into(), reverse),
        ]);
        if !self.auxiliary.is_empty() {
            let mut aux = Json::object();
            for e in &self.auxiliary.clone() {
                let mut rec = auxiliary_record(e);
                if let Some(mut form) = self.form.take() {
                    let ctx = params::Ctx {
                        model: self.model,
                        store: self.store,
                        table: &self.table,
                        subs: &self.subs,
                    };
                    let table = form.table(&ctx, e);
                    self.form = Some(form);
                    rec.set("coefficients", table?);
                }
                aux.set(&e.name, rec);
            }
            ext.set("auxiliary", aux);
        }
        if opt.insertion_model {
            let mut block = Json::Object(vec![
                ("physical".into(), Json::Bool(false)),
                (
                    "description".into(),
                    Json::str(
                        "not a physical model: the renormalised model plus the bookkeeping-B* remainders E<L> (role ct_finite) and hatDelta<L> (role breaking), one operator per loop order, inserted into the graphs of the higher orders only",
                    ),
                ),
                (
                    "remainders".into(),
                    Json::Array(
                        self.entries
                            .iter()
                            .filter(|e| e.bookkeeping == Bookkeeping::B)
                            .map(|e| Json::str(&e.name))
                            .collect(),
                    ),
                ),
            ]);
            if !self.antighost_images.is_empty() {
                block.set(
                    "antighost_images",
                    Json::Object(self.antighost_images.clone()),
                );
            }
            ext.set("insertion_model", block);
            ext.set("header", self.header());
        }
        if let Some(mut form) = self.form.take() {
            let ctx = params::Ctx {
                model: self.model,
                store: self.store,
                table: &self.table,
                subs: &self.subs,
            };
            let blocks = form.extension(&ctx);
            self.form = Some(form);
            for (k, v) in blocks? {
                ext.set(&k, v);
            }
        }
        let (flavour_block, flavour_internals) = self.flavour_block()?;
        if let Some(meta) = self.flavour_metadata() {
            ext.set("flavour", meta);
        }
        ext.set(
            "regularization",
            Json::Object(vec![("sterile_partners".into(), Json::Bool(true))]),
        );
        ext.set("operators", annotations);
        let gauge_groups: Vec<Json> = model
            .group()
            .factors()
            .iter()
            .map(|fa| {
                Json::Object(vec![
                    ("name".into(), Json::str(fa.name())),
                    (
                        "kind".into(),
                        Json::str(if fa.is_abelian() { "U1" } else { "SU" }),
                    ),
                    ("n".into(), Json::Int(fa.n() as i64)),
                    ("coupling".into(), Json::str(fa.coupling())),
                    (
                        "native".into(),
                        if Some(fa.name()) == self.native.as_deref() {
                            Json::str("color")
                        } else {
                            Json::Null
                        },
                    ),
                ])
            })
            .collect();
        let regularization = self.regularization()?;
        let mut parameters = self.parameter_records();
        parameters.extend(flavour_internals);
        let mut doc = Json::Object(vec![
            ("schema_version".into(), Json::Int(2)),
            ("name".into(), Json::Str(name)),
            ("restriction".into(), Json::Null),
            ("orders".into(), Json::Array(orders)),
            ("parameters".into(), Json::Array(parameters)),
            ("particles".into(), Json::Array(particles)),
            ("propagators".into(), Json::Array(props)),
            (
                "lorentz_structures".into(),
                Json::Array(self.lorentz.iter().map(|(_, j)| j.clone()).collect()),
            ),
            ("couplings".into(), Json::Array(self.couplings.clone())),
            ("vertex_rules".into(), Json::Array(self.vertices.clone())),
            ("regularization".into(), regularization),
            ("gauge_groups".into(), Json::Array(gauge_groups)),
            ("operators".into(), Json::Array(operators)),
        ]);
        if let Some(b) = flavour_block {
            doc.set("flavour", b);
        }
        doc.set(
            "extensions",
            Json::Object(vec![("hepkit_renorm".into(), ext)]),
        );
        Ok(doc)
    }

    /// The format's `flavour` block and the internal parameters it needs (the
    /// oracle's `flavour_block`); `None` without flavour matrices.
    fn flavour_block(&self) -> Result<(Option<Json>, Vec<Json>), WriterError> {
        let model = self.model;
        if model.flavour_matrices().is_empty() {
            return Ok((None, Vec::new()));
        }
        let n = model.generations();
        let basis = self.options.mass_basis.as_ref();
        let mut matrices = Vec::new();
        let mut internals = Vec::new();
        for m in model.flavour_matrices() {
            let name = &m.name;
            let diagonal = basis.is_some_and(|b| b.diagonal.contains(name));
            let mut rows = Vec::new();
            for i in 0..n {
                let mut row = Vec::new();
                for j in 0..n {
                    row.push(if diagonal {
                        if i == j {
                            Json::Str(entry_name(name, &[i]))
                        } else {
                            Json::Null
                        }
                    } else {
                        Json::Str(entry_name(name, &[i, j]))
                    });
                }
                rows.push(Json::Array(row));
            }
            if basis.is_some() && !diagonal {
                for i in 0..n {
                    for j in 0..n {
                        let value = self.flavour.letters[&(name.clone(), false, i, j)].expand();
                        internals.push(record(
                            &entry_name(name, &[i, j]),
                            "internal",
                            "complex",
                            if i == j { 1.0 } else { 0.0 },
                            None,
                            None,
                            Some(scalar_string(value.as_view(), &self.table)?),
                        ));
                    }
                }
            }
            matrices.push(Json::Object(vec![
                ("name".into(), Json::str(name)),
                ("rows".into(), Json::Int(n as i64)),
                ("cols".into(), Json::Int(n as i64)),
                ("entries".into(), Json::Array(rows)),
            ]));
        }
        Ok((
            Some(Json::Object(vec![
                ("families".into(), Json::Int(n as i64)),
                ("matrices".into(), Json::Array(matrices)),
            ])),
            internals,
        ))
    }

    /// The writer's flavour metadata (`extensions.hepkit_renorm.flavour`).
    fn flavour_metadata(&self) -> Option<Json> {
        let model = self.model;
        if model.flavour_matrices().is_empty() {
            return None;
        }
        let real_of = |name: &str| {
            model
                .spec()
                .parameters
                .iter()
                .any(|p| p.name == name && p.real)
        };
        Some(Json::Object(vec![
            ("generations".into(), Json::Int(model.generations() as i64)),
            (
                "multiplets".into(),
                Json::Array(
                    model
                        .flavoured_multiplets()
                        .into_iter()
                        .map(Json::str)
                        .collect(),
                ),
            ),
            (
                "matrices".into(),
                Json::Array(
                    model
                        .flavour_matrices()
                        .iter()
                        .map(|m| {
                            Json::Object(vec![
                                ("name".into(), Json::str(&m.name)),
                                ("row".into(), Json::str(&m.row)),
                                ("column".into(), Json::str(&m.column)),
                                ("real".into(), Json::Bool(real_of(&m.name))),
                                (
                                    "components".into(),
                                    Json::Str(format!("{}_<row>_<column>", m.name)),
                                ),
                                (
                                    "conjugate".into(),
                                    Json::Str(format!(
                                        "complexconjugate({}_<row>_<column>)",
                                        m.name
                                    )),
                                ),
                            ])
                        })
                        .collect(),
                ),
            ),
            (
                "index_convention".into(),
                Json::str(
                    "L contains -y(i,j) fbar_i phi P f_j + h.c.: the first index belongs to the row multiplet (fermion_bar), the second to the column multiplet (fermion); components are 1-based",
                ),
            ),
            ("field_renormalisation".into(), Json::str("hermitian")),
            (
                "mass_basis".into(),
                self.options
                    .mass_basis
                    .as_ref()
                    .map_or(Json::Null, MassBasis::to_json),
            ),
        ]))
    }

    /// The header of an insertion model: the store's format, model, target and the key window of
    /// every entry.
    fn header(&self) -> Json {
        let mut h = self.store.header();
        h.set(
            "written_entries",
            Json::Array(self.entries.iter().map(|e| Json::str(&e.name)).collect()),
        );
        h
    }
}

fn parameter_record(
    name: &str,
    nature: &str,
    value: f64,
    block: Option<&str>,
    code: Option<i64>,
) -> Json {
    record(
        name,
        nature,
        "real",
        value,
        block,
        code.map(|c| vec![c]),
        None,
    )
}

/// A parameter record (the oracle's `_record`).
fn record(
    name: &str,
    nature: &str,
    ptype: &str,
    value: f64,
    block: Option<&str>,
    code: Option<Vec<i64>>,
    expression: Option<String>,
) -> Json {
    Json::Object(vec![
        ("name".into(), Json::str(name)),
        ("lhablock".into(), block.map_or(Json::Null, Json::str)),
        (
            "lhacode".into(),
            code.map_or(Json::Null, |c| {
                Json::Array(c.into_iter().map(Json::Int).collect())
            }),
        ),
        ("nature".into(), Json::str(nature)),
        ("parameter_type".into(), Json::str(ptype)),
        (
            "value".into(),
            Json::Array(vec![Json::Float(value), Json::Float(0.0)]),
        ),
        (
            "expression".into(),
            expression.map_or(Json::Null, Json::Str),
        ),
    ])
}

/// The UFO name of a component (0-based indices written 1-based): `y_u_1_2`, `y_u_3`.
fn entry_name(name: &str, index: &[usize]) -> String {
    let mut s = name.to_owned();
    for i in index {
        let _ = write!(s, "_{}", i + 1);
    }
    s
}

/// The written form of the flavour matrices (the oracle's `_FlavourParameters`):
/// UFO parameters, the writer symbols of the entries `y(i, j)` and
/// `conj(y(i, j))` (or of their mass-basis parametrisation), reverse-map
/// entries and metadata. Empty without flavour matrices.
struct FlavourParams {
    symbols: Vec<(Symbol, SymRecord)>,
    externals: Vec<Json>,
    internals: Vec<Json>,
    reverse: Vec<(String, (String, String))>,
    letters: HashMap<(String, bool, usize, usize), Atom>,
    matrix_of: HashMap<Symbol, String>,
}

fn writer_symbol(name: &str) -> Symbol {
    symbol!(format!("feynkit_renorm_writer::{name}"))
}

impl FlavourParams {
    fn new(model: &Model, options: &WriterOptions) -> Result<Self, WriterError> {
        model.refuse_flavour_trace(
            "writer (flavour matrices as component parameters)",
            "one parameter per matrix entry",
        )?;
        let mut out = FlavourParams {
            symbols: Vec::new(),
            externals: Vec::new(),
            internals: Vec::new(),
            reverse: Vec::new(),
            letters: HashMap::new(),
            matrix_of: HashMap::new(),
        };
        let yukawas: BTreeSet<&str> = model
            .spec()
            .yukawas
            .iter()
            .map(|y| y.coupling.as_str())
            .collect();
        let order_of = |name: &str| {
            yukawas
                .contains(name)
                .then(|| options.orders.yukawa.clone())
        };
        for m in model.flavour_matrices() {
            out.matrix_of
                .insert(parameter(model, &m.name)?, m.name.clone());
        }
        let basis = options.mass_basis.as_ref();
        if let Some(b) = basis {
            let covered: BTreeSet<&String> = b
                .diagonal
                .iter()
                .chain(b.mixed.iter().map(|(y, _)| y))
                .collect();
            let all: BTreeSet<&String> = model.flavour_matrices().iter().map(|m| &m.name).collect();
            if covered != all || covered.len() != b.diagonal.len() + b.mixed.len() {
                return Err(WriterError::Options(format!(
                    "the mass basis must list every flavour matrix once: {all:?}"
                )));
            }
        }
        let mut mixing: HashMap<String, Mixing> = HashMap::new();
        let unitaries: BTreeSet<&String> = basis
            .map(|b| b.mixed.iter().map(|(_, v)| v).collect())
            .unwrap_or_default();
        for v in unitaries {
            let entries = out.unitary(v, model.generations())?;
            mixing.insert(v.clone(), entries);
        }
        let n = model.generations();
        let real_of = |name: &str| {
            model
                .spec()
                .parameters
                .iter()
                .any(|p| p.name == name && p.real)
        };
        for m in model.flavour_matrices() {
            let name = &m.name;
            let order = order_of(name);
            let block = name.to_uppercase();
            match basis {
                None => {
                    let real = real_of(name);
                    for i in 0..n {
                        for j in 0..n {
                            let ufo = entry_name(name, &[i, j]);
                            let reference = format!("{name}({},{})", i + 1, j + 1);
                            let s = out.symbol(&ufo, false, &reference, order.clone());
                            out.letters
                                .insert((name.clone(), false, i, j), Atom::var(s));
                            out.reverse
                                .push((ufo.clone(), ("matrix_entry".into(), reference.clone())));
                            let code = Some(vec![i as i64 + 1, j as i64 + 1]);
                            if real {
                                out.externals.push(record(
                                    &ufo,
                                    "external",
                                    "real",
                                    1.0,
                                    Some(&block),
                                    code,
                                    None,
                                ));
                                continue;
                            }
                            let c = out.symbol(&ufo, true, &reference, order.clone());
                            out.letters.insert((name.clone(), true, i, j), Atom::var(c));
                            for (part, blk) in [("Re", block.clone()), ("Im", format!("IM{block}"))]
                            {
                                out.externals.push(record(
                                    &format!("{part}_{ufo}"),
                                    "external",
                                    "real",
                                    if part == "Re" { 1.0 } else { 0.0 },
                                    Some(&blk),
                                    code.clone(),
                                    None,
                                ));
                                out.reverse.push((
                                    format!("{part}_{ufo}"),
                                    (
                                        format!(
                                            "matrix_entry_{}",
                                            if part == "Re" { "real" } else { "imaginary" }
                                        ),
                                        reference.clone(),
                                    ),
                                ));
                            }
                            out.internals.push(record(
                                &ufo,
                                "internal",
                                "complex",
                                1.0,
                                None,
                                None,
                                Some(format!("Re_{ufo}+{I_TEXT}*Im_{ufo}")),
                            ));
                        }
                    }
                }
                Some(b) => {
                    let unitary = b
                        .mixed
                        .iter()
                        .find(|(y, _)| y == name)
                        .map(|(_, v)| &mixing[v]);
                    for k in 0..n {
                        let ufo = entry_name(name, &[k]);
                        let reference = format!("{name}({},{})", k + 1, k + 1);
                        let mut rec = SymRecord {
                            ufo: ufo.clone(),
                            kind: SymKind::Flavour,
                            reference: reference.clone(),
                            order: order.clone(),
                            orders: Vec::new(),
                        };
                        rec.kind = SymKind::Flavour;
                        let y = writer_symbol(&ufo);
                        out.symbols.push((y, rec));
                        out.externals.push(record(
                            &ufo,
                            "external",
                            "real",
                            1.0,
                            Some(&block),
                            Some(vec![k as i64 + 1, k as i64 + 1]),
                            None,
                        ));
                        out.reverse
                            .push((ufo.clone(), ("mass_basis_eigenvalue".into(), reference)));
                        for i in 0..n {
                            for conj in [false, true] {
                                let value = match unitary {
                                    None if i == k => Atom::var(y),
                                    None => Atom::Zero,
                                    Some(u) => {
                                        let (v, vb) = &u[&(i, k)];
                                        (if conj { vb } else { v }).clone() * Atom::var(y)
                                    }
                                };
                                out.letters.insert((name.clone(), conj, i, k), value);
                            }
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    fn symbol(
        &mut self,
        ufo: &str,
        conjugate: bool,
        reference: &str,
        order: Option<String>,
    ) -> Symbol {
        let s = writer_symbol(&format!("{}{ufo}", if conjugate { "conj__" } else { "" }));
        self.symbols.push((
            s,
            SymRecord {
                ufo: if conjugate {
                    format!("complexconjugate({ufo})")
                } else {
                    ufo.to_owned()
                },
                kind: SymKind::Flavour,
                reference: reference.to_owned(),
                order,
                orders: Vec::new(),
            },
        ));
        s
    }

    /// The standard parametrisation of an `n x n` mixing matrix (the oracle's
    /// `_unitary`): records, symbols and the entries `(V_ij, conj(V_ij))`.
    fn unitary(&mut self, name: &str, n: usize) -> Result<Mixing, WriterError> {
        if n != 2 && n != 3 {
            return Err(WriterError::Unsupported(format!(
                "the standard parametrisation of a {n} x {n} mixing matrix"
            )));
        }
        let angles: Vec<&str> = if n == 2 {
            vec!["s12"]
        } else {
            vec!["s12", "s23", "s13"]
        };
        let sym = |k: &str| writer_symbol(&format!("{name}_{k}"));
        let mut table: HashMap<Symbol, SymRecord> = HashMap::new();
        let mut ext = Vec::new();
        let mut internal = Vec::new();
        for (k, a) in angles.iter().enumerate() {
            ext.push(record(
                &format!("{name}_{a}"),
                "external",
                "real",
                0.0,
                Some(&name.to_uppercase()),
                Some(vec![k as i64 + 1]),
                None,
            ));
        }
        for a in &angles {
            internal.push(record(
                &format!("{name}_c{}", &a[1..]),
                "internal",
                "real",
                1.0,
                None,
                None,
                Some(format!("(1-{name}_{a}^2)^(1/2)")),
            ));
        }
        let add = |table: &mut HashMap<Symbol, SymRecord>, k: &str, kind_ref: String| {
            table.insert(
                sym(k),
                SymRecord {
                    ufo: format!("{name}_{k}"),
                    kind: SymKind::Flavour,
                    reference: kind_ref,
                    order: None,
                    orders: Vec::new(),
                },
            );
        };
        for a in &angles {
            add(&mut table, a, format!("{name}:{a}"));
            let c = format!("c{}", &a[1..]);
            add(&mut table, &c, format!("{name}:{c}"));
        }
        let v = |k: &str| Atom::var(sym(k));
        let entries: Vec<((usize, usize), Atom)> = if n == 2 {
            let (s12, c12) = (v("s12"), v("c12"));
            vec![
                ((0, 0), c12.clone()),
                ((0, 1), s12.clone()),
                ((1, 0), -s12),
                ((1, 1), c12),
            ]
        } else {
            ext.push(record(
                &format!("{name}_delta"),
                "external",
                "real",
                0.0,
                Some(&name.to_uppercase()),
                Some(vec![4]),
                None,
            ));
            internal.push(record(
                &format!("{name}_phase"),
                "internal",
                "complex",
                1.0,
                None,
                None,
                Some(format!("exp({I_TEXT}*{name}_delta)")),
            ));
            add(&mut table, "phase", format!("{name}:phase"));
            let bar = writer_symbol(&format!("conj__{name}_phase"));
            table.insert(
                bar,
                SymRecord {
                    ufo: format!("complexconjugate({name}_phase)"),
                    kind: SymKind::Flavour,
                    reference: format!("{name}:phase"),
                    order: None,
                    orders: Vec::new(),
                },
            );
            let (s12, s23, s13, c12, c23, c13, e) = (
                v("s12"),
                v("s23"),
                v("s13"),
                v("c12"),
                v("c23"),
                v("c13"),
                v("phase"),
            );
            let eb = Atom::var(bar);
            vec![
                ((0, 0), &c12 * &c13),
                ((0, 1), &s12 * &c13),
                ((0, 2), &s13 * &eb),
                ((1, 0), -(&s12 * &c23) - &c12 * &s23 * &s13 * &e),
                ((1, 1), &c12 * &c23 - &s12 * &s23 * &s13 * &e),
                ((1, 2), &s23 * &c13),
                ((2, 0), &s12 * &s23 - &c12 * &c23 * &s13 * &e),
                ((2, 1), -(&c12 * &s23) - &s12 * &c23 * &s13 * &e),
                ((2, 2), &c23 * &c13),
            ]
        };
        let ptype = if n == 2 { "real" } else { "complex" };
        let mut out = HashMap::new();
        for ((i, j), expr) in entries {
            let ufo = entry_name(name, &[i, j]);
            internal.push(record(
                &ufo,
                "internal",
                ptype,
                if i == j { 1.0 } else { 0.0 },
                None,
                None,
                Some(scalar_string(expr.expand().as_view(), &table)?),
            ));
            let s = writer_symbol(&ufo);
            let sb = writer_symbol(&format!("conj__{ufo}"));
            let reference = format!("{name}({},{})", i + 1, j + 1);
            table.insert(
                s,
                SymRecord {
                    ufo: ufo.clone(),
                    kind: SymKind::Flavour,
                    reference: reference.clone(),
                    order: None,
                    orders: Vec::new(),
                },
            );
            if n != 2 {
                table.insert(
                    sb,
                    SymRecord {
                        ufo: format!("complexconjugate({ufo})"),
                        kind: SymKind::Flavour,
                        reference,
                        order: None,
                        orders: Vec::new(),
                    },
                );
            }
            out.insert(
                (i, j),
                (Atom::var(s), Atom::var(if n == 2 { s } else { sb })),
            );
        }
        for rec in ext.iter().chain(&internal) {
            let Some(Json::Str(rn)) = rec.get("name") else {
                continue;
            };
            let found = table.values().find(|r| r.ufo == *rn);
            let (kind, reference) = match found {
                Some(r) if r.reference.contains('(') => {
                    ("mixing_matrix_entry".to_owned(), r.reference.clone())
                }
                Some(r) => ("mixing_parameter".to_owned(), r.reference.clone()),
                None => (
                    "mixing_parameter".to_owned(),
                    format!("{name}:{}", &rn[name.len() + 1..]),
                ),
            };
            self.reverse.push((rn.clone(), (kind, reference)));
        }
        self.externals.extend(ext);
        self.internals.extend(internal);
        let mut syms: Vec<(Symbol, SymRecord)> = table.into_iter().collect();
        syms.sort_by(|a, b| a.1.ufo.cmp(&b.1.ufo));
        self.symbols.extend(syms);
        Ok(out)
    }
}

/// The keys `(r, e)` of an entry with a power of the tag, `None` otherwise.
fn tagged_keys(entry: &StoreEntry) -> Option<Json> {
    entry.keys().iter().any(|k| k.0 > 0).then(|| {
        Json::Array(
            entry
                .keys()
                .iter()
                .map(|(r, e)| Json::Array(vec![Json::Int((*r).into()), Json::Int((*e).into())]))
                .collect(),
        )
    })
}

/// An auxiliary entry in the extension: its record and its Laurent
/// coefficients as canonical density strings (oracle namespaces).
fn auxiliary_record(entry: &StoreEntry) -> Json {
    let mut laurent = Json::object();
    for (k, f) in &entry.laurent {
        laurent.set(
            &crate::store::key_text(*k),
            Json::Str(crate::store::to_oracle_text(
                &f.density().expression().to_canonical_string(),
            )),
        );
    }
    Json::Object(vec![
        ("loop_order".into(), Json::Int(entry.loop_order.into())),
        ("role".into(), Json::str(entry.role.as_str())),
        ("bookkeeping".into(), Json::str(entry.bookkeeping.as_str())),
        ("description".into(), Json::str(&entry.description)),
        ("laurent".into(), laurent),
    ])
}

fn substitute(expr: &Atom, subs: &[(Atom, Atom)]) -> Atom {
    let mut e = expr.clone();
    for (a, b) in subs {
        e = e.replace(a.to_pattern()).with(b.to_pattern());
    }
    e.expand()
}

/// The coefficient of an atom `x` in an expanded sum (terms `c * x`).
fn coefficient_of(expr: &Atom, x: &Atom) -> Atom {
    let mut out = Atom::Zero;
    for t in terms_of(expr.as_view()) {
        let fs = factors_of(t);
        if let Some(pos) = fs.iter().position(|f| f.to_owned() == *x) {
            let mut c = Atom::num(1);
            for (i, f) in fs.iter().enumerate() {
                if i != pos {
                    c *= f.to_owned();
                }
            }
            out += c;
        }
    }
    out
}

/// `expr = R * prod(delta)` with the Kronecker deltas of the internal labels
/// common to all terms; returns `R`.
fn strip_deltas(expr: &Atom, internal: &BTreeSet<String>) -> Result<Atom, WriterError> {
    let h = heads();
    let mut out = Atom::Zero;
    let mut common: Option<Vec<String>> = None;
    let ts = match expr.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        v => vec![v],
    };
    for term in ts {
        let mut keep = Atom::num(1);
        let mut deltas = Vec::new();
        for fa in factors_of(term) {
            let is_internal_delta = matches!(fa, AtomView::Fun(f) if f.get_symbol() == h.delta
                && f.iter().all(|x| internal.contains(&x.to_canonical_string())));
            if is_internal_delta {
                deltas.push(fa.to_canonical_string());
            } else {
                keep *= fa.to_owned();
            }
        }
        deltas.sort();
        match &common {
            None => common = Some(deltas),
            Some(c) if *c == deltas => {}
            Some(_) => {
                return Err(WriterError::Unsupported(
                    "propagator not diagonal in its internal indices".into(),
                ));
            }
        }
        out += keep;
    }
    Ok(out)
}

/// `p(0, a) gamma(a, s, t) -> PSlash(s, t)` in every product.
fn pslash(expr: &Atom) -> Atom {
    let h = heads();
    expr.replace_map(|view, _, out| {
        let AtomView::Mul(m) = view else { return };
        let fs: Vec<AtomView> = m.iter().collect();
        for (i, f) in fs.iter().enumerate() {
            let AtomView::Fun(g) = f else { continue };
            if g.get_symbol() != h.gamma || g.get_nargs() != 3 {
                continue;
            }
            let ga: Vec<AtomView> = g.iter().collect();
            for (j, q) in fs.iter().enumerate() {
                let AtomView::Fun(p) = q else { continue };
                if p.get_symbol() != h.p || p.get_nargs() != 2 {
                    continue;
                }
                let pa: Vec<AtomView> = p.iter().collect();
                if complex_rational(pa[0]).is_some_and(|(re, _)| re.is_zero()) && pa[1] == ga[0] {
                    let mut prod = PSLASH.call((ga[1], ga[2]));
                    for (k, r) in fs.iter().enumerate() {
                        if k != i && k != j {
                            prod *= r.to_owned();
                        }
                    }
                    **out = prod;
                    return;
                }
            }
        }
    })
}

/// A flavour-matrix head `y(..)`, its conjugate `conj(y(..))` or a Kronecker
/// delta whose labels are all flavour labels (or a power of one).
fn is_flavour_factor(fa: AtomView) -> bool {
    let base = match fa {
        AtomView::Pow(p) => p.get_base_exp().0,
        v => v,
    };
    let AtomView::Fun(f) = base else { return false };
    let base = if f.get_symbol() == Symbol::CONJ {
        match f.iter().next() {
            Some(x @ AtomView::Fun(_)) => x,
            _ => return false,
        }
    } else {
        base
    };
    let labels = crate::functional::labels_in(base);
    !labels.is_empty()
        && labels
            .iter()
            .all(|l| label_kind(l.as_view()) == Some(LabelKind::Flavour))
}

/// The Dirac rules of the oracle's readable simplifier (`Simplifier(expand_projectors=False)`
/// of `tensors.py`): single-matrix traces vanish, `gamma5` algebra (`gamma5^2 = 1`, anticommuting
/// with `gammabar`, commuting with `gammahat`, `gamma5 gamma = -gamma gamma5 + 2 gammahat gamma5`),
/// projector algebra (`P P = P`, `PL PR = 0`, `tr P = 2`, `gamma5 P = +-P`) and every projector
/// moved to the right of a gamma (`PL gamma = gammabar PR + gammahat PL`). Gammas are never
/// reordered among themselves. The value is unchanged (identities of the Dirac algebra); the form
/// is the oracle's.
fn dirac_rules() -> &'static [(Atom, Atom)] {
    static RULES: std::sync::LazyLock<Vec<(Atom, Atom)>> = std::sync::LazyLock::new(|| {
        let h = heads();
        let w = |n: &str| Atom::var(symbol!(format!("feynkit_renorm_writer::{n}_")));
        let (a, b, c, m) = (w("a"), w("b"), w("c"), w("m"));
        let g5 = |x: &Atom, y: &Atom| h.gamma5.call((x, y));
        let pl = |x: &Atom, y: &Atom| h.pl.call((x, y));
        let pr = |x: &Atom, y: &Atom| h.pr.call((x, y));
        let gm = |x: &Atom, y: &Atom| h.gamma.call((&m, x, y));
        let gb = |x: &Atom, y: &Atom| h.gammabar.call((&m, x, y));
        let gh = |x: &Atom, y: &Atom| h.gammahat.call((&m, x, y));
        let two = Atom::num(2);
        vec![
            (g5(&a, &a), Atom::Zero),
            (gm(&a, &a), Atom::Zero),
            (gb(&a, &a), Atom::Zero),
            (gh(&a, &a), Atom::Zero),
            (g5(&a, &b) * g5(&b, &c), h.delta.call((&a, &c))),
            (g5(&a, &b) * gb(&b, &c), -(gb(&a, &b) * g5(&b, &c))),
            (g5(&a, &b) * gh(&b, &c), gh(&a, &b) * g5(&b, &c)),
            (
                g5(&a, &b) * gm(&b, &c),
                -(gm(&a, &b) * g5(&b, &c)) + &two * gh(&a, &b) * g5(&b, &c),
            ),
            (pl(&a, &a), two.clone()),
            (pr(&a, &a), two.clone()),
            (pl(&a, &b) * pl(&b, &c), pl(&a, &c)),
            (pr(&a, &b) * pr(&b, &c), pr(&a, &c)),
            (pl(&a, &b) * pr(&b, &c), Atom::Zero),
            (pr(&a, &b) * pl(&b, &c), Atom::Zero),
            (g5(&a, &b) * pl(&b, &c), -pl(&a, &c)),
            (g5(&a, &b) * pr(&b, &c), pr(&a, &c)),
            (pl(&a, &b) * g5(&b, &c), -pl(&a, &c)),
            (pr(&a, &b) * g5(&b, &c), pr(&a, &c)),
            (pl(&a, &b) * gb(&b, &c), gb(&a, &b) * pr(&b, &c)),
            (pr(&a, &b) * gb(&b, &c), gb(&a, &b) * pl(&b, &c)),
            (pl(&a, &b) * gh(&b, &c), gh(&a, &b) * pl(&b, &c)),
            (pr(&a, &b) * gh(&b, &c), gh(&a, &b) * pr(&b, &c)),
            (
                pl(&a, &b) * gm(&b, &c),
                gb(&a, &b) * pr(&b, &c) + gh(&a, &b) * pl(&b, &c),
            ),
            (
                pr(&a, &b) * gm(&b, &c),
                gb(&a, &b) * pl(&b, &c) + gh(&a, &b) * pr(&b, &c),
            ),
        ]
    });
    &RULES
}

/// The oracle's readable form of a vertex value: the Dirac rules and the
/// model's simplifier to a fixpoint, the dummies of every term relabelled
/// canonically (equal terms merge).
fn readable(
    expr: &Atom,
    simp: &crate::groups::builders::Simplifier,
    keep: &[Atom],
) -> Result<Atom, WriterError> {
    let mut e = expr.expand();
    for _ in 0..200 {
        let mut n = e.clone();
        for (lhs, rhs) in dirac_rules() {
            n = n.replace(lhs.to_pattern()).with(rhs.to_pattern()).expand();
        }
        let n = simp.simplify(&n);
        if n == e {
            let mut out = Atom::Zero;
            for t in terms_of(e.as_view()) {
                out += canonical_relabel(&t.to_owned(), keep)?;
            }
            return Ok(out.expand());
        }
        e = n;
    }
    Err(WriterError::Unsupported(
        "the readable form did not reach a fixpoint".into(),
    ))
}

/// The writer's Dirac normalisation of a vertex value (the oracle's readable
/// form: projectors and `gamma5` moved right, single-matrix traces zero, the
/// model's simplifier to a fixpoint, dummies relabelled canonically), with
/// `keep` the labels of the legs. It reproduces the oracle's FORM of a rule; it
/// changes no value (`tests/writer_values.rs`). The simplifier of `groups::builders` has no Dirac
/// rules: a consumer that compares rule forms with the oracle calls this.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{functional::{heads, label}, fields::Space, writer::readable_form};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let h = heads();
/// let (a, b, c) = (label(&Space::Spinor, 1), label(&Space::Spinor, 2), label(&Space::Spinor, 3));
/// // PL PR = 0
/// assert!(readable_form(&model, &(h.pl.call((&a, &b)) * h.pr.call((&b, &c))), &[a.clone(), c.clone()])?.is_zero());
/// # use symbolica::atom::AtomCore;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn readable_form(model: &Model, value: &Atom, keep: &[Atom]) -> Result<Atom, WriterError> {
    readable(value, &crate::groups::builders::simplifier(model), keep)
}

/// The cartesian product of per-leg component lists.
fn product(per_leg: &[Vec<Vec<usize>>]) -> Vec<Vec<Vec<usize>>> {
    let mut out: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for comps in per_leg {
        out = out
            .into_iter()
            .flat_map(|prefix| {
                comps.iter().map(move |c| {
                    let mut p = prefix.clone();
                    p.push(c.clone());
                    p
                })
            })
            .collect();
    }
    out
}

fn row_major(index: &[usize], dims: &[usize]) -> usize {
    index.iter().zip(dims).fold(0, |acc, (i, d)| acc * d + i)
}

/// Fingerprint samples of a leg class with the component slots fixed (the
/// oracle's `component_samples`): leg `j` has its polarisation restricted to
/// component `c` on every slot `s` of `comps[j]`.
fn component_samples(
    fp: &Fingerprinter,
    cls: &[String],
    comps: &[Vec<(usize, usize)>],
    n: usize,
    salt: u64,
) -> Result<Samples, WriterError> {
    let smp = fp.samples(cls, n, salt)?;
    let pols: Vec<FieldArray> = smp
        .polarisations()
        .iter()
        .zip(comps)
        .map(|(pol, cs)| {
            let shape = pol.shape().to_vec();
            FieldArray::from_fn(&shape, |ix| {
                if cs.iter().all(|&(s, c)| ix[1 + s] == c) {
                    pol.get(ix)
                } else {
                    0
                }
            })
        })
        .collect();
    let dim = fp.dimension();
    let mut momenta = Vec::with_capacity(n);
    for s in 0..n {
        let mut legs = Vec::with_capacity(cls.len());
        for k in 1..=cls.len() {
            let arr = smp
                .momenta()
                .get(&k)
                .ok_or_else(|| WriterError::Unsupported(format!("no momentum of leg {k}")))?;
            legs.push((0..dim).map(|c| arr.get(&[s, c])).collect());
        }
        momenta.push(legs);
    }
    Ok(fp.explicit_samples(cls, &momenta, pols, Some(smp.parameters().clone()))?)
}

fn native_factor(model: &Model, choice: &NativeColour) -> Result<Option<String>, WriterError> {
    let factors = model.group().factors();
    match choice {
        NativeColour::None => Ok(None),
        NativeColour::Factor(f) => {
            let fa = model
                .group()
                .factor(f)
                .ok_or_else(|| WriterError::Options(format!("unknown gauge factor {f:?}")))?;
            if fa.is_abelian() || fa.n() != 3 {
                return Err(WriterError::Options("HepKIT colour is SU(3)".into()));
            }
            Ok(Some(f.clone()))
        }
        NativeColour::Auto => {
            let su3: Vec<&str> = factors
                .iter()
                .filter(|f| !f.is_abelian() && f.n() == 3)
                .map(|f| f.name())
                .collect();
            Ok((su3.len() == 1).then(|| su3[0].to_owned()))
        }
    }
}

/// The symbol table (couplings, parameters, the gauge parameter, the regulator,
/// the tag, `pi`) in the oracle's insertion order.
#[allow(clippy::type_complexity)]
fn symbol_table(
    model: &Model,
    options: &WriterOptions,
    flavour: &FlavourParams,
) -> Result<(HashMap<Symbol, SymRecord>, Vec<Symbol>), WriterError> {
    let on = &options.orders;
    let mut table = HashMap::new();
    let mut order = Vec::new();
    let put = |s: Symbol,
               r: SymRecord,
               table: &mut HashMap<Symbol, SymRecord>,
               order: &mut Vec<Symbol>| {
        if table.insert(s, r).is_none() {
            order.push(s);
        }
    };
    for fa in model.group().factors() {
        let s = coupling(model, fa.name())?;
        put(
            s,
            SymRecord {
                ufo: fa.coupling().to_owned(),
                kind: SymKind::Coupling,
                reference: fa.name().to_owned(),
                order: Some(on.gauge.replace("{factor}", fa.name())),
                orders: Vec::new(),
            },
            &mut table,
            &mut order,
        );
    }
    let yukawas: BTreeSet<&str> = model
        .spec()
        .yukawas
        .iter()
        .map(|y| y.coupling.as_str())
        .collect();
    let potential: BTreeSet<&str> = model
        .spec()
        .potential
        .iter()
        .filter(|t| t.bilinears.len() >= 2)
        .map(|t| t.coupling.as_str())
        .collect();
    let gauge = match &model.spec().gauge_fixing {
        GaugeParameter::Parameter(n) => Some(n.clone()),
        GaugeParameter::Number(_) => None,
    };
    for p in &model.spec().parameters {
        if model.is_matrix(&p.name) {
            continue; // written by its entries (FlavourParams)
        }
        if !p.real {
            return Err(WriterError::Unsupported(format!(
                "the complex parameter {}",
                p.name
            )));
        }
        let s = parameter(model, &p.name)?;
        let (kind, ufo) = if gauge.as_deref() == Some(p.name.as_str()) {
            (SymKind::GaugeParameter, p.name.clone())
        } else {
            (SymKind::Parameter, p.name.clone())
        };
        let ord = if yukawas.contains(p.name.as_str()) {
            Some(on.yukawa.clone())
        } else if potential.contains(p.name.as_str()) {
            Some(on.potential.clone())
        } else {
            None
        };
        let reference = if kind == SymKind::GaugeParameter {
            "xi".to_owned()
        } else {
            p.name.clone()
        };
        put(
            s,
            SymRecord {
                ufo,
                kind,
                reference,
                order: ord,
                orders: Vec::new(),
            },
            &mut table,
            &mut order,
        );
    }
    for (s, r) in &flavour.symbols {
        put(*s, r.clone(), &mut table, &mut order);
    }
    if let Some(g) = &gauge {
        let s = parameter_symbol(g, true);
        if !table.contains_key(&s) {
            put(
                s,
                SymRecord {
                    ufo: g.clone(),
                    kind: SymKind::GaugeParameter,
                    reference: "xi".into(),
                    order: None,
                    orders: Vec::new(),
                },
                &mut table,
                &mut order,
            );
        }
    }
    put(
        eps(),
        SymRecord {
            ufo: options.regulator.clone(),
            kind: SymKind::Regulator,
            reference: "hepkit_renorm_output::eps".into(),
            order: None,
            orders: Vec::new(),
        },
        &mut table,
        &mut order,
    );
    put(
        evanescent_tag(),
        SymRecord {
            ufo: options.tag.clone(),
            kind: SymKind::Regulator,
            reference: "hepkit_renorm::eta".into(),
            order: None,
            orders: Vec::new(),
        },
        &mut table,
        &mut order,
    );
    put(
        Symbol::PI,
        SymRecord {
            ufo: "pi".into(),
            kind: SymKind::Constant,
            reference: "pi".into(),
            order: None,
            orders: Vec::new(),
        },
        &mut table,
        &mut order,
    );
    let names: Vec<&String> = table.values().map(|r| &r.ufo).collect();
    // the UFO heads, the writer head table's spellings (`heads::WRITER_HEADS`: `Bar`, `Hat`) among them
    let mut reserved = vec![
        "P", "PSlash", "Metric", "Gamma", "Gamma5", "ProjM", "ProjP", "Identity", "Epsilon", "T",
        "f", "d", "idx", "dummy", "ZERO",
    ];
    reserved.extend(heads::WRITER_HEADS.iter().map(|h| h.spelling));
    let clash: BTreeSet<&&String> = names
        .iter()
        .filter(|n| names.iter().filter(|m| m == n).count() > 1 || reserved.contains(&n.as_str()))
        .collect();
    if !clash.is_empty() {
        return Err(WriterError::Options(format!(
            "UFO names {clash:?} are not unique or collide with UFO heads"
        )));
    }
    Ok((table, order))
}

/// Partners, component slots and names of the written fields (the oracle's `_layout`). A source
/// whose field has no vertex is written too: its field gets its particle from the propagator (the
/// oracle fails here).
fn layout(
    model: &Model,
    written: &BTreeSet<String>,
    props: &[Propagator],
    native: Option<&str>,
    declared: &BTreeSet<String>,
) -> Result<Layout, WriterError> {
    model.refuse_flavour_trace(
        "writer (the layout's flavour slots in components)",
        "one particle per generation",
    )?;
    let table = model.fields();
    let mut partner: BTreeMap<String, String> = BTreeMap::new();
    for prop in props {
        let (x, y) = (&prop.fields.0, &prop.fields.1);
        if !written.contains(x) && !written.contains(y) {
            continue;
        }
        if x != y && (!written.contains(x) || !written.contains(y)) {
            let (kx, ky) = (
                table.field(x).map_err(FunctionalError::from)?.kind,
                table.field(y).map_err(FunctionalError::from)?.kind,
            );
            if !conjugate_kinds(kx, ky) {
                continue; // mixing with a field without vertices (b): its lines never occur
            }
        }
        for (a, b) in [(x, y), (y, x)] {
            let prev = partner.entry(a.clone()).or_insert_with(|| b.clone());
            if prev != b {
                return Err(WriterError::Unsupported(format!(
                    "mixed propagators of {a} with {prev} and {b}"
                )));
            }
        }
    }
    let mut ordered: Vec<&String> = written.iter().collect();
    ordered.sort_by_key(|n| table.order(n));
    // the fields of written sources need their partners too (the oracle's defect: a source of a
    // field without vertices)
    for name in &ordered {
        let info = table.field(name).map_err(FunctionalError::from)?;
        if let Some(of) = &info.source_of
            && !partner.contains_key(of)
        {
            for prop in props {
                let (x, y) = (&prop.fields.0, &prop.fields.1);
                if x == of || y == of {
                    let other = if x == of { y } else { x };
                    partner.insert(of.clone(), other.clone());
                    partner.insert(other.clone(), of.clone());
                }
            }
        }
    }
    for name in &ordered {
        let info = table.field(name).map_err(FunctionalError::from)?;
        if info.is_source() {
            let of = info.source_of.clone().unwrap_or_default();
            let p = partner.get(&of).cloned().unwrap_or(of.clone());
            let src = table
                .field(&p)
                .map_err(FunctionalError::from)?
                .source
                .clone()
                .unwrap_or_else(|| (*name).clone());
            partner.insert((*name).clone(), src.clone());
            partner.insert(src, (*name).clone());
        } else if !partner.contains_key(*name) {
            return Err(WriterError::Unsupported(format!(
                "field {name} has vertices but no propagator"
            )));
        }
    }
    let all: BTreeSet<String> = written
        .iter()
        .cloned()
        .chain(partner.values().cloned())
        .collect();
    let mut expanded = HashMap::new();
    let mut dims = HashMap::new();
    let mut flavoured = HashMap::new();
    for name in &all {
        let info = table.field(name).map_err(FunctionalError::from)?;
        let pos: Vec<usize> = info
            .slots
            .iter()
            .enumerate()
            .filter(|(_, s)| {
                matches!(s.space, Space::Flavour { .. })
                    || (s.factor.is_some()
                        && s.factor.as_deref() != native
                        && !s.factor.as_ref().is_some_and(|f| declared.contains(f)))
            })
            .map(|(k, _)| k)
            .collect();
        flavoured.insert(
            name.clone(),
            pos.last()
                .is_some_and(|&k| matches!(info.slots[k].space, Space::Flavour { .. })),
        );
        let natives = info
            .slots
            .iter()
            .filter(|s| s.factor.is_some() && s.factor.as_deref() == native)
            .count();
        if natives > 1 {
            return Err(WriterError::Unsupported(format!(
                "{name}: more than one native colour slot"
            )));
        }
        dims.insert(
            name.clone(),
            pos.iter()
                .map(|&k| info.slots[k].space.dim().unwrap_or(1))
                .collect(),
        );
        expanded.insert(name.clone(), pos);
    }
    let mut side = HashMap::new();
    for n in &all {
        side.insert(
            n.clone(),
            is_particle_side(table, table.field(n).map_err(FunctionalError::from)?),
        );
    }
    for n in &all {
        let p = &partner[n];
        if p != n && side[n] == side[p] {
            return Err(WriterError::Unsupported(format!(
                "cannot tell particle from antiparticle in the pair {n}, {p}"
            )));
        }
    }
    Ok(Layout {
        native: native.map(str::to_owned),
        expanded,
        dims,
        partner,
        particle_side: side,
        flavoured,
    })
}

#[cfg(test)]
mod d18_group_zero {
    //! The writer drops an operator term or a vertex class only when its group part vanishes in EVERY field of
    //! `exact::decision_fields`; a multiple of p1 p2 is refused by name.
    use super::*;
    use crate::fields::Space;
    use crate::functional::label;

    /// The identity of a decision outside any writing (no scope records it).
    fn test_id() -> crate::certificate::Identity {
        crate::certificate::Identity::new(
            crate::certificate::Boundary::WriterGroupZero,
            "unit test",
            "writer",
            "group zero",
            &[],
        )
    }

    #[test]
    fn a_multiple_of_the_standard_primes_is_refused_by_name_never_dropped() {
        let model = Model::builtin("sm_one_family").unwrap();
        let groups = decision_groups(&model).unwrap();
        let mut memos: Vec<crate::groups::explicit::GroupMemo> =
            (0..groups.len()).map(|_| Default::default()).collect();
        assert_eq!(groups.len(), crate::exact::decision_fields().len());
        let adj = |n| {
            label(
                &Space::Adjoint {
                    factor: "G".into(),
                    dim: 8,
                },
                n,
            )
        };
        let fund = |n| {
            label(
                &Space::Fundamental {
                    factor: "G".into(),
                    dim: 3,
                },
                n,
            )
        };
        let h = heads();
        let (a, b, c, i, j, k) = (adj(0), adj(1), adj(2), fund(0), fund(1), fund(2));
        let open = [a.clone(), b.clone(), i.clone(), j.clone()];
        let tt = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j));
        // controls: T^a T^b is not zero; [T^a, T^b] - i f^{abc} T^c is
        assert!(!group_zero_in(&groups, &mut memos, &tt, &open, test_id(), None).unwrap());
        let commutator = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j))
            - h.t.call((&b, &i, &k)) * h.t.call((&a, &k, &j))
            - Atom::i() * h.f.call((&a, &b, &c)) * h.t.call((&c, &i, &j));
        assert!(group_zero_in(&groups, &mut memos, &commutator, &open, test_id(), None).unwrap());
        // p1 p2 T^a T^b: zero in the standard pair, not in the independent one
        let p = i64::try_from(
            crate::exact::decision_fields()
                .iter()
                .filter(|f| f.role == crate::exact::FieldRole::Standard)
                .map(|f| i128::from(f.field.p()))
                .product::<i128>(),
        )
        .unwrap();
        match group_zero_in(
            &groups,
            &mut memos,
            &(Atom::num(p) * tt),
            &open,
            test_id(),
            None,
        ) {
            Err(WriterError::Fields(crate::exact::FieldsRefusal::FieldsDisagree {
                standard,
                independent,
                ..
            })) => assert_eq!((standard, independent), ("zero", "non-zero")),
            other => panic!("p1 p2 T^a T^b was not refused as FieldsDisagree: {other:?}"),
        }
    }
}

/// The writer head table at emission: the `Printer` marks an index only by a row of [`heads::WRITER_HEADS`] and
/// renders that row's spelling. ONE plant: a third marker.
#[cfg(test)]
mod head_table_tests {
    use super::*;

    #[test]
    fn a_third_marker_is_refused_at_emission_by_name() {
        let index = HashMap::new();
        let mut pr = Printer::new(&index, false, false);
        pr.mark(Some(heads::BAR), &["x".to_owned()]).unwrap();
        pr.mark(Some(heads::HAT), &["y".to_owned()]).unwrap();
        // the plant: a marker outside the table
        let err = pr
            .mark(Some("bmhv::tilde"), &["z".to_owned()])
            .expect_err("a third marker was not refused at emission");
        let text = err.to_string();
        assert!(matches!(err, WriterError::HeadNotInTable(_)), "{text}");
        assert!(
            text.starts_with(&format!("{}: ", heads::WRITER_HEAD_NOT_IN_TABLE))
                && text.contains("`bmhv::tilde`"),
            "{text}"
        );
        // the rows' spellings, in table order; the planted index stays unmarked
        let pieces: Vec<Piece> = vec![
            ("Metric".to_owned(), vec!["x".to_owned(), "y".to_owned()], vec![]),
            ("P".to_owned(), vec!["z".to_owned()], vec!["1".to_owned()]),
        ];
        assert_eq!(pr.render(&pieces), "Metric(Bar(x),Hat(y))*P(z,1)");
        assert!(pr.marked(heads::HAT).unwrap());
    }
}

/// At the writer. The readable form of a Levi-Civita vertex on a chiral fermion line, `eps(a,b,c,mu) PL gamma(mu)`: the
/// Dirac rules write `PL gamma = gammabar PR + gammahat PL` and `eps` is four-dimensional, so only `eps gammabar PR`
/// remains, and the structure written from it marks every index by ONE row of the head table. A `Printer` asked to mark
/// one index by both rows (a barred and a hatted slot contracted: a term that vanishes) refuses it by name instead of
/// writing it with the first row's spelling.
#[cfg(test)]
mod chiral_levi_civita_tests {
    use super::*;
    use crate::functional::{is_evanescent, label};

    /// The leg index of the labels of a structure (as `lorentz_structure` builds it from a rule's legs).
    fn leg_index(labels: &[Atom]) -> HashMap<String, String> {
        labels
            .iter()
            .enumerate()
            .map(|(k, l)| {
                (
                    l.as_view().to_canonical_string(),
                    format!("idx(1,{})", k + 1),
                )
            })
            .collect()
    }

    #[test]
    fn the_readable_form_of_eps_pl_gamma_keeps_the_barred_gamma_only() {
        let h = heads();
        let model = Model::builtin("sm_one_family").expect("the builtin model");
        let (a, b, c) = (
            label(&Space::Lorentz, 1),
            label(&Space::Lorentz, 2),
            label(&Space::Lorentz, 3),
        );
        let mu = label(&Space::Lorentz, 7);
        let (s1, s2, s3) = (
            label(&Space::Spinor, 4),
            label(&Space::Spinor, 5),
            label(&Space::Spinor, 9),
        );
        let keep = [a.clone(), b.clone(), c.clone(), s1.clone(), s2.clone()];
        let eps = h.eps.call((&a, &b, &c, &mu));
        let value = &eps * h.pl.call((&s1, &s3)) * h.gamma.call((&mu, &s3, &s2));
        let got = readable_form(&model, &value, &keep).expect("the readable form");
        let barred = &eps * h.gammabar.call((&mu, &s1, &s3)) * h.pr.call((&s3, &s2));
        let want = readable_form(&model, &barred, &keep).expect("the readable form");
        println!("readable form of eps PL gamma: {got}");
        assert!(!want.is_zero() && !is_evanescent(want.as_view()), "{want}");
        assert!(
            !is_evanescent(got.as_view()),
            "a hatted gamma survived: {got}"
        );
        assert_eq!(got, want);
        // the written structure of every term: one row per index, no hatted spelling
        let index = leg_index(&keep);
        for term in terms_of(got.as_view()) {
            let mut pr = Printer::new(&index, false, false);
            let mut pieces = Vec::new();
            for fa in factor_list(term).expect("the factors") {
                if matches!(fa.as_view(), AtomView::Fun(_)) {
                    pieces.extend(pr.pieces(fa.as_view()).expect("written"));
                }
            }
            let text = pr.render(&pieces);
            println!("written: {text}");
            assert!(
                !text.contains("Hat(") && !pr.marked(heads::HAT).unwrap(),
                "{text}"
            );
        }
    }

    #[test]
    fn an_index_marked_by_both_rows_is_refused() {
        let index = HashMap::new();
        let mut pr = Printer::new(&index, false, false);
        pr.mark(Some(heads::BAR), &["x".to_owned()]).unwrap();
        pr.mark(Some(heads::HAT), &["y".to_owned()]).unwrap();
        // the same row again is no conflict
        pr.mark(Some(heads::BAR), &["x".to_owned()]).unwrap();
        let dual = pr.mark(Some(heads::HAT), &["x".to_owned()]);
        println!("x marked by both rows: {dual:?}");
        assert!(
            matches!(&dual, Err(WriterError::Unsupported(t)) if t.contains("x") && t.contains(heads::BAR) && t.contains(heads::HAT)),
            "{dual:?}"
        );
        // through the pieces of a term: eps marks its dummy barred, the hatted gamma on it hatted
        let h = heads();
        let mu = label(&Space::Lorentz, 7);
        let (a, b, c) = (
            label(&Space::Lorentz, 1),
            label(&Space::Lorentz, 2),
            label(&Space::Lorentz, 3),
        );
        let (s1, s2) = (label(&Space::Spinor, 4), label(&Space::Spinor, 5));
        let index = leg_index(&[a.clone(), b.clone(), c.clone(), s1.clone(), s2.clone()]);
        let mut pr = Printer::new(&index, false, false);
        pr.pieces(h.eps.call((&a, &b, &c, &mu)).as_view())
            .expect("eps alone is written");
        let r = pr.pieces(h.gammahat.call((&mu, &s1, &s2)).as_view());
        println!("eps . gammahat: {:?}", r.as_ref().map(|_| "written"));
        assert!(
            matches!(r, Err(WriterError::Unsupported(_))),
            "a barred and a hatted slot contracted were written"
        );
    }
}
