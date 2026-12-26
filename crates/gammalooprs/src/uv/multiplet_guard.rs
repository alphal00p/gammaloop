//! The guards of a run whose model carries an index-model block.
//!
//! In the multiplet formulation the engine sees integer labels
//! `UFO::lab(<row id>, <occurrence integer>)` on the rows of the few vertex
//! rules with more than one row; the index networks are contracted exactly
//! AFTER the engine. A raw record of such a run means nothing without its
//! network, WITH OR WITHOUT a label (a graph whose rules all have rank 1
//! carries none). So:
//!
//! - THE STAMP ([`STAMP_FIELD`]): every record line of a run whose model file
//!   has the block `extensions.hepkit_renorm.index_model` is written with the
//!   block's fingerprint ([`index_model_sha256`]) and the state `raw`
//!   ([`STATE_RAW`]); only the contraction tool writes the state `contracted`
//!   ([`STATE_CONTRACTED`]). A record of a model without the block carries no
//!   stamp (the component route is unchanged).
//! - THE ADMISSION ([`admit_record`], one function for every reader that sums
//!   or relabels records: `group_sum`, the comparison tool, the relabelling
//!   tool), an ALLOW-LIST: a record without a stamp only when the model has no
//!   block, a record `contracted` only with the model's own block fingerprint;
//!   everything else is refused by name ([`RecordRefusal`]); and, as a second
//!   line of defence, a record holding a `lab` head in ANY field is refused
//!   whatever its stamp.
//! - THE VALUE GUARD ([`HeadVocabulary`], the error `KeyValueHead`): a key or
//!   element value in the scheme's canonical form holds only the function
//!   heads of the Lorentz-Dirac vocabulary the exact reduction reads
//!   ([`crate::uv::exact_zero`]), its named scalar `log`, the heads of the
//!   model's couplings written in its input parameters, the colour heads of
//!   Idenso when the model has a colour group, and `UFO::lab(int, int)`.
//! - THE INPUT LABEL MONOMIALS ([`input_label_monomials`], ONE public function)
//!   and, per monomial, the positive decision `all_keys_zero`
//!   ([`decide_input_monomials`]): a monomial present in a key is not zero; a
//!   monomial absent from every key is decided by evaluating ITS DECORATION
//!   ALONE ([`decoration_alone`]); zero keys make it a computed zero, non-zero
//!   keys a lost decoration, refused by name
//!   ([`LabelError::LabelDecorationLost`]). Never read off an absence.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use serde_json::{Value, json};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::AIND_SYMBOLS,
        representation::{BaseRepName, Minkowski, RepName},
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{
    graph::Graph,
    model::Model,
    momentum::SignOrZero,
    utils::GS,
    uv::{
        blocks::{
            gbar_symbol, ghat_symbol, levi_civita_symbol, pbar_symbol, phat_symbol, qbar_symbol,
            qhat_symbol,
        },
        evaluation::LaurentKeys,
    },
};
use idenso::{
    dirac::{AGS, BMHV},
    representations::Bispinor,
};

// THE ADMISSION of records (the stamp, the allow-list, the label head in any field) is the port's ONE function
// (`feynkit_renorm::record_admission`): re-exported here for the engine's callers.
pub use feynkit_renorm::record_admission::{
    LABEL_HEAD, RecordRefusal, STAMP_FIELD, STATE_CONTRACTED, STATE_RAW, admit_record, holds_label_head,
    label_head_in, read_stamp, stamp,
};

// ---------------------------------------------------------------------------------------------------------------
// The fingerprint of the block.
// ---------------------------------------------------------------------------------------------------------------

/// `value` as canonical JSON: the keys of every object sorted by byte order, no whitespace, every scalar as
/// `serde_json` writes it.
///
/// ```
/// use gammalooprs::uv::multiplet_guard::canonical_json;
///
/// let value: serde_json::Value = serde_json::from_str(r#"{ "b": [1, {"y": 2, "x": "z"}], "a": null }"#).unwrap();
/// assert_eq!(canonical_json(&value), r#"{"a":null,"b":[1,{"x":"z","y":2}]}"#);
/// ```
pub fn canonical_json(value: &Value) -> String {
    let mut out = String::new();
    write_canonical(value, &mut out);
    out
}

fn write_canonical(value: &Value, out: &mut String) {
    match value {
        Value::Object(map) => {
            let mut keys: Vec<&String> = map.keys().collect();
            keys.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
            out.push('{');
            for (n, key) in keys.into_iter().enumerate() {
                if n > 0 {
                    out.push(',');
                }
                out.push_str(&Value::String(key.clone()).to_string());
                out.push(':');
                write_canonical(&map[key], out);
            }
            out.push('}');
        }
        Value::Array(items) => {
            out.push('[');
            for (n, item) in items.iter().enumerate() {
                if n > 0 {
                    out.push(',');
                }
                write_canonical(item, out);
            }
            out.push(']');
        }
        scalar => out.push_str(&scalar.to_string()),
    }
}

/// THE INDEX-MODEL SHA256 of a block: the ONE function [`feynkit_renorm::index_model::fingerprint`], called
/// here.
pub fn index_model_sha256(block: &Value) -> String {
    feynkit_renorm::index_model::fingerprint(block)
}

/// The block `extensions.hepkit_renorm.index_model` of `model`, if the model file has one.
pub fn index_model_block(model: &Model) -> Option<&Value> {
    model
        .extensions()
        .get("hepkit_renorm")
        .and_then(|tool| tool.get("index_model"))
}

/// The fingerprint ([`index_model_sha256`]) of the model's index-model block; `None` for a model without one.
pub fn index_model_fingerprint(model: &Model) -> Option<String> {
    index_model_block(model).map(index_model_sha256)
}

// ---------------------------------------------------------------------------------------------------------------
// The value guard: the function heads a key or element value may hold.
// ---------------------------------------------------------------------------------------------------------------

/// The function heads a key or element value in the scheme's canonical form may hold (the value guard).
#[derive(Debug, Clone)]
pub struct HeadVocabulary {
    colour: bool,
    couplings: HashSet<Symbol>,
    lorentz: HashSet<Symbol>,
    colour_heads: HashSet<Symbol>,
    slots: HashSet<Symbol>,
    /// The function heads of the integral evaluation's exact constants, admitted as scalar functions only
    /// ([`integral_constant_heads`]).
    constants: HashSet<Symbol>,
}

/// The FUNCTION heads the integral evaluation can leave in a key value: the heads of Vakint's exact constants
/// ([`crate::uv::records::vakint_constant_heads`]: `HR`, `HI`, `GPLReal`, `GPLImag`, `PolylogReal`, `PolylogImag`,
/// `MZV`, `Zeta`, `Sqrt` of Vakint, `zeta` and `polylog` of Symbolica) and Symbolica's `sqrt`, which Vakint's
/// constant registry also accepts (of an integer); Symbolica's `log` is admitted as `log` already. Admitted as SCALAR
/// functions only: as a factor of a term or inside another scalar function, never in a tensor argument and never
/// around a tensor ((k): the engine's own integration tests hold `vakint::HI` in a key).
pub fn integral_constant_heads() -> Vec<Symbol> {
    let mut heads = crate::uv::records::vakint_constant_heads();
    heads.push(Symbol::SQRT);
    heads
}

/// What [`HeadVocabulary::refused_head`] found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RefusedHead {
    /// The head's full name.
    pub head: String,
    /// Why it is refused.
    pub why: &'static str,
}

impl HeadVocabulary {
    /// The vocabulary without couplings and without a colour group (tests of other guards).
    #[cfg(test)]
    pub(crate) fn empty() -> Self {
        Self {
            colour: false,
            couplings: HashSet::new(),
            lorentz: lorentz_dirac_heads().into_iter().collect(),
            colour_heads: colour_heads().into_iter().collect(),
            slots: [Minkowski::selfless_symbol(), bispinor_symbol()].into(),
            constants: integral_constant_heads().into_iter().collect(),
        }
    }

    /// The vocabulary for `model`; `colour`: the model has a colour group (the scheme's `ColourGroup`).
    pub fn of(model: &Model, colour: bool) -> Self {
        let mut couplings = HashSet::new();
        for coupling in model.couplings() {
            // a coupling the model's parameters cannot write (a Laurent block) stays a symbol: no head of it
            if let Ok(expanded) = model.expand_parameters(&coupling.expression) {
                expanded.as_view().visitor(&mut |part| {
                    if let AtomView::Fun(f) = part {
                        couplings.insert(f.get_symbol());
                    }
                    true
                });
            }
        }
        let mut slots: HashSet<Symbol> = [Minkowski::selfless_symbol(), bispinor_symbol()].into();
        if colour {
            slots.insert(idenso::color::CS.fundamental_rep);
            slots.insert(idenso::color::CS.adjoint_rep);
        }
        Self {
            colour,
            couplings,
            lorentz: lorentz_dirac_heads().into_iter().collect(),
            colour_heads: colour_heads().into_iter().collect(),
            slots,
            constants: integral_constant_heads().into_iter().collect(),
        }
    }

    /// Whether the head `head` (not the label head) is admitted, and in which class of the vocabulary:
    /// `lorentz`, `log`, `coupling`, `colour`, `constant` (the integral evaluation's constants,
    /// [`integral_constant_heads`]) or `slot_label` (the engine's index label `hedge`, admitted ONLY as the label
    /// argument of a slot); `None` if it is refused.
    pub fn class_of(&self, head: Symbol) -> Option<&'static str> {
        if self.lorentz.contains(&head) || head.has_tag(&SPENSO_TAG.rank1) {
            Some("lorentz")
        } else if head == Symbol::LOG {
            Some("log")
        } else if self.couplings.contains(&head) {
            Some("coupling")
        } else if self.colour && self.colour_heads.contains(&head) {
            Some("colour")
        } else if self.constants.contains(&head) {
            Some("constant")
        } else if head == GS.hedgeaind {
            Some("slot_label")
        } else {
            None
        }
    }

    /// The first refused function head of `value`, BY POSITION (a head admitted only where it may stand):
    ///
    /// | position | heads admitted there |
    /// |---|---|
    /// | a factor of a term (the value expanded: sums, products, powers) | `UFO::lab(<integer>, <integer>)`; the Lorentz-Dirac tensors (`gamma`, `gamma5`, `projm`, `projp`, `g`, `gbar`, `ghat`, `PiBar`, `PiHat`, `levi_civita`, `chain`, `pbar`, `phat`, `qbar`, `qhat`, the vectors tagged rank 1 such as `P`, `Q`) and `dot`; `log`; the heads of the couplings; the integral evaluation's constants ([`integral_constant_heads`]); with a colour group `t`, `f`, `d` and `cas`, `idx`, `gram` |
    /// | an argument of a tensor (Lorentz-Dirac or colour, `dot`, `chain`, `cas`, `idx`, `gram`) | the Lorentz-Dirac tensors and vectors (a vector in `dot` or `levi_civita`, a gamma in `chain`); the slots `mink`, `bis` (and `cof`, `coad` with a colour group); `dind` around one slot; with a colour group `t`, `f`, `d` |
    /// | an argument of a slot | numbers, symbols, and the engine's index label `hedge(<integer>)` or `hedge(<integer>, <integer>)` |
    /// | an argument of a scalar function (`log`, a coupling head, an integral constant) or an exponent | `log`, the heads of the couplings, the integral constants |
    ///
    /// Everything else is refused: a head outside the vocabulary, a label not `lab(<integer>, <integer>)` or not a
    /// factor of a term, a slot outside a tensor, `hedge` outside a slot, a tensor inside a scalar function.
    pub fn refused_head(&self, value: &Atom) -> Option<RefusedHead> {
        self.walk(value.as_view(), Position::Factor)
    }

    fn walk(&self, view: AtomView<'_>, at: Position) -> Option<RefusedHead> {
        let refuse = |view: AtomView<'_>, why: &'static str| {
            Some(RefusedHead {
                head: view.to_canonical_string(),
                why,
            })
        };
        match view {
            AtomView::Num(_) | AtomView::Var(_) => None,
            AtomView::Add(_) | AtomView::Mul(_) => {
                if at == Position::TensorArgument {
                    return refuse(view, "a sum or a product inside a tensor argument");
                }
                let children: Vec<AtomView<'_>> = match view {
                    AtomView::Add(a) => a.iter().collect(),
                    AtomView::Mul(m) => m.iter().collect(),
                    _ => unreachable!(),
                };
                children.into_iter().find_map(|child| self.walk(child, at))
            }
            AtomView::Pow(p) => {
                if at == Position::TensorArgument {
                    return refuse(view, "a power inside a tensor argument");
                }
                let (base, exponent) = p.get_base_exp();
                self.walk(base, at)
                    .or_else(|| self.walk(exponent, Position::ScalarArgument))
            }
            AtomView::Fun(f) => {
                let head = f.get_symbol();
                let args = || f.iter();
                if head.get_name() == LABEL_HEAD {
                    if at != Position::Factor {
                        return refuse(view, "a label that is not a factor of a term");
                    }
                    if f.get_nargs() != 2 || !args().all(|a| integer_of(a).is_some()) {
                        return refuse(view, "a label that is not lab(<integer>, <integer>)");
                    }
                    return None;
                }
                if self.slots.contains(&head) {
                    if at != Position::TensorArgument {
                        return refuse(view, "a slot outside a tensor argument");
                    }
                    // the engine's index label of a half-edge, in its two written forms: `Aind::Hedge(i, j)` is written
                    // `hedge(i, j)` for j != 0 and `hedge(i)` for j == 0 (numerator/aind.rs, `From<Aind> for Atom`;
                    // read back by `parse_u16_aind_pair`); the generator's interfaces write `hedge(owner, 1)`
                    // (feynkit-graph numerator_interface.rs), a hand-written or relabelled graph `hedge(i)`
                    return args().find_map(|arg| match arg {
                        AtomView::Num(_) | AtomView::Var(_) => None,
                        AtomView::Fun(g)
                            if g.get_symbol() == GS.hedgeaind
                                && (g.get_nargs() == 1 || g.get_nargs() == 2)
                                && g.iter().all(|a| integer_of(a).is_some()) =>
                        {
                            None
                        }
                        _ => refuse(
                            view,
                            "a slot whose arguments are not a number, a symbol, hedge(<integer>) or hedge(<integer>, <integer>)",
                        ),
                    });
                }
                if head == GS.hedgeaind {
                    return refuse(view, "the index label hedge outside a slot");
                }
                if head == AIND_SYMBOLS.dind {
                    let one_slot = f.get_nargs() == 1
                        && matches!(f.iter().next(), Some(AtomView::Fun(g)) if self.slots.contains(&g.get_symbol()));
                    if at != Position::TensorArgument || !one_slot {
                        return refuse(view, "dind not around one slot of a tensor argument");
                    }
                    return args().find_map(|arg| self.walk(arg, Position::TensorArgument));
                }
                match self.class_of(head) {
                    Some("lorentz") | Some("colour") => {
                        let scalar_invariant = [idenso::color::CS.cas, idenso::color::CS.idx, idenso::color::CS.gram]
                            .contains(&head);
                        let admitted = match at {
                            Position::Factor => true,
                            Position::TensorArgument => !scalar_invariant,
                            Position::ScalarArgument => false,
                        };
                        if !admitted {
                            return refuse(view, "a tensor where only a scalar or a slot label may stand");
                        }
                        args().find_map(|arg| self.walk(arg, Position::TensorArgument))
                    }
                    Some("log") | Some("coupling") | Some("constant") => {
                        if !matches!(at, Position::Factor | Position::ScalarArgument) {
                            return refuse(view, "a scalar function inside a tensor argument");
                        }
                        args().find_map(|arg| self.walk(arg, Position::ScalarArgument))
                    }
                    _ => Some(RefusedHead {
                        head: head.get_name().to_owned(),
                        why: "a function head outside the vocabulary of key values",
                    }),
                }
            }
        }
    }
}

/// Where a part of a key value stands ([`HeadVocabulary::refused_head`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Position {
    /// A factor of a term of the (expanded) value, or of a sum or product there.
    Factor,
    /// An argument of a tensor (the arguments of a slot are read where the slot is).
    TensorArgument,
    /// An argument of a scalar function, or an exponent.
    ScalarArgument,
}

fn bispinor_symbol() -> Symbol {
    match (Bispinor {}).to_symbolic([Atom::Zero]).as_view() {
        AtomView::Fun(f) => f.get_symbol(),
        _ => unreachable!("a representation is a function"),
    }
}

/// The Lorentz-Dirac heads of the exact reduction's vocabulary ([`crate::uv::exact_zero`]) and of the written
/// building blocks (vectors: every head tagged rank 1; the slots `mink`, `bis` and their dual wrapper `dind`).
fn lorentz_dirac_heads() -> Vec<Symbol> {
    vec![
        SPENSO_TAG.chain,
        SPENSO_TAG.dot,
        AGS.gamma,
        AGS.gamma5,
        AGS.projm,
        AGS.projp,
        ETS.metric,
        BMHV.bar,
        BMHV.hat,
        gbar_symbol(),
        ghat_symbol(),
        pbar_symbol(),
        phat_symbol(),
        qbar_symbol(),
        qhat_symbol(),
        levi_civita_symbol(),
        Minkowski::selfless_symbol(),
        bispinor_symbol(),
        AIND_SYMBOLS.dind,
        GS.external_mom,
        GS.emr_mom,
    ]
}

/// The colour heads of Idenso (generator, structure constant, symmetric invariant, the invariants' symbols and
/// the two representations).
fn colour_heads() -> Vec<Symbol> {
    use idenso::color::CS;
    vec![
        CS.t,
        CS.f,
        CS.d,
        CS.gram,
        CS.cas,
        CS.idx,
        CS.fundamental_rep,
        CS.adjoint_rep,
    ]
}

fn integer_of(view: AtomView<'_>) -> Option<i64> {
    let AtomView::Num(_) = view else {
        return None;
    };
    i64::try_from(view).ok()
}

// ---------------------------------------------------------------------------------------------------------------
// The input label monomials and the positive decision `all_keys_zero`.
// ---------------------------------------------------------------------------------------------------------------

/// A label monomial: `(label id, occurrence integer)` pairs, sorted; the empty monomial is the unit (a graph
/// without labels).
pub type Monomial = Vec<(i64, i64)>;

/// A labelled occurrence of a graph: its occurrence integer (the DOT vertex id the rewrite put into its labels),
/// its rule and its label ids.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Occurrence {
    pub integer: i64,
    pub rule: Option<String>,
    pub labels: BTreeSet<i64>,
}

/// The input labels of a graph ([`input_label_monomials`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputLabels {
    /// The labelled occurrences, by occurrence integer.
    pub occurrences: BTreeMap<i64, Occurrence>,
    /// The input label monomials: the product over the occurrences of their label sets (the unit monomial alone
    /// for a graph without labels).
    pub monomials: BTreeSet<Monomial>,
}

/// How a monomial's `all_keys_zero` was decided.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DecidedBy {
    /// The monomial has a term in a key: not zero.
    PresentInKeys,
    /// The graph has one decoration: its own evaluation is the decoration's.
    GraphEvaluation,
    /// The decoration evaluated alone ([`decoration_alone`]) gave zero keys.
    OwnEvaluation,
}

impl DecidedBy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::PresentInKeys => "present_in_keys",
            Self::GraphEvaluation => "graph_evaluation",
            Self::OwnEvaluation => "own_evaluation",
        }
    }
}

/// The decision on one input monomial.
#[derive(Debug, Clone, PartialEq)]
pub struct MonomialDecision {
    pub monomial: Monomial,
    pub all_keys_zero: bool,
    pub decided_by: DecidedBy,
    /// The wall time of the decoration's own evaluation (`OwnEvaluation`), else 0.
    pub seconds: f64,
}

/// A refusal of the label checks of the engine (named; the record of the graph is `refused`).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum LabelError {
    /// A label head that is not `lab(<integer>, <integer>)`, or a label raised to a power, in a numerator.
    #[error("LabelInput: {site}: {detail}")]
    LabelInput { site: String, detail: String },
    /// A label in an edge numerator or in the graph's global numerator (labels belong to vertices, 3.1).
    #[error("LabelOutsideVertex: {site} holds the label {label}")]
    LabelOutsideVertex { site: String, label: String },
    /// A labelled vertex with a term without a label, with two labels, or with labels of two occurrence
    /// integers (3.1 (3)).
    #[error("LabelOccurrence: {site}: {detail}")]
    LabelOccurrence { site: String, detail: String },
    /// Two vertices with one occurrence integer (3.1 (3)).
    #[error("SharedOccurrenceInteger: the occurrence integer {integer} labels {first} and {second}")]
    SharedOccurrenceInteger {
        integer: i64,
        first: String,
        second: String,
    },
    /// A term of a key whose label monomial is not an input monomial (foreign, doubled or missing a label).
    #[error("LabelMonomialForeign: key (r {r}, k {k}) holds the label monomial {monomial:?}, not an input monomial")]
    LabelMonomialForeign { r: u32, k: u32, monomial: Monomial },
    /// An input monomial absent from every key whose decoration, evaluated alone, is NOT zero: a decoration lost
    /// by the labelled evaluation.
    #[error(
        "LabelDecorationLost: the input monomial {monomial:?} is absent from every key, but its decoration \
         evaluated alone has the keys {keys}"
    )]
    LabelDecorationLost { monomial: Monomial, keys: String },
    /// An input monomial absent from every key whose decoration could not be evaluated alone (never a zero).
    #[error("LabelDecorationUndecided: the input monomial {monomial:?}: {error}")]
    LabelDecorationUndecided { monomial: Monomial, error: String },
    /// A key holding the external momentum the record names as eliminated by momentum conservation.
    #[error("EliminatedMomentumInKey: key (r {r}, k {k}) holds the external momentum {momentum}, the eliminated one")]
    EliminatedMomentumInKey { r: u32, k: u32, momentum: usize },
}

/// The label factors of one term of an expanded value: `(label id, occurrence integer)` per factor, a power of a
/// label repeated; `Err` with a description for a label that is not `lab(<integer>, <integer>)`.
fn term_labels(term: AtomView<'_>) -> Result<Vec<(i64, i64)>, String> {
    let factors: Vec<AtomView<'_>> = match term {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut labels = Vec::new();
    for factor in factors {
        // exact integers: a positive integer power repeats its labels; any other power is read once, which
        // is exact only for a base without labels (pi^-2 adds nothing): a label under it is refused below
        let (base, times) = match factor {
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                // A label anywhere in the exponent (bare or nested) is refused before the base is read (the base walk
                // never sees it, and `x^lab(1,2)` read as no label)
                if holds_label(exponent) {
                    return Err(format!(
                        "a label stands in the exponent of {factor} (refused: its occurrences cannot be counted)"
                    ));
                }
                (
                    base,
                    integer_of(exponent)
                        .filter(|n| *n > 0)
                        .and_then(|n| usize::try_from(n).ok()),
                )
            }
            other => (other, Some(1)),
        };
        let mut found = Vec::new();
        base.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol().get_name() == LABEL_HEAD
            {
                found.push(part);
                return false;
            }
            true
        });
        let times = match times {
            Some(n) => n,
            None if found.is_empty() => 1,
            None => {
                return Err(feynkit_renorm::exact_int::ExactIntError::new(
                    "uv::multiplet_guard::term_labels",
                    "a label under a power that is not a positive integer",
                    factor,
                )
                .to_string());
            }
        };
        for label in found {
            let AtomView::Fun(f) = label else {
                unreachable!()
            };
            let args: Vec<Option<i64>> = f.iter().map(integer_of).collect();
            let (Some(Some(id)), Some(Some(integer)), 2) = (args.first(), args.get(1), args.len()) else {
                return Err(format!("the label {label} is not lab(<integer>, <integer>)"));
            };
            if !matches!(base, AtomView::Fun(_)) || base != label {
                return Err(format!(
                    "the label {label} is not a factor of the term (it stands inside {factor})"
                ));
            }
            for _ in 0..times {
                labels.push((*id, *integer));
            }
        }
    }
    labels.sort_unstable();
    Ok(labels)
}

/// Whether `view` holds the label head anywhere (itself included).
fn holds_label(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol().get_name() == LABEL_HEAD
        {
            found = true;
        }
        !found
    });
    found
}

/// THE INPUT LABEL MONOMIALS of a graph from its numerators as the engine receives them (read before the
/// couplings are written in parameters): every vertex numerator, expanded, is read term by term; a vertex with a
/// label holds exactly one label in every term, all of one occurrence integer; no two vertices share an integer;
/// an edge or the global numerator holds no label. The monomials are the product over the occurrences of their
/// label sets.
///
/// `numerators`: `(site, rule, numerator, is_vertex)` per numerator of the graph.
pub fn label_monomials_of_numerators<'a>(
    numerators: impl IntoIterator<Item = (String, Option<String>, &'a Atom, bool)>,
) -> Result<InputLabels, LabelError> {
    let mut occurrences: BTreeMap<i64, Occurrence> = BTreeMap::new();
    let mut sites: BTreeMap<i64, String> = BTreeMap::new();
    for (site, rule, numerator, is_vertex) in numerators {
        if !holds_label_head(numerator) {
            continue;
        }
        if !is_vertex {
            let mut label = String::new();
            numerator.as_view().visitor(&mut |part| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol().get_name() == LABEL_HEAD
                    && label.is_empty()
                {
                    label = part.to_canonical_string();
                }
                label.is_empty()
            });
            return Err(LabelError::LabelOutsideVertex { site, label });
        }
        let expanded = numerator.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            other => vec![other],
        };
        let mut integer = None;
        let mut ids = BTreeSet::new();
        for term in terms {
            let labels = term_labels(term).map_err(|detail| LabelError::LabelInput {
                site: site.clone(),
                detail,
            })?;
            let [(id, own)] = labels.as_slice() else {
                return Err(LabelError::LabelOccurrence {
                    site: site.clone(),
                    detail: format!(
                        "a term with {} labels (exactly one per term at a labelled vertex): {term}",
                        labels.len()
                    ),
                });
            };
            match integer {
                None => integer = Some(*own),
                Some(seen) if seen != *own => {
                    return Err(LabelError::LabelOccurrence {
                        site: site.clone(),
                        detail: format!("labels of the two occurrence integers {seen} and {own}"),
                    });
                }
                Some(_) => {}
            }
            ids.insert(*id);
        }
        let integer = integer.expect("a numerator with a label has a labelled term");
        if let Some(first) = sites.get(&integer) {
            return Err(LabelError::SharedOccurrenceInteger {
                integer,
                first: first.clone(),
                second: site,
            });
        }
        sites.insert(integer, site);
        occurrences.insert(
            integer,
            Occurrence {
                integer,
                rule,
                labels: ids,
            },
        );
    }
    let mut monomials: BTreeSet<Monomial> = BTreeSet::from([Vec::new()]);
    for occurrence in occurrences.values() {
        monomials = monomials
            .iter()
            .flat_map(|monomial| {
                occurrence.labels.iter().map(move |id| {
                    let mut next = monomial.clone();
                    next.push((*id, occurrence.integer));
                    next.sort_unstable();
                    next
                })
            })
            .collect();
    }
    Ok(InputLabels {
        occurrences,
        monomials,
    })
}

/// THE ONE PUBLIC FUNCTION giving a graph's input label monomials: [`label_monomials_of_numerators`] on every
/// vertex numerator (with its rule's name from `model`), every edge numerator and the global numerator of
/// `graph` as the engine receives it.
pub fn input_label_monomials(graph: &Graph, model: &Model) -> Result<InputLabels, LabelError> {
    let mut numerators: Vec<(String, Option<String>, &Atom, bool)> = Vec::new();
    for (_, _, vertex) in graph.underlying.iter_nodes() {
        let rule = vertex
            .vertex_rule
            .and_then(|id| model.vertex_rule_by_id(id).ok())
            .map(|rule| rule.name.clone());
        numerators.push((
            format!("vertex {}", vertex.name.value),
            rule,
            &vertex.num.value,
            true,
        ));
    }
    for (_, edge, data) in graph.underlying.iter_edges() {
        numerators.push((
            format!("edge {}", usize::from(edge)),
            None,
            &data.data.num.value,
            false,
        ));
    }
    numerators.push((
        "the global numerator".to_owned(),
        None,
        &graph.global_prefactor.num,
        false,
    ));
    label_monomials_of_numerators(numerators)
}

/// `graph` with only the decoration `monomial`: in every vertex numerator each label of `monomial` replaced by 1
/// and every other label by 0 (the decoration evaluated alone, [`decide_input_monomials`]).
pub fn decoration_alone(graph: &Graph, monomial: &Monomial) -> Graph {
    let keep: BTreeSet<(i64, i64)> = monomial.iter().copied().collect();
    let mut alone = graph.clone();
    // its own name, so that the workflow trace keeps its stages apart from the graph's
    alone.name = format!("{}/decoration {}", graph.name, monomial_text(monomial));
    for (_, _, vertex) in alone.underlying.iter_nodes_mut() {
        if !holds_label_head(&vertex.num.value) {
            continue;
        }
        vertex.num.value = vertex
            .num
            .value
            .replace_map(|term, _, out| {
                let AtomView::Fun(f) = term else { return };
                if f.get_symbol().get_name() != LABEL_HEAD || f.get_nargs() != 2 {
                    return;
                }
                let args: Vec<Option<i64>> = f.iter().map(integer_of).collect();
                if let [Some(id), Some(integer)] = args.as_slice() {
                    **out = Atom::num(i64::from(keep.contains(&(*id, *integer))));
                }
            });
    }
    alone
}

/// A monomial as text: `lab(101,3)*lab(202,5)`, `1` for the unit.
pub fn monomial_text(monomial: &Monomial) -> String {
    if monomial.is_empty() {
        return "1".to_owned();
    }
    monomial
        .iter()
        .map(|(id, integer)| format!("lab({id},{integer})"))
        .collect::<Vec<_>>()
        .join("*")
}

/// The label monomials of the terms of `keys` (canonical keys, expanded), with the first key `(r, k)` of each.
pub fn key_monomials(keys: &LaurentKeys) -> Result<BTreeMap<Monomial, (u32, u32)>, LabelError> {
    let mut found: BTreeMap<Monomial, (u32, u32)> = BTreeMap::new();
    for (&(r, k), value) in keys {
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            AtomView::Num(_) if expanded.is_zero() => Vec::new(),
            other => vec![other],
        };
        for term in terms {
            let monomial = term_labels(term).map_err(|detail| LabelError::LabelInput {
                site: format!("key (r {r}, k {k})"),
                detail,
            })?;
            found.entry(monomial).or_insert((r, k));
        }
    }
    Ok(found)
}

/// THE POSITIVE DECISION `all_keys_zero` per input monomial, from the graph's keys `keys`: a key monomial that
/// is not an input monomial is refused (`LabelMonomialForeign`); a graph with ONE decoration is decided by its
/// own evaluation (`all_keys_zero` = no key); otherwise a monomial with a term in a key is not zero
/// (`present_in_keys`), and a monomial absent from every key is decided by `evaluate_alone`, the keys of its
/// decoration evaluated alone ([`decoration_alone`]): zero keys give `all_keys_zero: true` (`own_evaluation`),
/// non-zero keys refuse the graph (`LabelDecorationLost`), an error refuses it (`LabelDecorationUndecided`). A
/// missing monomial is never read as a zero.
pub fn decide_input_monomials(
    graph_name: &str,
    input: &InputLabels,
    keys: &LaurentKeys,
    mut evaluate_alone: impl FnMut(&Monomial) -> eyre::Result<LaurentKeys>,
) -> Result<Vec<MonomialDecision>, LabelError> {
    let present = key_monomials(keys)?;
    if let Some((monomial, (r, k))) = present
        .iter()
        .find(|(monomial, _)| !input.monomials.contains(*monomial))
    {
        return Err(LabelError::LabelMonomialForeign {
            r: *r,
            k: *k,
            monomial: monomial.clone(),
        });
    }
    if input.monomials.len() == 1 {
        let monomial = input.monomials.first().cloned().unwrap_or_default();
        return Ok(vec![MonomialDecision {
            monomial,
            all_keys_zero: keys.values().all(|value| value.is_zero()),
            decided_by: DecidedBy::GraphEvaluation,
            seconds: 0.0,
        }]);
    }
    let mut decisions = Vec::new();
    for monomial in &input.monomials {
        if present.contains_key(monomial) {
            decisions.push(MonomialDecision {
                monomial: monomial.clone(),
                all_keys_zero: false,
                decided_by: DecidedBy::PresentInKeys,
                seconds: 0.0,
            });
            continue;
        }
        let started = std::time::Instant::now();
        let alone = evaluate_alone(monomial).map_err(|error| LabelError::LabelDecorationUndecided {
            monomial: monomial.clone(),
            error: format!("{error:#}"),
        })?;
        let seconds = started.elapsed().as_secs_f64();
        // the cost of the decision, in the workflow trace under the graph's own name
        crate::uv::approx::prefactor::trace_graph(graph_name);
        crate::uv::approx::prefactor::trace_line(
            "label_decoration_alone",
            seconds,
            (0, 0),
            (0, 0),
            None,
            json!({"monomial": monomial_text(monomial)}),
            -1,
        );
        let nonzero: Vec<String> = alone
            .iter()
            .filter(|(_, value)| !value.is_zero())
            .map(|((r, k), value)| format!("(r {r}, k {k}): {}", value.to_canonical_string()))
            .collect();
        if !nonzero.is_empty() {
            let mut text = nonzero.join("; ");
            if text.chars().count() > 2000 {
                text = text.chars().take(2000).collect::<String>() + " ...";
            }
            return Err(LabelError::LabelDecorationLost {
                monomial: monomial.clone(),
                keys: text,
            });
        }
        decisions.push(MonomialDecision {
            monomial: monomial.clone(),
            all_keys_zero: true,
            decided_by: DecidedBy::OwnEvaluation,
            seconds,
        });
    }
    crate::uv::approx::prefactor::trace_line(
        "label_decisions",
        decisions.iter().map(|decision| decision.seconds).sum(),
        (0, 0),
        (0, 0),
        None,
        json!({
            "monomials": decisions.len(),
            "own_evaluations": decisions
                .iter()
                .filter(|decision| decision.decided_by == DecidedBy::OwnEvaluation)
                .count(),
        }),
        -1,
    );
    Ok(decisions)
}

// ---------------------------------------------------------------------------------------------------------------
// The eliminated external momentum.
// ---------------------------------------------------------------------------------------------------------------

/// The external momentum (its index `i` of `P(i)`, the order of the record's `legs`) that the graph's
/// loop-momentum basis expresses through the others by momentum conservation: the external whose own edge has
/// no component on itself; `None` if every external is independent (no such edge).
pub fn eliminated_external_momentum(graph: &Graph) -> Option<usize> {
    let lmb = &graph.loop_momentum_basis;
    lmb.ext_edges
        .iter_enumerated()
        .position(|(external, edge)| lmb.edge_signatures[*edge].external[external] == SignOrZero::Zero)
}

/// `Err(EliminatedMomentumInKey)` if a key holds the external momentum `momentum` (as `P(momentum, ..)`,
/// `pbar(momentum, ..)` or `phat(momentum, ..)`).
pub fn check_eliminated_momentum(keys: &LaurentKeys, momentum: usize) -> Result<(), LabelError> {
    let heads = [GS.external_mom, pbar_symbol(), phat_symbol()];
    for (&(r, k), value) in keys {
        let mut found = false;
        value.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && heads.contains(&f.get_symbol())
                && f.get_nargs() >= 1
                && integer_of(f.iter().next().expect("one argument")) == Some(momentum as i64)
            {
                found = true;
            }
            !found
        });
        if found {
            return Err(LabelError::EliminatedMomentumInKey { r, k, momentum });
        }
    }
    Ok(())
}

/// The record's `occurrence_labels` and `input_monomials` fields for `input`, the keys' monomials
/// `present` and the `decisions`.
pub fn label_fields(
    input: &InputLabels,
    present: &BTreeSet<Monomial>,
    decisions: &[MonomialDecision],
) -> (Value, Value) {
    let pairs = |monomial: &Monomial| -> Value {
        Value::Array(monomial.iter().map(|(id, integer)| json!([id, integer])).collect())
    };
    let occurrence_labels = json!({
        "vertices": input.occurrences.values().map(|occurrence| json!({
            "vertex": occurrence.integer,
            "rule": occurrence.rule,
            "labels": occurrence.labels.iter().collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "monomials": present.iter().map(pairs).collect::<Vec<_>>(),
    });
    let input_monomials = Value::Array(
        decisions
            .iter()
            .map(|decision| {
                json!({
                    "labels": pairs(&decision.monomial),
                    "all_keys_zero": decision.all_keys_zero,
                    "decided_by": decision.decided_by.as_str(),
                })
            })
            .collect(),
    );
    (occurrence_labels, input_monomials)
}

/// The monomial part of the integrity check on a record of a model with an index-model block: the label monomials of
/// the record's keys together with the input monomials flagged `all_keys_zero` EQUAL the record's input monomials,
/// and no flagged monomial has a term in a key. A decoration lost from the keys (a planted removal) is a missing
/// monomial: refused.
pub fn record_monomials_agree(record: &Value) -> Result<(), String> {
    let monomial_of = |value: &Value| -> Result<Monomial, String> {
        let mut monomial = Monomial::new();
        for pair in value.as_array().ok_or("a monomial is an array of pairs")? {
            let (Some(id), Some(integer)) = (pair[0].as_i64(), pair[1].as_i64()) else {
                return Err(format!("a label pair {pair} is not [id, integer]"));
            };
            monomial.push((id, integer));
        }
        monomial.sort_unstable();
        Ok(monomial)
    };
    let mut input = BTreeSet::new();
    let mut zero = BTreeSet::new();
    for entry in record["input_monomials"]
        .as_array()
        .ok_or("the record has no input_monomials")?
    {
        let monomial = monomial_of(&entry["labels"])?;
        match entry["all_keys_zero"].as_bool() {
            Some(true) => {
                zero.insert(monomial.clone());
            }
            Some(false) => {}
            None => return Err(format!("the input monomial {monomial:?} has no all_keys_zero")),
        }
        input.insert(monomial);
    }
    // exact integers (targeted port, guard 4): the record's key list is read by name; a missing (or `null`) or
    // mistyped `keys` is refused, never read as an empty list (which left only the zero-flagged monomials)
    let key_list = match &record["keys"] {
        Value::Array(list) => list,
        Value::Null => {
            return Err(
                "REFUSED [MissingList] at uv::multiplet_guard::record_monomials_agree: the record has no list `keys`"
                    .to_owned(),
            );
        }
        other => {
            return Err(format!(
                "REFUSED [NotAList] at uv::multiplet_guard::record_monomials_agree: the record has a `keys` that is \
                 not a list: {other}"
            ));
        }
    };
    let mut keys = LaurentKeys::new();
    for entry in key_list {
        // exact integers: THE key reader (`direct_admission::key_coordinate`, the one key reader of the direct
        // method) instead of `as u32`: a key at r = 2^32 overwrote (0, k), and a foreign label monomial of the
        // overwritten key disappeared; a repeated key is refused by name
        let (r, k) = feynkit_renorm::direct_admission::key_coordinate(entry).ok_or_else(|| {
            feynkit_renorm::exact_int::ExactIntError::new(
                "uv::multiplet_guard::record_monomials_agree",
                "a key without a coordinate (r, k) of u32",
                entry,
            )
            .to_string()
        })?;
        let Some(text) = entry["value"].as_str() else {
            return Err(format!("the key (r {r}, k {k}) without value: {entry}"));
        };
        let value = symbolica::try_parse!(text).map_err(|e| format!("key (r {r}, k {k}): {e}"))?;
        if keys.insert((r, k), value).is_some() {
            return Err(format!(
                "DuplicateKey: {} has the key (r {r}, k {k}) twice",
                record["id"].as_str().unwrap_or("?")
            ));
        }
    }
    let present: BTreeSet<Monomial> = key_monomials(&keys)
        .map_err(|e| e.to_string())?
        .into_keys()
        .collect();
    if let Some(both) = present.intersection(&zero).next() {
        return Err(format!(
            "the monomial {both:?} is flagged all_keys_zero but has a term in a key"
        ));
    }
    let union: BTreeSet<Monomial> = present.union(&zero).cloned().collect();
    if union != input {
        let missing: Vec<&Monomial> = input.difference(&union).collect();
        let foreign: Vec<&Monomial> = union.difference(&input).collect();
        return Err(format!(
            "the key monomials and the zero-flagged ones are not the input monomials: missing {missing:?} (a \
             decoration lost), foreign {foreign:?}"
        ));
    }
    Ok(())
}

#[cfg(test)]
#[path = "multiplet_guard_tests.rs"]
mod tests;

#[cfg(test)]
mod exact_int_sites {
    //! Exact integers: `term_labels` refuses a label under a power that is not a positive integer.
    use super::*;

    #[test]
    fn a_labelled_power_is_exact_or_refused() {
        let labels = |text: &str| term_labels(symbolica::parse!(text).as_view());
        assert_eq!(labels("UFO::lab(1,2)^2*x").unwrap(), vec![(1, 2), (1, 2)]);
        // a label-free base under any power adds nothing, as before
        assert_eq!(labels("UFO::lab(1,2)*pi^-2").unwrap(), vec![(1, 2)]);
        // these labels must not be counted once
        for text in ["UFO::lab(1,2)^-2*x", "UFO::lab(1,2)^(1/2)*x"] {
            let e = labels(text).unwrap_err();
            assert!(
                e.contains("REFUSED [NotExactInteger] at uv::multiplet_guard::term_labels"),
                "{text}: {e}"
            );
        }
    }

    /// A label in an exponent (bare, nested, or beside a valid labelled factor) is refused; label-free reciprocal
    /// powers and positive integral labelled powers read as before. In an earlier version the base walk never saw
    /// the exponent: `x^lab(1,2)` read as no label, `lab(1,2)*x^lab(3,4)` as `[(1, 2)]`.
    #[test]
    fn a_label_in_an_exponent_is_refused() {
        let labels = |text: &str| term_labels(symbolica::parse!(text).as_view());
        let refused = "a label stands in the exponent of";
        // (term, the labels read; Err: the refusal)
        let cases: [(&str, Result<Vec<(i64, i64)>, &str>); 6] = [
            ("x^UFO::lab(1,2)", Err(refused)),
            ("x^(2*UFO::lab(1,2))", Err(refused)),
            ("x^f(UFO::lab(1,2))", Err(refused)),
            ("UFO::lab(1,2)*x^UFO::lab(3,4)", Err(refused)),
            ("UFO::lab(1,2)*pi^-2", Ok(vec![(1, 2)])),
            ("UFO::lab(1,2)^2*x", Ok(vec![(1, 2), (1, 2)])),
        ];
        for (text, want) in cases {
            match (labels(text), want) {
                (Ok(got), Ok(want)) => assert_eq!(got, want, "{text}"),
                (Err(e), Err(want)) => assert!(e.contains(want), "{text}: {e}"),
                (got, want) => panic!("{text}: {got:?}, expected {want:?}"),
            }
        }
    }

    /// Guard 4 (targeted port): `record_monomials_agree` reads the record's key list by name and each key's
    /// coordinate through THE key reader (`direct_admission::key_coordinate`); a repeated key is refused by name.
    #[test]
    fn the_monomial_check_reads_its_key_list_and_coordinates_by_name() {
        let record = |keys: Option<Value>| {
            let mut r = json!({"id": "g", "input_monomials": []});
            if let Some(keys) = keys {
                r["keys"] = keys;
            }
            record_monomials_agree(&r)
        };
        // the planted control: no input monomial and no key
        assert_eq!(record(Some(json!([]))), Ok(()));
        let site = "uv::multiplet_guard::record_monomials_agree";
        for keys in [None, Some(Value::Null)] {
            assert_eq!(
                record(keys),
                Err(format!("REFUSED [MissingList] at {site}: the record has no list `keys`"))
            );
        }
        assert_eq!(
            record(Some(json!({"r": 0, "k": 1, "value": "0"}))),
            Err(format!(
                "REFUSED [NotAList] at {site}: the record has a `keys` that is not a list: {}",
                json!({"r": 0, "k": 1, "value": "0"})
            ))
        );
        // r = 2^32 was read `as u32` onto r = 0
        let wide = json!({"r": 1u64 << 32, "k": 1, "value": "0"});
        assert_eq!(
            record(Some(json!([wide.clone()]))),
            Err(format!(
                "REFUSED [NotExactInteger] at {site}: a key without a coordinate (r, k) of u32: {wide}"
            ))
        );
        assert_eq!(
            record(Some(json!([{"r": 0, "k": 1, "value": "0"}, {"r": 0, "k": 1, "value": "0"}]))),
            Err("DuplicateKey: g has the key (r 0, k 1) twice".to_owned())
        );
    }
}
