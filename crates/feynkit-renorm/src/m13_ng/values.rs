//! M13-ng, step 3 (additions 2 and 3): the comparison BY VALUE of the run model's rules with the vertex functions the
//! port's functionals expect, per group (operator, the class's fields in the canonical leg order, canonical flavour
//! factor with its power of `N_g`, power of `eta`, power of `eps`).
//!
//! - **Expected** (never the writer under test): per physical vertex of an operator, the vertex function of every
//!   Laurent key of its functionals on its legs IN THE CANONICAL ORDER ([`LocalFunctional::vertex_function`], momentum
//!   conservation imposed), split at its canonical flavour factors ([`split_vertex`]; a model without generations: the
//!   factor `1`), `d -> 4 - 2 eps` (the writer's convention for couplings) and split by power of `eps`, times `i` (a
//!   rule is `i V`); evaluated by the port's fingerprinter ([`Fingerprinter::evaluate`]).
//! - **Written**: every rule of the tuple, each colour row walked into (gauge term, canonical word) ([`walk_row`];
//!   without generations the row itself, word `1`); each coupling cell expanded in `N_g`, `eta` and `eps`
//!   ([`poly::parse`]); the gauge part over its components with the builtin exact tables ([`values::evaluate`], the
//!   tables of `fr/groups`), the printed Lorentz structure on the sample's data ([`explicit::Sample::structure`]), the
//!   coupling's other symbols at the fingerprinter's values.
//! - **One comparison per PHYSICAL vertex**: a tuple is an operator and a CLASS, its legs in one canonical order (the
//!   class's fields sorted); every written rule of that class is TRANSPORTED to it (its printed leg `k` takes the data
//!   of the canonical leg of the same field, identical fields in printed order, and the rule is multiplied by the sign
//!   of the permutation of its odd legs: the Grassmann sign of reordering the functional derivatives) and the SUM of
//!   the transported rules is compared ONCE with the expected vertex at the canonical order; coverage is on the same
//!   canonical classes.
//! - **The same samples on both sides**: the fingerprinter's momenta (sum zero) and product polarisations: per leg a
//!   random Lorentz vector or spinor, the generation slot at its first component, then dropped ([`Samples::reduced`]),
//!   and EVERY GAUGE COMPONENT TUPLE apart: the expected side is evaluated on the unit vectors of each tuple's
//!   components, the written side reads its dense gauge tensor ([`values::evaluate`]) at the tuple (transported to the
//!   rule's printed legs), and the equality key of a group holds the tuple: a group is equal iff it is equal at every
//!   component tuple (the design's per-component equality); only the Lorentz and spinor slots are random contractions
//!   (Schwartz-Zippel per sample). The expected side is evaluated as `sum_g G_g[c] R_g[j]` ([`gauge_split`]: per term
//!   its factors with gauge labels and the rest; no label joins the two): the gauge parts on the unit vectors of every
//!   component tuple (once per field: the group tables depend on the field only), the rests on the random vectors of
//!   every sample; this is exactly the unsplit vertex on the product polarisation of (j, c). A GUARD re-evaluates the
//!   unsplit vertex on random gauge vectors at every sample, dimension, seed and field and refuses `m13ng_input` unless
//!   it equals the split values projected on those vectors.
//! - Dimensions `D` DERIVED per tuple (by the rule of the bound on BOTH operands, the object as it is delivered to the
//!   decision): the maximal bounds ([`BoundSet`]) of every term of the printed Lorentz structures of the tuple's rules
//!   ([`printed_bound`]: full and hatted gamma matrices and metrics or momenta with an open index in `h`, contracted
//!   metrics (traces of hatted metrics included) and full scalar products in `t`) and of every term of the expected
//!   functionals on the tuple's class ([`BoundSet::of_functional_terms`]); the dimensions are `4, 6, 8` and the next
//!   even ones until every bound is decided ([`decides`]: at least the degree in `D - 4` plus one dimensions that see
//!   the term); a bound that [`MAX_DIMENSION`] does not decide is refused by name ([`DIMENSION`]). No dimension is the
//!   caller's on the admission's path ([`ValueOptions::dims`] is a diagnostic's choice). Two seeds, in EVERY field of
//!   the one function.1 ([`decision_fields`]); each group decided by [`decide_in_fields`] (a disagreement of the fields
//!   is its own refusal). Never `index_model::values::fields()`, never the fixed modulus of `model_values`.
//!
//! - **The roles of the spinor indices**: first of all, whatever the dimensions (a diagnostic's included), every term
//!   of every Lorentz structure of EVERY vertex rule of the file is checked by the one check
//!   [`crate::index_model::spinor_roles::check`], on the same JSON: a summed spinor label once a row and once a column
//!   (i), each leg's spinor label used once and every fermion leg's label used (ii), every open chain from the
//!   barred-fermion leg (row) to the fermion leg (column) (iii). A violation is refused [`SPINOR_CHAIN`], its kind in
//!   the detail: the printed evaluator reads a matrix product by labels only (a contraction of two rows or two columns,
//!   or a reversed chain, is a number there, not a refusal).
//! - **No closed spinor cycle**: then, on every Lorentz structure a compared rule names, a closed spinor cycle
//!   ([`spinor_cycles`]) is refused [`SPINOR_CYCLE`]: the two sides do not agree on its value (`2^(D/2)` printed, `4`
//!   expected).
//!
//! **What an admission states**: "At the compared dimensions D = 4, 6, 8, extended by 2 while undecided and refused
//! past 14, equality of the written and the expected vertex values is an identity in D, up to the chance of an unlucky
//! sample, for a document chosen independently of the comparison's sample stream." STATEMENT line 1
//! ([`super::Admission::propagators`]): the two-leg classes of the operators of [`ValueOptions::propagators`] (`S0`)
//! are not expected of the vertex rules. The values comparison does not read the run model's `propagators`; the
//! propagator gate does ([`super::propagators`]). The sample stream is fixed and public (the seeds and samples of
//! [`ValueOptions::default`]; `pi` and the Lorentz, spinor and guard vectors drawn from public inputs,
//! [`guard_vectors`]): a document built against it can be admitted; the claim is provisional.
//!
//! - **Every written tuple of an operator of [`ValueOptions::propagators`] is one the expected side creates** (the
//!   KIND). The expected side creates no two-leg class of such an operator without a source leg (the propagator
//!   gate's), and no class its functionals lack; a written tuple of any such class would otherwise be compared with an
//!   expected value made for it (a second two-point term of `S0`, passed so). It is refused
//!   [`WRITTEN_PROPAGATOR_CLASS`] after both sides are built, before any value, the operator, the class and the written
//!   rules in the detail. For the other operators a written tuple of a class the functionals lack is compared with the
//!   expected value 0, and its group, written and not expected, is refused by the coverage stage (`m13ng_coverage`)
//!   unless every coupling of it is the zero polynomial (no written group): such a rule adds nothing to any amplitude.
//!
//! Refusals by name: [`SPINOR_CHAIN`]; [`SPINOR_CYCLE`]; [`WRITTEN_PROPAGATOR_CLASS`]; [`VALUE`] (a group that differs, or whose fields disagree); [`INPUT`] (an
//! input this cannot read: no index-model block or value set, a coupling or structure that does not parse, a symbol
//! without a value, a leg slot without a counterpart, a vertex function or a split that fails).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde_json::Value;
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::{Group, INPUT, refuse};
use crate::exact::{FieldArray, decide_in_fields, decision_fields};
use crate::fingerprint::{Fingerprinter, SpinorBasis};
use crate::flavour_split::split_vertex;
use crate::flavour_words::FlavourFactor;
use crate::functional::{LabelKind, LocalFunctional, heads, label_factor, label_kind, standard_legs};
use crate::index_model::explicit::{ExplicitNetwork, OpenLabel};
use crate::index_model::values;
use crate::networks::build::NetModel;
use crate::networks::flavour::{alphabet, flavour_spaces};
use crate::ng_rules::{RulesRefusal, walk_row};
use crate::orders::{BoundSet, MAX_DIMENSION, TermBound, decides, needed_dimension};
use crate::rules_min::explicit;
use crate::rules_min::lorentz::{Factor, Name, Sp, parse_product, split_top};
use crate::rules_min::num::Q;
use crate::rules_min::poly::{self, Poly};
use crate::spec::Model;
use crate::store::LaurentKey;

/// A group whose printed rules differ by value from the expected vertex (or whose decision fields disagree).
pub const VALUE: &str = "m13ng_value";
/// A tuple whose terms (written or expected) no set of dimensions up to [`MAX_DIMENSION`] decides.
pub const DIMENSION: &str = "m13ng_dimension";
/// A written tuple of an operator of [`ValueOptions::propagators`] that the expected side does not create: a two-leg
/// class without a source leg (the propagator gate's), or a class the operator's functionals lack. Refused after both
/// sides are built, before any value.
pub const WRITTEN_PROPAGATOR_CLASS: &str = "m13ng_written_propagator_class";
/// A written Lorentz structure of a compared rule that holds a CLOSED spinor cycle ([`spinor_cycles`]). Refused,
/// never normalised: the printed evaluator ([`explicit::Sample::structure`]) gives a closed cycle the trace of the
/// `2^(D/2)`-dimensional unit matrix, the expected side `4` ([`crate::fingerprint::Representation::trace_norm`]),
/// and no count of `D` closes an exponential; a TRUE identity with a closed cycle is refused as well.
pub const SPINOR_CYCLE: &str = "m13ng_spinor_cycle";
/// A written vertex rule whose spinor indices break their roles: the refusal of
/// [`crate::index_model::spinor_roles::check`] on the model file's JSON, its kind ((i), (ii), (iii) or unreadable),
/// rule, operator, Lorentz structure, term and label in the detail. Checked first, on every vertex rule of the file.
pub const SPINOR_CHAIN: &str = "m13ng_spinor_chain";
/// The two representations of the Dirac algebra every value is compared in, with their names in a refusal's detail:
/// the Dirac representation, and [`SpinorBasis::Skew`] (`S M S^-1`, `S = 1 + N`, `N` the unit superdiagonal), in which
/// `gamma5`, `ProjM` and `ProjP` are not symmetric. Every (dimension, seed) is evaluated in both on the SAME samples:
/// the Lorentz, spinor and guard vectors, `pi`, the parameter values and the fingerprinter's samples depend on (seed,
/// class, salt, sample, prime, dimension) only, never on the basis. A group equal in one and not in the other is
/// refused [`VALUE`], the representation named.
pub const BASES: [(SpinorBasis, &str); 2] = [
    (SpinorBasis::Dirac, "the Dirac representation"),
    (SpinorBasis::Skew, "the second representation (S = 1 + N)"),
];

/// The symbol of the number of generations.
const N_G: &str = crate::writer::generations::N_G;

/// The settings of the comparison.
#[derive(Clone, Debug)]
pub struct ValueOptions {
    /// `None` (the default, the admission's): the dimensions DERIVED per tuple from both operands (module
    /// documentation); `Some`: a DIAGNOSTIC's explicit dimensions for every tuple.
    pub dims: Option<Vec<usize>>,
    /// The seeds (two).
    pub seeds: Vec<u64>,
    /// Samples per tuple, dimension, seed and field.
    pub samples: usize,
    /// The operators whose two-leg classes are the propagators (the tree action `S0`: the file writes its bilinear
    /// part as propagators, not as vertex rules): those classes are not expected of the vertex rules, EXCEPT a
    /// two-leg class with a source leg, which the writer writes as a vertex rule
    /// ([`crate::rules::is_vertex_class`]): it is expected and compared like every vertex. A WRITTEN tuple of these
    /// operators that the expected side does not create is refused [`WRITTEN_PROPAGATOR_CLASS`].
    pub propagators: BTreeSet<String>,
}

impl Default for ValueOptions {
    fn default() -> Self {
        Self {
            dims: None,
            seeds: vec![1, 2],
            samples: 2,
            propagators: ["S0".to_owned()].into(),
        }
    }
}

/// What the comparison did.
#[derive(Clone, Debug, Default)]
pub struct ValueReport {
    /// Physical vertices (an operator and a class, written or expected only) compared.
    pub tuples: usize,
    /// Groups decided.
    pub groups: usize,
    /// (group, gauge component tuple) pairs decided: the equality key of a group holds its component tuple.
    pub components: usize,
    /// Groups with a non-zero value on either side.
    pub nonzero: usize,
    /// Numbers compared (all fields, dimensions, seeds, samples).
    pub values: usize,
    /// The representations of [`BASES`] in which numbers were compared, by name (a comparison that skips one is seen
    /// by a test that is not ignored).
    pub bases: BTreeSet<&'static str>,
    /// The refusals, each named [`VALUE`].
    pub failures: Vec<String>,
    /// The fields (`name p`), from [`crate::exact::decision_fields_text`].
    pub fields: String,
    /// The dimension sets used, each with the number of tuples compared in it.
    pub dimensions: BTreeMap<Vec<usize>, usize>,
    /// Groups zero on both sides at every sample (agree; listed so a reader sees what the values did not test).
    pub zero: Vec<String>,
    /// The coverage groups (operator, sorted fields, factor) whose expected vertex is NOT zero, decided by
    /// [`decide_in_fields`] on the expected values of all their (`eta`, `eps`) powers (a vertex function the port
    /// prints non-zero that vanishes at every sample, e.g. by momentum conservation or Grassmann symmetry, is zero).
    pub expected_nonzero: BTreeSet<Group>,
    /// sha256 of every compared number (group, field, dimension, seed, expected and printed values) in order: the
    /// digest of this comparison's value output.
    pub digest: String,
}

/// One group: operator, the class's fields (canonical order), factor text (with its power of `N_g`), power of `eta`,
/// power of `eps`.
type GroupKey = (String, Vec<String>, String, u32, i64);

/// One written contribution: (group key's factor text, `r`, `e`), the gauge network (none: the factor 1), the
/// Lorentz structure's text, the coupling's coefficient (other symbols only).
struct Contribution {
    factor: String,
    r: u32,
    e: i64,
    gauge: Option<ExplicitNetwork>,
    lorentz: String,
    coupling: Poly,
}

/// A printed rule of a physical vertex, transported to the vertex's canonical leg order.
struct WrittenRule {
    /// The rule's name.
    name: String,
    /// Its printed leg `k` (from 0) -> the canonical leg (from 0) whose data it takes.
    to_canon: Vec<usize>,
    /// The Grassmann sign of the transport is `-1` (an odd permutation of the odd legs).
    negative: bool,
    /// The open gauge labels of its printed legs (index-model slots), with their spaces.
    open: Vec<(OpenLabel, String)>,
    written: Vec<Contribution>,
}

/// A physical vertex: an operator and a class, its legs in the canonical order (the fields sorted).
struct Tuple {
    /// The dimensions the tuple is compared in.
    dims: Vec<usize>,
    operator: String,
    /// The canonical legs: the class's fields, sorted.
    fields: Vec<String>,
    rules: Vec<WrittenRule>,
    /// (factor text, r, e) -> the expected piece `V` at the canonical order (without the factor `i`).
    expected: BTreeMap<(String, u32, i64), Atom>,
}

/// The transport of printed legs `printed` (fields) to the canonical order `canonical` (the same fields sorted):
/// printed leg `k` -> the first unused canonical leg of its field; and whether the permutation of the odd legs is odd.
fn transport(printed: &[String], canonical: &[String], odd: &dyn Fn(&str) -> bool) -> (Vec<usize>, bool) {
    let mut used = vec![false; canonical.len()];
    let mut to = Vec::with_capacity(printed.len());
    for f in printed {
        let j = (0..canonical.len())
            .find(|j| !used[*j] && canonical[*j] == *f)
            .expect("the canonical legs are the printed fields sorted");
        used[j] = true;
        to.push(j);
    }
    let seq: Vec<usize> = printed.iter().zip(&to).filter(|(f, _)| odd(f)).map(|(_, j)| *j).collect();
    let mut inversions = 0usize;
    for a in 0..seq.len() {
        for b in a + 1..seq.len() {
            if seq[a] > seq[b] {
                inversions += 1;
            }
        }
    }
    (to, inversions % 2 == 1)
}

fn input(detail: impl Into<String>) -> RulesRefusal {
    refuse(INPUT, detail)
}

/// The coupling polynomial split by the powers of `N_g`, `eta` and `eps`: `(k, r, e) -> coefficient`.
fn split_coupling(p: &Poly, name: &str) -> Result<BTreeMap<(u32, u32, i64), Poly>, RulesRefusal> {
    let mut out: BTreeMap<(u32, u32, i64), Poly> = BTreeMap::new();
    for (mono, q) in p {
        let (mut k, mut r, mut e) = (0i64, 0i64, 0i64);
        let mut rest = Vec::new();
        for (s, n) in mono {
            match s.as_str() {
                x if x == N_G => k += n,
                "eta" => r += n,
                "eps" => e += n,
                _ => rest.push((s.clone(), *n)),
            }
        }
        let k = u32::try_from(k).map_err(|_| input(format!("coupling {name}: a power {k} of {N_G}")))?;
        let r = u32::try_from(r).map_err(|_| input(format!("coupling {name}: a power {r} of eta")))?;
        let slot = out.entry((k, r, e)).or_default();
        let term: Poly = [(rest, q.clone())].into();
        *slot = poly::add(slot, &term, &Q::real(1.into()));
    }
    out.retain(|_, p| !p.is_empty());
    Ok(out)
}

/// The terms of an expanded atom split by the power of `eps` (a fresh symbol after `d -> 4 - 2 eps`).
fn by_eps_power(a: &Atom, eps: Symbol) -> Result<BTreeMap<i64, Atom>, RulesRefusal> {
    let mut out: BTreeMap<i64, Atom> = BTreeMap::new();
    let expanded = a.expand();
    let terms: Vec<AtomView> = match expanded.as_view() {
        AtomView::Add(add) => add.iter().collect(),
        AtomView::Num(n) if n.is_zero() => Vec::new(),
        v => vec![v],
    };
    for t in terms {
        let factors: Vec<AtomView> = match t {
            AtomView::Mul(m) => m.iter().collect(),
            v => vec![v],
        };
        let mut power = 0i64;
        let mut rest = Atom::num(1);
        for f in factors {
            match f {
                AtomView::Var(v) if v.get_symbol() == eps => power += 1,
                AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == eps) => {
                    let e = p.get_base_exp().1;
                    power += e
                        .to_canonical_string()
                        .parse::<i64>()
                        .map_err(|_| input(format!("a power of eps {e}")))?;
                }
                other => rest *= other.to_owned(),
            }
        }
        let slot = out.entry(power).or_insert_with(|| Atom::num(0));
        *slot = &*slot + &rest;
    }
    Ok(out)
}

/// A SplitMix64 value from a list of integers (the sample data of this comparison: independent of every producer's
/// stream; deterministic).
pub(super) fn mix(parts: &[u64]) -> u64 {
    let mut z: u64 = 0x5EED_0F13_A9C3_77D1;
    for p in parts {
        z ^= p.wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_add(z << 6).wrapping_add(z >> 2);
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = z;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z = x ^ (x >> 31);
    }
    z
}

/// An expected vertex split per term into its gauge part and the rest ([`gauge_split`]).
type Split = Vec<(Atom, Atom)>;

/// The gauge slots of a physical vertex's canonical legs: (leg from 1, group, adjoint, dimension).
type GaugeAxes = Vec<(usize, String, bool, usize)>;

/// The gauge parts' values at every component tuple, per (tuple, key, part).
type GaugeValues = HashMap<(usize, (String, u32, i64), usize), Vec<u64>>;

/// A slot of a leg: (its gauge axis, its random vectors per sample); both `None`: a generation slot.
type LegSlot = (Option<usize>, Option<Vec<Vec<u64>>>);

/// `rest(sample, per vectors, component)`: a polarisation component of a slot that is not a gauge axis.
type RestPolarisation<'a> = dyn Fn(usize, &[Vec<u64>], usize) -> u64 + 'a;

/// Whether `view` holds a gauge label (adjoint, fundamental) and whether it holds another label, at any depth (a
/// label is not entered).
fn label_spaces(view: AtomView) -> (bool, bool) {
    if let Some(k) = label_kind(view) {
        return (matches!(k, LabelKind::Adjoint | LabelKind::Fundamental), !matches!(k, LabelKind::Adjoint | LabelKind::Fundamental));
    }
    let mut out = (false, false);
    let mut visit = |v: AtomView| {
        let (g, o) = label_spaces(v);
        out = (out.0 || g, out.1 || o);
    };
    match view {
        AtomView::Fun(f) => f.iter().for_each(&mut visit),
        AtomView::Pow(pw) => {
            let (b, e) = pw.get_base_exp();
            visit(b);
            visit(e);
        }
        AtomView::Mul(m) => m.iter().for_each(&mut visit),
        AtomView::Add(a) => a.iter().for_each(&mut visit),
        _ => {}
    }
    out
}

/// The expected vertex `a` (one flavour factor and Laurent key) as `sum_g G_g R_g`: per term of its expansion, `G` the
/// product of its factors with gauge labels (adjoint, fundamental: the group heads and their dummies) and `R` the
/// product of the others (numbers, parameters, Lorentz, spinor, momentum and flavour heads); the `R` of the terms with
/// the same `G` summed. Gauge labels and the other labels are of different spaces, so no label joins a factor of `G`
/// to one of `R`: on polarisations that are per leg a gauge vector times the rest, the value of a term is the product
/// of the values of its two parts. Refuses a factor with gauge AND other labels.
fn gauge_split(a: &Atom) -> Result<Split, String> {
    let expanded = a.expand();
    let mut groups: BTreeMap<String, (Atom, Atom)> = BTreeMap::new();
    for term in crate::functional::terms(&expanded) {
        let mut g = Atom::num(1);
        let mut r = Atom::num(1);
        for fa in crate::functional::factors(term) {
            match label_spaces(fa) {
                (true, true) => return Err(format!("the factor {fa} carries gauge and other labels")),
                (true, false) => g *= fa.to_owned(),
                _ => r *= fa.to_owned(),
            }
        }
        let e = groups.entry(g.to_string()).or_insert_with(|| (g, Atom::num(0)));
        let acc = std::mem::replace(&mut e.1, Atom::num(0));
        e.1 = acc + r;
    }
    Ok(groups.into_values().collect())
}

pub(super) fn nonzero(parts: &[u64], p: u64) -> u64 {
    let mut salt = 0u64;
    loop {
        let mut v: Vec<u64> = parts.to_vec();
        v.push(salt);
        let x = mix(&v) % p;
        if x != 0 {
            return x;
        }
        salt += 1;
    }
}

/// The comparison's random gauge vectors of the guard at sample `sample` of the tuple numbered `tuple` (dimension
/// `dim`, seed `seed`, prime `p`): per gauge axis `a` of dimension `axes[a]`, its vector, component `c` drawn by
/// `nonzero` from (the guard's salt, `seed`, `dim`, `p`, `tuple`, `a`, `sample`, `c`): the stream and 2, unchanged.
/// ONE function: [`compare_values`] and the test of the propagators' values draw them here.
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, m13_ng::values::guard_vectors};
/// let p = PrimeField::standard().p();
/// let g = guard_vectors(1, 4, p, 0, &[2, 5], 1);
/// assert_eq!((g.len(), g[0].len(), g[1].len()), (2, 2, 5));
/// assert!(g.iter().flatten().all(|x| *x != 0 && *x < p));
/// assert_eq!(g, guard_vectors(1, 4, p, 0, &[2, 5], 1));
/// ```
#[must_use]
pub fn guard_vectors(seed: u64, dim: usize, p: u64, tuple: usize, axes: &[usize], sample: usize) -> Vec<Vec<u64>> {
    axes.iter()
        .enumerate()
        .map(|(a, &d)| {
            (0..d)
                .map(|c| nonzero(&[0x67_7561_7264, seed, dim as u64, p, tuple as u64, a as u64, sample as u64, c as u64], p))
                .collect()
        })
        .collect()
}

/// The maximal bounds of the terms of a printed Lorentz structure (the file's text, each top-level term apart): a
/// full or hatted `Gamma` counts in `h`; a full or hatted `Metric` with an index of a leg counts in `h`, one with
/// both indices summed (a contraction or a trace, `Metric(Hat(dummy(i)),Hat(dummy(i)))`) in `t`; a full or hatted
/// momentum with the index of a leg in `h`; two momenta on one summed index (a full or hatted scalar product) in
/// `t`; a barred object (or a metric with a barred index: barred or zero) and the Levi-Civita symbol
/// (four-dimensional) count in neither. Each counted object marks the term hatted (it vanishes at `D = 4` in its
/// hatted part).
///
/// FAIL-CLOSED by design (no change): every closed `Metric` counts `1` in `t`, so a product of five or more of
/// them (true degree 1 in `D` when they are one chain) is counted `t = 5` or more; its bound needs more dimensions
/// with `D >= 5` than the ones up to [`MAX_DIMENSION`] and the rule is refused [`DIMENSION`] (`m13ng_dimension`):
/// a false refusal, never a false admission.
///
/// # Errors
///
/// [`INPUT`]: a term the structure parser refuses.
pub fn printed_bound(text: &str) -> Result<BoundSet, RulesRefusal> {
    let mut out = BoundSet::default();
    for term in split_top(text.trim(), '+') {
        let (_, fs) = parse_product(&term).map_err(|e| input(format!("the Lorentz structure {text:?}: {e}")))?;
        let mut b = TermBound::default();
        let mut on_dummy: BTreeMap<usize, usize> = BTreeMap::new();
        let barred = |ix: &crate::rules_min::lorentz::Ix| ix.mark == Some(Sp::B);
        let open = |ix: &crate::rules_min::lorentz::Ix| matches!(ix.name, Name::E(_));
        for f in &fs {
            match f {
                Factor::Gamma(ix, _, _) if !barred(ix) => {
                    b.h += 1;
                    b.hatted = true;
                }
                Factor::Metric(a, c) if !barred(a) && !barred(c) => {
                    if open(a) || open(c) {
                        b.h += 1;
                    } else {
                        b.t += 1;
                    }
                    b.hatted = true;
                }
                Factor::P(ix, _) if !barred(ix) => {
                    if open(ix) {
                        b.h += 1;
                        b.hatted = true;
                    } else if let Name::D(n) = ix.name {
                        *on_dummy.entry(n).or_insert(0) += 1;
                    }
                }
                _ => {}
            }
        }
        let pairs = on_dummy.values().filter(|n| **n >= 2).count();
        if pairs > 0 {
            b.t += pairs;
            b.hatted = true;
        }
        out.insert(b, None);
    }
    Ok(out)
}

/// The CLOSED spinor cycles of a printed Lorentz structure: per top-level term (numbered from 1, with its text),
/// the factors (their text) of every connected component of the spinor labels joined by the rows and columns of
/// `Gamma`, `Identity`, `ProjM`, `ProjP` and `Gamma5` that has no open endpoint (no `idx(1,k)` of a leg); the
/// one-factor self-trace `Identity(dummy(i),dummy(i))` is one. A term the structure parser refuses is skipped here
/// (where the comparison reads it, it is refused [`INPUT`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::m13_ng::values::spinor_cycles;
/// // a closed cycle of two unit matrices; an open chain through the same heads has none
/// let c = spinor_cycles("1+Identity(dummy(1),dummy(2))*Identity(dummy(2),dummy(1))");
/// assert_eq!(c.len(), 1);
/// assert_eq!(c[0].0, 2);
/// assert_eq!(c[0].2, ["Identity(dummy(1),dummy(2))", "Identity(dummy(2),dummy(1))"]);
/// let open = "Identity(idx(1,1),dummy(1))*Gamma(Bar(idx(1,3)),dummy(1),dummy(2))*ProjM(dummy(2),idx(1,2))";
/// assert!(spinor_cycles(open).is_empty());
/// // the self-trace
/// assert_eq!(spinor_cycles("Identity(dummy(7),dummy(7))")[0].2, ["Identity(dummy(7),dummy(7))"]);
/// ```
pub fn spinor_cycles(text: &str) -> Vec<(usize, String, Vec<String>)> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut out = Vec::new();
    for (ti, term) in split_top(text.trim(), '+').into_iter().enumerate() {
        // the spinor-matrix factors of the term: (text, row, column)
        let mut mats: Vec<(String, Name, Name)> = Vec::new();
        let mut parsed = true;
        for part in split_top(term.trim(), '*') {
            let Ok((_, fs)) = parse_product(&part) else {
                parsed = false;
                break;
            };
            for f in fs {
                if let Factor::Gamma(_, r, c) | Factor::Mat(_, r, c) = f {
                    mats.push((part.trim().to_owned(), r, c));
                }
            }
        }
        if !parsed || mats.is_empty() {
            continue;
        }
        // the labels joined by the factors (union-find)
        let mut index: BTreeMap<Name, usize> = BTreeMap::new();
        for (_, r, c) in &mats {
            for n in [*r, *c] {
                let k = index.len();
                index.entry(n).or_insert(k);
            }
        }
        let mut parent: Vec<usize> = (0..index.len()).collect();
        for (_, r, c) in &mats {
            let (a, b) = (root(&mut parent, index[r]), root(&mut parent, index[c]));
            parent[a] = b;
        }
        // per component: an open endpoint?, its factors in the term's order
        let mut components: BTreeMap<usize, (bool, Vec<String>)> = BTreeMap::new();
        for (t, r, _) in &mats {
            let k = root(&mut parent, index[r]);
            components.entry(k).or_default().1.push(t.clone());
        }
        for (n, i) in &index {
            if matches!(n, Name::E(_)) {
                let k = root(&mut parent, *i);
                components.entry(k).or_default().0 = true;
            }
        }
        for (open, factors) in components.into_values() {
            if !open {
                out.push((ti + 1, term.trim().to_owned(), factors));
            }
        }
    }
    out
}

/// The dimensions that decide every bound of `bounds` ([`decides`]): `4, 6, 8` and the next even ones while
/// some bound is undecided; `Err((bound, needed))` when [`MAX_DIMENSION`] does not suffice.
pub(super) fn derived_dimensions(bounds: &BoundSet) -> Result<Vec<usize>, (TermBound, usize)> {
    let mut dims = crate::fingerprint::DEFAULT_DIMENSIONS.to_vec();
    while let Some((b, _)) = bounds.undecided(&dims) {
        let next = dims.last().copied().unwrap_or(8) + 2;
        if next > MAX_DIMENSION {
            return Err((b, needed_dimension(&crate::fingerprint::DEFAULT_DIMENSIONS, b)));
        }
        dims.push(next);
    }
    debug_assert!(bounds.elements().iter().all(|b| decides(&dims, *b)));
    Ok(dims)
}

/// The expected functionals of the operators, from a store's entries: `(operator, [(key, functional)])`.
pub fn expected_of_store(store: &crate::store::OrderStore, ops: &BTreeSet<String>) -> Vec<(String, Vec<(LaurentKey, LocalFunctional)>)> {
    store
        .entries()
        .iter()
        .filter(|e| ops.contains(&e.name))
        .map(|e| (e.name.clone(), e.laurent.iter().map(|(k, f)| (*k, f.clone())).collect()))
        .collect()
}

/// The comparison by value of the rules of the operators of `expected` in the run model `m` with the vertex functions
/// of `expected` (`(operator, [(Laurent key, functional)])`) of the port model `spec`.
///
/// What it states when nothing fails: "At the compared dimensions D = 4, 6, 8, extended by 2 while undecided and
/// refused past 14, equality of the written and the expected vertex values is an identity in D, up to the chance of an
/// unlucky sample, for a document chosen independently of the comparison's sample stream." propagators: not compared
/// (M13-ng).
///
/// # Errors
///
/// [`INPUT`] (module documentation); the walker's refusals.
#[allow(clippy::too_many_lines)]
pub fn compare_values(
    spec: &Model,
    m: &NetModel,
    expected: &[(String, Vec<(LaurentKey, LocalFunctional)>)],
    opts: &ValueOptions,
) -> Result<ValueReport, RulesRefusal> {
    let doc = &m.value;
    let flavoured = alphabet(m)
        .map_err(|e| input(format!("the alphabet: {e}")))?
        .is_some();
    let gen_spaces = flavour_spaces(m);
    let fields = spec.fields();
    let ops: BTreeSet<&str> = expected.iter().map(|(o, _)| o.as_str()).collect();
    let block = m.vm.block.as_ref().ok_or_else(|| input("the model has no index-model block"))?;
    let decl = m.vm.decl.as_ref().ok_or_else(|| input("the model has no declarations"))?;
    let sets: Vec<&String> = block.values.as_ref().map(|v| v.keys().collect()).unwrap_or_default();
    let [set] = sets.as_slice() else {
        return Err(input(format!("the index-model block has {} value sets (one expected)", sets.len())));
    };
    // space -> (group, label)
    let mut space_group: HashMap<String, (String, String)> = HashMap::new();
    for g in block.groups.iter().flatten() {
        for (label, space) in g.spaces.iter().flatten() {
            space_group.insert(space.clone(), (g.name.clone(), label.clone()));
        }
    }
    let field_of = |p: &str| -> Result<String, RulesRefusal> {
        doc.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{p}/field"))
            .and_then(Value::as_str)
            .map(str::to_owned)
            .ok_or_else(|| input(format!("particle {p}: no field in the reverse map")))
    };
    let mut lorentz: HashMap<String, String> = HashMap::new();
    for l in doc["lorentz_structures"].as_array().into_iter().flatten() {
        let (Some(n), Some(s)) = (l["name"].as_str(), l["structure"].as_str()) else {
            return Err(input(format!("a Lorentz structure {l}")));
        };
        lorentz.insert(n.to_owned(), s.to_owned());
    }
    // 0a. the roles of the spinor indices of every vertex rule of the file: the one check
    // `index_model::spinor_roles::check` on the same JSON, before anything is evaluated
    crate::index_model::spinor_roles::check(doc).map_err(|e| refuse(SPINOR_CHAIN, format!("{SPINOR_CHAIN}: {e}")))?;
    // 0b. no written Lorentz structure of a compared rule holds a closed spinor cycle: checked on every
    // structure the rule names, before anything is evaluated and whatever the dimensions (the diagnostic's
    // `opts.dims` included)
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let Some(op) = r["operator"].as_str().filter(|o| ops.contains(*o)) else { continue };
        let name = r["name"].as_str().unwrap_or_default();
        for ln in r["lorentz_structures"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            let Some(text) = lorentz.get(ln) else { continue };
            let cycles = spinor_cycles(text);
            if let Some((term, written, factors)) = cycles.first() {
                return Err(refuse(
                    SPINOR_CYCLE,
                    format!(
                        "{SPINOR_CYCLE}: rule {name} ({op}), Lorentz structure {ln}, term {term} {written:?}: a closed spinor cycle through {} ({} closed spinor cycle(s) in the structure {text:?})",
                        factors.join(" * "),
                        cycles.len()
                    ),
                ));
            }
        }
    }
    let mut couplings: HashMap<String, BTreeMap<(u32, u32, i64), Poly>> = HashMap::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let name = c["name"].as_str().unwrap_or_default().to_owned();
        let e = c["expression"]
            .as_str()
            .ok_or_else(|| input(format!("coupling {name}: no expression")))?;
        let p = poly::parse(e).map_err(|x| input(format!("coupling {name}: {x}")))?;
        couplings.insert(name.clone(), split_coupling(&p, &name)?);
    }
    let block_rules = doc.pointer("/extensions/hepkit_renorm/index_model/rules");
    // 1. the written side: every rule transported to the canonical order of its physical vertex
    let mut tuples: BTreeMap<(String, Vec<String>), Tuple> = BTreeMap::new();
    let odd = |f: &str| fields.get(f).is_some_and(|i| i.odd);
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let Some(op) = r["operator"].as_str().filter(|o| ops.contains(*o)) else { continue };
        let name = r["name"].as_str().unwrap_or_default();
        let particles: Vec<String> = r["particles"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|p| p.as_str().unwrap_or_default().to_owned())
            .collect();
        let fs = particles.iter().map(|p| field_of(p)).collect::<Result<Vec<_>, _>>()?;
        let mut canonical = fs.clone();
        canonical.sort();
        let (to_canon, negative) = transport(&fs, &canonical, &odd);
        let mut open = Vec::new();
        for (k, p) in particles.iter().enumerate() {
            let slots = m
                .particle_slots(p)
                .ok_or_else(|| input(format!("particle {p}: no index-model slots")))?;
            for (j, s) in slots.iter().enumerate() {
                if gen_spaces.contains_key(s) {
                    continue;
                }
                open.push((
                    OpenLabel {
                        leg: u32::try_from(k + 1).map_err(|e| input(e.to_string()))?,
                        slot: u32::try_from(j).map_err(|e| input(e.to_string()))?,
                    },
                    s.clone(),
                ));
            }
        }
        let mut rule = WrittenRule {
            name: name.to_owned(),
            to_canon,
            negative,
            open,
            written: Vec::new(),
        };
        let grid = r["couplings"].as_array().cloned().unwrap_or_default();
        let lnames: Vec<String> = r["lorentz_structures"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|l| l.as_str().unwrap_or_default().to_owned())
            .collect();
        let entry_rows = block_rules
            .and_then(|b| b.get(name))
            .map_or(0, |e| e["rows"].as_array().map_or(0, Vec::len));
        for (i, row) in grid.iter().enumerate() {
            // word -> gauge network of the row
            let words: Vec<(FlavourFactor, Option<ExplicitNetwork>)> = if entry_rows == 0 {
                if !rule.open.is_empty() {
                    return Err(input(format!("rule {name}: gauge slots but no index-model rows")));
                }
                vec![(FlavourFactor::one(), None)]
            } else {
                let idx = if entry_rows == grid.len() {
                    i
                } else if entry_rows == 1 {
                    0
                } else {
                    return Err(input(format!("rule {name}: {entry_rows} rows for {} colour rows", grid.len())));
                };
                if flavoured {
                    let mut by: BTreeMap<FlavourFactor, ExplicitNetwork> = BTreeMap::new();
                    for t in walk_row(m, name, idx)? {
                        by.entry(t.flavour).or_default().terms.push(t.gauge);
                    }
                    by.into_iter().map(|(w, n)| (w, Some(n))).collect()
                } else {
                    let net = m
                        .vm
                        .row_explicit(name, idx)
                        .map_err(|e| input(format!("rules.{name}, row {idx}: [{}] {}", e.name(), e.context)))?;
                    vec![(FlavourFactor::one(), Some(net))]
                }
            };
            for (j, cell) in row.as_array().into_iter().flatten().enumerate() {
                let Some(cn) = cell.as_str() else { continue };
                let parts = couplings
                    .get(cn)
                    .ok_or_else(|| input(format!("rule {name}: coupling {cn} not declared")))?;
                let ln = lnames
                    .get(j)
                    .ok_or_else(|| input(format!("rule {name}: no Lorentz structure in column {j}")))?;
                let text = lorentz
                    .get(ln)
                    .ok_or_else(|| input(format!("rule {name}: Lorentz structure {ln} not declared")))?;
                for ((k, rr, e), coef) in parts {
                    for (w, net) in &words {
                        let mut f = w.clone();
                        if *k > 0 {
                            f.powers.insert(N_G.to_owned(), *k);
                        }
                        rule.written.push(Contribution {
                            factor: f.to_string(),
                            r: *rr,
                            e: *e,
                            gauge: net.clone(),
                            lorentz: text.clone(),
                            coupling: coef.clone(),
                        });
                    }
                }
            }
        }
        tuples
            .entry((op.to_owned(), canonical.clone()))
            .or_insert_with(|| Tuple {
                dims: Vec::new(),
                operator: op.to_owned(),
                fields: canonical,
                rules: Vec::new(),
                expected: BTreeMap::new(),
            })
            .rules
            .push(rule);
    }
    // 2. the expected side: every written class of an operator, and every class of its functionals not written
    let eps = symbolica::symbol!("feynkit_renorm::m13ng_eps");
    let d_value = Atom::num(4) - Atom::num(2) * Atom::var(eps);
    // the (operator, class) pairs the expected side creates, and those of `opts.propagators` it skips
    let mut created: BTreeSet<(String, Vec<String>)> = BTreeSet::new();
    let mut skipped: BTreeSet<(String, Vec<String>)> = BTreeSet::new();
    for (op, keys) in expected {
        let mut classes: BTreeSet<Vec<String>> = BTreeSet::new();
        for (_, f) in keys {
            for c in f.leg_classes(fields).map_err(|e| input(format!("{op}: {e}")))? {
                let mut s = c.clone();
                s.sort();
                classes.insert(s);
            }
        }
        for c in &classes {
            // the propagator gate's classes only: a two-leg class of `opts.propagators` that is not a vertex class
            // (`rules::is_vertex_class`: no source leg); a two-leg SOURCE class of `S0` is expected
            if c.len() == 2 && opts.propagators.contains(op) && !crate::rules::is_vertex_class(fields, c) {
                skipped.insert((op.clone(), c.clone()));
                continue;
            }
            created.insert((op.clone(), c.clone()));
            tuples.entry((op.clone(), c.clone())).or_insert_with(|| Tuple {
                dims: Vec::new(),
                operator: op.clone(),
                fields: c.clone(),
                rules: Vec::new(),
                expected: BTreeMap::new(),
            });
        }
    }
    for t in tuples.values_mut() {
        let legs = standard_legs(fields, &t.fields).map_err(|e| input(format!("{:?}: {e}", t.fields)))?;
        for (op, keys) in expected.iter().filter(|(o, _)| *o == t.operator) {
            for ((r, e), f) in keys {
                let v = f
                    .vertex_function(fields, &legs, true)
                    .map_err(|x| input(format!("{op} {:?}: the vertex function: {x}", t.fields)))?;
                let pieces: BTreeMap<FlavourFactor, Atom> = if flavoured {
                    split_vertex(spec, &v, &legs)
                        .map_err(|x| input(format!("{op} {:?}: the split [{}]: {x}", t.fields, x.name())))?
                } else {
                    [(FlavourFactor::one(), v)].into()
                };
                for (factor, piece) in pieces {
                    let piece = piece
                        .replace(Atom::var(heads().d).to_pattern())
                        .with(d_value.to_pattern());
                    for (j, a) in by_eps_power(&piece, eps)? {
                        let slot = t
                            .expected
                            .entry((factor.to_string(), *r, i64::from(*e) + j))
                            .or_insert_with(|| Atom::num(0));
                        *slot = &*slot + &a;
                    }
                }
            }
        }
    }
    // 2a. (the KIND) every written tuple of an operator of `opts.propagators` is one the expected side creates; any
    // other is refused by name, after both sides are built and before any value
    let foreign: Vec<String> = tuples
        .values()
        .filter(|t| !t.rules.is_empty() && opts.propagators.contains(&t.operator))
        .filter(|t| !created.contains(&(t.operator.clone(), t.fields.clone())))
        .map(|t| {
            let key = (t.operator.clone(), t.fields.clone());
            let why = if skipped.contains(&key) {
                "a two-leg class without a source leg: the propagator gate's, which the expected side does not create"
            } else {
                "a class the operator's expected functionals lack"
            };
            let rules: Vec<&str> = t.rules.iter().map(|r| r.name.as_str()).collect();
            format!("operator {}, class {:?}, written rule(s) {}: {why}", t.operator, t.fields, rules.join(", "))
        })
        .collect();
    if !foreign.is_empty() {
        return Err(refuse(
            WRITTEN_PROPAGATOR_CLASS,
            format!(
                "{WRITTEN_PROPAGATOR_CLASS}: {} written tuple(s) of an operator of ValueOptions::propagators that the expected side does not create: {}",
                foreign.len(),
                foreign.join("; ")
            ),
        ));
    }
    // 2b. the dimensions per tuple: the rule of the bound on both operands (a diagnostic may give them
    // instead)
    let mut class_bounds: BTreeMap<(String, Vec<String>), BoundSet> = BTreeMap::new();
    if opts.dims.is_none() {
        for (op, keys) in expected {
            for (_, f) in keys {
                for (c, part) in f.by_class().map_err(|e| input(format!("{op}: the classes: {e}")))? {
                    let mut c = c.clone();
                    c.sort();
                    let b = BoundSet::of_functional_terms(&part)
                        .map_err(|e| input(format!("{op} {c:?}: the bound of the expected functional: {e}")))?;
                    class_bounds.entry((op.clone(), c)).or_default().extend(&b);
                }
            }
        }
    }
    let mut structure_bounds: HashMap<String, BoundSet> = HashMap::new();
    for t in tuples.values_mut() {
        if let Some(d) = &opts.dims {
            t.dims.clone_from(d);
            continue;
        }
        let mut sorted = t.fields.clone();
        sorted.sort();
        let mut b = class_bounds.get(&(t.operator.clone(), sorted)).cloned().unwrap_or_default();
        for c in t.rules.iter().flat_map(|r| &r.written) {
            if !structure_bounds.contains_key(&c.lorentz) {
                structure_bounds.insert(c.lorentz.clone(), printed_bound(&c.lorentz)?);
            }
            b.extend(&structure_bounds[&c.lorentz]);
        }
        t.dims = derived_dimensions(&b).map_err(|(x, needed)| {
            refuse(
                DIMENSION,
                format!(
                    "{DIMENSION}: {} {:?}: a term of bound h = {}, t = {}{} (of the maximal bounds {{{}}} of the written structures and the expected functionals) needs D up to {needed}; the supported maximum is {MAX_DIMENSION} (rule 1)",
                    t.operator,
                    t.fields,
                    x.h,
                    x.t,
                    if x.hatted { ", hatted" } else { "" },
                    b.describe()
                ),
            )
        })?;
    }
    // 3. the values, in every field
    let df = decision_fields();
    let mut report = ValueReport {
        tuples: tuples.len(),
        fields: crate::exact::decision_fields_text(),
        ..Default::default()
    };
    for t in tuples.values() {
        *report.dimensions.entry(t.dims.clone()).or_insert(0) += 1;
    }
    let all_dims: BTreeSet<usize> = tuples.values().flat_map(|t| t.dims.iter().copied()).collect();
    // per group, representation ([`BASES`]) and gauge component tuple: equal in each field
    let mut equal: BTreeMap<GroupKey, Vec<BTreeMap<usize, Vec<bool>>>> = BTreeMap::new();
    // per physical vertex: its gauge slots (canonical leg, group, adjoint, dimension), for the names of the tuples
    let mut gauge_axes: BTreeMap<(String, Vec<String>), GaugeAxes> = BTreeMap::new();
    // per coverage group and field: every expected value zero
    let mut expected_zero: BTreeMap<Group, Vec<bool>> = BTreeMap::new();
    let mut digest = Sha256::new();
    let mut nonzero_groups: BTreeSet<GroupKey> = BTreeSet::new();
    // per group: printed by a rule, expected by a functional
    let mut sides: BTreeMap<GroupKey, (bool, bool)> = BTreeMap::new();
    let n = opts.samples.max(1);
    // the expected vertices split per term into gauge part x the rest ([`gauge_split`])
    let mut splits: BTreeMap<(usize, (String, u32, i64)), Split> = BTreeMap::new();
    for (ti, t) in tuples.values().enumerate() {
        for (k, a) in &t.expected {
            let sp = gauge_split(a).map_err(|e| input(format!("{} {:?} {}: the expected vertex: {e}", t.operator, t.fields, k.0)))?;
            splits.insert((ti, k.clone()), sp);
        }
    }
    for (fi, dfield) in df.iter().enumerate() {
        let field = &dfield.field;
        let p = field.p();
        // the gauge parts' values at every component tuple, per (tuple, key, part): in this field they depend on the
        // group tables only (`GroupEvaluator::for_model(model, field, i_sign)`: no dimension, no seed), so they are
        // evaluated once per field (the guard below re-checks them at every dimension and seed)
        let mut gauge_values: GaugeValues = HashMap::new();
        let tables = values::concrete_tables(block, set, field)
            .map_err(|e| input(format!("values.{set} in {}: [{}] {}", dfield.name, e.name(), e.context)))?;
        // the gauge tensors per (tuple, rule, contribution), in this field
        let mut dense: BTreeMap<(usize, usize, usize), values::Dense> = BTreeMap::new();
        for (ti, t) in tuples.values().enumerate() {
            for (ri, rule) in t.rules.iter().enumerate() {
                for (ci, c) in rule.written.iter().enumerate() {
                    if let Some(net) = &c.gauge {
                        let d = values::evaluate(&tables, decl, net, &rule.open).ok_or_else(|| {
                            input(format!("{} {:?}, rule {}: a gauge network not evaluated in {}", t.operator, t.fields, rule.name, dfield.name))
                        })?;
                        dense.insert((ti, ri, ci), d);
                    }
                }
            }
        }
        for &dim in &all_dims {
            // every seed in both representations ([`BASES`]): the same sample stream (no draw depends on the
            // basis), the Dirac matrices conjugated by `S` in the second
            for (seed, bi) in opts.seeds.iter().flat_map(|&s| (0..BASES.len()).map(move |b| (s, b))) {
                let (basis, basis_name) = BASES[bi];
                let in_basis = if bi == 0 { String::new() } else { format!(", {basis_name}") };
                let pi_value = nonzero(&[0x7069, seed, dim as u64, p], p);
                let fp = Fingerprinter::new(spec, field.clone(), dim)
                    .and_then(|f| f.with_seed(seed))
                    .and_then(|f| f.with_basis(basis))
                    .map_err(|e| input(format!("the fingerprinter (D = {dim}, seed {seed}{in_basis}): {e}")))?
                    .with_constant(Symbol::PI, pi_value);
                let rep = fp.representation().clone();
                let i_unit = rep.i();
                for (ti, t) in tuples.values().enumerate() {
                    if !t.dims.contains(&dim) {
                        continue;
                    }
                    let ctx = |e: &dyn std::fmt::Display| input(format!("{} {:?} (D = {dim}, seed {seed}{in_basis}): {e}", t.operator, t.fields));
                    let smp = fp.samples(&t.fields, n, ti as u64).map_err(|e| ctx(&e))?;
                    // the gauge slots of the canonical legs: (leg from 1, group, adjoint, dimension); the component
                    // tuples are their mixed-radix digits (the last slot fastest, as `values::Dense`)
                    let mut axes: Vec<(usize, String, bool, usize)> = Vec::new();
                    for (k, leg) in smp.legs().iter().enumerate() {
                        let shape = smp.polarisations()[k].shape();
                        for (s, label) in leg.labels.iter().enumerate() {
                            let kind = label_kind(label.as_view());
                            if matches!(kind, Some(LabelKind::Adjoint | LabelKind::Fundamental)) {
                                let g = label_factor(label.as_view())
                                    .ok_or_else(|| ctx(&format!("leg {} slot {s}: no gauge factor", k + 1)))?;
                                axes.push((k + 1, g, kind == Some(LabelKind::Adjoint), shape[1 + s]));
                            }
                        }
                    }
                    let n_comp: usize = axes.iter().map(|a| a.3).product();
                    let comp = |c: usize, g: usize| -> usize {
                        let stride: usize = axes[g + 1..].iter().map(|a| a.3).product();
                        (c / stride) % axes[g].3
                    };
                    gauge_axes.entry((t.operator.clone(), t.fields.clone())).or_insert_with(|| axes.clone());
                    // samples: the values at (random sample j, component tuple c) sit at J = j * n_comp + c; per leg
                    // and slot a random vector per j (Lorentz, spinor), the unit vector of c's component (gauge), the
                    // first component (generation, then dropped). The expected side is evaluated as sum_g G_g[c]
                    // R_g[j] ([`gauge_split`]): the gauge parts on the unit vectors of every component tuple, the
                    // rests on the random vectors of every j, each exactly the value of the unsplit vertex on the
                    // product polarisation (unit gauge vector x random rest) of (j, c).
                    let big = n * n_comp;
                    let mut lor: Vec<BTreeMap<usize, Vec<u64>>> = vec![BTreeMap::new(); n];
                    let mut spin: Vec<BTreeMap<usize, Vec<u64>>> = vec![BTreeMap::new(); n];
                    // per leg: its shape, per slot (gauge axis, random vectors per j) (both None: generation), and
                    // the slots fixed at component 0 for the rest (generation, gauge), for the gauge parts
                    // (generation, Lorentz, spinor) and for the guard (generation)
                    let mut leg_slots: Vec<(Vec<usize>, Vec<LegSlot>)> = Vec::with_capacity(t.fields.len());
                    let (mut fix_r, mut fix_g, mut fix_p) = (Vec::new(), Vec::new(), Vec::new());
                    let mut axis = 0usize;
                    for (k, leg) in smp.legs().iter().enumerate() {
                        let shape = smp.polarisations()[k].shape().to_vec();
                        let mut slots: Vec<LegSlot> = Vec::with_capacity(leg.labels.len());
                        let (mut fr, mut fg, mut fp_) = (Vec::new(), Vec::new(), Vec::new());
                        for (s, label) in leg.labels.iter().enumerate() {
                            let dimension = shape[1 + s];
                            let kind = label_kind(label.as_view());
                            match kind {
                                Some(LabelKind::Flavour) => {
                                    fr.push((s, 0));
                                    fg.push((s, 0));
                                    fp_.push((s, 0));
                                    slots.push((None, None));
                                }
                                Some(LabelKind::Adjoint | LabelKind::Fundamental) => {
                                    fr.push((s, 0));
                                    slots.push((Some(axis), None));
                                    axis += 1;
                                }
                                Some(LabelKind::Lorentz | LabelKind::Spinor) => {
                                    fg.push((s, 0));
                                    let per: Vec<Vec<u64>> = (0..n)
                                        .map(|j| {
                                            (0..dimension)
                                                .map(|c| nonzero(&[seed, dim as u64, p, ti as u64, k as u64, s as u64, j as u64, c as u64], p))
                                                .collect()
                                        })
                                        .collect();
                                    if kind == Some(LabelKind::Lorentz) {
                                        // the fingerprinter contracts a Lorentz label with the metric weight
                                        // g_{mu mu}; the printed structure's evaluator contracts an open index
                                        // directly: it gets the lowered vector
                                        let metric = rep.metric();
                                        for (j, v) in per.iter().enumerate() {
                                            let low: Vec<u64> =
                                                v.iter().zip(metric).map(|(x, g)| field.mul(*x, *g)).collect();
                                            lor[j].insert(k + 1, low);
                                        }
                                    } else {
                                        for (j, v) in per.iter().enumerate() {
                                            spin[j].insert(k + 1, v.clone());
                                        }
                                    }
                                    slots.push((None, Some(per)));
                                }
                                None => return Err(ctx(&format!("leg {} slot {s}: a label of no kind", k + 1))),
                            }
                        }
                        leg_slots.push((shape, slots));
                        fix_r.push(fr);
                        fix_g.push(fg);
                        fix_p.push(fp_);
                    }
                    // the guard's random gauge vectors per (j, axis) ([`guard_vectors`])
                    let axis_dims: Vec<usize> = axes.iter().map(|a| a.3).collect();
                    let guard_vec: Vec<Vec<Vec<u64>>> = (0..n).map(|j| guard_vectors(seed, dim, p, ti, &axis_dims, j)).collect();
                    // the polarisations of `count` samples: per slot `gauge(sample, axis, component)`,
                    // `rest(sample, per vectors, component)`, the generation at its first component
                    let pols_of = |count: usize,
                                   gauge: &dyn Fn(usize, usize, usize) -> u64,
                                   rest: &RestPolarisation|
                     -> Vec<FieldArray> {
                        leg_slots
                            .iter()
                            .map(|(shape, slots)| {
                                let mut sh = shape.clone();
                                sh[0] = count;
                                FieldArray::from_fn(&sh, |ix| {
                                    let mut x = 1u64;
                                    for (s, slot) in slots.iter().enumerate() {
                                        let v = match slot {
                                            (Some(g), _) => gauge(ix[0], *g, ix[1 + s]),
                                            (None, Some(per)) => rest(ix[0], per, ix[1 + s]),
                                            (None, None) => u64::from(ix[1 + s] == 0),
                                        };
                                        x = field.mul(x, v);
                                    }
                                    x
                                })
                            })
                            .collect()
                    };
                    let mut momenta: Vec<Vec<Vec<u64>>> = Vec::with_capacity(n);
                    for j in 0..n {
                        let mut legs_m = Vec::with_capacity(t.fields.len());
                        for leg in smp.legs() {
                            let a = smp
                                .momenta()
                                .get(&leg.momentum)
                                .ok_or_else(|| ctx(&format!("no momentum {}", leg.momentum)))?;
                            legs_m.push((0..dim).map(|c| a.get(&[j, c])).collect::<Vec<u64>>());
                        }
                        momenta.push(legs_m);
                    }
                    let params: BTreeMap<_, _> = smp.parameters().clone();
                    // the rests: the random vectors of j, the gauge slots at their first component (then dropped)
                    let red_r = fp
                        .explicit_samples(
                            &t.fields,
                            &momenta,
                            pols_of(n, &|_, _, c| u64::from(c == 0), &|j, per, c| per[j][c]),
                            Some(params.clone()),
                        )
                        .and_then(|x| x.reduced(&fix_r))
                        .map_err(|e| ctx(&e))?;
                    // the guard: random gauge vectors, the random rests of j (the unsplit vertex on these products)
                    let red_p = fp
                        .explicit_samples(
                            &t.fields,
                            &momenta,
                            pols_of(n, &|j, g, c| guard_vec[j][g][c], &|j, per, c| per[j][c]),
                            Some(params.clone()),
                        )
                        .and_then(|x| x.reduced(&fix_p))
                        .map_err(|e| ctx(&e))?;
                    // the gauge parts: the unit vectors of every component tuple, the rest slots at their first
                    // component (then dropped); built when a gauge part of this tuple is not yet evaluated in this field
                    let red_g = if t.expected.keys().any(|k| {
                        splits.get(&(ti, k.clone())).is_some_and(|sp| (0..sp.len()).any(|gi| !gauge_values.contains_key(&(ti, k.clone(), gi))))
                    }) {
                        let zero: Vec<Vec<Vec<u64>>> = vec![vec![vec![0u64; dim]; t.fields.len()]; n_comp];
                        let gparams: BTreeMap<_, _> = params
                            .iter()
                            .map(|(key, a)| {
                                let mut shape = a.shape().to_vec();
                                shape[0] = n_comp;
                                (
                                    *key,
                                    FieldArray::from_fn(&shape, |ix| {
                                        let mut i2 = ix.to_vec();
                                        i2[0] = 0;
                                        a.get(&i2)
                                    }),
                                )
                            })
                            .collect();
                        Some(
                            fp.explicit_samples(
                                &t.fields,
                                &zero,
                                pols_of(n_comp, &|c, g, x| u64::from(x == comp(c, g)), &|_, _, x| u64::from(x == 0)),
                                Some(gparams),
                            )
                            .and_then(|x| x.reduced(&fix_g))
                            .map_err(|e| ctx(&e))?,
                        )
                    } else {
                        None
                    };
                    // the written values per group at every (j, c): every rule on its transported data, its dense
                    // gauge tensor read at the transported component tuple, times its Grassmann sign
                    let mut file: BTreeMap<(String, u32, i64), Vec<u64>> = BTreeMap::new();
                    for (ri, rule) in t.rules.iter().enumerate() {
                        // the axis of each open label (index-model slot of printed leg k -> the gauge slot of the
                        // same group on its canonical leg)
                        let mut label_axis: Vec<usize> = Vec::with_capacity(rule.open.len());
                        for (ol, space) in &rule.open {
                            let (g, label) = space_group
                                .get(space)
                                .ok_or_else(|| ctx(&format!("space {space}: no gauge group declares it")))?;
                            let c = rule.to_canon[ol.leg as usize - 1] + 1;
                            let a = axes
                                .iter()
                                .position(|x| x.0 == c && x.1 == *g && x.2 == (label == "A"))
                                .ok_or_else(|| ctx(&format!("rule {}, leg {} space {space}: no slot of the port's field", rule.name, ol.leg)))?;
                            label_axis.push(a);
                        }
                        let mut covered = label_axis.clone();
                        covered.sort_unstable();
                        covered.dedup();
                        if covered.len() != label_axis.len() || covered.len() != axes.len() {
                            return Err(ctx(&format!(
                                "rule {}: its open gauge labels {:?} are not the gauge slots of the vertex, each once",
                                rule.name, rule.open
                            )));
                        }
                        let samples_x: Vec<explicit::Sample> = (0..n)
                            .map(|j| {
                                let mut lo = BTreeMap::new();
                                let mut sp = BTreeMap::new();
                                let mut mo = BTreeMap::new();
                                for (k, c) in rule.to_canon.iter().enumerate() {
                                    if let Some(v) = lor[j].get(&(c + 1)) {
                                        lo.insert(k + 1, v.clone());
                                    }
                                    if let Some(v) = spin[j].get(&(c + 1)) {
                                        sp.insert(k + 1, v.clone());
                                    }
                                    mo.insert(k + 1, momenta[j][*c].clone());
                                }
                                explicit::Sample::from_data(rep.clone(), lo, sp, mo, seed)
                            })
                            .collect();
                        let sign = if rule.negative { field.neg(1) } else { 1 };
                        let mut structure_cache: HashMap<(usize, String), u64> = HashMap::new();
                        // per component tuple, the offset of the transported component in the rule's dense tensor
                        let mut offsets: Option<Vec<usize>> = None;
                        for (ci, c) in rule.written.iter().enumerate() {
                            let mut cv = 0u64;
                            // the coupling's coefficient at the fingerprinter's values
                            for (mono, q) in &c.coupling {
                                let mut x = rep.complex(&q.re, &q.im).map_err(|e| ctx(&e))?;
                                for (s, e) in mono {
                                    let v = if s == "pi" {
                                        pi_value
                                    } else {
                                        fp.scalar_value(s).map_err(|e| ctx(&e))?
                                    };
                                    let v = if *e < 0 { field.inv(v).map_err(|e| ctx(&e))? } else { v };
                                    x = field.mul(x, field.pow(v, e.unsigned_abs()));
                                }
                                cv = field.add(cv, x);
                            }
                            cv = field.mul(cv, sign);
                            let dd = dense.get(&(ti, ri, ci));
                            if let Some(dd) = dd
                                && offsets.is_none()
                            {
                                if dd.shape.len() != label_axis.len()
                                    || dd.shape.iter().zip(&label_axis).any(|(d, a)| *d != axes[*a].3)
                                {
                                    return Err(ctx(&format!(
                                        "rule {}: a dense gauge tensor of shape {:?} for the slots {:?}",
                                        rule.name, dd.shape, axes
                                    )));
                                }
                                let mut stride = vec![1usize; dd.shape.len()];
                                for a in (0..dd.shape.len().saturating_sub(1)).rev() {
                                    stride[a] = stride[a + 1] * dd.shape[a + 1];
                                }
                                offsets = Some(
                                    (0..n_comp)
                                        .map(|cc| label_axis.iter().zip(&stride).map(|(a, s)| comp(cc, *a) * s).sum())
                                        .collect(),
                                );
                            }
                            let mut vals = vec![0u64; big];
                            for j in 0..n {
                                let l = match structure_cache.get(&(j, c.lorentz.clone())) {
                                    Some(v) => *v,
                                    None => {
                                        let v = samples_x[j].structure(&c.lorentz).map_err(|e| ctx(&e))?;
                                        structure_cache.insert((j, c.lorentz.clone()), v);
                                        v
                                    }
                                };
                                let cl = field.mul(cv, l);
                                for cc in 0..n_comp {
                                    let g = match (dd, &offsets) {
                                        (Some(dd), Some(off)) => dd.data[off[cc]],
                                        _ => 1u64,
                                    };
                                    vals[j * n_comp + cc] = field.mul(cl, g);
                                }
                            }
                            let slot = file.entry((c.factor.clone(), c.r, c.e)).or_insert_with(|| vec![0u64; big]);
                            for (a, b) in slot.iter_mut().zip(&vals) {
                                *a = field.add(*a, *b);
                            }
                        }
                    }
                    // the expected values per group, times i; equality per (group, component tuple)
                    let mut keys: BTreeSet<(String, u32, i64)> = file.keys().cloned().collect();
                    keys.extend(t.expected.keys().cloned());
                    for k in keys {
                        let exp: Vec<u64> = match (t.expected.get(&k), splits.get(&(ti, k.clone()))) {
                            (Some(a), Some(sp)) => {
                                // sum_g G_g[c] R_g[j]
                                let mut v = vec![0u64; big];
                                for (gi, (g, r)) in sp.iter().enumerate() {
                                    let gk = (ti, k.clone(), gi);
                                    if !gauge_values.contains_key(&gk) {
                                        let samples = red_g.as_ref().ok_or_else(|| ctx(&"no samples of the gauge parts"))?;
                                        let gv = fp.evaluate(g, samples).map_err(|e| ctx(&e))?;
                                        gauge_values.insert(gk.clone(), gv);
                                    }
                                    let gv = &gauge_values[&gk];
                                    let rv = fp.evaluate(r, &red_r).map_err(|e| ctx(&e))?;
                                    for (j, rj) in rv.iter().enumerate() {
                                        for (cc, gc) in gv.iter().enumerate() {
                                            let x = &mut v[j * n_comp + cc];
                                            *x = field.add(*x, field.mul(*gc, *rj));
                                        }
                                    }
                                }
                                // the guard: projected on random gauge vectors, the split values are the unsplit
                                // vertex's values on those product polarisations, at every j
                                let direct = fp.evaluate(a, &red_p).map_err(|e| ctx(&e))?;
                                for (j, d) in direct.iter().enumerate() {
                                    let mut sum = 0u64;
                                    for cc in 0..n_comp {
                                        let mut w = v[j * n_comp + cc];
                                        for (ai, u) in guard_vec[j].iter().enumerate() {
                                            w = field.mul(w, u[comp(cc, ai)]);
                                        }
                                        sum = field.add(sum, w);
                                    }
                                    if sum != *d {
                                        return Err(ctx(&format!(
                                            "{}: the expected vertex split into gauge parts x rests ({} parts) differs from the unsplit vertex at sample {j} in {}",
                                            k.0,
                                            sp.len(),
                                            dfield.name
                                        )));
                                    }
                                }
                                v.into_iter().map(|x| field.mul(x, i_unit)).collect()
                            }
                            _ => vec![0u64; big],
                        };
                        let got = file.get(&k).cloned().unwrap_or_else(|| vec![0u64; big]);
                        let gk: GroupKey = (t.operator.clone(), t.fields.clone(), k.0.clone(), k.1, k.2);
                        // the second representation's numbers are hashed too, after their tag
                        let tag = if bi == 0 { String::new() } else { format!("basis {bi} ") };
                        digest.update(format!("{tag}{gk:?} {fi} {dim} {seed} {exp:?} {got:?}\n").as_bytes());
                        let cg = Group {
                            operator: t.operator.clone(),
                            fields: t.fields.clone(),
                            factor: k.0.clone(),
                        };
                        let z = expected_zero.entry(cg).or_insert_with(|| vec![true; df.len()]);
                        z[fi] &= exp.iter().all(|x| *x == 0);
                        sides.insert(gk.clone(), (file.contains_key(&k), t.expected.contains_key(&k)));
                        if exp.iter().chain(&got).any(|x| *x != 0) {
                            nonzero_groups.insert(gk.clone());
                        }
                        report.values += big;
                        report.bases.insert(basis_name);
                        let per = &mut equal.entry(gk).or_insert_with(|| vec![BTreeMap::new(); BASES.len()])[bi];
                        for cc in 0..n_comp {
                            let same = (0..n).all(|j| exp[j * n_comp + cc] == got[j * n_comp + cc]);
                            let e = per.entry(cc).or_insert_with(|| vec![true; df.len()]);
                            e[fi] &= same;
                        }
                    }
                }
            }
        }
    }
    for (gk, per_basis) in &equal {
        let (op, class, factor, r, e) = gk;
        let (w, x) = sides.get(gk).copied().unwrap_or_default();
        let side = match (w, x) {
            (true, true) => "",
            (true, false) => " (written, not expected)",
            (false, true) => " (expected, not written)",
            (false, false) => " (neither side)",
        };
        let axes = gauge_axes.get(&(op.clone(), class.clone())).cloned().unwrap_or_default();
        let name = |cc: usize| -> String {
            let mut parts = Vec::with_capacity(axes.len());
            let mut rest = cc;
            for a in axes.iter().rev() {
                parts.push(format!("leg {} {}{} {}", a.0, a.1, if a.2 { " adjoint" } else { "" }, rest % a.3));
                rest /= a.3;
            }
            parts.reverse();
            format!("({})", parts.join(", "))
        };
        // the components counted once (the same tuples in both representations); each representation decided
        report.components += per_basis[0].len();
        for (per, (_, basis_name)) in per_basis.iter().zip(BASES) {
            let mut differ = Vec::new();
            let mut disagree = Vec::new();
            for (cc, eq) in per {
                match decide_in_fields(|i, _| Ok::<bool, String>(eq[i]), |x| x.to_string()) {
                    Ok(true) => {}
                    Ok(false) => differ.push(*cc),
                    Err(x) => disagree.push((*cc, x)),
                }
            }
            if !differ.is_empty() {
                let first: Vec<String> = differ.iter().take(4).map(|cc| name(*cc)).collect();
                report.failures.push(format!(
                    "{VALUE}: {op} {class:?} {factor} eta^{r} eps^{e}: the printed rules differ by value from the expected vertex at {} of {} gauge component tuples (first: {}){side}, in {basis_name}",
                    differ.len(),
                    per.len(),
                    first.join("; ")
                ));
            }
            if let Some((cc, x)) = disagree.first() {
                report.failures.push(format!(
                    "{VALUE}: {op} {class:?} {factor} eta^{r} eps^{e}: at {} of {} gauge component tuples (first {}): [{x}]{side}, in {basis_name}",
                    disagree.len(),
                    per.len(),
                    name(*cc)
                ));
            }
        }
    }
    for (g, z) in &expected_zero {
        match decide_in_fields(|i, _| Ok::<bool, String>(z[i]), |x| x.to_string()) {
            Ok(true) => {}
            Ok(false) => {
                report.expected_nonzero.insert(g.clone());
            }
            Err(x) => report.failures.push(format!(
                "{VALUE}: {} {:?} {}: whether the expected vertex is zero: [{x}]",
                g.operator, g.fields, g.factor
            )),
        }
    }
    report.digest = format!("{:x}", digest.finalize());
    report.groups = equal.len();
    report.nonzero = nonzero_groups.len();
    report.zero = equal
        .keys()
        .filter(|gk| !nonzero_groups.contains(*gk))
        .map(|(op, class, factor, r, e)| {
            let (w, x) = sides.get(&(op.clone(), class.clone(), factor.clone(), *r, *e)).copied().unwrap_or_default();
            format!("{op} {class:?} {factor} eta^{r} eps^{e} written {w} expected {x}")
        })
        .collect();
    Ok(report)
}

/// A DIAGNOSTIC's view of the written gauge side: the dense gauge tensor of colour row `row` of `rule` in the run
/// model `m`, over the rule's open gauge labels in [`OpenLabel`] order, in the decision field `field` (an index into
/// [`decision_fields`]); with a flavour group, the sum over the row's flavour words. Returns (shape, row-major data,
/// the field's prime). The tensor the comparison reads at each gauge component tuple.
///
/// # Errors
///
/// [`INPUT`]: no index-model block, declarations or value set; a rule, row, particle or field that does not exist; a
/// network the tables do not evaluate; the walker's refusals.
pub fn row_tensor(m: &NetModel, rule: &str, row: usize, field: usize) -> Result<(Vec<usize>, Vec<u64>, u64), RulesRefusal> {
    let block = m.vm.block.as_ref().ok_or_else(|| input("the model has no index-model block"))?;
    let decl = m.vm.decl.as_ref().ok_or_else(|| input("the model has no declarations"))?;
    let sets: Vec<&String> = block.values.as_ref().map(|v| v.keys().collect()).unwrap_or_default();
    let [set] = sets.as_slice() else {
        return Err(input(format!("the index-model block has {} value sets (one expected)", sets.len())));
    };
    let df = decision_fields();
    let dfield = df.get(field).ok_or_else(|| input(format!("no decision field {field}")))?;
    let tables = values::concrete_tables(block, set, &dfield.field)
        .map_err(|e| input(format!("values.{set} in {}: [{}] {}", dfield.name, e.name(), e.context)))?;
    let gen_spaces = flavour_spaces(m);
    let r = m.value["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|r| r["name"] == rule)
        .ok_or_else(|| input(format!("no rule {rule}")))?;
    let mut open = Vec::new();
    for (k, p) in r["particles"].as_array().into_iter().flatten().enumerate() {
        let p = p.as_str().unwrap_or_default();
        let slots = m.particle_slots(p).ok_or_else(|| input(format!("particle {p}: no index-model slots")))?;
        for (j, s) in slots.iter().enumerate() {
            if gen_spaces.contains_key(s) {
                continue;
            }
            open.push((
                OpenLabel {
                    leg: u32::try_from(k + 1).map_err(|e| input(e.to_string()))?,
                    slot: u32::try_from(j).map_err(|e| input(e.to_string()))?,
                },
                s.clone(),
            ));
        }
    }
    let flavoured = alphabet(m).map_err(|e| input(format!("the alphabet: {e}")))?.is_some();
    let net = if flavoured {
        let mut net = ExplicitNetwork::default();
        for t in walk_row(m, rule, row)? {
            net.terms.push(t.gauge);
        }
        net
    } else {
        m.vm.row_explicit(rule, row)
            .map_err(|e| input(format!("rules.{rule}, row {row}: [{}] {}", e.name(), e.context)))?
    };
    let d = values::evaluate(&tables, decl, &net, &open)
        .ok_or_else(|| input(format!("rule {rule}, row {row}: a gauge network not evaluated in {}", dfield.name)))?;
    Ok((d.shape, d.data, dfield.field.p()))
}
