//! `gammaloop-contract-networks check`: THE NUMERIC CHECK OF THE CONTRACTION. A chunk's contracted lines against its raw
//! records and the written networks, at every component of the class's open labels.
//!
//! For every contracted graph, every key `(r, k)` and every kinematic monomial `M` (a term of a key without its number):
//!
//! `sum_d a_(d, M) C_d  -  sum_(j, F) w_((j, F), M) B_j (x) F  =  0`
//!
//! with `a_(d, M)` the number of `M` in the raw key's coefficient of the labels of decoration `d`, `C_d` the network of
//! `d` as written in `networks.jsonl`, `w` the number of `M` in the contracted value of the invariant `(j, F)`. Both
//! tensors are evaluated by [`Components`] with numbers for the generation dimension and the Yukawa tables, in both
//! embeddings of each of [`check_fields`] (two primes no producer reaches). The coordinates of step (1), the
//! contraction's splitting of a key by labels and its sums are not used, so an error in any of them is a mismatch.
//!
//! A line whose record held retained groups of its own was contracted without them. Its raw side is the raw key less
//! those groups, number by number ([`erased_groups`]): the groups the line states as erased, each with both deciders'
//! zero, have to be the raw record's own groups, all of them and no other.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::campaign::{CAMPAIGN_FIELD, VALUES_OF_FIELD};
use feynkit_renorm::direct_admission::{
    ERASED_GROUPS_FIELD, RECORD_LOCATION, RETAINED_GROUPS_FIELD, RetainedContent, admit_direct_class_record, erased_contents,
};
use feynkit_renorm::flavour_words::FlavourFactor;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::index_model::Qi;
use feynkit_renorm::mu_ladder::binding::ERASED_GROUP_DECIDERS;
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::components::Components;
use feynkit_renorm::networks::contract::Arr;
use feynkit_renorm::networks::flavour::{FlavourCtx, value_form};
use feynkit_renorm::networks::formats::{ClassBasisLine, ContractedLine, CoordinatesLine, Monomial, NetworksLine, ValueForm};
use feynkit_renorm::networks::project::ClassProjector;
use feynkit_renorm::networks::verify::{agree, check_fields, check_join, explicit_of, model_with_values, values_sha256};
use feynkit_renorm::record_admission::admit_record;
use feynkit_renorm::records_read::scheme_of_files;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;

use super::gated::{GateFiles, GatedClass, pinned};
use super::{SUM_PART, UNCLEAN_LINE, class_line, json_lines, json_lines_of, own_groups, read_contracted_line, write_whole};
use crate::commands::compare_records::{load_files, parse_value, records_files};
use crate::commands::renormalize::key_coordinate;
use gammalooprs::uv::exact_zero::MassState;

/// A planted difference (tests of the check): the first number both sides hold is changed on one side.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum Plant {
    /// The sign of a contracted value's number.
    ContractedSign,
    /// A raw key loses the number of one decoration whose network is not zero (one that is changes no sum).
    RawTerm,
}

/// The inputs of [`check`].
#[derive(Clone, Debug)]
pub struct CheckInputs {
    /// The model file.
    pub model: PathBuf,
    /// The class.
    pub class: String,
    /// The raw records.
    pub records: PathBuf,
    /// The DOT-only output directory of step (1).
    pub networks: PathBuf,
    /// The contracted lines.
    pub contracted: PathBuf,
    /// The numeric value set of a model with a flavour group and its sha256 ([`model_with_values`]); `None`: the
    /// class's own concrete model.
    pub values: Option<(PathBuf, String)>,
    /// A planted difference.
    pub plant: Option<Plant>,
}

/// What [`check`] compared and found.
#[derive(Clone, Debug, Default)]
pub struct CheckOutcome {
    /// The concrete model of the check.
    pub numeric: String,
    /// The digest of its tables.
    pub tables_sha256: String,
    /// The primes.
    pub primes: Vec<u64>,
    /// Contracted graphs compared.
    pub graphs: usize,
    /// Raw records of the load without a contracted line (named, not compared).
    pub not_contracted: Vec<String>,
    /// Groups of the records themselves that were taken from the raw side, erased by both deciders.
    pub erased_groups: usize,
    /// Keys compared, a key present on one side only included.
    pub keys: usize,
    /// Identities compared: kinematic monomials over all keys.
    pub identities: usize,
    /// Components x embeddings x fields evaluated.
    pub evaluations: u64,
    /// Identities that do not hold.
    pub mismatches: usize,
    /// The first of them, described.
    pub first_mismatch: Option<String>,
    /// What the flavour factors on both sides ask of the value tables.
    pub reach: Reach,
}

/// What flavour factors ask of the tables they are compared under: per rank the highest power of the generation
/// dimension `N_g`, and a graph that has it.
///
/// The rank of a factor is half the number of its letters and one more for each of its open chains. At `N_g` from the
/// rank on, the traces and chains of random tables obey no identity (the first one antisymmetrises `N_g + 1` indices),
/// so each such product has to have the coefficient zero by itself. That coefficient is a polynomial in `N_g`, and it is
/// zero if it vanishes at more values than its degree. A factor of rank `r` with the power `k` therefore needs more than
/// `k` tables with `N_g >= r`. (An `N_g` in a kinematic monomial is a symbol on both sides and is not sampled.)
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Reach(BTreeMap<u64, (u64, String)>);

impl Reach {
    /// Whether no factor was seen: the model has no flavour group.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn add(&mut self, factor: &FlavourFactor, graph: &str) {
        let rank = (factor.degree() / 2 + factor.structure.chains.len()) as u64;
        let power = factor.powers.values().map(|k| u64::from(*k)).sum();
        let highest = self.0.entry(rank).or_insert_with(|| (power, graph.to_owned()));
        if highest.0 < power {
            *highest = (power, graph.to_owned());
        }
    }

    /// The first factor that tables with the generation dimensions `n_g` do not fix, described.
    fn beyond(&self, n_g: &[u64]) -> Option<String> {
        self.0.iter().find_map(|(rank, (power, graph))| {
            let tables = n_g.iter().filter(|n| *n >= rank).count() as u64;
            (tables <= *power)
                .then(|| format!("graph {graph}: N_g^{power} at the rank {rank} needs {} tables with N_g >= {rank}, not {tables}", power + 1))
        })
    }
}

impl std::fmt::Display for Reach {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let of = |(rank, (power, _)): (&u64, &(u64, String))| format!("N_g^{power} at the rank {rank}");
        f.write_str(&self.0.iter().map(of).collect::<Vec<_>>().join(", "))
    }
}

/// Numbers per kinematic monomial, each beside what it multiplies.
type Numbers<K> = BTreeMap<String, Vec<(K, Qi)>>;
/// An invariant: the basis element and the flavour factor's text.
type Invariant = (usize, Option<String>);

/// One key of one graph, both sides.
#[derive(Default)]
struct Key {
    raw: Numbers<usize>,
    contracted: Numbers<Invariant>,
}

fn number(view: CoefficientView<'_>) -> Option<Qi> {
    match view {
        CoefficientView::Natural(a, b, c, d) => Some(Qi { re: Rational::from((a, b)), im: Rational::from((c, d)) }),
        CoefficientView::Large(re, im) => Some(Qi { re: re.to_rat(), im: im.to_rat() }),
        _ => None,
    }
}

/// The exact number of every kinematic monomial of `value`.
fn numbers(value: &Atom) -> Result<BTreeMap<String, Qi>> {
    let expanded = value.expand();
    let mut out: BTreeMap<String, Qi> = BTreeMap::new();
    let mut take = |term: AtomView<'_>| -> Result<()> {
        let mut coefficient = Qi::int(1);
        let mut rest = Atom::num(1);
        let mut factor = |f: AtomView<'_>| -> Result<()> {
            if let AtomView::Num(n) = f {
                let n = number(n.get_coeff_view()).ok_or_else(|| eyre!("a number that is not exact: {}", f.to_canonical_string()))?;
                coefficient = coefficient.mul(&n);
            } else {
                rest = &rest * &f.to_owned();
            }
            Ok(())
        };
        match term {
            AtomView::Mul(product) => product.iter().try_for_each(&mut factor)?,
            single => factor(single)?,
        }
        let sum = out.entry(rest.to_canonical_string()).or_insert_with(|| Qi::int(0));
        *sum = sum.add(&coefficient);
        Ok(())
    };
    match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().try_for_each(&mut take)?,
        single => take(single)?,
    }
    out.retain(|_, n| !n.is_zero());
    Ok(out)
}

/// `value` with every label of `keep` set to 1 and every other label to 0 (`None`: every label to 1).
fn labels_set(value: &Atom, keep: Option<&Monomial>) -> Atom {
    let label = feynkit_renorm::label_probe::label_symbol();
    value.replace_map(|term, _, out| {
        let AtomView::Fun(f) = term else { return };
        if f.get_symbol() != label {
            return;
        }
        let arguments: Vec<i64> = f.iter().filter_map(|x| i64::try_from(x).ok()).collect();
        let kept = |labels: &Monomial| {
            matches!(arguments[..], [id, v] if u64::try_from(id).is_ok_and(|id| labels.contains(&(id, v))))
        };
        **out = Atom::num(i64::from(keep.is_none_or(kept)));
    })
}

/// The raw side of a graph: every key split over the graph's decorations by setting labels, and complete: a term whose
/// labels are no decoration's is refused.
fn raw_side(record: &Value, decorations: &[&NetworksLine], keys: &mut BTreeMap<(u32, u32), Key>) -> Result<()> {
    let id = &record["id"];
    for (i, a) in decorations.iter().enumerate() {
        if decorations.iter().enumerate().any(|(j, b)| i != j && a.labels.iter().all(|l| b.labels.contains(l))) {
            return Err(eyre!("graph {id}: the labels {:?} are part of another decoration's", a.labels));
        }
    }
    for key in record["keys"].as_array().ok_or_else(|| eyre!("graph {id}: a record without keys"))? {
        let (Some(at), Some(text)) = (key_coordinate(key), key["value"].as_str()) else {
            return Err(eyre!("graph {id}: a key without (r, k) or a value"));
        };
        add_raw(&parse_value(text)?, false, at, id, decorations, keys)?;
    }
    Ok(())
}

/// Adds `value` (`less`: takes it away) to the raw side of the key `at`, split over the decorations.
fn add_raw(
    value: &Atom,
    less: bool,
    at: (u32, u32),
    id: &Value,
    decorations: &[&NetworksLine],
    keys: &mut BTreeMap<(u32, u32), Key>,
) -> Result<()> {
    let mut rest = labels_set(value, None);
    let side = keys.entry(at).or_default();
    for (d, decoration) in decorations.iter().enumerate() {
        let part = labels_set(value, Some(&decoration.labels));
        rest = &rest - &part;
        for (monomial, n) in numbers(&part)? {
            side.raw.entry(monomial).or_default().push((d, if less { n.neg() } else { n }));
        }
    }
    if !rest.expand().is_zero() {
        return Err(eyre!("graph {id}: key {at:?} holds terms with the labels of no decoration"));
    }
    Ok(())
}

/// The raw record's own retained groups of its keys that the contracted `line` states as erased: the key and the terms
/// of each, for [`add_raw`] to take away. Refused unless the entries of the line are complete erasures of the raw
/// record's groups (graph, location, key, mass state and terms), its own and its elements', all of them, each once, and
/// every group that the exact reduction erases is zero in the raw record. A line without entries has a raw record without
/// a group.
fn erased_groups(line: &Value, record: &Value) -> Result<Vec<((u32, u32), Atom)>> {
    let id = &line["id"];
    let entries = line.get(ERASED_GROUPS_FIELD).and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
    let stated = erased_contents(entries).map_err(|e| eyre!("graph {id}: {e}"))?;
    let reduced: BTreeSet<&str> = entries
        .iter()
        .filter(|entry| !entry["deciders"][ERASED_GROUP_DECIDERS[0]].is_null())
        .filter_map(|entry| entry["group"].as_str())
        .collect();
    let elements = record["elements"].as_array().into_iter().flatten().enumerate();
    let places = std::iter::once((RECORD_LOCATION.to_owned(), record))
        .chain(elements.map(|(i, element)| (format!("element:{i}"), element)));
    let mut held = BTreeSet::new();
    let mut out = Vec::new();
    for (location, group) in places.flat_map(|(location, of)| {
        of[RETAINED_GROUPS_FIELD].as_array().into_iter().flatten().map(move |group| (location.clone(), group))
    }) {
        let (content, _) = RetainedContent::of_group(group, &location).map_err(|e| eyre!("graph {id}: {e}"))?;
        let name = content.name();
        if reduced.contains(name.as_str()) && group["reader_outcome"] != "zero" {
            return Err(eyre!(
                "graph {id}: the line states the exact reduction's zero of the group {name}, the raw record has the \
                 reader_outcome {}",
                group["reader_outcome"]
            ));
        }
        // the other mass state is of keys that no line carries
        if location == RECORD_LOCATION && content.mass_state == MassState::Identified.as_str() {
            let at = key_coordinate(group).ok_or_else(|| eyre!("graph {id}: a group without a key of u32"))?;
            out.push((at, parse_value(group["terms"].as_str().unwrap_or_default())?));
        }
        if !held.insert(content) {
            return Err(eyre!("graph {id}: the raw record holds the group {name} twice"));
        }
    }
    if stated != held {
        return Err(eyre!(
            "graph {id}: the line states {} erased groups, the raw record holds {}, and they are not the same",
            stated.len(),
            held.len()
        ));
    }
    Ok(out)
}

/// Changes the first number the plant can act on, at a monomial both sides of a key hold; false when there is none.
/// `zero`: per decoration, whether step (1) states its network zero (read for the plant only, never for the check).
fn plant_in(plant: Plant, zero: &[bool], keys: &mut BTreeMap<(u32, u32), Key>) -> bool {
    for key in keys.values_mut() {
        for (monomial, raw) in &mut key.raw {
            let Some(contracted) = key.contracted.get_mut(monomial) else { continue };
            match plant {
                Plant::ContractedSign => {
                    let (_, n) = &mut contracted[0];
                    *n = n.neg();
                    return true;
                }
                Plant::RawTerm => {
                    if let Some(i) = raw.iter().position(|(d, _)| !zero[*d]) {
                        raw.remove(i);
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// The identities of one graph in one field: those that do not hold, by place, described.
fn compare(
    at: &mut Components<'_>,
    graph: &str,
    decorations: &[&NetworksLine],
    keys: &BTreeMap<(u32, u32), Key>,
    evaluations: &mut u64,
) -> Result<BTreeMap<String, String>> {
    let field = at.field().clone();
    let refused = |e| eyre!("REFUSED {e}");
    let mut out = BTreeMap::new();
    for e in 0..at.embeddings() {
        let networks: Vec<Arr> =
            decorations.iter().map(|d| at.network(e, &d.network.terms, graph)).collect::<Result<_, _>>().map_err(refused)?;
        let mut invariants: BTreeMap<&Invariant, Arr> = BTreeMap::new();
        for invariant in keys.values().flat_map(|k| k.contracted.values().flatten().map(|(i, _)| i)) {
            if !invariants.contains_key(invariant) {
                let value = at.invariant(e, invariant.0, invariant.1.as_deref(), graph).map_err(refused)?;
                invariants.insert(invariant, value);
            }
        }
        for (coordinate, key) in keys {
            for monomial in key.raw.keys().chain(key.contracted.keys()).collect::<BTreeSet<_>>() {
                let mut sum = Arr::zeros(at.shape());
                for (d, n) in key.raw.get(monomial).into_iter().flatten() {
                    at.add(&mut sum, at.number(e, n, graph).map_err(refused)?, &networks[*d]);
                }
                for (i, n) in key.contracted.get(monomial).into_iter().flatten() {
                    at.add(&mut sum, field.neg(at.number(e, n, graph).map_err(refused)?), &invariants[i]);
                }
                *evaluations += sum.data.len() as u64;
                if let Some(c) = sum.data.iter().position(|x| *x != 0) {
                    let place = format!("graph {graph} key {coordinate:?} monomial {monomial}");
                    out.entry(place.clone())
                        .or_insert_with(|| format!("{place}: component {c} of {:?} (prime {}, embedding {e})", at.shape(), field.p()));
                }
            }
        }
    }
    Ok(out)
}

/// What the comparisons of a class share: its networks and, per field, the components of its basis.
struct Comparer<'a> {
    class: &'a str,
    /// The class line of step (1), with its basis and its model.
    line: &'a ClassBasisLine,
    form: ValueForm<'a>,
    /// The model without the values, and the class's flavour words: they say what a factor asks of the values.
    model: &'a NetModel,
    words: Option<&'a FlavourCtx>,
    networks: BTreeMap<String, Vec<NetworksLine>>,
    /// The networks step (1) states zero (read for a plant only).
    zero: BTreeSet<(String, Monomial)>,
    fields: Vec<Components<'a>>,
}

/// A contracted line and the document it was read from.
type Line = (ContractedLine, Value);

/// Runs `work` with the class `class` of the model file `model` and its networks, under the value set `values`.
fn with_class<R>(
    (model, class, networks): (&Path, &str, &Path),
    values: Option<&(PathBuf, String)>,
    work: impl FnOnce(&mut Comparer<'_>, CheckOutcome) -> Result<R>,
) -> Result<R> {
    let refused = |e| eyre!("REFUSED {e}");
    let text = fs::read_to_string(model).wrap_err_with(|| format!("could not read '{}'", model.display()))?;
    let own = NetModel::from_text(&text).map_err(refused)?;
    let line = class_line(networks, class)?;
    let words = FlavourCtx::new(&own, &line.legs, class).map_err(refused)?;
    let form = value_form(&words);
    if line.index_model_sha256 != own.fingerprint {
        return Err(eyre!("class_bases.jsonl: index model {} is not the model's {}", line.index_model_sha256, own.fingerprint));
    }
    let (numbered, numeric) = match values {
        Some((path, sha256)) => {
            let bytes = fs::read(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
            let (model, name) = model_with_values(&text, &bytes, sha256).map_err(refused)?;
            (Some(model), name)
        }
        None if words.is_some() => return Err(eyre!("a model with a flavour group: the check needs a value set")),
        None => (None, line.concrete_model.clone().ok_or_else(|| eyre!("class {class}: no concrete model"))?),
    };
    let m = numbered.as_ref().unwrap_or(&own);
    let of_class = networks.join(class);
    let lines = json_lines(&of_class.join("networks.jsonl"))?
        .map(|v| NetworksLine::read(&v?).map_err(|e| eyre!("networks.jsonl: {e}")))
        .collect::<Result<Vec<_>>>()?;
    // the producer's primes: the check's fields are none of them
    let coordinates = json_lines(&of_class.join("coordinates.jsonl"))?
        .map(|v| CoordinatesLine::read(&v?, form).map_err(|e| eyre!("coordinates.jsonl: {e}")))
        .collect::<Result<Vec<_>>>()?;
    // whole, both: a coordinate left out could be the one that names a prime of the producer
    check_join(&line, &lines, &coordinates).map_err(refused)?;
    let mut nets: BTreeMap<String, Vec<NetworksLine>> = BTreeMap::new();
    for l in lines {
        nets.entry(l.graph.clone()).or_default().push(l);
    }
    let context = format!("class {class}");
    let fields = check_fields(&coordinates, &context).map_err(refused)?;
    let out = CheckOutcome {
        tables_sha256: values_sha256(m, &numeric, &context).map_err(refused)?,
        primes: fields.iter().map(|f| f.p()).collect(),
        numeric: numeric.clone(),
        ..Default::default()
    };
    let projector = ClassProjector::new(m, class, &line.legs, &numeric).map_err(refused)?;
    let mut comparer = Comparer {
        class,
        line: &line,
        form,
        model: &own,
        words: words.as_ref(),
        networks: nets,
        zero: coordinates.into_iter().filter(|c| c.zero).map(|c| (c.graph, c.labels)).collect(),
        fields: fields
            .iter()
            .map(|field| Components::new(m, &projector, &line, &numeric, field, None).map_err(refused))
            .collect::<Result<_>>()?,
    };
    work(&mut comparer, out)
}

impl Comparer<'_> {
    /// Reads a contracted line of `file` and its graph, admitted as [`super::class_sum`] admits it: of this model and
    /// basis, with clear flags and its own groups.
    fn read(&self, v: Value, file: &Path) -> Result<(String, Line)> {
        admit_record(Some(&self.model.fingerprint), &v).map_err(|e| eyre!("REFUSED [{}] {}: {e}", e.name(), file.display()))?;
        let (l, stamp) = read_contracted_line(&v, self.form).wrap_err_with(|| file.display().to_string())?;
        let id = v["id"].as_str().ok_or_else(|| eyre!("a contracted line without id"))?.to_owned();
        if stamp.is_some() && gammaloop_renorm_forest::groups::record_unclean(&v) {
            return Err(eyre!("REFUSED [{UNCLEAN_LINE}] graph {id} ({}): checks {}", file.display(), v["checks"]));
        }
        if self.line.basis.as_ref().is_none_or(|basis| (&l.basis_id, &l.basis_sha256) != (&basis.id, &basis.sha256)) {
            return Err(eyre!("graph {id}: contracted on another basis"));
        }
        stamp.map_or(Ok(()), |stamp| own_groups(&id, &v, &stamp))?;
        Ok((id, (l, v)))
    }

    /// Compares `lines` with their raw records and adds what was compared and found to `out`; `plant` is taken by the
    /// first number it can change.
    fn compare(
        &mut self,
        lines: &BTreeMap<String, Line>,
        records: &BTreeMap<String, Value>,
        plant: &mut Option<Plant>,
        out: &mut CheckOutcome,
    ) -> Result<()> {
        // both sides as exact numbers, before any field
        let mut graphs = Vec::new();
        for (id, (l, v)) in lines {
            let record = records.get(id).ok_or_else(|| eyre!("graph {id}: contracted without a raw record"))?;
            let decorations: Vec<&NetworksLine> =
                self.networks.get(id).ok_or_else(|| eyre!("graph {id}: no line in networks.jsonl"))?.iter().collect();
            // no component shows a wrong loop count, which turns the sign of the graph in a sum
            if let Some(d) = decorations.iter().find(|d| v["loops"] != d.loops || record["loops"] != d.loops) {
                return Err(eyre!(
                    "REFUSED [OtherLoopCount] graph {id}: the line has {} loops, its record {}, its network {}",
                    v["loops"],
                    record["loops"],
                    d.loops
                ));
            }
            if let Some(words) = self.words {
                for (d, term) in decorations.iter().flat_map(|d| d.network.terms.iter().map(move |term| (d, term))) {
                    let split = explicit_of(term, &d.graph).and_then(|term| words.split(self.model, &term, &d.graph));
                    out.reach.add(&split.map_err(|e| eyre!("REFUSED {e}"))?.flavour, id);
                }
                for factor in l.keys.iter().flat_map(|key| &key.by_invariant).filter_map(|x| x.flavour.as_deref()) {
                    out.reach.add(&words.admit_text(factor).map_err(|e| eyre!("graph {id}: {e}"))?, id);
                }
            }
            let mut keys: BTreeMap<(u32, u32), Key> = BTreeMap::new();
            raw_side(record, &decorations, &mut keys)?;
            for (at, terms) in erased_groups(v, record)? {
                add_raw(&terms, true, at, &record["id"], &decorations, &mut keys)?;
                out.erased_groups += 1;
            }
            for key in &l.keys {
                let side = keys.entry((key.r, key.k)).or_default();
                for x in &key.by_invariant {
                    if !x.dimension_factor.is_empty() {
                        return Err(eyre!("graph {id}: an unbound dimension factor"));
                    }
                    for (monomial, n) in numbers(&parse_value(&x.value)?)? {
                        side.contracted.entry(monomial).or_default().push(((x.j, x.flavour.clone()), n));
                    }
                }
            }
            out.keys += keys.len();
            if let Some(p) = *plant {
                let zero: Vec<bool> =
                    decorations.iter().map(|d| self.zero.contains(&(d.graph.clone(), d.labels.clone()))).collect();
                if plant_in(p, &zero, &mut keys) {
                    *plant = None;
                }
            }
            out.identities +=
                keys.values().map(|k| k.raw.keys().chain(k.contracted.keys()).collect::<BTreeSet<_>>().len()).sum::<usize>();
            graphs.push((id, decorations, keys));
        }
        out.graphs += lines.len();
        let mut found: Option<BTreeMap<String, String>> = None;
        for at in &mut self.fields {
            let mut here = BTreeMap::new();
            for (id, decorations, keys) in &graphs {
                here.extend(compare(at, id, decorations, keys, &mut out.evaluations)?);
            }
            match &found {
                None => found = Some(here),
                Some(first) => {
                    agree(first.keys(), here.keys(), &format!("class {}", self.class)).map_err(|e| eyre!("REFUSED {e}"))?;
                }
            }
        }
        let found = found.unwrap_or_default();
        out.mismatches += found.len();
        if out.first_mismatch.is_none() {
            out.first_mismatch = found.into_values().next();
        }
        Ok(())
    }
}

/// The check of a chunk (the module's doc).
///
/// # Errors
///
/// A file that cannot be read or is not in the model's form; a contracted graph without its raw record or networks; an
/// erased record whose line does not state the raw record's own groups ([`erased_groups`]); `check_primes_disagree`; a
/// plant that found nothing to change.
pub fn check(inputs: &CheckInputs) -> Result<CheckOutcome> {
    with_class((&inputs.model, &inputs.class, &inputs.networks), inputs.values.as_ref(), |comparer, mut out| {
        let mut contracted = BTreeMap::new();
        for v in json_lines(&inputs.contracted)? {
            let (id, line) = comparer.read(v?, &inputs.contracted)?;
            if contracted.insert(id.clone(), line).is_some() {
                return Err(eyre!("graph {id}: two contracted lines"));
            }
        }
        let files = records_files(&inputs.records)?;
        let records = load_files(&files, scheme_of_files(&files).map_err(|e| eyre!("REFUSED {e}"))?)?.records;
        out.not_contracted = records.keys().filter(|id| !contracted.contains_key(*id)).cloned().collect();
        let mut plant = inputs.plant;
        comparer.compare(&contracted, &records, &mut plant, &mut out)?;
        if let Some(plant) = plant {
            return Err(eyre!("the plant {plant:?} found no number to change: nothing is tested"));
        }
        if out.identities == 0 || out.evaluations == 0 {
            return Err(eyre!("class {}: nothing to compare ({} graphs, {} keys)", inputs.class, out.graphs, out.keys));
        }
        Ok(out)
    })
}

/// The schema of the document [`check_class`] writes.
pub const CLASS_CHECK_SCHEMA: &str = "gamma5.contraction-check/2";
/// The generation dimensions [`check_class`] wants of a model with a flavour group, each in one table.
pub const N_G: [u64; 4] = [1, 2, 3, 4];

/// The inputs of [`check_class`].
#[derive(Clone, Debug)]
pub struct ClassCheckInputs {
    /// The model file.
    pub model: PathBuf,
    /// The class.
    pub class: String,
    /// Its order.
    pub order: i64,
    /// The DOT-only output directory of step (1).
    pub networks: PathBuf,
    /// All contracted files of the class, those of the class sum.
    pub contracted: Vec<PathBuf>,
    /// The verdict and the reconciliation, those of the class sum.
    pub gate: GateFiles,
    /// The class record written from these lines.
    pub class_record: PathBuf,
    /// The value tables, each compared in full: one for each of [`N_G`]; empty: the class's own concrete model.
    pub values: Vec<(PathBuf, String)>,
    /// The document written, `contraction_check.json`.
    pub out: PathBuf,
}

/// A file of contracted lines as [`check_class`] read it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinesRead {
    /// Its name, for people.
    pub name: String,
    /// The sha256 of its bytes.
    pub sha256: String,
    /// The graphs in it.
    pub graphs: usize,
}

/// A value table of a [`check_class`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ValueTable {
    /// Its generation dimension.
    pub n_g: u64,
    /// The sha256 of its file.
    pub sha256: String,
}

/// The tables `values` of a call: one for each of [`N_G`], or none (`ValueTables`).
fn value_tables(values: &[(PathBuf, String)]) -> Result<Vec<ValueTable>> {
    let no = |detail: String| eyre!("REFUSED [ValueTables] {detail}");
    let mut tables = Vec::new();
    for (path, sha256) in values {
        let table = json_strict::parse_bytes(&pinned(path, sha256)?).map_err(|e| no(format!("'{}': {e}", path.display())))?;
        let dimensions = table["values"]["dimensions"].as_object().into_iter().flat_map(|of| of.values()).map(Value::as_u64);
        let [Some(n_g)] = dimensions.collect::<Vec<_>>()[..] else {
            return Err(no(format!("'{}' has not one generation dimension", path.display())));
        };
        tables.push(ValueTable { n_g, sha256: sha256.clone() });
    }
    let mut given: Vec<u64> = tables.iter().map(|table| table.n_g).collect();
    given.sort_unstable();
    if !given.is_empty() && given != N_G {
        return Err(no(format!("a class is checked under one table for each N_g of {N_G:?}, the call has {given:?}")));
    }
    Ok(tables)
}

/// What [`check_class`] wrote.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClassCheck {
    /// [`CLASS_CHECK_SCHEMA`].
    pub schema: String,
    /// The class.
    pub class: String,
    /// This program.
    pub program_sha256: String,
    /// The gate's list of the packs the raw records were read from.
    pub passed_packs_sha256: String,
    /// Those packs of the class.
    pub packs: usize,
    /// The graphs whose line was compared with the record that passed.
    pub graphs: usize,
    /// The keys of the class record.
    pub keys: usize,
    /// Identities that do not hold, over all value sets.
    pub mismatches: usize,
    /// Graphs of the class without a contracted line.
    pub not_contracted: Vec<String>,
    /// The primes, none of them a producer's ([`check_fields`]).
    pub primes: Vec<u64>,
    /// The class record that was read.
    pub class_record_sha256: String,
    /// Every file of contracted lines that was read, also one without a graph.
    pub lines: Vec<LinesRead>,
    /// The value tables, each compared in full.
    pub value_tables: Vec<ValueTable>,
}

/// The keys `(r, k)` of a class.
type Keys = BTreeSet<(u32, u32)>;

/// The keys in the list `list` of the class record `record`.
fn keys_of(record: &Value, list: &str) -> Result<Keys> {
    let number = |key: &Value, field: &str| -> Result<u32> {
        let n = key[field].as_u64().ok_or_else(|| eyre!("{list}: {field} is {}", key[field]))?;
        Ok(u32::try_from(n)?)
    };
    record[list].as_array().into_iter().flatten().map(|key| Ok((number(key, "r")?, number(key, "k")?))).collect()
}

/// The check of a whole class that passed the gate: every contracted line against its raw record read out of the listed
/// pack, [`SUM_PART`] lines at a time. The document is written whatever the numbers say; one outcome per value set.
///
/// # Errors
///
/// As [`check`] and [`GatedClass::read`], [`GatedClass::records`], [`GatedRecords::admit`]; `ValueTables`: tables, and not
/// one for each of [`N_G`]; `ValueReach`: a flavour factor that these do not fix ([`Reach`]); `OtherModel`: networks of
/// another model file; `OtherSum`: a class record of another class, order, model, verdict or program, of other values or
/// of other records, or with other keys than the lines; `LinesChanged`: a
/// file of lines that is another one under the next table; two lines of a graph; value sets under which other keys or
/// primes were compared; keys without a number to compare. No document is written then.
///
/// [`GatedRecords::admit`]: super::gated::GatedRecords::admit
pub fn check_class(inputs: &ClassCheckInputs) -> Result<(ClassCheck, Vec<CheckOutcome>)> {
    let value_tables = value_tables(&inputs.values)?;
    let model = fs::read(&inputs.model).wrap_err_with(|| format!("could not read '{}'", inputs.model.display()))?;
    let model_sha256 = sha256_hex(&model);
    let gated = GatedClass::read(&inputs.gate, &inputs.class, inputs.order, &model_sha256)?;
    let records = gated.records()?;
    let campaign = gated.campaign(&records)?;
    let sum = fs::read(&inputs.class_record).wrap_err_with(|| format!("could not read '{}'", inputs.class_record.display()))?;
    let class_record_sha256 = sha256_hex(&sum);
    let sum = json_strict::parse_bytes(&sum).map_err(|e| eyre!("'{}': {e}", inputs.class_record.display()))?;
    let other = |what: &str| eyre!("REFUSED [OtherSum] '{}' is not the sum of these lines: {what}", inputs.class_record.display());
    let of = json!({"class": inputs.class, "order": inputs.order, "model_file_sha256": model_sha256, CAMPAIGN_FIELD: campaign,
        VALUES_OF_FIELD: gated.values_of()});
    for (field, value) in of.as_object().into_iter().flatten() {
        if sum["header"][field] != *value {
            return Err(other(&format!("its {field} is {}, not {value}", sum["header"][field])));
        }
    }
    let (summed, zero) = (keys_of(&sum, "keys")?, keys_of(&sum, "keys_zero_in_sum")?);
    let build = feynkit_renorm::build_identity::build_commit();
    let sets: Vec<Option<&(PathBuf, String)>> =
        if inputs.values.is_empty() { vec![None] } else { inputs.values.iter().map(Some).collect() };
    let mut outcomes: Vec<CheckOutcome> = Vec::new();
    let mut read: Option<Vec<LinesRead>> = None;
    for values in sets {
        outcomes.push(with_class((&inputs.model, &inputs.class, &inputs.networks), values, |comparer, mut out| {
            if comparer.line.model_file_sha256 != model_sha256 {
                return Err(eyre!("REFUSED [OtherModel] class {}: its networks were built from another model file", inputs.class));
            }
            admit_direct_class_record(&sum, comparer.form).map_err(|why| other(&why))?;
            let (mut seen, mut keys, mut files) = (BTreeSet::new(), Keys::new(), Vec::new());
            for file in &inputs.contracted {
                // whole: the lines of one pack, and the digest is that of the bytes compared
                let bytes = fs::read(file).wrap_err_with(|| format!("could not read '{}'", file.display()))?;
                let before = seen.len();
                let mut lines = json_lines_of(bytes.as_slice(), file).peekable();
                while lines.peek().is_some() {
                    let mut part = BTreeMap::new();
                    for v in lines.by_ref().take(SUM_PART) {
                        let (id, line) = comparer.read(v?, file)?;
                        records.admit(&id, &line.1, build)?;
                        if !seen.insert(id.clone()) {
                            return Err(eyre!("graph {id}: two contracted lines"));
                        }
                        keys.extend(line.0.keys.iter().filter(|key| !key.by_invariant.is_empty()).map(|key| (key.r, key.k)));
                        part.insert(id, line);
                    }
                    let raw = gated.raw(&records, part.keys())?;
                    comparer.compare(&part, &raw, &mut None, &mut out)?;
                }
                let name = file.file_name().unwrap_or_default().to_string_lossy().into_owned();
                files.push(LinesRead { name, sha256: sha256_hex(&bytes), graphs: seen.len() - before });
            }
            match &read {
                None => read = Some(files),
                Some(first) if *first != files => {
                    return Err(eyre!("REFUSED [LinesChanged] a file of contracted lines was written while the class was checked"));
                }
                Some(_) => {}
            }
            out.not_contracted = records.graphs().filter(|graph| !seen.contains(*graph)).cloned().collect();
            if out.not_contracted.is_empty() && keys != &summed | &zero {
                return Err(other(&format!("the lines have the keys {keys:?}, the record {summed:?} and as zero {zero:?}")));
            }
            // a class whose records and lines hold no key at all has nothing to evaluate
            if out.keys > 0 && out.evaluations == 0 {
                return Err(eyre!("class {}: {} keys and no number to compare", inputs.class, out.keys));
            }
            Ok(out)
        })?);
    }
    let first = &outcomes[0];
    if outcomes.iter().any(|o| (o.graphs, o.keys, &o.primes) != (first.graphs, first.keys, &first.primes)) {
        return Err(eyre!("class {}: the value sets were compared at other keys or primes", inputs.class));
    }
    if let Some(why) = first.reach.beyond(&value_tables.iter().map(|table| table.n_g).collect::<Vec<_>>()) {
        return Err(eyre!("REFUSED [ValueReach] class {}: {why}", inputs.class));
    }
    let document = ClassCheck {
        schema: CLASS_CHECK_SCHEMA.to_owned(),
        class: inputs.class.clone(),
        program_sha256: campaign.contract_sha256,
        passed_packs_sha256: campaign.passed_packs_sha256,
        packs: campaign.packs,
        graphs: first.graphs,
        keys: summed.len(),
        mismatches: outcomes.iter().map(|o| o.mismatches).sum(),
        not_contracted: first.not_contracted.clone(),
        primes: first.primes.clone(),
        class_record_sha256,
        lines: read.unwrap_or_default(),
        value_tables,
    };
    let tmp = inputs.out.with_extension("json.tmp");
    write_whole(&inputs.out, &tmp, &(serde_json::to_string(&document)? + "\n"))?;
    Ok((document, outcomes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::contract_networks::erasure::{SecondVerdicts, engine_model, erase_retained};

    /// The groups taken from the raw side are the raw record's own, as the line states them: all of them, no other, and
    /// both deciders zero; the element's entries of the same line take nothing (a graph of B_gh_B_E_Ebar: two groups of
    /// the record, four of its element 0).
    #[test]
    fn the_erased_groups_are_the_raw_records_own() {
        let file = |name: &str| std::fs::read(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(name)).expect("the file");
        let record: Value = serde_json::from_slice(&file("../zside/tests/vectors/record_zero.json")).expect("the record");
        let side = file("tests/fixtures/retained_erasure/verdicts_zero.jsonl");
        let verdicts = SecondVerdicts::from_bytes(&side, &sha256_hex(&side)).expect("the side file");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json");
        let model = std::fs::read_to_string(&path).expect("the model");
        let model = engine_model(&path, &model, &sha256_hex(model.as_bytes())).expect("the model loads");
        let line = erase_retained(&record, &verdicts, &"0".repeat(40), &model).expect("erased");
        let groups = erased_groups(&line, &record).expect("the record's own groups");
        assert_eq!(groups.iter().map(|(at, _)| *at).collect::<Vec<_>>(), [(0, 0), (0, 0)]);
        // a record without a group and a line without an entry: nothing is taken
        let mut bare = record.clone();
        bare["retained_constant_groups"] = json!([]);
        bare["elements"][0]["retained_constant_groups"] = json!([]);
        let mut plain = line.clone();
        plain.as_object_mut().expect("an object").remove("erased_groups");
        assert!(erased_groups(&plain, &bare).expect("nothing erased").is_empty());
        let refused = |line: &Value, record: &Value| format!("{:?}", erased_groups(line, record).expect_err("refused"));
        // the raw record holds groups the line does not state, or the other way round
        assert!(refused(&plain, &record).contains("states 0 erased groups, the raw record holds 6"));
        assert!(refused(&line, &bare).contains("states 6 erased groups, the raw record holds 0"));
        let own = |entry: &Value| entry["group"].as_str().is_some_and(|name| name.contains("/record/"));
        let at = line["erased_groups"].as_array().expect("entries").iter().position(own).expect("an own group");
        let mut one = line.clone();
        one["erased_groups"].as_array_mut().expect("entries").remove(at);
        assert!(refused(&one, &record).contains("states 5 erased groups, the raw record holds 6"));
        // without an element's entry, and with a raw record that lacks an element's group
        let of_element = |entry: &Value| entry["group"].as_str().is_some_and(|name| name.contains("/element:0/"));
        let at_element = line["erased_groups"].as_array().expect("entries").iter().position(of_element).expect("an element's");
        let mut without = line.clone();
        without["erased_groups"].as_array_mut().expect("entries").remove(at_element);
        assert!(refused(&without, &record).contains("states 5 erased groups, the raw record holds 6"));
        let mut lacks = record.clone();
        lacks["elements"][0]["retained_constant_groups"].as_array_mut().expect("groups").remove(0);
        assert!(refused(&line, &lacks).contains("states 6 erased groups, the raw record holds 5"));
        // the exact reduction's word is the raw record's, whatever the line says
        for group in ["/retained_constant_groups/0", "/elements/0/retained_constant_groups/0"] {
            let mut not_zero = record.clone();
            not_zero.pointer_mut(group).expect("a group")["reader_outcome"] = json!("not_zero");
            assert!(refused(&line, &not_zero).contains("the raw record has the reader_outcome \"not_zero\""), "{group}");
        }
        // the same number, other terms
        let mut other = record.clone();
        let terms = other["retained_constant_groups"][0]["terms"].as_str().expect("terms").to_owned();
        other["retained_constant_groups"][0]["terms"] = json!(format!("2*({terms})"));
        assert!(refused(&line, &other).contains("and they are not the same"));
        // one decider alone erases nothing
        let mut alone = line.clone();
        alone["erased_groups"][at]["deciders"]["second_decider"] = json!("refused");
        assert!(refused(&alone, &record).contains("erased_groups["), "{}", refused(&alone, &record));
    }

    /// A plant that acts: the number of a decoration whose network is zero is never the one taken away (seen on a graph
    /// of G_G_G_gh_B, whose first decoration is zero: the plant changed no sum), and with nothing else to take the
    /// plant says so.
    #[test]
    fn the_plant_takes_a_number_that_counts() {
        let keys = || {
            let key = Key {
                raw: BTreeMap::from([("M".to_owned(), vec![(0, Qi::int(2)), (1, Qi::int(3))])]),
                contracted: BTreeMap::from([("M".to_owned(), vec![((1, None), Qi::int(5))])]),
            };
            BTreeMap::from([((0, 1), key)])
        };
        let left = |zero: [bool; 2]| {
            let mut planted = keys();
            let acted = plant_in(Plant::RawTerm, &zero, &mut planted);
            (acted, planted[&(0, 1)].raw["M"].iter().map(|(d, _)| *d).collect::<Vec<_>>())
        };
        assert_eq!(left([false, false]), (true, vec![1]));
        assert_eq!(left([true, false]), (true, vec![0]));
        assert_eq!(left([true, true]), (false, vec![0, 1]));
        let mut planted = keys();
        assert!(plant_in(Plant::ContractedSign, &[true, true], &mut planted));
        assert!(planted[&(0, 1)].contracted["M"][0].1.add(&Qi::int(5)).is_zero());
        // a monomial only one side holds is no place for a plant
        let mut apart = keys();
        apart.get_mut(&(0, 1)).unwrap().contracted.clear();
        assert!(!plant_in(Plant::RawTerm, &[false, false], &mut apart));
    }
}
