//! The two checks of a model: [`validate`] (the schema) and [`admit_for_run`]
//! (`validate`, then the refusal of what the BMHV engine cannot run). Both fail
//! closed and refuse BY NAME ([`super::RefusalKind`]).
//!
//! `validate` reads the format-2 model through format 2's own parser first
//! (`feynkit_model::Model::from_json`: its refusals are named
//! `format2_parser`), then the block, then every relation of the schema in a
//! fixed order. A model without a block is checked for its Lorentz-Dirac
//! structures only (MJ passes both levels).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::Value;
use symbolica::domains::rational::Rational;

use super::canon::{self, Declarations};
use super::explicit::{DimFactor, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Label, OpenLabel};
use super::lorentz::{self, LorentzLevel};
use super::schema::{Dim, Dual, GroupKind, IndexModel, RuleEntry};
use super::{Arg, Chirality, Head, Network, Qi, Refusal, RefusalKind, Term, fingerprint, values};
use crate::groups::{GaugeFactor, Rep};

/// The level of a check.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Level {
    /// `validate`.
    Schema,
    /// `admit_for_run`.
    Run,
}

/// Test-only switches: the order kind `source` counted physical (a plant) and the mutants of the
/// mutation table (one per check family). Never set outside tests.
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Switches {
    /// Count the order kind `source` as physical (the planted control).
    pub source_physical: bool,
    /// Skip format 2's own parser (to reach a check it already makes, e.g. check 2).
    pub skip_format2: bool,
    /// Check families switched off (mutants): names of [`CHECK_FAMILIES`].
    pub off: BTreeSet<&'static str>,
}

/// The check families a mutant can switch off (the mutation table).
#[doc(hidden)]
pub const CHECK_FAMILIES: &[&str] = &[
    "spaces_dual",
    "groups",
    "gradings",
    "tensors_symmetry",
    "conjugate_dual_slot",
    "conjugate_reciprocal",
    "particles_coverage",
    "particles_partner",
    "sources",
    "rules_coverage",
    "slot_space",
    "slot_use",
    "summed_labels",
    "labels",
    "colour_structures",
    "orders_check1",
    "orders_check2",
    "row_parameters",
    "operators",
    "p10",
    "native",
    "lorentz",
    "values",
    "zero_row",
    "commutator",
    "conjugate_value",
    "grading_conservation",
    "over_complete",
    "closed_generation_delta",
];

/// One format-2 particle with its effective entry (written, or derived from its partner's).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResolvedParticle {
    /// The format-2 name.
    pub name: String,
    /// The format-2 partner (`antiname`).
    pub antiname: String,
    /// Whether the block writes an entry for this particle itself.
    pub written: bool,
    /// The slot spaces (written, or the duals of the partner's).
    pub slots: Vec<String>,
    /// The chirality (written, or inherited from the partner: the tag names
    /// the field's physical projection and the conjugate carries the SAME tag).
    pub chirality: Option<Chirality>,
    /// The target this is the source of (written, or the conjugate of the
    /// partner's target).
    pub source_of: Option<String>,
    /// The mass dimension (written, or the partner's).
    pub mass_dimension: Option<Rational>,
    /// Format 2's ghost number.
    pub ghost_number: i64,
    /// Format 2's statistics is `fermionic`.
    pub fermionic: bool,
    /// Format 2's spin code.
    pub spin: i64,
    /// Format 2's colour.
    pub color: i64,
}

/// The record of the conjugation check of one tensor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConjugationCheck {
    /// The tensor.
    pub tensor: String,
    /// Its conjugate target.
    pub target: String,
    /// `perm`.
    pub perm: Vec<usize>,
    /// `factor`.
    pub factor: Qi,
    /// Declared on this tensor (`false`: derived from the target's).
    pub declared: bool,
    /// The concrete models in which the relation was checked by value.
    pub checked_by_value_in: Vec<String>,
    /// `true` when no concrete model gave values for both tensors: the factor was NOT checked.
    pub not_checked_by_value: bool,
}

/// The coupling-order vector of a product: physical (`coupling` kind) and bookkeeping (every other
/// kind) apart.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct OrderVector {
    /// Orders of kind `coupling`.
    pub physical: BTreeMap<String, i64>,
    /// Orders of every other kind.
    pub bookkeeping: BTreeMap<String, i64>,
}

/// The tensor content of a product: head -> count (its multidegree), kept apart from the order
/// vector.
pub type TensorContent = BTreeMap<String, u32>;

/// What is derived per product.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct ProductData {
    /// Its physical orders (tensors' and row parameters'; in a model with
    /// orders on parameters, the row parameters' only: add the cell
    /// coupling's) and the rule's bookkeeping orders.
    pub orders: OrderVector,
    /// Its tensor content.
    pub content: TensorContent,
}

/// The group of a declared space named in `groups`, and its `fr/groups`
/// factor and representation (`None` for a group `fr/groups` does not know,
/// `explicit` and `flavour`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SpaceGroup {
    /// The group's name.
    pub group: String,
    /// The space's label in the group (`A`, `F`, `Fbar`; a field label `X`,
    /// `Xbar` in a `flavour` group).
    pub label: String,
    /// The `fr/groups` factor (SU(n)); `None` for `explicit` and `flavour`.
    pub factor: Option<GaugeFactor>,
    /// The representation.
    pub rep: Option<Rep>,
}

/// A model that passed a check.
#[derive(Clone, Debug)]
pub struct ValidatedModel {
    /// The level passed.
    pub level: Level,
    /// The index-model sha256 ([`super::fingerprint`]); `None` without block.
    pub fingerprint: Option<String>,
    /// The block; `None` without block.
    pub block: Option<IndexModel>,
    /// Every format-2 particle with its effective entry (empty without block).
    pub particles: BTreeMap<String, ResolvedParticle>,
    /// The conjugation relations, declared and derived, with their record.
    pub conjugations: Vec<ConjugationCheck>,
    /// The format-2 rules in file order: name -> legs.
    pub rule_legs: BTreeMap<String, Vec<String>>,
    /// The order kinds of format 2: order -> kind.
    pub order_kinds: BTreeMap<String, String>,
    /// The orders sit on tensors (some tensor declares `orders`).
    pub orders_on_tensors: bool,
    /// The largest tie set met by the canonical form while validating.
    pub largest_tie_set: usize,
    pub(crate) decl: Option<Declarations>,
    pub(crate) f2: Option<F2>,
    pub(crate) switches: Switches,
}

// ------------------------------------------------------------ format 2 view

#[derive(Clone, Debug)]
pub(crate) struct F2Rule {
    pub(crate) name: String,
    pub(crate) particles: Vec<String>,
    pub(crate) color_structures: Vec<String>,
    pub(crate) lorentz_structures: Vec<String>,
    pub(crate) couplings: Vec<Vec<Option<String>>>,
    pub(crate) operator: Option<String>,
    /// The rule's `loop_order` (0 when the rule states none).
    pub(crate) loop_order: i64,
}

#[derive(Clone, Debug)]
pub(crate) struct F2 {
    pub(crate) particles: BTreeMap<String, ResolvedParticle>,
    pub(crate) rules: Vec<F2Rule>,
    pub(crate) coupling_orders: BTreeMap<String, BTreeMap<String, i64>>,
    pub(crate) coupling_expressions: BTreeMap<String, Option<String>>,
    pub(crate) order_kinds: BTreeMap<String, String>,
    pub(crate) lorentz: BTreeMap<String, String>,
    /// The `spins` of each Lorentz structure declaration (`None`: no list of integers), the legs of a declaration
    /// no rule uses and a bound of a rule's ([`lorentz::check_levi_civita`]).
    pub(crate) lorentz_spins: BTreeMap<String, Option<Vec<i64>>>,
    pub(crate) parameters: BTreeSet<String>,
    pub(crate) operators: BTreeSet<String>,
    pub(crate) native_colour: bool,
}

fn f2err(what: impl Into<String>) -> Refusal {
    Refusal::new(RefusalKind::Format2, what.into())
}

fn list<'a>(v: &'a Value, key: &str) -> Result<Vec<&'a Value>, Refusal> {
    match v.get(key) {
        None | Some(Value::Null) => Ok(Vec::new()),
        Some(Value::Array(a)) => Ok(a.iter().collect()),
        Some(_) => Err(f2err(format!("{key} is not a list"))),
    }
}

fn s<'a>(v: &'a Value, key: &str, ctx: &str) -> Result<&'a str, Refusal> {
    v.get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| f2err(format!("{ctx}: no string {key}")))
}

fn str_list(v: &Value, key: &str, ctx: &str) -> Result<Vec<String>, Refusal> {
    list(v, key)?
        .into_iter()
        .map(|x| {
            x.as_str()
                .map(str::to_owned)
                .ok_or_else(|| f2err(format!("{ctx}: {key} holds a non-string")))
        })
        .collect()
}

fn read_orders_f2(v: &Value, ctx: &str) -> Result<BTreeMap<String, i64>, Refusal> {
    let mut out = BTreeMap::new();
    for pair in list(v, "orders")? {
        let p = pair
            .as_array()
            .filter(|p| p.len() == 2)
            .ok_or_else(|| f2err(format!("{ctx}: an order is [name, power]")))?;
        let name = p[0]
            .as_str()
            .ok_or_else(|| f2err(format!("{ctx}: an order name is a string")))?;
        let k = p[1]
            .as_i64()
            .ok_or_else(|| f2err(format!("{ctx}: an order power is an integer")))?;
        *out.entry(name.to_owned()).or_insert(0) += k;
    }
    Ok(out)
}

impl F2 {
    pub(crate) fn read(model: &Value) -> Result<Self, Refusal> {
        let mut particles = BTreeMap::new();
        for p in list(model, "particles")? {
            let name = s(p, "name", "a particle")?.to_owned();
            let ctx = format!("particle {name}");
            particles.insert(
                name.clone(),
                ResolvedParticle {
                    antiname: s(p, "antiname", &ctx)?.to_owned(),
                    written: false,
                    slots: Vec::new(),
                    chirality: None,
                    source_of: None,
                    mass_dimension: None,
                    ghost_number: p.get("ghost_number").and_then(Value::as_i64).unwrap_or(0),
                    fermionic: p.get("statistics").and_then(Value::as_str) == Some("fermionic"),
                    spin: p
                        .get("spin")
                        .and_then(Value::as_i64)
                        .ok_or_else(|| f2err(format!("{ctx}: no integer spin")))?,
                    color: p.get("color").and_then(Value::as_i64).unwrap_or(1),
                    name,
                },
            );
        }
        let mut rules = Vec::new();
        for r in list(model, "vertex_rules")? {
            let name = s(r, "name", "a vertex rule")?.to_owned();
            let ctx = format!("vertex rule {name}");
            let mut couplings = Vec::new();
            for row in list(r, "couplings")? {
                let row = row
                    .as_array()
                    .ok_or_else(|| f2err(format!("{ctx}: a coupling row is not a list")))?;
                couplings.push(
                    row.iter()
                        .map(|c| match c {
                            Value::Null => Ok(None),
                            Value::String(x) => Ok(Some(x.clone())),
                            _ => Err(f2err(format!("{ctx}: a coupling is a name or null"))),
                        })
                        .collect::<Result<Vec<_>, _>>()?,
                );
            }
            rules.push(F2Rule {
                particles: str_list(r, "particles", &ctx)?,
                color_structures: str_list(r, "color_structures", &ctx)?,
                lorentz_structures: str_list(r, "lorentz_structures", &ctx)?,
                couplings,
                operator: r.get("operator").and_then(Value::as_str).map(str::to_owned),
                loop_order: r.get("loop_order").and_then(Value::as_i64).unwrap_or(0),
                name,
            });
        }
        let mut coupling_orders = BTreeMap::new();
        let mut coupling_expressions = BTreeMap::new();
        for c in list(model, "couplings")? {
            let name = s(c, "name", "a coupling")?.to_owned();
            coupling_orders.insert(
                name.clone(),
                read_orders_f2(c, &format!("coupling {name}"))?,
            );
            coupling_expressions.insert(
                name,
                c.get("expression")
                    .and_then(Value::as_str)
                    .map(str::to_owned),
            );
        }
        let mut order_kinds = BTreeMap::new();
        for o in list(model, "orders")? {
            order_kinds.insert(
                s(o, "name", "an order")?.to_owned(),
                o.get("kind")
                    .and_then(Value::as_str)
                    .unwrap_or("coupling")
                    .to_owned(),
            );
        }
        let mut lorentz = BTreeMap::new();
        let mut lorentz_spins = BTreeMap::new();
        for l in list(model, "lorentz_structures")? {
            let name = s(l, "name", "a Lorentz structure")?.to_owned();
            let structure = s(l, "structure", &format!("Lorentz structure {name}"))?.to_owned();
            // format 2's parser requires a list of integers; without it (a test switch) the legs stay unknown
            lorentz_spins.insert(
                name.clone(),
                l.get("spins")
                    .and_then(Value::as_array)
                    .and_then(|a| a.iter().map(Value::as_i64).collect::<Option<Vec<i64>>>()),
            );
            lorentz.insert(name, structure);
        }
        let parameters = list(model, "parameters")?
            .into_iter()
            .filter_map(|p| p.get("name").and_then(Value::as_str).map(str::to_owned))
            .collect();
        let operators = list(model, "operators")?
            .into_iter()
            .filter_map(|p| p.get("name").and_then(Value::as_str).map(str::to_owned))
            .collect();
        let native_colour = list(model, "gauge_groups")?
            .into_iter()
            .any(|g| matches!(g.get("native"), Some(Value::String(x)) if x == "color"));
        // the references of the format-2 view (format 2's parser checks them too; here they
        // make every later lookup safe, also behind the test-only switch that skips the parser)
        for (name, p) in &particles {
            if !particles.contains_key(&p.antiname) {
                return Err(f2err(format!(
                    "particle {name}: antiparticle {} is not a particle",
                    p.antiname
                )));
            }
        }
        for r in &rules {
            for p in &r.particles {
                if !particles.contains_key(p) {
                    return Err(Refusal::new(
                        RefusalKind::UnknownParticle,
                        format!(
                            "vertex rule {}: particle {p} is not a format-2 particle",
                            r.name
                        ),
                    ));
                }
            }
            for l in &r.lorentz_structures {
                if !lorentz.contains_key(l) {
                    return Err(f2err(format!(
                        "vertex rule {}: unknown Lorentz structure {l}",
                        r.name
                    )));
                }
            }
            for c in r.couplings.iter().flatten().flatten() {
                if !coupling_orders.contains_key(c) {
                    return Err(Refusal::new(
                        RefusalKind::UnknownCoupling,
                        format!("vertex rule {}: coupling {c} is not declared", r.name),
                    ));
                }
            }
        }
        for (o, _) in coupling_orders.values().flatten() {
            if !order_kinds.contains_key(o) {
                return Err(Refusal::new(
                    RefusalKind::UnknownOrder,
                    format!("a coupling carries order {o}, not one of format 2's"),
                ));
            }
        }
        Ok(Self {
            particles,
            rules,
            coupling_orders,
            coupling_expressions,
            order_kinds,
            lorentz,
            lorentz_spins,
            parameters,
            operators,
            native_colour,
        })
    }
}

// ------------------------------------------------------------ entry points

/// `validate` on the text of a model file.
pub fn validate_text(text: &str) -> Result<ValidatedModel, Refusal> {
    let v: Value = serde_json::from_str(text)
        .map_err(|e| Refusal::new(RefusalKind::NotJson, format!("not JSON: {e}")))?;
    validate(&v)
}

/// `admit_for_run` on the text of a model file.
pub fn admit_for_run_text(text: &str) -> Result<ValidatedModel, Refusal> {
    let v: Value = serde_json::from_str(text)
        .map_err(|e| Refusal::new(RefusalKind::NotJson, format!("not JSON: {e}")))?;
    admit_for_run(&v)
}

/// The schema check: format 2's own parser, then the block. Refuses by name.
pub fn validate(model: &Value) -> Result<ValidatedModel, Refusal> {
    check(model, Level::Schema, &Switches::default(), &BTreeSet::new())
}

/// The run check: [`validate`], then every Lorentz-Dirac structure against the
/// closed list of the BMHV engine (`C`: "not runnable: fermion flow and `C` are
/// not implemented"; `Epsilon` only in its qualified form, on every DECLARED
/// structure, also one no rule uses, with the legs and spins of the rule or of
/// the declaration ([`super::lorentz::check_levi_civita`];
/// `not_runnable_epsilon` naming the condition otherwise); any other head
/// outside [`super::LORENTZ_RUNNABLE_HEADS`]). Called at model load before any
/// graph of an engine run is generated (the call is in [`crate::networks`]).
pub fn admit_for_run(model: &Value) -> Result<ValidatedModel, Refusal> {
    check(model, Level::Run, &Switches::default(), &BTreeSet::new())
}

/// [`admit_for_run`] with the value sets named in `by_value_excluded` left out of the BY-VALUE part of the
/// over-complete check only (`rank::check_over_complete`: a rule's exact rank by value and its distinct directions'
/// independence by value, in those sets). Every other check runs on them as on any value set (`values::check_values`:
/// schema, tensor shapes, conjugates; their tables are still built by `values::concrete_tables`). Crate-private: its
/// callers are `networks::build::NetModel::from_text_excluding` and `group_graphs::Scheme::from_text_excluding`; each
/// is called with an empty set by its public `from_text`, and with a non-empty set only from
/// `networks::verify::model_with_values` (the numeric flavour check's external set, in which the flavour traces that
/// keep a rule's rows apart are numbers).
pub(crate) fn admit_for_run_excluding(
    model: &Value,
    by_value_excluded: &BTreeSet<String>,
) -> Result<ValidatedModel, Refusal> {
    check(model, Level::Run, &Switches::default(), by_value_excluded)
}

/// [`validate`] or [`admit_for_run`] with test-only switches.
#[doc(hidden)]
pub fn check_with(
    model: &Value,
    level: Level,
    switches: &Switches,
) -> Result<ValidatedModel, Refusal> {
    check(model, level, switches, &BTreeSet::new())
}

fn check(
    model: &Value,
    level: Level,
    sw: &Switches,
    by_value_excluded: &BTreeSet<String>,
) -> Result<ValidatedModel, Refusal> {
    let text = serde_json::to_string(model)
        .map_err(|e| Refusal::new(RefusalKind::NotJson, format!("{e}")))?;
    if !sw.skip_format2 {
        feynkit_model::Model::from_json(&text)
            .map_err(|e| Refusal::new(RefusalKind::Format2, format!("format 2's parser: {e}")))?;
    }
    let f2 = F2::read(model)?;
    let on = |family: &str| !sw.off.contains(family);
    // Lorentz-Dirac structures, at both levels and with or without a block.
    if on("lorentz") {
        let used: BTreeSet<&String> = f2
            .rules
            .iter()
            .flat_map(|r| r.lorentz_structures.iter())
            .collect();
        for r in &f2.rules {
            for l in &r.lorentz_structures {
                let text = f2.lorentz.get(l).ok_or_else(|| {
                    f2err(format!("rule {}: unknown Lorentz structure {l}", r.name))
                })?;
                lorentz::check_structure(
                    text,
                    LorentzLevel::Schema,
                    &format!("rule {}, Lorentz structure {l}", r.name),
                )?;
            }
        }
        if level == Level::Run {
            for r in &f2.rules {
                for l in &r.lorentz_structures {
                    let ctx = format!("rule {}, Lorentz structure {l}", r.name);
                    lorentz::check_structure(&f2.lorentz[l], LorentzLevel::Run, &ctx)?;
                    // the Levi-Civita rule with the legs of the rule: its particles' spins, as far as the
                    // declaration's agree (format 2's parser makes them equal)
                    let declared = f2.lorentz_spins.get(l).cloned().flatten();
                    let spins: Vec<i64> = r
                        .particles
                        .iter()
                        .enumerate()
                        .map_while(|(k, p)| {
                            let spin = f2.particles.get(p)?.spin;
                            declared
                                .as_ref()
                                .is_none_or(|d| d.get(k) == Some(&spin))
                                .then_some(spin)
                        })
                        .collect();
                    lorentz::check_levi_civita(&f2.lorentz[l], &ctx, Some(&spins))?;
                }
            }
            // a declaration no rule uses: the Levi-Civita rule with the legs of its `spins`, so that no
            // unqualified tensor is declared in an admitted model
            for (l, text) in &f2.lorentz {
                if !used.contains(l) {
                    let spins = f2.lorentz_spins.get(l).and_then(Option::as_deref);
                    lorentz::check_levi_civita(
                        text,
                        &format!("Lorentz structure {l} (used by no rule)"),
                        spins,
                    )?;
                }
            }
        }
    }
    let rule_legs = f2
        .rules
        .iter()
        .map(|r| (r.name.clone(), r.particles.clone()))
        .collect();
    let Some(block_value) = model.pointer(super::BLOCK_POINTER) else {
        return Ok(ValidatedModel {
            level,
            fingerprint: None,
            block: None,
            particles: BTreeMap::new(),
            conjugations: Vec::new(),
            rule_legs,
            order_kinds: f2.order_kinds.clone(),
            orders_on_tensors: false,
            largest_tie_set: 0,
            decl: None,
            f2: Some(f2),
            switches: sw.clone(),
        });
    };
    let block = IndexModel::read(block_value)?;
    let mut ctx = Ctx::new(&block, f2, sw)?;
    ctx.run()?;
    let conjugations = values::check_values(&ctx, &block, sw)?;
    {
        let field = crate::exact::PrimeField::standard();
        let mut tables = Vec::new();
        for model in block.values.iter().flat_map(|v| v.keys()) {
            // every set's tables are built (their refusals kept); a set of `by_value_excluded` is then not one of the
            // over-complete check's concrete models (empty for every caller but `admit_for_run_excluding`)
            let t = values::concrete_tables(&block, model, &field)?;
            if !by_value_excluded.contains(model) {
                tables.push((model.clone(), t));
            }
        }
        let input = super::rank::RankInput {
            decl: &ctx.decl,
            f2: &ctx.f2,
            block: &block,
            particles: &ctx.f2.particles,
        };
        let on = |family: &str| !sw.off.contains(family);
        super::rank::check_over_complete(&input, &tables, &on)?;
    }
    Ok(ValidatedModel {
        f2: Some(ctx.f2.clone()),
        level,
        fingerprint: Some(fingerprint(block_value)),
        particles: ctx.f2.particles.clone(),
        conjugations,
        rule_legs,
        order_kinds: ctx.f2.order_kinds.clone(),
        orders_on_tensors: ctx.orders_on_tensors,
        largest_tie_set: ctx.largest_tie,
        decl: Some(ctx.decl.clone()),
        switches: sw.clone(),
        block: Some(block),
    })
}

// ------------------------------------------------------------ the checks

pub(crate) struct Ctx<'a> {
    pub(crate) b: &'a IndexModel,
    pub(crate) f2: F2,
    pub(crate) sw: &'a Switches,
    pub(crate) decl: Declarations,
    pub(crate) spaces: BTreeMap<String, (Dim, String)>,
    pub(crate) space_group: BTreeMap<String, (String, String)>,
    pub(crate) native_groups: BTreeSet<String>,
    pub(crate) orders_on_tensors: bool,
    pub(crate) conj: BTreeMap<String, (String, Vec<usize>, Qi, bool)>,
    pub(crate) largest_tie: usize,
}

fn r(kind: RefusalKind, ctx: impl Into<String>) -> Refusal {
    Refusal::new(kind, ctx)
}

fn rank_of_perm(perm: &[usize]) -> bool {
    let mut seen = vec![false; perm.len()];
    perm.iter()
        .all(|&p| p < perm.len() && !std::mem::replace(&mut seen[p], true))
}

pub(crate) fn mod_eq(a: &Rational, b: &Rational, modulus: Option<i64>) -> bool {
    let d = a - b;
    match modulus {
        None => d.is_zero(),
        Some(m) => {
            d.is_integer()
                && (d.numerator().clone() % symbolica::domains::integer::Integer::from(m)).is_zero()
        }
    }
}

impl<'a> Ctx<'a> {
    fn on(&self, family: &str) -> bool {
        !self.sw.off.contains(family)
    }

    fn new(b: &'a IndexModel, f2: F2, sw: &'a Switches) -> Result<Self, Refusal> {
        let mut spaces = BTreeMap::new();
        for sp in &b.index_spaces {
            let dual = match &sp.dual {
                Dual::SelfDual => sp.name.clone(),
                Dual::Space(d) => d.clone(),
            };
            if spaces
                .insert(sp.name.clone(), (sp.dim.clone(), dual))
                .is_some()
            {
                return Err(r(
                    RefusalKind::DuplicateName,
                    format!("index space {}", sp.name),
                ));
            }
        }
        let decl = Declarations::from_model(b);
        let orders_on_tensors = b.tensors.iter().any(|t| {
            t.orders.iter().flatten().any(|(o, k)| {
                *k != 0 && f2.order_kinds.get(o).map(String::as_str) == Some("coupling")
            })
        });
        Ok(Self {
            b,
            f2,
            sw,
            decl,
            spaces,
            space_group: BTreeMap::new(),
            native_groups: BTreeSet::new(),
            orders_on_tensors,
            conj: BTreeMap::new(),
            largest_tie: 0,
        })
    }

    pub(crate) fn dual(&self, space: &str) -> &str {
        &self.spaces[space].1
    }

    fn run(&mut self) -> Result<(), Refusal> {
        self.check_spaces()?;
        self.check_groups()?;
        self.check_tensors()?;
        self.check_particles()?;
        self.check_gradings()?;
        self.check_native()?;
        self.check_rules()?;
        self.check_orders()?;
        self.check_operators()?;
        Ok(())
    }

    fn check_spaces(&self) -> Result<(), Refusal> {
        for sp in &self.b.index_spaces {
            let (dim, dual) = &self.spaces[&sp.name];
            if self.on("spaces_dual") {
                let Some((ddim, back)) = self.spaces.get(dual) else {
                    return Err(r(
                        RefusalKind::UnknownSpace,
                        format!("index space {}: dual {dual} is not declared", sp.name),
                    ));
                };
                if back != &sp.name {
                    return Err(r(
                        RefusalKind::DualNotReciprocal,
                        format!("index space {}: dual {dual}, whose dual is {back}", sp.name),
                    ));
                }
                if ddim != dim {
                    return Err(r(
                        RefusalKind::DualDimension,
                        format!(
                            "index space {}: dimension {dim:?}, its dual {dual} {ddim:?}",
                            sp.name
                        ),
                    ));
                }
            }
            if let Some(m) = &sp.metric {
                if dual != &sp.name {
                    return Err(r(
                        RefusalKind::MetricNotSelfDual,
                        format!(
                            "index space {}: a metric on a space that is not self-dual",
                            sp.name
                        ),
                    ));
                }
                let ok = self
                    .b
                    .tensors
                    .iter()
                    .any(|t| &t.name == m && t.slots == [sp.name.clone(), sp.name.clone()]);
                if !ok {
                    return Err(r(
                        RefusalKind::MetricTensor,
                        format!(
                            "index space {}: metric {m} is not a declared tensor on ({0}, {0})",
                            sp.name
                        ),
                    ));
                }
            }
        }
        Ok(())
    }

    fn check_groups(&mut self) -> Result<(), Refusal> {
        let Some(groups) = &self.b.groups else {
            return Ok(());
        };
        let mut names = BTreeSet::new();
        for g in groups {
            if !names.insert(g.name.clone()) {
                return Err(r(RefusalKind::DuplicateName, format!("group {}", g.name)));
            }
            if !self.on("groups") {
                continue;
            }
            if g.native {
                if g.spaces.is_some() {
                    return Err(r(
                        RefusalKind::NativeGroupSpaces,
                        format!(
                            "group {}: a native group has no spaces map",
                            g.name
                        ),
                    ));
                }
                if g.kind != GroupKind::Su || g.n != Some(3) {
                    return Err(r(
                        RefusalKind::NativeGroupNotColour,
                        format!(
                            "group {}: the engine's native group is colour, SU(3)",
                            g.name
                        ),
                    ));
                }
                if !self.native_groups.is_empty() {
                    return Err(r(
                        RefusalKind::NativeGroupNotColour,
                        format!("group {}: a second native group", g.name),
                    ));
                }
                self.native_groups.insert(g.name.clone());
                continue;
            }
            let Some(spaces) = &g.spaces else {
                return Err(r(
                    RefusalKind::GroupWithoutSpaces,
                    format!(
                        "group {}: a group that is not native has a spaces map",
                        g.name
                    ),
                ));
            };
            let allowed: &[&str] = match g.kind {
                GroupKind::U1 => &[],
                GroupKind::Su | GroupKind::Explicit => &["A", "F", "Fbar"],
                GroupKind::Flavour => {
                    self.check_flavour_group(g, spaces)?;
                    for (label, space) in spaces {
                        if let Some((other, _)) = self.space_group.get(space) {
                            return Err(r(
                                RefusalKind::SpaceInTwoGroups,
                                format!("space {space} in groups {other} and {}", g.name),
                            ));
                        }
                        self.space_group
                            .insert(space.clone(), (g.name.clone(), label.clone()));
                    }
                    continue;
                }
            };
            let n = match g.kind {
                GroupKind::Su => match g.n {
                    Some(n) if n >= 2 => Some(n),
                    _ => {
                        return Err(r(
                            RefusalKind::GroupN,
                            format!("group {}: SU(n) needs n >= 2", g.name),
                        ));
                    }
                },
                GroupKind::U1 => {
                    if g.n.is_some_and(|n| n != 1) {
                        return Err(r(
                            RefusalKind::GroupN,
                            format!("group {}: U1 has no n but 1", g.name),
                        ));
                    }
                    None
                }
                // (a flavour group was checked above)
                GroupKind::Explicit | GroupKind::Flavour => g.n,
            };
            for (label, space) in spaces {
                if !allowed.contains(&label.as_str()) {
                    return Err(r(
                        RefusalKind::GroupSpaceLabel,
                        format!(
                            "group {}: space label {label} (allowed {allowed:?})",
                            g.name
                        ),
                    ));
                }
                let Some((dim, dual)) = self.spaces.get(space) else {
                    return Err(r(
                        RefusalKind::UnknownSpace,
                        format!("group {}: space {space} is not declared", g.name),
                    ));
                };
                if let Some((other, _)) = self.space_group.get(space) {
                    return Err(r(
                        RefusalKind::SpaceInTwoGroups,
                        format!("space {space} in groups {other} and {}", g.name),
                    ));
                }
                self.space_group
                    .insert(space.clone(), (g.name.clone(), label.clone()));
                if let Some(n) = n {
                    let want = if label == "A" { n * n - 1 } else { n };
                    if *dim != Dim::Int(want) {
                        return Err(r(
                            RefusalKind::GroupDimension,
                            format!(
                                "group {}: space {space} ({label}) has dimension {dim:?}, expected {want}",
                                g.name
                            ),
                        ));
                    }
                }
                let want_dual = match label.as_str() {
                    "A" => Some(space.clone()),
                    "F" => spaces.get("Fbar").cloned(),
                    "Fbar" => spaces.get("F").cloned(),
                    _ => None,
                };
                if let Some(want_dual) = want_dual
                    && dual != &want_dual
                {
                    return Err(r(
                        RefusalKind::GroupDimension,
                        format!(
                            "group {}: space {space} ({label}) has dual {dual}, expected {want_dual}",
                            g.name
                        ),
                    ));
                }
            }
            if g.kind != GroupKind::U1 && spaces.contains_key("F") != spaces.contains_key("Fbar") {
                return Err(r(
                    RefusalKind::GroupSpaceLabel,
                    format!("group {}: F and Fbar are declared together", g.name),
                ));
            }
        }
        if self.on("groups") {
            for sp in &self.b.index_spaces {
                if !self.space_group.contains_key(&sp.name) {
                    return Err(r(
                        RefusalKind::SpaceOutsideGroups,
                        format!(
                            "index space {}: in no group of a model that declares groups",
                            sp.name
                        ),
                    ));
                }
            }
        }
        Ok(())
    }

    /// A group of kind `flavour`: its labels are field labels in pairs `X`,
    /// `Xbar` (never the gauge labels `A`, `F`, `Fbar`); the space of `Xbar`
    /// is the dual of the space of `X` and another space; any dimension
    /// (symbolic included); no `n`, no `heads`. Its tensors may span its
    /// spaces; one that also has a slot in another group is
    /// `TensorInTwoGroups` as for every group.
    fn check_flavour_group(
        &self,
        g: &super::schema::Group,
        spaces: &BTreeMap<String, String>,
    ) -> Result<(), Refusal> {
        if g.n.is_some() {
            return Err(r(
                RefusalKind::GroupN,
                format!("group {}: a flavour group has no n", g.name),
            ));
        }
        if g.heads.is_some() {
            return Err(r(
                RefusalKind::GroupHead,
                format!("group {}: a flavour group has no heads", g.name),
            ));
        }
        let mut pairs = Vec::new();
        for (label, space) in spaces {
            let barred = label.strip_suffix("bar").filter(|stem| !stem.is_empty());
            let bad_form = barred.is_some_and(|stem| stem.ends_with("bar"));
            if matches!(label.as_str(), "A" | "F" | "Fbar") || bad_form {
                return Err(r(
                    RefusalKind::GroupSpaceLabel,
                    format!(
                        "group {}: space label {label} (a flavour group's labels are X and Xbar, X a field label, never A, F, Fbar)",
                        g.name
                    ),
                ));
            }
            let partner = barred.map_or_else(|| format!("{label}bar"), str::to_owned);
            if !spaces.contains_key(&partner) {
                return Err(r(
                    RefusalKind::GroupSpaceLabel,
                    format!("group {}: label {label} without its pair {partner}", g.name),
                ));
            }
            if !self.spaces.contains_key(space) {
                return Err(r(
                    RefusalKind::UnknownSpace,
                    format!("group {}: space {space} is not declared", g.name),
                ));
            }
            if barred.is_none() {
                pairs.push((label, space, &spaces[&partner]));
            }
        }
        for (label, space, pair) in pairs {
            if space == pair || self.dual(space) != pair || self.dual(pair) != space {
                return Err(r(
                    RefusalKind::FlavourPair,
                    format!(
                        "group {}: label {label}: space {space} has dual {}, its pair {label}bar is {pair} (dual {})",
                        g.name,
                        self.dual(space),
                        self.dual(pair)
                    ),
                ));
            }
        }
        Ok(())
    }

    fn tensor(&self, name: &str) -> Option<&'a super::Tensor> {
        self.b.tensors.iter().find(|t| t.name == name)
    }

    fn check_tensors(&mut self) -> Result<(), Refusal> {
        let mut names = BTreeSet::new();
        for t in &self.b.tensors {
            let ctx = format!("tensor {}", t.name);
            if !names.insert(t.name.clone()) {
                return Err(r(RefusalKind::DuplicateName, ctx));
            }
            for s in &t.slots {
                if !self.spaces.contains_key(s) {
                    return Err(r(
                        RefusalKind::UnknownSpace,
                        format!("{ctx}: slot space {s} is not declared"),
                    ));
                }
            }
            if self.on("tensors_symmetry") {
                let mut used = BTreeSet::new();
                for subset in t.symmetric.iter().chain(&t.antisymmetric) {
                    if subset.len() < 2 {
                        return Err(r(
                            RefusalKind::SymmetrySubset,
                            format!("{ctx}: a symmetry subset of fewer than two slots"),
                        ));
                    }
                    for &i in subset {
                        if i >= t.slots.len() {
                            return Err(r(
                                RefusalKind::SymmetryRange,
                                format!("{ctx}: slot {i} out of range"),
                            ));
                        }
                        if !used.insert(i) {
                            return Err(r(
                                RefusalKind::SymmetryOverlap,
                                format!("{ctx}: slot {i} in two symmetry subsets"),
                            ));
                        }
                    }
                    let first = &t.slots[subset[0]];
                    if subset.iter().any(|&i| &t.slots[i] != first) {
                        return Err(r(
                            RefusalKind::SymmetrySubset,
                            format!("{ctx}: a symmetry subset across different spaces"),
                        ));
                    }
                }
            }
            if let Some(orders) = &t.orders {
                let mut seen = BTreeSet::new();
                for (o, k) in orders {
                    if !self.f2.order_kinds.contains_key(o) {
                        return Err(r(
                            RefusalKind::UnknownOrder,
                            format!("{ctx}: order {o} is not one of format 2's"),
                        ));
                    }
                    if self.f2.order_kinds.get(o).map(String::as_str) != Some("coupling") {
                        return Err(r(
                            RefusalKind::UnknownOrder,
                            format!(
                                "{ctx}: order {o} of kind {:?} on a tensor (a tensor carries physical orders, kind coupling, only)",
                                self.f2.order_kinds[o]
                            ),
                        ));
                    }
                    if *k < 1 || !seen.insert(o) {
                        return Err(r(
                            RefusalKind::OrderPower,
                            format!("{ctx}: order {o} power {k} (positive, once)"),
                        ));
                    }
                }
            }
            if let Some(g) = &t.group {
                let group = self
                    .b
                    .groups
                    .iter()
                    .flatten()
                    .find(|x| &x.name == g)
                    .ok_or_else(|| {
                        r(
                            RefusalKind::TensorGroup,
                            format!("{ctx}: group {g} is not declared"),
                        )
                    })?;
                if group.native && self.on("native") {
                    return Err(r(
                        RefusalKind::NativeTensor,
                        format!("{ctx}: a declared tensor on native group {g}"),
                    ));
                }
                if self.on("groups") {
                    for s in &t.slots {
                        if self.space_group.get(s).map(|x| &x.0) != Some(g) {
                            return Err(r(
                                RefusalKind::TensorGroup,
                                format!("{ctx}: slot space {s} is not a space of its group {g}"),
                            ));
                        }
                    }
                }
            }
            if self.b.groups.is_some() && self.on("groups") {
                let gs: BTreeSet<&String> = t
                    .slots
                    .iter()
                    .filter_map(|s| self.space_group.get(s).map(|x| &x.0))
                    .collect();
                if gs.len() > 1 {
                    return Err(r(
                        RefusalKind::TensorInTwoGroups,
                        format!("{ctx}: slots in groups {gs:?}"),
                    ));
                }
            }
        }
        // conjugation, structure
        for t in &self.b.tensors {
            let Some(c) = &t.conjugate else { continue };
            let ctx = format!("tensor {}: conjugate", t.name);
            let target = self.tensor(&c.tensor).ok_or_else(|| {
                r(
                    RefusalKind::ConjugateTarget,
                    format!("{ctx}: target {} does not exist", c.tensor),
                )
            })?;
            if c.perm.len() != t.slots.len() || target.slots.len() != t.slots.len() {
                return Err(r(
                    RefusalKind::ConjugatePerm,
                    format!(
                        "{ctx}: perm of length {}, slots {} and {}",
                        c.perm.len(),
                        t.slots.len(),
                        target.slots.len()
                    ),
                ));
            }
            if !rank_of_perm(&c.perm) {
                return Err(r(
                    RefusalKind::ConjugatePerm,
                    format!("{ctx}: perm {:?} is not a bijection", c.perm),
                ));
            }
            if self.on("conjugate_dual_slot") {
                for (i, &p) in c.perm.iter().enumerate() {
                    if self.dual(&t.slots[i]) != target.slots[p] {
                        return Err(r(
                            RefusalKind::ConjugateSlot,
                            format!(
                                "{ctx}: slot {i} ({}) is not dual to {}'s slot {p} ({})",
                                t.slots[i], target.name, target.slots[p]
                            ),
                        ));
                    }
                }
            }
            if target.name == t.name {
                let involution = c.perm.iter().enumerate().all(|(i, &p)| c.perm[p] == i);
                if !involution || !c.factor.norm2().is_one() {
                    return Err(r(
                        RefusalKind::ConjugateSelf,
                        format!(
                            "{ctx}: its own conjugate needs perm an involution and |factor| = 1 (perm {:?}, factor {})",
                            c.perm, c.factor
                        ),
                    ));
                }
            }
            self.conj.insert(
                t.name.clone(),
                (c.tensor.clone(), c.perm.clone(), c.factor.clone(), true),
            );
        }
        // the reverse relations: derived where one side is declared, checked where both are
        let declared: Vec<(String, String, Vec<usize>, Qi)> = self
            .conj
            .iter()
            .map(|(t, (u, p, f, _))| (t.clone(), u.clone(), p.clone(), f.clone()))
            .collect();
        for (t, u, perm, f) in declared {
            if t == u {
                continue;
            }
            let mut inv = vec![0; perm.len()];
            for (i, &p) in perm.iter().enumerate() {
                inv[p] = i;
            }
            let rf = f.conj().inv().ok_or_else(|| {
                r(
                    RefusalKind::ConjugateSelf,
                    format!("tensor {t}: conjugate factor 0"),
                )
            })?;
            match self.conj.get(&u) {
                None => {
                    self.conj.insert(u.clone(), (t.clone(), inv, rf, false));
                }
                Some((back, bperm, bf, _)) => {
                    if self.on("conjugate_reciprocal") && (back != &t || bperm != &inv || bf != &rf)
                    {
                        return Err(r(
                            RefusalKind::ConjugateNotReciprocal,
                            format!(
                                "tensors {t} and {u}: {u} declares ({back}, {bperm:?}, {bf}), the reverse of {t}'s is ({t}, {inv:?}, {rf})"
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn check_particles(&mut self) -> Result<(), Refusal> {
        let b = self.b;
        for name in b.particles.keys() {
            if !self.f2.particles.contains_key(name) {
                return Err(r(
                    RefusalKind::UnknownParticle,
                    format!("particles.{name}: not a format-2 particle"),
                ));
            }
        }
        for (name, e) in &b.particles {
            for s in &e.slots {
                if !self.spaces.contains_key(s) {
                    return Err(r(
                        RefusalKind::UnknownSpace,
                        format!("particles.{name}: slot space {s} is not declared"),
                    ));
                }
            }
            if let Some(t) = &e.source_of
                && !self.f2.particles.contains_key(t)
            {
                return Err(r(
                    RefusalKind::SourceTarget,
                    format!("particles.{name}: source_of {t} is not a format-2 particle"),
                ));
            }
        }
        // coverage and derivation
        let names: Vec<String> = self.f2.particles.keys().cloned().collect();
        for name in &names {
            let anti = self.f2.particles[name].antiname.clone();
            if !self.f2.particles.contains_key(&anti) {
                return Err(r(
                    RefusalKind::Format2,
                    format!("particle {name}: antiparticle {anti} is not a particle"),
                ));
            }
            let own = b.particles.get(name);
            let partner = b.particles.get(&anti);
            let entry = match (own, partner) {
                (Some(e), _) => Some((
                    e.slots.clone(),
                    e.chirality,
                    e.source_of.clone(),
                    e.mass_dimension.clone(),
                    true,
                )),
                (None, Some(p)) => Some((
                    p.slots.iter().map(|s| self.dual(s).to_owned()).collect(),
                    p.chirality,
                    p.source_of.as_ref().map(|t| {
                        self.f2
                            .particles
                            .get(t)
                            .map_or(t.clone(), |x| x.antiname.clone())
                    }),
                    p.mass_dimension.clone(),
                    false,
                )),
                (None, None) => None,
            };
            let Some((slots, chirality, source_of, mass_dimension, written)) = entry else {
                if self.on("particles_coverage") {
                    return Err(r(
                        RefusalKind::ParticleUncovered,
                        format!(
                            "format-2 particle {name}: covered neither by its own entry nor by its partner {anti}'s"
                        ),
                    ));
                }
                continue;
            };
            let p = self.f2.particles.get_mut(name).expect("listed");
            p.slots = slots;
            p.chirality = chirality;
            p.source_of = source_of;
            p.mass_dimension = mass_dimension;
            p.written = written;
        }
        // both members written: they agree
        if self.on("particles_partner") {
            for (name, e) in &b.particles {
                let anti = &self.f2.particles[name].antiname;
                if anti == name {
                    for s in &e.slots {
                        if self.dual(s) != s {
                            return Err(r(
                                RefusalKind::SelfConjugateSlot,
                                format!(
                                    "particles.{name}: a self-conjugate particle with the slot {s}, not self-dual"
                                ),
                            ));
                        }
                    }
                    continue;
                }
                let Some(p) = b.particles.get(anti) else {
                    continue;
                };
                let duals: Vec<&str> = e.slots.iter().map(|s| self.dual(s)).collect();
                if duals != p.slots.iter().map(String::as_str).collect::<Vec<_>>() {
                    return Err(r(
                        RefusalKind::PartnerSlots,
                        format!(
                            "particles.{name} and particles.{anti}: slots {:?} and {:?} are not duals",
                            e.slots, p.slots
                        ),
                    ));
                }
                if e.chirality.is_some() && p.chirality.is_some() && e.chirality != p.chirality {
                    return Err(r(
                        RefusalKind::PartnerChirality,
                        format!(
                            "particles.{name} ({:?}) and particles.{anti} ({:?}): a pair carries the SAME chirality tag",
                            e.chirality, p.chirality
                        ),
                    ));
                }
                let conj_target = e.source_of.as_ref().map(|t| {
                    self.f2
                        .particles
                        .get(t)
                        .map_or(t.clone(), |x| x.antiname.clone())
                });
                if conj_target != p.source_of {
                    return Err(r(
                        RefusalKind::PartnerSource,
                        format!(
                            "particles.{name} (source of {:?}) and particles.{anti} (source of {:?}): the source of a field against the source of its conjugate",
                            e.source_of, p.source_of
                        ),
                    ));
                }
            }
        }
        // a source's slots are the duals of its target's
        if self.on("sources") {
            for (name, p) in &self.f2.particles {
                let Some(t) = &p.source_of else { continue };
                let target = &self.f2.particles[t];
                let duals: Vec<&str> = target.slots.iter().map(|s| self.dual(s)).collect();
                if duals != p.slots.iter().map(String::as_str).collect::<Vec<_>>() {
                    return Err(r(
                        RefusalKind::SourceSlots,
                        format!(
                            "particle {name}: source of {t}, slots {:?} are not the duals of {:?}",
                            p.slots, target.slots
                        ),
                    ));
                }
            }
        }
        Ok(())
    }

    pub(crate) fn charge(&self, g: &super::Grading, particle: &str) -> Rational {
        if let Some(q) = g.charges.get(particle) {
            return q.clone();
        }
        let anti = &self.f2.particles[particle].antiname;
        g.charges
            .get(anti)
            .map_or_else(Rational::zero, |q| -q.clone())
    }

    fn check_gradings(&self) -> Result<(), Refusal> {
        let mut names = BTreeSet::new();
        for g in &self.b.gradings {
            let ctx = format!("grading {}", g.name);
            if !names.insert(&g.name) {
                return Err(r(RefusalKind::DuplicateName, ctx));
            }
            if !self.on("gradings") {
                continue;
            }
            if g.modulus.is_some_and(|m| m < 2) {
                return Err(r(
                    RefusalKind::GradingModulus,
                    format!("{ctx}: modulus {:?} (an integer >= 2, or null)", g.modulus),
                ));
            }
            for (p, q) in &g.charges {
                if !self.f2.particles.contains_key(p) {
                    return Err(r(
                        RefusalKind::UnknownParticle,
                        format!("{ctx}: charge of {p}, not a format-2 particle"),
                    ));
                }
                if g.modulus.is_some() && !q.is_integer() {
                    return Err(r(
                        RefusalKind::GradingCharge,
                        format!("{ctx}: charge {q} of {p} is not an integer (a modulus is given)"),
                    ));
                }
                let anti = &self.f2.particles[p].antiname;
                let partner = if anti == p {
                    Some(q.clone())
                } else {
                    g.charges.get(anti).cloned()
                };
                if let Some(qa) = partner
                    && !mod_eq(&(-q.clone()), &qa, g.modulus)
                {
                    return Err(r(
                        RefusalKind::PartnerCharge,
                        format!(
                            "{ctx}: {p} has {q} and its partner {anti} has {qa}: not opposite"
                        ),
                    ));
                }
            }
        }
        if self.on("grading_conservation") {
            for g in &self.b.gradings {
                for rule in &self.f2.rules {
                    let mut sum = Rational::zero();
                    for p in &rule.particles {
                        sum = &sum + &self.charge(g, p);
                    }
                    if !mod_eq(&sum, &Rational::zero(), g.modulus) {
                        return Err(r(
                            RefusalKind::GradingConservation,
                            format!(
                                "rule {}: grading {} not conserved (sum of charges {sum}{})",
                                rule.name,
                                g.name,
                                g.modulus.map_or(String::new(), |m| format!(" mod {m}"))
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn check_native(&self) -> Result<(), Refusal> {
        if !self.on("native") {
            return Ok(());
        }
        let native = !self.native_groups.is_empty();
        if self.f2.native_colour && !native {
            return Err(r(
                RefusalKind::NativeColourMissing,
                "format 2's gauge_groups keep native colour, the block has no group with native: true",
            ));
        }
        if native && !self.f2.native_colour {
            return Err(r(
                RefusalKind::NativeColourMissing,
                "the block's native group has no native colour group in format 2's gauge_groups",
            ));
        }
        for (name, p) in &self.f2.particles {
            if p.color != 1 && !native {
                return Err(r(
                    RefusalKind::NativeColourMissing,
                    format!(
                        "particle {name}: colour {} without a native group (colour declared: every particle has colour 1)",
                        p.color
                    ),
                ));
            }
        }
        Ok(())
    }

    /// Resolves `leg(k[, n])` at a slot of space `space` of rule `legs`.
    fn resolve_leg(
        &self,
        legs: &[String],
        leg: u32,
        nth: Option<u32>,
        space: &str,
        ctx: &str,
    ) -> Result<OpenLabel, Refusal> {
        if leg == 0 || leg as usize > legs.len() {
            return Err(r(
                RefusalKind::LegNumber,
                format!("{ctx}: leg({leg}) of a rule with {} legs", legs.len()),
            ));
        }
        let slots = &self.f2.particles[&legs[leg as usize - 1]].slots;
        let candidates: Vec<usize> = if self.on("slot_space") {
            slots
                .iter()
                .enumerate()
                .filter(|(_, s)| *s == space)
                .map(|(k, _)| k)
                .collect()
        } else {
            (0..slots.len()).collect()
        };
        let pick = match nth {
            None => match candidates.len() {
                1 => candidates[0],
                0 => {
                    return Err(r(
                        RefusalKind::LegSlot,
                        format!(
                            "{ctx}: leg({leg}) ({}) has no slot in {space} (its slots {slots:?})",
                            legs[leg as usize - 1]
                        ),
                    ));
                }
                _ => {
                    return Err(r(
                        RefusalKind::AmbiguousLeg,
                        format!(
                            "{ctx}: leg({leg}) has {} slots in {space}: write leg({leg}, n)",
                            candidates.len()
                        ),
                    ));
                }
            },
            Some(n) => *candidates.get(n as usize - 1).ok_or_else(|| {
                r(
                    RefusalKind::LegSlot,
                    format!(
                        "{ctx}: leg({leg},{n}): leg {leg} has {} slots in {space}",
                        candidates.len()
                    ),
                )
            })?,
        };
        Ok(OpenLabel {
            leg,
            slot: pick as u32,
        })
    }

    /// The explicit product of one term of a row of rule `legs`: open labels
    /// resolved; every grammar check of 2.2 on the product.
    pub(crate) fn explicit_term(
        &self,
        legs: &[String],
        term: &Term,
        ctx: &str,
    ) -> Result<ExplicitTerm, Refusal> {
        let mut factors = Vec::with_capacity(term.factors.len());
        let mut sums: BTreeMap<u32, Vec<String>> = BTreeMap::new();
        let mut used: BTreeMap<OpenLabel, u32> = BTreeMap::new();
        for f in &term.factors {
            let slot_spaces: Vec<String> = match &f.head {
                Head::Tensor(name) => {
                    let t = self.tensor(name).ok_or_else(|| {
                        r(
                            RefusalKind::UnknownTensor,
                            format!("{ctx}: {name} is not a declared tensor"),
                        )
                    })?;
                    t.slots.clone()
                }
                Head::Delta(space) => {
                    if !self.spaces.contains_key(space) {
                        return Err(r(
                            RefusalKind::DeltaSpace,
                            format!("{ctx}: delta[{space}]: not a declared space"),
                        ));
                    }
                    vec![space.clone(), self.dual(space).to_owned()]
                }
            };
            if f.args.len() != slot_spaces.len() {
                return Err(r(
                    RefusalKind::Arity,
                    format!(
                        "{ctx}: {f} has {} arguments, {} slots",
                        f.args.len(),
                        slot_spaces.len()
                    ),
                ));
            }
            let mut args = Vec::with_capacity(f.args.len());
            for (a, space) in f.args.iter().zip(&slot_spaces) {
                match *a {
                    Arg::Leg { leg, nth } => {
                        let o = self.resolve_leg(legs, leg, nth, space, &format!("{ctx}: {f}"))?;
                        *used.entry(o).or_insert(0) += 1;
                        args.push(Label::Open(o));
                    }
                    Arg::Sum(n) => {
                        sums.entry(n).or_default().push(space.clone());
                        args.push(Label::Summed(n));
                    }
                }
            }
            factors.push(ExplicitFactor {
                head: f.head.clone(),
                args,
            });
        }
        if self.on("summed_labels") {
            for (n, spaces) in &sums {
                if spaces.len() != 2 {
                    return Err(r(
                        RefusalKind::SummedLabelUse,
                        format!(
                            "{ctx}: sum({n}) used {} times in a product (exactly twice)",
                            spaces.len()
                        ),
                    ));
                }
                if self.dual(&spaces[0]) != spaces[1] {
                    return Err(r(
                        RefusalKind::SummedLabelNotDual,
                        format!(
                            "{ctx}: sum({n}) on {} and {}, not dual",
                            spaces[0], spaces[1]
                        ),
                    ));
                }
            }
        }
        if self.on("slot_use") {
            for (k, leg) in legs.iter().enumerate() {
                let nslots = self.f2.particles[leg].slots.len();
                for slot in 0..nslots {
                    let o = OpenLabel {
                        leg: k as u32 + 1,
                        slot: slot as u32,
                    };
                    let count = used.get(&o).copied().unwrap_or(0);
                    if count != 1 {
                        return Err(r(
                            RefusalKind::SlotUse,
                            format!(
                                "{ctx}: slot {slot} ({}) of leg {} ({leg}) used {count} times in a product (exactly once)",
                                self.f2.particles[leg].slots[slot],
                                k + 1
                            ),
                        ));
                    }
                }
            }
        }
        Ok(ExplicitTerm {
            coef: term.coef.clone(),
            params: term.params.clone(),
            dims: DimFactor::default(),
            factors,
        })
    }

    pub(crate) fn explicit_row(
        &self,
        legs: &[String],
        net: &Network,
        ctx: &str,
    ) -> Result<ExplicitNetwork, Refusal> {
        Ok(ExplicitNetwork {
            terms: net
                .terms
                .iter()
                .map(|t| self.explicit_term(legs, t, ctx))
                .collect::<Result<_, _>>()?,
        })
    }

    fn rule_has_slots(&self, rule: &F2Rule) -> bool {
        rule.particles
            .iter()
            .any(|p| !self.f2.particles[p].slots.is_empty())
    }

    /// The spaces of the groups of kind `flavour`.
    fn flavour_space_names(&self) -> BTreeSet<&'a str> {
        self.b
            .groups
            .iter()
            .flatten()
            .filter(|g| g.kind == GroupKind::Flavour)
            .flat_map(|g| g.spaces.iter().flatten().map(|(_, s)| s.as_str()))
            .collect()
    }

    /// The dimension symbols of the flavour spaces (`N_g`).
    fn flavour_symbols(&self) -> BTreeSet<String> {
        self.flavour_space_names()
            .into_iter()
            .filter_map(|s| match self.spaces.get(s) {
                Some((Dim::Symbol(x), _)) => Some(x.clone()),
                _ => None,
            })
            .collect()
    }

    /// Whether the entry of a rule whose legs carry no slot is a CLOSED flavour network: every row parses
    /// with the rule's legs, every term has a factor, and every factor is a tensor or delta whose slots all
    /// lie in flavour spaces, on summed labels only (a closed flavour trace,
    /// `y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(1))`). Everything else keeps `RuleEntryWithoutSlots`.
    fn closed_flavour_entry(&self, rule: &F2Rule, entry: Option<&RuleEntry>) -> bool {
        let Some(entry) = entry else { return false };
        let flavour = self.flavour_space_names();
        if flavour.is_empty() || entry.rows.is_empty() {
            return false;
        }
        entry.rows.iter().all(|row| {
            let Ok(x) = self.explicit_row(&rule.particles, &row.network, &rule.name) else {
                return false;
            };
            !x.terms.is_empty()
                && x.terms.iter().all(|t| {
                    !t.factors.is_empty()
                        && t.factors.iter().all(|f| {
                            let in_flavour = match &f.head {
                                Head::Delta(s) => flavour.contains(s.as_str()),
                                Head::Tensor(name) => self.decl.tensors.get(name).is_some_and(
                                    |(slots, _)| slots.iter().all(|s| flavour.contains(s.as_str())),
                                ),
                            };
                            in_flavour && f.args.iter().all(|a| matches!(a, Label::Summed(_)))
                        })
                })
        })
    }

    fn check_rules(&mut self) -> Result<(), Refusal> {
        let by_name: BTreeMap<&str, &F2Rule> =
            self.f2.rules.iter().map(|r| (r.name.as_str(), r)).collect();
        for name in self.b.rules.keys() {
            if !by_name.contains_key(name.as_str()) {
                return Err(r(
                    RefusalKind::UnknownRule,
                    format!("rules.{name}: not a format-2 rule"),
                ));
            }
        }
        let native = !self.native_groups.is_empty();
        let mut labels: BTreeMap<u64, String> = BTreeMap::new();
        let mut largest_tie = 0usize;
        for rule in &self.f2.rules {
            let entry = self.b.rules.get(&rule.name);
            let has_slots = self.rule_has_slots(rule);
            if self.on("rules_coverage") {
                match (entry.is_some(), has_slots) {
                    (false, true) => {
                        return Err(r(
                            RefusalKind::MissingRuleEntry,
                            format!(
                                "rule {}: legs with declared slots and no index_model.rules entry",
                                rule.name
                            ),
                        ));
                    }
                    (true, false) if !self.closed_flavour_entry(rule, entry) => {
                        return Err(r(
                            RefusalKind::RuleEntryWithoutSlots,
                            format!(
                                "rules.{}: an entry for a rule whose legs carry no slot (admitted only as a closed flavour network)",
                                rule.name
                            ),
                        ));
                    }
                    _ => {}
                }
            }
            // the coupling matrix
            let ncol = rule.lorentz_structures.len();
            if rule.couplings.len() != rule.color_structures.len()
                || rule.couplings.iter().any(|row| row.len() != ncol)
            {
                return Err(r(
                    RefusalKind::CouplingShape,
                    format!(
                        "rule {}: couplings are not {} x {}",
                        rule.name,
                        rule.color_structures.len(),
                        ncol
                    ),
                ));
            }
            for c in rule.couplings.iter().flatten().flatten() {
                if !self.f2.coupling_orders.contains_key(c) {
                    return Err(r(
                        RefusalKind::UnknownCoupling,
                        format!("rule {}: coupling {c} is not declared", rule.name),
                    ));
                }
            }
            // colour structures
            let forms: Vec<ColourForm> = rule
                .color_structures
                .iter()
                .map(|c| classify_colour(c))
                .collect();
            if self.on("colour_structures") {
                for (c, form) in rule.color_structures.iter().zip(&forms) {
                    let bad = |kind, why: &str| {
                        r(
                            kind,
                            format!("rule {}: colour structure {c:?}: {why}", rule.name),
                        )
                    };
                    match form {
                        ColourForm::Carrier1 => {
                            return Err(bad(
                                RefusalKind::LabelRowCarrier1,
                                "carrier 1's label row; only carrier 2's \"lab(<id>)\" is admitted",
                            ));
                        }
                        ColourForm::LabelledNative => {
                            return Err(bad(
                                RefusalKind::LabelledNativeColour,
                                "a label row times a native colour structure (2.2)",
                            ));
                        }
                        ColourForm::Native if !native => {
                            return Err(bad(
                                RefusalKind::ColourStructure,
                                "a UFO colour head in a model without a native group",
                            ));
                        }
                        ColourForm::Other(why) => {
                            return Err(bad(RefusalKind::ColourStructure, why));
                        }
                        ColourForm::Label(_) if entry.is_none() => {
                            return Err(bad(
                                RefusalKind::LabelRowMismatch,
                                "a label row of a rule without index_model.rules entry",
                            ));
                        }
                        _ => {}
                    }
                }
            }
            let Some(entry) = entry else { continue };
            let ctx = format!("rules.{}", rule.name);
            if self.on("labels") {
                if entry.rank == 0 || entry.rank as usize != entry.rows.len() {
                    return Err(r(
                        RefusalKind::RankRows,
                        format!(
                            "{ctx}: rank {} with {} rows (rank = the number of rows written)",
                            entry.rank,
                            entry.rows.len()
                        ),
                    ));
                }
                for (k, row) in entry.rows.iter().enumerate() {
                    if row.label.is_none() != (entry.rank == 1) {
                        return Err(r(
                            RefusalKind::LabelRank,
                            format!(
                                "{ctx}: row {k}: label {:?} with rank {} (null iff rank 1)",
                                row.label, entry.rank
                            ),
                        ));
                    }
                    if let Some(l) = row.label
                        && let Some(other) = labels.insert(l, rule.name.clone())
                    {
                        return Err(r(
                            RefusalKind::LabelDuplicate,
                            format!(
                                "{ctx}: label {l} already used by rule {other} (unique in the model)"
                            ),
                        ));
                    }
                }
            }
            if self.on("colour_structures") {
                if entry.rank == 1 {
                    let ok = match forms.as_slice() {
                        [ColourForm::One] => true,
                        f if native
                            && !f.is_empty()
                            && f.iter().all(|x| *x == ColourForm::Native) =>
                        {
                            true
                        }
                        _ => false,
                    };
                    if !ok {
                        return Err(r(
                            RefusalKind::LabelRowMismatch,
                            format!(
                                "{ctx}: rank 1, colour structures {:?} (one \"1\", or native UFO colour structures)",
                                rule.color_structures
                            ),
                        ));
                    }
                } else {
                    let want: Vec<String> = entry
                        .rows
                        .iter()
                        .map(|row| format!("lab({})", row.label.unwrap_or(0)))
                        .collect();
                    if rule.color_structures != want {
                        return Err(r(
                            RefusalKind::LabelRowMismatch,
                            format!(
                                "{ctx}: colour structures {:?}, the authority index_model.rules gives {want:?}",
                                rule.color_structures
                            ),
                        ));
                    }
                }
            }
            for (k, row) in rule.couplings.iter().enumerate() {
                if row.iter().all(Option::is_none) {
                    return Err(r(
                        RefusalKind::EmptyCouplingRow,
                        format!("{ctx}: coupling row {k} is empty"),
                    ));
                }
            }
            for c in 0..ncol {
                if rule.couplings.iter().all(|row| row[c].is_none()) {
                    return Err(r(
                        RefusalKind::EmptyCouplingColumn,
                        format!(
                            "{ctx}: Lorentz column {c} ({}) has no coupling",
                            rule.lorentz_structures[c]
                        ),
                    ));
                }
            }
            // rows: grammar checks, parameters, zero rows
            for (k, row) in entry.rows.iter().enumerate() {
                let rctx = format!("{ctx}, row {k}");
                let x = self.explicit_row(&rule.particles, &row.network, &rctx)?;
                for t in &row.network.terms {
                    for p in t.params.keys() {
                        if self.on("row_parameters") {
                            if !self.f2.parameters.contains(p) {
                                return Err(r(
                                    RefusalKind::UnknownParameter,
                                    format!("{rctx}: parameter {p} is not a format-2 parameter"),
                                ));
                            }
                            if !self
                                .b
                                .parameter_orders
                                .as_ref()
                                .is_some_and(|m| m.contains_key(p))
                            {
                                return Err(r(
                                    RefusalKind::RowParameter,
                                    format!(
                                        "{rctx}: row parameter {p} has no index_model.parameter_orders entry"
                                    ),
                                ));
                            }
                        }
                    }
                }
                if self.b.groups.is_some() && self.on("p10") {
                    for t in &x.terms {
                        self.group_split(t, &rctx)?;
                    }
                }
                let (c, ties) = canon::canonical_with_ties(&self.decl, &x)
                    .map_err(|e| Refusal::new(e.kind, format!("{rctx}: {}", e.context)))?;
                largest_tie = largest_tie.max(ties);
                if rule.loop_order >= 1 && self.on("closed_generation_delta") {
                    let symbols = self.flavour_symbols();
                    if let Some(t) = c
                        .terms
                        .iter()
                        .find(|t| t.dims.symbols.keys().any(|s| symbols.contains(s)))
                    {
                        return Err(r(
                            RefusalKind::ClosedGenerationDelta,
                            format!(
                                "{rctx}: a closed generation delta loop (dimension factor {:?}) in a rule of loop order {}; N_g lives in the couplings",
                                t.dims.symbols, rule.loop_order
                            ),
                        ));
                    }
                }
                if !has_slots
                    && self.on("rules_coverage")
                    && c.terms.iter().any(|t| {
                        !t.factors
                            .iter()
                            .any(|f| matches!(f.head, Head::Tensor(_)))
                    })
                {
                    return Err(r(
                        RefusalKind::RuleEntryWithoutSlots,
                        format!(
                            "{rctx}: a term of a slot-free rule's entry holds no flavour tensor (an empty trace is N_g, a coupling)"
                        ),
                    ));
                }
                if c.terms.is_empty() && self.on("zero_row") {
                    return Err(r(
                        RefusalKind::ZeroRow,
                        format!("{rctx}: the network is zero (its canonical form has no term)"),
                    ));
                }
            }
        }
        if let Some(po) = &self.b.parameter_orders {
            for (p, orders) in po {
                if !self.f2.parameters.contains(p) {
                    return Err(r(
                        RefusalKind::UnknownParameter,
                        format!("parameter_orders.{p}: not a format-2 parameter"),
                    ));
                }
                for (o, k) in orders {
                    if !self.f2.order_kinds.contains_key(o) {
                        return Err(r(
                            RefusalKind::UnknownOrder,
                            format!("parameter_orders.{p}: order {o} is not one of format 2's"),
                        ));
                    }
                    if *k < 1 {
                        return Err(r(
                            RefusalKind::OrderPower,
                            format!("parameter_orders.{p}: order {o} power {k}"),
                        ));
                    }
                }
            }
        }
        self.largest_tie = largest_tie;
        Ok(())
    }

    /// Every product splits into per-group factors.
    fn group_split(&self, t: &ExplicitTerm, ctx: &str) -> Result<(), Refusal> {
        let mut label_group: BTreeMap<u32, String> = BTreeMap::new();
        for f in &t.factors {
            let spaces: Vec<String> = match &f.head {
                Head::Tensor(name) => self
                    .tensor(name)
                    .map(|x| x.slots.clone())
                    .unwrap_or_default(),
                Head::Delta(s) => vec![s.clone(), self.dual(s).to_owned()],
            };
            let groups: BTreeSet<&String> = spaces
                .iter()
                .filter_map(|s| self.space_group.get(s).map(|x| &x.0))
                .collect();
            if groups.len() != 1 {
                return Err(r(
                    RefusalKind::GroupSplit,
                    format!("{ctx}: factor {f} lies in groups {groups:?} (one group each)"),
                ));
            }
            let g = groups.into_iter().next().expect("one").clone();
            for a in &f.args {
                if let Label::Summed(n) = a
                    && let Some(other) = label_group.insert(*n, g.clone())
                    && other != g
                {
                    return Err(r(
                        RefusalKind::GroupSplit,
                        format!("{ctx}: summed label {n} joins groups {other} and {g}"),
                    ));
                }
            }
        }
        Ok(())
    }

    pub(crate) fn is_physical(&self, order: &str) -> bool {
        match self.f2.order_kinds.get(order).map(String::as_str) {
            Some("coupling") => true,
            Some("source") => self.sw.source_physical,
            _ => false,
        }
    }

    fn split(&self, orders: &BTreeMap<String, i64>) -> OrderVector {
        let mut v = OrderVector::default();
        for (o, k) in orders {
            if *k == 0 {
                continue;
            }
            if self.is_physical(o) {
                v.physical.insert(o.clone(), *k);
            } else {
                v.bookkeeping.insert(o.clone(), *k);
            }
        }
        v
    }

    /// The physical orders of one product: its tensors' (orders on tensors)
    /// and its row parameters'.
    pub(crate) fn product_physical(&self, term: &Term) -> BTreeMap<String, i64> {
        let mut out = BTreeMap::new();
        let mut add = |orders: &[(String, i64)], times: i64| {
            for (o, k) in orders {
                if self.is_physical(o) {
                    *out.entry(o.clone()).or_insert(0) += k * times;
                }
            }
        };
        if self.orders_on_tensors {
            for f in &term.factors {
                if let Head::Tensor(name) = &f.head
                    && let Some(t) = self.tensor(name)
                    && let Some(o) = &t.orders
                {
                    add(o, 1);
                }
            }
        }
        if let Some(po) = &self.b.parameter_orders {
            for (p, k) in &term.params {
                if let Some(o) = po.get(p) {
                    add(o, i64::from(*k));
                }
            }
        }
        out
    }

    fn check_orders(&self) -> Result<(), Refusal> {
        for rule in &self.f2.rules {
            let cells: Vec<(usize, usize, &String)> = rule
                .couplings
                .iter()
                .enumerate()
                .flat_map(|(i, row)| {
                    row.iter()
                        .enumerate()
                        .filter_map(move |(j, c)| c.as_ref().map(|c| (i, j, c)))
                })
                .collect();
            let split: Vec<OrderVector> = cells
                .iter()
                .map(|(_, _, c)| self.split(&self.f2.coupling_orders[*c]))
                .collect();
            // check 2: the bookkeeping orders equal on all couplings
            if self.on("orders_check2") {
                for (k, v) in split.iter().enumerate() {
                    if v.bookkeeping != split[0].bookkeeping {
                        return Err(r(
                            RefusalKind::BookkeepingOrders,
                            format!(
                                "rule {}: coupling {} has bookkeeping orders {:?}, coupling {} {:?} (check 2)",
                                rule.name,
                                cells[k].2,
                                v.bookkeeping,
                                cells[0].2,
                                split[0].bookkeeping
                            ),
                        ));
                    }
                }
            }
            if !self.on("orders_check1") {
                continue;
            }
            // the rule's physical map: the largest power of each order over all couplings
            let mut map: BTreeMap<String, i64> = BTreeMap::new();
            for v in &split {
                for (o, k) in &v.physical {
                    let e = map.entry(o.clone()).or_insert(*k);
                    *e = (*e).max(*k);
                }
            }
            let entry = self.b.rules.get(&rule.name);
            let rows: Vec<Vec<&Term>> = match entry {
                Some(e) => e
                    .rows
                    .iter()
                    .map(|row| row.network.terms.iter().collect())
                    .collect(),
                None => Vec::new(),
            };
            let empty = Term {
                coef: Qi::one(),
                params: BTreeMap::new(),
                factors: Vec::new(),
            };
            for (k, (i, _, c)) in cells.iter().enumerate() {
                // the entry's row of this cell: its own row when the rows are label rows, else row 0
                let products: Vec<&Term> = match entry {
                    Some(e) if e.rank > 1 => rows[*i].clone(),
                    Some(_) => rows[0].clone(),
                    None => vec![&empty],
                };
                for t in products {
                    let mut phys = self.product_physical(t);
                    if self.orders_on_tensors {
                        // the writer copies the product's multidegree onto the cell's coupling
                        if split[k].physical != phys || phys != map {
                            return Err(r(
                                RefusalKind::PhysicalOrders,
                                format!(
                                    "rule {}: a product has physical orders {phys:?}, its coupling {c} {:?}, the rule {map:?} (check 1)",
                                    rule.name, split[k].physical
                                ),
                            ));
                        }
                    } else {
                        for (o, x) in &split[k].physical {
                            *phys.entry(o.clone()).or_insert(0) += x;
                        }
                        phys.retain(|_, x| *x != 0);
                        if phys != map {
                            return Err(r(
                                RefusalKind::PhysicalOrders,
                                format!(
                                    "rule {}: the cell of coupling {c} gives physical orders {phys:?}, the rule {map:?} (check 1)",
                                    rule.name
                                ),
                            ));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The field dimension of a particle (written, partner's, or 2.2's fallback).
    pub(crate) fn field_dimension(&self, name: &str, depth: u32) -> Result<Rational, Refusal> {
        let p = &self.f2.particles[name];
        if let Some(d) = &p.mass_dimension {
            return Ok(d.clone());
        }
        if let Some(t) = &p.source_of {
            if depth > 2 {
                return Err(r(
                    RefusalKind::NoFallbackDimension,
                    format!("particle {name}: a chain of sources"),
                ));
            }
            let dt = self.field_dimension(t, depth + 1)?;
            return Ok(&Rational::from(4) - &(&dt + &Rational::from(1)));
        }
        match p.spin {
            1 | 3 | -1 => Ok(Rational::from(1)),
            2 => Ok(Rational::new(3, 2)),
            s => Err(r(
                RefusalKind::NoFallbackDimension,
                format!(
                    "particle {name}: spin {s} has no fallback mass dimension (write particles.{name}.mass_dimension)"
                ),
            )),
        }
    }

    fn check_operators(&self) -> Result<(), Refusal> {
        let Some(ops) = &self.b.operators else {
            return Ok(());
        };
        for op in ops.keys() {
            if !self.f2.operators.contains(op) {
                return Err(r(
                    RefusalKind::UnknownOperator,
                    format!("operators.{op}: not a format-2 operator"),
                ));
            }
        }
        if !self.on("operators") {
            return Ok(());
        }
        for rule in &self.f2.rules {
            let Some(op) = rule.operator.as_ref() else {
                continue;
            };
            let Some(shift) = ops.get(op) else { continue };
            let ctx = format!("rule {} (operator {op})", rule.name);
            let ghost: i64 = rule
                .particles
                .iter()
                .map(|p| self.f2.particles[p].ghost_number)
                .sum();
            if ghost != shift.ghost_number {
                return Err(r(
                    RefusalKind::OperatorGhostNumber,
                    format!(
                        "{ctx}: ghost number {ghost}, the operator's {}",
                        shift.ghost_number
                    ),
                ));
            }
            let fermions = rule
                .particles
                .iter()
                .filter(|p| self.f2.particles[*p].fermionic)
                .count();
            let odd = fermions % 2 == 1;
            if odd != (shift.grassmann == super::Parity::Odd) {
                return Err(r(
                    RefusalKind::OperatorParity,
                    format!(
                        "{ctx}: {fermions} fermionic legs, the operator is {:?}",
                        shift.grassmann
                    ),
                ));
            }
            let mut fields = Rational::zero();
            for p in &rule.particles {
                fields = &fields + &self.field_dimension(p, 0)?;
            }
            let entry = self.b.rules.get(&rule.name);
            let row_dims: Vec<Rational> = match entry {
                None => vec![Rational::zero()],
                Some(e) => e
                    .rows
                    .iter()
                    .enumerate()
                    .map(|(k, row)| {
                        self.row_tensor_dimension(&row.network, &format!("{ctx}, row {k}"))
                    })
                    .collect::<Result<_, _>>()?,
            };
            for (i, crow) in rule.couplings.iter().enumerate() {
                for (j, c) in crow.iter().enumerate() {
                    if c.is_none() {
                        continue;
                    }
                    let td = match entry {
                        Some(e) if e.rank > 1 => &row_dims[i],
                        _ => &row_dims[0],
                    };
                    let l = &rule.lorentz_structures[j];
                    let deg = lorentz::momentum_degree(
                        &self.f2.lorentz[l],
                        &format!("{ctx}, Lorentz structure {l}"),
                    )?;
                    let total = &(&fields + td) + &Rational::from(i64::from(deg));
                    if total != shift.mass_dimension {
                        return Err(r(
                            RefusalKind::OperatorMassDimension,
                            format!(
                                "{ctx}: cell ({i}, {l}) has mass dimension {total} (fields {fields} + tensors {td} + momenta {deg}), the operator's {}",
                                shift.mass_dimension
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn row_tensor_dimension(&self, net: &Network, ctx: &str) -> Result<Rational, Refusal> {
        let mut dims: Option<Rational> = None;
        for t in &net.terms {
            let mut d = Rational::zero();
            for f in &t.factors {
                if let Head::Tensor(name) = &f.head
                    && let Some(x) = self.tensor(name).and_then(|x| x.mass_dimension.clone())
                {
                    d = &d + &x;
                }
            }
            match &dims {
                None => dims = Some(d),
                Some(prev) if *prev != d => {
                    return Err(r(
                        RefusalKind::MixedTensorDimensions,
                        format!("{ctx}: products of tensor dimensions {prev} and {d}"),
                    ));
                }
                _ => {}
            }
        }
        Ok(dims.unwrap_or_else(Rational::zero))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum ColourForm {
    One,
    Label(u64),
    Carrier1,
    Native,
    LabelledNative,
    Other(String),
}

/// UFO colour heads the generator's `lower_color` lowers (`T6`, `K6`, `K6Bar` refused).
const UFO_COLOUR_HEADS: &[&str] = &["T", "f", "d", "Identity", "Epsilon", "EpsilonBar"];

fn classify_colour(c: &str) -> ColourForm {
    let t = c.trim();
    if t == "1" {
        return ColourForm::One;
    }
    if let Some(inner) = t.strip_prefix("lab(").and_then(|x| x.strip_suffix(')')) {
        if !inner.is_empty() && inner.bytes().all(|b| b.is_ascii_digit()) {
            return inner.parse().ok().filter(|n| *n >= 1).map_or(
                ColourForm::Other("a label id is an integer >= 1".into()),
                ColourForm::Label,
            );
        }
        if let Some((id, rest)) = inner.split_once(',')
            && id.bytes().all(|b| b.is_ascii_digit())
            && rest.trim().starts_with("dummy(")
        {
            return ColourForm::Carrier1;
        }
    }
    // a product/sum of heads with integer arguments
    let mut heads = Vec::new();
    let mut word = String::new();
    let chars: Vec<char> = t.chars().collect();
    for (k, ch) in chars.iter().enumerate() {
        if ch.is_ascii_alphanumeric() || *ch == '_' {
            word.push(*ch);
            continue;
        }
        if !word.is_empty() {
            if *ch == '(' {
                heads.push(std::mem::take(&mut word));
            } else if word.chars().next().is_some_and(|x| x.is_ascii_alphabetic()) {
                return ColourForm::Other(format!("bare symbol {word:?}"));
            } else {
                word.clear();
            }
        }
        if !matches!(ch, '(' | ')' | ',' | '*' | '+' | '-' | '/' | ' ') {
            return ColourForm::Other(format!("unexpected character {ch:?} at {k}"));
        }
    }
    if !word.is_empty() && word.chars().next().is_some_and(|x| x.is_ascii_alphabetic()) {
        return ColourForm::Other(format!("bare symbol {word:?}"));
    }
    let has_lab = heads.iter().any(|h| h == "lab");
    let others: Vec<&String> = heads.iter().filter(|h| *h != "lab").collect();
    if has_lab {
        return if others.is_empty() {
            ColourForm::Other("a label row is exactly \"lab(<id>)\"".into())
        } else {
            ColourForm::LabelledNative
        };
    }
    if heads.is_empty() {
        return ColourForm::Other("a colour structure other than \"1\" without a head".into());
    }
    for h in &heads {
        if !UFO_COLOUR_HEADS.contains(&h.as_str()) {
            return ColourForm::Other(format!(
                "head {h:?}: only \"1\", the rule's label rows or (native colour) UFO colour heads {UFO_COLOUR_HEADS:?}"
            ));
        }
    }
    ColourForm::Native
}

impl ValidatedModel {
    /// The group of a declared space named in `groups`, with its `fr/groups`
    /// factor and representation.
    pub fn space_group(&self, space: &str) -> Option<SpaceGroup> {
        let block = self.block.as_ref()?;
        for g in block.groups.iter().flatten() {
            let Some(spaces) = &g.spaces else { continue };
            for (label, s) in spaces {
                if s != space {
                    continue;
                }
                let factor = match (g.kind, g.n) {
                    (GroupKind::Su, Some(n)) => {
                        GaugeFactor::new(&g.name, &format!("SU({n})"), &g.name).ok()
                    }
                    _ => None,
                };
                let rep = factor.as_ref().map(|_| match label.as_str() {
                    "A" => Rep::Adjoint,
                    "F" => Rep::Fundamental,
                    _ => Rep::Antifundamental,
                });
                return Some(SpaceGroup {
                    group: g.name.clone(),
                    label: label.clone(),
                    factor,
                    rep,
                });
            }
        }
        None
    }

    fn ctx_parts(&self) -> Result<(&IndexModel, &Declarations), Refusal> {
        match (&self.block, &self.decl) {
            (Some(b), Some(d)) => Ok((b, d)),
            _ => Err(Refusal::new(
                RefusalKind::MissingKey,
                "the model has no index_model block",
            )),
        }
    }

    /// The explicit network of row `row` of rule `rule` (open labels: the
    /// rule's legs and their slots).
    pub fn row_explicit(&self, rule: &str, row: usize) -> Result<ExplicitNetwork, Refusal> {
        let (b, _) = self.ctx_parts()?;
        let entry = b
            .rules
            .get(rule)
            .ok_or_else(|| Refusal::new(RefusalKind::UnknownRule, format!("rules.{rule}")))?;
        let legs = &self.rule_legs[rule];
        let net = &entry
            .rows
            .get(row)
            .ok_or_else(|| {
                Refusal::new(RefusalKind::RankRows, format!("rules.{rule}: no row {row}"))
            })?
            .network;
        self.network_explicit(net, legs)
    }

    /// The explicit network of a network `net` of the block's heads on the
    /// legs `legs` (particles of the model, in leg order; open labels: the
    /// legs and their slots), as [`Self::row_explicit`] lowers a written row.
    /// A head the block does not declare, a leg beyond `legs`, a particle the
    /// model does not have or a slot its leg does not carry is refused by
    /// name (`unknown_tensor`, `leg_number`, `leg_slot`).
    pub fn network_explicit(
        &self,
        net: &Network,
        legs: &[String],
    ) -> Result<ExplicitNetwork, Refusal> {
        let (b, _) = self.ctx_parts()?;
        let mut out = ExplicitNetwork::default();
        for t in &net.terms {
            let mut factors = Vec::new();
            for f in &t.factors {
                let spaces: Vec<String> = match &f.head {
                    Head::Tensor(name) => b
                        .tensors
                        .iter()
                        .find(|x| &x.name == name)
                        .map(|x| x.slots.clone())
                        .ok_or_else(|| {
                            Refusal::new(RefusalKind::UnknownTensor, format!("tensor {name}"))
                        })?,
                    Head::Delta(s) => {
                        let dual = b
                            .index_spaces
                            .iter()
                            .find(|x| &x.name == s)
                            .map(|x| match &x.dual {
                                Dual::SelfDual => s.clone(),
                                Dual::Space(d) => d.clone(),
                            })
                            .unwrap_or_default();
                        vec![s.clone(), dual]
                    }
                };
                let mut args = Vec::new();
                for (a, space) in f.args.iter().zip(&spaces) {
                    args.push(match *a {
                        Arg::Sum(n) => Label::Summed(n),
                        Arg::Leg { leg, nth } => {
                            let slots = legs
                                .get((leg as usize).wrapping_sub(1))
                                .and_then(|p| self.particles.get(p))
                                .map(|p| &p.slots)
                                .ok_or_else(|| {
                                    Refusal::new(
                                        RefusalKind::LegNumber,
                                        format!("leg({leg}) of {legs:?}"),
                                    )
                                })?;
                            let cands: Vec<usize> = slots
                                .iter()
                                .enumerate()
                                .filter(|(_, s)| *s == space)
                                .map(|(k, _)| k)
                                .collect();
                            let k = *cands
                                .get(nth.map_or(0, |n| (n as usize).wrapping_sub(1)))
                                .ok_or_else(|| {
                                    Refusal::new(
                                        RefusalKind::LegSlot,
                                        format!("leg({leg}): no slot {nth:?} of space {space}"),
                                    )
                                })?;
                            Label::Open(OpenLabel {
                                leg,
                                slot: k as u32,
                            })
                        }
                    });
                }
                factors.push(ExplicitFactor {
                    head: f.head.clone(),
                    args,
                });
            }
            out.terms.push(ExplicitTerm {
                coef: t.coef.clone(),
                params: t.params.clone(),
                dims: DimFactor::default(),
                factors,
            });
        }
        Ok(out)
    }

    /// The order vector and tensor content of term `term` of row `row` of
    /// rule `rule` (physical: tensors' and row parameters'; bookkeeping: the
    /// rule's, read from its first coupling).
    pub fn product_data(
        &self,
        rule: &str,
        row: usize,
        term: usize,
    ) -> Result<ProductData, Refusal> {
        let (b, _) = self.ctx_parts()?;
        let t = b
            .rules
            .get(rule)
            .and_then(|e| e.rows.get(row))
            .and_then(|r| r.network.terms.get(term))
            .ok_or_else(|| {
                Refusal::new(
                    RefusalKind::UnknownRule,
                    format!("rules.{rule}: no term {row}.{term}"),
                )
            })?;
        let is_phys = |o: &str| match self.order_kinds.get(o).map(String::as_str) {
            Some("coupling") => true,
            Some("source") => self.switches.source_physical,
            _ => false,
        };
        let mut orders = OrderVector::default();
        let mut add = |list: &[(String, i64)], times: i64| {
            for (o, k) in list {
                if is_phys(o) {
                    *orders.physical.entry(o.clone()).or_insert(0) += k * times;
                }
            }
        };
        let mut content = TensorContent::new();
        for f in &t.factors {
            if let Head::Tensor(name) = &f.head {
                *content.entry(name.clone()).or_insert(0) += 1;
                if self.orders_on_tensors
                    && let Some(o) = b
                        .tensors
                        .iter()
                        .find(|x| &x.name == name)
                        .and_then(|x| x.orders.as_ref())
                {
                    add(o, 1);
                }
            }
        }
        if let Some(po) = &b.parameter_orders {
            for (p, k) in &t.params {
                if let Some(o) = po.get(p) {
                    add(o, i64::from(*k));
                }
            }
        }
        Ok(ProductData { orders, content })
    }

    /// The canonical form of an explicit network under this model's
    /// declarations ([`super::canon`]).
    pub fn canonical(&self, net: &ExplicitNetwork) -> Result<canon::CanonicalNetwork, Refusal> {
        let (_, d) = self.ctx_parts()?;
        canon::canonical(d, net)
    }
}
