//! Check (a) of the join: every rule a graph of campaign A names is the same rule in the final model, with everything
//! its value is made of.
//!
//! The two campaigns run on two model files. The final model has more rules, so the files differ; what must be equal
//! is the part campaign A used. The comparison is of JSON data BY NAME: couplings and structures are numbered by the
//! writer (`GC_1`, `L1`), so an equal content under another name is refused too. That is stricter than the value needs
//! and never wrong.
//!
//! The lists of a model file (rules, couplings, ...) are compared by the entries the used rules reach. **Every other
//! block is compared whole** (regularization, gauge groups, functions, index spaces, ...), also one that a later writer
//! adds: what is not compared is named here ([`MODEL_LEFT_OUT`], [`RENORM_LEFT_OUT`]) and nowhere guessed.
//!
//! A difference in an object no used rule reaches does not refuse; the unused rules that differ are named, the operators
//! that differ are written out, and of each key that is left out it is said whether it is equal. A rule the writer
//! declares zero may be declared in one model only if campaign A cannot need it ([`zeros_of_one_model`]).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value, json};

/// The refusal of a used object that differs, is missing or cannot be read.
pub const JOIN_RULE_DIFFERS: &str = "JoinRuleDiffers";

/// Keys of a model file that are no block to compare whole: the lists compared by entry, `extensions` (compared level by
/// level), the file's `name`, and `orders`, whose entries are numbered through the whole list (they steer only which
/// graphs are generated, and check (b) compares the graphs).
const MODEL_LEFT_OUT: [&str; 10] = [
    "vertex_rules", "couplings", "lorentz_structures", "particles", "propagators", "parameters", "operators",
    "extensions", "name", "orders",
];
/// The same in `extensions.hepkit_renorm`: `operators`, `index_model` and `zero_rules` by entry; `header` and `writer`
/// say who wrote the file and up to which order.
const RENORM_LEFT_OUT: [&str; 5] = ["operators", "index_model", ZERO_RULES, "header", "writer"];
/// The list of rules the writer left out because they are exactly zero; absent when there is none.
const ZERO_RULES: &str = "zero_rules";
/// The same in `index_model`: compared by entry.
const INDEX_LEFT_OUT: [&str; 2] = ["rules", "particles"];

/// What check (a) compared (every count is of objects that are equal in both models).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RulesEqual {
    /// The blocks compared whole.
    pub blocks: BTreeSet<String>,
    /// The used rules.
    pub rules: BTreeSet<String>,
    /// The couplings they name.
    pub couplings: BTreeSet<String>,
    /// The Lorentz structures they name.
    pub structures: BTreeSet<String>,
    /// The particles on their legs, with the antiparticles.
    pub particles: BTreeSet<String>,
    /// The propagators of those particles.
    pub propagators: BTreeSet<String>,
    /// The parameters of the couplings, masses, widths and propagators, followed through their own expressions.
    pub parameters: BTreeSet<String>,
    /// Used rules without an index rule in either model (rules that carry no index).
    pub without_index_rule: BTreeSet<String>,
    /// Used rules without a row in either rank table. `None`: campaign A computes without one, and no row is compared.
    pub without_rank_row: Option<BTreeSet<String>>,
    /// Rules of A's model that no graph of A names and that differ in the final model or are missing there.
    pub unused_differing: BTreeSet<String>,
    /// The operators that differ or stand in one model only, none of them a used rule's: campaign A's and the final
    /// model's ([`operator_whole`]; null where a model does not have it).
    pub operators_differing: BTreeMap<String, [Value; 2]>,
    /// The keys that are compared neither whole nor by entry, and whether they are equal all the same.
    pub left_out: BTreeMap<String, bool>,
    /// The declared zeros that stand in one model only ([`zeros_of_one_model`]), whole: campaign A's, the final model's.
    pub zeros_of_one_model: [Vec<Value>; 2],
}

impl RulesEqual {
    /// The `rules` object of the proof; `models`: the digests of campaign A's model and the final one.
    #[must_use]
    pub fn to_json(&self, models: [&str; 2]) -> Value {
        let zeros: Vec<Value> =
            models.iter().zip(&self.zeros_of_one_model).map(|(m, zeros)| json!({"model_sha256": m, "entries": zeros})).collect();
        let operators: BTreeMap<&String, Value> = self
            .operators_differing
            .iter()
            .map(|(name, [a, f])| (name, json!({"campaign_a": a, "final_model": f})))
            .collect();
        json!({
            "blocks": self.blocks, "used": self.rules, "couplings": self.couplings.len(), "structures": self.structures.len(),
            "particles": self.particles, "propagators": self.propagators.len(), "parameters": self.parameters,
            "without_index_rule": self.without_index_rule, "without_rank_row": self.without_rank_row,
            "unused_differing": self.unused_differing, "operators_differing": operators, "left_out_equal": self.left_out,
            "zero_rules_of_one_model": {"campaign_a": zeros[0], "final_model": zeros[1]},
        })
    }
}

fn differs(text: String) -> String {
    format!("{JOIN_RULE_DIFFERS}: {text} (refused)")
}

/// A named list of a model file as a table; a name twice is refused (the second would be compared with nothing).
fn table<'a>(model: &'a Value, list: &str, key: &str, side: &str) -> Result<BTreeMap<&'a str, &'a Value>, String> {
    let mut out = BTreeMap::new();
    for x in model[list].as_array().ok_or_else(|| differs(format!("{side} has no list {list}")))? {
        let name = x[key].as_str().ok_or_else(|| differs(format!("{side}: an entry of {list} without {key}")))?;
        if out.insert(name, x).is_some() {
            return Err(differs(format!("{side}: {list} has {name} twice")));
        }
    }
    Ok(out)
}

/// The names in an expression: maximal runs of letters, digits and `_` that do not start with a digit.
fn names(text: &str) -> impl Iterator<Item = &str> {
    text.split(|c: char| !(c.is_alphanumeric() || c == '_')).filter(|w| w.starts_with(|c: char| !c.is_ascii_digit()))
}

/// Every string inside `v`.
fn strings<'a>(v: &'a Value, out: &mut Vec<&'a str>) {
    match v {
        Value::String(s) => out.push(s),
        Value::Array(a) => a.iter().for_each(|x| strings(x, out)),
        Value::Object(o) => o.values().for_each(|x| strings(x, out)),
        _ => {}
    }
}

struct Side<'a> {
    rules: BTreeMap<&'a str, &'a Value>,
    couplings: BTreeMap<&'a str, &'a Value>,
    structures: BTreeMap<&'a str, &'a Value>,
    particles: BTreeMap<&'a str, &'a Value>,
    propagators: BTreeMap<&'a str, &'a Value>,
    parameters: BTreeMap<&'a str, &'a Value>,
    operators: BTreeMap<&'a str, &'a Value>,
    model: &'a Map<String, Value>,
    renorm: &'a Map<String, Value>,
    index: &'a Map<String, Value>,
    /// `None`: no rank table.
    ranks: Option<BTreeMap<&'a str, &'a Value>>,
}

impl<'a> Side<'a> {
    fn new(what: &'static str, model: &'a Value, ranks: Option<&'a Value>) -> Result<Self, String> {
        let t = |list, key| table(model, list, key, what);
        let object = |v: &'a Value, name: &str| v.as_object().ok_or_else(|| differs(format!("{what} has no {name}")));
        let renorm = &model["extensions"]["hepkit_renorm"];
        Ok(Self {
            rules: t("vertex_rules", "name")?,
            couplings: t("couplings", "name")?,
            structures: t("lorentz_structures", "name")?,
            particles: t("particles", "name")?,
            // one propagator per particle
            propagators: t("propagators", "particle")?,
            parameters: t("parameters", "name")?,
            operators: t("operators", "name")?,
            model: object(model, "blocks")?,
            renorm: object(renorm, "extensions.hepkit_renorm")?,
            index: object(&renorm["index_model"], "index_model")?,
            ranks: ranks.map(|r| table(&r["layouts"]["multiplet"], "rules", "rule", what)).transpose()?,
        })
    }

    fn index_entry(&self, block: &str, name: &str) -> Option<&'a Value> {
        self.index.get(block).and_then(|b| b.get(name))
    }
}

/// An operator without its list of rules (the final model may have more rules of an operator).
fn operator_data(v: &Value) -> Value {
    let mut v = v.clone();
    if let Some(o) = v.as_object_mut() {
        o.remove("vertex_rules");
    }
    v
}

/// What a model says of the operator `name`: its entry of the list and the one of `hepkit_renorm`.
fn operator_whole(s: &Side, name: &str) -> Value {
    let listed = s.operators.get(name).map(|v| operator_data(v));
    let renorm = s.renorm.get("operators").and_then(|o| o.get(name));
    if listed.is_none() && renorm.is_none() { Value::Null } else { json!({"operator": listed, "hepkit_renorm": renorm}) }
}

/// One object that both sides must have, equal.
fn same(kind: &str, name: &str, user: &str, a: Option<&Value>, b: Option<&Value>) -> Result<(), String> {
    match (a, b) {
        (Some(x), Some(y)) if x == y => Ok(()),
        (Some(_), Some(_)) => Err(differs(format!("the {kind} {name}, used by {user}, differs in the final model"))),
        (x, _) => Err(differs(format!(
            "the {kind} {name}, used by {user}, is missing in {}",
            if x.is_none() { "the model of campaign A" } else { "the final model" }
        ))),
    }
}

/// Every key of the two objects but those of `left_out`, equal; the names of the keys compared.
fn same_blocks(
    kind: &str,
    a: &Map<String, Value>,
    b: &Map<String, Value>,
    left_out: &[&str],
    out: &mut BTreeSet<String>,
) -> Result<(), String> {
    for k in a.keys().chain(b.keys()).filter(|k| !left_out.contains(&k.as_str())) {
        same(kind, k, "every rule", a.get(k), b.get(k))?;
        out.insert(format!("{kind} {k}"));
    }
    Ok(())
}

/// The entries of [`ZERO_RULES`] that stand in one of the two models only, campaign A's and the final model's. An entry
/// is the zero of one flavour factor's piece of a rule and names only the operator and the legs. It may be missing in
/// the other model only if campaign A cannot need it: its loop order is the operator's and at least 1, also in the other
/// model if that has the operator, and A's model has no rule of that operator with those legs, in whatever order. For an
/// entry of A's the final model has none either; the final model's own entries stand beside rules of their operator and
/// legs, which hold the pieces that are not zero.
fn zeros_of_one_model(a: &Side, b: &Side) -> Result<[Vec<Value>; 2], String> {
    let entries = |s: &Side| match s.renorm.get(ZERO_RULES) {
        None => Ok(Vec::new()),
        Some(v) => v.as_array().cloned().ok_or_else(|| differs(format!("{ZERO_RULES} is no list"))),
    };
    let legs = |v: &Value| -> Option<Vec<String>> {
        let mut legs: Vec<String> = serde_json::from_value(v["particles"].clone()).ok()?;
        legs.sort_unstable();
        Some(legs)
    };
    let only = |s: &Side, own: &[Value], other: &[Value], against: &[(&str, &Side)]| {
        if let Some((_, e)) = own.iter().enumerate().find(|(i, e)| own[..*i].contains(e)) {
            return Err(differs(format!("{ZERO_RULES} has an entry twice: {e}")));
        }
        let only: Vec<Value> = own.iter().filter(|e| !other.contains(e)).cloned().collect();
        for e in &only {
            let one_sided = |why: String| differs(format!("an entry of {ZERO_RULES} stands in one model only and {why}: {e}"));
            let operator = e["operator"].as_str().and_then(|o| s.operators.get(o));
            let higher = e["loop_order"].as_i64().is_some_and(|l| l >= 1 && operator.is_some_and(|o| o["loop_order"] == l));
            let of_e = legs(e).filter(|l| !l.is_empty());
            for (which, model) in against {
                if let Some(r) = model.rules.values().find(|r| r["operator"] == e["operator"] && legs(r) == of_e) {
                    return Err(one_sided(format!("is of the rule {} of {which}", r["name"])));
                }
            }
            if !higher || of_e.is_none() {
                return Err(one_sided("is not of an operator of loop order 1 or more".to_owned()));
            }
            for (which, model) in against {
                let there = e["operator"].as_str().and_then(|o| model.operators.get(o)).map(|o| &o["loop_order"]);
                if let Some(l) = there.filter(|l| **l != e["loop_order"]) {
                    return Err(one_sided(format!("{which} has its operator at the loop order {l}")));
                }
            }
        }
        Ok(only)
    };
    let (of_a, of_b) = (entries(a)?, entries(b)?);
    let (a_s, b_s) = (("campaign A's model", a), ("the final model", b));
    // the final model's entries are not held against its own rules: all 17 of the first real file stand beside one
    Ok([only(a, &of_a, &of_b, &[a_s, b_s])?, only(b, &of_b, &of_a, &[a_s])?])
}

/// The couplings of a rule (the `null` places of the matrix left out).
fn couplings_of(rule: &Value) -> Vec<&str> {
    let mut out = Vec::new();
    strings(&rule["couplings"], &mut out);
    out
}

/// Whether two rules and the couplings and structures they name are equal (for the unused rules, which only get a name
/// in the report).
fn alike(a: &Side, b: &Side, name: &str) -> bool {
    let (Some(x), Some(y)) = (a.rules.get(name), b.rules.get(name)) else { return false };
    let mut lorentz = Vec::new();
    strings(&x["lorentz_structures"], &mut lorentz);
    x == y
        && couplings_of(x).iter().all(|c| a.couplings.get(c) == b.couplings.get(c))
        && lorentz.iter().all(|l| a.structures.get(l) == b.structures.get(l))
        && a.index_entry("rules", name) == b.index_entry("rules", name)
        && a.ranks.as_ref().is_none_or(|ranks| ranks.get(name) == b.ranks.as_ref().and_then(|r| r.get(name)))
}

/// Check (a) (module documentation): `used` are the rules the graphs of campaign A name. Each model comes with its rank
/// table; without one of campaign A the rows are not compared.
///
/// # Errors
///
/// [`JOIN_RULE_DIFFERS`] naming the first object that differs or is missing and the rule that needs it; an empty `used`.
pub fn compare_used_rules<'a>(
    (model_a, ranks_a): (&'a Value, Option<&'a Value>),
    (model_b, ranks_b): (&'a Value, &'a Value),
    used: &BTreeSet<String>,
) -> Result<RulesEqual, String> {
    if used.is_empty() {
        return Err(differs("no used rule was given: nothing would be compared".into()));
    }
    let a = Side::new("the model of campaign A", model_a, ranks_a)?;
    let b = Side::new("the final model", model_b, Some(ranks_b))?;
    let mut out = RulesEqual { without_rank_row: a.ranks.is_some().then(BTreeSet::new), ..RulesEqual::default() };
    same_blocks("model block", a.model, b.model, &MODEL_LEFT_OUT, &mut out.blocks)?;
    let extensions = |s: &Side<'_>| s.model["extensions"].as_object().cloned().unwrap_or_default();
    same_blocks("extension", &extensions(&a), &extensions(&b), &["hepkit_renorm"], &mut out.blocks)?;
    same_blocks("hepkit_renorm block", a.renorm, b.renorm, &RENORM_LEFT_OUT, &mut out.blocks)?;
    same_blocks("index_model block", a.index, b.index, &INDEX_LEFT_OUT, &mut out.blocks)?;
    out.zeros_of_one_model = zeros_of_one_model(&a, &b)?;
    for (kind, key, x, y) in [
        ("model block", "name", a.model, b.model),
        ("model block", "orders", a.model, b.model),
        ("hepkit_renorm block", "header", a.renorm, b.renorm),
        ("hepkit_renorm block", "writer", a.renorm, b.renorm),
    ] {
        out.left_out.insert(format!("{kind} {key}"), x.get(key) == y.get(key));
    }
    for name in used {
        let user = format!("the rule {name}");
        same("rule", name, "a graph of campaign A", a.rules.get(name.as_str()).copied(), b.rules.get(name.as_str()).copied())?;
        let rule = a.rules[name.as_str()];
        out.rules.insert(name.clone());

        let op = rule["operator"].as_str().ok_or_else(|| differs(format!("{user} names no operator")))?;
        let (x, y) = (a.operators.get(op).map(|v| operator_data(v)), b.operators.get(op).map(|v| operator_data(v)));
        same("operator", op, &user, x.as_ref(), y.as_ref())?;
        let entry = |s: &Side<'a>| s.renorm.get("operators").and_then(|o| o.get(op));
        let (x, y) = (entry(&a), entry(&b));
        if x.is_some() || y.is_some() {
            same("hepkit_renorm entry of the operator", op, &user, x, y)?;
        }

        let mut expressions: Vec<&Value> = Vec::new();
        for c in couplings_of(rule) {
            same("coupling", c, &user, a.couplings.get(c).copied(), b.couplings.get(c).copied())?;
            expressions.push(a.couplings[c]);
            out.couplings.insert(c.to_owned());
        }
        let mut structures = Vec::new();
        strings(&rule["lorentz_structures"], &mut structures);
        for l in structures {
            same("Lorentz structure", l, &user, a.structures.get(l).copied(), b.structures.get(l).copied())?;
            out.structures.insert(l.to_owned());
        }

        let mut legs = Vec::new();
        strings(&rule["particles"], &mut legs);
        let anti: Vec<&str> = legs.iter().filter_map(|p| a.particles.get(p)?["antiname"].as_str()).collect();
        for p in legs.into_iter().chain(anti) {
            same("particle", p, &user, a.particles.get(p).copied(), b.particles.get(p).copied())?;
            expressions.push(a.particles[p]);
            out.particles.insert(p.to_owned());
            // a source has no propagator, and an antiparticle's stands under the particle: absent on both sides is equal
            if a.propagators.contains_key(p) || b.propagators.contains_key(p) {
                same("propagator of", p, &user, a.propagators.get(p).copied(), b.propagators.get(p).copied())?;
                expressions.push(a.propagators[p]);
                out.propagators.insert(p.to_owned());
            }
            let (x, y) = (a.index_entry("particles", p), b.index_entry("particles", p));
            if x.is_some() || y.is_some() {
                same("index_model entry of the particle", p, &user, x, y)?;
            }
        }

        // the parameters, followed through the expressions of internal parameters
        while let Some(v) = expressions.pop() {
            let mut texts = Vec::new();
            strings(v, &mut texts);
            for w in texts.into_iter().flat_map(names) {
                if !(a.parameters.contains_key(w) || b.parameters.contains_key(w)) || out.parameters.contains(w) {
                    continue;
                }
                same("parameter", w, &user, a.parameters.get(w).copied(), b.parameters.get(w).copied())?;
                out.parameters.insert(w.to_owned());
                expressions.push(&a.parameters[w]["expression"]);
            }
        }

        let (x, y) = (a.index_entry("rules", name), b.index_entry("rules", name));
        if x.is_none() && y.is_none() {
            out.without_index_rule.insert(name.clone());
        } else {
            same("index rule", name, &user, x, y)?;
        }
        if let (Some(of_a), Some(of_b), Some(without)) = (&a.ranks, &b.ranks, &mut out.without_rank_row) {
            let (x, y) = (of_a.get(name.as_str()).copied(), of_b.get(name.as_str()).copied());
            if x.is_none() && y.is_none() {
                without.insert(name.clone());
            } else {
                same("rank row", name, &user, x, y)?;
            }
        }
    }
    let mut operators: BTreeSet<&str> = a.operators.keys().chain(b.operators.keys()).copied().collect();
    for of_renorm in [&a, &b].into_iter().filter_map(|s| s.renorm.get("operators")?.as_object()) {
        operators.extend(of_renorm.keys().map(String::as_str));
    }
    for name in operators {
        let both = [operator_whole(&a, name), operator_whole(&b, name)];
        if both[0] != both[1] {
            out.operators_differing.insert(name.to_owned(), both);
        }
    }
    out.unused_differing =
        a.rules.keys().filter(|n| !used.contains(**n) && !alike(&a, &b, n)).map(|n| (*n).to_owned()).collect();
    Ok(out)
}
