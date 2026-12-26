//! The flavour rows of the rules of `sm_ng` at loop order >= 1.
//!
//! Two inverse maps between a canonical flavour factor ([`crate::flavour_words::FlavourFactor`], the ONE print form
//! and parser of the crate) and the flavour part of an index-model row:
//!
//! - [`flavour_network`] writes a factor on a rule's legs: each chain `[w]_(i,j)` from the `i`-th START leg (a leg
//!   whose generation slot lies in a barred space `gen.Xbar`, like `fbar`) to the `j`-th END leg (unbarred `gen.X`,
//!   like `f`), both counted in the rule's leg order, as the product of the letters' tensors read row -> column
//!   along summed labels (`y_u(leg(s),sum(1))*y_u_dag(sum(1),leg(e))`), the empty chain as
//!   `delta[gen.X](leg(e),leg(s))` (unbarred leg first); each trace `Tr(w)` as a closed product on summed labels.
//!   A power of `N_g` is NEVER written into a row (it lives in the coupling; a closed generation delta at a loop
//!   order of one or more is refused by the checker, `closed_generation_delta`): a factor with a power is refused
//!   here ([`POWER`]).
//! - [`walk_row`] reads a rule's row back: its canonical terms, each split by the walker
//!   ([`crate::networks::flavour::FlavourCtx::split`]) into its gauge part and its canonical flavour factor, the
//!   rule's legs taken as class legs (the adapter of one rule's row to the walker).
//!
//! Refusals by name ([`RulesRefusal::name`]): [`POWER`], [`LABELS`] (a chain label without its start or end leg),
//! the words library's names (`flavour_type`, `flavour_unknown_letter`, ... through [`Alphabet::check`]) and the
//! walker's names (`flavour_labels`, `flavour_type`, ...).

use std::fmt::Write as _;

use thiserror::Error;

use crate::flavour_words::{Alphabet, FlavourFactor, WordsRefusal};
use crate::networks::build::{NetModel, NetRefusal};
use crate::networks::flavour::{FlavourCtx, SplitTerm, alphabet};
use crate::networks::formats::ClassLeg;

/// A factor with a power of a dimension symbol handed to the row writer (`N_g` lives in the couplings).
pub const POWER: &str = "ng_rules_power";
/// A chain whose start or end label has no leg of the rule.
pub const LABELS: &str = "ng_rules_labels";
/// A model without a flavour group, or a rule the model does not have.
pub const MODEL: &str = "ng_rules_model";
/// A consumer reading `N_g`'s card value (the writer's placeholder; the number of generations is symbolic).
pub const CARD: &str = "ng_rules_card";

/// A refusal of the flavour rows, by name.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
#[error("{name}: {detail}")]
pub struct RulesRefusal {
    /// The stable name.
    pub name: String,
    /// Where and why.
    pub detail: String,
}

impl RulesRefusal {
    fn new(name: &str, detail: impl Into<String>) -> Self {
        Self {
            name: name.to_owned(),
            detail: detail.into(),
        }
    }
}

impl From<WordsRefusal> for RulesRefusal {
    fn from(e: WordsRefusal) -> Self {
        Self::new(e.name, e.to_string())
    }
}

impl From<NetRefusal> for RulesRefusal {
    fn from(e: NetRefusal) -> Self {
        Self::new(&e.name, e.to_string())
    }
}

/// The chain ends of a rule: per leg (1-based) its generation slot's space, split by role (start: a barred space
/// of the alphabet, end: an unbarred one), each list in leg order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ChainEnds {
    /// `(leg, space)` of the start legs.
    pub starts: Vec<(u32, String)>,
    /// `(leg, space)` of the end legs.
    pub ends: Vec<(u32, String)>,
}

impl ChainEnds {
    /// The chain ends of a rule whose legs carry the slot spaces `slots` (leg order; the particle's slots).
    ///
    /// # Errors
    ///
    /// [`LABELS`]: a leg with two generation slots.
    pub fn of_legs(alphabet: &Alphabet, slots: &[Vec<String>]) -> Result<Self, RulesRefusal> {
        let mut out = Self::default();
        for (k, ss) in slots.iter().enumerate() {
            let fl: Vec<&String> = ss.iter().filter(|s| alphabet.spaces.contains_key(*s)).collect();
            if fl.len() > 1 {
                return Err(RulesRefusal::new(
                    LABELS,
                    format!("leg {}: {} generation slots (two chains on one fermion line)", k + 1, fl.len()),
                ));
            }
            if let Some(s) = fl.first() {
                let leg = k as u32 + 1;
                match alphabet.spaces[*s].role {
                    crate::flavour_words::Role::Start => out.starts.push((leg, (*s).clone())),
                    crate::flavour_words::Role::End => out.ends.push((leg, (*s).clone())),
                }
            }
        }
        Ok(out)
    }

    fn spaces(&self) -> (Vec<String>, Vec<String>) {
        (
            self.starts.iter().map(|(_, s)| s.clone()).collect(),
            self.ends.iter().map(|(_, s)| s.clone()).collect(),
        )
    }
}

/// The flavour network of a factor on a rule's chain ends: the factors joined by `*`, empty for the trivial
/// factor; traces and inner chain labels on summed labels from `first_sum` on. Returns the text and the next free
/// summed label.
///
/// # Errors
///
/// [`POWER`] (a power of a dimension symbol), [`LABELS`] (a chain label without its leg, an end leg not carrying a
/// chain), the words library's typing refusals ([`Alphabet::check`] against the chain ends' spaces).
pub fn flavour_network(
    alphabet: &Alphabet,
    f: &FlavourFactor,
    ends: &ChainEnds,
    first_sum: u32,
) -> Result<(String, u32), RulesRefusal> {
    if !f.powers.is_empty() {
        return Err(RulesRefusal::new(
            POWER,
            format!("{f}: a power of a dimension symbol is a coupling, never a row factor"),
        ));
    }
    let (s, e) = ends.spaces();
    for (i, _, j) in &f.structure.chains {
        if *i >= s.len() || *j >= e.len() {
            return Err(RulesRefusal::new(
                LABELS,
                format!("{f}: a chain ({i}, {j}) on a rule with {} start and {} end legs", s.len(), e.len()),
            ));
        }
    }
    let used_starts = f.structure.chains.len();
    if used_starts != s.len() || used_starts != e.len() {
        return Err(RulesRefusal::new(
            LABELS,
            format!(
                "{f}: {used_starts} chains on a rule with {} start and {} end legs (every generation leg carries one chain end)",
                s.len(),
                e.len()
            ),
        ));
    }
    alphabet.check(f, Some((&s, &e)))?;
    let mut next = first_sum;
    let mut parts: Vec<String> = Vec::new();
    let tensor = |l: &crate::flavour_words::Letter| -> Result<String, RulesRefusal> {
        Ok(alphabet.letter_type(l)?.tensor.clone())
    };
    for (i, w, j) in &f.structure.chains {
        let (start_leg, _) = &ends.starts[*i];
        let (end_leg, end_space) = &ends.ends[*j];
        if w.is_empty() {
            parts.push(format!("delta[{end_space}](leg({end_leg}),leg({start_leg}))"));
            continue;
        }
        let mut labels: Vec<String> = vec![format!("leg({start_leg})")];
        for _ in 1..w.len() {
            labels.push(format!("sum({next})"));
            next += 1;
        }
        labels.push(format!("leg({end_leg})"));
        for (k, l) in w.iter().enumerate() {
            parts.push(format!("{}({},{})", tensor(l)?, labels[k], labels[k + 1]));
        }
    }
    for t in &f.structure.traces {
        let n = t.len();
        let first = next;
        next += n as u32;
        for (k, l) in t.iter().enumerate() {
            let a = first + k as u32;
            let b = first + ((k + 1) % n) as u32;
            parts.push(format!("{}(sum({a}),sum({b}))", tensor(l)?));
        }
    }
    let mut text = String::new();
    for (k, p) in parts.iter().enumerate() {
        if k > 0 {
            text.push('*');
        }
        let _ = write!(text, "{p}");
    }
    Ok((text, next))
}

/// The rule's legs as class legs: leg `k + 1` is the `k`-th particle, incoming, its slots the model's slot
/// records.
///
/// # Errors
///
/// [`MODEL`]: a rule the model does not have.
pub fn rule_legs(m: &NetModel, rule: &str) -> Result<Vec<ClassLeg>, RulesRefusal> {
    let particles = m
        .vm
        .rule_legs
        .get(rule)
        .ok_or_else(|| RulesRefusal::new(MODEL, format!("rule {rule}: not a rule of the model")))?;
    Ok(particles
        .iter()
        .enumerate()
        .map(|(k, p)| ClassLeg {
            leg: k as u32 + 1,
            particle: p.clone(),
            state: "incoming".to_owned(),
            external_index: k as u32 + 1,
            slots: m
                .particle_slots(p)
                .map(|ss| ss.iter().map(|s| m.slot_info(s)).collect())
                .unwrap_or_default(),
            graph: None,
            record: None,
        })
        .collect())
}

/// The model's alphabet and a rule's chain ends.
///
/// # Errors
///
/// [`MODEL`] (no flavour group, no such rule), the alphabet's refusals, [`LABELS`].
pub fn rule_chain_ends(m: &NetModel, rule: &str) -> Result<(Alphabet, ChainEnds), RulesRefusal> {
    let particles = m
        .vm
        .rule_legs
        .get(rule)
        .ok_or_else(|| RulesRefusal::new(MODEL, format!("rule {rule}: not a rule of the model")))?;
    particles_chain_ends(m, particles)
}

/// The model's alphabet and the chain ends of legs carrying `particles` (leg order).
///
/// # Errors
///
/// [`MODEL`] (no flavour group, a particle the model does not have), the alphabet's refusals, [`LABELS`].
pub fn particles_chain_ends(m: &NetModel, particles: &[String]) -> Result<(Alphabet, ChainEnds), RulesRefusal> {
    let a = alphabet(m)?.ok_or_else(|| RulesRefusal::new(MODEL, "the model has no flavour group"))?;
    if let Some(p) = particles.iter().find(|p| m.particle_slots(p).is_none()) {
        return Err(RulesRefusal::new(MODEL, format!("particle {p}: not a particle of the model")));
    }
    let slots: Vec<Vec<String>> = particles
        .iter()
        .map(|p| m.particle_slots(p).cloned().unwrap_or_default())
        .collect();
    let ends = ChainEnds::of_legs(&a, &slots)?;
    Ok((a, ends))
}

/// One row of a rule, walked: its canonical terms, each split into its gauge part and its canonical flavour factor
/// (the walker of the flavour chains; every refusal of it applies).
///
/// # Errors
///
/// [`MODEL`] (no flavour group, no such rule or row), the index model's refusal of the row, the walker's
/// refusals.
pub fn walk_row(m: &NetModel, rule: &str, row: usize) -> Result<Vec<SplitTerm>, RulesRefusal> {
    let legs = rule_legs(m, rule)?;
    let ctx = FlavourCtx::new(m, &legs, rule)?
        .ok_or_else(|| RulesRefusal::new(MODEL, "the model has no flavour group"))?;
    let net = m
        .vm
        .row_explicit(rule, row)
        .map_err(|e| RulesRefusal::new(MODEL, format!("rules.{rule}, row {row}: [{}] {}", e.name(), e.context)))?;
    let can = m
        .vm
        .canonical(&net)
        .map_err(|e| RulesRefusal::new(MODEL, format!("rules.{rule}, row {row}: [{}] {}", e.name(), e.context)))?;
    can.terms
        .iter()
        .map(|t| ctx.split(m, t, rule).map_err(RulesRefusal::from))
        .collect()
}

/// The value on the default card of the external real parameter `name` of a model document, for a consumer that
/// evaluates at the card point. `N_g`'s card is the writer's placeholder
/// ([`crate::writer::flavour_rows::NG_CARD`]): reading it is refused by name ([`CARD`]): the number of generations
/// is symbolic, and the checks (`feynkit-index-model check --level run`, `ng-check`, `m13_ng`) never read it.
///
/// # Errors
///
/// [`CARD`] (`N_g`); [`MODEL`] (no such external parameter, no real card value).
pub fn parameter_card(doc: &serde_json::Value, name: &str) -> Result<f64, RulesRefusal> {
    use crate::writer::generations::N_G;
    if name == N_G {
        return Err(RulesRefusal::new(
            CARD,
            format!("{N_G}'s card value is the writer's placeholder; the number of generations is symbolic and no card value of it may be read"),
        ));
    }
    doc["parameters"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|p| p["name"] == name && p["nature"] == "external")
        .and_then(|p| p["value"][0].as_f64())
        .ok_or_else(|| RulesRefusal::new(MODEL, format!("parameter {name}: no external parameter with a real card value")))
}
