//! The flavour factor of the reduction after the engine: for a model with a group of kind `flavour` (the generation
//! spaces), every canonical term of a decoration's network is SPLIT into its gauge part (every factor with no slot in
//! a flavour space; projected on the class basis as before) and its FLAVOUR FACTOR
//! ([`crate::flavour_words::FlavourFactor`]), which is never projected: the generation labels are WALKED. An open
//! generation slot of a class leg in a conjugate's space (label `Xbar` of the flavour group; a leg that transforms
//! like `fbar`) is a chain START, one in a field's space (label `X`; like `f`) a chain END, both numbered from 0 in
//! class leg order, then slot order; from each start the walk follows letters row -> column (slot 0 -> slot 1) along
//! summed labels to an end label (an open-open delta is the empty chain); the letters left form cycles, each a trace
//! (its smallest rotation); the powers of the flavour spaces' dimension symbols in the term's dimension factor
//! (closed delta loops, `canon.rs`) move into the flavour factor and out of the term's `dimension_factor`.
//!
//! Refusals by name (each with a planted test): `flavour_mixed_factor` (a factor with slots in a flavour space and in
//! another space; a summed label between a flavour factor and another factor); `flavour_labels` (an open generation
//! label that is not a class slot, used twice or not at all; a path that does not run from one start to one end
//! label); `flavour_type` (a start label on a letter's column, an end label on a row, a column met by a column, a
//! delta with a summed label, an open label in a slot of another space); the alphabet's refusals (`flavour_alphabet`,
//! ...) when the model's flavour tensors are not letters; `flavour_not_canonical` (a factor the walk produced that is
//! not canonical: the rotation plant); `flavour_dimension` (a dimension symbol shared by a flavour space and another
//! space: a closed loop could not be told apart); `flavour_two_chains` (a particle of the model, or a class leg, with
//! slots in two flavour spaces: two open chains would end on one physical fermion line).
//!
//! The readers of the network and class formats take their form from the loaded model through [`value_form`]: a class
//! of a model with a flavour group admits a flavour text only through [`FlavourCtx`]'s [`FlavourAdmission`]
//! (canonical, the model's alphabet, the class's start and end labels).

use std::collections::{BTreeMap, BTreeSet};

use super::build::{NetModel, NetRefusal, Plant, refuse};
use super::formats::{ClassLeg, FlavourAdmission, ValueForm};
use crate::flavour_words::{Alphabet, FlavourFactor, FlavourSpace, Role, Structure, TensorDecl, Word, canonical_trace};
use crate::index_model::{Dim, Dual, ExplicitFactor, ExplicitTerm, GroupKind, Head, Label, OpenLabel};

/// A term split into its gauge part and its flavour factor.
#[derive(Clone, Debug)]
pub struct SplitTerm {
    /// The term with only its non-flavour factors, its dimension factor without the flavour symbols.
    pub gauge: ExplicitTerm,
    /// The flavour factor (canonical).
    pub flavour: FlavourFactor,
}

/// The flavour reading of a class: the alphabet and the class's start and end labels.
#[derive(Clone, Debug)]
pub struct FlavourCtx {
    /// The model's letters and flavour spaces.
    pub alphabet: Alphabet,
    /// The flavour groups' names.
    pub groups: BTreeSet<String>,
    /// The class's start labels in order, with their spaces.
    pub starts: Vec<(OpenLabel, String)>,
    /// The class's end labels in order, with their spaces.
    pub ends: Vec<(OpenLabel, String)>,
    /// The flavour spaces' dimension symbols.
    pub symbols: BTreeSet<String>,
    plant: Plant,
}

/// The flavour spaces of a model: space -> (group, label).
pub fn flavour_spaces(m: &NetModel) -> BTreeMap<String, (String, String)> {
    let mut out = BTreeMap::new();
    for g in m.block().groups.iter().flatten() {
        if g.kind != GroupKind::Flavour {
            continue;
        }
        for (label, space) in g.spaces.iter().flatten() {
            out.insert(space.clone(), (g.name.clone(), label.clone()));
        }
    }
    out
}

/// Whether an index block has a group of kind `flavour` (the readers that handle no flavour words admit only a
/// model without one).
pub fn block_has_flavour(block: &crate::index_model::IndexModel) -> bool {
    block.groups.iter().flatten().any(|g| g.kind == GroupKind::Flavour)
}

/// The name of the refusal of two generation slots on one particle or one class leg.
pub const TWO_CHAINS: &str = "flavour_two_chains";

/// The alphabet of a model with a flavour group (`None` without one). The role of a space is its label's: `Xbar`
/// (a stem and the suffix `bar`, as the checker pairs them) a start, `X` an end. Refused `flavour_two_chains`: a
/// particle with slots in two flavour spaces (two chains would end on one fermion line).
pub fn alphabet(m: &NetModel) -> Result<Option<Alphabet>, NetRefusal> {
    let fl = flavour_spaces(m);
    if fl.is_empty() {
        return Ok(None);
    }
    for (name, p) in &m.vm.particles {
        let n = p.slots.iter().filter(|s| fl.contains_key(*s)).count();
        if n > 1 {
            return Err(refuse(
                TWO_CHAINS,
                "-",
                format!("particle {name}: slots {:?} in {n} flavour spaces (two chains on one fermion line)", p.slots),
            ));
        }
    }
    let block = m.block();
    let mut spaces = BTreeMap::new();
    for s in &block.index_spaces {
        let Some((_, label)) = fl.get(&s.name) else { continue };
        let barred = label.strip_suffix("bar").is_some_and(|stem| !stem.is_empty());
        spaces.insert(
            s.name.clone(),
            FlavourSpace {
                dual: match &s.dual {
                    Dual::SelfDual => s.name.clone(),
                    Dual::Space(d) => d.clone(),
                },
                dim: s.dim.clone(),
                role: if barred { Role::Start } else { Role::End },
            },
        );
    }
    // a dimension symbol of a flavour space must not be the dimension of another space
    for s in &block.index_spaces {
        if let Dim::Symbol(x) = &s.dim
            && !fl.contains_key(&s.name)
            && spaces.values().any(|f| f.dim == Dim::Symbol(x.clone()))
        {
            return Err(refuse(
                "flavour_dimension",
                "-",
                format!("symbol {x} is the dimension of the flavour spaces and of {}", s.name),
            ));
        }
    }
    let tensors: Vec<TensorDecl> = block
        .tensors
        .iter()
        .map(|t| TensorDecl {
            name: t.name.clone(),
            slots: t.slots.clone(),
            conjugate: m
                .vm
                .conjugations
                .iter()
                .find(|c| c.tensor == t.name)
                .map(|c| (c.target.clone(), c.perm.clone(), c.factor.clone(), c.declared)),
        })
        .collect();
    Alphabet::new(&spaces, &tensors)
        .map(Some)
        .map_err(|e| refuse(e.name, "-", e.detail))
}

impl FlavourCtx {
    /// The flavour reading of a class (its legs); `None` for a model without a flavour group.
    pub fn new(m: &NetModel, legs: &[ClassLeg], class: &str) -> Result<Option<Self>, NetRefusal> {
        let ctx = format!("class {class}");
        let Some(alphabet) = alphabet(m).map_err(|mut e| {
            e.graph = ctx.clone();
            e
        })?
        else {
            return Ok(None);
        };
        let fl = flavour_spaces(m);
        let mut starts = Vec::new();
        let mut ends = Vec::new();
        for l in legs {
            let n = l.slots.iter().filter(|i| alphabet.spaces.contains_key(&i.space)).count();
            if n > 1 {
                return Err(refuse(
                    TWO_CHAINS,
                    &ctx,
                    format!("class leg {} ({}): {n} generation slots (two chains on one fermion line)", l.leg, l.particle),
                ));
            }
            for (s, info) in l.slots.iter().enumerate() {
                let Some(sp) = alphabet.spaces.get(&info.space) else { continue };
                let o = OpenLabel { leg: l.leg, slot: s as u32 };
                match sp.role {
                    Role::Start => starts.push((o, info.space.clone())),
                    Role::End => ends.push((o, info.space.clone())),
                }
            }
        }
        let symbols = alphabet.dimension_symbols();
        Ok(Some(Self {
            alphabet,
            groups: fl.values().map(|(g, _)| g.clone()).collect(),
            starts,
            ends,
            symbols,
            plant: m.plant,
        }))
    }

    /// Parses a written flavour text and admits it for this class: canonical, every letter of the model's
    /// alphabet, every word typed, every chain from its start label's space to its end label's space, each label
    /// carrying exactly one chain.
    pub fn admit_text(&self, text: &str) -> Result<FlavourFactor, crate::flavour_words::WordsRefusal> {
        let f = FlavourFactor::parse(text)?;
        let (s, e) = self.label_spaces();
        self.alphabet.check(&f, Some((&s, &e)))?;
        Ok(f)
    }

    /// The spaces of the start and of the end labels, in order.
    pub fn label_spaces(&self) -> (Vec<String>, Vec<String>) {
        (
            self.starts.iter().map(|(_, s)| s.clone()).collect(),
            self.ends.iter().map(|(_, s)| s.clone()).collect(),
        )
    }

    fn factor_spaces(&self, m: &NetModel, f: &ExplicitFactor, graph: &str) -> Result<Vec<String>, NetRefusal> {
        match &f.head {
            Head::Tensor(name) => m
                .block()
                .tensors
                .iter()
                .find(|x| &x.name == name)
                .map(|x| x.slots.clone())
                .ok_or_else(|| refuse("unknown_tensor", graph, name.clone())),
            Head::Delta(s) => Ok(vec![s.clone(), m.dual(s).unwrap_or_default()]),
        }
    }

    /// Splits one canonical term into its gauge part and its flavour factor.
    pub fn split(&self, m: &NetModel, t: &ExplicitTerm, graph: &str) -> Result<SplitTerm, NetRefusal> {
        let r = |name: &str, d: String| refuse(name, graph, d);
        let mut gauge = t.clone();
        gauge.factors.clear();
        // the flavour factors, with their slot spaces
        let mut fl: Vec<(&ExplicitFactor, Vec<String>)> = Vec::new();
        let mut gauge_labels: BTreeSet<u32> = BTreeSet::new();
        for f in &t.factors {
            let spaces = self.factor_spaces(m, f, graph)?;
            let n = spaces.iter().filter(|s| self.alphabet.spaces.contains_key(*s)).count();
            if n == 0 {
                gauge.factors.push(f.clone());
                gauge_labels.extend(f.args.iter().filter_map(|a| match a {
                    Label::Summed(k) => Some(*k),
                    Label::Open(_) => None,
                }));
            } else if n == spaces.len() {
                // a generation factor is a matrix: two slots and two arguments, checked before any index (a written
                // factor with another number of arguments is refused, never an index panic)
                if spaces.len() != 2 || f.args.len() != 2 {
                    return Err(r(
                        "flavour_type",
                        format!("{f}: {} arguments on {} slots (a generation factor has two)", f.args.len(), spaces.len()),
                    ));
                }
                fl.push((f, spaces));
            } else {
                return Err(r("flavour_mixed_factor", format!("{f}: slots {spaces:?} in flavour and other spaces")));
            }
        }
        // where every label of the flavour factors sits: (factor, slot)
        let mut open_at: BTreeMap<OpenLabel, (usize, usize)> = BTreeMap::new();
        let mut summed_at: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
        for (k, (f, spaces)) in fl.iter().enumerate() {
            for (s, a) in f.args.iter().enumerate() {
                match a {
                    Label::Open(o) => {
                        let want = self
                            .starts
                            .iter()
                            .chain(&self.ends)
                            .find(|(x, _)| x == o)
                            .ok_or_else(|| r("flavour_labels", format!("{f}: o({},{}) is not a generation slot of the class", o.leg, o.slot)))?;
                        if want.1 != spaces[s] {
                            return Err(r("flavour_type", format!("{f}: o({},{}) of space {} in a slot of {}", o.leg, o.slot, want.1, spaces[s])));
                        }
                        if open_at.insert(*o, (k, s)).is_some() {
                            return Err(r("flavour_labels", format!("o({},{}) used twice", o.leg, o.slot)));
                        }
                    }
                    Label::Summed(x) => {
                        if gauge_labels.contains(x) {
                            return Err(r("flavour_mixed_factor", format!("{f}: summed label {x} joins a flavour and another factor")));
                        }
                        summed_at.entry(*x).or_default().push((k, s));
                    }
                }
            }
        }
        if let Some((x, _)) = summed_at.iter().find(|(_, v)| v.len() != 2) {
            return Err(r("flavour_labels", format!("summed label {x} not used twice by the flavour factors")));
        }
        for (o, _) in self.starts.iter().chain(&self.ends) {
            if !open_at.contains_key(o) {
                return Err(r("flavour_labels", format!("generation slot o({},{}) of the class carried by no factor", o.leg, o.slot)));
            }
        }
        let other = |k: usize, s: usize| -> Option<(usize, usize)> {
            let Label::Summed(x) = fl[k].0.args[s] else { return None };
            summed_at[&x].iter().copied().find(|p| *p != (k, s))
        };
        let letter = |k: usize| -> Option<crate::flavour_words::Letter> {
            match &fl[k].0.head {
                Head::Tensor(n) => self.alphabet.tensors.get(n).cloned(),
                Head::Delta(_) => None,
            }
        };
        let end_index = |o: &OpenLabel| self.ends.iter().position(|(x, _)| x == o);
        let mut used = vec![false; fl.len()];
        let mut chains: Vec<(usize, Word, usize)> = Vec::new();
        for (i, (o, _)) in self.starts.iter().enumerate() {
            let (k, s) = open_at[o];
            let f = fl[k].0;
            used[k] = true;
            if let Head::Delta(_) = f.head {
                let Label::Open(e) = f.args[1 - s] else {
                    return Err(r("flavour_type", format!("{f}: a delta with a summed label")));
                };
                let j = end_index(&e).ok_or_else(|| r("flavour_labels", format!("{f}: a path from a start to a start label")))?;
                chains.push((i, Vec::new(), j));
                continue;
            }
            if s != 0 {
                return Err(r("flavour_type", format!("{f}: a start label on a letter's column")));
            }
            let mut word = vec![letter(k).ok_or_else(|| r("flavour_alphabet", format!("{f}: not a letter")))?];
            let mut cur = k;
            let j = loop {
                match fl[cur].0.args[1] {
                    Label::Open(e) => {
                        break end_index(&e)
                            .ok_or_else(|| r("flavour_labels", format!("{}: a path from a start to a start label", fl[cur].0)))?;
                    }
                    Label::Summed(_) => {
                        let (g, q) = other(cur, 1).expect("paired");
                        if q != 0 || matches!(fl[g].0.head, Head::Delta(_)) {
                            return Err(r("flavour_type", format!("{}: a column met by {}", fl[cur].0, fl[g].0)));
                        }
                        if used[g] {
                            return Err(r("flavour_labels", format!("{}: the walk meets a factor twice", fl[g].0)));
                        }
                        used[g] = true;
                        word.push(letter(g).ok_or_else(|| r("flavour_alphabet", format!("{}: not a letter", fl[g].0)))?);
                        cur = g;
                    }
                }
            };
            chains.push((i, word, j));
        }
        // the cycles
        let mut traces: Vec<Word> = Vec::new();
        while let Some(k0) = used.iter().position(|u| !u) {
            let f0 = fl[k0].0;
            if matches!(f0.head, Head::Delta(_)) {
                return Err(r("flavour_labels", format!("{f0}: a delta off the chains (a path between two end labels)")));
            }
            let mut word = Vec::new();
            let mut cur = k0;
            loop {
                used[cur] = true;
                word.push(letter(cur).ok_or_else(|| r("flavour_alphabet", format!("{}: not a letter", fl[cur].0)))?);
                let (g, q) = match fl[cur].0.args[1] {
                    Label::Open(_) => {
                        return Err(r("flavour_labels", format!("{}: a path that ends on a label without a start", fl[cur].0)));
                    }
                    Label::Summed(_) => other(cur, 1).expect("paired"),
                };
                if q != 0 || matches!(fl[g].0.head, Head::Delta(_)) {
                    return Err(r("flavour_type", format!("{}: a column met by {}", fl[cur].0, fl[g].0)));
                }
                if g == k0 {
                    break;
                }
                if used[g] {
                    return Err(r("flavour_labels", format!("{}: the walk meets a factor twice", fl[g].0)));
                }
                cur = g;
            }
            traces.push(canonical_trace(&word));
        }
        // the powers
        let mut powers = BTreeMap::new();
        gauge.dims.symbols.retain(|s, k| {
            if self.symbols.contains(s) {
                powers.insert(s.clone(), *k);
                false
            } else {
                true
            }
        });
        // PLANTS (tests of the numeric check only)
        match self.plant {
            Plant::ReverseFlavourChain => {
                if let Some(c) = chains.iter_mut().find(|c| c.1.len() > 1) {
                    c.1.reverse(); // PLANT: one chain read backwards
                }
            }
            Plant::DropFlavourPower => powers.clear(), // PLANT: N_g dropped
            Plant::SwapFlavourTraces => {
                // PLANT: the letters of the first two matrices exchanged in every trace
                let names: BTreeSet<String> = self.alphabet.letters.keys().map(|l| l.name.clone()).collect();
                let mut it = names.into_iter();
                if let (Some(a), Some(b)) = (it.next(), it.next()) {
                    for t in traces.iter_mut() {
                        for l in t.iter_mut() {
                            if l.name == a {
                                l.name = b.clone();
                            } else if l.name == b {
                                l.name = a.clone();
                            }
                        }
                        *t = canonical_trace(t);
                    }
                }
            }
            _ => {}
        }
        let mut flavour = FlavourFactor {
            powers,
            structure: Structure { chains, traces },
        }
        .canonical()
        .map_err(|e| r(e.name, e.detail))?;
        if self.plant == Plant::RotateFlavourTrace
            && let Some(t) = flavour.structure.traces.iter_mut().find(|t| t.len() > 1 && t.iter().any(|l| l != &t[0]))
        {
            t.rotate_left(1); // PLANT: a trace not in its smallest rotation
        }
        if !flavour.is_canonical() {
            return Err(r("flavour_not_canonical", format!("the walk wrote {flavour}")));
        }
        if self.plant == Plant::None {
            let (s, e) = self.label_spaces();
            self.alphabet.check(&flavour, Some((&s, &e))).map_err(|e| r(e.name, e.detail))?;
        }
        Ok(SplitTerm { gauge, flavour })
    }
}

impl FlavourAdmission for FlavourCtx {
    fn admit(&self, text: &str) -> Result<(), String> {
        self.admit_text(text).map(|_| ()).map_err(|e| e.to_string())
    }
}

/// The form a reader of one class's files takes from the LOADED MODEL: `Plain` without a flavour group, else
/// `Flavoured` with the class's admission (build the context with [`FlavourCtx::new`]).
pub fn value_form(ctx: &Option<FlavourCtx>) -> ValueForm<'_> {
    match ctx {
        None => ValueForm::Plain,
        Some(c) => ValueForm::Flavoured(c),
    }
}
