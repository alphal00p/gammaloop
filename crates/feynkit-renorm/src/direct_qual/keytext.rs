//! The per-graph gate on KEY TEXTS (the form of the required gate in place of C3).
//!
//! For every paired graph with unchanged input, the direct graph's contracted texts are compared with B\*'s CONVERTED
//! texts, invariant by invariant of the class basis (the bases of the two runs are equal by value, Qb-1):
//!
//! - the projected constant: the direct `(0, 0)` against [`project`] of B\*'s diagonal `sum_{r = k >= 1} c[r, k]`;
//! - each open pole `j = 1..=order`: the direct `(0, j)` against `sum_{k - r = j} c[r, k]`;
//!
//! all in the `bmhv_blocks` canonical form. A readout is EQUAL when its texts are the same bytes (canonical text of
//! every invariant), else when they are equal after expansion and the canonical renaming of summed labels
//! (`summed_labels::equal`), else when BOTH deciders of the crate's text zero decision say that the difference is zero
//! ([`TextDecider`]; one decider alone is undecided and fails by name). Fits stay at CLASS level (the sum identity that
//! binds the per-graph lines to the class records, the share identity on the class sums, the rows).
//!
//! # `P` on building-block text ([`project`])
//!
//! ONE function. In a key of the `bmhv_blocks` form every full-dimensional external object is written by its barred and
//! hatted parts (`pbar + phat`, `gbar + ghat`, `dot(P(i, mink(4)), ..) + dot(P(i, mink(dh)), ..)`, `PiBar`/`PiHat`
//! embeddings of an open full index into a summed barred or hatted one). The four-dimensional projection (Idenso's
//! `BmhvSpaces::physical_projection`: a term with a hatted external object vanishes, every full slot becomes barred, a
//! summed full or hatted index is refused) is then, on such a text, term by term:
//!
//! - a monomial holding a HATTED object is dropped: `phat`, `qhat`, `ghat`, `PiHat`, a hatted scalar product
//!   `dot(.., mink(dh))`, a hatted momentum `P(i, mink(dh, x))` / `Q(e, mink(dh, x))`, a Levi-Civita tensor with a hatted
//!   argument (it lives on the barred subspace), a free hatted index;
//! - a monomial whose hatted index is SUMMED between objects that are not hatted external objects (two hatted gamma
//!   matrices) is refused by name (`SummedHattedIndex`: Idenso refuses it as `OpenDummy`; the key writer moves every
//!   such contraction into the tag's power, so a key never holds one);
//! - every other monomial is kept AS WRITTEN: its open full indices are already carried by barred blocks (`pbar`,
//!   `gbar`, `PiBar`, the barred part of `levi_civita`'s open slots), which the projection leaves as they are;
//! - a full slot outside a block, a compact full vector, a head or symbol the function does not know, a regulator
//!   (`dh`, `d`, `eps`, `eta`) as a scalar, a non-integer power: refused by name, never dropped and never kept silently.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::{Comparison, DeciderAnswer, Kind, Outcome, QualError, Res};
use crate::direct::{DirectCertificate, DataForm};
use crate::networks::formats::{ContractedKey, ContractedLine, ContractedValue};

// ============================================================================================ P

/// The full dimension of an open index in a key text.
pub const FULL_DIMENSION: &str = "gammalooprs::dim";

/// The hatted dimension in a key text.
pub const HATTED_DIMENSION: &str = "UFO::dh";

/// Barred blocks with an open full index: kept by [`project`].
pub const BARRED_BLOCKS: [&str; 4] = ["gammalooprs::pbar", "gammalooprs::qbar", "gammalooprs::gbar", "spenso::PiBar"];

/// Hatted blocks: a monomial holding one is dropped by [`project`].
pub const HATTED_BLOCKS: [&str; 4] = ["gammalooprs::phat", "gammalooprs::qhat", "gammalooprs::ghat", "spenso::PiHat"];

/// The momenta of a key text (`P(i, ..)` external, `Q(e, ..)` an edge's).
pub const MOMENTA: [&str; 2] = ["gammalooprs::P", "gammalooprs::Q"];

/// Spinor structures (two spinor slots `bis(4, ..)`): kept.
pub const SPINOR_HEADS: [&str; 3] = ["spenso::gamma5", "spenso::projm", "spenso::projp"];

/// The gamma matrix (`gamma(bis(4, a), bis(4, b), mink(R, x))`).
pub const GAMMA: &str = "spenso::gamma";

/// The scalar product of two compact vectors.
pub const DOT: &str = "spenso::dot";

/// The Levi-Civita tensor of the key form (`levi_civita(0, 1, 2, 3) = +1`, barred).
pub const LEVI_CIVITA: &str = "gammalooprs::levi_civita";

/// The coupling-label carrier `lab(row, occurrence)` (a scalar).
pub const LABEL: &str = "UFO::lab";

/// The scalars of a regulator: refused as a factor of a key (`dh = -2 eps` is the tag's power, never a factor).
pub const REGULATORS: [&str; 11] = ["dh", "d", "eps", "eta", "ep", "epsilon", "dim", "mUV", "mUVexp", "mu_r", "mu"];

/// The scalars a key text may hold beside numbers, `pi` and the label carrier: the `UFO::` symbols the run model names
/// as a parameter or a coupling (an ALLOW-list; every other `UFO::` symbol is `UnknownSymbol`), less the regulators
/// ([`REGULATORS`]) and the evanescent tag the model file declares (`regularization.evanescent_tag`, refused as
/// `RegulatorInText`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Scalars {
    allowed: BTreeSet<String>,
    tag: Option<String>,
}

impl Scalars {
    /// The allow-list `names` (bare names, as `g_s` for `UFO::g_s`) and the declared tag `tag`.
    #[must_use]
    pub fn new<S: Into<String>>(names: impl IntoIterator<Item = S>, tag: Option<String>) -> Self {
        Self { allowed: names.into_iter().map(Into::into).collect(), tag }
    }

    /// The scalars of a model file (format 2): its parameters' and couplings' names, and its declared tag.
    ///
    /// # Errors
    ///
    /// The model file does not load in FeynKit.
    pub fn of_model_text(model_text: &str) -> Result<Self, String> {
        let m = feynkit_model::Model::from_json(model_text).map_err(|e| format!("the model file does not load: {e}"))?;
        let names = m.parameters().iter().map(|p| p.name.clone()).chain(m.couplings().iter().map(|c| c.name.clone()));
        Ok(Self::new(names, crate::direct::declared_tag(model_text)))
    }
}

/// What [`project`] did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Projected {
    /// The projected text (the kept monomials, expanded).
    pub value: Atom,
    /// Monomials read (after expansion).
    pub terms: usize,
    /// Monomials dropped (a hatted object).
    pub dropped: usize,
}

fn refuse(reason: &'static str, detail: String, term: AtomView<'_>) -> QualError {
    let t = term.to_canonical_string();
    QualError::ProjectionRefused { reason: reason.to_owned(), detail: format!("{detail} (in the monomial {t:.300})") }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Space {
    Bar,
    Hat,
    Full,
}

/// The state of one monomial.
#[derive(Default)]
struct Mono {
    hatted_external: bool,
    hatted_slots: BTreeMap<String, usize>,
    /// Every full open-index label of a block (pbar, qbar, gbar, PiBar, phat, qhat, ghat, PiHat, levi_civita).
    full_slots: BTreeMap<String, usize>,
    /// The full labels of each hatted block (it is a hatted EXTERNAL object when one of them is free, as Idenso's
    /// `PiHat` with a free full index).
    hatted_blocks: Vec<Vec<String>>,
}

fn name(s: Symbol) -> String {
    s.get_name().to_owned()
}

/// `mink(R)` or `mink(R, label)`: the space and the label.
fn mink<'a>(v: AtomView<'a>, term: AtomView<'_>) -> Res<(Space, Option<AtomView<'a>>)> {
    let AtomView::Fun(f) = v else {
        return Err(refuse("MalformedSlot", format!("{} is not a Minkowski slot", v.to_canonical_string()), term));
    };
    if name(f.get_symbol()) != "spenso::mink" || !(1..=2).contains(&f.get_nargs()) {
        return Err(refuse("MalformedSlot", format!("{} is not a Minkowski slot", v.to_canonical_string()), term));
    }
    let dim = f.get(0);
    let space = match dim {
        AtomView::Num(_) if i64::try_from(dim) == Ok(4) => Space::Bar,
        AtomView::Var(s) if name(s.get_symbol()) == HATTED_DIMENSION => Space::Hat,
        AtomView::Var(s) if name(s.get_symbol()) == FULL_DIMENSION => Space::Full,
        _ => {
            return Err(refuse("UnknownDimension", format!("the Minkowski dimension {}", dim.to_canonical_string()), term));
        }
    };
    let label = (f.get_nargs() == 2).then(|| f.get(1));
    if let Some(l) = label {
        slot_label(l, term)?;
    }
    Ok((space, label))
}

/// A slot's label as the key writer writes it: a plain symbol (a dummy index `spenso::d_N`) or a half-edge
/// `gammalooprs::hedge(i, j)` of two integers; anything else is `MalformedSlot`.
fn slot_label(l: AtomView<'_>, term: AtomView<'_>) -> Res<()> {
    let ok = match l {
        AtomView::Var(s) => s.get_symbol() != Symbol::PI && !name(s.get_symbol()).starts_with("UFO::"),
        AtomView::Fun(h) => {
            name(h.get_symbol()) == "gammalooprs::hedge"
                && h.get_nargs() == 2
                && h.iter().all(|a| matches!(a, AtomView::Num(_)) && i64::try_from(a).is_ok())
        }
        _ => false,
    };
    if ok {
        Ok(())
    } else {
        Err(refuse("MalformedSlot", format!("the slot label {} (a symbol or hedge(i, j) of two integers)", l.to_canonical_string()), term))
    }
}

fn bis(v: AtomView<'_>, term: AtomView<'_>) -> Res<()> {
    if let AtomView::Fun(f) = v
        && name(f.get_symbol()) == "spenso::bis"
        && f.get_nargs() == 2
        && i64::try_from(f.get(0)) == Ok(4)
    {
        return slot_label(f.get(1), term);
    }
    Err(refuse("MalformedSlot", format!("{} is not a spinor slot bis(4, ..)", v.to_canonical_string()), term))
}

/// A momentum `P(i, mink(R))` (compact) or `P(i, mink(R, x))` (indexed): its space and label.
fn momentum<'a>(v: AtomView<'a>, term: AtomView<'_>) -> Res<Option<(Space, Option<AtomView<'a>>)>> {
    let AtomView::Fun(f) = v else { return Ok(None) };
    if !MOMENTA.contains(&name(f.get_symbol()).as_str()) {
        return Ok(None);
    }
    // the momentum's index an integer (not 1/2, not i)
    if f.get_nargs() != 2 || !matches!(f.get(0), AtomView::Num(_)) || i64::try_from(f.get(0)).is_err() {
        return Err(refuse("MalformedBlock", format!("the momentum {}", v.to_canonical_string()), term));
    }
    Ok(Some(mink(f.get(1), term)?))
}

impl Mono {
    fn full_slot(&mut self, label: AtomView<'_>) -> String {
        let l = label.to_canonical_string();
        *self.full_slots.entry(l.clone()).or_default() += 1;
        l
    }

    fn hatted_slot(&mut self, label: AtomView<'_>) {
        *self.hatted_slots.entry(label.to_canonical_string()).or_default() += 1;
    }

    /// One factor (not a product, not a sum).
    fn factor(&mut self, v: AtomView<'_>, term: AtomView<'_>, sc: &Scalars) -> Res<()> {
        match v {
            AtomView::Num(_) => Ok(()),
            AtomView::Var(s) => {
                let sym = s.get_symbol();
                if sym == Symbol::PI {
                    return Ok(());
                }
                let n = name(sym);
                let last = n.rsplit("::").next().unwrap_or(&n);
                if REGULATORS.contains(&last) || sc.tag.as_deref() == Some(last) {
                    return Err(refuse("RegulatorInText", format!("the scalar {n}"), term));
                }
                if n.strip_prefix("UFO::").is_some_and(|b| !b.contains("::") && sc.allowed.contains(b)) {
                    return Ok(());
                }
                Err(refuse("UnknownSymbol", format!("{n} (not a parameter or coupling of the model)"), term))
            }
            AtomView::Pow(p) => {
                let (base, exp) = p.get_base_exp();
                let Ok(e) = i64::try_from(exp) else {
                    return Err(refuse("NonIntegerPower", format!("the exponent {}", exp.to_canonical_string()), term));
                };
                if matches!(base, AtomView::Fun(_)) && e < 0 {
                    return Err(refuse("NegativePowerOfAnObject", format!("{}", v.to_canonical_string()), term));
                }
                // a power of an object other than a scalar product or the label carrier (a gamma matrix, a barred
                // momentum component, a spinor structure) is not a key's form
                if e != 1
                    && let AtomView::Fun(bf) = base
                    && ![DOT, LABEL].contains(&name(bf.get_symbol()).as_str())
                {
                    return Err(refuse("PowerOfAnIndexedObject", v.to_canonical_string(), term));
                }
                let before = (self.hatted_slots.clone(), self.full_slots.clone(), self.hatted_blocks.len());
                self.factor(base, term, sc)?;
                // a power of an object with a label (a summed hatted or full index, a block) is not a key's form
                if e != 1 && (self.hatted_slots != before.0 || self.full_slots != before.1 || self.hatted_blocks.len() != before.2) {
                    return Err(refuse("PowerOfAnIndexedObject", v.to_canonical_string(), term));
                }
                Ok(())
            }
            AtomView::Fun(f) => self.function(v, f.get_symbol(), term),
            AtomView::Mul(_) | AtomView::Add(_) => {
                Err(refuse("MalformedBlock", format!("a nested sum or product {}", v.to_canonical_string()), term))
            }
        }
    }

    fn function(&mut self, v: AtomView<'_>, head: Symbol, term: AtomView<'_>) -> Res<()> {
        let AtomView::Fun(f) = v else { unreachable!("a function") };
        let h = name(head);
        let args: Vec<AtomView<'_>> = f.iter().collect();
        let malformed = |why: &str| refuse("MalformedBlock", format!("{h}: {why}: {}", v.to_canonical_string()), term);
        // every block validated, hatted ones too, before anything is dropped; the full labels counted
        let open_full = |m: &mut Self, a: AtomView<'_>| -> Res<String> {
            match mink(a, term)? {
                (Space::Full, Some(l)) => Ok(m.full_slot(l)),
                _ => Err(malformed("a slot is not an open full index")),
            }
        };
        match h.as_str() {
            "gammalooprs::pbar" | "gammalooprs::qbar" | "gammalooprs::phat" | "gammalooprs::qhat" => {
                if args.len() != 2 || !matches!(args[0], AtomView::Num(_)) || i64::try_from(args[0]).is_err() {
                    return Err(malformed("not (integer index, open slot)"));
                }
                let l = open_full(self, args[1])?;
                if HATTED_BLOCKS.contains(&h.as_str()) {
                    self.hatted_blocks.push(vec![l]);
                }
                Ok(())
            }
            "gammalooprs::gbar" | "gammalooprs::ghat" => {
                if args.len() != 2 {
                    return Err(malformed("not two slots"));
                }
                let mut ls = Vec::new();
                for a in &args {
                    ls.push(open_full(self, *a)?);
                }
                if HATTED_BLOCKS.contains(&h.as_str()) {
                    self.hatted_blocks.push(ls);
                }
                Ok(())
            }
            "spenso::PiBar" | "spenso::PiHat" => {
                if args.len() != 2 {
                    return Err(malformed("not two slots"));
                }
                let l = open_full(self, args[0])?;
                let want = if h == "spenso::PiBar" { Space::Bar } else { Space::Hat };
                match mink(args[1], term)? {
                    // the hatted port is counted as Idenso counts every explicit hatted slot: a hatted index summed
                    // through two embeddings is summed, not free
                    (Space::Hat, Some(sub)) if want == Space::Hat => self.hatted_slot(sub),
                    (s, Some(_)) if s == want => {}
                    _ => return Err(malformed("its second slot is not an index of its subspace")),
                }
                if h == "spenso::PiHat" {
                    self.hatted_blocks.push(vec![l]);
                }
                Ok(())
            }
            "gammalooprs::P" | "gammalooprs::Q" => match momentum(v, term)? {
                Some((Space::Bar, Some(_))) => Ok(()),
                Some((Space::Hat, Some(_))) => {
                    self.hatted_external = true;
                    Ok(())
                }
                Some((Space::Bar | Space::Hat, None)) => Err(malformed("a lone compact momentum (a compact vector stands only in dot, gamma or levi_civita)")),
                Some((Space::Full, _)) => Err(refuse("FullSlotOutsideABlock", format!("the full momentum {}", v.to_canonical_string()), term)),
                None => Err(malformed("not a momentum")),
            },
            DOT => {
                if args.len() != 2 {
                    return Err(malformed("not two vectors"));
                }
                let mut spaces = Vec::new();
                for a in &args {
                    match momentum(*a, term)? {
                        Some((s, None)) => spaces.push(s),
                        _ => return Err(malformed("an argument is not a compact momentum")),
                    }
                }
                if spaces.contains(&Space::Full) {
                    return Err(refuse("FullSlotOutsideABlock", format!("the full scalar product {}", v.to_canonical_string()), term));
                }
                if spaces.contains(&Space::Hat) {
                    self.hatted_external = true;
                }
                Ok(())
            }
            GAMMA => {
                if args.len() != 3 {
                    return Err(malformed("not (bis, bis, slot)"));
                }
                bis(args[0], term)?;
                bis(args[1], term)?;
                if let Some((s, label)) = momentum(args[2], term)? {
                    // a slashed compact momentum
                    return match (s, label) {
                        (Space::Bar, None) => Ok(()),
                        (Space::Hat, None) => {
                            self.hatted_external = true;
                            Ok(())
                        }
                        _ => Err(refuse("FullSlotOutsideABlock", format!("the gamma matrix {}", v.to_canonical_string()), term)),
                    };
                }
                match mink(args[2], term)? {
                    (Space::Bar, Some(_)) => Ok(()),
                    (Space::Hat, Some(l)) => {
                        self.hatted_slot(l);
                        Ok(())
                    }
                    _ => Err(refuse("FullSlotOutsideABlock", format!("the gamma matrix {}", v.to_canonical_string()), term)),
                }
            }
            "spenso::gamma5" | "spenso::projm" | "spenso::projp" => {
                if args.len() != 2 {
                    return Err(malformed("not two spinor slots"));
                }
                bis(args[0], term)?;
                bis(args[1], term)
            }
            LEVI_CIVITA => {
                if args.len() != 4 {
                    return Err(malformed("not four arguments"));
                }
                for a in &args {
                    if let Some((s, label)) = momentum(*a, term)? {
                        match (s, label) {
                            (Space::Bar, None) => {}
                            (Space::Hat, None) => self.hatted_external = true,
                            _ => return Err(refuse("FullSlotOutsideABlock", format!("the Levi-Civita argument {}", a.to_canonical_string()), term)),
                        }
                        continue;
                    }
                    match mink(*a, term)? {
                        // an open full index of the tensor: its barred part (the tensor is four-dimensional)
                        (Space::Full, Some(l)) => {
                            self.full_slot(l);
                        }
                        (Space::Bar, Some(_)) => {}
                        (Space::Hat, Some(_)) => self.hatted_external = true,
                        _ => return Err(malformed("an argument without a label")),
                    }
                }
                Ok(())
            }
            LABEL => {
                if args.len() == 2 && args.iter().all(|a| matches!(a, AtomView::Num(_)) && i64::try_from(*a).is_ok()) {
                    Ok(())
                } else {
                    Err(refuse("MalformedLabel", format!("the label carrier takes two integers: {}", v.to_canonical_string()), term))
                }
            }
            _ => Err(refuse("UnknownHead", h, term)),
        }
    }
}

/// `P` on building-block text (module docs): the monomials of `text` (expanded) that hold no hatted object, as written.
///
/// # Errors
///
/// `ProjectionRefused` with the reason by name: `UnknownHead`, `UnknownSymbol`, `UnknownDimension`, `RegulatorInText`,
/// `FullSlotOutsideABlock`, `SummedHattedIndex`, `MalformedBlock`, `MalformedSlot`, `NonIntegerPower`,
/// `NegativePowerOfAnObject`, `PowerOfAnIndexedObject`.
pub fn project(text: &Atom, sc: &Scalars) -> Res<Projected> {
    let e = text.expand();
    let terms: Vec<AtomView<'_>> = match e.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        _ if e.is_zero() => Vec::new(),
        v => vec![v],
    };
    let mut out = Projected { terms: terms.len(), ..Projected::default() };
    let mut kept = Vec::new();
    for t in &terms {
        let mut m = Mono::default();
        match t {
            AtomView::Mul(p) => {
                for f in p.iter() {
                    m.factor(f, *t, sc)?;
                }
            }
            v => m.factor(*v, *t, sc)?,
        }
        // Idenso's order (`physical_projection`): a term with a hatted EXTERNAL object vanishes first (a hatted block with
        // a free full index, a hatted momentum, a free hatted index); then a summed full or hatted index is refused
        let free_hatted_block = m.hatted_blocks.iter().any(|ls| ls.iter().any(|l| m.full_slots.get(l) == Some(&1)));
        if m.hatted_external || free_hatted_block || m.hatted_slots.values().any(|n| *n == 1) {
            out.dropped += 1;
            continue;
        }
        if let Some((l, _)) = m.full_slots.iter().find(|(_, n)| **n > 1) {
            return Err(refuse("SummedFullIndex", format!("the full index {l} is summed (Idenso refuses it as OpenDummy; a contracted block is a scalar the key writer never leaves)"), *t));
        }
        if let Some((l, _)) = m.hatted_slots.iter().find(|(_, n)| **n > 1) {
            return Err(refuse("SummedHattedIndex", format!("the hatted index {l} is summed between objects that are not hatted external objects"), *t));
        }
        kept.push(t.to_owned());
    }
    out.value = Atom::add_many(&kept).expand();
    Ok(out)
}

// ============================================================================================ text readouts

/// An invariant of the class basis: `(j, dimension factor as canonical JSON)`.
pub type Inv = (usize, String);

/// The texts of one readout, per invariant (an absent invariant is zero).
pub type Texts = BTreeMap<Inv, Atom>;

/// The readouts of one graph read from its contracted line, per invariant.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TextReadouts {
    /// The projected constant (ghost number one): direct `(0, 0)`; B\* [`project`] of `sum_{r = k >= 1} c[r, k]`.
    pub constant: Option<Texts>,
    /// The open poles: direct `(0, j)`; B\* `sum_{k - r = j} c[r, k]`.
    pub poles: BTreeMap<u32, Texts>,
    /// B\*'s keys with `r > k` (positive powers of `eps` at `eta = eps`), not read: listed.
    pub ignored: Vec<(u32, u32)>,
    /// What [`project`] did on B\*'s diagonal (monomials read, dropped), per invariant.
    pub projection: Vec<Value>,
}

impl TextReadouts {
    /// The readouts' names and texts, the constant first.
    #[must_use]
    pub fn named(&self) -> Vec<(String, &Texts)> {
        let mut out = Vec::new();
        if let Some(c) = &self.constant {
            out.push(("constant".to_owned(), c));
        }
        for (j, p) in &self.poles {
            out.push((format!("pole {j}"), p));
        }
        out
    }
}

fn inv_of(j: usize, dimension_factor: &BTreeMap<String, u32>) -> Inv {
    (j, serde_json::to_string(dimension_factor).unwrap_or_default())
}

fn parse(text: &str, what: &str) -> Res<Atom> {
    crate::summed_labels::parse(text).map_err(|e| QualError::RecordMalformed { what: what.to_owned(), detail: e.to_string() })
}

fn add_to(m: &mut Texts, inv: Inv, a: Atom) {
    let slot = m.entry(inv).or_insert(Atom::Zero);
    *slot = &*slot + &a;
}

/// B\*'s converted readouts of one contracted line (tagged form) at order `order` (module docs).
///
/// # Errors
///
/// `RecordMalformed` (a direct line, a key beyond the order, an unparsable value); `ProjectionRefused`.
pub fn bstar_text_readouts(line: &ContractedLine, form: DataForm, order: u32, ghost_one: bool, what: &str, sc: &Scalars) -> Res<TextReadouts> {
    bstar_key_readouts(&line.keys, form, order, ghost_one, what, sc)
}

fn bstar_key_readouts(keys: &[ContractedKey], form: DataForm, order: u32, ghost_one: bool, what: &str, sc: &Scalars) -> Res<TextReadouts> {
    if form.is_direct() {
        return Err(QualError::RecordMalformed { what: what.to_owned(), detail: "a direct line where B*'s tagged line is read".into() });
    }
    let mut out = TextReadouts::default();
    let mut diagonal = Texts::new();
    for j in 1..=order {
        out.poles.insert(j, Texts::new());
    }
    for key in keys {
        let (r, k) = (key.r, key.k);
        if (r, k) == (0, 0) {
            return Err(QualError::RecordMalformed { what: what.to_owned(), detail: "a B* key (0, 0) (a tagged key has k >= 1; refused, never dropped)".into() });
        }
        if r > k {
            out.ignored.push((r, k));
            continue;
        }
        if k > order {
            return Err(QualError::RecordMalformed { what: what.to_owned(), detail: format!("the key ({r}, {k}) is beyond the order {order}") });
        }
        for v in &key.by_invariant {
            let a = parse(&v.value, &format!("{what} key ({r}, {k}) j {}", v.j))?;
            let inv = inv_of(v.j, &v.dimension_factor);
            if k > r {
                add_to(out.poles.get_mut(&(k - r)).ok_or_else(|| QualError::RecordMalformed { what: what.to_owned(), detail: format!("pole {}", k - r) })?, inv.clone(), a.clone());
            }
            if r == k && k >= 1 {
                add_to(&mut diagonal, inv, a);
            }
        }
    }
    if ghost_one {
        let mut c = Texts::new();
        for (inv, a) in diagonal {
            let p = project(&a, sc).map_err(|e| match e {
                QualError::ProjectionRefused { reason, detail } => QualError::ProjectionRefused { reason, detail: format!("{what} j {}: {detail}", inv.0) },
                e => e,
            })?;
            out.projection.push(json!({"j": inv.0, "dimension_factor": inv.1, "terms": p.terms, "dropped": p.dropped}));
            if !p.value.is_zero() {
                c.insert(inv, p.value);
            }
        }
        out.constant = Some(c);
    }
    Ok(out)
}

/// The direct readouts of one contracted line (direct form) at order `order`: `pole(j) = (0, j)`, `constant() = (0, 0)`
/// (absent: zero) of a certified constant.
///
/// # Errors
///
/// `RecordMalformed` (a tagged line, a key with `r != 0` or beyond the order, a constant on a ghost-zero graph);
/// `ConstantNotCertified`.
pub fn direct_text_readouts(line: &ContractedLine, form: DataForm, order: u32, ghost_one: bool, what: &str, sc: &Scalars) -> Res<TextReadouts> {
    direct_key_readouts(&line.keys, form, order, ghost_one, what, sc)
}

fn direct_key_readouts(keys: &[ContractedKey], form: DataForm, order: u32, ghost_one: bool, what: &str, sc: &Scalars) -> Res<TextReadouts> {
    let DataForm::Direct { constant, .. } = form else {
        return Err(QualError::RecordMalformed { what: what.to_owned(), detail: "a tagged line where the direct line is read".into() });
    };
    let certified = if ghost_one {
        matches!(constant, DirectCertificate::Complete | DirectCertificate::ZeroConvergentRoot)
    } else {
        constant == DirectCertificate::NotRequested
    };
    if !certified {
        return Err(QualError::ConstantNotCertified { graph: what.to_owned(), certificate: constant.label().to_owned(), ghost_one });
    }
    let mut out = TextReadouts::default();
    for j in 1..=order {
        out.poles.insert(j, Texts::new());
    }
    let mut c = Texts::new();
    for key in keys {
        let (r, k) = (key.r, key.k);
        // the certificate's key invariant: no key under zero_convergent_root, (0, 0) only under complete
        let (ri, ki) = (i32::try_from(r).unwrap_or(i32::MAX), i32::try_from(k).unwrap_or(i32::MAX));
        crate::direct::admit_key(form, ri, ki, order).map_err(|e| QualError::RecordMalformed { what: what.to_owned(), detail: e.to_string() })?;
        if r != 0 || k > order || (k == 0 && !ghost_one) {
            return Err(QualError::RecordMalformed { what: what.to_owned(), detail: format!("the direct key ({r}, {k}) at order {order}, ghost number {}", u8::from(ghost_one)) });
        }
        for v in &key.by_invariant {
            let a = parse(&v.value, &format!("{what} key ({r}, {k}) j {}", v.j))?;
            let inv = inv_of(v.j, &v.dimension_factor);
            if k == 0 {
                add_to(&mut c, inv, a);
            } else {
                add_to(out.poles.get_mut(&k).ok_or_else(|| QualError::RecordMalformed { what: what.to_owned(), detail: format!("pole {k}") })?, inv, a);
            }
        }
    }
    if ghost_one {
        // the direct constant is the PROJECTED one already: P drops nothing of it, checked per graph by name, not only
        // as a difference against P(B*)
        for ((j, _), a) in &c {
            let p = project(a, sc).map_err(|e| match e {
                QualError::ProjectionRefused { reason, detail } => QualError::ProjectionRefused { reason, detail: format!("{what} (0, 0) j {j}: {detail}") },
                e => e,
            })?;
            if p.dropped > 0 {
                return Err(QualError::RecordMalformed {
                    what: what.to_owned(),
                    detail: format!("DirectConstantNotProjected: the direct (0, 0) of j {j} holds {} monomial(s) with a hatted object (refused)", p.dropped),
                });
            }
        }
        out.constant = Some(c);
    }
    Ok(out)
}

// ============================================================================================ comparing texts

/// Both deciders of the crate's text zero decision on the difference of two readouts ([`compare_texts`]' step 3).
pub trait TextDecider {
    /// The answers on `difference` (per invariant; absent: zero) of the pair `(B* id, direct id)`.
    fn answer_texts(&self, pair: (&str, &str), difference: &Texts, what: &str) -> DeciderAnswer;
    /// True when the prime fields are independent of the values' reconstruction.
    fn independent_fields(&self) -> bool;
    /// The gap when they are not.
    fn fields_gap(&self) -> Option<&'static str>;
}

/// The digest of a readout's texts (per invariant, the canonical text), the operand of a decision.
#[must_use]
pub fn texts_sha256(t: &Texts) -> String {
    let v: Vec<Value> = t.iter().map(|((j, df), a)| json!([j, df, a.to_canonical_string()])).collect();
    crate::group_graphs::sha256_hex(serde_json::to_string(&v).unwrap_or_default().as_bytes())
}

fn canonical_string(a: Option<&Atom>) -> String {
    a.map_or_else(|| "0".to_owned(), |x| x.to_canonical_string())
}

/// The comparison of two readouts' texts (module docs): bytes, then expansion and renaming, then BOTH deciders on the
/// difference.
///
/// # Errors
///
/// `FieldsDisagree`.
pub fn compare_texts(decider: &dyn TextDecider, pair: (&str, &str), direct: &Texts, bstar: &Texts, what: &str) -> Res<Comparison> {
    let invs: BTreeSet<&Inv> = direct.keys().chain(bstar.keys()).collect();
    // the operand of every decision, exact ones too: the digest of the two sides' texts
    let operand = crate::group_graphs::sha256_hex(format!("{}\n{}", texts_sha256(direct), texts_sha256(bstar)).as_bytes());
    let mut out = Comparison { what: what.to_owned(), outcome: Outcome::Equal, route: String::new(), fields: Vec::new(), operand: Some(operand) };
    if invs.iter().all(|i| canonical_string(direct.get(*i)) == canonical_string(bstar.get(*i))) {
        out.route = "bytes".into();
        return Ok(out);
    }
    let mut difference = Texts::new();
    for i in &invs {
        let (a, b) = (direct.get(*i).cloned().unwrap_or(Atom::Zero), bstar.get(*i).cloned().unwrap_or(Atom::Zero));
        if crate::summed_labels::equal(&a, &b).unwrap_or(false) {
            continue;
        }
        difference.insert((*i).clone(), (&a - &b).expand());
    }
    if difference.is_empty() {
        out.route = "expansion and renaming".into();
        return Ok(out);
    }
    let ans = decider.answer_texts(pair, &difference, what);
    if let Some(r) = &ans.fields_refusal {
        return Err(QualError::FieldsDisagree { what: what.to_owned(), fields: r.clone() });
    }
    let answered: BTreeSet<bool> = ans.fields.iter().filter_map(|(_, z)| *z).collect();
    if answered.len() > 1 {
        return Err(QualError::FieldsDisagree {
            what: what.to_owned(),
            fields: ans.fields.iter().map(|(f, z)| format!("{f}: {z:?}")).collect::<Vec<_>>().join("; "),
        });
    }
    out.fields = ans.fields.clone();
    let said: Vec<Option<bool>> = ans.deciders.iter().map(|(_, z)| *z).collect();
    if said.len() >= 2 && said.iter().all(|z| *z == Some(true)) {
        out.route = format!("both deciders ({})", ans.record);
    } else if said.len() >= 2 && said.iter().all(|z| *z == Some(false)) {
        out.outcome = Outcome::Different;
        out.route = format!("both deciders: a non-zero witness ({})", ans.record);
    } else {
        out.outcome = Outcome::Undecided;
        out.route = format!(
            "UndecidedOneDecider: {} ({})",
            ans.deciders
                .iter()
                .map(|(n, z)| format!("{n}: {}", z.map_or("no answer", |z| if z { "zero" } else { "non-zero" })))
                .collect::<Vec<_>>()
                .join(", "),
            ans.record
        );
    }
    Ok(out)
}

/// The crate's text zero decision on a difference of readouts of one class (production): the difference written as a
/// one-graph class record (the B\* class record `record` with one key holding the difference per invariant, the B\*
/// graph's entry), read by the run model's reader (`template`: `ClassRecordSource::class_atoms`, the translation the
/// fits use) on the class's standard legs, then both rules of the interim rule
/// (`mu_ladder::order_l::text_zero_rules`: the dimension rule on exact fingerprints in the four fields of
/// `exact::decision_fields`; the exact reduction with the group step).
pub struct CrateTextDecider<'a, 'm> {
    /// The run model.
    pub model: &'m crate::spec::Model,
    /// The reader of the run's class records.
    pub template: &'a crate::forest_keys::class_records::ClassRecordSource<'m>,
    /// The B\* class record (JSON).
    pub record: &'a Value,
}

impl CrateTextDecider<'_, '_> {
    fn difference_record(&self, bstar_id: &str, difference: &Texts) -> Result<String, String> {
        difference_document(self.record, bstar_id, difference)
    }
}

/// The difference of two readouts as a one-graph class record: the class record `record` with one key `(0, 1)` holding
/// `difference` per invariant and its graph `bstar_id`. A direct record certified `zero_convergent_root` admits no key,
/// so the document's header says `complete` (option C against A on such a class).
///
/// # Errors
///
/// No graph `bstar_id`; an unbound dimension factor; the canonical form of the difference.
pub fn difference_document(record: &Value, bstar_id: &str, difference: &Texts) -> Result<String, String> {
    {
        let graph = record["graphs"]
            .as_array()
            .and_then(|g| g.iter().find(|x| x["id"] == bstar_id))
            .cloned()
            .ok_or_else(|| format!("the B* class record has no graph {bstar_id}"))?;
        let mut by = Vec::new();
        for ((j, df), a) in difference {
            if df != "{}" {
                return Err(format!("j {j}: an unbound dimension factor {df} (the difference record does not bind it)"));
            }
            // the key writer's form (one canonical form of summed labels), which the reader requires of a record
            let text = crate::summed_labels::canonical(a, crate::summed_labels::Vocabulary::Forest)
                .map_err(|e| format!("j {j}: the canonical form of the difference: {e}"))?
                .to_canonical_string();
            by.push(json!({"j": j, "dimension_factor": {}, "value": text, "terms": 1}));
        }
        let mut doc = record.clone();
        if doc["header"]["constant"] == json!(DirectCertificate::ZeroConvergentRoot.label()) {
            doc["header"]["constant"] = json!(DirectCertificate::Complete.label());
        }
        doc["keys"] = json!([{"r": 0, "k": 1, "by_invariant": by}]);
        doc["keys_zero_in_sum"] = json!([]);
        doc["graphs"] = json!([graph]);
        doc["c12"] = json!({"cleaned": 0, "summary": null, "unclean": 0});
        serde_json::to_string(&doc).map_err(|e| e.to_string())
    }
}

impl TextDecider for CrateTextDecider<'_, '_> {
    fn answer_texts(&self, pair: (&str, &str), difference: &Texts, what: &str) -> DeciderAnswer {
        let fields = crate::exact::decision_fields_text();
        let refused = |why: String| DeciderAnswer {
            deciders: vec![(super::DIMENSION_RULE.into(), None), (super::EXACT_REDUCTION.into(), None)],
            fields: vec![(fields.clone(), None)],
            fields_refusal: None,
            record: format!("{what}: the difference was not decided: {why}"),
        };
        let text = match self.difference_record(pair.0, difference) {
            Ok(t) => t,
            Err(e) => return refused(e),
        };
        let mut src = self.template.without_records();
        let fields = match src.add(&text) {
            Ok(f) => f,
            Err(e) => return refused(format!("the reader refused the difference record: {e}")),
        };
        let legs = match crate::functional::standard_legs(self.model.fields(), &fields) {
            Ok(l) => l,
            Err(e) => return refused(format!("the class legs: {e}")),
        };
        let atom = match src.class_atoms(&fields, &legs) {
            Ok((_, keys)) => keys.get(&(0, 1)).cloned().unwrap_or(Atom::Zero),
            Err(e) => return refused(format!("the reader's translation: {e}")),
        };
        let (dims, full, _) = crate::mu_ladder::order_l::text_zero_rules(self.model, &fields, &legs, &atom, &crate::exact::ZeroFields::standard());
        let z = |r: &Result<(bool, String), String>| r.as_ref().ok().map(|x| x.0);
        let fields_refusal = dims.as_ref().err().filter(|e| {
            ["FieldsDisagree", "StandardPairDisagree", "IndependentPairDisagree"].iter().any(|n| e.starts_with(n))
        });
        DeciderAnswer {
            deciders: vec![(super::DIMENSION_RULE.into(), z(&dims)), (super::EXACT_REDUCTION.into(), z(&full))],
            fields: super::per_field(z(&dims)),
            fields_refusal: fields_refusal.cloned(),
            record: format!(
                "{what}: dimension rule {}; exact reduction {}",
                dims.as_ref().map_or_else(|e| format!("refused: {e}"), |(z, d)| format!("{} ({d})", if *z { "zero" } else { "non-zero" })),
                full.as_ref().map_or_else(|e| format!("refused: {e}"), |(z, d)| format!("{} ({d})", if *z { "zero" } else { "non-zero" }))
            ),
        }
    }

    fn independent_fields(&self) -> bool {
        true
    }

    fn fields_gap(&self) -> Option<&'static str> {
        None
    }
}

// ============================================================================================ the class sums

/// A class record's keys (`keys[].by_invariant[].{j, dimension_factor, value}`) as contracted keys.
///
/// # Errors
///
/// `RecordMalformed` (a key without integer `r`, `k`, or a value without `j` or text).
pub fn record_keys(record: &Value, what: &str) -> Res<Vec<ContractedKey>> {
    let bad = |d: &str| QualError::RecordMalformed { what: what.to_owned(), detail: format!("the class record's keys: {d}") };
    let mut out = Vec::new();
    for key in record["keys"].as_array().ok_or_else(|| bad("no keys list"))? {
        let (Some(r), Some(k)) = (key["r"].as_u64(), key["k"].as_u64()) else { return Err(bad("a key without integer r and k")) };
        let mut by = Vec::new();
        for v in key["by_invariant"].as_array().ok_or_else(|| bad("a key without by_invariant"))? {
            let (Some(j), Some(t)) = (v["j"].as_u64(), v["value"].as_str()) else { return Err(bad("a value without j or text")) };
            let dimension_factor: BTreeMap<String, u32> =
                serde_json::from_value(v["dimension_factor"].clone()).map_err(|e| bad(&format!("a dimension factor: {e}")))?;
            by.push(ContractedValue { j: usize::try_from(j).map_err(|_| bad("j"))?, dimension_factor, flavour: None, value: t.to_owned() });
        }
        out.push(ContractedKey { r: u32::try_from(r).map_err(|_| bad("r"))?, k: u32::try_from(k).map_err(|_| bad("k"))?, by_invariant: by });
    }
    Ok(out)
}

/// The readouts of a class record (`form`: B\*'s tagged record read as [`bstar_text_readouts`] reads a line, a
/// direct one as [`direct_text_readouts`]), on its key texts: no fit.
///
/// # Errors
///
/// The readouts' refusals.
pub fn record_readouts(record: &Value, form: DataForm, order: u32, ghost_one: bool, sc: &Scalars, what: &str) -> Res<TextReadouts> {
    let keys = record_keys(record, what)?;
    if form.is_direct() {
        direct_key_readouts(&keys, form, order, ghost_one, what, sc)
    } else {
        bstar_key_readouts(&keys, form, order, ghost_one, what, sc)
    }
}

/// The class-level share identity on the KEY TEXTS of the two bound class records (no fit of one class, which does
/// not separate the basis elements a class shares with others at stages 4-5): each readout of the record `other` (the
/// direct one: `(0, j)`, `(0, 0)`) against the record `base`'s (B\*'s: `pole(j) = sum_{k-r=j} c[r, k]`, constant
/// `P(sum_{r=k>=1} c[r, k])`; or option A's direct one), each record with its form, compared by [`compare_texts`]
/// (bytes, expansion and renaming, both deciders in the four fields). The decider's difference record takes `base`'s
/// graph of most loops.
///
/// # Errors
///
/// A readout refused on either record (by name), `FieldsDisagree`.
#[allow(clippy::too_many_arguments)]
pub fn class_text_share(
    decider: &dyn TextDecider,
    base: (&Value, DataForm),
    other: (&Value, DataForm),
    order: u32,
    ghost_one: bool,
    sc: &Scalars,
    class: &str,
) -> Result<Vec<Comparison>, String> {
    let bw = format!("class {class}: the base class record");
    let dw = format!("class {class}: the compared class record");
    let b = record_readouts(base.0, base.1, order, ghost_one, sc, &bw).map_err(|e| format!("base: {e}"))?;
    let d = record_readouts(other.0, other.1, order, ghost_one, sc, &dw).map_err(|e| format!("compared: {e}"))?;
    let graph = base.0["graphs"]
        .as_array()
        .and_then(|g| g.iter().max_by_key(|x| x["loops"].as_u64().unwrap_or(0)))
        .and_then(|g| g["id"].as_str())
        .ok_or_else(|| format!("class {class}: the base class record lists no graph"))?
        .to_owned();
    let (nb, nd) = (b.named(), d.named());
    if nb.iter().map(|x| &x.0).ne(nd.iter().map(|x| &x.0)) {
        return Err(format!("class {class}: the class readouts differ in kind"));
    }
    nb.iter()
        .zip(&nd)
        .map(|((n, tb), (_, td))| {
            compare_texts(decider, (&graph, "class"), td, tb, &format!("class {class}: the class sums' {n} (on the class records' key texts)")).map_err(|e| e.to_string())
        })
        .collect()
}

// ============================================================================================ one class

/// One graph's side: its legs as the line writes them (labels of the texts) and its text readouts, or the refusal of
/// reading them (its comparisons are then UNDECIDED, never equal).
#[derive(Clone, Debug, PartialEq)]
pub struct TextSide {
    /// The graph id.
    pub id: String,
    /// Its loops.
    pub loops: u32,
    /// The line's external join: `legs`, `class_legs` without the DOT-internal `vertex`/`vertex_slot`, and the class
    /// basis's `basis_sha256` (the momenta `P(i)`, the open labels of its texts and the meaning of the invariants `j`).
    pub legs: Value,
    /// Its readouts, or why they could not be read.
    pub readouts: Result<TextReadouts, String>,
    /// What its constant counts as: `complete` (a direct line with status `ok`, certificate `complete`, key form
    /// `bmhv_direct/1`), `zero_convergent_root`, or another word (not counted); `None` on B\*'s side.
    pub counted_as: Option<String>,
}

/// The input of the per-graph gate of one class.
#[derive(Clone, Debug, Default)]
pub struct TextClassInput {
    /// The class id.
    pub class: String,
    /// Ghost number one.
    pub ghost_one: bool,
    /// The order.
    pub order: u32,
    /// The pairs `(B* id, direct id, kind)`.
    pub pairs: Vec<(String, String, Kind)>,
    /// B\*'s graphs without a direct partner.
    pub bstar_only: Vec<String>,
    /// The direct graphs without a B\* partner (listed by id).
    pub direct_only: Vec<String>,
    /// Every graph of the B\* class record.
    pub bstar: BTreeMap<String, TextSide>,
    /// Every graph of the direct class record.
    pub direct: BTreeMap<String, TextSide>,
    /// The retained flagged groups of each direct graph's constant; absent: none.
    pub flagged_constants: BTreeMap<String, Vec<super::FlaggedGroup>>,
    /// Direct graphs whose record says `coloured_elements_clean: false`.
    pub unclean_elements: Vec<String>,
    /// The key writer's receipts of the direct run's chunks; `None`: not checked (the gate fails).
    pub writer: Option<super::WriterCheck>,
    /// The share identity on the class sums (class-level fits), when computed: per readout, the comparison of the
    /// direct class readout with B\*'s; `Err` its refusal.
    pub share: Option<Result<Vec<Comparison>, String>>,
}

/// What one class gave.
#[derive(Clone, Debug)]
pub struct TextClassReport {
    /// The report (kind `class`).
    pub json: Value,
    /// The per-graph gate passed (every gated graph equal, no unresolved flagged constant, receipts checked).
    pub gate_pass: bool,
    /// The share identity passed (`None`: a ghost-zero class).
    pub share_pass: Option<bool>,
    /// The refusals by name.
    pub refusals: Vec<String>,
    /// The counts.
    pub constants: super::ConstantCounts,
    /// One certificate line per decision of the gate and the share ([`Comparison::certificate`]).
    pub certificates: Vec<Value>,
}

fn side<'a>(m: &'a BTreeMap<String, TextSide>, class: &str, which: &str, id: &str) -> Res<&'a TextSide> {
    m.get(id).ok_or_else(|| QualError::GraphWithoutData { class: class.to_owned(), side: which.to_owned(), id: id.to_owned() })
}

/// The per-graph gate on key texts of one class (module docs), with the flagged constants, the writer receipts and
/// the share identity on the class sums. Every graph of both class records must be accounted for.
///
/// # Errors
///
/// `UnaccountedGraph`, `GraphWithoutData`, `FieldsDisagree`.
pub fn analyse_class_texts(decider: &dyn TextDecider, input: &TextClassInput) -> Res<TextClassReport> {
    let c = &input.class;
    let paired_b: BTreeSet<&str> = input.pairs.iter().map(|p| p.0.as_str()).collect();
    let paired_d: BTreeSet<&str> = input.pairs.iter().map(|p| p.1.as_str()).collect();
    for id in input.bstar.keys() {
        if !paired_b.contains(id.as_str()) && !input.bstar_only.contains(id) {
            return Err(QualError::UnaccountedGraph { class: c.clone(), side: "B*".into(), id: id.clone() });
        }
    }
    for id in input.direct.keys() {
        if !paired_d.contains(id.as_str()) && !input.direct_only.contains(id) {
            return Err(QualError::UnaccountedGraph { class: c.clone(), side: "direct".into(), id: id.clone() });
        }
    }
    for id in paired_b.iter().chain(input.bstar_only.iter().map(String::as_str).collect::<Vec<_>>().iter()) {
        side(&input.bstar, c, "B*", id)?;
    }
    for id in paired_d.iter().chain(input.direct_only.iter().map(String::as_str).collect::<Vec<_>>().iter()) {
        side(&input.direct, c, "direct", id)?;
    }
    let mut refusals = Vec::new();
    let (mut compared, mut equal) = (0u64, 0u64);
    let mut routes: BTreeMap<String, u64> = BTreeMap::new();
    let mut failures: Vec<Value> = Vec::new();
    let mut per_graph: Vec<Value> = Vec::new();
    let mut constants = super::ConstantCounts::default();
    let mut unresolved: Vec<String> = Vec::new();
    let mut certificates: Vec<Value> = Vec::new();
    let mut count_constant = |d: &str, constants: &mut super::ConstantCounts| {
        if !input.ghost_one {
            return;
        }
        // only a certified, computed constant is counted; zero_convergent_root apart
        match input.direct.get(d).and_then(|s| s.counted_as.as_deref()) {
            Some("complete") => {}
            Some("zero_convergent_root") => {
                constants.zero_convergent_root += 1;
                return;
            }
            _ => {
                constants.not_counted += 1;
                return;
            }
        }
        let groups = input.flagged_constants.get(d).map(Vec::as_slice).unwrap_or(&[]);
        constants.count(groups);
        if groups.iter().any(|g| !g.resolved) {
            unresolved.push(d.to_owned());
        }
    };
    for (b, d, kind) in &input.pairs {
        count_constant(d, &mut constants);
        if !kind.gated() {
            per_graph.push(json!({"direct": d, "bstar": b, "kind": kind.as_str(), "gated": false}));
            continue;
        }
        compared += 1;
        let gb = side(&input.bstar, c, "B*", b)?;
        let gd = side(&input.direct, c, "direct", d)?;
        let undecided = |why: String| json!({"what": "the per-graph texts", "outcome": "undecided", "route": why});
        let cmp: Vec<Comparison>;
        let mut problem: Option<Value> = None;
        if gb.legs != gd.legs {
            problem = Some(undecided(format!("LegsDiffer: the two lines write different external legs or class bases (the texts' labels or invariants are not the same): B* {}, direct {}", gb.legs, gd.legs)));
            cmp = Vec::new();
        } else {
            match (&gb.readouts, &gd.readouts) {
                (Err(e), _) => {
                    problem = Some(undecided(format!("ReadoutRefused (B*): {e}")));
                    cmp = Vec::new();
                }
                (_, Err(e)) => {
                    problem = Some(undecided(format!("ReadoutRefused (direct): {e}")));
                    cmp = Vec::new();
                }
                (Ok(rb), Ok(rd)) => {
                    let (nb, nd) = (rb.named(), rd.named());
                    if nb.iter().map(|x| &x.0).ne(nd.iter().map(|x| &x.0)) {
                        return Err(QualError::RecordMalformed {
                            what: format!("class {c}, pair ({b}, {d})"),
                            detail: format!("the readouts differ in kind: B* {:?}, direct {:?}", nb.iter().map(|x| &x.0).collect::<Vec<_>>(), nd.iter().map(|x| &x.0).collect::<Vec<_>>()),
                        });
                    }
                    let mut v = Vec::new();
                    for ((name, tb), (_, td)) in nb.iter().zip(&nd) {
                        v.push(compare_texts(decider, (b, d), td, tb, &format!("class {c}, graph {d} (B* {b}): {name}"))?);
                    }
                    cmp = v;
                }
            }
        }
        for (x, name) in cmp.iter().zip(gd.readouts.as_ref().map(|r| r.named().into_iter().map(|n| n.0).collect::<Vec<_>>()).unwrap_or_default()) {
            certificates.push(x.certificate("direct_qual::gate", json!({"class": c, "bstar": b, "direct": d, "kind": kind.as_str(), "readout": name})));
        }
        if let Some(p) = &problem {
            certificates.push(json!({"schema": super::CERTIFICATE_SCHEMA, "boundary": "direct_qual::gate",
                "identity": {"class": c, "bstar": b, "direct": d, "kind": kind.as_str(), "readout": "all"},
                "kind": "modular", "outcome": {"verdict": "undecided", "route": p["route"]}, "refusal": "Undecided"}));
        }
        let ok = problem.is_none() && cmp.iter().all(|x| x.outcome == Outcome::Equal);
        for x in &cmp {
            *routes.entry(x.route.split(" (").next().unwrap_or("").to_owned()).or_default() += 1;
        }
        if ok {
            equal += 1;
        } else {
            let mut list: Vec<Value> = cmp.iter().filter(|x| x.outcome != Outcome::Equal).map(Comparison::to_json).collect();
            list.extend(problem);
            failures.push(json!({"direct": d, "bstar": b, "kind": kind.as_str(), "comparisons": list}));
        }
        per_graph.push(json!({"direct": d, "bstar": b, "kind": kind.as_str(), "gated": true, "equal": ok,
            "routes": cmp.iter().map(|x| x.route.clone()).collect::<BTreeSet<_>>()}));
    }
    for d in &input.direct_only {
        count_constant(d, &mut constants);
    }
    let gate_failed = !failures.is_empty();
    if gate_failed {
        refusals.push(format!(
            "GraphGateFails: class {c}: {} of {compared} graphs with unchanged input not equal by bytes, expansion and renaming, or both deciders",
            failures.len()
        ));
    }
    if !unresolved.is_empty() {
        refusals.push(format!(
            "UnresolvedFlaggedConstant: class {c}: {} direct graph(s) keep an unresolved flagged group in the constant: {}",
            unresolved.len(),
            unresolved.join(", ")
        ));
    }
    if !input.unclean_elements.is_empty() {
        refusals.push(format!(
            "ColouredElementsNotClean: class {c}: {} direct record(s) say coloured_elements_clean: false: {}",
            input.unclean_elements.len(),
            input.unclean_elements.join(", ")
        ));
    }
    let writer_ok = match &input.writer {
        None => {
            refusals.push(format!("WriterReceiptMissing: class {c}: the direct run's writer receipts were not checked (a direct run without them does not count)"));
            false
        }
        Some(w) => {
            if !w.missing.is_empty() {
                refusals.push(format!("WriterReceiptMissing: class {c}: {}", w.missing.join("; ")));
            }
            let undecided: Vec<&super::Erasure> = w.erasures.iter().filter(|e| e.verdict != super::ErasureVerdict::Zero).collect();
            if !undecided.is_empty() {
                refusals.push(format!(
                    "WriterErasureUndecided: class {c}: {} erased term(s) not ZERO by both deciders ({} at (0,0))",
                    undecided.len(),
                    undecided.iter().filter(|e| e.key == (0, 0)).count()
                ));
            }
            w.missing.is_empty() && undecided.is_empty()
        }
    };
    // a direct graph without a B* partner fails (the graph-set fact says there is none); on a ghost-zero class the
    // direct method has no one-sided graph and no flagged pair at all
    if !input.direct_only.is_empty() {
        refusals.push(format!(
            "DirectGraphWithoutPartner: class {c}: {} direct graph(s) without a B* partner: {}",
            input.direct_only.len(),
            input.direct_only.join(", ")
        ));
    }
    let flagged_pairs = input.pairs.iter().filter(|p| p.2 == Kind::Flagged).count();
    let one_sided_ghost0 = !input.ghost_one && (!input.bstar_only.is_empty() || flagged_pairs > 0);
    if one_sided_ghost0 {
        refusals.push(format!(
            "OneSidedAtGhostZero: class {c}: a ghost-number-0 class with {} B*-only graph(s) and {flagged_pairs} flagged pair(s) (the direct method has none there; their values would be read by no check)",
            input.bstar_only.len()
        ));
    }
    // a ghost-one direct graph that is not ok + complete (or zero_convergent_root) + bmhv_direct/1 is refused by name,
    // never only counted
    if constants.not_counted > 0 {
        refusals.push(format!("ConstantNotCounted: class {c}: {} direct graph(s) whose constant is not a certified, computed one (status ok, complete, bmhv_direct/1)", constants.not_counted));
    }
    let gate_pass = !gate_failed && unresolved.is_empty() && input.unclean_elements.is_empty() && writer_ok
        && input.direct_only.is_empty() && !one_sided_ghost0 && constants.not_counted == 0;
    // the share identity on the class sums: with U = A = 0 graph by graph (the gate) the class sums are equal iff
    // F + D = B (F the flagged pairs' change, D the direct-only graphs, B the B*-only graphs)
    let (share_json, share_pass) = if input.ghost_one {
        match &input.share {
            None => {
                refusals.push(format!("ShareNotComputed: class {c}: the class-level share identity was not computed"));
                (json!({"tested": false, "reason": "not computed (refused)"}), Some(false))
            }
            Some(Err(e)) => {
                refusals.push(format!("ShareUndecided: class {c}: the class-level fits refused: {e}"));
                (json!({"tested": false, "refused": e}), Some(false))
            }
            Some(Ok(v)) => {
                for x in v {
                    certificates.push(x.certificate("direct_qual::share", json!({"class": c, "readout": x.what})));
                }
                let ok = v.iter().all(|x| x.outcome == Outcome::Equal);
                if !ok {
                    refusals.push(format!("ShareIdentityFails: class {c}: a class readout of the direct record differs from B*'s (F + D = B fails)"));
                }
                (json!({"tested": true, "rule": "the class sums' readouts equal (direct class record against B*'s, class-level fits); with U = A = 0 graph by graph (the gate) this is F + D = B",
                        "readouts": v.iter().map(Comparison::to_json).collect::<Vec<_>>(), "pass": ok}), Some(ok))
            }
        }
    } else {
        (json!({"tested": false, "reason": "a ghost-number-0 class: pole readouts only; no B*-only insertion graph"}), None)
    };
    let counts = |k: Kind| input.pairs.iter().filter(|p| p.2 == k).count();
    let json = json!({
        "schema": super::REPORT_SCHEMA, "kind": "class", "class": c, "order": input.order, "ghost_number": u8::from(input.ghost_one),
        "graphs": {"bstar": input.bstar.len(), "direct": input.direct.len(),
            "paired": {"flagged": counts(Kind::Flagged), "unchanged": counts(Kind::Unchanged), "source_pair": counts(Kind::SourcePair)},
            "bstar_only": input.bstar_only, "direct_only": input.direct_only},
        "gate": {"required": true, "replaces": "C3", "form": "KEY TEXTS",
            "graphs_compared": compared, "graphs_equal": equal,
            "graphs_with_no_bstar_partner": input.direct_only.len(), "no_bstar_partner": input.direct_only,
            "routes": routes, "failures": failures, "pass": gate_pass},
        "flagged_constants": constants.to_json(),
        "coloured_elements_not_clean": input.unclean_elements,
        "writer_receipts": input.writer.as_ref().map_or(json!({"checked": false}), super::WriterCheck::to_json),
        "share": share_json,
        "per_graph": per_graph,
        "refusals": refusals,
        "decider": {"independent_fields": decider.independent_fields(), "gap": decider.fields_gap(),
            "fields": crate::exact::decision_fields_text(), "scope": super::D18_SCOPE},
    });
    Ok(TextClassReport { json, gate_pass, share_pass, refusals, constants, certificates })
}

/// The gate's judgement of a direct line's flagged-group fields, on their CONTENT, decided by
/// [`crate::direct_admission::DirectStamp::unresolved`]: coloured elements not clean (`ColouredElementsNotClean`;
/// `null` and absent are refused by the admission, `UncheckedColouredElements`), a flagged group of the constant
/// (`FlaggedConstant`: a retained group is unresolved until the two-decider gate resolves it, and the reader's own
/// `flagged_all_resolved` is one decider). The admission ([`crate::direct_admission::contracted_line_v1`]) checks their
/// form and consistency.
///
/// # Errors
///
/// The refusal's text, by name.
pub fn direct_line_content(v: &Value) -> Result<(), String> {
    // THE admission's stamp (its form and the fields' consistency checked there), decided by THE decider
    // (`DirectStamp::unresolved`); the gate keeps its aggregate names
    let (_, stamp) = crate::direct_admission::contracted_line_v1(v)?;
    let Some(stamp) = stamp else {
        return Err("ColouredElementsNotClean: the line carries no direct stamp (no coloured_elements_clean; refused)".to_owned());
    };
    if !stamp.unresolved() {
        return Ok(());
    }
    if !stamp.elements_clean {
        return Err("ColouredElementsNotClean: the line says coloured_elements_clean: false (only true passes)".to_owned());
    }
    Err(format!(
        "FlaggedConstant: constant_flagged_groups is {:?} with {} retained group(s) (refused until both deciders resolve every group)",
        stamp.flagged,
        stamp.retained.len()
    ))
}

/// One side of a graph from its contracted line `v` (B\*'s converted readouts or the direct ones).
#[must_use]
pub fn text_side(v: &Value, direct: bool, order: u32, ghost_one: bool, sc: &Scalars) -> TextSide {
    let id = v["id"].as_str().unwrap_or("?").to_owned();
    // exact integers (targeted port, guard 5): a missing loop count or one beyond u32 (read as 0, or cast `as u32`)
    // makes the side unreadable: its readouts carry the refusal, so the graph is never counted
    let loops_read: Result<u32, String> = v["loops"]
        .as_u64()
        .ok_or_else(|| format!("graph {id}: no integer loop count: {}", v["loops"]))
        .and_then(|n| crate::exact_int::narrow("direct_qual::text_side", "a loop count", n).map_err(|e| e.to_string()));
    let loops = loops_read.as_ref().map_or(0, |n| *n);
    // the texts' labels: the external join (momenta, edges, half-edges, the class legs) without the DOT-internal vertex
    // of a leg, and the class basis the invariants j refer to
    let class_legs: Vec<Value> = v["class_legs"]
        .as_array()
        .map(|a| {
            a.iter()
                .map(|l| {
                    let mut l = l.clone();
                    if let Some(o) = l.as_object_mut() {
                        o.remove("vertex");
                        o.remove("vertex_slot");
                    }
                    l
                })
                .collect()
        })
        .unwrap_or_default();
    let legs = json!({"legs": v["legs"], "class_legs": class_legs, "basis_sha256": v["contraction"]["basis_sha256"]});
    let readouts = loops_read
        .and_then(|_| {
            ContractedLine::read_any(v, crate::networks::formats::ValueForm::Plain)
                .map_err(|e| format!("the line: {}", e.0))
        })
        .and_then(|lf| if direct { direct_line_content(v).map(|()| lf) } else { Ok(lf) })
        .and_then(|(line, form)| {
            if direct {
                direct_text_readouts(&line, form, order, ghost_one, &id, sc)
            } else {
                bstar_text_readouts(&line, form, order, ghost_one, &id, sc)
            }
            .map_err(|e| e.to_string())
        });
    let counted_as = direct.then(|| {
        let cert = v["constant"].as_str().unwrap_or("(absent)");
        if v["status"] != json!("ok") {
            format!("status {}", v["status"])
        } else if v["value_form"] != json!(crate::direct::DIRECT_KEY_FORM) {
            format!("value form {}", v["value_form"])
        } else {
            cert.to_owned()
        }
    });
    TextSide { id, loops, legs, readouts, counted_as }
}
