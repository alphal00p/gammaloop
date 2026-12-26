//! The record of another member of a group's ORBIT (level 1 of the SU(2)
//! copies: the ordered component tuples of a class that differ only by a
//! permutation of IDENTICAL legs, i.e. legs of the same field of the class).
//!
//! The statement. A record is the counterterm of the Green's function
//! `G(phi_1(x_1) ... phi_n(x_n))` of the group's legs in class leg order. For
//! a permutation `pi` of legs of the same field (same multiplet, same
//! conjugation: a field and its conjugate are different fields, a source is a
//! field of its own), the time-ordered product is graded symmetric:
//! exchanging two legs together with ALL their attributes (position, hence
//! momentum; open Lorentz, Dirac and group indices) leaves `G` unchanged up to
//! the sign `-1` per exchange of two Grassmann-odd legs. Hence, with the plan's
//! convention `member[i] = representative[pi[i]]`,
//! `G_member(.., attrs_i, ..) = sign(pi|odd) G_rep(.., attrs_i at leg pi[i], ..)`:
//! the representative's record with the labels of its leg `pi[i]` (its
//! external momentum and its hedge, which names every open index of that
//! leg) renamed to those of leg `i`, times the sign of `pi` restricted to the
//! odd legs. The renamed keys are brought back to the record's form: an
//! external momentum the record eliminates by momentum conservation (the
//! largest index) is re-expressed, then the scheme's canonical form
//! ([`crate::uv::lorentz::canonical_keys_of`]), so that the result compares
//! as text with a directly computed record. Couplings, colour factors and
//! the projectors are untouched (they belong to the class, not to a leg).
//!
//! Every head is the engine's own symbol (`GS.external_mom`,
//! [`crate::uv::blocks::pbar_symbol`], [`crate::uv::blocks::phat_symbol`],
//! `GS.hedgeaind`): nothing reads the key text.

use std::collections::{BTreeMap, BTreeSet};

use eyre::{Result, eyre};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

use crate::model::Model;
use crate::utils::GS;
use crate::uv::UVgenerationSettings;
use crate::uv::blocks::{gbar_symbol, ghat_symbol, pbar_symbol, phat_symbol, term_count};
use idenso::dirac::BMHV;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::{BaseRepName, Minkowski};

/// One external leg of a record (`legs[]`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Leg {
    pub momentum: usize,
    pub hedge: usize,
    pub sink: bool,
    pub particle: String,
    pub pdg: i64,
}

/// The legs of a record, by momentum index (`0..n` each once).
pub fn legs_of(record: &Value) -> Result<Vec<Leg>> {
    let mut legs: Vec<Leg> = record["legs"]
        .as_array()
        .ok_or_else(|| eyre!("the record has no legs"))?
        .iter()
        .map(|l| {
            Ok(Leg {
                momentum: l["momentum"]
                    .as_u64()
                    .ok_or_else(|| eyre!("a leg without momentum"))?
                    as usize,
                hedge: l["hedge"]
                    .as_u64()
                    .ok_or_else(|| eyre!("a leg without hedge"))? as usize,
                sink: match l["flow"].as_str() {
                    Some("sink") => true,
                    Some("source") => false,
                    other => return Err(eyre!("a leg with flow {other:?}")),
                },
                particle: l["particle"]
                    .as_str()
                    .ok_or_else(|| eyre!("a leg without particle"))?
                    .to_owned(),
                pdg: l["pdg"]
                    .as_i64()
                    .ok_or_else(|| eyre!("a leg without pdg"))?,
            })
        })
        .collect::<Result<_>>()?;
    legs.sort_by_key(|l| l.momentum);
    if legs.iter().enumerate().any(|(i, l)| l.momentum != i) {
        return Err(eyre!(
            "the record's legs do not carry the momenta 0..n once each"
        ));
    }
    Ok(legs)
}

/// The class leg of each external (momentum) index for a tuple: the incoming
/// legs (non-negative PDG code) in class order, then the outgoing ones, as
/// the generator orders a process (`feynkit_renorm::group_graphs::Scheme::process`).
pub fn class_leg_of_momentum(pdg_of_leg: &[i64]) -> Vec<usize> {
    let incoming = (0..pdg_of_leg.len()).filter(|i| pdg_of_leg[*i] >= 0);
    let outgoing = (0..pdg_of_leg.len()).filter(|i| pdg_of_leg[*i] < 0);
    incoming.chain(outgoing).collect()
}

/// The sign of the permutation `pi` restricted to the legs `odd`.
pub fn restricted_sign(pi: &[usize], odd: &[bool]) -> i64 {
    // the odd legs' images, in the order of the odd positions
    let image: Vec<usize> = (0..pi.len()).filter(|i| odd[*i]).map(|i| pi[i]).collect();
    let mut inversions = 0usize;
    for a in 0..image.len() {
        for b in a + 1..image.len() {
            if image[a] > image[b] {
                inversions += 1;
            }
        }
    }
    if inversions.is_multiple_of(2) { 1 } else { -1 }
}

fn momentum_heads() -> [Symbol; 3] {
    [GS.external_mom, pbar_symbol(), phat_symbol()]
}

fn contains_momentum(value: &Atom, index: usize) -> bool {
    let heads = momentum_heads();
    let mut found = false;
    value.as_view().visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(f) = part
            && heads.contains(&f.get_symbol())
            && f.iter().next().and_then(|a| usize::try_from(a).ok()) == Some(index)
        {
            found = true;
        }
        true
    });
    found
}

/// Renames the first argument of every hedge index (`hedge`), then, in a
/// second pass, of every external momentum head (`momentum`); each pass is
/// simultaneous (a permutation). Two passes because a replaced node is not
/// visited again: `pbar(i, mink(dim, hedge(h, 1)))` holds a hedge inside a
/// momentum head.
fn rename(value: &Atom, momentum: &BTreeMap<usize, usize>, hedge: &BTreeMap<usize, usize>) -> Atom {
    let hedges = rename_heads(value, &[GS.hedgeaind], hedge);
    rename_heads(&hedges, &momentum_heads(), momentum)
}

fn rename_heads(value: &Atom, heads: &[Symbol], map: &BTreeMap<usize, usize>) -> Atom {
    value.replace_map(|term, _, out| {
        let AtomView::Fun(f) = term else { return };
        let head = f.get_symbol();
        if !heads.contains(&head) {
            return;
        }
        let mut args = f.iter();
        let Some(first) = args.next().and_then(|a| usize::try_from(a).ok()) else {
            return;
        };
        let Some(to) = map.get(&first) else { return };
        let mut b = FunctionBuilder::new(head).add_arg(Atom::num(*to as i64));
        for a in args {
            b = b.add_arg(a);
        }
        **out = b.finish();
    })
}

/// `head(dep, ..) -> -s_dep * sum_{j != dep} s_j head(j, ..)` for the external
/// momentum heads (momentum conservation with the legs' flows, `s = +1` for a
/// sink, `-1` for a source).
fn conserve(value: &Atom, legs: &[Leg], dep: usize) -> Atom {
    let heads = momentum_heads();
    let s = |l: &Leg| if l.sink { 1i64 } else { -1i64 };
    let s_dep = s(&legs[dep]);
    value
        .replace_map(|term, _, out| {
            let AtomView::Fun(f) = term else { return };
            let head = f.get_symbol();
            if !heads.contains(&head) {
                return;
            }
            let mut args = f.iter();
            if args.next().and_then(|a| usize::try_from(a).ok()) != Some(dep) {
                return;
            }
            let rest: Vec<AtomView<'_>> = args.collect();
            let mut sum = Atom::Zero;
            for l in legs.iter().filter(|l| l.momentum != dep) {
                let mut b = FunctionBuilder::new(head).add_arg(Atom::num(l.momentum as i64));
                for a in &rest {
                    b = b.add_arg(*a);
                }
                sum += b.finish() * Atom::num(s(l));
            }
            **out = sum * Atom::num(-s_dep);
        })
        .expand()
}

static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(9_000_000);

fn fresh() -> Atom {
    Atom::from(AbstractIndex::Dummy(
        NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
    ))
}

/// The written building blocks of a key turned back into what the scheme's
/// canonical form reads (the inverse of `blocks::written_blocks` for the
/// embeddings): `pbar(i, mu)` -> `PiBar(mu, mink(4, x)) P(i, mink(4, x))`,
/// `phat(i, mu)` -> `PiHat(mu, mink(dh, y)) P(i, mink(dh, y))`, `gbar(mu, nu)` ->
/// `PiBar(mu, mink(4, x)) PiBar(nu, mink(4, x))`, `ghat` likewise with `mink(dh, y)`. A
/// written block is ordered by the TEXT of its slots, so a renaming of labels must
/// pass through this form before the canonical form, never act on the blocks. The
/// Levi-Civita tensor stays as written (`levi_civita`, antisymmetric: renamed arguments
/// are sorted with their sign; since bmhv_blocks/2 its arguments may be open full
/// indices and compact momenta, which Idenso's tensor does not take; the key writer reads
/// it and is a fixed point on written keys); the convention is converted in one place
/// only (`blocks::convert_idenso_levi_civita`).
fn unwritten_blocks(value: &Atom, hat: Symbol) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let (pbar, phat, gbar, ghat) = (pbar_symbol(), phat_symbol(), gbar_symbol(), ghat_symbol());
    let four = Atom::num(4);
    let hat_atom = Atom::var(hat);
    value.replace_map(|term, _, out| {
        let AtomView::Fun(f) = term else { return };
        let head = f.get_symbol();
        if (head == pbar || head == phat) && f.get_nargs() == 2 {
            let (dim, emb) = if head == pbar {
                (&four, BMHV.bar)
            } else {
                (&hat_atom, BMHV.hat)
            };
            let x = fresh();
            let slot = FunctionBuilder::new(minkowski)
                .add_arg(dim)
                .add_arg(&x)
                .finish();
            let embedding = FunctionBuilder::new(emb)
                .add_arg(f.get(1))
                .add_arg(&slot)
                .finish();
            let momentum = FunctionBuilder::new(GS.external_mom)
                .add_arg(f.get(0))
                .add_arg(&slot)
                .finish();
            **out = embedding * momentum;
        } else if (head == gbar || head == ghat) && f.get_nargs() == 2 {
            let (dim, emb) = if head == gbar {
                (&four, BMHV.bar)
            } else {
                (&hat_atom, BMHV.hat)
            };
            let x = fresh();
            let slot = FunctionBuilder::new(minkowski)
                .add_arg(dim)
                .add_arg(&x)
                .finish();
            let a = FunctionBuilder::new(emb)
                .add_arg(f.get(0))
                .add_arg(&slot)
                .finish();
            let b = FunctionBuilder::new(emb)
                .add_arg(f.get(1))
                .add_arg(&slot)
                .finish();
            **out = a * b;
        }
    })
}

/// Every compact momentum in a slot of the Levi-Civita tensor
/// (`levi_civita(.., P(i, mink(4)), ..)`, how bmhv_blocks/2 writes a slot
/// contracted with a momentum) written with a fresh summed barred slot,
/// `levi_civita(.., mink(4, x), ..) P(i, mink(4, x))`: the inverse of that
/// contraction of `blocks::written_blocks`, so that a renamed or conserved
/// momentum is a factor of its own (momentum conservation writes the
/// eliminated momentum as a sum, which a tensor slot does not take); the key
/// writer contracts it again.
fn uncompact_levi_civita(value: &Atom) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let lc = crate::uv::blocks::levi_civita_symbol();
    let compact = |a: AtomView<'_>| -> bool {
        let AtomView::Fun(v) = a else { return false };
        if (v.get_symbol() != GS.external_mom && v.get_symbol() != GS.emr_mom) || v.get_nargs() != 2
        {
            return false;
        }
        matches!(v.get(1), AtomView::Fun(m) if m.get_symbol() == minkowski && m.get_nargs() == 1)
    };
    value.replace_map(|term, _, out| {
        let AtomView::Fun(f) = term else { return };
        if f.get_symbol() != lc || !f.iter().any(compact) {
            return;
        }
        let mut builder = FunctionBuilder::new(lc);
        let mut factors = Atom::num(1);
        for a in f.iter() {
            if compact(a) {
                let AtomView::Fun(v) = a else { unreachable!() };
                let AtomView::Fun(m) = v.get(1) else {
                    unreachable!()
                };
                let slot = FunctionBuilder::new(minkowski)
                    .add_arg(m.get(0))
                    .add_arg(fresh())
                    .finish();
                factors *= FunctionBuilder::new(v.get_symbol())
                    .add_arg(v.get(0))
                    .add_arg(&slot)
                    .finish();
                builder = builder.add_arg(&slot);
            } else {
                builder = builder.add_arg(a);
            }
        }
        **out = builder.finish() * factors;
    })
}

/// `PiBar(mu, nu)` / `PiHat(mu, nu)` between two open FULL indices (the parts
/// of a full metric, symmetric) with their two slots ordered by their text, as
/// the engine writes them (the canonical form leaves such an embedding in the
/// order it finds; a renaming of labels can reverse it).
fn ordered_full_embeddings(value: &Atom) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let full = Atom::var(GS.dim);
    let is_full = |v: AtomView<'_>| matches!(v, AtomView::Fun(m) if m.get_symbol() == minkowski && m.get_nargs() == 2 && m.get(0) == full.as_view());
    value.replace_map(|term, _, out| {
        let AtomView::Fun(f) = term else { return };
        let head = f.get_symbol();
        if (head == BMHV.bar || head == BMHV.hat)
            && f.get_nargs() == 2
            && is_full(f.get(0))
            && is_full(f.get(1))
        {
            let (a, b) = (f.get(0).to_owned(), f.get(1).to_owned());
            if a.to_canonical_string() > b.to_canonical_string() {
                **out = FunctionBuilder::new(head).add_arg(&b).add_arg(&a).finish();
            }
        }
    })
}

/// The keys of a record renamed by `momentum` and `hedge` (see the module),
/// times `sign`, in the scheme's canonical form (the written blocks undone,
/// then the engine's own writing of keys, `LorentzCtx::canonical_keys`). The eliminated momentum (the
/// largest index) is re-expressed by momentum conservation when the renaming
/// makes it appear and the record did not hold it.
pub fn relabel_keys(
    settings: &UVgenerationSettings,
    model: &Model,
    keys: &BTreeMap<(u32, u32), Atom>,
    legs: &[Leg],
    momentum: &BTreeMap<usize, usize>,
    hedge: &BTreeMap<usize, usize>,
    sign: i64,
) -> Result<BTreeMap<(u32, u32), Atom>> {
    if sign != 1 && sign != -1 {
        return Err(eyre!("the sign of a relabelling is +1 or -1, not {sign}"));
    }
    let dep = legs
        .len()
        .checked_sub(1)
        .ok_or_else(|| eyre!("a record without legs"))?;
    let eliminated = !keys.values().any(|v| contains_momentum(v, dep));
    let ctx = crate::uv::lorentz::LorentzCtx::new(settings, model)?;
    let hat = ctx
        .hatted_dimension()
        .ok_or_else(|| eyre!("the relabelling of records is a form of the BMHV scheme"))?;
    let mut out = BTreeMap::new();
    for (key, value) in keys {
        let mut v = rename(&uncompact_levi_civita(value), momentum, hedge);
        if eliminated && contains_momentum(&v, dep) {
            v = conserve(&v, legs, dep);
        }
        out.insert(*key, (unwritten_blocks(&v, hat) * Atom::num(sign)).expand());
    }
    Ok(ctx
        .canonical_keys(&out)?
        .into_iter()
        .map(|(k, v)| (k, ordered_full_embeddings(&v)))
        .collect())
}

/// The keys of a record (`keys[]`: `k`, `r`, `value`) by `(r, k)`.
pub fn record_keys(record: &Value) -> Result<BTreeMap<(u32, u32), Atom>> {
    let mut out = BTreeMap::new();
    for k in record["keys"].as_array().into_iter().flatten() {
        let (Some(kk), Some(r), Some(text)) =
            (k["k"].as_u64(), k["r"].as_u64(), k["value"].as_str())
        else {
            return Err(eyre!("a key without k, r or value"));
        };
        let v = symbolica::try_parse!(text).map_err(|e| eyre!("key ({kk}, {r}): {e}"))?;
        out.insert((r as u32, kk as u32), v);
    }
    Ok(out)
}

/// What a relabelling is told: the class, the representative's and the
/// member's tuples in class leg order, the plan's permutation
/// (`member[i] = representative[pi[i]]`) and the Grassmann parity of each
/// class leg.
#[derive(Debug, Clone)]
pub struct Relabelling {
    pub class: Vec<String>,
    pub representative: Vec<String>,
    pub member: Vec<String>,
    pub permutation: Vec<usize>,
    pub odd: Vec<bool>,
    /// The representative group's id and the member's id (written into the record).
    pub representative_id: String,
    pub member_id: String,
    /// Per particle of the tuples: its PDG code and its antiparticle, from the model file. A record writes
    /// an outgoing antiparticle leg (negative code) as its particle with flow `source`.
    pub particles: BTreeMap<String, (i64, String)>,
}

impl Relabelling {
    /// The particle and code a record writes for the tuple particle `p`.
    fn written(&self, p: &str) -> Result<(String, i64)> {
        let (pdg, anti) = self
            .particles
            .get(p)
            .ok_or_else(|| eyre!("no model data for particle {p}"))?;
        Ok(if *pdg < 0 {
            (anti.clone(), -pdg)
        } else {
            (p.to_owned(), *pdg)
        })
    }
}

impl Relabelling {
    /// Checks the permutation: a bijection of the legs that maps every leg onto a
    /// leg of the same field and the representative onto the member.
    pub fn check(&self) -> Result<()> {
        let n = self.class.len();
        if [
            self.representative.len(),
            self.member.len(),
            self.permutation.len(),
            self.odd.len(),
        ]
        .iter()
        .any(|x| *x != n)
        {
            return Err(eyre!("a relabelling with legs of different lengths"));
        }
        let image: BTreeSet<usize> = self.permutation.iter().copied().collect();
        if image.len() != n || image.iter().any(|j| *j >= n) {
            return Err(eyre!(
                "the permutation {:?} is not a bijection of {n} legs",
                self.permutation
            ));
        }
        for i in 0..n {
            let j = self.permutation[i];
            if self.class[i] != self.class[j] {
                return Err(eyre!(
                    "the permutation maps leg {j} ({}) onto leg {i} ({}): only legs of the same field are identical",
                    self.class[j],
                    self.class[i]
                ));
            }
            if self.member[i] != self.representative[j] {
                return Err(eyre!(
                    "member[{i}] = {} is not representative[{j}] = {}",
                    self.member[i],
                    self.representative[j]
                ));
            }
        }
        Ok(())
    }

    /// The sign the relabelling applies: the permutation restricted to the odd legs.
    pub fn sign(&self) -> i64 {
        restricted_sign(&self.permutation, &self.odd)
    }
}

/// The member's record from the representative's (a group record or a
/// per-graph record: both carry `legs` and `keys`): keys relabelled
/// ([`relabel_keys`]) with `sign` (the caller's; [`Relabelling::sign`] is the
/// rule, a different one is a planted control), legs carrying the member's
/// particles, and `relabelled_from` naming the representative, the
/// permutation and the sign.
pub fn relabel_record(
    settings: &UVgenerationSettings,
    model: &Model,
    record: &Value,
    r: &Relabelling,
    sign: i64,
) -> Result<Value> {
    // A raw record of a model with an index-model block, labelled or not, an unstamped record of such a model, a
    // record contracted for another block or holding a label head is never relabelled (refused by name); only an
    // unstamped record of a model without the block or a record contracted with the model's own block is
    feynkit_renorm::record_admission::admit_record(
        crate::uv::multiplet_guard::index_model_fingerprint(model).as_deref(),
        record,
    )
    .map_err(|refusal| eyre!("not relabelled: {refusal}"))?;
    r.check()?;
    let legs = legs_of(record)?;
    let n = r.class.len();
    if legs.len() != n {
        return Err(eyre!("the record has {} legs, the class {n}", legs.len()));
    }
    let pdg_of_leg: Vec<i64> = r
        .representative
        .iter()
        .map(|p| {
            r.particles
                .get(p)
                .map(|x| x.0)
                .ok_or_else(|| eyre!("no model data for particle {p}"))
        })
        .collect::<Result<_>>()?;
    let order = class_leg_of_momentum(&pdg_of_leg);
    for (m, leg) in order.iter().enumerate() {
        let (want, _) = r.written(&r.representative[*leg])?;
        if legs[m].particle != want {
            return Err(eyre!(
                "the record's momentum {m} carries {}, the representative's class leg {leg} ({}) is written {want}",
                legs[m].particle,
                r.representative[*leg]
            ));
        }
    }
    let mom_of_leg: BTreeMap<usize, usize> =
        order.iter().enumerate().map(|(m, l)| (*l, m)).collect();
    // the labels of the representative's leg pi[i] become those of leg i
    let mut momentum = BTreeMap::new();
    let mut hedge = BTreeMap::new();
    for i in 0..n {
        let from = mom_of_leg[&r.permutation[i]];
        let to = mom_of_leg[&i];
        momentum.insert(from, to);
        hedge.insert(legs[from].hedge, legs[to].hedge);
    }
    let keys = relabel_keys(
        settings,
        model,
        &record_keys(record)?,
        &legs,
        &momentum,
        &hedge,
        sign,
    )?;
    let mut out = record.clone();
    out["keys"] = Value::Array(
        keys.iter()
            .map(|((rr, k), v)| json!({"k": k, "r": rr, "terms": term_count(v), "value": v.to_canonical_string()}))
            .collect(),
    );
    let mut new_legs = record["legs"].clone();
    if let Some(arr) = new_legs.as_array_mut() {
        for l in arr.iter_mut() {
            let m = l["momentum"].as_u64().unwrap_or(0) as usize;
            let (p, code) = r.written(&r.member[order[m]])?;
            l["particle"] = json!(p);
            l["pdg"] = json!(code);
        }
    }
    out["legs"] = new_legs;
    out["relabelled_from"] = relabelled_from(r, sign);
    Ok(out)
}

/// The `relabelled_from` of a relabelled record: the representative group's
/// id and the member's, the permutation (leg `i` of the member is leg
/// `permutation[i]` of the representative, the convention of the port's
/// reader `feynkit_renorm::native_enumeration::Relabelling`) and the sign.
/// A per-graph record also names its representative record by `id`
/// ([`name_representative_record`]).
fn relabelled_from(r: &Relabelling, sign: i64) -> Value {
    json!({
        "group": r.representative_id,
        "member": r.member_id,
        "permutation": r.permutation,
        "sign": sign,
        "rule": "member[i] = representative[permutation[i]]; the labels (momentum, hedge) of the representative's leg permutation[i] renamed to those of leg i, times the sign of the permutation restricted to the Grassmann-odd legs; canonical form",
    })
}

/// Names the representative's record `representative_record` in a relabelled
/// per-graph record: `relabelled_from.id`, the field by which the port's
/// completeness check (`feynkit_renorm::native_enumeration::relabelling_of`)
/// finds the computed record a relabelled record comes from.
pub fn name_representative_record(record: &mut Value, representative_record: &str) {
    record["relabelled_from"]["id"] = json!(representative_record);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sign_counts_only_odd_legs() {
        assert_eq!(restricted_sign(&[1, 0], &[true, true]), -1);
        assert_eq!(restricted_sign(&[1, 0], &[false, false]), 1);
        assert_eq!(
            restricted_sign(&[0, 2, 1, 3], &[false, true, true, false]),
            -1
        );
        assert_eq!(restricted_sign(&[1, 0, 3, 2], &[true, true, true, true]), 1);
        assert_eq!(restricted_sign(&[2, 1, 0], &[true, true, true]), -1);
    }

    #[test]
    fn a_hedge_inside_a_momentum_head_is_renamed_too() {
        crate::initialisation::test_initialise().unwrap();
        let hedge = |h: i64| symbolica::function!(GS.hedgeaind, h, 1);
        let mink =
            |a: Atom| symbolica::function!(Minkowski::selfless_symbol(), Atom::var(GS.dim), a);
        let v = symbolica::function!(pbar_symbol(), 0, mink(hedge(0)))
            * symbolica::function!(phat_symbol(), 0, mink(hedge(1)));
        let m = BTreeMap::from([(0, 1), (1, 0)]);
        let want = symbolica::function!(pbar_symbol(), 1, mink(hedge(1)))
            * symbolica::function!(phat_symbol(), 1, mink(hedge(0)));
        assert_eq!(rename(&v, &m, &m), want);
    }

    #[test]
    fn incoming_legs_come_first() {
        assert_eq!(class_leg_of_momentum(&[5, -5, 3, -3]), vec![0, 2, 1, 3]);
    }

    #[test]
    fn a_permutation_across_fields_is_refused() {
        let r = Relabelling {
            class: vec!["W".into(), "B".into()],
            representative: vec!["W1".into(), "B".into()],
            member: vec!["B".into(), "W1".into()],
            permutation: vec![1, 0],
            odd: vec![false, false],
            representative_id: "a".into(),
            member_id: "b".into(),
            particles: BTreeMap::new(),
        };
        assert!(r.check().is_err());
    }

    /// The port reads what the writer writes: a relabelled per-graph record's
    /// `relabelled_from` gives the port's reader the representative record,
    /// the permutation and the sign; one without the representative record
    /// (a group record's) is refused by the reader by name.
    #[test]
    fn the_port_reads_the_relabelling_as_written() {
        let r = Relabelling {
            class: vec!["W".into(), "W".into(), "W".into()],
            representative: vec!["W1".into(), "W2".into(), "W3".into()],
            member: vec!["W1".into(), "W3".into(), "W2".into()],
            permutation: vec![0, 2, 1],
            odd: vec![false, false, false],
            representative_id: "W_W_W__W1_W2_W3".into(),
            member_id: "W_W_W__W1_W3_W2".into(),
            particles: BTreeMap::new(),
        };
        assert!(r.check().is_ok());
        let mut record = json!({"id": "W_W_W-0000000000000001"});
        record["relabelled_from"] = relabelled_from(&r, -1);
        assert_eq!(
            feynkit_renorm::native_enumeration::relabelling_of(&record).err(),
            Some("relabelled_from without id".to_owned())
        );
        name_representative_record(&mut record, "W_W_W-00000000000000aa");
        let read = feynkit_renorm::native_enumeration::relabelling_of(&record)
            .expect("read")
            .expect("relabelled");
        assert_eq!(read.from, "W_W_W-00000000000000aa");
        assert_eq!(read.permutation, r.permutation);
        assert_eq!(read.sign, -1);
    }
}
