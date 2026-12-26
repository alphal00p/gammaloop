//! Rung K, the test of transversality: the sum over the graphs of a two-point gauge class whose internal lines are
//! gauge or ghost lines only (the pure-gauge part), per key `(r, k)` and basis element `j`, contracted with the
//! momentum `p` on the first leg's Lorentz index, has to be exactly zero.
//!
//! The values are the contracted records' (the class sum is `sum_graphs weight * value`, the weight of the class
//! record). The key's Lorentz objects are the engine's split ones (BMHV): `gbar(mu, nu)`, `ghat(mu, nu)`,
//! `pbar(0, mu)`, `phat(0, mu)`, `dot(P(0, mink(4)), P(0, mink(4)))` (= pbar.pbar) and `dot(P(0, mink(dh)), ...)`
//! (= phat.phat); the contraction with `p = pbar + phat` on `mu` (the index of `hedge(0, 1)`) is
//! `gbar(mu, x) -> pbar(0, x)`, `ghat(mu, x) -> phat(0, x)`, `pbar(0, mu) -> pbar.pbar`, `phat(0, mu) -> phat.phat`
//! (the two subspaces orthogonal). A term that keeps the index after the contraction, or a head not in this list
//! carrying it, is refused by name (never dropped).

use std::collections::BTreeMap;

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

pub type Res<T> = Result<T, String>;

const NS: &str = "feynkit_renorm_mu_ladder";
const MU: &str = "spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(0,1))";
const GBAR: &str = "gammalooprs::{spenso::tensor}::gbar";
const GHAT: &str = "gammalooprs::{spenso::tensor}::ghat";
const PBAR: &str = "gammalooprs::{spenso::tensor}::pbar";
const PHAT: &str = "gammalooprs::{spenso::tensor}::phat";
const P4: &str = "spenso::{symmetric,linear,scalar}::dot(gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P(0,spenso::{spenso::representation,spenso::self_dual}::mink(4)),gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P(0,spenso::{spenso::representation,spenso::self_dual}::mink(4)))";
const PH: &str = "spenso::{symmetric,linear,scalar}::dot(gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P(0,spenso::{spenso::representation,spenso::self_dual}::mink(UFO::{}::dh)),gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P(0,spenso::{spenso::representation,spenso::self_dual}::mink(UFO::{}::dh)))";

fn parse(text: &str) -> Res<Atom> {
    Atom::parse(text, NS, Default::default()).map_err(|e| format!("does not parse: {e}: {:.200}", text))
}

/// `p_mu V^{mu ...}` on the index of `hedge(0, 1)` (module docs); refuses a value whose index survives.
pub fn contract_with_p(v: &Atom) -> Res<Atom> {
    let x = format!("{NS}::x_");
    let rules: Vec<(String, String)> = vec![
        (format!("{GBAR}({MU},{x})"), format!("{PBAR}(0,{x})")),
        (format!("{GBAR}({x},{MU})"), format!("{PBAR}(0,{x})")),
        (format!("{GHAT}({MU},{x})"), format!("{PHAT}(0,{x})")),
        (format!("{GHAT}({x},{MU})"), format!("{PHAT}(0,{x})")),
        (format!("{PBAR}(0,{MU})"), P4.to_owned()),
        (format!("{PHAT}(0,{MU})"), PH.to_owned()),
    ];
    let mu = parse(MU)?;
    let mut out = Atom::Zero;
    let e = v.expand();
    let terms: Vec<Atom> = match e.as_view() {
        symbolica::atom::AtomView::Add(a) => a.iter().map(|t| t.to_owned()).collect(),
        _ => vec![e.clone()],
    };
    for t in terms {
        // exactly one factor carries the index in a term of a two-point key
        let mut c = t.clone();
        for (lhs, rhs) in &rules {
            c = c.replace(parse(lhs)?).with(parse(rhs)?);
        }
        if c.as_view().contains(mu.as_view()) {
            return Err(format!("a term keeps the index of hedge(0, 1) after the contraction (refused): {:.300}", t));
        }
        if c == t {
            return Err(format!("a term without the index of hedge(0, 1) (refused): {:.300}", t));
        }
        out += c;
    }
    Ok(out.expand())
}

/// The pure-gauge sum per `(r, k, j)` of the selected graphs' contracted lines (`weight` per graph), then its
/// contraction with `p`. `planted`: the id of one selected graph whose values are negated (the planted control).
pub fn check(
    lines: &[Value],
    weights: &BTreeMap<String, i64>,
    selected: &[String],
    planted: Option<&str>,
) -> Res<Value> {
    let mut sums: BTreeMap<(i64, i64, i64), Atom> = BTreeMap::new();
    let mut used = 0usize;
    for l in lines {
        let id = l["id"].as_str().ok_or("contracted line without id")?;
        if !selected.iter().any(|s| s == id) {
            continue;
        }
        used += 1;
        let mut w = *weights.get(id).ok_or_else(|| format!("{id}: no weight in the class record"))?;
        if planted == Some(id) {
            w = -w;
        }
        for k in l["keys"].as_array().ok_or_else(|| format!("{id}: keys"))? {
            let (r, kk) = (k["r"].as_i64().ok_or("r")?, k["k"].as_i64().ok_or("k")?);
            for iv in k["by_invariant"].as_array().ok_or("by_invariant")? {
                let j = iv["j"].as_i64().ok_or("j")?;
                if iv["dimension_factor"].as_object().is_some_and(|m| !m.is_empty()) {
                    return Err(format!("{id}: a dimension factor (not handled here: refused)"));
                }
                if iv.get("flavour").is_some() {
                    return Err(format!("{id}: a flavour factor (not handled here: refused)"));
                }
                let v = parse(iv["value"].as_str().ok_or("value")?)?;
                let e = sums.entry((r, kk, j)).or_insert(Atom::Zero);
                *e = &*e + &(v * Atom::num(w));
            }
        }
    }
    if used != selected.len() {
        return Err(format!("{} selected graphs, {used} contracted lines found", selected.len()));
    }
    let mut keys = Vec::new();
    let mut all_zero = true;
    for ((r, k, j), s) in &sums {
        let s = s.expand();
        let c = if s.is_zero() { Atom::Zero } else { contract_with_p(&s)? };
        let zero = c.is_zero();
        all_zero &= zero;
        let nterms = match s.as_view() {
            symbolica::atom::AtomView::Add(a) => a.iter().count(),
            _ => usize::from(!s.is_zero()),
        };
        keys.push(json!({"r": r, "k": k, "j": j, "sum_terms": nterms, "transverse": zero,
            "residual": if zero { Value::Null } else { json!(format!("{:.600}", c)) }}));
    }
    Ok(json!({"graphs": used, "keys": keys, "transverse": all_zero}))
}

/// The coefficient `X` of the four-dimensional transverse structure of a two-point gauge key, read off its
/// `pbar^mu pbar^nu` term (`mu` of `hedge(0, 1)`, `nu` of `hedge(1, 1)`): the key is
/// `X i (16 pi^2)^-2 (pbar^2 gbar^{mu nu} - pbar^mu pbar^nu) + ...`, so `X = 256 pi^4 i * coefficient(pbar^mu pbar^nu)`
/// (`256 pi^4 = (16 pi^2)^2`, the loop factor of two loops).
pub fn transverse_coefficient(v: &Atom) -> Res<Atom> {
    let mu1 = "spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(1,1))";
    let pa = parse(&format!("{NS}::pa"))?;
    let pb = parse(&format!("{NS}::pb"))?;
    let e = v
        .expand()
        .replace(parse(&format!("{PBAR}(0,{MU})"))?)
        .with(pa.clone())
        .replace(parse(&format!("{PBAR}(0,{mu1})"))?)
        .with(pb.clone())
        .expand();
    let c = e.coefficient(pa.as_view()).expand().coefficient(pb.as_view()).expand();
    let k = parse("256*𝜋^4*𝑖")?;
    Ok((c * k).expand())
}
