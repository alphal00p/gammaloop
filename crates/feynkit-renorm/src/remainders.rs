//! The remainders of bookkeeping B\* on plain data: their windows, their formation from the class sums of one order,
//! and the plain store that the checks of [`crate::checks`] read.
//!
//! # The objects
//!
//! For an order step `l` with target `T > l` and class sums `c[r, k]` (the
//! coefficient of `eta^r eps^-k`, `k >= 1`; vertex functions in
//! `(1/(16 pi^2))^l` units, the loop factor not written out):
//!
//! | entry | ghost number | keys `(r, e)` | value |
//! |---|---|---|---|
//! | `deltaS<l>` (readout) | 0 | `(0, -j)` | `-pole(j) = -sum_{k-r=j} c0[r, k]` |
//! | `E<l>` = `E*^(l)` | 0 | `(n, 0)`, `0 <= n <= T - l` | `sum_{r-k=n} c0[r, k]` |
//! | `deltaS<l>_eta` (auxiliary) | 0 | `(r, -k)`, `1 <= k <= l`, `r - k <= T - l` | `-c0[r, k]` |
//! | `hatDelta<l>` = `hatDelta*^(l)` | 1 | `(n, 0)`, `0 <= n <= T - l` | `D_n = sum_{r-k=n} c1[r, k] + tree[n]`, `[0]` hatted |
//! | `Lambda<l>` (auxiliary) | 1 | `(r, -k)` as above | `+c1[r, k]` |
//!
//! `tree[e]` is the coefficient of `eps^e` of `V_(T^(l)) + V_(b_d DeltaS^(l))` with `d = 4 - 2 eps` expanded. The
//! ghost-number-1 identities: `D_(-j) = 0` for `j = 1..l` (the unprojected pole identity) and `P D_0 = 0` (no
//! four-dimensional coordinate in `hatDelta*[0]`). Both are asserted, never dropped ([`BstarError::Identity`]).
//!
//! # Depth
//!
//! Both remainders carry exactly the keys `(n, 0)`, `n <= T - l`, and the auxiliary entries exactly the keys of the
//! certified window `r - k <= T - l` ([`remainder_keys`], [`auxiliary_window`]); with these bounds every stored entry
//! is the exact eta-lift of its diagonal value and the store of target `T` is a prefix of the store of target `T + 1`.
//! The tree side must reach `eps^(T - l)` ([`ghost1_remainders`] refuses a shallower one and a tree coefficient beyond
//! the window by name).
//!
//! # Values
//!
//! A value is a coordinate map [`Coords`] (basis element or monomial ->
//! exact rational; zeros dropped); class keys are split by transcendental
//! channel ([`Channels`]: [`RATIONAL`] or a declared constant of
//! [`crate::constants`]). Check C5 (locality) refuses a channel that the
//! tagged class rule ([`crate::constants::ClassAdmission`]) does not admit at
//! its key ([`BstarError::NonLocal`]).
//!
//! The oracle is the plain layer of the Python package's `orders` module; its exported fixtures pin this module's
//! outputs (`tests/remainders.rs`). Where the bookkeeping rules are stronger than that code (one-leg classes, key
//! windows in the header, tree beyond the window), this module follows the rules.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::remainders::{auxiliary_window, ghost0_remainders, remainder_keys, Channels, RATIONAL, coords};
//!
//! assert_eq!(remainder_keys(1, 3)?, vec![(0, 0), (1, 0), (2, 0)]);
//! assert!(remainder_keys(3, 3)?.is_empty());
//! assert!(auxiliary_window(2, 3)?.contains(&(3, 2)) && !auxiliary_window(2, 3)?.contains(&(3, 1)));
//!
//! // c0[0, 1] = -1/2 x, c0[1, 1] = 1/6 x at order 1, target 3
//! let mut keys = Channels::new();
//! keys.entry(RATIONAL.into()).or_default().insert((0, 1), coords(&[("x", "-1/2")])?);
//! keys.entry(RATIONAL.into()).or_default().insert((1, 1), coords(&[("x", "1/6")])?);
//! let g0 = ghost0_remainders(&keys, 1, 3)?;
//! assert_eq!(g0.e[RATIONAL][&0], coords(&[("x", "1/6")])?);
//! assert_eq!(g0.delta_s[RATIONAL][&1], coords(&[("x", "1/2")])?);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value};
use symbolica::domains::{integer::Integer, rational::Rational};
use thiserror::Error;

use crate::{
    constants::{ClassAdmission, Ghost, Scheme},
    store::{Bookkeeping, KeyWindow, LaurentKey, Role, key_text},
};

/// The channel of the rational part of the class keys (one definition: the
/// readout's [`crate::readout::RATIONAL`]).
pub use crate::readout::RATIONAL;

/// A value: coordinate -> exact rational (zeros dropped).
pub type Coords = BTreeMap<String, Rational>;

/// A class key `(r, k)`: the coefficient of `eta^r eps^-k` (`k >= 1`).
pub type ClassKey = (u32, u32);

/// Class keys split by channel: channel -> `(r, k)` -> value.
pub type Channels = BTreeMap<String, BTreeMap<ClassKey, Coords>>;

/// Errors of the remainders and of their checks. The variant is the kind of
/// failure (the oracle's exception class, [`Self::oracle_class`]); the message
/// names the entry, key, class or order.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum BstarError {
    /// Malformed input (a key outside the ultraviolet range, a malformed record,
    /// a tree outside its window).
    #[error("{0}")]
    Input(String),
    /// An identity of the remainders fails: never dropped.
    #[error("{0}")]
    Identity(String),
    /// A transcendental monomial its order does not admit.
    #[error("{0}")]
    NonLocal(String),
    /// A store that cannot be inserted at the requested target (S33, C4, C6
    /// on stored data, C11).
    #[error("{0}")]
    Insertability(String),
    /// Class coverage C10 fails.
    #[error("{0}")]
    Coverage(String),
    /// The ordinary tag witness C12 fails.
    #[error("{0}")]
    TagWitness(String),
    /// The admission check of C10 (a') cannot run (a malformed model file).
    #[error("{0}")]
    Admission(String),
    /// A typed refusal of a model reader ([`crate::closed_list::ReaderRefusal`], its kind and name; the text
    /// unchanged). It is this error's `source()`, so `downcast_ref::<ReaderRefusal>()` reaches it too.
    #[error("{0}")]
    Refused(#[from] crate::closed_list::ReaderRefusal),
}

impl BstarError {
    /// The exception class of the oracle for the same failure.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::remainders::BstarError;
    ///
    /// assert_eq!(BstarError::Coverage("x".into()).oracle_class(), "ClassCoverageError");
    /// ```
    pub fn oracle_class(&self) -> &'static str {
        match self {
            BstarError::Input(_) | BstarError::Admission(_) | BstarError::Refused(_) => {
                "ValueError"
            }
            BstarError::Identity(_) => "RemainderIdentityError",
            BstarError::NonLocal(_) => "NonLocalRemainder",
            BstarError::Insertability(_) => "InsertabilityError",
            BstarError::Coverage(_) => "ClassCoverageError",
            BstarError::TagWitness(_) => "TagWitnessError",
        }
    }
}

type Result<T> = std::result::Result<T, BstarError>;

fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Input(msg.into())
}

// ------------------------------------------------------------------------------------------ values

/// An exact rational from its text (`"-5/432"`, `"3"`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::remainders::rational;
/// use symbolica::domains::rational::Rational;
///
/// assert_eq!(rational("-10/4")?, Rational::new(-5, 2));
/// assert!(rational("x").is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn rational(text: &str) -> Result<Rational> {
    let bad = || input(format!("not an exact rational: {text:?}"));
    let t = text.trim();
    let (n, d) = t.split_once('/').unwrap_or((t, "1"));
    let n: Integer = n.trim().parse().map_err(|_| bad())?;
    let d: Integer = d.trim().parse().map_err(|_| bad())?;
    if d.is_zero() {
        return Err(bad());
    }
    Ok(Rational::from((n, d)))
}

/// A coordinate map from `(name, rational text)` pairs (zeros dropped).
pub fn coords(pairs: &[(&str, &str)]) -> Result<Coords> {
    let mut out = Coords::new();
    for (n, c) in pairs {
        add_into(&mut out, n, &rational(c)?);
    }
    Ok(out)
}

fn add_into(out: &mut Coords, name: &str, c: &Rational) {
    let v = out.get(name).cloned().unwrap_or_else(Rational::zero) + c;
    if v.is_zero() {
        out.remove(name);
    } else {
        out.insert(name.to_owned(), v);
    }
}

/// `a + b`.
pub fn add(a: &Coords, b: &Coords) -> Coords {
    let mut out = a.clone();
    for (n, c) in b {
        add_into(&mut out, n, c);
    }
    out
}

/// `-a`.
pub fn neg(a: &Coords) -> Coords {
    a.iter()
        .filter(|(_, c)| !c.is_zero())
        .map(|(n, c)| (n.clone(), -c.clone()))
        .collect()
}

/// `a - b`.
pub fn sub(a: &Coords, b: &Coords) -> Coords {
    add(a, &neg(b))
}

/// Whether every coordinate is zero.
pub fn is_zero(a: &Coords) -> bool {
    a.values().all(Rational::is_zero)
}

/// The sum of values (zero for none).
pub fn total<'a>(values: impl IntoIterator<Item = &'a Coords>) -> Coords {
    values
        .into_iter()
        .fold(Coords::new(), |acc, v| add(&acc, v))
}

/// The text of a value in an error: `{name: c, ...}`.
pub fn describe(a: &Coords) -> String {
    let parts: Vec<String> = a
        .iter()
        .filter(|(_, c)| !c.is_zero())
        .map(|(n, c)| format!("{n}: {c}"))
        .collect();
    format!("{{{}}}", parts.join(", "))
}

/// A coordinate map from JSON (`{name: "p/q"}`).
pub fn coords_from_json(v: &Value) -> Result<Coords> {
    let obj = v
        .as_object()
        .ok_or_else(|| input(format!("a value is a JSON object of rationals, got {v}")))?;
    let mut out = Coords::new();
    for (n, c) in obj {
        let text = match c {
            Value::String(s) => s.clone(),
            Value::Number(x) => x.to_string(),
            _ => return Err(input(format!("coordinate {n:?}: not a rational: {c}"))),
        };
        add_into(&mut out, n, &rational(&text)?);
    }
    Ok(out)
}

/// The JSON of a coordinate map (rationals as strings).
pub fn coords_to_json(a: &Coords) -> Value {
    Value::Object(
        a.iter()
            .filter(|(_, c)| !c.is_zero())
            .map(|(n, c)| (n.clone(), Value::String(c.to_string())))
            .collect(),
    )
}

/// A class key `"r,k"` (`k >= 1`).
pub fn parse_class_key(text: &str) -> Result<ClassKey> {
    let bad = || input(format!("not a class key 'r,k': {text:?}"));
    let (r, k) = text.split_once(',').ok_or_else(bad)?;
    let r: i64 = r.trim().parse().map_err(|_| bad())?;
    let k: i64 = k.trim().parse().map_err(|_| bad())?;
    if r < 0 || k < 1 {
        return Err(input(format!(
            "ultraviolet class keys (r, k) have r >= 0 and k >= 1, got ({r}, {k})"
        )));
    }
    Ok((
        u32::try_from(r).map_err(|_| bad())?,
        u32::try_from(k).map_err(|_| bad())?,
    ))
}

/// A store key from the plain JSON spelling (`"e"` or `"r,e"`).
pub fn parse_store_key(text: &str) -> Result<LaurentKey> {
    let bad = || input(format!("not a store key: {text:?}"));
    let parts: Vec<&str> = text.split(',').collect();
    let (r, e): (i64, i64) = match parts.as_slice() {
        [e] => (0, e.trim().parse().map_err(|_| bad())?),
        [r, e] => (
            r.trim().parse().map_err(|_| bad())?,
            e.trim().parse().map_err(|_| bad())?,
        ),
        _ => return Err(bad()),
    };
    let key = (
        u32::try_from(r).map_err(|_| bad())?,
        i32::try_from(e).map_err(|_| bad())?,
    );
    if key_text(key) != text {
        return Err(input(format!(
            "store key {text:?} is not in its canonical spelling {:?} (a second spelling of a key is refused)",
            key_text(key)
        )));
    }
    Ok(key)
}

/// The object keys that occur twice in one JSON object of a JSON text (a
/// JSON reader keeps the last value silently; [`PlainStore::from_json_text`]
/// refuses such a text by name).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::remainders::duplicate_json_keys;
///
/// assert_eq!(duplicate_json_keys(r#"{"a": {"0": 1, "0": 2}, "b": [{"x": 1}, {"x": 2}]}"#), vec!["0".to_owned()]);
/// ```
pub fn duplicate_json_keys(text: &str) -> Vec<String> {
    let b = text.as_bytes();
    // a stack of containers: Some(keys seen) for an object, None for an array
    let mut stack: Vec<Option<BTreeSet<String>>> = Vec::new();
    let mut out = Vec::new();
    let mut i = 0;
    let mut expect_key = false;
    while i < b.len() {
        match b[i] {
            b'{' => {
                stack.push(Some(BTreeSet::new()));
                expect_key = true;
            }
            b'[' => {
                stack.push(None);
                expect_key = false;
            }
            b'}' | b']' => {
                stack.pop();
                expect_key = false;
            }
            b',' => expect_key = matches!(stack.last(), Some(Some(_))),
            b'"' => {
                let start = i + 1;
                let mut j = start;
                while j < b.len() && b[j] != b'"' {
                    if b[j] == b'\\' {
                        j += 1;
                    }
                    j += 1;
                }
                let raw = &text[start..j.min(b.len())];
                if expect_key {
                    let key = serde_json::from_str::<String>(&format!("\"{raw}\""))
                        .unwrap_or_else(|_| raw.to_owned());
                    if let Some(Some(seen)) = stack.last_mut()
                        && !seen.insert(key.clone())
                    {
                        out.push(key);
                    }
                    expect_key = false;
                }
                i = j;
            }
            _ => {}
        }
        i += 1;
    }
    out
}

// ------------------------------------------------------------------------------------------ windows

fn check_orders(order: u32, target: u32) -> Result<()> {
    if order < 1 || target < 1 {
        return Err(input(format!(
            "order and target are integers >= 1, got {order}, {target}"
        )));
    }
    Ok(())
}

/// The store keys `(n, 0)`, `0 <= n <= T - L`, of `E<L>` and `hatDelta<L>`; empty for `T <= L` (no
/// remainder of that order is inserted).
pub fn remainder_keys(order: u32, target: u32) -> Result<Vec<LaurentKey>> {
    check_orders(order, target)?;
    Ok(if target <= order {
        Vec::new()
    } else {
        (0..=target - order).map(|n| (n, 0)).collect()
    })
}

/// The certified class keys `(r, k)` of order `L` at target `T`: `1 <= k <= L`, `r - k <= T - L`
/// (empty for `T <= L`).
pub fn auxiliary_window(order: u32, target: u32) -> Result<Vec<ClassKey>> {
    check_orders(order, target)?;
    if target <= order {
        return Ok(Vec::new());
    }
    let depth = target - order;
    Ok((1..=order)
        .flat_map(|k| (0..=depth + k).map(move |r| (r, k)))
        .collect())
}

/// The keys `(r, k)` to which the insertion sums of check C7 are needed: one
/// power of `eta` more than [`auxiliary_window`], also at `L = T` (kept for
/// C7; not used by the checks of this crate).
pub fn insertion_window(order: u32, target: u32) -> Result<Vec<ClassKey>> {
    check_orders(order, target)?;
    if order > target {
        return Ok(Vec::new());
    }
    let depth = target - order + 1;
    Ok((1..=order)
        .flat_map(|k| (0..=depth + k).map(move |r| (r, k)))
        .collect())
}

fn check_uv_keys(chans: &Channels, order: u32, what: &str) -> Result<()> {
    let bad: Vec<ClassKey> = chans
        .values()
        .flat_map(|per| per.keys())
        .filter(|(_, k)| !(1..=order).contains(k))
        .copied()
        .collect();
    if !bad.is_empty() {
        return Err(input(format!(
            "{what}: ultraviolet class keys (r, k) have r >= 0 and 1 <= k <= {order} at order {order}, got {bad:?}"
        )));
    }
    Ok(())
}

/// C5 on the channels of per-key data of the ghost number `ghost` (only the
/// keys that are read: the window and the poles `r < k`): a non-zero value in a
/// channel that the tagged class rule of order `order`
/// ([`crate::constants::ClassAdmission`]) does not admit at its key is refused,
/// naming `what`, the channel and the key.
pub fn check_locality(
    chans: &Channels,
    order: u32,
    target: u32,
    ghost: Ghost,
    what: &str,
) -> Result<()> {
    if order == 0 {
        return Err(input(format!(
            "{what}: order {order}: readouts exist from order 1"
        )));
    }
    let adm = ClassAdmission {
        order,
        scheme: Scheme::Tagged,
        ghost,
    };
    let window: BTreeSet<ClassKey> = auxiliary_window(order, target)?.into_iter().collect();
    for (name, per) in chans {
        if name == RATIONAL {
            continue;
        }
        for (rk, v) in per {
            if !(window.contains(rk) || rk.0 < rk.1) || is_zero(v) {
                continue;
            }
            // the class key's coordinates read as the admission's i32 by name (never truncated, never skipped)
            let (Ok(r), Ok(k)) = (i32::try_from(rk.0), i32::try_from(rk.1)) else {
                return Err(input(format!("{what}: the class key ({}, {}) does not fit i32", rk.0, rk.1)));
            };
            let admitted = adm
                .admits(name, r, k)
                .map_err(|e| input(format!("{what}: {e}")))?;
            if !admitted {
                let allowed: Vec<&str> = crate::constants::DECLARED
                    .iter()
                    .filter(|d| adm.admits(d.name, r, k).unwrap_or(false))
                    .map(|d| d.name)
                    .collect();
                return Err(BstarError::NonLocal(format!(
                    "{what}: the monomial {name:?} at key ({}, {}) is not admitted at order {order}, ghost number {ghost} (allowed there: {allowed:?}): a non-local remainder",
                    rk.0, rk.1
                )));
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ formation

/// The remainders of one order on one set of ghost-number-0 class sums, per channel.
#[derive(Clone, Debug, PartialEq)]
pub struct GhostZero {
    /// The order `l`.
    pub order: u32,
    /// The target `T`.
    pub target: u32,
    /// `deltaS[j] = -pole(j)`, `j = 1..l`.
    pub delta_s: BTreeMap<String, BTreeMap<u32, Coords>>,
    /// `E*[n]`, `0 <= n <= T - l` (every `n`, zeros included; empty for `T <= l`).
    pub e: BTreeMap<String, BTreeMap<u32, Coords>>,
    /// `deltaS_eta[(r, -k)] = -c0[r, k]` on the window (zeros omitted).
    pub delta_s_eta: BTreeMap<String, BTreeMap<LaurentKey, Coords>>,
}

/// The breaking of one order on one set of ghost-number-1 class sums.
#[derive(Clone, Debug, PartialEq)]
pub struct GhostOne {
    /// The order `l`.
    pub order: u32,
    /// The target `T`.
    pub target: u32,
    /// `Lambda[(r, -k)] = c1[r, k]` on the window (zeros omitted), per channel.
    pub lambda: BTreeMap<String, BTreeMap<LaurentKey, Coords>>,
    /// `loop[n] = sum_{r-k=n} c1[r, k]`, per channel.
    pub loop_part: BTreeMap<String, BTreeMap<u32, Coords>>,
    /// `tree[n]`, `0 <= n <= T - l` (rational).
    pub tree: BTreeMap<u32, Coords>,
    /// `hat[n] = D_n = loop[n] + tree[n]` (the tree in the rational channel only).
    pub hat: BTreeMap<String, BTreeMap<u32, Coords>>,
}

fn key_i(k: ClassKey) -> (i64, i64) {
    (i64::from(k.0), i64::from(k.1))
}

/// The remainders on the ghost-number-0 class sums `keys` of order `order` at target `target`: C5
/// first ([`BstarError::NonLocal`]), then `deltaS[j]`, `E*[n]` and the auxiliary keys exactly on
/// the window.
pub fn ghost0_remainders(keys: &Channels, order: u32, target: u32) -> Result<GhostZero> {
    check_orders(order, target)?;
    check_uv_keys(keys, order, "E")?;
    check_locality(keys, order, target, Ghost::Zero, "E")?;
    let window: BTreeSet<ClassKey> = auxiliary_window(order, target)?.into_iter().collect();
    let mut out = GhostZero {
        order,
        target,
        delta_s: BTreeMap::new(),
        e: BTreeMap::new(),
        delta_s_eta: BTreeMap::new(),
    };
    for (t, per) in keys {
        let ds = (1..=order)
            .map(|j| {
                let p = total(
                    per.iter()
                        .filter(|(rk, _)| key_i(**rk).1 - key_i(**rk).0 == i64::from(j))
                        .map(|(_, v)| v),
                );
                (j, neg(&p))
            })
            .collect();
        out.delta_s.insert(t.clone(), ds);
        if target > order {
            let e = (0..=target - order)
                .map(|n| {
                    (
                        n,
                        total(
                            per.iter()
                                .filter(|(rk, _)| key_i(**rk).0 - key_i(**rk).1 == i64::from(n))
                                .map(|(_, v)| v),
                        ),
                    )
                })
                .collect();
            out.e.insert(t.clone(), e);
            let aux = per
                .iter()
                .filter(|(rk, v)| window.contains(rk) && !is_zero(v))
                .map(|((r, k), v)| ((*r, -(*k as i32)), neg(v)))
                .collect();
            out.delta_s_eta.insert(t.clone(), aux);
        }
    }
    Ok(out)
}

/// The breaking on the ghost-number-1 class sums `keys` and the tree side `tree` (`e -> value`, the
/// coefficient of `eps^e` of `V_T + V_(b_d DeltaS)`, rational; every `e` with `0 <= e <= T - l`
/// must be present, an explicit zero for a vanishing coefficient; an absent pole coefficient `e <
/// 0` is zero, which the pole identity then tests). `tree_upto` (required, never defaulted): the
/// highest power of `eps` the tree side was expanded to, checked against the highest key of `tree`
/// (refused when they disagree); a tree shallower than `T - l` is refused (else `hatDelta*[n]`
/// would lose its tree part), and so is a non-zero tree coefficient at `e > T - l` or `e < -l`
/// (outside the window: never stored, never read; it means the caller's windows disagree). The
/// unprojected pole identity `D_(-j) = 0` is checked for `j = 1..l` in every channel
/// ([`BstarError::Identity`] naming the power and the channel); C5 first.
pub fn ghost1_remainders(
    keys: &Channels,
    tree: &BTreeMap<i32, Coords>,
    order: u32,
    target: u32,
    tree_upto: i32,
) -> Result<GhostOne> {
    check_orders(order, target)?;
    let what = "hatDelta";
    check_uv_keys(keys, order, what)?;
    let depth = i64::from(target) - i64::from(order);
    let outside: Vec<i32> = tree
        .iter()
        .filter(|(e, v)| {
            (i64::from(**e) < -i64::from(order) || i64::from(**e) > depth.max(0)) && !is_zero(v)
        })
        .map(|(e, _)| *e)
        .collect();
    if !outside.is_empty() {
        return Err(input(format!(
            "{what}: tree coefficients at eps^{outside:?} lie outside the window -{order} <= e <= T - L = {} of order {order} (a tree deeper than its window is not read)",
            depth.max(0)
        )));
    }
    let up = tree_upto;
    if i64::from(up) < depth {
        let missing: Vec<i64> = (i64::from(up).max(-1) + 1..=depth).collect();
        return Err(input(format!(
            "{what}: the tree side was expanded to eps^{up} only; hatDelta*[n] needs its tree part at eps^n for n <= {depth} (missing n = {missing:?})"
        )));
    }
    // The depth is read from the tree itself: a declared depth is checked against
    // the map, and every power `eps^n`, `0 <= n <= T - l`, must hold an entry (an
    // explicit zero for a vanishing coefficient). An absent coefficient inside the
    // window is never read as zero: it would drop the tree part of hatDelta*[n].
    let derived = tree.keys().next_back().copied();
    if derived != Some(up) {
        return Err(input(format!(
            "{what}: the tree side is declared expanded to eps^{up}, but its highest coefficient is at {} (the depth is read from the tree; a declaration that disagrees is refused)",
            derived.map_or_else(
                || "no power (empty tree)".to_owned(),
                |e| format!("eps^{e}")
            )
        )));
    }
    let absent: Vec<i64> = (0..=depth)
        .filter(|n| !tree.contains_key(&(*n as i32)))
        .collect();
    if !absent.is_empty() {
        return Err(input(format!(
            "{what}: the tree side has no coefficient at eps^n for n = {absent:?} inside the window 0 <= n <= T - L = {depth} (a zero must be given explicitly; an absent coefficient is never read as zero)"
        )));
    }
    check_locality(keys, order, target, Ghost::One, what)?;
    let window: BTreeSet<ClassKey> = auxiliary_window(order, target)?.into_iter().collect();
    let mut chans = keys.clone();
    chans.entry(RATIONAL.to_owned()).or_default();
    for (t, per) in &chans {
        for j in 1..=order {
            let mut d = total(
                per.iter()
                    .filter(|(rk, _)| key_i(**rk).1 - key_i(**rk).0 == i64::from(j))
                    .map(|(_, v)| v),
            );
            if t == RATIONAL
                && let Some(v) = tree.get(&-(j as i32))
            {
                d = add(&d, v);
            }
            if !is_zero(&d) {
                return Err(BstarError::Identity(format!(
                    "{what}: the pole identity fails at eps^-{j} (channel {t:?}): sum_(k-r={j}) c1[r, k] + [V_T]_(eps^-{j}) = {}, not zero (never dropped)",
                    describe(&d)
                )));
            }
        }
    }
    let mut out = GhostOne {
        order,
        target,
        lambda: BTreeMap::new(),
        loop_part: BTreeMap::new(),
        tree: BTreeMap::new(),
        hat: BTreeMap::new(),
    };
    if depth < 0 {
        return Ok(out);
    }
    let depth = depth as u32;
    out.tree = (0..=depth)
        .map(|n| (n, tree.get(&(n as i32)).cloned().unwrap_or_default()))
        .collect();
    for (t, per) in &chans {
        let lp: BTreeMap<u32, Coords> = (0..=depth)
            .map(|n| {
                (
                    n,
                    total(
                        per.iter()
                            .filter(|(rk, _)| key_i(**rk).0 - key_i(**rk).1 == i64::from(n))
                            .map(|(_, v)| v),
                    ),
                )
            })
            .collect();
        let hat = lp
            .iter()
            .map(|(n, v)| {
                (
                    *n,
                    if t == RATIONAL {
                        add(v, &out.tree[n])
                    } else {
                        v.clone()
                    },
                )
            })
            .collect();
        out.hat.insert(t.clone(), hat);
        out.loop_part.insert(t.clone(), lp);
        let aux = per
            .iter()
            .filter(|(rk, v)| window.contains(rk) && !is_zero(v))
            .map(|((r, k), v)| ((*r, -(*k as i32)), v.clone()))
            .collect();
        out.lambda.insert(t.clone(), aux);
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ plain store

/// The form of a basis element of a plain store.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// `b`: barred (four-dimensional).
    Barred,
    /// `e`: hatted (every monomial with a hatted object).
    Hatted,
    /// `f`: an element with a full object (neither).
    Full,
}

impl Form {
    /// The form of a spelling (`b`, `e`, `f`).
    pub fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "b" => Form::Barred,
            "e" => Form::Hatted,
            "f" => Form::Full,
            _ => return None,
        })
    }

    /// The spelling.
    pub fn as_str(self) -> &'static str {
        match self {
            Form::Barred => "b",
            Form::Hatted => "e",
            Form::Full => "f",
        }
    }
}

/// A basis element of a plain store: its leg class (sorted) and form.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Element {
    /// The leg class, sorted.
    pub class: Vec<String>,
    /// The form.
    pub form: Form,
}

/// A store entry on plain data (the oracle's `PlainEntry`): `laurent[(r, e)]` a
/// coordinate map on named basis elements (vertex functions in
/// `(1/(16 pi^2))^L` units, the loop factor not written out).
#[derive(Clone, Debug, PartialEq)]
pub struct PlainEntry {
    /// The name.
    pub name: String,
    /// The loop order.
    pub loop_order: u32,
    /// The role.
    pub role: Role,
    /// Key -> value (a key with a zero value is kept: a computed zero).
    pub laurent: BTreeMap<LaurentKey, Coords>,
    /// The bookkeeping.
    pub bookkeeping: Bookkeeping,
    /// `false` for an auxiliary entry.
    pub vertex: bool,
}

impl PlainEntry {
    /// The keys, ascending.
    pub fn keys(&self) -> Vec<LaurentKey> {
        self.laurent.keys().copied().collect()
    }

    /// The value at a key (zero if absent).
    pub fn coefficient(&self, key: LaurentKey) -> Coords {
        self.laurent.get(&key).cloned().unwrap_or_default()
    }

    /// The JSON of the oracle (`{"name", "loop_order", "role", "laurent",
    /// ["bookkeeping"], ["vertex": false]}`).
    pub fn to_json(&self) -> Value {
        let mut o = Map::new();
        o.insert("name".into(), Value::String(self.name.clone()));
        o.insert("loop_order".into(), Value::from(self.loop_order));
        o.insert("role".into(), Value::String(self.role.as_str().into()));
        o.insert(
            "laurent".into(),
            Value::Object(
                self.laurent
                    .iter()
                    .map(|(k, v)| (key_text(*k), coords_to_json(v)))
                    .collect(),
            ),
        );
        if self.bookkeeping != Bookkeeping::Common {
            o.insert(
                "bookkeeping".into(),
                Value::String(self.bookkeeping.as_str().into()),
            );
        }
        if !self.vertex {
            o.insert("vertex".into(), Value::Bool(false));
        }
        Value::Object(o)
    }

    /// Reads the oracle's JSON.
    pub fn from_json(v: &Value) -> Result<Self> {
        let name = v["name"]
            .as_str()
            .ok_or_else(|| input(format!("a plain entry needs a name: {v}")))?
            .to_owned();
        let err = |r: &str| input(format!("entry {name:?}: {r}"));
        let loop_order = v["loop_order"]
            .as_u64()
            .and_then(|x| u32::try_from(x).ok())
            .ok_or_else(|| err("loop_order"))?;
        let role = Role::parse(v["role"].as_str().unwrap_or(""))
            .ok_or_else(|| err("role is one of tree, breaking, ct_singular, ct_finite"))?;
        let bookkeeping =
            Bookkeeping::parse(v.get("bookkeeping").and_then(Value::as_str).unwrap_or(""))
                .ok_or_else(|| err("bookkeeping is '', 'A' or 'B'"))?;
        let vertex = v.get("vertex").and_then(Value::as_bool).unwrap_or(true);
        let mut laurent = BTreeMap::new();
        for (k, c) in v["laurent"]
            .as_object()
            .ok_or_else(|| err("laurent is an object"))?
        {
            laurent.insert(parse_store_key(k)?, coords_from_json(c)?);
        }
        Ok(PlainEntry {
            name,
            loop_order,
            role,
            laurent,
            bookkeeping,
            vertex,
        })
    }

    /// The key window of the entry in a store of target `target` (the same record as
    /// [`crate::store::StoreEntry::window`]).
    pub fn window(&self, target: u32) -> KeyWindow {
        let keys = self.keys();
        KeyWindow {
            loop_order: self.loop_order,
            r_max: keys.iter().map(|k| k.0).max().unwrap_or(0),
            e_min: keys.iter().map(|k| k.1).min().unwrap_or(0),
            e_max: keys.iter().map(|k| k.1).max().unwrap_or(0),
            depth: (self.bookkeeping == Bookkeeping::B)
                .then(|| i64::from(target) - i64::from(self.loop_order)),
        }
    }
}

/// A store on plain data (the oracle's `PlainStore`), with the header that the
/// rules ask for: the target, the key window of every entry
/// ([`Self::windows`]), the classes each remainder was computed on, and the
/// one-leg classes that are listed as not insertable (no record, a value if one
/// was computed).
#[derive(Clone, Debug, PartialEq)]
pub struct PlainStore {
    /// The target order `T`.
    pub target: u32,
    /// The entries (unique names).
    pub entries: Vec<PlainEntry>,
    /// Element name -> class and form.
    pub basis: BTreeMap<String, Element>,
    /// Remainder entry -> the classes it was computed on (sorted classes).
    pub remainder_classes: BTreeMap<String, Vec<Vec<String>>>,
    /// The antighost and auxiliary fields (C10 (c)).
    pub excluded_fields: BTreeSet<String>,
    /// The ghost number of each field (optional).
    pub ghost_numbers: BTreeMap<String, i32>,
    /// Remainder entry -> the one-leg classes of `F^g_L ∪ T_L` listed as not
    /// insertable, with the value computed there per key (if any).
    pub not_insertable_one_leg:
        BTreeMap<String, BTreeMap<Vec<String>, BTreeMap<LaurentKey, Coords>>>,
    /// The continuation in which the B\* vertices are inserted ([`INSERTION_FORM_W`]); `None`: not
    /// recorded, which [`crate::checks::check_insertable`] refuses unless told why.
    pub insertion_form: Option<String>,
}

/// The adopted insertion form of the stored B\* vertices: barred objects barred, hatted hatted, no
/// `V_r` component (the W-form).
pub const INSERTION_FORM_W: &str = "W";

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

fn class_from_json(v: &Value) -> Result<Vec<String>> {
    let a = v
        .as_array()
        .ok_or_else(|| input(format!("a class is a list of field names, got {v}")))?;
    a.iter()
        .map(|x| {
            x.as_str()
                .map(str::to_owned)
                .ok_or_else(|| input(format!("a field name is a string, got {x}")))
        })
        .collect()
}

impl PlainStore {
    /// A checked store (unique names, coordinates on known elements).
    pub fn new(
        target: u32,
        entries: Vec<PlainEntry>,
        basis: BTreeMap<String, Element>,
    ) -> Result<Self> {
        let s = PlainStore {
            target,
            entries,
            basis,
            remainder_classes: BTreeMap::new(),
            excluded_fields: BTreeSet::new(),
            ghost_numbers: BTreeMap::new(),
            not_insertable_one_leg: BTreeMap::new(),
            insertion_form: None,
        };
        s.check()?;
        Ok(s)
    }

    /// The invariants of the oracle's `PlainStore.__post_init__`.
    pub fn check(&self) -> Result<()> {
        if self.target < 1 {
            return Err(input(format!(
                "the target order of a store is an integer >= 1, got {}",
                self.target
            )));
        }
        let names: BTreeSet<&String> = self.entries.iter().map(|e| &e.name).collect();
        if names.len() != self.entries.len() {
            return Err(input("a plain store has unique entry names"));
        }
        let unknown: BTreeSet<&String> = self
            .entries
            .iter()
            .flat_map(|e| e.laurent.values())
            .flat_map(|v| v.keys())
            .filter(|n| !self.basis.contains_key(*n))
            .collect();
        if !unknown.is_empty() {
            return Err(input(format!(
                "plain store: coordinates on unknown basis elements {unknown:?}"
            )));
        }
        Ok(())
    }

    /// The entry of a name.
    pub fn entry(&self, name: &str) -> Option<&PlainEntry> {
        self.entries.iter().find(|e| e.name == name)
    }

    /// The class of an element (sorted).
    pub fn element_class(&self, name: &str) -> Option<&Vec<String>> {
        self.basis.get(name).map(|e| &e.class)
    }

    /// Whether an element is hatted (form `e`).
    pub fn hatted(&self, name: &str) -> bool {
        self.basis.get(name).is_some_and(|e| e.form == Form::Hatted)
    }

    /// The classes a value has a non-zero coordinate on.
    pub fn classes_of(&self, value: &Coords) -> BTreeSet<Vec<String>> {
        value
            .iter()
            .filter(|(_, c)| !c.is_zero())
            .filter_map(|(n, _)| self.element_class(n).cloned())
            .collect()
    }

    /// The part of a value on one class.
    pub fn restrict(&self, value: &Coords, class: &[String]) -> Coords {
        let c = sorted(class);
        value
            .iter()
            .filter(|(n, _)| self.element_class(n) == Some(&c))
            .map(|(n, v)| (n.clone(), v.clone()))
            .collect()
    }

    /// The key windows of every entry (the header).
    pub fn windows(&self) -> Vec<(String, KeyWindow)> {
        self.entries
            .iter()
            .map(|e| (e.name.clone(), e.window(self.target)))
            .collect()
    }

    /// The header: format, target, key window per entry, computed classes per
    /// remainder, one-leg classes listed as not insertable.
    pub fn header(&self) -> Value {
        let windows: Map<String, Value> = self
            .windows()
            .into_iter()
            .map(|(n, w)| {
                let mut o = Map::new();
                o.insert("loop_order".into(), Value::from(w.loop_order));
                o.insert("r_max".into(), Value::from(w.r_max));
                o.insert("e_min".into(), Value::from(w.e_min));
                o.insert("e_max".into(), Value::from(w.e_max));
                if let Some(d) = w.depth {
                    o.insert("depth".into(), Value::from(d));
                }
                (n, Value::Object(o))
            })
            .collect();
        let mut h = Map::new();
        h.insert(
            "format".into(),
            Value::String("feynkit-renorm-plain-store/1".into()),
        );
        h.insert("target".into(), Value::from(self.target));
        h.insert("windows".into(), Value::Object(windows));
        if let Some(f) = &self.insertion_form {
            h.insert("insertion_form".into(), Value::String(f.clone()));
        }
        h.insert(
            "not_insertable_one_leg".into(),
            Value::Object(
                self.not_insertable_one_leg
                    .iter()
                    .map(|(n, per)| {
                        (
                            n.clone(),
                            Value::Array(
                                per.iter()
                                    .map(|(c, vals)| {
                                        let mut o = Map::new();
                                        o.insert("class".into(), Value::from(c.clone()));
                                        o.insert(
                                            "values".into(),
                                            Value::Object(
                                                vals.iter()
                                                    .map(|(k, v)| (key_text(*k), coords_to_json(v)))
                                                    .collect(),
                                            ),
                                        );
                                        Value::Object(o)
                                    })
                                    .collect(),
                            ),
                        )
                    })
                    .collect(),
            ),
        );
        Value::Object(h)
    }

    /// The JSON (the oracle's `PlainStore.to_dict` plus `"header"`).
    pub fn to_json(&self) -> Value {
        let mut o = Map::new();
        o.insert("target".into(), Value::from(self.target));
        o.insert(
            "entries".into(),
            Value::Array(self.entries.iter().map(PlainEntry::to_json).collect()),
        );
        o.insert(
            "basis".into(),
            Value::Object(
                self.basis
                    .iter()
                    .map(|(n, b)| {
                        let mut e = Map::new();
                        e.insert("class".into(), Value::from(b.class.clone()));
                        e.insert("form".into(), Value::String(b.form.as_str().into()));
                        (n.clone(), Value::Object(e))
                    })
                    .collect(),
            ),
        );
        o.insert(
            "remainder_classes".into(),
            Value::Object(
                self.remainder_classes
                    .iter()
                    .map(|(n, cs)| (n.clone(), Value::from(cs.clone())))
                    .collect(),
            ),
        );
        o.insert(
            "excluded_fields".into(),
            Value::from(self.excluded_fields.iter().cloned().collect::<Vec<_>>()),
        );
        if !self.ghost_numbers.is_empty() {
            o.insert(
                "ghost_numbers".into(),
                Value::Object(
                    self.ghost_numbers
                        .iter()
                        .map(|(k, v)| (k.clone(), Value::from(*v)))
                        .collect(),
                ),
            );
        }
        o.insert("header".into(), self.header());
        Value::Object(o)
    }

    /// Reads the oracle's JSON (and this module's; a header that disagrees
    /// with the entries is refused). A parsed value cannot show a key that
    /// the text gave twice (the JSON reader kept the last value): a store read
    /// from text goes through [`Self::from_json_text`], which refuses it.
    pub fn from_json(v: &Value) -> Result<Self> {
        let target = v["target"]
            .as_u64()
            .and_then(|x| u32::try_from(x).ok())
            .ok_or_else(|| input("a plain store needs an integer target >= 1"))?;
        let entries = v["entries"]
            .as_array()
            .ok_or_else(|| input("a plain store needs a list of entries"))?
            .iter()
            .map(PlainEntry::from_json)
            .collect::<Result<Vec<_>>>()?;
        let mut basis = BTreeMap::new();
        let mut bad_forms = Vec::new();
        for (n, b) in v["basis"]
            .as_object()
            .ok_or_else(|| input("a plain store needs a basis object"))?
        {
            let class = sorted(&class_from_json(&b["class"])?);
            match b.get("form").and_then(Value::as_str).and_then(Form::parse) {
                Some(form) => {
                    basis.insert(n.clone(), Element { class, form });
                }
                None => bad_forms.push(n.clone()),
            }
        }
        if !bad_forms.is_empty() {
            return Err(input(format!(
                "plain store: basis elements {bad_forms:?} have no form 'b' (barred), 'e' (hatted) or 'f' (full)"
            )));
        }
        let mut s = PlainStore::new(target, entries, basis)?;
        if let Some(rc) = v.get("remainder_classes").and_then(Value::as_object) {
            for (n, cs) in rc {
                let cs = cs
                    .as_array()
                    .ok_or_else(|| input(format!("remainder classes of {n:?}: a list")))?
                    .iter()
                    .map(|c| class_from_json(c).map(|c| sorted(&c)))
                    .collect::<Result<Vec<_>>>()?;
                let set: BTreeSet<&Vec<String>> = cs.iter().collect();
                if set.len() != cs.len() {
                    return Err(input(format!(
                        "entry '{n}': its record of computed classes lists a class twice"
                    )));
                }
                s.remainder_classes.insert(n.clone(), cs);
            }
        }
        if let Some(ex) = v.get("excluded_fields").and_then(Value::as_array) {
            s.excluded_fields = ex
                .iter()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
        }
        if let Some(g) = v.get("ghost_numbers").and_then(Value::as_object) {
            for (k, x) in g {
                let n = x
                    .as_i64()
                    .and_then(|n| i32::try_from(n).ok())
                    .ok_or_else(|| input(format!("ghost number of {k:?}")))?;
                s.ghost_numbers.insert(k.clone(), n);
            }
        }
        if let Some(h) = v.get("header") {
            s.insertion_form = h
                .get("insertion_form")
                .and_then(Value::as_str)
                .map(str::to_owned);
            if let Some(one) = h.get("not_insertable_one_leg").and_then(Value::as_object) {
                for (n, list) in one {
                    let mut per = BTreeMap::new();
                    for item in list.as_array().into_iter().flatten() {
                        let c = sorted(&class_from_json(&item["class"])?);
                        let mut vals = BTreeMap::new();
                        if let Some(o) = item.get("values").and_then(Value::as_object) {
                            for (k, x) in o {
                                vals.insert(parse_store_key(k)?, coords_from_json(x)?);
                            }
                        }
                        per.insert(c, vals);
                    }
                    s.not_insertable_one_leg.insert(n.clone(), per);
                }
            }
            if *h != s.header() {
                return Err(input(
                    "plain store: the header disagrees with the entries (target, key windows or one-leg records)",
                ));
            }
        }
        Ok(s)
    }

    /// Reads a store from its JSON TEXT, refusing a key that occurs twice in
    /// one JSON object (a JSON reader keeps the last value silently) before
    /// [`Self::from_json`].
    pub fn from_json_text(text: &str) -> Result<Self> {
        let dup = duplicate_json_keys(text);
        if !dup.is_empty() {
            return Err(input(format!(
                "plain store: the JSON keys {dup:?} occur twice in one object (a key given twice is refused)"
            )));
        }
        let v: Value =
            serde_json::from_str(text).map_err(|e| input(format!("plain store JSON: {e}")))?;
        Self::from_json(&v)
    }

    /// Moves the parts of the remainder entry `name` on one-leg classes into
    /// the header as "not insertable (one leg)" (a one-leg class carries
    /// no remainder record; such a part enters no loop graph). Returns the
    /// classes moved.
    pub fn split_one_leg(&mut self, name: &str) -> Result<Vec<Vec<String>>> {
        let basis = self.basis.clone();
        let one_leg = |n: &String| basis.get(n).is_some_and(|e| e.class.len() < 2);
        let entry = self
            .entries
            .iter_mut()
            .find(|e| e.name == name)
            .ok_or_else(|| input(format!("no entry {name:?}")))?;
        let mut moved: BTreeMap<Vec<String>, BTreeMap<LaurentKey, Coords>> = BTreeMap::new();
        for (k, v) in entry.laurent.iter_mut() {
            let parts: Vec<String> = v.keys().filter(|n| one_leg(n)).cloned().collect();
            for n in parts {
                let c = v.remove(&n).expect("present");
                let class = basis[&n].class.clone();
                let slot = moved.entry(class).or_default().entry(*k).or_default();
                add_into(slot, &n, &c);
            }
        }
        let classes: Vec<Vec<String>> = moved.keys().cloned().collect();
        let rec = self
            .not_insertable_one_leg
            .entry(name.to_owned())
            .or_default();
        for (c, vals) in moved {
            rec.insert(c, vals);
        }
        Ok(classes)
    }
}

/// The B\* entries of one order on plain coordinate maps (the oracle's `plain_bstar_entries`; rational
/// channel only): `E<l>` and `deltaS<l>_eta` from `ghost0`, `hatDelta<l>` and `Lambda<l>` from `ghost1`,
/// at EVERY key of the window, zero values included (`(n, 0)` for `n <= T - L`; the auxiliary window), so
/// that the key window the header records is the window the writer formed and a writer one key short is
/// refused by C4 ([`crate::checks::check_insertable`]; the oracle drops zero keys). An order `L >= T` is
/// refused (the entries exist only for `L <= T - 1`). `hatted(name)` says whether a coordinate is on a
/// hatted element; `P D_0 != 0` (a coordinate of `hatDelta*[0]` that is not hatted) is refused naming the
/// coordinates.
pub fn plain_bstar_entries(
    ghost0: Option<&GhostZero>,
    ghost1: Option<&GhostOne>,
    hatted: impl Fn(&str) -> bool,
) -> Result<Vec<PlainEntry>> {
    let mut out = Vec::new();
    let rational_only = |chans: Vec<&String>| -> Result<()> {
        let other: Vec<&String> = chans.into_iter().filter(|t| *t != RATIONAL).collect();
        if other.is_empty() {
            Ok(())
        } else {
            Err(input(format!(
                "plain B* entries take the rational channel only, got {other:?}"
            )))
        }
    };
    let bstar =
        |name: String, lo: u32, role: Role, laurent: BTreeMap<LaurentKey, Coords>, vertex: bool| {
            PlainEntry {
                name,
                loop_order: lo,
                role,
                laurent,
                bookkeeping: Bookkeeping::B,
                vertex,
            }
        };
    let below = |lo: u32, t: u32, name: &str| -> Result<()> {
        if t <= lo {
            return Err(input(format!(
                "entry '{name}{lo}': a B* entry of order {lo} is written only for a target T > {lo} (the target is {t})"
            )));
        }
        Ok(())
    };
    // every key of the window, zeros included: the header's window is then what was written
    let full_aux = |lo: u32,
                    t: u32,
                    have: BTreeMap<LaurentKey, Coords>|
     -> Result<BTreeMap<LaurentKey, Coords>> {
        let mut out: BTreeMap<LaurentKey, Coords> = auxiliary_window(lo, t)?
            .into_iter()
            .map(|(r, k)| ((r, -(k as i32)), Coords::new()))
            .collect();
        for (k, v) in have {
            if !out.contains_key(&k) {
                return Err(input(format!(
                    "an auxiliary key ({}, {}) outside the window",
                    k.0, k.1
                )));
            }
            out.insert(k, v);
        }
        Ok(out)
    };
    if let Some(g0) = ghost0 {
        rational_only(g0.e.keys().collect())?;
        let lo = g0.order;
        below(lo, g0.target, "E")?;
        let e: BTreeMap<LaurentKey, Coords> = (0..=g0.target - lo)
            .map(|n| {
                (
                    (n, 0),
                    g0.e.get(RATIONAL)
                        .and_then(|m| m.get(&n))
                        .cloned()
                        .unwrap_or_default(),
                )
            })
            .collect();
        out.push(bstar(format!("E{lo}"), lo, Role::CtFinite, e, true));
        let aux = full_aux(
            lo,
            g0.target,
            g0.delta_s_eta.get(RATIONAL).cloned().unwrap_or_default(),
        )?;
        out.push(bstar(
            format!("deltaS{lo}_eta"),
            lo,
            Role::CtSingular,
            aux,
            false,
        ));
    }
    if let Some(g1) = ghost1 {
        rational_only(g1.hat.keys().collect())?;
        let lo = g1.order;
        below(lo, g1.target, "hatDelta")?;
        let hat = g1.hat.get(RATIONAL).cloned().unwrap_or_default();
        let d0 = hat.get(&0).cloned().unwrap_or_default();
        let phys: Coords = d0
            .iter()
            .filter(|(n, c)| !c.is_zero() && !hatted(n))
            .map(|(n, c)| (n.clone(), c.clone()))
            .collect();
        if !phys.is_empty() {
            return Err(BstarError::Identity(format!(
                "hatDelta{lo}: key (0, 0): P D_0 = {} is not zero (X_{lo} + b DeltaS^({lo}) != 0; never dropped)",
                describe(&phys)
            )));
        }
        let h: BTreeMap<LaurentKey, Coords> = (0..=g1.target - lo)
            .map(|n| ((n, 0), hat.get(&n).cloned().unwrap_or_default()))
            .collect();
        out.push(bstar(format!("hatDelta{lo}"), lo, Role::Breaking, h, true));
        let aux = full_aux(
            lo,
            g1.target,
            g1.lambda.get(RATIONAL).cloned().unwrap_or_default(),
        )?;
        out.push(bstar(format!("Lambda{lo}"), lo, Role::Breaking, aux, false));
    }
    Ok(out)
}

/// The class data of one class of one order: its ghost number, its sums per
/// channel and key, and whether the data were computed on it. Only classes
/// whose data were computed (computed zeros included) are recorded as
/// computed classes of a remainder: check C10 (a) compares that record with
/// `F^g_L ∪ T_L`, so it fails when the data miss a class (never the fit
/// universe; the Python code compared the fit universe).
#[derive(Clone, Debug, PartialEq)]
pub struct ClassKeys {
    /// The leg class (sorted).
    pub class: Vec<String>,
    /// The ghost number (0 or 1).
    pub ghost_number: i32,
    /// The order `l`.
    pub order: u32,
    /// The class sums per channel.
    pub keys: Channels,
    /// The tree side `e -> value` (ghost number 1) and its depth.
    pub tree: BTreeMap<i32, Coords>,
    /// The highest power of `eps` the tree side was expanded to.
    pub tree_upto: Option<i32>,
}

impl ClassKeys {
    /// The plain B\* entries of this class at target `target`
    /// ([`ghost0_remainders`] / [`ghost1_remainders`], then
    /// [`plain_bstar_entries`]); a ghost-1 class without its tree depth is
    /// refused (required, never defaulted).
    pub fn entries(&self, target: u32, hatted: impl Fn(&str) -> bool) -> Result<Vec<PlainEntry>> {
        match self.ghost_number {
            0 => plain_bstar_entries(
                Some(&ghost0_remainders(&self.keys, self.order, target)?),
                None,
                hatted,
            ),
            1 => {
                let up = self.tree_upto.ok_or_else(|| {
                    input(format!(
                        "class {:?}: the depth to which its tree side was expanded is not given (required for hatDelta*)",
                        self.class
                    ))
                })?;
                let g1 = ghost1_remainders(&self.keys, &self.tree, self.order, target, up)?;
                plain_bstar_entries(None, Some(&g1), hatted)
            }
            g => Err(input(format!(
                "class {:?}: ghost number {g}, not 0 or 1",
                self.class
            ))),
        }
    }
}

/// The classes on which a set of class data was computed (sorted, unique),
/// per ghost number: the record of [`PlainStore::remainder_classes`].
pub fn computed_classes(data: &[ClassKeys], ghost_number: i32) -> Vec<Vec<String>> {
    let set: BTreeSet<Vec<String>> = data
        .iter()
        .filter(|d| d.ghost_number == ghost_number)
        .map(|d| sorted(&d.class))
        .collect();
    set.into_iter().collect()
}

// ------------------------------------------------------------------------------------------ the order store

/// Writes plain B\* entries into the order store's form (the store module's [`crate::store::StoreEntry`]): every
/// coordinate becomes its element's functional, the loop factor `(1/(16 pi^2))^L` is written out (the store's
/// coefficients carry it), a computed zero keeps its key with a zero functional, and bookkeeping and vertex flag are
/// kept. The store's own [`crate::store::OrderStore::add`] then checks the key window of the target and its header
/// records it.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
/// use feynkit_renorm::{functional::LocalFunctional, remainders::{PlainEntry, coords, to_store_entries}, store::{Bookkeeping, OrderStore, Role}};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)*hepkit_renorm::{}::occ(1,hepkit_renorm_field::{}::src_gh_B)")?;
/// let elements = BTreeMap::from([("x".to_owned(), f)]);
/// let e = PlainEntry { name: "E1".into(), loop_order: 1, role: Role::CtFinite,
///     laurent: BTreeMap::from([((0, 0), coords(&[("x", "1/6")])?), ((2, 0), coords(&[])?)]),
///     bookkeeping: Bookkeeping::B, vertex: true };
/// let entries = to_store_entries(&[e], &elements, model.fields())?;
/// let mut store = OrderStore::new(model.name(), 3)?;
/// store.add(entries[0].clone())?;
/// assert_eq!(store.windows()[0].1.depth, Some(2));
/// let mut too_low = OrderStore::new(model.name(), 2)?;
/// assert!(too_low.add(entries[0].clone()).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn to_store_entries(
    entries: &[PlainEntry],
    elements: &BTreeMap<String, crate::functional::LocalFunctional>,
    fields: &crate::fields::FieldTable,
) -> Result<Vec<crate::store::StoreEntry>> {
    use symbolica::atom::{Atom, AtomCore, Symbol};
    let fe = |e: crate::functional::FunctionalError| input(e.to_string());
    let mut out = Vec::new();
    for e in entries {
        let lf = (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2)))
            .pow(Atom::num(-i64::from(e.loop_order)));
        let mut laurent = Vec::new();
        for (k, v) in &e.laurent {
            let mut d = crate::functional::Density::zero();
            for (n, c) in v.iter().filter(|(_, c)| !c.is_zero()) {
                let f = elements.get(n).ok_or_else(|| {
                    input(format!(
                        "entry '{}', key ({}, {}): no functional for the element {n:?}",
                        e.name, k.0, k.1
                    ))
                })?;
                let term = f
                    .density()
                    .scale(fields, &(Atom::num(c.clone()) * &lf))
                    .map_err(fe)?;
                d = &d + &term;
            }
            laurent.push((
                *k,
                crate::functional::LocalFunctional::integrate(d).map_err(fe)?,
            ));
        }
        let mut s = crate::store::StoreEntry::new(
            &e.name,
            e.loop_order,
            e.role,
            laurent,
            "B* remainder (plain)",
        )
        .map_err(|x| input(x.to_string()))?;
        s.bookkeeping = e.bookkeeping;
        s.vertex = e.vertex;
        s.check().map_err(|x| input(x.to_string()))?;
        out.push(s);
    }
    Ok(out)
}

/// The key skeleton of an order store ([`crate::store::OrderStore`]) as
/// a plain store: every entry with its name, loop order, role, bookkeeping,
/// vertex flag and keys (values empty), the recorded classes; so that the key
/// and name checks of C4 and C11 run on a store as it is read back
/// ([`crate::checks::check_bstar_keys`]). Values are not compared here.
pub fn key_skeleton(store: &crate::store::OrderStore) -> PlainStore {
    PlainStore {
        target: store.target(),
        entries: store
            .entries()
            .iter()
            .map(|e| PlainEntry {
                name: e.name.clone(),
                loop_order: e.loop_order,
                role: e.role,
                laurent: e.laurent.keys().map(|k| (*k, Coords::new())).collect(),
                bookkeeping: e.bookkeeping,
                vertex: e.vertex,
            })
            .collect(),
        basis: BTreeMap::new(),
        remainder_classes: store
            .remainder_classes()
            .iter()
            .map(|(n, cs)| (n.clone(), cs.iter().map(|c| sorted(c)).collect()))
            .collect(),
        excluded_fields: BTreeSet::new(),
        ghost_numbers: BTreeMap::new(),
        not_insertable_one_leg: BTreeMap::new(),
        insertion_form: None,
    }
}
