//! Class sums of per-graph counterterms by Laurent keys `(r, k)`.
//!
//! A key `(r, k)` holds the coefficient of `eta^r eps^-k` of a graph's `K_f T
//! Rbar_eta G` (bookkeeping B\*): `r` is the power of the evanescent tag, `k`
//! the pole order. A class is a leg class of the model (a multiset of fields);
//! at component level it has one sum per component tuple (one written particle
//! per leg), since the components of a multiplet are separate particles of the
//! written model.
//!
//! The readouts of the diagonal `eta = eps` are those of the report:
//! `pole(j) = sum_{k - r = j} c[r, k]` ([`diagonal`]) and
//! `finite() = sum_{r = k >= 1} c[r, k]` ([`finite`]). The physical projection
//! `P` ([`Spaces::physical`]) sets every hatted object to zero and reads every
//! full slot as barred (external objects live in `W = V_4 + V_h`).
//!
//! Units and sign (the engine's record contract). The forest returns, per graph,
//! `Z(G) = -K_f T Rbar_eta G` with GammaLoop's per-loop normalisation `c` in
//! place of the Minkowski one `m` (the MS-bar measure `d^d k/(2 pi)^d` of the
//! amplitude with vertices `i V`), once per loop. A graph's keys are therefore
//! turned into `K_f T Rbar_eta G` of its Minkowski amplitude by the factor
//! `-(m/c)^L` of its own loop count `L` ([`krg_factor`]): a factor fitted at
//! one loop and applied at two has the wrong sign at every even `L`.
//! [`ClassSum::add_record`] does this conversion with the record's own loop
//! count and its run's ratio `m/c` ([`GraphRecord::loop_ratio`]); a class
//! sum therefore holds `K_f T Rbar_eta G` summed over graphs of any loop
//! count (two-loop graphs and one-loop graphs with an order-1 vertex alike).
//!
//! Values are compared as values: [`equal`] subtracts and expands, never
//! compares texts (two runs may write the same value differently). Two keys
//! of equal value can still differ as atoms when their dummy indices carry
//! different labels: [`ClassSum::differences_with`] compares in a form the
//! caller chooses (for example one free of dummy labels).

use std::collections::BTreeMap;

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function, symbol,
};

/// A Laurent key: `(r, k)` is the coefficient of `eta^r eps^-k`.
///
/// ```
/// use gammaloop_renorm::classsum::{Key, key_text};
///
/// // eta / eps^2
/// let key: Key = (1, 2);
/// assert_eq!(key_text(key), "1,2");
/// ```
pub type Key = (u32, u32);

/// The keys of one graph or of one class sum.
///
/// ```
/// use gammaloop_renorm::classsum::Keys;
/// use symbolica::atom::Atom;
///
/// // 3/eps + (1/2) eta/eps^2
/// let keys = Keys::from([((0, 1), Atom::num(3)), ((1, 2), Atom::num((1, 2)))]);
/// assert_eq!(keys[&(1, 2)], Atom::num((1, 2)));
/// ```
pub type Keys = BTreeMap<Key, Atom>;

/// The factor `-(loop_ratio)^loops` that turns the keys of a graph with `loops`
/// loops into `K_f T Rbar_eta G` of its Minkowski amplitude (see the module
/// documentation). `loop_ratio` is `m/c`: the Minkowski MS-bar per-loop factor
/// over GammaLoop's per-loop factor, as the run that wrote the keys computed it
/// from its settings ([`GraphRecord::loop_ratio`]). With GammaLoop's default
/// `additional_normalization = -1` the ratio is `-1`, so one-loop keys are `K
/// R̄ G` and two-loop keys are `-K R̄ G`.
///
/// ```
/// use gammaloop_renorm::classsum::krg_factor;
/// use symbolica::atom::Atom;
///
/// let ratio = Atom::num(-1);
/// assert_eq!(krg_factor(1, &ratio), Atom::num(1));
/// assert_eq!(krg_factor(2, &ratio), Atom::num(-1));
/// assert_eq!(krg_factor(3, &ratio), Atom::num(1));
/// ```
pub fn krg_factor(loops: usize, loop_ratio: &Atom) -> Atom {
    let loops = i64::try_from(loops).expect("a loop count fits an i64");
    (-loop_ratio.pow(Atom::num(loops))).expand()
}

/// The coupling symbols of a model file with their expressions in the
/// external parameters. A check whose outcome depends on the values of the
/// couplings (step (2): `P c1[0, k] = 0` holds only where, for example,
/// `GC_63 = -GC_62` cancels) must see the couplings by their values.
///
/// ```
/// use gammaloop_renorm::classsum::Couplings;
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
///
/// let model = r#"{"couplings": [{"name": "GC_A", "expression": "gq"},
///                               {"name": "GC_B", "expression": "(-1)*gq"}]}"#;
/// let couplings = Couplings::from_model_json(model, "doc_couplings").unwrap();
/// let value = Atom::var(symbol!("doc_couplings::GC_A")) + Atom::var(symbol!("doc_couplings::GC_B"));
/// assert!(!value.expand().is_zero());
/// assert!(couplings.values(&value).is_zero());
/// ```
#[derive(Debug, Clone, Default)]
pub struct Couplings {
    pairs: Vec<(Symbol, Atom)>,
}

impl Couplings {
    /// The couplings of a model file in the JSON form of format version 2
    /// (`couplings`: a list of `{name, expression}`); the symbols live in
    /// `namespace` (GammaLoop reads its models into the namespace `UFO`).
    /// The imaginary unit written `1𝑖` is read as `𝑖`.
    ///
    /// # Errors
    ///
    /// A text that is not JSON, a coupling without a name or an expression,
    /// or an expression Symbolica cannot parse.
    ///
    /// See [`Couplings`] for an example.
    pub fn from_model_json(text: &str, namespace: &'static str) -> Result<Self> {
        let data: serde_json::Value = serde_json::from_str(text)?;
        let list = data["couplings"]
            .as_array()
            .ok_or_else(|| eyre!("the model has no list of couplings"))?;
        let mut pairs = Vec::with_capacity(list.len());
        for coupling in list {
            let name = coupling["name"]
                .as_str()
                .ok_or_else(|| eyre!("a coupling without a name: {coupling}"))?;
            let expression = coupling["expression"]
                .as_str()
                .ok_or_else(|| eyre!("the coupling {name} has no expression"))?
                .replace("1𝑖", "𝑖");
            let value = Atom::parse(&expression, namespace, Default::default())
                .map_err(|error| eyre!("coupling {name}: {error}"))?;
            pairs.push((symbol!(format!("{namespace}::{name}")), value));
        }
        Ok(Self { pairs })
    }

    /// `value` with every coupling symbol replaced by its expression, expanded.
    ///
    /// See [`Couplings`] for an example.
    pub fn values(&self, value: &Atom) -> Atom {
        let mut value = value.clone();
        for (symbol, expression) in &self.pairs {
            if value.contains_symbol(*symbol) {
                value = value.replace(Atom::var(*symbol)).with(expression.clone());
            }
        }
        value.expand()
    }

    /// The number of couplings.
    ///
    /// ```
    /// assert_eq!(gammaloop_renorm::classsum::Couplings::default().len(), 0);
    /// ```
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Whether there is no coupling.
    ///
    /// ```
    /// assert!(gammaloop_renorm::classsum::Couplings::default().is_empty());
    /// ```
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}

/// The Lorentz spaces of the BMHV scheme as they appear in a key: the head of
/// a Minkowski slot (`mink(dimension, index)` or `mink(dimension)` inside a
/// vector of a scalar product), the hatted dimension and the full ones.
///
/// ```
/// use gammaloop_renorm::classsum::Spaces;
/// use symbolica::{atom::{Atom, AtomCore}, function, symbol};
///
/// let mink = symbol!("doc_spaces::mink");
/// let spaces = Spaces {
///     minkowski: mink,
///     hat: Atom::var(symbol!("doc_spaces::dh")),
///     full: vec![Atom::var(symbol!("doc_spaces::d"))],
/// };
/// let p = |dim: Atom| function!(symbol!("doc_spaces::p"), function!(mink, dim));
/// // P(p_d + p_dh) = p_4
/// let value = p(Atom::var(symbol!("doc_spaces::d"))) + p(Atom::var(symbol!("doc_spaces::dh")));
/// assert_eq!(spaces.physical(&value), p(Atom::num(4)));
/// ```
#[derive(Debug, Clone)]
pub struct Spaces {
    /// The head of a Minkowski slot; its first argument is the dimension.
    pub minkowski: Symbol,
    /// The dimension of the hatted subspace `V_h`.
    pub hat: Atom,
    /// The dimensions of the full space `V` (every symbol a key may use for it).
    pub full: Vec<Atom>,
}

impl Spaces {
    /// Whether `value` holds a Minkowski slot of the hatted dimension.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::Spaces;
    /// use symbolica::{atom::Atom, function, symbol};
    ///
    /// let mink = symbol!("doc_hatted::mink");
    /// let hat = Atom::var(symbol!("doc_hatted::dh"));
    /// let spaces = Spaces { minkowski: mink, hat: hat.clone(), full: vec![] };
    /// assert!(spaces.has_hatted_slot(&function!(symbol!("doc_hatted::p"), function!(mink, hat))));
    /// assert!(!spaces.has_hatted_slot(&function!(symbol!("doc_hatted::p"), function!(mink, 4))));
    /// ```
    pub fn has_hatted_slot(&self, value: &Atom) -> bool {
        let mut found = false;
        value.as_view().visitor(&mut |part| {
            if found {
                return false;
            }
            if let AtomView::Fun(f) = part
                && f.get_symbol() == self.minkowski
            {
                if f.iter().next() == Some(self.hat.as_view()) {
                    found = true;
                }
                return false;
            }
            true
        });
        found
    }

    /// The physical projection `P`: every term with a hatted slot is dropped
    /// (`P` sets hatted objects to zero) and every full slot is read in four
    /// dimensions (an external object lives in `V_4 + V_h`, so its full
    /// components are its barred and hatted ones).
    ///
    /// See [`Spaces`] for an example.
    pub fn physical(&self, value: &Atom) -> Atom {
        let expanded = value.expand();
        let terms: Vec<Atom> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
            _ => vec![expanded.clone()],
        };
        let mut kept = Atom::Zero;
        for term in terms {
            if !self.has_hatted_slot(&term) {
                kept += term;
            }
        }
        let rest = Atom::var(symbol!("gammaloop_renorm::rest___"));
        for full in &self.full {
            kept = kept
                .replace(function!(self.minkowski, full.clone(), rest.clone()))
                .with(function!(self.minkowski, 4, rest.clone()));
        }
        kept.expand()
    }
}

/// The heads a child's pole value uses besides Minkowski slots: the scalar
/// product of two index-free vectors and the two embeddings of the BMHV
/// subspaces into the full space (`PiBar(mink(d, a), mink(4, b))`,
/// `PiHat(mink(d, a), mink(dh, b))`, also with a vector in the second slot).
///
/// ```
/// use gammaloop_renorm::classsum::ChildHeads;
///
/// assert_eq!(ChildHeads::spenso().dot.get_name(), "spenso::dot");
/// ```
#[derive(Debug, Clone)]
pub struct ChildHeads {
    /// The scalar product of two index-free vectors.
    pub dot: Symbol,
    /// The embedding of the barred subspace.
    pub bar_embedding: Symbol,
    /// The embedding of the hatted subspace.
    pub hat_embedding: Symbol,
}

impl ChildHeads {
    /// The heads of spenso and Idenso (`spenso::dot`, `spenso::PiBar`,
    /// `spenso::PiHat`), as GammaLoop's forest writes them.
    ///
    /// See [`ChildHeads`] for an example.
    pub fn spenso() -> Self {
        Self {
            dot: symbol!("spenso::dot"),
            bar_embedding: symbol!("spenso::PiBar"),
            hat_embedding: symbol!("spenso::PiHat"),
        }
    }
}

impl Spaces {
    /// The hatted part of a child's pole value (the witness of 2.10): zero if and only if the value is built from
    /// full and barred objects alone, as an in-place child in `V` is.
    ///
    /// The value is projected onto the three subspaces of the BMHV scheme:
    /// every full slot `mink(d, i)` becomes `mink(4, i) + mink(h, i) +
    /// mink(r, i)` with one choice per index (an index that also sits in a
    /// barred or hatted slot of the same term takes that subspace only, the
    /// subspaces being orthogonal), every index-free scalar product of full
    /// vectors the sum of the three, every explicit hatted slot and the
    /// hatted dimension `h`, every full dimension `4 + h + r`; an embedding
    /// of the barred (hatted) subspace vanishes on the two other ones. A
    /// value of full and barred objects depends on `h` and `r` only through
    /// `h + r` (the complement of `V_4` in `V`, trace `-2 eps`), so it is
    /// symmetric under `h <-> r`; a hatted object (`phat`, `ghat`,
    /// `gammahat`, the hatted trace that gives the tag) is not. The result
    /// is the value minus its image under `h <-> r`.
    ///
    /// A child re-written on `W` (`k^2 -> kbar^2 + khat^2`) has `khat^2`
    /// without its rest part and is caught. The same re-writing spelled
    /// `kbar^2 + (k^2 - kbar^2)` is the in-place child itself, `k^2`: it has
    /// no hatted part and inserts no tag.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ChildHeads, Spaces};
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let parse = |text: &str| Atom::parse(text, "doc_hatted_part", Default::default()).unwrap();
    /// let spaces = Spaces {
    ///     minkowski: symbolica::symbol!("spenso::mink"),
    ///     hat: parse("UFO::dh"),
    ///     full: vec![parse("gammalooprs::dim")],
    /// };
    /// let heads = ChildHeads::spenso();
    /// let k2 = |space: &str| parse(&format!("spenso::dot(q(1,spenso::mink({space})),q(1,spenso::mink({space})))"));
    /// let gbar = parse("spenso::g(spenso::mink(4,a),spenso::mink(4,b))");
    /// // the in-place child (k^2 - kbar^2) gbar: no hatted part
    /// let v_form = (k2("gammalooprs::dim") - k2("4")) * &gbar;
    /// assert!(spaces.hatted_part(&v_form, &heads).is_zero());
    /// // re-written on W: khat^2 gbar
    /// let w_form = k2("UFO::dh") * &gbar;
    /// assert!(!spaces.hatted_part(&w_form, &heads).is_zero());
    /// ```
    pub fn hatted_part(&self, value: &Atom, heads: &ChildHeads) -> Atom {
        let h = Atom::var(symbol!("gammaloop_renorm::subspace_hat"));
        let r = Atom::var(symbol!("gammaloop_renorm::subspace_rest"));
        let swap = Atom::var(symbol!("gammaloop_renorm::subspace_swap"));
        let args = Atom::var(symbol!("gammaloop_renorm::args___"));
        let index = Atom::var(symbol!("gammaloop_renorm::index_"));
        let head_a = symbol!("gammaloop_renorm::fa_");
        let head_b = symbol!("gammaloop_renorm::fb_");
        let args_b = Atom::var(symbol!("gammaloop_renorm::argsb___"));
        let other = Atom::var(symbol!("gammaloop_renorm::other_"));
        let mink = |dimension: &Atom, rest: &[&Atom]| {
            let mut f = FunctionBuilder::new(self.minkowski).add_arg(dimension);
            for arg in rest {
                f = f.add_arg(*arg);
            }
            f.finish()
        };
        let subspaces = [Atom::num(4), h.clone(), r.clone()];

        // explicit hatted slots: the subspace h
        let mut x = value
            .expand()
            .replace(mink(&self.hat, &[&args]))
            .with(mink(&h, &[&args]))
            .replace(self.hat.clone())
            .with(h.clone());
        // index-free scalar products of full vectors: the sum of the three
        for full in &self.full {
            let pattern = function!(
                heads.dot,
                function!(head_a, &args, mink(full, &[])),
                function!(head_b, &args_b, mink(full, &[]))
            );
            let mut split = Atom::Zero;
            for s in &subspaces {
                split += function!(
                    heads.dot,
                    function!(head_a, &args, mink(s, &[])),
                    function!(head_b, &args_b, mink(s, &[]))
                );
            }
            x = x.replace(pattern).with(split);
        }
        x = x.expand();

        let mut out = Atom::Zero;
        for term in terms_of(&x) {
            // the indices of the term by the subspace of their slots
            let mut full_indices: Vec<Atom> = Vec::new();
            let mut fixed: Vec<(Atom, Atom)> = Vec::new();
            term.as_view().visitor(&mut |part| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == self.minkowski
                {
                    let slot: Vec<AtomView> = f.iter().collect();
                    if slot.len() == 2 {
                        let dimension = slot[0].to_owned();
                        let label = slot[1].to_owned();
                        if self.full.contains(&dimension) {
                            if !full_indices.contains(&label) {
                                full_indices.push(label);
                            }
                        } else {
                            fixed.push((label, dimension));
                        }
                    }
                    return false;
                }
                true
            });
            let mut split = term.clone();
            for label in &full_indices {
                let allowed: Vec<Atom> = match fixed.iter().find(|(l, _)| l == label) {
                    Some((_, dimension)) => vec![dimension.clone()],
                    None => subspaces.to_vec(),
                };
                let mut sum = Atom::Zero;
                for s in &allowed {
                    let mut image = split.clone();
                    for full in &self.full {
                        image = image.replace(mink(full, &[label])).with(mink(s, &[label]));
                    }
                    sum += image;
                }
                split = sum.expand();
            }
            out += split;
        }
        // embeddings vanish off their subspace
        for (head, keep) in [
            (heads.bar_embedding, Atom::num(4)),
            (heads.hat_embedding, h.clone()),
        ] {
            for s in &subspaces {
                if *s != keep {
                    out = out
                        .replace(function!(head, mink(s, &[&index]), &other))
                        .with(Atom::Zero);
                }
            }
        }
        // full dimensions as scalars
        for full in &self.full {
            out = out.replace(full.clone()).with(Atom::num(4) + &h + &r);
        }
        let out = out.expand();
        let swapped = out
            .replace(h.clone())
            .with(swap.clone())
            .replace(r.clone())
            .with(h.clone())
            .replace(swap)
            .with(r.clone());
        (out - swapped).expand()
    }
}

/// The terms of an expanded value.
fn terms_of(value: &Atom) -> Vec<Atom> {
    match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ if value.is_zero() => vec![],
        _ => vec![value.clone()],
    }
}

/// Whether two values are equal: their difference expands to zero.
///
/// ```
/// use gammaloop_renorm::classsum::equal;
/// use symbolica::{atom::Atom, symbol};
///
/// let x = Atom::var(symbol!("doc_equal::x"));
/// assert!(equal(&((&x + 1) * (&x - 1)), &(&x * &x - 1)));
/// ```
pub fn equal(a: &Atom, b: &Atom) -> bool {
    (a - b).expand().is_zero()
}

/// The diagonal readout `pole(j) = sum_{k - r = j} c[r, k]` for every `j`
/// that occurs (`j <= 0` holds the finite and the `eps^n` parts of the
/// diagonal).
///
/// ```
/// use gammaloop_renorm::classsum::{Keys, diagonal};
/// use symbolica::atom::Atom;
///
/// // eta/eps^2 + 2/eps: on the diagonal 1/eps + 2/eps.
/// let keys = Keys::from([((1, 2), Atom::num(1)), ((0, 1), Atom::num(2))]);
/// assert_eq!(diagonal(&keys)[&1], Atom::num(3));
/// ```
pub fn diagonal(keys: &Keys) -> BTreeMap<i64, Atom> {
    let mut out: BTreeMap<i64, Atom> = BTreeMap::new();
    for ((r, k), value) in keys {
        let j = i64::from(*k) - i64::from(*r);
        let entry = out.entry(j).or_insert(Atom::Zero);
        *entry = (&*entry + value).expand();
    }
    out.retain(|_, value| !value.is_zero());
    out
}

/// The finite readout `finite() = sum_{r = k >= 1} c[r, k]`.
///
/// ```
/// use gammaloop_renorm::classsum::{Keys, finite};
/// use symbolica::atom::Atom;
///
/// // 2 eta/eps + 5 eta^2/eps^2 + 7/eps: the finite part on the diagonal is 2 + 5.
/// let keys = Keys::from([((1, 1), Atom::num(2)), ((2, 2), Atom::num(5)), ((0, 1), Atom::num(7))]);
/// assert_eq!(finite(&keys), Atom::num(7));
/// ```
pub fn finite(keys: &Keys) -> Atom {
    let mut out = Atom::Zero;
    for ((r, k), value) in keys {
        if r == k && *k >= 1 {
            out += value;
        }
    }
    out.expand()
}

/// The keys with `r >= 1` (a tag): on an ordinary (ghost-number-0) graph or
/// class of a model admitted as non-vector-like there is none (check C12 (i)).
///
/// ```
/// use gammaloop_renorm::classsum::{Keys, tagged_keys};
/// use symbolica::atom::Atom;
///
/// let keys = Keys::from([((0, 1), Atom::num(1)), ((1, 2), Atom::num(1))]);
/// assert_eq!(tagged_keys(&keys), vec![(1, 2)]);
/// ```
pub fn tagged_keys(keys: &Keys) -> Vec<Key> {
    keys.iter()
        .filter(|((r, _), value)| *r >= 1 && !value.is_zero())
        .map(|(key, _)| *key)
        .collect()
}

/// Whether `value` holds a function with one of the `heads` (for example the
/// Dirac matrices `gamma`, `gamma5`, `projm`, `projp`: no Dirac word may be
/// left in a key of a class without external fermions).
///
/// ```
/// use gammaloop_renorm::classsum::has_head;
/// use symbolica::{atom::Atom, function, symbol};
///
/// let gamma = symbol!("doc_head::gamma");
/// assert!(has_head(&(function!(gamma, 1) * 2), &[gamma]));
/// assert!(!has_head(&Atom::num(2), &[gamma]));
/// ```
pub fn has_head(value: &Atom, heads: &[Symbol]) -> bool {
    let mut found = false;
    value.as_view().visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(f) = part
            && heads.contains(&f.get_symbol())
        {
            found = true;
            return false;
        }
        true
    });
    found
}

/// The text form of a key in the files: `"r,k"`.
///
/// ```
/// use gammaloop_renorm::classsum::{key_text, parse_key};
///
/// assert_eq!(key_text((1, 2)), "1,2");
/// assert_eq!(parse_key("1,2").unwrap(), (1, 2));
/// ```
pub fn key_text((r, k): Key) -> String {
    format!("{r},{k}")
}

/// Parse a key written by [`key_text`].
///
/// # Errors
///
/// A text that is not two non-negative integers separated by a comma.
///
/// See [`key_text`] for an example.
pub fn parse_key(text: &str) -> Result<Key> {
    let (r, k) = text
        .split_once(',')
        .ok_or_else(|| eyre!("key {text:?} is not 'r,k'"))?;
    Ok((r.trim().parse()?, k.trim().parse()?))
}

/// Parse a canonical string written by `to_canonical_string` (every symbol
/// carries its namespace).
///
/// # Errors
///
/// A text Symbolica cannot parse.
///
/// ```
/// use gammaloop_renorm::classsum::parse_value;
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
///
/// let x = Atom::var(symbol!("doc_parse::x")) * 3;
/// assert_eq!(parse_value(&x.to_canonical_string()).unwrap(), x);
/// ```
pub fn parse_value(text: &str) -> Result<Atom> {
    Atom::parse(text, "gammaloop_renorm", Default::default())
        .map_err(|error| eyre!("cannot parse {text:?}: {error}"))
}

/// Keys in their text form (key text -> canonical string).
///
/// ```
/// use gammaloop_renorm::classsum::{Keys, keys_from_text, keys_to_text};
/// use symbolica::{atom::Atom, symbol};
///
/// let keys = Keys::from([((1, 2), Atom::var(symbol!("doc_text::x")) / 72)]);
/// assert_eq!(keys_from_text(&keys_to_text(&keys)).unwrap(), keys);
/// ```
pub fn keys_to_text(keys: &Keys) -> BTreeMap<String, String> {
    keys.iter()
        .map(|(key, value)| (key_text(*key), value.to_canonical_string()))
        .collect()
}

/// Keys from their text form ([`keys_to_text`]).
///
/// # Errors
///
/// A key or a value that does not parse.
///
/// See [`keys_to_text`] for an example.
pub fn keys_from_text(text: &BTreeMap<String, String>) -> Result<Keys> {
    text.iter()
        .map(|(key, value)| Ok((parse_key(key)?, parse_value(value)?)))
        .collect()
}

/// One graph of a class as the forest run records it (the file format of the
/// slice's per-graph records; `keys` in text form, [`keys_to_text`]).
///
/// ```
/// use gammaloop_renorm::classsum::GraphRecord;
/// use symbolica::atom::Atom;
///
/// let record: GraphRecord = serde_json::from_str(
///     r#"{"class": "B B", "particles": ["B", "B"], "loops": 2, "order": 2, "index": 0,
///         "name": "D0", "vertex_rules": [], "keys": {"0,1": "3"}, "loop_ratio": "-1"}"#,
/// ).unwrap();
/// assert_eq!(record.keys().unwrap()[&(0, 1)], Atom::num(3));
/// // two loops: K Rbar G = -(-1)^2 x keys
/// assert_eq!(record.krg_keys().unwrap()[&(0, 1)], Atom::num(-3));
/// // a record without its loop ratio is refused
/// assert!(serde_json::from_str::<GraphRecord>(
///     r#"{"class": "B B", "particles": [], "loops": 2, "order": 2, "index": 0,
///         "name": "D0", "vertex_rules": [], "keys": {}}"#,
/// ).is_err());
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GraphRecord {
    /// The leg class, fields separated by spaces (`"B B"`).
    pub class: String,
    /// The component tuple: one written particle per leg, in leg order.
    pub particles: Vec<String>,
    /// The graph's loop count.
    pub loops: usize,
    /// The graph's total loop order (loops plus the orders of its
    /// counterterm vertices).
    pub order: usize,
    /// The index of the graph in the generator's output for its component
    /// tuple, loop count and order.
    pub index: usize,
    /// The generator's name of the graph.
    pub name: String,
    /// The vertex rules of the graph, sorted.
    pub vertex_rules: Vec<String>,
    /// The keys as the forest returns them (`Z(G) = -K_f T Rbar_eta G` with
    /// GammaLoop's per-loop normalisation), in text form.
    pub keys: BTreeMap<String, String>,
    /// The per-loop ratio `m/c` of the run that wrote the keys, in text form:
    /// the Minkowski MS-bar per-loop factor `m` (Vakint's `MSbar`
    /// normalisation over its `FMFTandMATAD` one at one loop and `mu = 1`,
    /// the `eps^0` coefficient) over GammaLoop's per-loop factor `c` (`m`
    /// times the run's `additional_normalization`), computed by the run from
    /// its settings. Required: keys without it cannot be summed with keys of
    /// another loop count ([`krg_factor`]).
    pub loop_ratio: String,
}

impl GraphRecord {
    /// The keys as values.
    ///
    /// # Errors
    ///
    /// A key or a value that does not parse.
    ///
    /// See [`GraphRecord`] for an example.
    pub fn keys(&self) -> Result<Keys> {
        keys_from_text(&self.keys)
    }

    /// The per-loop ratio `m/c` as a value.
    ///
    /// # Errors
    ///
    /// A ratio that does not parse.
    ///
    /// See [`GraphRecord`] for an example.
    pub fn loop_ratio(&self) -> Result<Atom> {
        parse_value(&self.loop_ratio)
    }

    /// The keys of `K_f T Rbar_eta G` of the graph's Minkowski amplitude: the
    /// forest's keys times [`krg_factor`] of the graph's own loop count.
    ///
    /// # Errors
    ///
    /// A key, a value or the ratio that does not parse.
    ///
    /// See [`GraphRecord`] for an example.
    pub fn krg_keys(&self) -> Result<Keys> {
        let factor = krg_factor(self.loops, &self.loop_ratio()?);
        Ok(self
            .keys()?
            .into_iter()
            .map(|(key, value)| (key, (value * &factor).expand()))
            .filter(|(_, value)| !value.is_zero())
            .collect())
    }
}

/// The class sum per component tuple, per loop count and per key:
/// `K_f T Rbar_eta G` of the Minkowski amplitudes summed over the graphs of
/// the class (module documentation, units and sign).
///
/// Every contribution carries the loop count of its graph.
/// [`ClassSum::add_forest_keys`] and [`ClassSum::add_record`] turn the
/// forest's keys of a graph into `K_f T Rbar_eta G` by the factor
/// [`krg_factor`] of that loop count; the part of each loop count stays
/// readable ([`ClassSum::component_by_loops`]) and the total of a component
/// tuple is their sum ([`ClassSum::component`]). The ratio `m/c` of every
/// forest contribution must be one and the same.
///
/// See the crate documentation for an example.
#[derive(Debug, Clone, Default)]
pub struct ClassSum {
    class: String,
    components: BTreeMap<Vec<String>, BTreeMap<usize, Keys>>,
    graphs: BTreeMap<usize, usize>,
    loop_ratio: Option<Atom>,
}

/// The file form of a [`ClassSum`]: one entry per component tuple and loop
/// count.
///
/// ```
/// use gammaloop_renorm::classsum::{ClassSum, ClassSumFile, Keys};
/// use symbolica::atom::Atom;
///
/// let mut sum = ClassSum::new("B B");
/// sum.add_krg(&["B".to_owned(), "B".to_owned()], 2, &Keys::from([((0, 1), Atom::num(2))]));
/// let file: ClassSumFile = sum.to_file();
/// assert_eq!((file.class.as_str(), file.graphs[&2], file.components.len()), ("B B", 1, 1));
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ClassSumFile {
    /// The leg class.
    pub class: String,
    /// The number of graphs summed, per loop count.
    pub graphs: BTreeMap<usize, usize>,
    /// One entry per component tuple and loop count.
    pub components: Vec<ComponentKeys>,
}

/// The `K_f T Rbar_eta G` keys of the graphs of one loop count of one
/// component tuple, in text form.
///
/// ```
/// use gammaloop_renorm::classsum::{ComponentKeys, keys_from_text};
/// use std::collections::BTreeMap;
///
/// let component = ComponentKeys {
///     particles: vec!["B".into(), "B".into()],
///     loops: 2,
///     keys: BTreeMap::from([("0,2".to_owned(), "1/3".to_owned())]),
/// };
/// assert_eq!(keys_from_text(&component.keys).unwrap()[&(0, 2)], symbolica::atom::Atom::num((1, 3)));
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ComponentKeys {
    /// The component tuple.
    pub particles: Vec<String>,
    /// The loop count of the graphs summed here.
    pub loops: usize,
    /// The keys in text form ([`keys_to_text`]).
    pub keys: BTreeMap<String, String>,
}

/// One difference between two class sums ([`ClassSum::differences`]).
pub type Difference = (Vec<String>, usize, Key, Atom);

impl ClassSum {
    /// An empty sum of the class `class`.
    ///
    /// See the crate documentation for an example.
    pub fn new(class: impl Into<String>) -> Self {
        Self {
            class: class.into(),
            ..Self::default()
        }
    }

    /// The leg class.
    ///
    /// ```
    /// assert_eq!(gammaloop_renorm::classsum::ClassSum::new("B B").class(), "B B");
    /// ```
    pub fn class(&self) -> &str {
        &self.class
    }

    /// The number of graphs added (every loop count).
    ///
    /// ```
    /// assert_eq!(gammaloop_renorm::classsum::ClassSum::new("B B").graphs(), 0);
    /// ```
    pub fn graphs(&self) -> usize {
        self.graphs.values().sum()
    }

    /// The number of graphs added per loop count.
    ///
    /// ```
    /// assert!(gammaloop_renorm::classsum::ClassSum::new("B B").graphs_by_loops().is_empty());
    /// ```
    pub fn graphs_by_loops(&self) -> &BTreeMap<usize, usize> {
        &self.graphs
    }

    /// Add the keys of one graph with `loops` loops that are already
    /// `K_f T Rbar_eta G` of its Minkowski amplitude (for example the
    /// entries of a frozen sum). The keys of a forest run are added with
    /// [`ClassSum::add_forest_keys`] or [`ClassSum::add_record`], which apply
    /// the loop factor.
    ///
    /// See the crate documentation for an example.
    pub fn add_krg(&mut self, particles: &[String], loops: usize, keys: &Keys) {
        let sum = self
            .components
            .entry(particles.to_vec())
            .or_default()
            .entry(loops)
            .or_default();
        for (key, value) in keys {
            let entry = sum.entry(*key).or_insert(Atom::Zero);
            *entry = (&*entry + value).expand();
        }
        sum.retain(|_, value| !value.is_zero());
        *self.graphs.entry(loops).or_default() += 1;
    }

    /// Add the forest's keys of one graph with `loops` loops (`Z(G)` with
    /// GammaLoop's per-loop normalisation), turned into `K_f T Rbar_eta G`
    /// by [`krg_factor`]`(loops, loop_ratio)`.
    ///
    /// # Errors
    ///
    /// A ratio that differs from the ratio of the forest keys already added.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ClassSum, Keys};
    /// use symbolica::atom::Atom;
    ///
    /// let bb = ["B".to_owned(), "B".to_owned()];
    /// let mut sum = ClassSum::new("B B");
    /// let ratio = Atom::num(-1);
    /// // forest keys 3 of a one-loop graph (K Rbar G = 3) and of a two-loop graph (K Rbar G = -3)
    /// sum.add_forest_keys(&bb, 1, &Keys::from([((0, 1), Atom::num(3))]), &ratio).unwrap();
    /// sum.add_forest_keys(&bb, 2, &Keys::from([((0, 1), Atom::num(3))]), &ratio).unwrap();
    /// assert!(sum.component(&bb).unwrap().is_empty());
    /// assert_eq!(sum.component_by_loops(&bb).unwrap()[&2][&(0, 1)], Atom::num(-3));
    /// assert!(sum.add_forest_keys(&bb, 2, &Keys::new(), &Atom::num(1)).is_err());
    /// ```
    pub fn add_forest_keys(
        &mut self,
        particles: &[String],
        loops: usize,
        keys: &Keys,
        loop_ratio: &Atom,
    ) -> Result<()> {
        match &self.loop_ratio {
            Some(existing) if !equal(existing, loop_ratio) => {
                return Err(eyre!(
                    "keys with the loop ratio {loop_ratio} added to keys with the loop ratio {existing}"
                ));
            }
            Some(_) => {}
            None => self.loop_ratio = Some(loop_ratio.clone()),
        }
        let factor = krg_factor(loops, loop_ratio);
        let converted: Keys = keys
            .iter()
            .map(|(key, value)| (*key, (value * &factor).expand()))
            .collect();
        self.add_krg(particles, loops, &converted);
        Ok(())
    }

    /// Add one graph record: its keys turned into `K_f T Rbar_eta G` by its
    /// own loop count and its run's ratio ([`ClassSum::add_forest_keys`]).
    ///
    /// # Errors
    ///
    /// A record of another class, a record whose loop ratio differs from that
    /// of the records already added (keys of runs with different per-loop
    /// normalisations), or keys that do not parse.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ClassSum, GraphRecord};
    /// use std::collections::BTreeMap;
    /// use symbolica::atom::Atom;
    ///
    /// let record = |loops: usize, value: &str, ratio: &str| GraphRecord {
    ///     class: "B B".into(), particles: vec!["B".into(), "B".into()], loops, order: 2,
    ///     index: 0, name: "D0".into(), vertex_rules: vec![],
    ///     keys: BTreeMap::from([("0,1".to_owned(), value.to_owned())]),
    ///     loop_ratio: ratio.to_owned(),
    /// };
    /// let mut sum = ClassSum::new("B B");
    /// // a one-loop graph with an order-1 vertex, K Rbar G = 1/2, and a two-loop
    /// // graph, K Rbar G = 1/4, whose forest keys carry the opposite sign
    /// sum.add_record(&record(1, "1/2", "-1")).unwrap();
    /// sum.add_record(&record(2, "-1/4", "-1")).unwrap();
    /// assert_eq!(sum.component(&["B".to_owned(), "B".to_owned()]).unwrap()[&(0, 1)], Atom::num((3, 4)));
    /// assert!(ClassSum::new("B gh_B").add_record(&record(2, "1", "-1")).is_err());
    /// assert!(sum.add_record(&record(2, "1", "1")).is_err());
    /// ```
    pub fn add_record(&mut self, record: &GraphRecord) -> Result<()> {
        if record.class != self.class {
            return Err(eyre!(
                "record {} of class {:?} added to the sum of {:?}",
                record.name,
                record.class,
                self.class
            ));
        }
        let ratio = record.loop_ratio()?;
        self.add_forest_keys(&record.particles, record.loops, &record.keys()?, &ratio)
            .map_err(|error| eyre!("record {}: {error}", record.name))
    }

    /// The total of one component tuple over every loop count (zero keys
    /// dropped).
    ///
    /// See the crate documentation for an example.
    pub fn component(&self, particles: &[String]) -> Option<Keys> {
        self.components.get(particles).map(total)
    }

    /// The parts of one component tuple per loop count.
    ///
    /// See [`ClassSum::add_forest_keys`] for an example.
    pub fn component_by_loops(&self, particles: &[String]) -> Option<&BTreeMap<usize, Keys>> {
        self.components.get(particles)
    }

    /// Every component tuple with its total over the loop counts.
    ///
    /// ```
    /// assert_eq!(gammaloop_renorm::classsum::ClassSum::new("B B").components().count(), 0);
    /// ```
    pub fn components(&self) -> impl Iterator<Item = (&Vec<String>, Keys)> {
        self.components
            .iter()
            .map(|(particles, parts)| (particles, total(parts)))
    }

    /// The file form.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ClassSum, Keys};
    /// use symbolica::atom::Atom;
    ///
    /// let mut sum = ClassSum::new("B B");
    /// sum.add_krg(&["B".to_owned(), "B".to_owned()], 2, &Keys::from([((0, 2), Atom::num((1, 3)))]));
    /// let back = ClassSum::from_file(&sum.to_file()).unwrap();
    /// assert!(back.differences(&sum).is_empty());
    /// ```
    pub fn to_file(&self) -> ClassSumFile {
        ClassSumFile {
            class: self.class.clone(),
            graphs: self.graphs.clone(),
            components: self
                .components
                .iter()
                .flat_map(|(particles, parts)| {
                    parts.iter().map(|(loops, keys)| ComponentKeys {
                        particles: particles.clone(),
                        loops: *loops,
                        keys: keys_to_text(keys),
                    })
                })
                .collect(),
        }
    }

    /// A sum from its file form.
    ///
    /// # Errors
    ///
    /// A key or value that does not parse, or a component tuple and loop
    /// count that occur twice.
    ///
    /// See [`ClassSum::to_file`] for an example.
    pub fn from_file(file: &ClassSumFile) -> Result<Self> {
        let mut components: BTreeMap<Vec<String>, BTreeMap<usize, Keys>> = BTreeMap::new();
        for component in &file.components {
            let parts = components.entry(component.particles.clone()).or_default();
            if parts
                .insert(component.loops, keys_from_text(&component.keys)?)
                .is_some()
            {
                return Err(eyre!(
                    "the component {:?} with {} loops occurs twice",
                    component.particles,
                    component.loops
                ));
            }
        }
        Ok(Self {
            class: file.class.clone(),
            components,
            graphs: file.graphs.clone(),
            loop_ratio: None,
        })
    }

    /// The `(component tuple, loop count, key, self - other)` where the two
    /// sums differ as values (a key absent on one side counts as zero). The
    /// atoms are compared as they are: equal values written with different
    /// dummy labels differ here ([`ClassSum::differences_with`]).
    ///
    /// See [`ClassSum::to_file`] for an example.
    pub fn differences(&self, other: &ClassSum) -> Vec<Difference> {
        self.differences_with(other, |value| value.clone())
    }

    /// [`ClassSum::differences`] after `form` is applied to both sides, for
    /// example a form free of dummy labels
    /// ([`crate::twopoint::TwoPoint::on_w`]), or the couplings by their
    /// values.
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ClassSum, Keys};
    /// use symbolica::{atom::{Atom, AtomCore}, symbol};
    ///
    /// let (x, y) = (Atom::var(symbol!("doc_with::x")), Atom::var(symbol!("doc_with::y")));
    /// let t = vec!["B".to_owned()];
    /// let mut a = ClassSum::new("B");
    /// a.add_krg(&t, 1, &Keys::from([((0, 1), x.clone())]));
    /// let mut b = ClassSum::new("B");
    /// b.add_krg(&t, 1, &Keys::from([((0, 1), y.clone())]));
    /// assert_eq!(a.differences(&b).len(), 1);
    /// // in a form where y is written x they are equal
    /// assert!(a.differences_with(&b, |v| v.replace(y.clone()).with(x.clone())).is_empty());
    /// ```
    pub fn differences_with(
        &self,
        other: &ClassSum,
        form: impl Fn(&Atom) -> Atom,
    ) -> Vec<Difference> {
        let empty = BTreeMap::new();
        let empty_keys = Keys::new();
        let mut tuples: Vec<&Vec<String>> = self.components.keys().collect();
        for tuple in other.components.keys() {
            if !tuples.contains(&tuple) {
                tuples.push(tuple);
            }
        }
        let mut out = Vec::new();
        for tuple in tuples {
            let mine = self.components.get(tuple).unwrap_or(&empty);
            let theirs = other.components.get(tuple).unwrap_or(&empty);
            let mut loop_counts: Vec<usize> = mine.keys().copied().collect();
            loop_counts.extend(theirs.keys().copied().filter(|l| !mine.contains_key(l)));
            for loops in loop_counts {
                let mine = mine.get(&loops).unwrap_or(&empty_keys);
                let theirs = theirs.get(&loops).unwrap_or(&empty_keys);
                let mut keys: Vec<Key> = mine.keys().copied().collect();
                keys.extend(theirs.keys().copied().filter(|key| !mine.contains_key(key)));
                for key in keys {
                    let zero = Atom::Zero;
                    let difference = (form(mine.get(&key).unwrap_or(&zero))
                        - form(theirs.get(&key).unwrap_or(&zero)))
                    .expand();
                    if !difference.is_zero() {
                        out.push((tuple.clone(), loops, key, difference));
                    }
                }
            }
        }
        out
    }

    /// The second step of the breaking on a ghost-number-1 class: the keys `(0, k)` of a
    /// component's total whose physical projection is not zero (`P c1[0, k] = 0` must hold for
    /// every `k`), with the couplings by their values (the projection of a sum whose couplings
    /// cancel at their values, such as `GC_63 = -GC_62`, is zero only then).
    ///
    /// ```
    /// use gammaloop_renorm::classsum::{ClassSum, Couplings, Keys, Spaces};
    /// use symbolica::{atom::Atom, function, symbol};
    ///
    /// let mink = symbol!("doc_step2::mink");
    /// let hat = Atom::var(symbol!("doc_step2::dh"));
    /// let spaces = Spaces { minkowski: mink, hat: hat.clone(), full: vec![] };
    /// let none = Couplings::default();
    /// let hatted = function!(symbol!("doc_step2::p"), function!(mink, hat));
    /// let mut sum = ClassSum::new("gh_B Q Qbar");
    /// sum.add_krg(&["gh_B".to_owned()], 2, &Keys::from([((0, 1), hatted)]));
    /// assert!(sum.step_two_violations(&spaces, &none).is_empty());
    /// sum.add_krg(&["gh_B".to_owned()], 1, &Keys::from([((0, 1), Atom::num(1))]));
    /// assert_eq!(sum.step_two_violations(&spaces, &none).len(), 1);
    /// ```
    pub fn step_two_violations(
        &self,
        spaces: &Spaces,
        couplings: &Couplings,
    ) -> Vec<(Vec<String>, Key, Atom)> {
        let mut out = Vec::new();
        for (tuple, keys) in self.components() {
            for (key, value) in keys {
                if key.0 != 0 {
                    continue;
                }
                let projected = spaces.physical(&couplings.values(&value));
                if !projected.is_zero() {
                    out.push((tuple.clone(), key, projected));
                }
            }
        }
        out
    }
}

/// The sum of the parts of every loop count, zero keys dropped.
fn total(parts: &BTreeMap<usize, Keys>) -> Keys {
    let mut out = Keys::new();
    for keys in parts.values() {
        for (key, value) in keys {
            let entry = out.entry(*key).or_insert(Atom::Zero);
            *entry = (&*entry + value).expand();
        }
    }
    out.retain(|_, value| !value.is_zero());
    out
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    use super::{
        ChildHeads, ClassSum, Couplings, GraphRecord, Keys, Spaces, diagonal, finite, krg_factor,
        tagged_keys,
    };

    fn spaces() -> Spaces {
        Spaces {
            minkowski: symbol!("classsum_test::mink"),
            hat: Atom::var(symbol!("classsum_test::dh")),
            full: vec![Atom::var(symbol!("classsum_test::d"))],
        }
    }

    fn dot(dimension: Atom) -> Atom {
        let p = function!(
            symbol!("classsum_test::p"),
            function!(symbol!("classsum_test::mink"), dimension)
        );
        function!(symbol!("classsum_test::dot"), &p, &p)
    }

    /// The projection drops hatted squares and reads full squares as barred.
    #[test]
    fn physical_projection_of_squares() {
        let s = spaces();
        let value = dot(Atom::var(symbol!("classsum_test::d"))) * 3
            + dot(Atom::var(symbol!("classsum_test::dh"))) * 5
            - dot(Atom::num(4));
        assert_eq!(s.physical(&value), dot(Atom::num(4)) * 2);
    }

    /// Sums are per component tuple and cancel exactly.
    #[test]
    fn sums_cancel_and_compare_as_values() {
        let x = Atom::var(symbol!("classsum_test::x"));
        let mut a = ClassSum::new("c");
        let t = vec!["a".to_owned()];
        a.add_krg(
            &t,
            2,
            &Keys::from([((1, 2), x.clone()), ((0, 1), Atom::num(1))]),
        );
        a.add_krg(&t, 2, &Keys::from([((1, 2), -&x)]));
        assert_eq!(a.component(&t).unwrap().len(), 1);
        let mut b = ClassSum::new("c");
        b.add_krg(&t, 2, &Keys::from([((0, 1), Atom::num(2))]));
        let differences = a.differences(&b);
        assert_eq!(differences.len(), 1);
        assert_eq!(differences[0].3, Atom::num(-1));
        // the same total from another loop count is a difference per loop count
        let mut c = ClassSum::new("c");
        c.add_krg(&t, 1, &Keys::from([((0, 1), Atom::num(1))]));
        assert_eq!(a.component(&t), c.component(&t));
        assert_eq!(a.differences(&c).len(), 2);
    }

    fn record(loops: usize, value: &Atom) -> GraphRecord {
        GraphRecord {
            class: "B B".into(),
            particles: vec!["B".into(), "B".into()],
            loops,
            order: 2,
            index: 0,
            name: format!("L{loops}"),
            vertex_rules: vec![],
            keys: BTreeMap::from([("0,1".to_owned(), value.to_canonical_string())]),
            loop_ratio: "-1".into(),
        }
    }

    /// A one-loop graph (an order-1 vertex inserted) and a two-loop graph of
    /// known `K Rbar G` sum to the sum of their values: the forest's two-loop
    /// keys carry the opposite sign, the one-loop keys do not. Summing the
    /// forest keys as they are gives the difference instead.
    #[test]
    fn one_and_two_loop_records_sum_by_their_own_loop_counts() {
        let x = Atom::var(symbol!("classsum_test::x"));
        let y = Atom::var(symbol!("classsum_test::y"));
        let ratio = Atom::num(-1);
        // forest keys = K Rbar G / krg_factor(L)
        let one = record(1, &(&x / krg_factor(1, &ratio)));
        let two = record(2, &(&y / krg_factor(2, &ratio)));
        let mut sum = ClassSum::new("B B");
        sum.add_record(&one).unwrap();
        sum.add_record(&two).unwrap();
        let t = vec!["B".to_owned(), "B".to_owned()];
        assert_eq!(sum.component(&t).unwrap()[&(0, 1)], (&x + &y).expand());
        assert_eq!(sum.component_by_loops(&t).unwrap()[&1][&(0, 1)], x);
        assert_eq!(sum.component_by_loops(&t).unwrap()[&2][&(0, 1)], y);
        assert_eq!(sum.graphs_by_loops(), &BTreeMap::from([(1, 1), (2, 1)]));
        // the error of the first slice: the forest keys summed as they are
        let mut raw = ClassSum::new("B B");
        raw.add_krg(&t, 1, &one.keys().unwrap());
        raw.add_krg(&t, 2, &two.keys().unwrap());
        assert_eq!(raw.component(&t).unwrap()[&(0, 1)], (&x - &y).expand());
    }

    /// Records of runs with different per-loop ratios are not summed.
    #[test]
    fn mixed_loop_ratios_are_refused() {
        let mut sum = ClassSum::new("B B");
        sum.add_record(&record(1, &Atom::num(1))).unwrap();
        let mut other = record(2, &Atom::num(1));
        other.loop_ratio = "1".into();
        assert!(sum.add_record(&other).is_err());
    }

    /// Step (2) on a sum whose physical terms cancel only at the coupling
    /// values (`GC_B = -GC_A`): a violation with the couplings as symbols,
    /// none with their values.
    #[test]
    fn step_two_sees_the_couplings_by_their_values() {
        let model = r#"{"couplings": [{"name": "GC_A", "expression": "gq"},
                                       {"name": "GC_B", "expression": "(-1)*gq"}]}"#;
        let couplings = Couplings::from_model_json(model, "classsum_test").unwrap();
        let s = spaces();
        let a = Atom::var(symbol!("classsum_test::GC_A"));
        let b = Atom::var(symbol!("classsum_test::GC_B"));
        let mut sum = ClassSum::new("B gh_B");
        let t = vec!["B".to_owned(), "gh_B".to_owned()];
        sum.add_krg(
            &t,
            2,
            &Keys::from([((0, 1), dot(Atom::num(4)) * (&a + &b))]),
        );
        assert_eq!(sum.step_two_violations(&s, &Couplings::default()).len(), 1);
        assert!(sum.step_two_violations(&s, &couplings).is_empty());
    }

    /// The engine's record contract: the forest returns `-(c/m)^L` times
    /// `K Rbar G` of the Minkowski amplitude (`c` GammaLoop's per-loop factor,
    /// `m` the Minkowski MS-bar one); `krg_factor(L, m/c)` undoes it at every
    /// loop count, for any `m` and `c`. With Vakint's values (`m = i/(16
    /// pi^2)`, GammaLoop's `c = -m`) this is the statement asserted by the
    /// chiral-QED fixtures of the engine, `keys = -i^(1-L) c^L x reference`
    /// with the reference in units `i/(16 pi^2)^L`; and a factor fitted at
    /// one loop (`-(m/c)`) is wrong at every even `L`.
    #[test]
    fn krg_factor_is_the_sign_per_loop() {
        let m = Atom::var(symbol!("classsum_test::m"));
        let c = Atom::var(symbol!("classsum_test::c"));
        let x = Atom::var(symbol!("classsum_test::x"));
        for loops in 1..=4_i64 {
            let keys = -(&c / &m).pow(Atom::num(loops)) * &x;
            let krg = (krg_factor(loops as usize, &(&m / &c)) * keys).expand();
            assert_eq!(krg, x, "L = {loops}");
        }
        let pi = Atom::var(symbol!("classsum_test::pi"));
        let i = Atom::i();
        let sixteen_pi2 = Atom::num(16) * pi.pow(Atom::num(2));
        let m = (&i / &sixteen_pi2).expand();
        let c = (-&m).expand();
        let reference = Atom::var(symbol!("classsum_test::reference"));
        for loops in 1..=4_i64 {
            let keys = -(i.pow(Atom::num(1 - loops))) * c.pow(Atom::num(loops)) * &reference;
            let krg = (krg_factor(loops as usize, &(&m / &c)) * keys).expand();
            let expected = (&i * sixteen_pi2.pow(Atom::num(-loops)) * &reference).expand();
            assert_eq!((krg - expected).expand(), Atom::Zero, "L = {loops}");
            let fitted = (-(&m / &c) * (-(i.pow(Atom::num(1 - loops))) * c.pow(Atom::num(loops))))
                .expand()
                * &reference;
            let fitted_is_right =
                ((fitted - (&i * sixteen_pi2.pow(Atom::num(-loops)) * &reference)).expand())
                    .is_zero();
            assert_eq!(
                fitted_is_right,
                loops % 2 == 1,
                "a factor fitted at one loop, L = {loops}"
            );
        }
    }

    fn child_spaces() -> (Spaces, ChildHeads) {
        (
            Spaces {
                minkowski: symbol!("spenso::mink"),
                hat: Atom::var(symbol!("UFO::dh")),
                full: vec![Atom::var(symbol!("gammalooprs::dim"))],
            },
            ChildHeads::spenso(),
        )
    }

    fn parse(text: &str) -> Atom {
        Atom::parse(text, "classsum_test", Default::default()).unwrap()
    }

    /// C12 (ii): values of full and barred objects have no hatted part, in
    /// every form the forest writes (indexed slots, scalar products, the
    /// barred embedding, a contraction of a full with a barred slot); a
    /// hatted slot, the hatted embedding or a child re-written on `W` has.
    #[test]
    fn hatted_part_projects() {
        let (spaces, heads) = child_spaces();
        let clean = [
            // (k^2 - kbar^2) gbar with an indexed square
            "(q(1,spenso::mink(gammalooprs::dim,x))^2-q(1,spenso::mink(4,x))^2)*spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
            // k^a k^b - kbar^a kbar^b, open full slots
            "q(1,spenso::mink(gammalooprs::dim,a))*q(1,spenso::mink(gammalooprs::dim,b))-q(1,spenso::mink(4,a))*q(1,spenso::mink(4,b))",
            // a barred embedding of a full momentum
            "spenso::PiBar(spenso::mink(gammalooprs::dim,y),spenso::mink(4,a))*q(1,spenso::mink(gammalooprs::dim,y))",
            // a full slot contracted with a barred one
            "spenso::g(spenso::mink(gammalooprs::dim,a),spenso::mink(gammalooprs::dim,y))*q(1,spenso::mink(4,y))",
            // a full metric and its trace-free complement
            "spenso::g(spenso::mink(gammalooprs::dim,a),spenso::mink(gammalooprs::dim,b))-spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
        ];
        for text in clean {
            assert!(spaces.hatted_part(&parse(text), &heads).is_zero(), "{text}");
        }
        let hatted = [
            "spenso::dot(q(1,spenso::mink(UFO::dh)),q(1,spenso::mink(UFO::dh)))*spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
            "spenso::g(spenso::mink(UFO::dh,a),spenso::mink(UFO::dh,b))",
            "spenso::PiHat(spenso::mink(gammalooprs::dim,y),spenso::mink(UFO::dh,a))*q(1,spenso::mink(gammalooprs::dim,y))",
            "UFO::dh*spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
        ];
        for text in hatted {
            assert!(
                !spaces.hatted_part(&parse(text), &heads).is_zero(),
                "{text}"
            );
        }
        // the negative control of C12 (ii): an in-place child re-written on W
        // (`k^2 -> kbar^2 + khat^2`, a mutation of the records) is caught,
        // although it has no tag
        let child = parse(
            "spenso::dot(q(1,spenso::mink(gammalooprs::dim)),q(1,spenso::mink(gammalooprs::dim)))*spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
        );
        assert!(spaces.hatted_part(&child, &heads).is_zero());
        let on_w = parse(
            "(spenso::dot(q(1,spenso::mink(4)),q(1,spenso::mink(4)))+spenso::dot(q(1,spenso::mink(UFO::dh)),q(1,spenso::mink(UFO::dh))))*spenso::g(spenso::mink(4,a),spenso::mink(4,b))",
        );
        assert!(!spaces.hatted_part(&on_w, &heads).is_zero());
    }

    /// The readouts of the diagonal and the tagged keys.
    #[test]
    fn readouts() {
        let keys = Keys::from([
            ((0, 2), Atom::num(1)),
            ((1, 2), Atom::num(2)),
            ((1, 1), Atom::num(3)),
            ((2, 1), Atom::num(4)),
        ]);
        let poles = diagonal(&keys);
        assert_eq!(poles[&2], Atom::num(1));
        assert_eq!(poles[&1], Atom::num(2));
        assert_eq!(poles[&0], Atom::num(3));
        assert_eq!(poles[&-1], Atom::num(4));
        assert_eq!(finite(&keys), Atom::num(3));
        assert_eq!(tagged_keys(&keys), vec![(1, 1), (1, 2), (2, 1)]);
    }
}
