//! The keys of the BMHV forest in building blocks (key form `bmhv_blocks/2`).
//!
//! A key `(r, k)` is the coefficient of `eta^r eps^-k` (`eps` the regulator,
//! `d = 4 - 2 eps`; `r` the TOTAL power of the evanescent tag `eta` of the
//! term: `dh = -2 eta` from closed hatted lines and the power of `eta` of any
//! coupling the engine admits, today none; no key value holds `eta`). In this form
//! every full-dimensional external object is written by its barred and
//! hatted parts and never beside them:
//!
//! - a vector with an open index, `v(mink(d, mu))`, as
//!   `PiBar(mink(d, mu), mink(4, x)) v(mink(4, x)) + PiHat(mink(d, mu), mink(dh, y)) v(mink(dh, y))`
//!   (`pbar^mu + phat^mu`);
//! - a full scalar product `dot(v(mink(d)), w(mink(d)))` as
//!   `dot(v(mink(4)), w(mink(4))) + dot(v(mink(dh)), w(mink(dh)))`;
//! - a full metric between two open indices as `PiBar(mu, nu) + PiHat(mu, nu)`;
//! - the Levi-Civita tensor under the head `gammalooprs::levi_civita` with
//!   `levi_civita(0,1,2,3) = +1` (the convention of this package), converted from
//!   Idenso's tensor (normalised `epsilon^{0123} = -i`) in
//!   [`convert_idenso_levi_civita`] only, by THE function of that convention
//!   (`feynkit_model::levi_civita::idenso_factor`).
//!
//! Then the scheme's canonical form again (labels). A full Minkowski slot left
//! outside an embedding (an open fermion line, a gamma matrix with a full
//! index) is not a building block: it stays as the canonical form writes it
//! and is reported by [`uncovered`]. An embedding that stays, with its second
//! slot on such a line, is not reported.

use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::{AbstractIndex, DUMMY_INDEX_TAG},
        representation::{BaseRepName, Minkowski, RepName},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function,
};

use idenso::{dirac::BMHV, epsilon::EPSILON_SYMBOL};

use crate::uv::lorentz::LorentzError;

/// The head of the Levi-Civita tensor in what the engine writes:
/// `levi_civita(0, 1, 2, 3) = +1`. Declared antisymmetric: Symbolica writes
/// its arguments in its canonical order with the sign of the permutation,
/// so equal tensors are equal text and opposite ones cancel.
pub fn levi_civita_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::levi_civita"; Antisymmetric)
}

/// Idenso's Levi-Civita tensor (`epsilon^{0123} = -i`) in the convention
/// `epsilon^{0123} = +1` of this package: `epsilon_idenso = idenso_factor() * levi_civita` with THE
/// function of the convention, `feynkit_model::levi_civita::idenso_factor`
/// (`-i`); the engine's only call of it.
pub fn convert_idenso_levi_civita(value: &Atom) -> Atom {
    let head = levi_civita_symbol();
    value.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == *EPSILON_SYMBOL
        {
            let builder = f
                .iter()
                .fold(FunctionBuilder::new(head), |b, a| b.add_arg(a.to_owned()));
            **out = feynkit_model::levi_civita::idenso_factor() * builder.finish();
        }
    })
}

fn is_dummy(label: AtomView<'_>) -> bool {
    matches!(label, AtomView::Var(v) if v.get_symbol().has_tag(DUMMY_INDEX_TAG))
}

/// The first number of the names given here.
const START: usize = 7_000_000;
static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(START);

/// Colour factors whose open slots carry no invariant of the group, reduced
/// to zero by the colour algebra ([`colour_in_basis`]; process-wide, distinct
/// factors per call; in the trace of the keys).
pub static COLOUR_ZERO_BY_REDUCTION: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

fn fresh() -> Atom {
    Atom::from(AbstractIndex::Dummy(
        NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
    ))
}

/// `value` with every full external object written by its barred and hatted
/// parts (see the module), every copy of a power with its own names; the canonical form is the caller's.
pub(crate) fn split_full(value: &Atom, full: Symbol, hat: Symbol) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let full_atom = Atom::var(full);
    let hat_atom = Atom::var(hat);
    let four = Atom::num(4);
    let is_full_slot = |v: AtomView<'_>| -> Option<Option<Atom>> {
        if let AtomView::Fun(s) = v
            && s.get_symbol() == minkowski
            && s.get(0) == full_atom.as_view()
        {
            return Some(if s.get_nargs() == 2 {
                Some(s.get(1).to_owned())
            } else {
                None
            });
        }
        None
    };
    let split = value.replace_map(|view, _, out| {
        if let AtomView::Pow(power) = view {
            if let Some(copies) = idenso::copies::rewrite_copies(power, &fresh, &mut |base| {
                split_full(&base.to_owned(), full, hat)
            }) {
                **out = copies;
            }
            return;
        }
        let AtomView::Fun(f) = view else {
            return;
        };
        let head = f.get_symbol();
        // a full scalar product of two compact vectors
        if head == SPENSO_TAG.dot && f.get_nargs() == 2 {
            let (a, b) = (f.get(0), f.get(1));
            let compact = |v: AtomView<'_>| -> bool {
                matches!(v, AtomView::Fun(g) if g.get_symbol().has_tag(&SPENSO_TAG.rank1)
                    && g.iter().last().and_then(is_full_slot) == Some(None))
            };
            if compact(a) && compact(b) {
                let with = |v: AtomView<'_>, d: &Atom| -> Atom {
                    v.replace(Minkowski {}.to_symbolic([full_atom.clone()]))
                        .with(Minkowski {}.to_symbolic([d.clone()]))
                };
                **out = function!(SPENSO_TAG.dot, with(a, &four), with(b, &four))
                    + function!(SPENSO_TAG.dot, with(a, &hat_atom), with(b, &hat_atom));
            }
            return;
        }
        // a vector with an open full index
        if head.has_tag(&SPENSO_TAG.rank1)
            && let Some(last) = f.iter().last()
            && let Some(Some(label)) = is_full_slot(last)
            && !is_dummy(label.as_view())
        {
            let mu = function!(minkowski, &full_atom, &label);
            let rebuilt = |slot: Atom| -> Atom {
                let n = f.get_nargs();
                let mut b = FunctionBuilder::new(head);
                for (i, a) in f.iter().enumerate() {
                    b = b.add_arg(if i + 1 == n {
                        slot.clone()
                    } else {
                        a.to_owned()
                    });
                }
                b.finish()
            };
            let (x, y) = (fresh(), fresh());
            **out = function!(BMHV.bar, &mu, function!(minkowski, &four, &x))
                * rebuilt(function!(minkowski, &four, &x))
                + function!(BMHV.hat, &mu, function!(minkowski, &hat_atom, &y))
                    * rebuilt(function!(minkowski, &hat_atom, &y));
            return;
        }
        // a full metric between two open indices
        if head == ETS.metric
            && f.get_nargs() == 2
            && let (Some(Some(a)), Some(Some(b))) = (is_full_slot(f.get(0)), is_full_slot(f.get(1)))
            && !is_dummy(a.as_view())
            && !is_dummy(b.as_view())
        {
            **out =
                function!(BMHV.bar, f.get(0), f.get(1)) + function!(BMHV.hat, f.get(0), f.get(1));
        }
    });
    idenso::index_watch::check("split_full", split.as_view(), &|label| {
        idenso::index_watch::spenso_dummy(label).is_some_and(|n| n >= START)
    });
    split
}

/// The heads of the factors of `value` that hold a full Minkowski slot
/// outside the embeddings `PiBar`/`PiHat` (not a building block).
pub(crate) fn uncovered(value: &Atom, full: Symbol) -> Vec<String> {
    let minkowski = Minkowski::selfless_symbol();
    let full_atom = Atom::var(full);
    let mut out: Vec<String> = Vec::new();
    value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let head = f.get_symbol();
            if head == BMHV.bar || head == BMHV.hat {
                return false;
            }
            if head != minkowski
                && f.iter().any(|a| matches!(a, AtomView::Fun(s) if s.get_symbol() == minkowski && s.get(0) == full_atom.as_view()))
            {
                let name = head.get_stripped_name().to_owned();
                if !out.contains(&name) {
                    out.push(name);
                }
                return false;
            }
        }
        true
    });
    out.sort();
    out
}

/// The keys `(r, k)` of a BMHV forest in the key form `bmhv_blocks/2` (the
/// scheme's canonical form, the building blocks, the Levi-Civita tensor in
/// the convention `epsilon^{0123} = +1`), for a caller outside the forest, e.g. a conversion
/// of older records whose couplings were first written by
/// [`crate::uv::evaluation::couplings_in_parameters`]'s map. `settings` must
/// select the BMHV scheme.
pub fn keys_in_building_blocks(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
    keys: &std::collections::BTreeMap<(u32, u32), Atom>,
) -> eyre::Result<std::collections::BTreeMap<(u32, u32), Atom>> {
    let ctx = crate::uv::lorentz::LorentzCtx::new(settings, model)?;
    if !ctx.is_bmhv() {
        return Err(eyre::eyre!(
            "the building blocks are a form of the BMHV scheme"
        ));
    }
    ctx.canonical_keys(keys)
}

/// Every coupling symbol of `value` replaced by its expression in the
/// model's input parameters (the map the BMHV forest applies to the Feynman
/// rules); couplings that depend on the regulator are left as they are.
pub fn couplings_written_in_parameters(
    model: &crate::model::Model,
    value: &Atom,
) -> eyre::Result<Atom> {
    let mut replacements = Vec::new();
    for coupling in model.couplings() {
        if crate::uv::evaluation::regulated(coupling) {
            continue;
        }
        replacements.push(symbolica::id::Replacement::new(
            Atom::var(symbolica::symbol!(format!("UFO::{}", coupling.name))).to_pattern(),
            model.expand_parameters(&coupling.expression)?.to_pattern(),
        ));
    }
    Ok(value.replace_multiple(&replacements))
}

/// The monomial of the model's input parameters that every term of `values`
/// carries (each parameter to its smallest power over all terms; a mass
/// parameter that only some terms carry is not in it), e.g. `gp^2*y_e^2`.
/// `1` for no value.
///
/// # Errors
///
/// [`feynkit_renorm::exact_int::NOT_EXACT`] (site `uv::blocks::parameter_monomial`) for a power of a model parameter
/// whose exponent is not an integer of 64 bits, or a power sum that overflows (a skipped factor would drop
/// the parameter from the monomial).
pub fn parameter_monomial(
    model: &crate::model::Model,
    values: &[&Atom],
) -> Result<Atom, feynkit_renorm::exact_int::ExactIntError> {
    const SITE: &str = "uv::blocks::parameter_monomial";
    let symbols: Vec<Symbol> = model
        .parameters()
        .iter()
        .map(|parameter| symbolica::symbol!(format!("UFO::{}", parameter.name)))
        .collect();
    let mut least: Option<Vec<i64>> = None;
    for value in values {
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        for term in terms {
            if term.is_zero() {
                continue;
            }
            let mut powers = vec![0i64; symbols.len()];
            let factors: Vec<AtomView<'_>> = match term {
                AtomView::Mul(product) => product.iter().collect(),
                other => vec![other],
            };
            for factor in factors {
                let (base, power) = match factor {
                    AtomView::Pow(p) => {
                        let (b, e) = p.get_base_exp();
                        match e.to_canonical_string().parse::<i64>() {
                            Ok(n) => (b, n),
                            // a power of any other factor is not part of the monomial
                            Err(_) if matches!(b, AtomView::Var(v) if symbols.contains(&v.get_symbol())) =>
                            {
                                return Err(feynkit_renorm::exact_int::ExactIntError::new(
                                    SITE,
                                    "a power of a parameter that is not an integer of 64 bits",
                                    factor,
                                ));
                            }
                            Err(_) => continue,
                        }
                    }
                    other => (other, 1),
                };
                if let AtomView::Var(v) = base
                    && let Some(i) = symbols.iter().position(|s| *s == v.get_symbol())
                {
                    powers[i] = feynkit_renorm::exact_int::add_i64(
                        SITE,
                        "a parameter's power",
                        powers[i],
                        power,
                    )?;
                }
            }
            least = Some(match least {
                None => powers,
                Some(l) => l.iter().zip(&powers).map(|(a, b)| (*a).min(*b)).collect(),
            });
        }
    }
    let mut monomial = Atom::num(1);
    if let Some(least) = least {
        for (symbol, power) in symbols.iter().zip(least) {
            if power != 0 {
                monomial *= Atom::var(*symbol).pow(Atom::num(power));
            }
        }
    }
    Ok(monomial)
}

/// The number of top-level terms of a key's value (its expanded sum).
pub fn term_count(value: &Atom) -> usize {
    match value.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ if value.is_zero() => 0,
        _ => 1,
    }
}

/// The head of the barred part of an external momentum with an open full
/// index: `pbar(i, mink(dim, mu))` = `PiBar(mink(dim, mu), mink(4, x)) P(i, mink(4, x))`.
pub fn pbar_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::pbar")
}
/// The hatted part: `phat(i, mink(dim, mu))` = `PiHat(mink(dim, mu), mink(dh, y)) P(i, mink(dh, y))`.
pub fn phat_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::phat")
}
/// The barred part of an edge momentum with an open full index (in element
/// values: a subgraph's external momenta are edge momenta `Q(e)` of the
/// graph): `qbar(e, mink(dim, mu))` = `PiBar(mink(dim, mu), mink(4, x)) Q(e, mink(4, x))`.
pub fn qbar_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::qbar")
}
/// The hatted part: `qhat(e, mink(dim, mu))` = `PiHat(mink(dim, mu), mink(dh, y)) Q(e, mink(dh, y))`.
pub fn qhat_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::qhat")
}
/// The barred metric between two open full indices:
/// `gbar(mink(dim, mu), mink(dim, nu))` = `PiBar(mu, mink(4, x)) PiBar(nu, mink(4, x))`.
pub fn gbar_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::gbar")
}
/// The hatted metric between two open full indices (`PiHat` pair).
pub fn ghat_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::ghat")
}

/// `value` with the summed labels of every term renumbered `d_0, d_1, ...` in
/// the order of their numbers (the last step of the key writer's labels). The
/// scheme's canonical form numbers a term's summed labels before
/// [`written_blocks`] contracts some of them away (a momentum or an embedding
/// in a Levi-Civita slot, an embedding with a momentum): the gaps it leaves
/// depend on what was contracted, and the canonical form of the written key
/// numbers the remaining labels without them. Closing the gaps, keeping the
/// order, makes the writer a fixed point on what it writes. Summed labels are
/// bound in their term, so the renumbering is per term; a term without a gap is
/// unchanged.
///
/// # Errors
///
/// [`LorentzError::OpenIndexNamedAsSummed`]: a label of this form stands once
/// or three times in a term in the slots of one representation, so it is an
/// open index of the text and not a sum. A new number would make it another
/// index. An index `d_5` of a graph file is another name and stays. Slots `mink(4, d_5)` and `mink(d, d_5)` count together, as do a slot
/// and its dual; one on `mink` and one on `coad` are two open indices.
///
/// ```
/// use gammalooprs::uv::blocks::compact_summed_labels;
/// use spenso::structure::abstract_index::AbstractIndex;
/// use symbolica::{atom::Atom, function, symbol};
///
/// let d = |k: usize| Atom::from(AbstractIndex::Dummy(k));
/// let f = symbol!("compact_doc::f");
/// let gap = function!(f, d(0), d(4)) * function!(f, d(4), d(0));
/// let closed = function!(f, d(0), d(1)) * function!(f, d(1), d(0));
/// assert_eq!(compact_summed_labels(&gap)?, closed);
/// assert_eq!(compact_summed_labels(&closed)?, closed);
/// assert!(compact_summed_labels(&function!(f, d(4))).is_err());
/// # Ok::<(), gammalooprs::uv::lorentz::LorentzError>(())
/// ```
pub fn compact_summed_labels(value: &Atom) -> Result<Atom, LorentzError> {
    let number = |view: AtomView<'_>| -> Option<usize> {
        let AtomView::Var(v) = view else {
            return None;
        };
        if !v.get_symbol().has_tag(DUMMY_INDEX_TAG) {
            return None;
        }
        v.get_symbol()
            .get_stripped_name()
            .strip_prefix("d_")?
            .parse()
            .ok()
    };
    let compact = |term: AtomView<'_>| -> Result<Atom, LorentzError> {
        let times = label_multiplicities(term, None, &number);
        if let Some(((k, _), _)) = times.iter().find(|(_, (_, times))| times % 2 == 1) {
            return Err(LorentzError::OpenIndexNamedAsSummed {
                index: format!("d_{k}"),
                term: term.to_canonical_string().chars().take(400).collect(),
            });
        }
        // a name that is summed in two representations keeps one number for both
        let labels: std::collections::BTreeMap<usize, Atom> = times
            .into_iter()
            .map(|((k, _), (label, _))| (k, label))
            .collect();
        if labels.keys().copied().eq(0..labels.len()) {
            return Ok(term.to_owned());
        }
        let replacements: Vec<symbolica::id::Replacement> = labels
            .values()
            .enumerate()
            .map(|(i, old)| {
                symbolica::id::Replacement::new(
                    old.to_pattern(),
                    Atom::from(AbstractIndex::Dummy(i)).to_pattern(),
                )
            })
            .collect();
        Ok(term.to_owned().replace_multiple(&replacements))
    };
    let expanded = value.expand();
    match expanded.as_view() {
        AtomView::Add(sum) => Ok(Atom::add_many(
            sum.iter().map(compact).collect::<Result<Vec<_>, _>>()?,
        )),
        other => compact(other),
    }
}

/// Every label that `number` knows in `view`, by its number and the head of the
/// representation whose slot holds it, and how often it stands there: a natural
/// power counts its exponent, and a sum counts the largest number of its
/// summands. `head` is the representation around `view`, `None` outside a slot.
fn label_multiplicities(
    view: AtomView<'_>,
    head: Option<Symbol>,
    number: &dyn Fn(AtomView<'_>) -> Option<usize>,
) -> std::collections::BTreeMap<(usize, Option<Symbol>), (Atom, usize)> {
    let mut found = std::collections::BTreeMap::new();
    if let Some(k) = number(view) {
        found.insert((k, head), (view.to_owned(), 1));
        return found;
    }
    let head = match view {
        AtomView::Fun(slot) if slot.get_symbol().has_tag(&SPENSO_TAG.representation) => {
            Some(slot.get_symbol())
        }
        _ => head,
    };
    let power = match view {
        AtomView::Pow(power) => (i64::try_from(power.get_exp()).ok())
            .and_then(|n| usize::try_from(n).ok())
            .unwrap_or(1),
        _ => 1,
    };
    let sum = matches!(view, AtomView::Add(_));
    for child in view.children() {
        for (k, (label, times)) in label_multiplicities(child, head, number) {
            let (_, all) = found.entry(k).or_insert((label, 0));
            *all = if sum {
                times.max(*all)
            } else {
                *all + times * power
            };
        }
    }
    found
}

/// `value` (a key in the scheme's canonical form) with every embedding
/// written as an atom of its own: an embedding `PiBar`/`PiHat` whose second
/// slot is shared with an external momentum `P(i, ..)` becomes
/// `pbar(i, mu)`/`phat(i, mu)`, with an edge momentum `Q(e, ..)` (element
/// values) `qbar(e, mu)`/`qhat(e, mu)`, two embeddings of one kind sharing their
/// second slot become `gbar(mu, nu)`/`ghat(mu, nu)` (the two slots in the
/// order of their text). First, every summed slot of the Levi-Civita tensor
/// `levi_civita` (four-dimensional) is contracted with its partner: a
/// `PiBar(mu, x)` makes it the open full index `mu` (read as its barred
/// part), a momentum `P(i, x)` / `Q(e, x)` the compact vector `P(i, mink(4))`
/// / `Q(e, mink(4))`; the antisymmetric head sorts the arguments with the
/// sign, so equal tensors are equal text without a summed label. An
/// embedding without a partner stays as it stands, e.g. on an open spinor
/// line; [`uncovered`] does not report it.
///
/// Two slots meet by their name AND their space: a barred slot takes a barred
/// partner, a hatted slot a hatted one. An open full index may have the name of
/// a summed barred one, and is left alone. One name once in each of two spaces
/// is no contraction, and an embedding whose second slot stands in the space
/// opposite to its head is zero. Neither is joined here. The key writer refuses
/// both by name before this step; behind it only the direct method looks again,
/// and only for a name that stands once in each of two spaces.
pub fn written_blocks(value: &Atom) -> Atom {
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        other => vec![other],
    };
    let minkowski = Minkowski::selfless_symbol();
    let (momentum, edge_momentum) = (crate::utils::GS.external_mom, crate::utils::GS.emr_mom);
    let (four, full) = (Atom::num(4), Atom::var(crate::utils::GS.dim));
    let fits = |barred: bool, slot: AtomView<'_>| {
        matches!(slot, AtomView::Fun(s)
            if s.get(0) != full.as_view() && barred == (s.get(0) == four.as_view()))
    };
    let second = |f: AtomView<'_>| -> Option<(Atom, Atom)> {
        // (first slot, second slot's label) of an embedding
        if let AtomView::Fun(e) = f
            && (e.get_symbol() == BMHV.bar || e.get_symbol() == BMHV.hat)
            && e.get_nargs() == 2
            && let AtomView::Fun(s) = e.get(1)
            && s.get_symbol() == minkowski
            && s.get_nargs() == 2
            && fits(e.get_symbol() == BMHV.bar, e.get(1))
        {
            return Some((e.get(0).to_owned(), s.get(1).to_owned()));
        }
        None
    };
    let mut out = Vec::with_capacity(terms.len());
    for term in terms {
        let mut factors: Vec<Option<Atom>> = match term {
            AtomView::Mul(m) => m.iter().map(|f| Some(f.to_owned())).collect(),
            other => vec![Some(other.to_owned())],
        };
        // the Levi-Civita tensor (four-dimensional): a summed slot contracted
        // with an embedding is the embedding's open full index, with a
        // momentum the compact vector `P(i, mink(4))` / `Q(e, mink(4))`;
        // the antisymmetric head then sorts its arguments with the sign, so
        // no summed label (without a canonical name) is left around it
        for i in 0..factors.len() {
            let Some(f) = factors[i].clone() else {
                continue;
            };
            let AtomView::Fun(lc) = f.as_view() else {
                continue;
            };
            if lc.get_symbol() != levi_civita_symbol() {
                continue;
            }
            let mut args: Vec<Atom> = lc.iter().map(|a| a.to_owned()).collect();
            let mut changed = false;
            for arg in args.iter_mut() {
                let label = match arg.as_view() {
                    AtomView::Fun(s)
                        if s.get_symbol() == minkowski
                            && s.get_nargs() == 2
                            && s.get(0) == Atom::num(4).as_view() =>
                    {
                        s.get(1).to_owned()
                    }
                    _ => continue,
                };
                let found = (0..factors.len()).find_map(|j| {
                    if j == i {
                        return None;
                    }
                    let g = factors[j].as_ref()?;
                    let AtomView::Fun(h) = g.as_view() else {
                        return None;
                    };
                    if h.get_symbol() == BMHV.bar
                        && second(g.as_view()).is_some_and(|(_, l)| l == label)
                    {
                        return Some((j, h.get(0).to_owned()));
                    }
                    if (h.get_symbol() == momentum || h.get_symbol() == edge_momentum)
                        && h.get_nargs() == 2
                        && matches!(h.get(1), AtomView::Fun(s) if s.get_symbol() == minkowski
                            && s.get_nargs() == 2 && s.get(1) == label.as_view())
                        && fits(true, h.get(1))
                    {
                        return Some((
                            j,
                            function!(h.get_symbol(), h.get(0), function!(minkowski, Atom::num(4))),
                        ));
                    }
                    None
                });
                if let Some((j, replacement)) = found {
                    *arg = replacement;
                    factors[j] = None;
                    changed = true;
                }
            }
            if changed {
                factors[i] = Some(
                    args.iter()
                        .fold(FunctionBuilder::new(levi_civita_symbol()), |b, a| {
                            b.add_arg(a)
                        })
                        .finish(),
                );
            }
        }
        let mut written = Atom::num(1);
        for i in 0..factors.len() {
            let Some(f) = factors[i].clone() else {
                continue;
            };
            // an embedding between two full open slots: the barred / hatted metric
            if let AtomView::Fun(e) = f.as_view()
                && (e.get_symbol() == BMHV.bar || e.get_symbol() == BMHV.hat)
                && e.get_nargs() == 2
                && e.iter().all(|slot| {
                    matches!(slot, AtomView::Fun(s) if s.get_symbol() == minkowski
                        && s.get_nargs() == 2
                        && s.get(0) == Atom::var(crate::utils::GS.dim).as_view())
                })
            {
                let (a, b) = (e.get(0).to_owned(), e.get(1).to_owned());
                let (a, b) = if a.to_canonical_string() <= b.to_canonical_string() {
                    (a, b)
                } else {
                    (b, a)
                };
                let head = if e.get_symbol() == BMHV.bar {
                    gbar_symbol()
                } else {
                    ghat_symbol()
                };
                written *= function!(head, &a, &b);
                factors[i] = None;
                continue;
            }
            let Some((open, label)) = second(f.as_view()) else {
                continue;
            };
            let AtomView::Fun(e) = f.as_view() else {
                continue;
            };
            let barred = e.get_symbol() == BMHV.bar;
            // a momentum carrying the label
            let partner = (0..factors.len()).find(|&j| {
                j != i
                    && factors[j].as_ref().is_some_and(|g| {
                        matches!(g.as_view(), AtomView::Fun(v) if (v.get_symbol() == momentum || v.get_symbol() == edge_momentum)
                            && v.get_nargs() == 2
                            && matches!(v.get(1), AtomView::Fun(s) if s.get_symbol() == minkowski
                                && s.get_nargs() == 2 && s.get(1) == label.as_view())
                            && fits(barred, v.get(1)))
                    })
            });
            if let Some(j) = partner {
                let AtomView::Fun(v) = factors[j].as_ref().unwrap().as_view() else {
                    continue;
                };
                let head = match (barred, v.get_symbol() == momentum) {
                    (true, true) => pbar_symbol(),
                    (false, true) => phat_symbol(),
                    (true, false) => qbar_symbol(),
                    (false, false) => qhat_symbol(),
                };
                written *= function!(head, v.get(0), &open);
                factors[i] = None;
                factors[j] = None;
                continue;
            }
            // another embedding of the same kind with the same second label
            let pair = (0..factors.len()).find(|&j| {
                j != i
                    && factors[j].as_ref().is_some_and(|g| {
                        matches!(g.as_view(), AtomView::Fun(h) if h.get_symbol() == e.get_symbol())
                            && second(g.as_view()).is_some_and(|(_, l)| l == label)
                    })
            });
            if let Some(j) = pair {
                let (other, _) = second(factors[j].as_ref().unwrap().as_view()).unwrap();
                let (a, b) = if open.to_canonical_string() <= other.to_canonical_string() {
                    (open.clone(), other)
                } else {
                    (other, open.clone())
                };
                let head = if barred { gbar_symbol() } else { ghat_symbol() };
                written *= function!(head, &a, &b);
                factors[i] = None;
                factors[j] = None;
            }
        }
        for f in factors.into_iter().flatten() {
            written *= f;
        }
        out.push(written);
    }
    Atom::add_many(out)
}
/// The gauge group of the model's colour index space (the `cof` and `coad`
/// slots of the keys): SU(N), N read from the model.
///
/// ```
/// use gammalooprs::uv::blocks::ColourGroup;
///
/// assert_eq!(ColourGroup::su(3).unwrap().n(), 3);
/// assert!(ColourGroup::su(2).is_err());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ColourGroup {
    n: u32,
}

impl ColourGroup {
    /// SU(`n`). Refused for `n < 3`: the signatures that [`colour_in_basis`]
    /// writes as zero (one fundamental slot, two fundamental slots, ...) and
    /// its bases hold for N >= 3 only (for SU(2), `epsilon_ij` and a vanishing
    /// `d^{abc}`).
    pub fn su(n: u32) -> Result<Self, ColourError> {
        if n < 3 {
            return Err(ColourError::Group(format!(
                "SU({n}): the key writer's colour bases need N >= 3"
            )));
        }
        Ok(Self { n })
    }

    /// N of SU(N).
    pub fn n(&self) -> u32 {
        self.n
    }

    /// The colour group of `model`: its gauge group lowered to the colour
    /// index space (`native: color`); a group of another kind than SU, or
    /// without `n`, is refused by name. A model that declares no such group
    /// (a UFO model without `gauge_groups`): SU(N) of the particles' UFO
    /// colour field, N the dimension of its antifundamental particles
    /// (`color = -N`), else read from its adjoint ones (`color = N^2 - 1`);
    /// inconsistent dimensions are refused; `None` for a model without
    /// coloured particles.
    pub fn of_model(model: &crate::model::Model) -> Result<Option<Self>, ColourError> {
        let mut found = model
            .gauge_groups()
            .iter()
            .filter(|group| group.native == Some(feynkit_model::NativeIndexSpace::Color));
        let Some(group) = found.next() else {
            let colours: std::collections::BTreeSet<i64> = model
                .particles()
                .iter()
                .map(|p| p.color)
                .filter(|c| c.abs() > 1)
                .collect();
            let anti: std::collections::BTreeSet<i64> =
                colours.iter().filter(|c| **c < 0).map(|c| -c).collect();
            let n = match anti.len() {
                0 => match colours.iter().next() {
                    None => return Ok(None),
                    Some(&adjoint) => (1..=adjoint).find(|n| n * n - 1 == adjoint),
                },
                1 => anti.first().copied(),
                _ => None,
            };
            let consistent =
                n.is_some_and(|n| colours.iter().all(|&c| c == n || c == -n || c == n * n - 1));
            return match n {
                Some(n) if consistent => Self::su(u32::try_from(n).unwrap_or(0)).map(Some),
                _ => Err(ColourError::Group(format!(
                    "the particles' colour field {colours:?} is not SU(N)'s (fundamental N, antifundamental -N, adjoint N^2 - 1)"
                ))),
            };
        };
        if let Some(other) = found.next() {
            return Err(ColourError::Group(format!(
                "two gauge groups ({}, {}) are lowered to the colour index space",
                group.name, other.name
            )));
        }
        match (group.kind, group.n) {
            (feynkit_model::GaugeGroupKind::Su, Some(n)) => Self::su(n).map(Some),
            (kind, n) => Err(ColourError::Group(format!(
                "gauge group {} of the colour index space is {kind} with n = {n:?}; the key writer knows SU(N) only",
                group.name
            ))),
        }
    }
}

/// A refusal of the colour step of the key writer (never a dropped term).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ColourError {
    /// The model's colour group is not one the key writer knows.
    #[error("colour group: {0}")]
    Group(String),
    /// A key holds colour slots and the model declares no colour group.
    #[error(
        "a key holds colour slots but the model lowers no gauge group to the colour index space"
    )]
    NoGroup,
    /// Open colour slots of a signature without a basis at the group's N.
    #[error("colour factor with open slots ({signature}): {detail}")]
    Basis {
        /// The open slots, e.g. `coad,coad,coad,coad,coad`.
        signature: String,
        /// Why.
        detail: String,
    },
    /// A group invariant or representation that the numeric step cannot
    /// write as a number of the group.
    #[error("group invariant not written as a number of SU({n}): {found}")]
    Invariant {
        /// N of the group.
        n: u32,
        /// The object left.
        found: String,
    },
}

fn bare_representation(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(r) if r.get_nargs() == 1
        && matches!(r.get_symbol().get_name(), "spenso::cof" | "spenso::coad"))
}

/// THE numeric step of the key writer (key form `bmhv_blocks/2`, its last
/// step): every group invariant of `value` written as its exact number for
/// the colour group SU(N), N from the model ([`ColourGroup::of_model`]).
///
/// Conventions (Idenso's, `to_cof_dimension_invariants`): generators of the
/// fundamental normalised `Tr(T^a T^b) = T_F delta^{ab}` with
/// `T_F = idx(2, cof(N)) = 1/2`; `C_F = cas(2, cof(N)) = (N^2 - 1) / (2 N)`;
/// `C_A = cas(2, coad(N^2 - 1)) = N`; `idx(2, coad(N^2 - 1)) = N` (this
/// function); `Nc = N`; the Gram invariants `gram(k, ., .)` of the
/// normalised symmetrised traces (`d_F^{abc} = Tr(T^(a T^b T^c))`, so
/// `d^{abc} = 4 d_F^{abc}` in the `{T^a, T^b} = delta/N + d^{abc} T^c`
/// normalisation) and the named invariants of the closed-network reducer by
/// Idenso's SU(N) tables (color.h, hep-ph/9802376). Every colour
/// representation of `value` must be the group's (`cof(N)`, `coad(N^2-1)`);
/// an invariant or a representation left after the step is refused by name.
/// The comparison of a record written with symbolic invariants calls this
/// function on that side.
pub fn numeric_group_invariants(value: &Atom, group: ColourGroup) -> Result<Atom, ColourError> {
    use idenso::color::{CS, ColorSimplifier};
    let n = i64::from(group.n);
    let refused = |found: AtomView<'_>| ColourError::Invariant {
        n: group.n,
        found: found.to_canonical_string(),
    };
    let mut wrong: Option<Atom> = None;
    value.as_view().visitor(&mut |v| {
        if let AtomView::Fun(f) = v
            && f.get_nargs() >= 1
        {
            let expected = match f.get_symbol().get_name() {
                "spenso::cof" => Some(n),
                "spenso::coad" => Some(n * n - 1),
                _ => None,
            };
            if let Some(dimension) = expected
                && f.get(0) != Atom::num(dimension).as_view()
            {
                wrong = Some(v.to_owned());
            }
        }
        wrong.is_none()
    });
    if let Some(found) = wrong {
        return Err(refused(found.as_view()));
    }
    let adjoint_index = function!(
        CS.idx,
        Atom::num(2),
        function!(symbolica::symbol!("spenso::coad"), Atom::num(n * n - 1))
    );
    let numeric = value
        .replace(adjoint_index.to_pattern())
        .with(Atom::num(n).to_pattern())
        .to_cof_dimension_invariants()
        .replace(CS.nc)
        .with(Atom::num(n))
        .expand();
    let mut left: Option<Atom> = None;
    numeric.as_view().visitor(&mut |v| {
        let invariant = match v {
            AtomView::Var(s) => s.get_symbol() == CS.nc,
            AtomView::Fun(f) => {
                let s = f.get_symbol();
                s == CS.cas || s == CS.idx || s == CS.gram || f.iter().any(bare_representation)
            }
            _ => false,
        };
        if invariant {
            left = Some(v.to_owned());
        }
        left.is_none()
    });
    match left {
        Some(found) => Err(refused(found.as_view())),
        None => Ok(numeric),
    }
}

/// A colour slot `rep(dim, label)` or `dind(rep(dim, label))`: (rep name, dimension, label, dual).
fn colour_slot(view: AtomView<'_>) -> Option<(String, Atom, Atom, bool)> {
    let dind = spenso::structure::abstract_index::AIND_SYMBOLS.dind;
    let (inner, dual) = match view {
        AtomView::Fun(f) if f.get_symbol() == dind && f.get_nargs() == 1 => (f.get(0), true),
        other => (other, false),
    };
    if let AtomView::Fun(r) = inner {
        let symbol = r.get_symbol();
        let name = symbol.get_name().to_string();
        if (name == "spenso::cof" || name == "spenso::coad") && r.get_nargs() == 2 {
            return Some((name, r.get(0).to_owned(), r.get(1).to_owned(), dual));
        }
    }
    None
}

/// Whether a factor carries colour: a colour slot anywhere in it (among its
/// arguments, or nested, as in Idenso's adjoint chains
/// `trace(coad(N^2-1), cyclic(f(coad(.., a), in, out), ...))`).
fn colour_factor(view: AtomView<'_>) -> bool {
    let base = match view {
        AtomView::Pow(p) => p.get_base_exp().0,
        other => other,
    };
    let mut found = false;
    if let AtomView::Fun(_) = base {
        base.visitor(&mut |v| {
            if colour_slot(v).is_some() {
                found = true;
            }
            !found
        });
    }
    found
}

/// The colour bases of [`colour_in_basis`]: an orthogonal basis (coefficients
/// brackets over norms, symbolic in the invariants) or a basis selected from
/// the spanning set of [`spanning_invariants`] with its Gram matrix as
/// numbers of the group (coefficients from the exact solve).
enum ColourBasis {
    Orthogonal(Vec<(Atom, Atom)>),
    Solved {
        elements: Vec<(Atom, Atom)>,
        gram: Vec<Vec<Atom>>,
    },
}

/// The signature of open slots as the warnings and refusals name it.
fn signature(open: &[(String, Atom, Atom, bool)]) -> String {
    open.iter()
        .map(|s| {
            format!(
                "{}{}",
                s.0.trim_start_matches("spenso::"),
                if s.3 { "*" } else { "" }
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// One factor of an invariant of the spanning set, on positions of the open
/// slots (adjoint positions in label order; fundamental `k` and
/// antifundamental `k` in label order).
#[derive(Debug, Clone, PartialEq, Eq)]
enum Piece {
    /// `(T^{w_1} ... T^{w_l})_{i j}` from fundamental `fund` to
    /// antifundamental `anti` (`delta_ij` for an empty word).
    Chain {
        fund: usize,
        anti: usize,
        word: Vec<usize>,
    },
    /// `delta^{ab}`.
    Delta(usize, usize),
    /// `Tr(C) + Tr(rev C)` (`antisymmetric`: `Tr(C) - Tr(rev C)`) of the cycle
    /// `C` (length >= 3, first its smallest position, `C[1] < C[last]`).
    Cycle {
        cycle: Vec<usize>,
        antisymmetric: bool,
    },
}

/// The permutations of `items` in lexicographic order of positions.
fn permutations(items: &[usize]) -> Vec<Vec<usize>> {
    if items.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (i, first) in items.iter().enumerate() {
        let mut rest = items.to_vec();
        rest.remove(i);
        for mut tail in permutations(&rest) {
            tail.insert(0, *first);
            out.push(tail);
        }
    }
    out
}

/// The set partitions of `items` into blocks of at least two.
fn partitions_in_blocks(items: &[usize]) -> Vec<Vec<Vec<usize>>> {
    let Some((&first, rest)) = items.split_first() else {
        return vec![Vec::new()];
    };
    let mut out = Vec::new();
    // the block of `first`: `first` and a nonempty subset of `rest`
    for mask in 1u32..(1u32 << rest.len()) {
        let block: Vec<usize> = std::iter::once(first)
            .chain(
                rest.iter()
                    .enumerate()
                    .filter(|(i, _)| mask >> i & 1 == 1)
                    .map(|(_, x)| *x),
            )
            .collect();
        let others: Vec<usize> = rest
            .iter()
            .enumerate()
            .filter(|(i, _)| mask >> i & 1 == 0)
            .map(|(_, x)| *x)
            .collect();
        for mut tail in partitions_in_blocks(&others) {
            tail.insert(0, block.clone());
            out.push(tail);
        }
    }
    out
}

/// The cycles of a block up to rotation and reversal (first its smallest
/// position, `C[1] < C[last]`).
fn cycles_of(block: &[usize]) -> Vec<Vec<usize>> {
    let (first, rest) = block.split_first().expect("a block of at least three");
    permutations(rest)
        .into_iter()
        .filter(|p| p.first() < p.last())
        .map(|p| std::iter::once(*first).chain(p).collect())
        .collect()
}

/// THE SPANNING SET of the SU(N) invariants of `adjoint` open adjoint slots,
/// `pairs` fundamental and `pairs` antifundamental slots, in a fixed order
/// that depends on the signature alone: every bijection of the fundamental
/// onto the antifundamental slots (lexicographic), every distribution of the
/// adjoint positions over the chains between them (ordered words) and the
/// set partitions of the remaining positions into cycles of length >= 2
/// (length two: `delta^{ab}`; length >= 3: up to rotation and reversal, in
/// the combinations `Tr(C) + Tr(rev C)` and `Tr(C) - Tr(rev C)`). Products
/// of traces and generator chains span the invariant tensors of SU(N) on
/// these slots (Fierz: a product of chains with a delta is a chain). Order:
/// more cycles first, then fewer antisymmetric combinations, then the text
/// of the pieces.
fn spanning_invariants(adjoint: usize, pairs: usize) -> Vec<Vec<Piece>> {
    let mut out: Vec<((usize, usize, String), Vec<Piece>)> = Vec::new();
    let positions: Vec<usize> = (0..adjoint).collect();
    let funds: Vec<usize> = (0..pairs).collect();
    for matching in permutations(&funds) {
        // bin of each adjoint position: chain 0..pairs, or `pairs` (cycles)
        let bins = pairs + 1;
        for code in 0..bins.pow(adjoint as u32) {
            let mut bin_of = Vec::with_capacity(adjoint);
            let mut c = code;
            for _ in 0..adjoint {
                bin_of.push(c % bins);
                c /= bins;
            }
            let in_bin = |b: usize| -> Vec<usize> {
                positions
                    .iter()
                    .copied()
                    .filter(|p| bin_of[*p] == b)
                    .collect()
            };
            let mut partial: Vec<Vec<Piece>> = vec![Vec::new()];
            for (fund, &anti) in matching.iter().enumerate() {
                let words = permutations(&in_bin(fund));
                partial = partial
                    .into_iter()
                    .flat_map(|pieces| {
                        words.iter().map(move |word| {
                            let mut p = pieces.clone();
                            p.push(Piece::Chain {
                                fund,
                                anti,
                                word: word.clone(),
                            });
                            p
                        })
                    })
                    .collect();
            }
            for partition in partitions_in_blocks(&in_bin(pairs)) {
                let mut options: Vec<Vec<Piece>> = vec![Vec::new()];
                for block in &partition {
                    let choices: Vec<Piece> = if block.len() == 2 {
                        vec![Piece::Delta(block[0], block[1])]
                    } else {
                        cycles_of(block)
                            .into_iter()
                            .flat_map(|cycle| {
                                [false, true].map(|antisymmetric| Piece::Cycle {
                                    cycle: cycle.clone(),
                                    antisymmetric,
                                })
                            })
                            .collect()
                    };
                    options = options
                        .into_iter()
                        .flat_map(|o| {
                            choices.iter().map(move |choice| {
                                let mut o = o.clone();
                                o.push(choice.clone());
                                o
                            })
                        })
                        .collect();
                }
                for base in &partial {
                    for cycles in &options {
                        let pieces: Vec<Piece> = base.iter().chain(cycles).cloned().collect();
                        let antisymmetric = pieces
                            .iter()
                            .filter(|p| {
                                matches!(
                                    p,
                                    Piece::Cycle {
                                        antisymmetric: true,
                                        ..
                                    }
                                )
                            })
                            .count();
                        let text = format!(
                            "{:?}",
                            pieces
                                .iter()
                                .map(|p| match p {
                                    Piece::Cycle { cycle, .. } => Piece::Cycle {
                                        cycle: cycle.clone(),
                                        antisymmetric: false,
                                    },
                                    other => other.clone(),
                                })
                                .collect::<Vec<_>>()
                        );
                        out.push(((usize::MAX - partition.len(), antisymmetric, text), pieces));
                    }
                }
            }
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out.into_iter().map(|(_, pieces)| pieces).collect()
}

/// An invariant of the spanning set written on the open slots (`element`)
/// and its complex conjugate on the same labels (`conjugate`), each with its
/// own summed fundamental labels (from 9001 and from 9501), so that a bracket
/// `conjugate * element` has no label three times.
fn written_invariant(
    pieces: &[Piece],
    adjoint: &[Atom],
    fund: &[(Atom, Atom)],
    anti: &[(Atom, Atom)],
    n: &Atom,
) -> (Atom, Atom) {
    use idenso::color::CS;
    let dind = spenso::structure::abstract_index::AIND_SYMBOLS.dind;
    let metric = spenso::network::library::symbolic::ETS.metric;
    let fundamental = symbolica::symbol!("spenso::cof");
    let label = |k: usize| Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(k));
    let row = |k: usize| function!(fundamental, n, label(k));
    let col = |k: usize| function!(dind, function!(fundamental, n, label(k)));
    // T^{w_1} ... T^{w_l} from `start` (an upper slot) to `end` (a lower slot)
    let chain = |word: &[usize], start: &Atom, end: &Atom, next: &mut usize| -> Atom {
        if word.is_empty() {
            return function!(metric, start, end);
        }
        let mut product = Atom::num(1);
        let mut from = start.clone();
        for (k, w) in word.iter().enumerate() {
            let to = if k + 1 == word.len() {
                end.clone()
            } else {
                *next += 1;
                col(*next)
            };
            product *= function!(CS.t, &adjoint[*w], &from, &to);
            from = row(*next);
        }
        product
    };
    let trace = |cycle: &[usize], next: &mut usize| -> Atom {
        let first = *next + 1;
        let mut product = Atom::num(1);
        for (k, w) in cycle.iter().enumerate() {
            let here = first + k;
            let there = if k + 1 == cycle.len() {
                first
            } else {
                here + 1
            };
            product *= function!(CS.t, &adjoint[*w], row(here), col(there));
        }
        *next += cycle.len();
        product
    };
    let mut element = Atom::num(1);
    let mut conjugate = Atom::num(1);
    let (mut next_e, mut next_c) = (9000usize, 9500usize);
    for piece in pieces {
        match piece {
            Piece::Chain {
                fund: f,
                anti: a,
                word,
            } => {
                element *= chain(word, &fund[*f].0, &anti[*a].0, &mut next_e);
                // ((T^w)_{ij})^* = (T^{rev w})_{ji}, slots dualised
                let reversed: Vec<usize> = word.iter().rev().copied().collect();
                conjugate *= chain(&reversed, &anti[*a].1, &fund[*f].1, &mut next_c);
            }
            Piece::Delta(a, b) => {
                let d = function!(metric, &adjoint[*a], &adjoint[*b]);
                element *= &d;
                conjugate *= d;
            }
            Piece::Cycle {
                cycle,
                antisymmetric,
            } => {
                let reversed: Vec<usize> = std::iter::once(cycle[0])
                    .chain(cycle[1..].iter().rev().copied())
                    .collect();
                let sign = if *antisymmetric {
                    Atom::num(-1)
                } else {
                    Atom::num(1)
                };
                let mut e_next = next_e;
                let forward = trace(cycle, &mut e_next);
                let backward = trace(&reversed, &mut next_e);
                element *= forward + &sign * backward;
                let mut c_next = next_c;
                let forward = trace(cycle, &mut c_next);
                let backward = trace(&reversed, &mut next_c);
                // Tr(C)^* = Tr(rev C): S^* = S, A^* = -A
                conjugate *= &sign * (forward + &sign * backward);
            }
        }
    }
    (element, conjugate)
}

/// A selected basis of a signature: the indices into the spanning set, the
/// Gram matrix over them, and the dropped elements as combinations of the
/// selected ones (`dropped index, coefficients`), all numbers of the group.
#[derive(Clone)]
struct SelectedBasis {
    selected: Vec<usize>,
    gram: Vec<Vec<Atom>>,
    // read by the table of the tests (`colour_basis_table`)
    #[cfg_attr(not(test), allow(dead_code))]
    dropped: Vec<(usize, Vec<Atom>)>,
}

/// The selected bases by (open adjoint slots, fundamental pairs, N): the
/// spanning set and its Gram matrix depend on these alone.
type SelectedMemo = std::collections::HashMap<(usize, usize, u32), Option<SelectedBasis>>;
static SELECTED: std::sync::LazyLock<std::sync::Mutex<SelectedMemo>> =
    std::sync::LazyLock::new(Default::default);

/// The maximal independent subset of `spanning` (written invariants), taken
/// greedily in its order, with exact numeric Gram entries from `number`
/// (`None` if a bracket is not a number).
fn select_basis(
    spanning: &[(Atom, Atom)],
    number: &dyn Fn(&Atom) -> eyre::Result<Option<Atom>>,
) -> eyre::Result<Option<SelectedBasis>> {
    let mut entries: std::collections::HashMap<(usize, usize), Atom> = Default::default();
    let mut entry = |k: usize, l: usize| -> eyre::Result<Option<Atom>> {
        if let Some(e) = entries.get(&(k, l)) {
            return Ok(Some(e.clone()));
        }
        let Some(e) = number(&(&spanning[k].1 * &spanning[l].0))? else {
            return Ok(None);
        };
        entries.insert((k, l), e.clone());
        Ok(Some(e))
    };
    let mut selected: Vec<usize> = Vec::new();
    let mut dropped = Vec::new();
    for candidate in 0..spanning.len() {
        let mut trial = selected.clone();
        trial.push(candidate);
        let mut g = Vec::with_capacity(trial.len());
        for &k in &trial {
            let mut row = Vec::with_capacity(trial.len());
            for &l in &trial {
                let Some(e) = entry(k, l)? else {
                    return Ok(None);
                };
                row.push(e);
            }
            g.push(row);
        }
        if solve_exact(g, vec![Atom::Zero; trial.len()]).is_some() {
            selected = trial;
        } else {
            dropped.push(candidate);
        }
    }
    let mut gram = Vec::with_capacity(selected.len());
    for &k in &selected {
        let mut row = Vec::with_capacity(selected.len());
        for &l in &selected {
            row.push(entry(k, l)?.expect("computed above"));
        }
        gram.push(row);
    }
    let mut relations = Vec::with_capacity(dropped.len());
    for d in dropped {
        let mut r = Vec::with_capacity(selected.len());
        for &k in &selected {
            let Some(e) = entry(k, d)? else {
                return Ok(None);
            };
            r.push(e);
        }
        let c = solve_exact(gram.clone(), r).expect("the selected Gram matrix is regular");
        relations.push((d, c));
    }
    Ok(Some(SelectedBasis {
        selected,
        gram,
        dropped: relations,
    }))
}

/// The open slots split by kind, as written atoms: adjoint slots, and the
/// (slot, dualised slot) of the fundamental and antifundamental ones.
type SplitSlots = (Vec<Atom>, Vec<(Atom, Atom)>, Vec<(Atom, Atom)>);

fn split_slots(open: &[(String, Atom, Atom, bool)]) -> SplitSlots {
    let dind = spenso::structure::abstract_index::AIND_SYMBOLS.dind;
    let slot = |(rep, dim, label, dual): &(String, Atom, Atom, bool), flip: bool| -> Atom {
        let r = function!(symbolica::symbol!(rep.as_str()), dim, label);
        if *dual != flip { function!(dind, r) } else { r }
    };
    let adjoint = open
        .iter()
        .filter(|s| s.0 == "spenso::coad")
        .map(|s| slot(s, false))
        .collect();
    let fund = open
        .iter()
        .filter(|s| s.0 == "spenso::cof" && !s.3)
        .map(|s| (slot(s, false), slot(s, true)))
        .collect();
    let anti = open
        .iter()
        .filter(|s| s.0 == "spenso::cof" && s.3)
        .map(|s| (slot(s, false), slot(s, true)))
        .collect();
    (adjoint, fund, anti)
}

/// The most open adjoint slots the general projection takes (a divergent
/// class has at most five: `G G G G gh_G`).
const MAX_OPEN_ADJOINT: usize = 5;
/// The most fundamental (and antifundamental) open slots it takes.
const MAX_OPEN_PAIRS: usize = 2;

/// The basis of the colour invariants of the open slots `open`
/// (`(rep, dim, label, dual)`, sorted by label text) for SU(N), N =
/// `group.n()`; `None` for a signature without a basis here (kept as written
/// and named); refused: more than [`MAX_OPEN_ADJOINT`] open adjoint slots or
/// more than [`MAX_OPEN_PAIRS`] fundamental pairs.
///
/// Small signatures keep their orthogonal bases (coefficients symbolic in
/// the invariants): two adjoint slots `g^{ab}`; three `f^{abc}` and
/// `S^{abc} = Tr(T^a T^b T^c) + Tr(T^a T^c T^b)`; a fundamental and an
/// antifundamental slot `delta_ij`; with one adjoint slot `T^a_{ij}`.
/// Every other signature with as many fundamental as antifundamental slots:
/// THE GENERAL PROJECTION, the maximal independent subset of
/// [`spanning_invariants`] taken greedily in its order with exact numeric
/// Gram entries at the group's N (once per signature and N, memoised).
///
/// FOUR ADJOINT SLOTS a < b < c < d at N = 3: the spanning set is, in order,
/// `d_ab d_cd`, `d_ac d_bd`, `d_ad d_bc`, `S1 = Tr(abcd) + Tr(adcb)`,
/// `S2 = Tr(abdc) + Tr(acdb)`, `S3 = Tr(acbd) + Tr(adbc)`,
/// `A1 = Tr(abcd) - Tr(adcb)`, `A2 = Tr(abdc) - Tr(acdb)`,
/// `A3 = Tr(acbd) - Tr(adbc)`; independent for N >= 4; for SU(3) the
/// identity `d^{abe} d^{cde} + d^{ace} d^{bde} + d^{ade} d^{bce} =
/// (d_ab d_cd + d_ac d_bd + d_ad d_bc) / 3` gives (`T_F = 1/2`) the one
/// relation `S1 + S2 + S3 = (d_ab d_cd + d_ac d_bd + d_ad d_bc) / 4`, so
/// `S3` is dropped: eight elements. The test `colour_basis_table` prints the
/// selected bases and the dropped relations of the plan's signatures.
fn colour_basis_of(
    open: &[(String, Atom, Atom, bool)],
    group: ColourGroup,
    number: &dyn Fn(&Atom) -> eyre::Result<Option<Atom>>,
) -> eyre::Result<Option<ColourBasis>> {
    use idenso::color::CS;
    let (adj, fund, anti) = split_slots(open);
    let metric = spenso::network::library::symbolic::ETS.metric;
    let nc = Atom::num(i64::from(group.n()));
    if adj.len() > MAX_OPEN_ADJOINT || fund.len() > MAX_OPEN_PAIRS || anti.len() > MAX_OPEN_PAIRS {
        return Err(eyre::Report::new(crate::uv::lorentz::LorentzError::Colour(
            ColourError::Basis {
                signature: signature(open),
                detail: format!(
                    "more than {MAX_OPEN_ADJOINT} open adjoint slots or {MAX_OPEN_PAIRS} fundamental pairs"
                ),
            },
        )));
    }
    Ok(match (adj.len(), fund.len(), anti.len()) {
        // no SU(N) invariant (N >= 3) carries these slots: the factor is zero
        // (e.g. the trace of one generator, Tr T^a = 0; N-ality)
        (1, 0, 0) | (0, 1, 0) | (0, 0, 1) | (1, 1, 0) | (1, 0, 1) | (0, 2, 0) | (0, 0, 2) => {
            Some(ColourBasis::Orthogonal(Vec::new()))
        }
        (_, f, a) if f.abs_diff(a) % group.n() as usize != 0 => {
            // N-ality f - a is not a multiple of N: no invariant
            Some(ColourBasis::Orthogonal(Vec::new()))
        }
        (2, 0, 0) => {
            let g = function!(metric, &adj[0], &adj[1]);
            Some(ColourBasis::Orthogonal(vec![(g.clone(), g)]))
        }
        (3, 0, 0) => {
            // f^{abc} and S^{abc} (real, orthogonal to f)
            let f = function!(CS.f, &adj[0], &adj[1], &adj[2]);
            let pieces = [Piece::Cycle {
                cycle: vec![0, 1, 2],
                antisymmetric: false,
            }];
            let symmetric = written_invariant(&pieces, &adj, &fund, &anti, &nc);
            Some(ColourBasis::Orthogonal(vec![(f.clone(), f), symmetric]))
        }
        (0, 1, 1) => Some(ColourBasis::Orthogonal(vec![(
            function!(metric, &fund[0].0, &anti[0].0),
            function!(metric, &fund[0].1, &anti[0].1),
        )])),
        (1, 1, 1) => Some(ColourBasis::Orthogonal(vec![(
            function!(CS.t, &adj[0], &fund[0].0, &anti[0].0),
            // (T^a)_{ij}^* = T^a_{ji} on the same labels
            function!(CS.t, &adj[0], &anti[0].1, &fund[0].1),
        )])),
        (adjoint, pairs, a) if pairs == a => {
            let spanning: Vec<(Atom, Atom)> = spanning_invariants(adjoint, pairs)
                .iter()
                .map(|pieces| written_invariant(pieces, &adj, &fund, &anti, &nc))
                .collect();
            let key = (adjoint, pairs, group.n());
            let known = SELECTED.lock().expect("the basis memo").get(&key).cloned();
            let basis = match known {
                Some(basis) => basis,
                None => {
                    let basis = select_basis(&spanning, number)?;
                    SELECTED
                        .lock()
                        .expect("the basis memo")
                        .insert(key, basis.clone());
                    basis
                }
            };
            basis.map(|b| ColourBasis::Solved {
                elements: b.selected.iter().map(|&k| spanning[k].clone()).collect(),
                gram: b.gram,
            })
        }
        _ => None,
    })
}

/// The table of the general projection for a signature: the spanning set
/// (index, pieces), the selected indices and every dropped element as a
/// combination of the selected ones, at SU(`n`); for the test that prints
/// it.
#[cfg(test)]
pub(crate) fn colour_basis_table(adjoint: usize, pairs: usize, n: u32) -> eyre::Result<String> {
    use std::fmt::Write;
    let group = ColourGroup::su(n).map_err(|e| eyre::eyre!(e))?;
    let label = |name: String| Atom::var(symbolica::symbol!(&format!("gammalooprs::{name}")));
    let mut open = Vec::new();
    for k in 0..adjoint {
        open.push((
            "spenso::coad".to_owned(),
            Atom::num(i64::from(n * n - 1)),
            label(format!("a{k}")),
            false,
        ));
    }
    for k in 0..pairs {
        open.push((
            "spenso::cof".to_owned(),
            Atom::num(i64::from(n)),
            label(format!("i{k}")),
            false,
        ));
        open.push((
            "spenso::cof".to_owned(),
            Atom::num(i64::from(n)),
            label(format!("j{k}")),
            true,
        ));
    }
    open.sort_by_cached_key(|s| s.2.to_canonical_string());
    let algebra = idenso::tensor::AlgebraSettings {
        color: Some(idenso::color::ColorSimplifySettings::default()),
        ..Default::default()
    };
    let number = |closed: &Atom| -> eyre::Result<Option<Atom>> {
        let closed = crate::uv::index_guards::expand("colour projection", closed.as_view())?;
        let reduced = crate::uv::approx::integrated::simplify(&closed, &algebra)?;
        let reduced = numeric_group_invariants(&reduced, group).map_err(|e| eyre::eyre!(e))?;
        Ok(matches!(reduced.as_view(), AtomView::Num(_)).then_some(reduced))
    };
    let (adj, fund, anti) = split_slots(&open);
    let pieces = spanning_invariants(adjoint, pairs);
    let spanning: Vec<(Atom, Atom)> = pieces
        .iter()
        .map(|p| written_invariant(p, &adj, &fund, &anti, &Atom::num(i64::from(n))))
        .collect();
    let basis = select_basis(&spanning, &number)?
        .ok_or_else(|| eyre::eyre!("a bracket is not a number"))?;
    let mut out = String::new();
    writeln!(
        out,
        "signature: {adjoint} adjoint, {pairs} fundamental pairs, SU({n}); spanning {}, selected {}",
        spanning.len(),
        basis.selected.len()
    )?;
    for (k, p) in pieces.iter().enumerate() {
        let mark = if basis.selected.contains(&k) {
            "selected"
        } else {
            "dropped "
        };
        writeln!(out, "  [{k}] {mark} {p:?}")?;
    }
    for (d, c) in &basis.dropped {
        let combination = basis
            .selected
            .iter()
            .zip(c)
            .filter(|(_, c)| !c.is_zero())
            .map(|(k, c)| format!("({c})*[{k}]"))
            .collect::<Vec<_>>()
            .join(" + ");
        writeln!(out, "  relation: [{d}] = {combination}")?;
    }
    Ok(out)
}

/// The exact solution of `g x = r` (entries numbers of the group, exact
/// rationals, possibly complex) by Gauss-Jordan elimination; `None` if `g`
/// is singular.
fn solve_exact(mut g: Vec<Vec<Atom>>, mut r: Vec<Atom>) -> Option<Vec<Atom>> {
    let n = r.len();
    for column in 0..n {
        let pivot = (column..n).find(|&i| !g[i][column].is_zero())?;
        g.swap(column, pivot);
        r.swap(column, pivot);
        let inverse = Atom::num(1) / &g[column][column];
        for x in g[column][column..].iter_mut() {
            *x = (&*x * &inverse).expand();
        }
        r[column] = (&r[column] * &inverse).expand();
        for i in 0..n {
            if i == column || g[i][column].is_zero() {
                continue;
            }
            let factor = g[i][column].clone();
            let pivot_row = g[column][column..].to_vec();
            for (x, p) in g[i][column..].iter_mut().zip(&pivot_row) {
                *x = (&*x - &factor * p).expand();
            }
            r[i] = (&r[i] - &factor * &r[column]).expand();
        }
    }
    Some(r)
}

/// `value` with the colour factor of every term written in a basis of the
/// colour invariants of its open colour slots ([`colour_basis_of`]); a
/// closed colour factor is a group invariant; a factor whose slots carry no
/// invariant (one adjoint slot, one fundamental slot, ...) is zero. A colour
/// factor `X` is an invariant tensor of its slots and the bases span the
/// invariants of their signatures, so `X = sum_l c_l B_l` exactly with
/// `sum_l <B_k*, B_l> c_l = <B_k*, X>`, each bracket a closed network
/// reduced by Idenso's colour simplification: for an orthogonal basis
/// `c_k = <B_k*, X> / <B_k*, B_k>` (symbolic in the invariants), for the
/// general projection the system solved exactly with the brackets written as
/// numbers of `group` ([`numeric_group_invariants`]). A term whose colour
/// factor has another signature, or whose bracket does not reduce to a
/// scalar, keeps it as written and its signature is returned by name (never
/// dropped); too many open slots are refused ([`colour_basis_of`]).
pub fn colour_in_basis(value: &Atom, group: ColourGroup) -> eyre::Result<(Atom, Vec<String>)> {
    use std::collections::HashMap;
    let algebra = idenso::tensor::AlgebraSettings {
        color: Some(idenso::color::ColorSimplifySettings::default()),
        ..Default::default()
    };
    let reduce = |closed: &Atom| -> eyre::Result<Atom> {
        let closed = crate::uv::index_guards::expand("colour projection", closed.as_view())?;
        crate::uv::approx::integrated::simplify(&closed, &algebra)
    };
    // a closed network as a number of the group, `None` if it is not one (a
    // network that Idenso leaves unreduced: the term is kept as written and
    // named, and the numeric step refuses the key by name)
    let number = |closed: &Atom| -> eyre::Result<Option<Atom>> {
        let Ok(reduced) = numeric_group_invariants(&reduce(closed)?, group) else {
            return Ok(None);
        };
        Ok(matches!(reduced.as_view(), AtomView::Num(_)).then_some(reduced))
    };
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        other => vec![other],
    };
    let mut memo: HashMap<Atom, Option<Atom>> = HashMap::new();
    let mut uncovered = Vec::new();
    let mut out = Vec::with_capacity(terms.len());
    for term in terms {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        let mut colour = Atom::num(1);
        let mut rest = Atom::num(1);
        for f in factors {
            if colour_factor(f) {
                colour *= f.to_owned();
            } else {
                rest *= f.to_owned();
            }
        }
        if colour == Atom::num(1) {
            out.push(term.to_owned());
            continue;
        }
        crate::uv::index_guards::silent("colour basis", idenso::copies::sums(colour.as_view()));
        let projected = match memo.get(&colour) {
            Some(p) => p.clone(),
            None => {
                // open slots: labels met once in the colour factor
                // (a factor raised to a power counts its slots that many times)
                let mut slots: Vec<(String, Atom, Atom, bool)> = Vec::new();
                let colour_factors: Vec<AtomView<'_>> = match colour.as_view() {
                    AtomView::Mul(m) => m.iter().collect(),
                    other => vec![other],
                };
                for factor in colour_factors {
                    let (base, times) = match factor {
                        AtomView::Pow(p) => {
                            let (b, e) = p.get_base_exp();
                            (
                                b,
                                e.to_canonical_string()
                                    .parse::<usize>()
                                    .ok()
                                    .filter(|n| *n > 0),
                            )
                        }
                        other => (other, Some(1)),
                    };
                    // exact integers: a power that is not a positive integer is read once, which is exact
                    // only for a factor without colour slots; a slotted factor under it is refused
                    let times = match times {
                        Some(n) => n,
                        None => {
                            let mut slotted = false;
                            base.visitor(&mut |v| {
                                if colour_slot(v).is_some() {
                                    slotted = true;
                                    return false;
                                }
                                true
                            });
                            if slotted {
                                return Err(eyre::Report::new(
                                    feynkit_renorm::exact_int::ExactIntError::new(
                                        "uv::blocks::colour_in_basis",
                                        "a colour factor under a power that is not a positive integer",
                                        factor,
                                    ),
                                ));
                            }
                            1
                        }
                    };
                    for _ in 0..times {
                        base.visitor(&mut |v| {
                            if let Some(s) = colour_slot(v) {
                                slots.push(s);
                                return false;
                            }
                            true
                        });
                    }
                }
                let mut open: Vec<(String, Atom, Atom, bool)> = slots
                    .iter()
                    .filter(|s| slots.iter().filter(|t| t.2 == s.2).count() == 1)
                    .cloned()
                    .collect();
                open.sort_by_cached_key(|s| s.2.to_canonical_string());
                let projected = if open.is_empty() {
                    let scalar = reduce(&colour)?;
                    (!holds_colour_slot(&scalar)).then_some(scalar)
                } else {
                    match colour_basis_of(&open, group, &number)? {
                        // no invariant of the group carries these open slots: the
                        // factor must vanish, and it is REDUCED to show it (computed,
                        // never assumed); a factor that does not reduce to zero (a
                        // faulty model, a head that is not an invariant) is kept as
                        // written and its signature named (the record is refused by
                        // the numeric step, never zeroed)
                        Some(ColourBasis::Orthogonal(elements)) if elements.is_empty() => {
                            let reduced = reduce(&colour)?;
                            if reduced.is_zero() {
                                COLOUR_ZERO_BY_REDUCTION
                                    .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                Some(Atom::Zero)
                            } else {
                                None
                            }
                        }
                        Some(ColourBasis::Orthogonal(elements)) => {
                            let mut sum = Atom::Zero;
                            let mut ok = true;
                            for (element, conjugate) in elements {
                                let bracket = reduce(&(&conjugate * &colour))?;
                                let norm = reduce(&(&conjugate * &element))?;
                                if holds_colour_slot(&bracket)
                                    || holds_colour_slot(&norm)
                                    || norm.is_zero()
                                {
                                    ok = false;
                                    break;
                                }
                                sum += (bracket / norm) * element;
                            }
                            ok.then_some(sum)
                        }
                        Some(ColourBasis::Solved { elements, gram }) => {
                            let mut brackets = Some(Vec::with_capacity(elements.len()));
                            for (_, conjugate) in &elements {
                                match number(&(conjugate * &colour))? {
                                    Some(b) => brackets.as_mut().expect("brackets").push(b),
                                    None => {
                                        brackets = None;
                                        break;
                                    }
                                }
                            }
                            brackets.and_then(|r| solve_exact(gram, r)).map(|c| {
                                Atom::add_many(
                                    c.into_iter()
                                        .zip(&elements)
                                        .map(|(c, (element, _))| c * element)
                                        .collect::<Vec<_>>(),
                                )
                            })
                        }
                        None => None,
                    }
                };
                if projected.is_none() {
                    let signature = signature(&open);
                    if !uncovered.contains(&signature) {
                        uncovered.push(signature);
                    }
                }
                memo.insert(colour.clone(), projected.clone());
                projected
            }
        };
        match projected {
            Some(p) => {
                // the summed labels of a basis element beside the open ones of the term
                crate::uv::index_guards::silent_multiplied_out("colour basis", p.as_view())?;
                out.push(rest * p);
            }
            None => out.push(term.to_owned()),
        }
    }
    Ok((Atom::add_many(out).expand(), uncovered))
}

/// Whether `value` holds a colour slot (`cof`, `coad`, dual or not).
pub fn holds_colour_slot(value: &Atom) -> bool {
    let mut found = false;
    value.as_view().visitor(&mut |v| {
        if colour_slot(v).is_some() {
            found = true;
        }
        !found
    });
    found
}

#[cfg(test)]
#[path = "blocks_colour_tests.rs"]
mod colour_tests;

#[cfg(test)]
mod exact_int_sites {
    //! Exact integers: `parameter_monomial` and the powers of colour factors in `colour_in_basis`.
    use super::*;

    #[test]
    fn a_power_of_a_parameter_is_read_exactly_or_refused() {
        let model = crate::utils::load_generic_model("scalars");
        let name = &model.parameters()[0].name;
        let p = Atom::var(symbolica::symbol!(format!("UFO::{name}")));
        let x = Atom::var(symbolica::symbol!("exact_int_test::x"));
        let two = p.pow(Atom::num(2)) * &x + p.pow(Atom::num(3));
        assert_eq!(
            parameter_monomial(&model, &[&two]).unwrap(),
            p.pow(Atom::num(2))
        );
        // a power of another factor is not read, as before
        let other = p.pow(Atom::num(2)) * x.pow(Atom::num((1, 2)));
        assert_eq!(
            parameter_monomial(&model, &[&other]).unwrap(),
            p.pow(Atom::num(2))
        );
        // a skipped factor would drop the parameter from the monomial
        let half = p.pow(Atom::num((1, 2))) * &x;
        let e = parameter_monomial(&model, &[&half]).unwrap_err();
        assert_eq!(e.site, "uv::blocks::parameter_monomial");
    }

    #[test]
    fn a_colour_factor_under_a_power_that_is_not_a_positive_integer_is_refused() {
        let group = ColourGroup::su(3).map_err(|e| eyre::eyre!(e)).unwrap();
        // Each planted factor is a TAGGED colour tensor (the adjoint metric `spenso::g`; an untagged head is refused
        // by idenso: "carries structural ports but is not tagged as a tensor") under a power that is not a positive
        // integer. Without the refusal the power is read as 1 and the two adjoint slots are projected on the basis
        // element `g`:
        // - `^(-1)`: the bracket `g * g^(-1)` is 1 (Symbolica), so the old path returns Ok with a wrong value, refused
        //   nowhere else. This case comes first: the mutant dies by the `Ok` arm below.
        // - `^(1/2)`: idenso refuses the bracket `g^(3/2)` later, under another name ("fractional tensor power",
        //   `idenso/src/tensor/inference.rs:3057-3060`).
        for power in ["-1", "1/2"] {
            let value = symbolica::parse!(&format!(
                "spenso::g(spenso::coad(8,exact_int_test::a),spenso::coad(8,exact_int_test::b))^({power})*exact_int_test::x"
            ));
            let e = match colour_in_basis(&value, group) {
                Ok((read, _)) => {
                    panic!("the power {power} of a colour tensor was admitted: {read}")
                }
                Err(e) => format!("{e:#}"),
            };
            assert!(
                e.starts_with(
                    "REFUSED [NotExactInteger] at uv::blocks::colour_in_basis: a colour factor under a power that is not a \
                     positive integer: "
                ),
                "{power}: {e}"
            );
        }
    }
}
