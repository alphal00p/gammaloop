//! The values of a concrete model.
//!
//! A `builtin` comes ONLY from `fr/groups` (`GroupEvaluator`, i.e.
//! `SpecialUnitary`'s generators, structure constants, `d` and Levi-Civita
//! tensor: no second copy of a group table); `entries` are exact in `Q(i)`.
//! Values are mapped into `GF(p)` for two primes and in both embeddings of `i`
//! (`plus`: `i -> field.i()`; `minus`: the complex conjugate, for builtins
//! `fr/groups`' own conjugate embedding, `ISign::Minus`). Checks: dimensions
//! bound (a table on a space of a symbol the concrete model leaves unbound is
//! refused; a symbolic dimension without values is admitted and stays
//! symbolic), table shape, declared symmetries by value, every conjugation
//! relation by value (the record names a tensor whose relation no concrete
//! model checked), and the commutator `[T^a, T^b] = i f^{abc} T^c` (matrix
//! product, row = barred leg, convention (ii)) for every group whose `heads`
//! name a generator and a structure tensor.

use std::collections::{BTreeMap, BTreeSet};

use super::explicit::{ExplicitNetwork, Label, OpenLabel};
use super::schema::{Builtin, Dim, Entries, GroupKind, IndexModel, ValueTable};
use super::validate::{ConjugationCheck, Ctx, Switches};
use super::{Head, Qi, Refusal, RefusalKind};
use crate::exact::PrimeField;
use crate::fingerprint::ISign;
use crate::functional::heads;
use crate::groups::explicit::GroupEvaluator;
use crate::groups::{GaugeFactor, GaugeGroup};

/// A dense array over `GF(p)`, row-major (last slot fastest).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dense {
    /// The shape.
    pub shape: Vec<usize>,
    /// The entries.
    pub data: Vec<u64>,
}

impl Dense {
    fn offset(&self, index: &[usize]) -> usize {
        index
            .iter()
            .zip(&self.shape)
            .fold(0, |acc, (i, n)| acc * n + i)
    }

    /// The entry at `index`.
    pub fn get(&self, index: &[usize]) -> u64 {
        self.data[self.offset(index)]
    }

    fn from_fn(shape: &[usize], mut f: impl FnMut(&[usize]) -> u64) -> Self {
        let total: usize = shape.iter().product();
        let mut data = Vec::with_capacity(total);
        let mut index = vec![0; shape.len()];
        for _ in 0..total {
            data.push(f(&index));
            for k in (0..shape.len()).rev() {
                index[k] += 1;
                if index[k] < shape[k] {
                    break;
                }
                index[k] = 0;
            }
        }
        Self {
            shape: shape.to_vec(),
            data,
        }
    }
}

/// The values of one concrete model in one prime field: per tensor its
/// table in both embeddings of `i`, per space its dimension.
#[derive(Clone, Debug)]
pub struct ConcreteTables {
    /// The field.
    pub field: PrimeField,
    /// tensor -> table with `i -> field.i()`.
    pub plus: BTreeMap<String, Dense>,
    /// tensor -> table of the complex conjugate.
    pub minus: BTreeMap<String, Dense>,
    /// space -> its dimension in this concrete model (numbers and bound symbols).
    pub dims: BTreeMap<String, usize>,
}

/// The fields of every check by value: those of the one function of the crate's
/// zero and equality decisions ([`crate::exact::decision_fields`]: the standard
/// pair and two primes the engine's reconstruction cannot have used), in its
/// order (the first is the standard prime). A check passes only if it passes in
/// every one.
pub fn fields() -> Vec<PrimeField> {
    crate::exact::decision_fields()
        .iter()
        .map(|f| f.field.clone())
        .collect()
}

/// The image of an element of `Q(i)` with `i -> sign * field.i()`.
pub fn qi_image(field: &PrimeField, q: &Qi, conjugate: bool) -> Result<u64, Refusal> {
    let err =
        |e: crate::exact::ExactError| Refusal::new(RefusalKind::ValueShape, format!("{q}: {e}"));
    let re = field.rational(&q.re).map_err(err)?;
    let im = field.rational(&q.im).map_err(err)?;
    let i = field.i().map_err(err)?;
    let i = if conjugate { field.neg(i) } else { i };
    Ok(field.add(re, field.mul(im, i)))
}

fn flatten(e: &Entries, shape: &[usize], out: &mut Vec<Qi>, path: &str) -> Result<(), Refusal> {
    match (e, shape.split_first()) {
        (Entries::Leaf(q), None) => {
            out.push(q.clone());
            Ok(())
        }
        (Entries::List(v), Some((n, rest))) if v.len() == *n => {
            for x in v {
                flatten(x, rest, out, path)?;
            }
            Ok(())
        }
        _ => Err(Refusal::new(
            RefusalKind::ValueShape,
            format!("{path}: the entries do not have the declared shape {shape:?}"),
        )),
    }
}

fn r(kind: RefusalKind, ctx: impl Into<String>) -> Refusal {
    Refusal::new(kind, ctx)
}

/// The tables of concrete model `model` of block `b` in `field`.
pub fn concrete_tables(
    b: &IndexModel,
    model: &str,
    field: &PrimeField,
) -> Result<ConcreteTables, Refusal> {
    let values = b
        .values
        .as_ref()
        .and_then(|v| v.get(model))
        .ok_or_else(|| {
            r(
                RefusalKind::MissingKey,
                format!("values.{model}: no such concrete model"),
            )
        })?;
    let symbols: BTreeSet<&String> = b
        .index_spaces
        .iter()
        .filter_map(|s| match &s.dim {
            Dim::Symbol(x) => Some(x),
            Dim::Int(_) => None,
        })
        .collect();
    for sym in values.dimensions.keys() {
        if !symbols.contains(sym) {
            return Err(r(
                RefusalKind::DimensionBinding,
                format!(
                    "values.{model}.dimensions.{sym}: not the dimension symbol of a declared space"
                ),
            ));
        }
    }
    let mut dims = BTreeMap::new();
    for s in &b.index_spaces {
        match &s.dim {
            Dim::Int(n) => {
                dims.insert(s.name.clone(), *n as usize);
            }
            Dim::Symbol(x) => {
                if let Some(n) = values.dimensions.get(x) {
                    dims.insert(s.name.clone(), *n as usize);
                }
            }
        }
    }
    let mut plus = BTreeMap::new();
    let mut minus = BTreeMap::new();
    for (tname, table) in &values.tables {
        let path = format!("values.{model}.{tname}");
        let t = b.tensors.iter().find(|t| &t.name == tname).ok_or_else(|| {
            r(
                RefusalKind::UnknownTensor,
                format!("{path}: not a declared tensor"),
            )
        })?;
        let mut shape = Vec::new();
        for s in &t.slots {
            let n = dims.get(s).copied().ok_or_else(|| {
                r(
                    RefusalKind::UnboundDimension,
                    format!("{path}: slot space {s} has a dimension symbol that concrete model {model} leaves unbound"),
                )
            })?;
            shape.push(n);
        }
        let (p, m) = match table {
            ValueTable::Entries(e) => {
                let mut flat = Vec::new();
                flatten(e, &shape, &mut flat, &path)?;
                let mut pd = Vec::with_capacity(flat.len());
                let mut md = Vec::with_capacity(flat.len());
                for q in &flat {
                    pd.push(qi_image(field, q, false)?);
                    md.push(qi_image(field, q, true)?);
                }
                (
                    Dense {
                        shape: shape.clone(),
                        data: pd,
                    },
                    Dense {
                        shape: shape.clone(),
                        data: md,
                    },
                )
            }
            ValueTable::Builtin(builtin) => builtin_tables(b, t, *builtin, field, &path)?,
        };
        plus.insert(tname.clone(), p);
        minus.insert(tname.clone(), m);
    }
    Ok(ConcreteTables {
        field: field.clone(),
        plus,
        minus,
        dims,
    })
}

fn builtin_tables(
    b: &IndexModel,
    t: &super::Tensor,
    builtin: Builtin,
    field: &PrimeField,
    path: &str,
) -> Result<(Dense, Dense), Refusal> {
    let bad = |why: &str| {
        r(
            RefusalKind::BuiltinSlots,
            format!("{path}: builtin {}: {why}", builtin.name()),
        )
    };
    let gname = t
        .group
        .as_ref()
        .ok_or_else(|| bad("the tensor names no group"))?;
    let g = b
        .groups
        .iter()
        .flatten()
        .find(|g| &g.name == gname)
        .ok_or_else(|| bad("its group is not declared"))?;
    let (GroupKind::Su, Some(n), false) = (g.kind, g.n, g.native) else {
        return Err(bad(
            "a builtin is a table of fr/groups' SU(n) of a group that is not native",
        ));
    };
    let spaces = g.spaces.clone().unwrap_or_default();
    let (a, f, fb) = (spaces.get("A"), spaces.get("F"), spaces.get("Fbar"));
    let slot = |k: usize| Some(&t.slots[k]);
    let ok = match builtin {
        Builtin::Structure | Builtin::Dsym => t.slots.len() == 3 && (0..3).all(|k| slot(k) == a),
        Builtin::GeneratorF => t.slots.len() == 3 && slot(0) == a && slot(1) == fb && slot(2) == f,
        Builtin::LeviCivitaF => {
            t.slots.len() == n as usize
                && (t.slots.iter().all(|s| Some(s) == f) || t.slots.iter().all(|s| Some(s) == fb))
        }
    };
    if !ok || a.is_none() {
        return Err(bad(
            "the slots are not the builtin's (structure, dsym: (A,A,A); generator_F: (A, Fbar, F); levi_civita_F: n slots F or n slots Fbar)",
        ));
    }
    let factor =
        GaugeFactor::new(&g.name, &format!("SU({n})"), &g.name).map_err(|e| bad(&e.to_string()))?;
    let group = GaugeGroup::new(vec![factor]).map_err(|e| bad(&e.to_string()))?;
    let head = match builtin {
        Builtin::Structure => heads().f,
        Builtin::Dsym => heads().dsym,
        Builtin::GeneratorF => heads().t,
        Builtin::LeviCivitaF => heads().epsf,
    };
    let mut out = Vec::new();
    for sign in [ISign::Plus, ISign::Minus] {
        let ev =
            GroupEvaluator::new(&group, 1, field.clone(), sign).map_err(|e| bad(&e.to_string()))?;
        let table = ev
            .table(head, &g.name)
            .ok_or_else(|| bad("fr/groups has no such table"))?;
        out.push(Dense::from_fn(table.shape(), |i| table.get(i)));
    }
    let m = out.pop().expect("two");
    let p = out.pop().expect("two");
    Ok((p, m))
}

fn all_indices(shape: &[usize]) -> Vec<Vec<usize>> {
    let total: usize = shape.iter().product();
    let mut out = Vec::with_capacity(total);
    let mut index = vec![0; shape.len()];
    for _ in 0..total {
        out.push(index.clone());
        for k in (0..shape.len()).rev() {
            index[k] += 1;
            if index[k] < shape[k] {
                break;
            }
            index[k] = 0;
        }
    }
    out
}

/// The value checks of a validated block; returns the conjugation record.
pub(crate) fn check_values(
    ctx: &Ctx<'_>,
    b: &IndexModel,
    sw: &Switches,
) -> Result<Vec<ConjugationCheck>, Refusal> {
    let on = |f: &str| !sw.off.contains(f);
    let mut record: BTreeMap<String, ConjugationCheck> = ctx
        .conj
        .iter()
        .map(|(t, (u, perm, factor, declared))| {
            (
                t.clone(),
                ConjugationCheck {
                    tensor: t.clone(),
                    target: u.clone(),
                    perm: perm.clone(),
                    factor: factor.clone(),
                    declared: *declared,
                    checked_by_value_in: Vec::new(),
                    not_checked_by_value: true,
                },
            )
        })
        .collect();
    let models: Vec<String> = b.values.iter().flat_map(|v| v.keys().cloned()).collect();
    for model in &models {
        // every field of [`fields`]: the checks pass only if they pass in all of them; the fields
        // disagreeing is refused by name (`fields_disagree`)
        let mut in_field = |field: &PrimeField| -> Result<(), Refusal> {
            let tables = concrete_tables(b, model, field)?;
            if !on("values") {
                return Ok(());
            }
            let fl = &tables.field;
            // symmetries by value
            for t in &b.tensors {
                let Some(v) = tables.plus.get(&t.name) else {
                    continue;
                };
                for (subsets, anti) in [(&t.symmetric, false), (&t.antisymmetric, true)] {
                    for s in subsets.iter() {
                        for w in s.windows(2) {
                            for idx in all_indices(&v.shape) {
                                let mut j = idx.clone();
                                j.swap(w[0], w[1]);
                                let x = v.get(&idx);
                                let y = v.get(&j);
                                let want = if anti { fl.neg(y) } else { y };
                                if x != want {
                                    return Err(r(
                                        RefusalKind::ValueSymmetry,
                                        format!(
                                            "values.{model}.{}: the table violates its declared {} subset {s:?} at {idx:?}",
                                            t.name,
                                            if anti { "antisymmetric" } else { "symmetric" }
                                        ),
                                    ));
                                }
                            }
                        }
                    }
                }
            }
            // conjugation by value
            if on("conjugate_value") {
                for (t, rec) in record.iter_mut() {
                    let (Some(tm), Some(up)) = (tables.minus.get(t), tables.plus.get(&rec.target))
                    else {
                        continue;
                    };
                    let f = qi_image(fl, &rec.factor, false)?;
                    for idx in all_indices(&tm.shape) {
                        let mut bidx = vec![0; idx.len()];
                        for (i, &p) in rec.perm.iter().enumerate() {
                            bidx[p] = idx[i];
                        }
                        if tm.get(&idx) != fl.mul(f, up.get(&bidx)) {
                            return Err(r(
                                RefusalKind::ConjugateValue,
                                format!(
                                    "values.{model}: conj({t}{idx:?}) != {} {}{bidx:?} (the conjugation of {t}, {}, fails by value)",
                                    rec.factor,
                                    rec.target,
                                    if rec.declared { "declared" } else { "derived" }
                                ),
                            ));
                        }
                    }
                    if !rec.checked_by_value_in.contains(model) {
                        rec.checked_by_value_in.push(model.clone());
                    }
                    rec.not_checked_by_value = false;
                }
            }
            // the commutator
            if on("commutator") {
                for g in b.groups.iter().flatten() {
                    let Some(h) = &g.heads else { continue };
                    let (Some(tn), Some(fname)) = (&h.generator, &h.structure) else {
                        continue;
                    };
                    let (Some(tv), Some(fv)) = (tables.plus.get(tn), tables.plus.get(fname)) else {
                        continue;
                    };
                    commutator(fl, tv, fv).map_err(|(a, bb, row, col)| {
                        r(
                            RefusalKind::Commutator,
                            format!(
                                "values.{model}, group {}: [{tn}^{a}, {tn}^{bb}] != i {fname}^({a},{bb},e) {tn}^e at ({row}, {col})",
                                g.name
                            ),
                        )
                    })?;
                }
            }
            Ok(())
        };
        let outcomes: Vec<Result<(), Refusal>> = fields().iter().map(&mut in_field).collect();
        let passes: Vec<bool> = outcomes.iter().map(Result::is_ok).collect();
        if let Err(e) = crate::exact::fields_verdict(&passes) {
            let first = outcomes
                .iter()
                .find_map(|o| o.as_ref().err().map(ToString::to_string))
                .unwrap_or_default();
            return Err(r(
                RefusalKind::FieldsDisagree,
                format!("values.{model}: {e}; the first refusal: {first}"),
            ));
        }
        if let Some(Err(e)) = outcomes.into_iter().find(Result::is_err) {
            return Err(e);
        }
    }
    Ok(record.into_values().collect())
}

/// Checks `[T^a, T^b]_{rc} = i f^{abe} T^e_{rc}` (matrix product, `T(a, row, col)`).
pub fn commutator(
    field: &PrimeField,
    t: &Dense,
    f: &Dense,
) -> Result<(), (usize, usize, usize, usize)> {
    let (na, n) = (t.shape[0], t.shape[1]);
    let i = field.i().unwrap_or(0);
    for a in 0..na {
        for b in 0..na {
            for row in 0..n {
                for col in 0..n {
                    let mut lhs = 0;
                    for k in 0..n {
                        lhs = field.add(lhs, field.mul(t.get(&[a, row, k]), t.get(&[b, k, col])));
                        lhs = field.sub(lhs, field.mul(t.get(&[b, row, k]), t.get(&[a, k, col])));
                    }
                    let mut rhs = 0;
                    for e in 0..na {
                        rhs = field.add(rhs, field.mul(f.get(&[a, b, e]), t.get(&[e, row, col])));
                    }
                    if lhs != field.mul(i, rhs) {
                        return Err((a, b, row, col));
                    }
                }
            }
        }
    }
    Ok(())
}

/// The value of an explicit network in a concrete model (plus embedding):
/// a dense array over its open labels in increasing [`OpenLabel`] order,
/// with `space_of` giving the space of each open label. Parameters must be
/// absent (`None` otherwise); the dimension factor's symbols must be bound.
pub fn evaluate(
    tables: &ConcreteTables,
    decl: &super::canon::Declarations,
    net: &ExplicitNetwork,
    open: &[(OpenLabel, String)],
) -> Option<Dense> {
    let fl = &tables.field;
    let shape: Vec<usize> = open
        .iter()
        .map(|(_, s)| tables.dims.get(s).copied())
        .collect::<Option<_>>()?;
    let mut out = Dense::from_fn(&shape, |_| 0);
    for term in &net.terms {
        if !term.params.is_empty() {
            return None;
        }
        let mut c = qi_image(fl, &term.coef, false).ok()?;
        let mut d = term.dims.number % fl.p();
        for (s, k) in &term.dims.symbols {
            let n = tables
                .dims
                .iter()
                .find(|(space, _)| {
                    decl.spaces
                        .get(*space)
                        .is_some_and(|(dim, _)| *dim == Dim::Symbol(s.clone()))
                })?
                .1;
            d = fl.mul(d, fl.pow(*n as u64 % fl.p(), u64::from(*k)));
        }
        c = fl.mul(c, d);
        // summed labels and their dimensions
        let mut summed: BTreeMap<u32, usize> = BTreeMap::new();
        for f in &term.factors {
            let spaces: Vec<String> = match &f.head {
                Head::Tensor(name) => decl.tensors.get(name)?.0.clone(),
                Head::Delta(s) => vec![s.clone(), decl.spaces.get(s)?.1.clone()],
            };
            for (a, s) in f.args.iter().zip(&spaces) {
                let n = *tables.dims.get(s)?;
                match a {
                    Label::Summed(k) => {
                        // a summed label joins slots of one dimension
                        if summed.insert(*k, n).is_some_and(|m| m != n) {
                            return None;
                        }
                    }
                    Label::Open(o) => {
                        let (_, os) = open.iter().find(|(x, _)| x == o)?;
                        if tables.dims.get(os) != Some(&n) {
                            return None;
                        }
                    }
                }
            }
        }
        let labels: Vec<u32> = summed.keys().copied().collect();
        let sdims: Vec<usize> = labels.iter().map(|k| summed[k]).collect();
        for oi in all_indices(&shape) {
            let mut acc = 0;
            for si in all_indices(&sdims) {
                let mut prod = c;
                for f in &term.factors {
                    let idx: Vec<usize> = f
                        .args
                        .iter()
                        .map(|a| match a {
                            Label::Open(o) => {
                                oi[open
                                    .iter()
                                    .position(|(x, _)| x == o)
                                    .expect("open label listed")]
                            }
                            Label::Summed(k) => {
                                si[labels.iter().position(|x| x == k).expect("summed")]
                            }
                        })
                        .collect();
                    let v = match &f.head {
                        Head::Tensor(name) => tables.plus.get(name)?.get(&idx),
                        Head::Delta(_) => u64::from(idx[0] == idx[1]),
                    };
                    prod = fl.mul(prod, v);
                    if prod == 0 {
                        break;
                    }
                }
                acc = fl.add(acc, prod);
            }
            let k = out.offset(&oi);
            out.data[k] = fl.add(out.data[k], acc);
        }
    }
    Some(out)
}
