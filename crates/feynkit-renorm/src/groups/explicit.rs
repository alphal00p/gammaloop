//! Explicit numeric evaluation of the group heads of the vocabulary over a
//! prime field: `T(a,i,j)`, `f(a,b,c)`, `dsym(a,b,c)`, `epsf(i,j,..)` and `delta`
//! of group (and flavour) labels, in both embeddings of `i`.
//!
//! This is the one home of the numeric group evaluation (the fingerprint
//! engine takes its group tables from here). The tables are those of
//! [`SpecialUnitary`]: generalised Gell-Mann matrices over two in the oracle's
//! order, `f = -2 i Tr([T^a, T^b] T^c)`, `d = 2 Tr(T^a {T^b, T^c})`,
//! `epsf(0, 1, .., N-1) = +1` (labels are 0-based components). Under the
//! conjugate embedding (`i -> -i`, [`ISign::Minus`]) the generators are
//! transposed (`T -> T^T = T^*`), `f` and `d` are real and unchanged.
//!
//! [`GroupEvaluator::vanishes_modulo_group`] decides identities of the group
//! algebra that a symbolic simplifier does not know (`[T^a, T^b] = i f^{abc} T^c`,
//! Fierz identities of `T`, Jacobi identities of `f`, ...): the terms of an
//! expression are collected by their non-group part and the group parts of
//! each collection summed as explicit arrays indexed by the open group labels.

use std::{collections::HashMap, sync::Arc};

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{
    exact::{FieldArray, PrimeField},
    fingerprint::{FingerprintError, ISign, number_image},
    functional::{
        LabelKind, factors, heads, label_factor, label_kind, labels_in, small_integer, terms,
    },
    groups::{GaugeGroup, SpecialUnitary},
};

/// The explicit group tables of a gauge group over a prime field in one
/// embedding of `i`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::ISign, functional::heads, groups::explicit::GroupEvaluator};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let ev = GroupEvaluator::new(model.group(), model.generations(), PrimeField::standard(), ISign::Plus)?;
/// let t = ev.table(heads().t, "G").unwrap();
/// assert_eq!(t.shape(), &[8, 3, 3]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct GroupEvaluator {
    field: PrimeField,
    i: u64,
    generations: usize,
    /// `(model, multiplicity)` of a symbolic multiplicity: a summed flavour label refuses
    symbolic: Option<(String, String)>,
    dims: HashMap<String, (usize, usize)>,
    tables: HashMap<(Symbol, String), Arc<FieldArray>>,
}

impl GroupEvaluator {
    /// The tables of every non-abelian factor of `group` (`generations`: the
    /// dimension of flavour labels).
    ///
    /// # Examples
    ///
    /// See [`GroupEvaluator`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::ISign, functional::heads, groups::explicit::GroupEvaluator};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = PrimeField::standard();
    /// let plus = GroupEvaluator::new(model.group(), 1, f.clone(), ISign::Plus)?;
    /// let minus = GroupEvaluator::new(model.group(), 1, f.clone(), ISign::Minus)?;
    /// // the conjugate embedding transposes the generators
    /// let (tp, tm) = (plus.table(heads().t, "W").unwrap(), minus.table(heads().t, "W").unwrap());
    /// assert_eq!(tp.get(&[1, 0, 1]), tm.get(&[1, 1, 0]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(
        group: &GaugeGroup,
        generations: usize,
        field: PrimeField,
        i_sign: ISign,
    ) -> Result<Self, FingerprintError> {
        let h = heads();
        let root = field.i()?;
        let i = match i_sign {
            ISign::Plus => root,
            ISign::Minus => field.neg(root),
        };
        let mut dims = HashMap::new();
        let mut tables = HashMap::new();
        for factor in group.factors() {
            dims.insert(factor.name().to_owned(), (factor.n(), factor.dim_adjoint()));
            if factor.is_abelian() {
                continue;
            }
            let su = SpecialUnitary::new(factor.n());
            let mut t = su.generators(&field).map_err(FingerprintError::Exact)?;
            if i_sign == ISign::Minus {
                let shape = t.shape().to_vec();
                t = FieldArray::from_fn(&shape, |x| t.get(&[x[0], x[2], x[1]]));
            }
            let name = factor.name().to_owned();
            tables.insert((h.t, name.clone()), Arc::new(t));
            tables.insert(
                (h.f, name.clone()),
                Arc::new(
                    su.structure_constants(&field)
                        .map_err(FingerprintError::Exact)?,
                ),
            );
            tables.insert(
                (h.dsym, name.clone()),
                Arc::new(su.d_tensor(&field).map_err(FingerprintError::Exact)?),
            );
            tables.insert((h.epsf, name), Arc::new(su.levi_civita(&field)));
        }
        Ok(Self {
            field,
            i,
            generations,
            symbolic: None,
            dims,
            tables,
        })
    }

    /// The evaluator of a model: its group, the dimension of its flavour
    /// labels ([`crate::spec::Model::generations`]) and, for a symbolic
    /// multiplicity, the guard of summed flavour labels ([`Self::summed_dim`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::{FingerprintError, ISign}, functional::{heads, label}};
    /// use feynkit_renorm::groups::explicit::GroupEvaluator;
    /// use feynkit_renorm::spec::{Model, SamplingSize};
    ///
    /// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 4, margin: 0 })?;
    /// let ev = GroupEvaluator::for_model(&model, PrimeField::standard(), ISign::Plus)?;
    /// let a = label(&Space::Flavour { dim: 4 }, 0);
    /// let closed = heads().delta.call((&a, &a));
    /// assert!(matches!(ev.evaluate(&closed, &[]), Err(FingerprintError::NumericFlavourTrace(_))));
    /// assert_eq!(ev.evaluate(&closed, &[a.clone()])?.shape(), &[4]); // open: an array, not a trace
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn for_model(
        model: &crate::spec::Model,
        field: PrimeField,
        i_sign: ISign,
    ) -> Result<Self, FingerprintError> {
        let mut ev = Self::new(model.group(), model.generations(), field, i_sign)?;
        ev.symbolic = model
            .multiplicity()
            .symbol()
            .map(|s| (model.name().to_owned(), s.to_owned()));
        Ok(ev)
    }

    /// The dimension of a label that is summed: as [`Self::label_dim`], but a
    /// flavour label of a symbolic multiplicity is refused (the group heads
    /// carry no flavour matrix, so a summed flavour label closes a cycle of
    /// deltas: the multiplicity, never the sampling size).
    ///
    /// # Errors
    ///
    /// [`FingerprintError::NumericFlavourTrace`]; as [`Self::label_dim`].
    pub fn summed_dim(&self, label: AtomView) -> Result<usize, FingerprintError> {
        if label_kind(label) == Some(LabelKind::Flavour)
            && let Some((model, multiplicity)) = &self.symbolic
        {
            return Err(FingerprintError::NumericFlavourTrace(
                crate::spec::NumericFlavourTrace {
                    model: model.clone(),
                    multiplicity: multiplicity.clone(),
                    site: "groups::explicit (summed flavour label)".into(),
                    what: format!("the sum over {label}"),
                },
            ));
        }
        self.label_dim(label)
    }

    /// The prime field of the tables.
    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    /// The image of `i` in this embedding.
    pub fn i(&self) -> u64 {
        self.i
    }

    /// The table of a group head (`T`, `f`, `dsym`, `epsf`) of a non-abelian factor.
    ///
    /// # Examples
    ///
    /// See [`GroupEvaluator`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::ISign, functional::heads, groups::explicit::GroupEvaluator};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let ev = GroupEvaluator::new(model.group(), 1, PrimeField::standard(), ISign::Plus)?;
    /// assert!(ev.table(heads().f, "B").is_none()); // abelian
    /// assert_eq!(ev.table(heads().epsf, "W").unwrap().get(&[0, 1]), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn table(&self, head: Symbol, factor: &str) -> Option<Arc<FieldArray>> {
        self.tables.get(&(head, factor.to_owned())).cloned()
    }

    /// The component dimension of a group or flavour label.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::ISign, functional::label, groups::explicit::GroupEvaluator};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let ev = GroupEvaluator::new(model.group(), 1, PrimeField::standard(), ISign::Plus)?;
    /// let a = label(&Space::Adjoint { factor: "G".into(), dim: 8 }, 0);
    /// assert_eq!(ev.label_dim(a.as_view())?, 8);
    /// assert!(ev.label_dim(label(&Space::Lorentz, 0).as_view()).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn label_dim(&self, label: AtomView) -> Result<usize, FingerprintError> {
        let kind = label_kind(label).ok_or_else(|| FingerprintError::Head(label.to_string()))?;
        match kind {
            LabelKind::Flavour => Ok(self.generations),
            LabelKind::Adjoint | LabelKind::Fundamental => {
                let factor = label_factor(label).unwrap_or_default();
                let (n, a) = self
                    .dims
                    .get(&factor)
                    .copied()
                    .ok_or_else(|| FingerprintError::Head(label.to_string()))?;
                Ok(if kind == LabelKind::Adjoint { a } else { n })
            }
            LabelKind::Lorentz | LabelKind::Spinor => Err(FingerprintError::Head(format!(
                "the group evaluator does not evaluate {label}"
            ))),
        }
    }

    fn head_array(&self, view: AtomView) -> Result<(Arc<FieldArray>, Vec<Atom>), FingerprintError> {
        let h = heads();
        let AtomView::Fun(fun) = view else {
            return Err(FingerprintError::Head(view.to_string()));
        };
        let args: Vec<Atom> = fun.iter().map(|a| a.to_owned()).collect();
        let s = fun.get_symbol();
        let first = args
            .first()
            .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
        if s == h.delta {
            let n = self.label_dim(first.as_view())?;
            return Ok((
                Arc::new(FieldArray::from_fn(&[n, n], |x| u64::from(x[0] == x[1]))),
                args,
            ));
        }
        let factor = label_factor(first.as_view())
            .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
        let table = self
            .table(s, &factor)
            .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
        Ok((table, args))
    }

    fn number(&self, view: AtomView) -> Result<u64, FingerprintError> {
        number_image(&self.field, self.i, view)
    }

    /// The explicit array of a product term of group heads and numbers, indexed
    /// by `open_labels` (in that order); every other label must be contracted
    /// within the term. Sums are refused: evaluate term by term.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::ISign, functional::{heads, label}, groups::explicit::GroupEvaluator};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = PrimeField::standard();
    /// let ev = GroupEvaluator::new(model.group(), 1, f.clone(), ISign::Plus)?;
    /// let (a, b) = (label(&Space::Adjoint { factor: "G".into(), dim: 8 }, 0), label(&Space::Adjoint { factor: "G".into(), dim: 8 }, 1));
    /// let (i, j) = (label(&Space::Fundamental { factor: "G".into(), dim: 3 }, 0), label(&Space::Fundamental { factor: "G".into(), dim: 3 }, 1));
    /// let h = heads();
    /// // Tr(T^a T^b) = delta^{ab} / 2
    /// let tr = ev.evaluate(&(h.t.call((&a, &i, &j)) * h.t.call((&b, &j, &i))), &[a.clone(), b.clone()])?;
    /// assert_eq!((tr.get(&[3, 3]), tr.get(&[3, 4])), (f.inv(2)?, 0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn evaluate(
        &self,
        term: &Atom,
        open_labels: &[Atom],
    ) -> Result<FieldArray, FingerprintError> {
        let f = &self.field;
        let mut scalar = 1u64;
        let mut arrays: Vec<(Arc<FieldArray>, Vec<Atom>)> = Vec::new();
        if let AtomView::Add(_) = term.as_view() {
            return Err(FingerprintError::Head(format!("a sum: {term}")));
        }
        for fa in factors(term.as_view()) {
            match fa {
                AtomView::Num(_) => scalar = f.mul(scalar, self.number(fa)?),
                AtomView::Fun(_) => arrays.push(self.head_array(fa)?),
                AtomView::Pow(pow) => {
                    let (base, exp) = pow.get_base_exp();
                    let k = small_integer(exp)
                        .and_then(|k| usize::try_from(k).ok())
                        .ok_or_else(|| FingerprintError::Head(fa.to_string()))?;
                    let item = self.head_array(base)?;
                    for _ in 0..k {
                        arrays.push(item.clone());
                    }
                }
                _ => return Err(FingerprintError::Head(fa.to_string())),
            }
        }
        // labels: id per distinct atom
        let mut ids: Vec<Atom> = Vec::new();
        let mut id = |a: &Atom| -> usize {
            match ids.iter().position(|x| x == a) {
                Some(k) => k,
                None => {
                    ids.push(a.clone());
                    ids.len() - 1
                }
            }
        };
        let operands: Vec<(Arc<FieldArray>, Vec<usize>)> = arrays
            .iter()
            .map(|(arr, labels)| (arr.clone(), labels.iter().map(&mut id).collect()))
            .collect();
        let open: Vec<usize> = open_labels.iter().map(&mut id).collect();
        let mut dims = Vec::with_capacity(ids.len());
        for (k, a) in ids.iter().enumerate() {
            dims.push(if open.contains(&k) {
                self.label_dim(a.as_view())?
            } else {
                self.summed_dim(a.as_view())?
            });
        }
        let out_shape: Vec<usize> = open.iter().map(|&l| dims[l]).collect();
        // direct summation over every label assignment (group arrays are small)
        let summed: Vec<usize> = (0..ids.len()).filter(|l| !open.contains(l)).collect();
        let mut result = FieldArray::zeros(&out_shape);
        let mut value = vec![0usize; ids.len()];
        let out_total: usize = out_shape.iter().product();
        let sum_total: usize = summed.iter().map(|&l| dims[l]).product();
        for o in 0..out_total {
            let mut rem = o;
            for (pos, &l) in open.iter().enumerate().rev() {
                value[l] = rem % out_shape[pos];
                rem /= out_shape[pos];
            }
            let mut acc = 0u64;
            for s in 0..sum_total {
                let mut rem = s;
                for &l in summed.iter().rev() {
                    value[l] = rem % dims[l];
                    rem /= dims[l];
                }
                let mut prod = 1u64;
                for (arr, labels) in &operands {
                    let index: Vec<usize> = labels.iter().map(|&l| value[l]).collect();
                    prod = f.mul(prod, arr.get(&index));
                    if prod == 0 {
                        break;
                    }
                }
                acc = f.add(acc, prod);
            }
            let index: Vec<usize> = {
                let mut rem = o;
                let mut ix = vec![0; out_shape.len()];
                for pos in (0..out_shape.len()).rev() {
                    ix[pos] = rem % out_shape[pos];
                    rem /= out_shape[pos];
                }
                ix
            };
            result.set(&index, f.mul(acc, scalar));
        }
        Ok(result)
    }

    /// As [`Self::evaluate`] (the same array), but contracted pairwise: the
    /// factors are multiplied in one at a time (greedily, the one that keeps
    /// the fewest labels first) and a label is summed as soon as no later
    /// factor and no open label needs it. The cost is the largest product of
    /// label dimensions of one step, not of all labels of the term (a product
    /// of three `f` with six summed adjoint labels: `8^5` instead of `8^9`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::ISign, functional::{heads, label}, groups::explicit::GroupEvaluator};
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let ev = GroupEvaluator::new(model.group(), 1, PrimeField::standard(), ISign::Plus)?;
    /// let adj = |n| label(&Space::Adjoint { factor: "G".into(), dim: 8 }, n);
    /// let h = heads();
    /// // f^{acd} f^{bde} f^{cef} (a Jacobi-type contraction), open a, b
    /// let t = h.f.call((&adj(0), &adj(2), &adj(3))) * h.f.call((&adj(1), &adj(3), &adj(4)))
    ///     * h.f.call((&adj(2), &adj(4), &adj(5))) * h.dsym.call((&adj(5), &adj(6), &adj(6)));
    /// let open = [adj(0), adj(1)];
    /// assert_eq!(ev.evaluate_contracted(&t, &open)?, ev.evaluate(&t, &open)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate`].
    pub fn evaluate_contracted(
        &self,
        term: &Atom,
        open_labels: &[Atom],
    ) -> Result<FieldArray, FingerprintError> {
        let (shape, sparse) = self.evaluate_sparse(term, open_labels)?;
        let mut result = FieldArray::zeros(&shape);
        for (ix, v) in sparse {
            result.set(&ix, v);
        }
        Ok(result)
    }

    /// As [`Self::evaluate_contracted`], the result as its shape and its
    /// non-zero entries (by the values of the open labels, in their order).
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate`].
    pub fn evaluate_sparse(
        &self,
        term: &Atom,
        open_labels: &[Atom],
    ) -> Result<SparseArray, FingerprintError> {
        self.evaluate_sparse_limited(term, open_labels, usize::MAX)
    }

    /// As [`Self::evaluate_sparse`], refused by name
    /// ([`FingerprintError::TooLarge`]) when an intermediate tensor or the
    /// result would hold more than `max_entries` entries: the result's size is
    /// tested before it is expanded, and an intermediate's while it grows
    /// (after each entry of the current tensor), so that the memory stays
    /// within the limit and one entry's products.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate`]; [`FingerprintError::TooLarge`].
    pub fn evaluate_sparse_limited(
        &self,
        term: &Atom,
        open_labels: &[Atom],
        max_entries: usize,
    ) -> Result<SparseArray, FingerprintError> {
        let too_large = |what: &'static str, size: usize| FingerprintError::TooLarge {
            what,
            size,
            limit: max_entries,
        };
        let f = &self.field;
        let mut scalar = 1u64;
        let mut arrays: Vec<(Arc<FieldArray>, Vec<Atom>)> = Vec::new();
        if let AtomView::Add(_) = term.as_view() {
            return Err(FingerprintError::Head(format!("a sum: {term}")));
        }
        for fa in factors(term.as_view()) {
            match fa {
                AtomView::Num(_) => scalar = f.mul(scalar, self.number(fa)?),
                AtomView::Fun(_) => arrays.push(self.head_array(fa)?),
                AtomView::Pow(pow) => {
                    let (base, exp) = pow.get_base_exp();
                    let k = small_integer(exp)
                        .and_then(|k| usize::try_from(k).ok())
                        .ok_or_else(|| FingerprintError::Head(fa.to_string()))?;
                    let item = self.head_array(base)?;
                    for _ in 0..k {
                        arrays.push(item.clone());
                    }
                }
                _ => return Err(FingerprintError::Head(fa.to_string())),
            }
        }
        let mut ids: Vec<Atom> = Vec::new();
        let mut id = |a: &Atom| -> usize {
            match ids.iter().position(|x| x == a) {
                Some(k) => k,
                None => {
                    ids.push(a.clone());
                    ids.len() - 1
                }
            }
        };
        let mut pending: Vec<(Arc<FieldArray>, Vec<usize>)> = arrays
            .iter()
            .map(|(arr, labels)| (arr.clone(), labels.iter().map(&mut id).collect()))
            .collect();
        let open: Vec<usize> = open_labels.iter().map(&mut id).collect();
        let mut dims = Vec::with_capacity(ids.len());
        for (k, a) in ids.iter().enumerate() {
            dims.push(if open.contains(&k) {
                self.label_dim(a.as_view())?
            } else {
                self.summed_dim(a.as_view())?
            });
        }
        // the current tensor, sparse: distinct labels, the non-zero entries by
        // the values of those labels (group tables are sparse: `f` has 54 of 512)
        let mut cur_labels: Vec<usize> = Vec::new();
        let mut cur: HashMap<Vec<usize>, u64> = HashMap::new();
        if scalar != 0 {
            cur.insert(Vec::new(), scalar);
        }
        while !pending.is_empty() {
            let union_of = |labels: &[usize]| -> Vec<usize> {
                let mut u = cur_labels.clone();
                for l in labels {
                    if !u.contains(l) {
                        u.push(*l);
                    }
                }
                u
            };
            let size = |u: &[usize]| u.iter().map(|&l| dims[l]).product::<usize>();
            let next = (0..pending.len())
                .min_by_key(|&k| size(&union_of(&pending[k].1)))
                .unwrap_or(0);
            let (arr, labels) = pending.swap_remove(next);
            let union = union_of(&labels);
            let keep: Vec<usize> = union
                .iter()
                .copied()
                .filter(|l| open.contains(l) || pending.iter().any(|(_, ls)| ls.contains(l)))
                .collect();
            // the operand's distinct labels and its non-zero entries (a repeated
            // label: the diagonal only)
            let mut own: Vec<usize> = Vec::new();
            for l in &labels {
                if !own.contains(l) {
                    own.push(*l);
                }
            }
            let shared: Vec<usize> = own
                .iter()
                .copied()
                .filter(|l| cur_labels.contains(l))
                .collect();
            let shape = arr.shape().to_vec();
            let mut by_shared: HashMap<Vec<usize>, Vec<(Vec<usize>, u64)>> = HashMap::new();
            let n: usize = shape.iter().product();
            let mut index = vec![0usize; shape.len()];
            'entries: for k in 0..n {
                let mut rem = k;
                for pos in (0..shape.len()).rev() {
                    index[pos] = rem % shape[pos];
                    rem /= shape[pos];
                }
                let y = arr.get(&index);
                if y == 0 {
                    continue;
                }
                let mut vals = vec![usize::MAX; own.len()];
                for (pos, l) in labels.iter().enumerate() {
                    let o = own.iter().position(|x| x == l).unwrap_or(0);
                    if vals[o] != usize::MAX && vals[o] != index[pos] {
                        continue 'entries;
                    }
                    vals[o] = index[pos];
                }
                let key: Vec<usize> = shared
                    .iter()
                    .map(|l| vals[own.iter().position(|x| x == l).unwrap_or(0)])
                    .collect();
                by_shared.entry(key).or_default().push((vals, y));
            }
            let mut value = vec![0usize; ids.len()];
            let mut out: HashMap<Vec<usize>, u64> = HashMap::new();
            for (cv, x) in &cur {
                for (pos, &l) in cur_labels.iter().enumerate() {
                    value[l] = cv[pos];
                }
                let key: Vec<usize> = shared.iter().map(|&l| value[l]).collect();
                let Some(matches) = by_shared.get(&key) else {
                    continue;
                };
                for (vals, y) in matches {
                    for (pos, &l) in own.iter().enumerate() {
                        value[l] = vals[pos];
                    }
                    let ok: Vec<usize> = keep.iter().map(|&l| value[l]).collect();
                    let e = out.entry(ok).or_insert(0);
                    *e = f.add(*e, f.mul(*x, *y));
                }
                if out.len() > max_entries {
                    return Err(too_large("entries of an intermediate tensor", out.len()));
                }
            }
            out.retain(|_, v| *v != 0);
            cur_labels = keep;
            cur = out;
        }
        // the result over the open labels (an open label no factor carries:
        // constant along it)
        let mut sparse: HashMap<Vec<usize>, u64> = HashMap::new();
        let free: Vec<usize> = (0..open.len())
            .filter(|&pos| !cur_labels.contains(&open[pos]))
            .collect();
        let free_total: usize = free.iter().map(|&pos| dims[open[pos]]).product();
        let total = cur.len().saturating_mul(free_total);
        if total > max_entries {
            return Err(too_large("entries of the result", total));
        }
        let mut value = vec![0usize; ids.len()];
        for (cv, x) in &cur {
            for (pos, &l) in cur_labels.iter().enumerate() {
                value[l] = cv[pos];
            }
            for k in 0..free_total {
                let mut rem = k;
                for &pos in free.iter().rev() {
                    value[open[pos]] = rem % dims[open[pos]];
                    rem /= dims[open[pos]];
                }
                sparse.insert(open.iter().map(|&l| value[l]).collect(), *x);
            }
        }
        let out_shape: Vec<usize> = open.iter().map(|&l| dims[l]).collect();
        Ok((out_shape, sparse))
    }

    /// True if an expression vanishes once its group tensors are evaluated: the
    /// terms are collected by their non-group part (every factor that is not a
    /// number or a group head, compared as canonical text within this process)
    /// and the group parts of each collection summed as explicit arrays indexed
    /// by `open_labels` (e.g. the group slots of the legs of a vertex function).
    ///
    /// Contract (as in the Python oracle, where the callers pass the group
    /// slots of the legs): every group label that the non-group part of a term
    /// also carries must be open. A term whose group part sums a label that also
    /// occurs in its non-group part is refused
    /// ([`FingerprintError::SharedGroupLabel`]): summing it over the group part
    /// alone would give a false zero (e.g. `f^{abc} G^a G^b dG^c` with no open
    /// label). The non-group parts are compared as canonical text, so they
    /// must be canonical (dummy labels canonicalised, e.g. with Symbolica's
    /// `canonize_tensors`) for an identity between terms whose dummies are
    /// named differently to be seen; otherwise the answer is `false` (safe).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::ISign, functional::{heads, label}, groups::explicit::GroupEvaluator};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let ev = GroupEvaluator::new(model.group(), 1, PrimeField::standard(), ISign::Plus)?;
    /// let adj = |n| label(&Space::Adjoint { factor: "G".into(), dim: 8 }, n);
    /// let fund = |n| label(&Space::Fundamental { factor: "G".into(), dim: 3 }, n);
    /// let h = heads();
    /// let (a, b, c, i, j, k) = (adj(0), adj(1), adj(2), fund(0), fund(1), fund(2));
    /// // [T^a, T^b] - i f^{abc} T^c = 0
    /// let e = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j)) - h.t.call((&b, &i, &k)) * h.t.call((&a, &k, &j))
    ///     - Atom::i() * h.f.call((&a, &b, &c)) * h.t.call((&c, &i, &j));
    /// assert!(ev.vanishes_modulo_group(&e, &[a.clone(), b.clone(), i.clone(), j.clone()])?);
    /// assert!(!ev.vanishes_modulo_group(&(h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j))), &[a.clone(), b.clone(), i, j])?);
    /// // a summed group label that a non-group factor also carries is refused
    /// let (x, mu) = (symbolica::symbol!("explicit_doc_x"), label(&Space::Lorentz, 0));
    /// let shared = h.f.call((&a, &b, &c)) * x.call((&c, &mu));
    /// assert!(ev.vanishes_modulo_group(&shared, &[a.clone(), b.clone()]).is_err());
    /// assert!(!ev.vanishes_modulo_group(&shared, &[a, b, c])?); // f^{abc} is not zero
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn vanishes_modulo_group(
        &self,
        expr: &Atom,
        open_labels: &[Atom],
    ) -> Result<bool, FingerprintError> {
        // The zero test of a symbolic model's evaluator on a producing field is refused
        if let Some((model, _)) = &self.symbolic {
            crate::exact::ZeroFields::check_field(&self.field, model, true)?;
        }
        let split = split_modulo_group(expr, open_labels)?;
        self.vanishes_split(&split, &mut GroupMemo::default())
    }

    /// [`Self::vanishes_modulo_group`] on a value split once ([`split_modulo_group`]:
    /// the split carries its open labels), with the arrays of the group products taken
    /// from (and added to) `memo`. A memo is BOUND to the first evaluator that uses it
    /// (its prime, its image of `i`, its generations and its group's dimensions) and
    /// refused for any other: no caller can reuse one memo across fields. The same
    /// decision: each term's array is its group product's array times the image of
    /// its number, summed per key of the non-group factors; zero only if every sum is
    /// zero.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::ISign, functional::{heads, label}, groups::explicit::{GroupEvaluator, GroupMemo, split_modulo_group}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let ev = GroupEvaluator::new(model.group(), 1, PrimeField::standard(), ISign::Plus)?;
    /// let adj = |n| label(&Space::Adjoint { factor: "G".into(), dim: 8 }, n);
    /// let fund = |n| label(&Space::Fundamental { factor: "G".into(), dim: 3 }, n);
    /// let h = heads();
    /// let (a, b, c, i, j, k) = (adj(0), adj(1), adj(2), fund(0), fund(1), fund(2));
    /// let open = [a.clone(), b.clone(), i.clone(), j.clone()];
    /// let e = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j)) - h.t.call((&b, &i, &k)) * h.t.call((&a, &k, &j))
    ///     - Atom::i() * h.f.call((&a, &b, &c)) * h.t.call((&c, &i, &j));
    /// let mut memo = GroupMemo::default();
    /// assert!(ev.vanishes_split(&split_modulo_group(&e, &open)?, &mut memo)?);
    /// assert!(memo.len() > 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Self::vanishes_modulo_group`]: the evaluation of a product, the image of a number;
    /// a memo bound to another evaluator.
    pub fn vanishes_split(
        &self,
        split: &GroupSplit,
        memo: &mut GroupMemo,
    ) -> Result<bool, FingerprintError> {
        // The zero test of a symbolic model's evaluator on a producing field is refused
        if let Some((model, _)) = &self.symbolic {
            crate::exact::ZeroFields::check_field(&self.field, model, true)?;
        }
        let f = &self.field;
        let owner = self.memo_owner();
        match &memo.owner {
            None => memo.owner = Some(owner),
            Some(o) if *o == owner => {}
            Some(o) => {
                return Err(FingerprintError::Head(format!(
                    "a group memo bound to another evaluator (prime {}, i {}) used with prime {}, i {}",
                    o.0, o.1, owner.0, owner.1
                )));
            }
        }
        let open_labels = &split.open_labels;
        let open_key = &split.open_key;
        let mut zero = true;
        for (_, terms) in &split.collections {
            let mut acc: Option<FieldArray> = None;
            for (product, text, number) in terms {
                let key = (text.clone(), open_key.clone());
                let array = match memo.arrays.get(&key) {
                    Some(a) => a.clone(),
                    None => {
                        let a = Arc::new(self.evaluate(product, open_labels)?);
                        memo.insert(key, a.clone());
                        a
                    }
                };
                let c = number_image(f, self.i, number.as_view())?;
                let scaled = FieldArray::from_data(
                    array.shape(),
                    array.data().iter().map(|x| f.mul(*x, c)).collect(),
                )
                .map_err(FingerprintError::Exact)?;
                acc = Some(match acc {
                    None => scaled,
                    Some(a) => a.zip_with(&scaled, |x, y| f.add(x, y))?,
                });
            }
            zero &= acc.is_none_or(|a| a.is_zero());
        }
        Ok(zero)
    }

    /// What binds a [`GroupMemo`] to this evaluator.
    fn memo_owner(&self) -> MemoOwner {
        let mut dims: Vec<(String, usize, usize)> = self
            .dims
            .iter()
            .map(|(k, (n, a))| (k.clone(), *n, *a))
            .collect();
        dims.sort();
        (self.field.p(), self.i, self.generations, dims)
    }
}

/// The evaluator a [`GroupMemo`] is bound to: prime, image of `i`, generations, the group's
/// dimensions (factor, `n`, adjoint dimension).
type MemoOwner = (u64, u64, usize, Vec<(String, usize, usize)>);

/// A value split ONCE for the group-zero decision ([`GroupEvaluator::vanishes_split`]): per key of
/// its non-group factors (in the order of first appearance), its terms as (the group product
/// without the number, the product's canonical text, the number). The expansion, the split and the
/// check of summed group labels do not depend on the field: a decision in several fields does them
/// once (their cost).
#[derive(Clone, Debug)]
pub struct GroupSplit {
    collections: Collections,
    /// The open group labels the split was made (and checked) with.
    open_labels: Vec<Atom>,
    /// Their canonical texts, joined (a memo key's second half).
    open_key: String,
}

/// Per key of the non-group factors: the terms as (group product, its canonical
/// text, the number).
type Collections = Vec<(String, Vec<(Atom, String, Atom)>)>;

impl GroupSplit {
    /// The number of terms.
    pub fn terms(&self) -> usize {
        self.collections.iter().map(|(_, t)| t.len()).sum()
    }
}

/// [`GroupSplit`] of `expr` with the open group labels `open_labels`.
///
/// # Examples
///
/// See [`GroupEvaluator::vanishes_split`].
///
/// # Errors
///
/// [`FingerprintError::SharedGroupLabel`]: a group label summed in a term that a
/// non-group factor of the term also carries (summing it over the group part alone
/// would give a false zero).
pub fn split_modulo_group(
    expr: &Atom,
    open_labels: &[Atom],
) -> Result<GroupSplit, FingerprintError> {
    let expanded = expr.expand();
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut collections: Collections = Vec::new();
    for t in terms(&expanded) {
        let mut group: Vec<AtomView> = Vec::new();
        let mut numbers: Vec<AtomView> = Vec::new();
        let mut rest: Vec<AtomView> = Vec::new();
        for fa in factors(t) {
            if matches!(fa, AtomView::Num(_)) {
                numbers.push(fa);
            } else if is_group_factor(fa) {
                group.push(fa);
            } else {
                rest.push(fa);
            }
        }
        // a group label summed here (not open) must not occur in the non-group part:
        // summing it over the group part alone would give a false zero
        let outside: Vec<Atom> = rest.iter().flat_map(|r| labels_in(*r)).collect();
        for g in &group {
            for l in labels_in(*g) {
                if !open_labels.contains(&l) && outside.contains(&l) {
                    return Err(FingerprintError::SharedGroupLabel {
                        label: l.to_string(),
                        term: t.to_string(),
                    });
                }
            }
        }
        let key = Atom::mul_many(rest).to_canonical_string();
        let product = if group.is_empty() {
            Atom::num(1)
        } else {
            Atom::mul_many(group)
        };
        let text = product.to_canonical_string();
        let number = if numbers.is_empty() {
            Atom::num(1)
        } else {
            Atom::mul_many(numbers)
        };
        let k = match index.get(&key) {
            Some(&k) => k,
            None => {
                index.insert(key.clone(), collections.len());
                collections.push((key, Vec::new()));
                collections.len() - 1
            }
        };
        collections[k].1.push((product, text, number));
    }
    let open_key = open_labels
        .iter()
        .map(|l| l.to_canonical_string())
        .collect::<Vec<_>>()
        .join(",");
    Ok(GroupSplit {
        collections,
        open_labels: open_labels.to_vec(),
        open_key,
    })
}

/// The memo of [`GroupEvaluator::vanishes_split`] for ONE evaluator: per (group
/// product, open labels) its array. Bounded: when it would hold more than
/// [`GROUP_MEMO_LIMIT`] entries it is emptied first (a memo changes no value).
#[derive(Clone, Debug, Default)]
pub struct GroupMemo {
    arrays: HashMap<(String, String), Arc<FieldArray>>,
    entries: usize,
    /// The evaluator it is bound to (on first use).
    owner: Option<MemoOwner>,
}

/// The largest number of field elements a [`GroupMemo`] holds (8 Mi: 64 MiB).
pub const GROUP_MEMO_LIMIT: usize = 8 << 20;

impl GroupMemo {
    /// The number of arrays held.
    pub fn len(&self) -> usize {
        self.arrays.len()
    }

    /// True when it holds no array.
    pub fn is_empty(&self) -> bool {
        self.arrays.is_empty()
    }

    fn insert(&mut self, key: (String, String), array: Arc<FieldArray>) {
        self.insert_bounded(key, array, GROUP_MEMO_LIMIT);
    }

    /// [`Self::insert`] under the bound `limit`: an array larger than the bound is not
    /// kept; otherwise the memo is emptied first when it would exceed the bound.
    fn insert_bounded(&mut self, key: (String, String), array: Arc<FieldArray>, limit: usize) {
        let n = array.data().len();
        if n > limit {
            return;
        }
        if self.entries.saturating_add(n) > limit {
            self.arrays.clear();
            self.entries = 0;
        }
        self.entries = self.entries.saturating_add(n);
        self.arrays.insert(key, array);
    }
}

/// A sparse array: its shape and its non-zero entries by index.
pub type SparseArray = (Vec<usize>, HashMap<Vec<usize>, u64>);

/// A head (or power of a head) all of whose labels are adjoint or fundamental group labels.
fn is_group_factor(view: AtomView) -> bool {
    let base = match view {
        AtomView::Pow(pow) => pow.get_base_exp().0,
        other => other,
    };
    if !matches!(base, AtomView::Fun(_)) || label_kind(base).is_some() {
        return false;
    }
    let labels = labels_in(base);
    !labels.is_empty()
        && labels.iter().all(|l| {
            matches!(
                label_kind(l.as_view()),
                Some(LabelKind::Adjoint | LabelKind::Fundamental)
            )
        })
}

#[cfg(test)]
mod memo_bound {
    //! The memo's bound.
    use super::*;

    #[test]
    fn an_array_above_the_bound_is_not_kept_and_the_memo_empties_before_exceeding_it() {
        let a = |n: usize| Arc::new(FieldArray::zeros(&[n]));
        let k = |s: &str| (s.to_owned(), String::new());
        let mut m = GroupMemo::default();
        m.insert_bounded(k("big"), a(5), 4);
        assert!(m.is_empty(), "an array above the bound is not kept");
        m.insert_bounded(k("x"), a(3), 4);
        m.insert_bounded(k("y"), a(2), 4);
        assert_eq!(
            (m.len(), m.entries),
            (1, 2),
            "emptied before exceeding the bound"
        );
    }
}
