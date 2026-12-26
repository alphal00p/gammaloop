//! The written files of a class evaluated COMPONENT BY COMPONENT in one prime field: a network's value on every
//! component of the class's open labels, and an invariant `B_j (x) F` (basis element times flavour factor) on the
//! same components. The read-back checks compare the two sides of an identity on them: the numeric flavour check
//! ([`super::verify::verify_flavour`]) and the check of the contraction (`gammaloop-contract-networks check`).
//! Nothing here uses the producer's projection or walk.

use std::collections::BTreeMap;
use std::sync::Arc;

use super::build::{NetModel, NetRefusal, refuse};
use super::contract::{Arr, contract};
use super::formats::{Basis, ClassBasisLine, LabelRef, NetTerm};
use super::project::{ClassProjector, Emb, FieldCtx};
use super::verify::{elements_with_plant, identity, label_of};
use crate::exact::PrimeField;
use crate::flavour_words::FlavourFactor;
use crate::index_model::values::qi_image;
use crate::index_model::{Label, OpenLabel, Qi};

/// A class of a concrete model with numbers for every dimension and table, in one field.
pub struct Components<'p> {
    proj: &'p ClassProjector<'p>,
    field: PrimeField,
    tables: Arc<FieldCtx>,
    embs: Vec<Emb>,
    numeric: String,
    bound: BTreeMap<String, u64>,
    /// The open labels, (leg, slot) order, with their dimensions.
    open: Vec<Label>,
    shape: Vec<usize>,
    /// The axes of `open` that are generation labels (the class's chain starts, then its chain ends) and the others.
    flavour_axes: Vec<usize>,
    gauge_axes: Vec<usize>,
    n_starts: usize,
    /// Per embedding, per basis element: its components on the gauge axes.
    elements: Vec<Vec<Arr>>,
    parsed: BTreeMap<String, FlavourFactor>,
}

impl<'p> Components<'p> {
    /// The class of `line` under the concrete model `numeric` of `m`, whose projector `proj` is; `plant`: a planted
    /// sign in one basis element (tests of the check). Refused `written_flavour` when the basis under `numeric` is not
    /// the written one or a dimension is missing.
    pub fn new(
        m: &NetModel,
        proj: &'p ClassProjector<'p>,
        line: &ClassBasisLine,
        numeric: &str,
        field: &PrimeField,
        plant: Option<usize>,
    ) -> Result<Self, NetRefusal> {
        let ctx = format!("class {}", line.class);
        let basis: &Basis = line.basis.as_ref().ok_or_else(|| refuse("written_basis", &ctx, "no basis"))?;
        if proj.basis.sha256 != basis.sha256 {
            return Err(refuse(
                "written_flavour",
                &ctx,
                format!("the basis under {numeric} is not the written one (the gauge tables differ)"),
            ));
        }
        let tables = proj.tables(field)?;
        let bound: BTreeMap<String, u64> = m
            .block()
            .values
            .as_ref()
            .and_then(|v| v.get(numeric))
            .map(|cv| cv.dimensions.clone())
            .unwrap_or_default();
        let (mut open, mut shape) = (Vec::new(), Vec::new());
        for l in &line.legs {
            for (s, info) in l.slots.iter().enumerate() {
                open.push(Label::Open(OpenLabel { leg: l.leg, slot: s as u32 }));
                shape.push(*tables.dims.get(&info.space).ok_or_else(|| {
                    refuse("written_flavour", &ctx, format!("space {} without dimension under {numeric}", info.space))
                })?);
            }
        }
        let axis = |o: &OpenLabel| open.iter().position(|l| *l == Label::Open(*o)).expect("a class label");
        let (flavour_axes, n_starts): (Vec<usize>, usize) = match proj.flavour.as_ref() {
            Some(fc) => (fc.starts.iter().chain(&fc.ends).map(|(o, _)| axis(o)).collect(), fc.starts.len()),
            None => (Vec::new(), 0),
        };
        let gauge_axes: Vec<usize> = (0..open.len()).filter(|k| !flavour_axes.contains(k)).collect();
        let mut out = Self {
            proj,
            field: field.clone(),
            tables,
            embs: proj.embeddings(),
            numeric: numeric.to_owned(),
            bound,
            open,
            shape,
            flavour_axes,
            gauge_axes,
            n_starts,
            elements: Vec::new(),
            parsed: BTreeMap::new(),
        };
        out.elements = out.evaluate_basis(basis, plant, &ctx)?;
        Ok(out)
    }

    /// The field.
    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    /// The tables of the field.
    pub fn tables(&self) -> &FieldCtx {
        &self.tables
    }

    /// The number of embeddings of the values' number field.
    pub fn embeddings(&self) -> usize {
        self.embs.len()
    }

    /// The dimensions of the open labels.
    pub fn shape(&self) -> &[usize] {
        &self.shape
    }

    /// The generation labels of the class: (starts, ends) as positions in [`Self::flavour_open`].
    pub fn flavour_ends(&self) -> (Vec<usize>, Vec<usize>) {
        ((0..self.n_starts).collect(), (self.n_starts..self.flavour_axes.len()).collect())
    }

    /// The generation labels and their dimensions, starts first.
    pub fn flavour_open(&self) -> (Vec<Label>, Vec<usize>) {
        self.flavour_axes.iter().map(|k| (self.open[*k], self.shape[*k])).unzip()
    }

    /// The image of an exact number in embedding `e`.
    pub fn number(&self, e: usize, q: &Qi, at: &str) -> Result<u64, NetRefusal> {
        qi_image(&self.field, q, self.embs[e].conj_i).map_err(|r| refuse("written_residual", at, r.context))
    }

    /// The product of the values of dimension symbols, those `keep` admits.
    pub fn power(&self, symbols: &BTreeMap<String, u32>, keep: impl Fn(&str) -> bool, at: &str) -> Result<u64, NetRefusal> {
        symbols.iter().filter(|(s, _)| keep(s)).try_fold(1u64, |c, (s, k)| {
            let v = self
                .bound
                .get(s)
                .ok_or_else(|| refuse("written_flavour", at, format!("{s} unbound under {}", self.numeric)))?;
            Ok(self.field.mul(c, self.field.pow(*v % self.field.p(), u64::from(*k))))
        })
    }

    /// The table of a factor of a written network: a delta of its space, or a declared tensor.
    pub fn factor(&self, e: usize, space: Option<&str>, head: &str, at: &str) -> Result<Arr, NetRefusal> {
        match space {
            Some(space) if head == "delta" => self
                .tables
                .dims
                .get(space)
                .map(|d| identity(*d))
                .ok_or_else(|| refuse("written_flavour", at, format!("space {space} without dimension"))),
            _ => self.tables.declared[e]
                .get(head)
                .cloned()
                .ok_or_else(|| refuse("written_flavour", at, format!("{head} has no values under {}", self.numeric))),
        }
    }

    fn evaluate_basis(&self, basis: &Basis, plant: Option<usize>, ctx: &str) -> Result<Vec<Vec<Arr>>, NetRefusal> {
        let gauge_open: Vec<Label> = self.gauge_axes.iter().map(|k| self.open[*k]).collect();
        let dims_of: BTreeMap<Label, usize> = self.open.iter().copied().zip(self.shape.iter().copied()).collect();
        let group_n: BTreeMap<&str, usize> = self.proj.groups.iter().map(|g| (g.name.as_str(), g.n)).collect();
        let expressions = elements_with_plant(basis, plant, ctx)?;
        (0..self.embs.len())
            .map(|e| {
                expressions
                    .iter()
                    .map(|expression| {
                        let mut acc: Option<Arr> = None;
                        for t in expression {
                            let mut list = Vec::new();
                            for f in &t.factors {
                                let n = *group_n.get(f.group.as_str()).ok_or_else(|| {
                                    refuse("written_basis", ctx, format!("group {} not in the class", f.group))
                                })?;
                                let delta = |a: &LabelRef| dims_of.get(&label_of(a)).copied();
                                let arr = match f.head.as_str() {
                                    "T" => self.tables.port_t[e][&f.group].clone(),
                                    "epsf" => self.tables.port_eps[&f.group].clone(),
                                    "delta" => identity(f.args.iter().find_map(delta).unwrap_or(n)),
                                    other => return Err(refuse("written_basis", ctx, format!("head {other}"))),
                                };
                                list.push((arr, f.args.iter().map(label_of).collect()));
                            }
                            let a = contract(&self.field, list, &gauge_open).map_err(|d| refuse("written_basis", ctx, d))?;
                            let c = self.number(e, &t.coef, ctx)?;
                            let sum = acc.get_or_insert_with(|| Arr::zeros(&a.dims));
                            self.add(sum, c, &a);
                        }
                        Ok(acc.unwrap_or_else(|| Arr::scalar(1)))
                    })
                    .collect()
            })
            .collect()
    }

    /// `sum += c * a`, component by component.
    pub fn add(&self, sum: &mut Arr, c: u64, a: &Arr) {
        for (x, y) in sum.data.iter_mut().zip(&a.data) {
            *x = self.field.add(*x, self.field.mul(c, *y));
        }
    }

    /// The value of a written network on every component of the open labels, in embedding `e`.
    pub fn network(&self, e: usize, terms: &[NetTerm], graph: &str) -> Result<Arr, NetRefusal> {
        let mut sum = Arr::zeros(&self.shape);
        for t in terms {
            if !t.params.is_empty() {
                return Err(refuse("written_residual", graph, "a term with parameters"));
            }
            let mut c = self.number(e, &t.coef, graph)?;
            c = self.field.mul(c, t.dims_number % self.field.p());
            c = self.field.mul(c, self.power(&t.dims_symbols, |_| true, graph)?);
            let list = t
                .factors
                .iter()
                .map(|f| Ok((self.factor(e, f.space.as_deref(), &f.head, graph)?, f.args.iter().map(label_of).collect())))
                .collect::<Result<Vec<_>, NetRefusal>>()?;
            let a = contract(&self.field, list, &self.open).map_err(|d| refuse("written_residual", graph, d))?;
            self.add(&mut sum, c, &a);
        }
        Ok(sum)
    }

    /// `B_j (x) F` on every component of the open labels, in embedding `e`: basis element `j` times the flavour factor
    /// of canonical text `flavour` (`None` exactly for a class without a flavour group: the factor 1).
    pub fn invariant(&mut self, e: usize, j: usize, flavour: Option<&str>, graph: &str) -> Result<Arr, NetRefusal> {
        let n = self.elements[e].len();
        if j >= n {
            return Err(refuse("written_index", graph, format!("a coordinate on element {j} of a basis of {n}")));
        }
        let factor = match (self.proj.flavour.as_ref(), flavour) {
            (None, None) => Arr::scalar(1),
            (Some(fc), Some(text)) => {
                if !self.parsed.contains_key(text) {
                    let f = fc.admit_text(text).map_err(|r| refuse(r.name, graph, r.detail))?;
                    self.parsed.insert(text.to_owned(), f);
                }
                let (starts, ends) = self.flavour_ends();
                let (_, shape) = self.flavour_open();
                fc.alphabet
                    .evaluate(&self.parsed[text], &self.field, &self.bound, &self.tables.declared[e], &starts, &ends, &shape)
                    .map_err(|r| refuse(r.name, graph, r.detail))?
            }
            (Some(_), None) => return Err(refuse("written_flavour", graph, "a coordinate without its flavour")),
            (None, Some(_)) => return Err(refuse("written_flavour", graph, "a flavour factor without a flavour group")),
        };
        let element = &self.elements[e][j];
        let mut out = Arr::zeros(&self.shape);
        let mut index = vec![0usize; self.shape.len()];
        for x in out.data.iter_mut() {
            let gauge: Vec<usize> = self.gauge_axes.iter().map(|a| index[*a]).collect();
            let generation: Vec<usize> = self.flavour_axes.iter().map(|a| index[*a]).collect();
            *x = self.field.mul(element.get(&gauge), factor.get(&generation));
            for axis in (0..self.shape.len()).rev() {
                index[axis] += 1;
                if index[axis] < self.shape[axis] {
                    break;
                }
                index[axis] = 0;
            }
        }
        Ok(out)
    }

    /// The walk's flavour factor `f` on the generation labels, in embedding `e`.
    pub fn flavour_value(&self, e: usize, f: &FlavourFactor, graph: &str) -> Result<Arr, NetRefusal> {
        let fc = self
            .proj
            .flavour
            .as_ref()
            .ok_or_else(|| refuse("written_flavour", graph, "the model has no flavour group"))?;
        let (starts, ends) = self.flavour_ends();
        let (_, shape) = self.flavour_open();
        fc.alphabet
            .evaluate(f, &self.field, &self.bound, &self.tables.declared[e], &starts, &ends, &shape)
            .map_err(|r| refuse(r.name, graph, r.detail))
    }
}
