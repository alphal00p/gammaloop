//! The form-independence check: for a run that uses another row form of some rule than the exact-rank form, from
//! the graph files and the models alone: per graph and basis element `j`, the sum over the decorations of the
//! coordinate `j` times the product, over the occurrences of EVERY rule that has more than one row in at least one
//! of the two forms, of the expansion of the row the decoration chooses there on (Lorentz column by its structure's
//! text, coupling monomial) (in a form where that rule has one row: of that row), must be the same in both forms. A
//! plain sum of the coordinates over the decorations is not form-independent (the decorations of two forms are
//! different objects). The DOT is form A's; form B's networks are built on its topology
//! (`NetModel::build_graph_with`, the same rules with the same legs required). Every number exact (the coordinates
//! of [`super::project`]; the coupling expressions read by `index_model::rank::coupling_poly`, an expression that
//! is not a polynomial is an opaque coordinate named by its coupling, as in the index model's re-expansion).

use std::collections::{BTreeMap, BTreeSet};

use super::build::{GraphNets, NetModel, NetRefusal, refuse};
use super::formats::ClassLeg;
use super::project::ClassProjector;
use crate::index_model::Qi;
use crate::index_model::rank::coupling_poly;

/// A coordinate of a row's expansion: (Lorentz structure text, coupling monomial).
pub type LKey = (String, Vec<(String, u32)>);
/// A product over occurrences: per occurrence (vertex, Lorentz text, monomial).
pub type PKey = Vec<(i64, String, Vec<(String, u32)>)>;
/// The key of a coordinate: (`j`, the unbound dimension monomial, the flavour factor's text if any).
pub type FormKey = (usize, Vec<(String, u32)>, Option<String>);
/// Per (j, unbound dimension factor, flavour factor) the form-independent polynomial.
pub type FormSum = BTreeMap<FormKey, BTreeMap<PKey, Qi>>;

/// The expansion of row `row` of rule `rule`: `sum_col coupling(row, col) (x) L_col` on (Lorentz text, monomial).
pub fn row_expansion(m: &NetModel, rule: &str, row: usize) -> Result<BTreeMap<LKey, Qi>, NetRefusal> {
    let f2 = m.vm.f2.as_ref().ok_or_else(|| refuse("model", "-", "no format-2 view"))?;
    let r = f2
        .rules
        .iter()
        .find(|x| x.name == rule)
        .ok_or_else(|| refuse("unknown_rule", "-", rule.to_owned()))?;
    let cells = r
        .couplings
        .get(row)
        .ok_or_else(|| refuse("row", "-", format!("{rule}: no coupling row {row}")))?;
    let mut out: BTreeMap<LKey, Qi> = BTreeMap::new();
    for (col, cell) in cells.iter().enumerate() {
        let Some(g) = cell else { continue };
        let lname = r
            .lorentz_structures
            .get(col)
            .ok_or_else(|| refuse("row", "-", format!("{rule}: no Lorentz column {col}")))?;
        let ltext = f2
            .lorentz
            .get(lname)
            .cloned()
            .ok_or_else(|| refuse("row", "-", format!("{rule}: Lorentz {lname} not in the model")))?;
        let poly = f2
            .coupling_expressions
            .get(g)
            .and_then(|e| e.as_deref())
            .and_then(coupling_poly);
        match poly {
            Some(p) => {
                for (mono, c) in p {
                    let key = (ltext.clone(), mono.into_iter().collect());
                    let e = out.entry(key).or_insert_with(Qi::zero);
                    *e = e.add(&c);
                }
            }
            None => {
                let key = (ltext.clone(), vec![(format!("<coupling {g}>"), 1)]);
                let e = out.entry(key).or_insert_with(Qi::zero);
                *e = e.add(&Qi::one());
            }
        }
    }
    out.retain(|_, c| !c.is_zero());
    Ok(out)
}

/// The check between two forms of one model, for one class.
pub struct FormCheck<'a> {
    a: &'a NetModel,
    b: &'a NetModel,
    pa: ClassProjector<'a>,
    pb: ClassProjector<'a>,
    /// Rules with more than one row in at least one form.
    pub multi: BTreeSet<String>,
    /// PLANT (tests only): the product restricted to the rules with more than one row in form A.
    #[doc(hidden)]
    pub restrict_to_a: bool,
}

impl<'a> FormCheck<'a> {
    /// The check for class `class` (legs `legs`) in concrete model `concrete`; forms `a` (the DOTs') and `b`.
    pub fn new(
        a: &'a NetModel,
        b: &'a NetModel,
        class: &str,
        legs: &[ClassLeg],
        concrete: &str,
    ) -> Result<Self, NetRefusal> {
        if a.vm.rule_legs != b.vm.rule_legs {
            return Err(refuse("forms_rules_differ", "-", "the two forms differ in their rules or legs"));
        }
        let pa = ClassProjector::new(a, class, legs, concrete)?;
        let pb = ClassProjector::new(b, class, legs, concrete)?;
        if pa.basis.sha256 != pb.basis.sha256 {
            return Err(refuse("forms_basis_differ", "-", format!("class {class}: the two forms' bases differ")));
        }
        let mut multi = BTreeSet::new();
        for m in [a, b] {
            for (rule, entry) in &m.block().rules {
                if entry.rows.len() > 1 {
                    multi.insert(rule.clone());
                }
            }
        }
        Ok(Self {
            a,
            b,
            pa,
            pb,
            multi,
            restrict_to_a: false,
        })
    }

    fn form_sum(&self, m: &NetModel, p: &ClassProjector<'_>, g: &GraphNets) -> Result<FormSum, NetRefusal> {
        let rules: BTreeSet<String> = if self.restrict_to_a {
            self.a
                .block()
                .rules
                .iter()
                .filter(|(_, e)| e.rows.len() > 1)
                .map(|(r, _)| r.clone())
                .collect()
        } else {
            self.multi.clone()
        };
        let mut out: FormSum = BTreeMap::new();
        for d in &g.decorations {
            let (coords, _) = p.project(&d.canonical, &g.graph)?;
            // the product over the occurrences of the rules of `rules`
            let mut prod: BTreeMap<PKey, Qi> = BTreeMap::from([(Vec::new(), Qi::one())]);
            for o in &d.occurrences {
                if !rules.contains(&o.rule) {
                    continue;
                }
                let ell = row_expansion(m, &o.rule, o.row)?;
                let mut next: BTreeMap<PKey, Qi> = BTreeMap::new();
                for (k, c) in &prod {
                    for ((lt, mono), x) in &ell {
                        let mut key = k.clone();
                        key.push((o.vertex, lt.clone(), mono.clone()));
                        let e = next.entry(key).or_insert_with(Qi::zero);
                        *e = e.add(&c.mul(x));
                    }
                }
                prod = next;
            }
            for c in &coords {
                if c.value.is_zero() {
                    continue;
                }
                let slot = out
                    .entry((c.j, c.dimension_factor.iter().map(|(s, k)| (s.clone(), *k)).collect(), c.flavour.clone()))
                    .or_default();
                for (k, x) in &prod {
                    let e = slot.entry(k.clone()).or_insert_with(Qi::zero);
                    *e = e.add(&c.value.mul(x));
                }
            }
        }
        for v in out.values_mut() {
            v.retain(|_, c| !c.is_zero());
        }
        out.retain(|_, v| !v.is_empty());
        Ok(out)
    }

    /// The check on one DOT (form A's): `Ok(())` when the two sums are equal, a refusal by name
    /// (`form_dependent`) naming the graph and the first `j` that differs otherwise.
    pub fn check(&self, class: &str, fields: &[String], dot: &str) -> Result<(usize, usize), NetRefusal> {
        let ga = self.a.build_graph(class, fields, dot)?;
        let gb = self.b.build_graph_with(class, fields, dot, false)?;
        let sa = self.form_sum(self.a, &self.pa, &ga)?;
        let sb = self.form_sum(self.b, &self.pb, &gb)?;
        if sa != sb {
            let keys: BTreeSet<&FormKey> = sa.keys().chain(sb.keys()).collect();
            let j = keys
                .into_iter()
                .find(|k| sa.get(*k) != sb.get(*k))
                .map(|k| k.0)
                .unwrap_or(usize::MAX);
            return Err(refuse(
                "form_dependent",
                &ga.graph,
                format!(
                    "the form-independent sum differs at j = {j} ({} decorations in form A, {} in form B)",
                    ga.decorations.len(),
                    gb.decorations.len()
                ),
            ));
        }
        Ok((ga.decorations.len(), gb.decorations.len()))
    }
}
