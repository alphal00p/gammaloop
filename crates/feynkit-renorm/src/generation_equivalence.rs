//! Two model files that are equal by vertex value but whose coupling orders differ on some rules
//! ([`crate::model_equivalence::ModelEquivalence::orders_differ`]) may still generate different
//! graphs: the selection of the order step reads no coupling order (it reads each rule's loop order
//! and role and the operators' bookkeeping, compared as such), but FeynKit matches candidate rules by
//! their coupling orders when it repairs CP-conjugate interactions. So a gate with such rules also
//! compares the GENERATED GRAPHS of both models ([`compare_generation`]): for every class it is
//! given, every component tuple and every loop count in which a rule of the list can appear (`L <=
//! order - loop_order(rule)`), the graphs are generated from each model with the step's selection
//! ([`crate::group_graphs::options`]) and compared by content ([`crate::group_graphs::content_key`]
//! with vertex slots). Vertices are compared by their GROUP (operator, particles): a model that
//! writes one vertex as several rules (the parameter form) generates one graph per rule, so the SETS
//! of contents are compared and the multiplicities are reported. A difference refuses.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use rayon::prelude::*;
use serde_json::{Value, json};

use crate::empty_groups::RuleSet;
use crate::group_graphs::{Scheme, content_key, dot, options};

/// The comparison of the generated graphs of two models.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenerationComparison {
    /// Classes compared.
    pub classes: usize,
    /// (class, tuple, loop count) cells compared.
    pub cells: usize,
    /// Graphs generated from each model.
    pub graphs: (usize, usize),
    /// Distinct contents (by group) compared.
    pub contents: usize,
    /// Cells in which a content occurs a different number of times (one vertex written as several rules).
    pub multiplicity_differences: usize,
    /// The loop counts compared.
    pub loops: Vec<usize>,
}

impl GenerationComparison {
    /// As JSON.
    pub fn to_json(&self) -> Value {
        json!({"classes": self.classes, "cells": self.cells, "graphs": [self.graphs.0, self.graphs.1],
            "contents": self.contents, "multiplicity_differences": self.multiplicity_differences,
            "loops": self.loops})
    }
}

struct Side {
    scheme: Scheme,
    model: Arc<Model>,
    rules: RuleSet,
}

impl Side {
    fn new(text: &str, what: &str) -> Result<Self, String> {
        let scheme = Scheme::from_text(text).map_err(|e| format!("{what}: {e}"))?;
        let model = Model::from_json(text).map_err(|e| format!("{what}: FeynKit: {e}"))?;
        scheme
            .check_model(&model)
            .map_err(|e| format!("{what}: {e}"))?;
        Ok(Self {
            scheme,
            model: Arc::new(model),
            rules: RuleSet::from_text(text)?,
        })
    }

    /// The contents (with vertices named by their group) of the graphs of one tuple at `loops` loops.
    fn contents(
        &self,
        reference: &Side,
        order: usize,
        loops: usize,
        tuple: &[String],
    ) -> Result<BTreeMap<String, usize>, String> {
        let ghost = self.scheme.ghost_number(tuple).map_err(|e| e.to_string())?;
        let (process, leg_order, _) = self.scheme.process(tuple).map_err(|e| e.to_string())?;
        let opts = options(
            &self.scheme,
            order,
            loops,
            ghost.max(0) as usize,
            leg_order,
            true,
        );
        let result = process
            .generate_diagrams(self.model.clone(), &opts)
            .map_err(|e| format!("tuple {tuple:?}, {loops} loops: {e}"))?;
        if !result.report.completed {
            return Err(format!(
                "tuple {tuple:?}, {loops} loops: incomplete generation"
            ));
        }
        // a vertex is named by the reference model's first rule of its group (operator, particles)
        let rename = |rule: &str| -> Result<String, crate::group_graphs::GroupError> {
            let op = &self
                .scheme
                .rules
                .get(rule)
                .ok_or_else(|| crate::group_graphs::GroupError::Dot(format!("rule {rule}")))?
                .operator;
            let parts = &self.rules.rules[rule];
            reference
                .rules
                .rules
                .iter()
                .find(|(n, ps)| {
                    *ps == parts
                        && reference
                            .scheme
                            .rules
                            .get(*n)
                            .is_some_and(|i| &i.operator == op)
                })
                .map(|(n, _)| n.clone())
                .ok_or_else(|| {
                    crate::group_graphs::GroupError::Dot(format!(
                        "rule {rule} ({op} {parts:?}): its group is not in the reference model"
                    ))
                })
        };
        let mut out: BTreeMap<String, usize> = BTreeMap::new();
        for d in result.diagrams {
            let text = d.to_dot().map_err(|e| format!("to_dot: {e}"))?;
            let g = dot::parse(&text).map_err(|e| e.to_string())?;
            let c = content_key(&g, &reference.scheme, &rename).map_err(|e| e.to_string())?;
            *out.entry(c.slot_key).or_default() += 1;
        }
        Ok(out)
    }
}

/// The generated graphs of the models `text_a` (the reference: the loop's own) and `text_b` compared
/// for the classes `classes` (fields in leg order) at total order `order`, in every loop count in which
/// a rule of `rules` (names in `text_b`) can appear (module docs). Parallel over (class, tuple).
///
/// # Errors
///
/// A model either reader refuses; a class whose tuples differ between the models; a cell whose
/// generated contents differ (named: class, tuple, loops, counts).
pub fn compare_generation(
    text_a: &str,
    text_b: &str,
    classes: &[Vec<String>],
    order: usize,
    rules: &BTreeSet<String>,
) -> Result<GenerationComparison, String> {
    let a = Side::new(text_a, "the loop's model")?;
    let b = Side::new(text_b, "the records' model")?;
    let min_order = rules
        .iter()
        .filter_map(|r| b.scheme.rules.get(r).map(|i| i.loop_order as usize))
        .min()
        .unwrap_or(0);
    let loops: Vec<usize> = (1..=order.saturating_sub(min_order)).collect();
    let mut cells: Vec<(Vec<String>, Vec<String>, usize)> = Vec::new();
    let mut refused = Vec::new();
    for class in classes {
        let ta = a.scheme.component_tuples(class).map_err(|e| e.to_string());
        let tb = b.scheme.component_tuples(class).map_err(|e| e.to_string());
        match (ta, tb) {
            (Ok(x), Ok(y)) if x == y => {
                for t in x {
                    for &l in &loops {
                        cells.push((class.clone(), t.clone(), l));
                    }
                }
            }
            (Err(_), Err(_)) => {}
            (x, y) => refused.push(format!(
                "class {}: component tuples {:?} in the loop's model, {:?} in the records' model",
                class.join(" "),
                x,
                y
            )),
        }
    }
    let results: Vec<Result<(usize, usize, usize, bool), String>> = cells
        .par_iter()
        .map(|(class, tuple, l)| {
            let x = a.contents(&a, order, *l, tuple)?;
            let y = b.contents(&a, order, *l, tuple)?;
            let kx: BTreeSet<&String> = x.keys().collect();
            let ky: BTreeSet<&String> = y.keys().collect();
            if kx != ky {
                return Err(format!(
                    "class {}, tuple {tuple:?}, {l} loops: the generated graphs differ ({} contents only from the loop's model, {} only from the records' model)",
                    class.join(" "),
                    kx.difference(&ky).count(),
                    ky.difference(&kx).count()
                ));
            }
            Ok((x.values().sum(), y.values().sum(), kx.len(), x != y))
        })
        .collect();
    let mut out = GenerationComparison {
        classes: classes.len(),
        cells: cells.len(),
        graphs: (0, 0),
        contents: 0,
        multiplicity_differences: 0,
        loops,
    };
    for r in results {
        match r {
            Ok((ga, gb, k, m)) => {
                out.graphs.0 += ga;
                out.graphs.1 += gb;
                out.contents += k;
                out.multiplicity_differences += usize::from(m);
            }
            Err(e) => refused.push(e),
        }
    }
    if !refused.is_empty() {
        return Err(format!(
            "the generated graphs of the two models differ: {}",
            refused.join("; ")
        ));
    }
    Ok(out)
}
