//! The flavour-row walker of M13-ng cross-checked by an INDEPENDENT numeric contraction.
//!
//! Per rule of a sample and per colour row: the row's network contracted AS WRITTEN ([`values::evaluate`], the index
//! model's evaluator: gauge and generation tensors together) against the sum over the walker's terms ([`walk_row`]:
//! gauge part times canonical flavour factor) of the gauge part's value times the factor's value computed here from
//! its print data (chains as matrix products `[w]_(i,j)` entered at the start and end legs' components, traces,
//! `N_g^k` as `M^k`), on `t = S + margin` independent tables: every tensor on generation spaces (`y` and `y_dag`
//! independent, never `y_dag = y^T`) a random `M x M` table, every generation space of dimension `M`; in every
//! field.1 ([`decision_fields`]). A row whose words were mis-split (a chain read as a trace, two words swapped, a
//! gauge row paired with another row's word) differs on some table.
//!
//! The rank certificate ([`joint_rank`]): per group of SIBLING rules (one operator, the same printed particles: the
//! writer's `_<n>` rules of one class) the JOINT support, every (canonical word, power of `N_g`) the siblings write
//! (the words of their rows times the powers of `N_g` of their coupling cells), is certified independent: the rank
//! of its values on `S + margin` tables, each at EVERY component tuple of the open generation slots, is `S` in every
//! field (decided by [`decide_in_fields`]), with `N_g` a random scalar per table INDEPENDENT of the dimension `M`
//! (at `N_g = M` the columns of `w` and `N_g w` are proportional: [`Multiplicity::Dimension`] is that control).
//!
//! Refusals by name: [`WALKER`] (a row whose written value is not the walker's, or words not independent on the
//! tables); [`INPUT`] (no index-model block or value set, a row or gauge part the evaluator does not take).

use std::collections::{BTreeMap, BTreeSet};

use super::{INPUT, refuse};
use crate::exact::{decide_in_fields, decision_fields};
use crate::flavour_words::FlavourFactor;
use crate::index_model::explicit::{ExplicitNetwork, OpenLabel};
use crate::index_model::values::{self, ConcreteTables, Dense};
use crate::networks::build::NetModel;
use crate::networks::flavour::{FlavourCtx, flavour_spaces};
use crate::ng_rules::{MODEL, RulesRefusal, rule_legs, walk_row};

/// A row whose written value is not the walker's, or words a sample's tables do not separate.
pub const WALKER: &str = "m13ng_walker";

/// What the cross-check did.
#[derive(Clone, Debug, Default)]
pub struct WalkerReport {
    /// Rules and rows checked.
    pub rules: usize,
    /// Colour rows checked.
    pub rows: usize,
    /// Distinct canonical factors met (over all rules).
    pub words: BTreeSet<String>,
    /// Per rule: (name, its words `S`, tables `t`, rank of the words on the tables in the first field).
    pub ranks: Vec<(String, usize, usize, usize)>,
    /// Numbers compared.
    pub numbers: usize,
    /// The refusals, each named [`WALKER`].
    pub failures: Vec<String>,
}

fn mix(parts: &[u64]) -> u64 {
    let mut z: u64 = 0x7A1C_E5ED_0B0E_4D21;
    for p in parts {
        z ^= p.wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_add(z << 6).wrapping_add(z >> 2);
        let mut x = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z = x ^ (x >> 31);
    }
    z
}

/// The value of a canonical factor at the components `comp` (open label -> component) on the tables `t`, its powers
/// of the multiplicity at `n_g` (`None`: the dimension `m`, as the index model's evaluator binds it).
fn factor_value(
    t: &ConcreteTables,
    ctx: &FlavourCtx,
    f: &FlavourFactor,
    comp: &BTreeMap<OpenLabel, usize>,
    m: usize,
    n_g: Option<u64>,
) -> Result<u64, RulesRefusal> {
    let fl = &t.field;
    let matrix = |w: &[crate::flavour_words::Letter]| -> Result<Vec<Vec<u64>>, RulesRefusal> {
        let mut p: Vec<Vec<u64>> = (0..m).map(|i| (0..m).map(|j| u64::from(i == j)).collect()).collect();
        for l in w {
            let ty = ctx.alphabet.letter_type(l).map_err(|e| refuse(INPUT, e.to_string()))?;
            let d = t
                .plus
                .get(&ty.tensor)
                .ok_or_else(|| refuse(INPUT, format!("no table of {}", ty.tensor)))?;
            let mut q = vec![vec![0u64; m]; m];
            for (i, row) in q.iter_mut().enumerate() {
                for (j, x) in row.iter_mut().enumerate() {
                    let mut s = 0u64;
                    for (k, pk) in p[i].iter().enumerate() {
                        s = fl.add(s, fl.mul(*pk, d.get(&[k, j])));
                    }
                    *x = s;
                }
            }
            p = q;
        }
        Ok(p)
    };
    let mut v = 1u64;
    for (s, w, e) in &f.structure.chains {
        let a = ctx.starts.get(*s).ok_or_else(|| refuse(INPUT, format!("chain start {s}")))?;
        let b = ctx.ends.get(*e).ok_or_else(|| refuse(INPUT, format!("chain end {e}")))?;
        let (i, j) = (
            *comp.get(&a.0).ok_or_else(|| refuse(INPUT, format!("no component of {:?}", a.0)))?,
            *comp.get(&b.0).ok_or_else(|| refuse(INPUT, format!("no component of {:?}", b.0)))?,
        );
        v = fl.mul(v, matrix(w)?[i][j]);
    }
    for w in &f.structure.traces {
        let p = matrix(w)?;
        let tr = (0..m).fold(0u64, |s, i| fl.add(s, p[i][i]));
        v = fl.mul(v, tr);
    }
    for k in f.powers.values() {
        v = fl.mul(v, fl.pow(n_g.unwrap_or(m as u64 % fl.p()), u64::from(*k)));
    }
    Ok(v)
}

/// How the rank certificate values the multiplicity `N_g`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Multiplicity {
    /// A random scalar per table, independent of the generation dimension `M` (the check).
    Independent,
    /// `N_g = M`, the generation dimension: a CONTROL only (the columns of `w` and `N_g w` are proportional).
    Dimension,
}

/// The rank certificate of the joint support of sibling rules (module documentation): per group of the rules
/// `rules` with one operator and the same printed particles, every (canonical word, power of `N_g`) of their rows
/// and coupling cells valued on `S + margin` tables (generation dimension `dim`), each at every component tuple of
/// the open generation slots, with `N_g` per `multiplicity`; refused [`WALKER`] when the rank is not `S` in every
/// field. Fills `rules`, `words`, `ranks`, `failures` of the report.
///
/// # Errors
///
/// [`INPUT`] (no index-model block or value set, a coupling that does not parse or holds a negative power of
/// `N_g`, rows that do not match the colour rows), [`MODEL`] (a rule that is not the model's) and the walker's
/// refusals.
#[allow(clippy::too_many_lines)]
pub fn joint_rank(
    m: &NetModel,
    rules: &[String],
    dim: usize,
    margin: usize,
    multiplicity: Multiplicity,
) -> Result<WalkerReport, RulesRefusal> {
    use crate::rules_min::poly;
    const N_G: &str = crate::writer::generations::N_G;
    let block = m.vm.block.as_ref().ok_or_else(|| refuse(INPUT, "the model has no index-model block"))?;
    let sets: Vec<&String> = block.values.as_ref().map(|v| v.keys().collect()).unwrap_or_default();
    let [set] = sets.as_slice() else {
        return Err(refuse(INPUT, format!("{} value sets (one expected)", sets.len())));
    };
    let gens = flavour_spaces(m);
    let gen_tensors: Vec<(String, usize)> = block
        .tensors
        .iter()
        .filter(|t| t.slots.iter().any(|s| gens.contains_key(s)))
        .map(|t| (t.name.clone(), t.slots.len()))
        .collect();
    let df = decision_fields();
    let mut report = WalkerReport::default();
    let rule_json = |rule: &str| -> Result<&serde_json::Value, RulesRefusal> {
        m.value["vertex_rules"]
            .as_array()
            .into_iter()
            .flatten()
            .find(|r| r["name"] == rule)
            .ok_or_else(|| refuse(MODEL, format!("rule {rule}: not a rule of the model")))
    };
    let mut expressions: BTreeMap<&str, &str> = BTreeMap::new();
    for c in m.value["couplings"].as_array().into_iter().flatten() {
        if let (Some(n), Some(e)) = (c["name"].as_str(), c["expression"].as_str()) {
            expressions.insert(n, e);
        }
    }
    // the siblings: (operator, printed particles) -> rules
    let mut groups: BTreeMap<(String, Vec<String>), Vec<&String>> = BTreeMap::new();
    for rule in rules {
        let op = rule_json(rule)?["operator"].as_str().unwrap_or_default().to_owned();
        let ps: Vec<String> = rule_legs(m, rule)?.into_iter().map(|l| l.particle).collect();
        groups.entry((op, ps)).or_default().push(rule);
    }
    for ((op, ps), sib) in &groups {
        let first = sib[0];
        let legs = rule_legs(m, first)?;
        let ctx = FlavourCtx::new(m, &legs, first)
            .map_err(|e| refuse(MODEL, format!("{first}: [{}] {}", e.name, e.detail)))?
            .ok_or_else(|| refuse(MODEL, "the model has no flavour group"))?;
        let mut gen_open: Vec<OpenLabel> = Vec::new();
        for (k, p) in legs.iter().enumerate() {
            for (j, s) in m.particle_slots(&p.particle).into_iter().flatten().enumerate() {
                if gens.contains_key(s) {
                    gen_open.push(OpenLabel {
                        leg: u32::try_from(k + 1).map_err(|e| refuse(INPUT, e.to_string()))?,
                        slot: u32::try_from(j).map_err(|e| refuse(INPUT, e.to_string()))?,
                    });
                }
            }
        }
        gen_open.sort();
        // the joint support: every (word, power of N_g) the siblings write
        let mut support: BTreeSet<FlavourFactor> = BTreeSet::new();
        for rule in sib {
            let r = rule_json(rule)?;
            let grid = r["couplings"].as_array().cloned().unwrap_or_default();
            let n_rows = block.rules.get(rule.as_str()).map_or(0, |e| e.rows.len());
            for (i, row) in grid.iter().enumerate() {
                let words: BTreeSet<FlavourFactor> = if n_rows == 0 {
                    [FlavourFactor::one()].into()
                } else {
                    let idx = if n_rows == grid.len() {
                        i
                    } else if n_rows == 1 {
                        0
                    } else {
                        return Err(refuse(INPUT, format!("rule {rule}: {n_rows} rows for {} colour rows", grid.len())));
                    };
                    walk_row(m, rule, idx)?.into_iter().map(|t| t.flavour).collect()
                };
                let mut ks: BTreeSet<u32> = BTreeSet::new();
                for cn in row.as_array().into_iter().flatten().filter_map(serde_json::Value::as_str) {
                    let e = expressions
                        .get(cn)
                        .ok_or_else(|| refuse(INPUT, format!("rule {rule}: coupling {cn} not declared")))?;
                    let p = poly::parse(e).map_err(|x| refuse(INPUT, format!("coupling {cn}: {x}")))?;
                    for (mono, q) in &p {
                        if q.is_zero() {
                            continue;
                        }
                        let k: i64 = mono.iter().filter(|(s, _)| s == N_G).map(|(_, n)| *n).sum();
                        ks.insert(
                            u32::try_from(k).map_err(|_| refuse(INPUT, format!("coupling {cn}: a power {k} of {N_G}")))?,
                        );
                    }
                }
                for w in &words {
                    for k in &ks {
                        let mut f = w.clone();
                        if *k > 0 {
                            *f.powers.entry(N_G.to_owned()).or_insert(0) += k;
                        }
                        support.insert(f);
                    }
                }
            }
        }
        let support: Vec<FlavourFactor> = support.into_iter().collect();
        let n_tables = support.len() + margin;
        let mut full_rank = vec![true; df.len()];
        let mut rank0 = 0usize;
        for (fi, f) in df.iter().enumerate() {
            let fl = &f.field;
            let base = values::concrete_tables(block, set, fl)
                .map_err(|e| refuse(INPUT, format!("values.{set}: [{}] {}", e.name(), e.context)))?;
            let mut e_rows: Vec<Vec<u64>> = Vec::with_capacity(n_tables);
            for t in 0..n_tables {
                let mut tables = base.clone();
                for s in gens.keys() {
                    tables.dims.insert(s.clone(), dim);
                }
                for (ti, (name, rank)) in gen_tensors.iter().enumerate() {
                    let shape = vec![dim; *rank];
                    let total: usize = shape.iter().product();
                    let data: Vec<u64> = (0..total)
                        .map(|c| mix(&[fl.p(), 0x4A01, t as u64, ti as u64, c as u64]) % fl.p())
                        .collect();
                    let d = Dense { shape, data };
                    tables.plus.insert(name.clone(), d.clone());
                    tables.minus.insert(name.clone(), d);
                }
                let n_g = match multiplicity {
                    Multiplicity::Independent => Some(mix(&[fl.p(), 0x4E47, t as u64]) % fl.p()),
                    Multiplicity::Dimension => None,
                };
                // one row per component tuple of the open generation slots (all of them: a word with a Kronecker
                // delta vanishes off the diagonal, so one random tuple per table often loses it)
                let k = u32::try_from(gen_open.len()).map_err(|e| refuse(INPUT, e.to_string()))?;
                for code in 0..dim.pow(k) {
                    let mut rest = code;
                    let comp: BTreeMap<OpenLabel, usize> = gen_open
                        .iter()
                        .map(|o| {
                            let c = rest % dim;
                            rest /= dim;
                            (*o, c)
                        })
                        .collect();
                    e_rows.push(
                        support
                            .iter()
                            .map(|w| factor_value(&tables, &ctx, w, &comp, dim, n_g))
                            .collect::<Result<_, _>>()?,
                    );
                }
            }
            let r = crate::index_model::rank::rank_mod(fl, e_rows);
            if fi == 0 {
                rank0 = r;
            }
            full_rank[fi] = r == support.len();
        }
        let name = format!("{op} {ps:?}");
        report.rules += sib.len();
        report.words.extend(support.iter().map(ToString::to_string));
        report.ranks.push((name.clone(), support.len(), n_tables, rank0));
        match decide_in_fields(|i, _| Ok::<bool, String>(full_rank[i]), |x| x.to_string()) {
            Ok(true) => {}
            Ok(false) => report.failures.push(format!(
                "{WALKER}: {name} (rules {sib:?}): the joint support of {} (word, power of {N_G}) pairs is not independent on {n_tables} tables (rank {rank0}; {N_G} {})",
                support.len(),
                if multiplicity == Multiplicity::Independent { "independent of M" } else { "= M" }
            )),
            Err(x) => report.failures.push(format!("{WALKER}: {name}: the rank: [{x}]")),
        }
    }
    Ok(report)
}

/// The cross-check on the rules `rules` of `m` with generation dimension `dim` and `margin` tables beyond the
/// number of words of each rule.
///
/// # Errors
///
/// [`INPUT`], [`MODEL`] and the walker's refusals.
#[allow(clippy::too_many_lines)]
pub fn walker_check(m: &NetModel, rules: &[String], dim: usize, margin: usize) -> Result<WalkerReport, RulesRefusal> {
    let block = m.vm.block.as_ref().ok_or_else(|| refuse(INPUT, "the model has no index-model block"))?;
    let decl = m.vm.decl.as_ref().ok_or_else(|| refuse(INPUT, "the model has no declarations"))?;
    let sets: Vec<&String> = block.values.as_ref().map(|v| v.keys().collect()).unwrap_or_default();
    let [set] = sets.as_slice() else {
        return Err(refuse(INPUT, format!("{} value sets (one expected)", sets.len())));
    };
    let gens = flavour_spaces(m);
    let gen_tensors: Vec<(String, usize)> = block
        .tensors
        .iter()
        .filter(|t| t.slots.iter().any(|s| gens.contains_key(s)))
        .map(|t| (t.name.clone(), t.slots.len()))
        .collect();
    let df = decision_fields();
    let mut report = WalkerReport::default();
    for rule in rules {
        let legs = rule_legs(m, rule)?;
        let ctx = FlavourCtx::new(m, &legs, rule)
            .map_err(|e| refuse(MODEL, format!("{rule}: [{}] {}", e.name, e.detail)))?
            .ok_or_else(|| refuse(MODEL, "the model has no flavour group"))?;
        let n_rows = block.rules.get(rule).map_or(0, |e| e.rows.len());
        let mut open: Vec<(OpenLabel, String)> = Vec::new();
        for (k, p) in legs.iter().enumerate() {
            for (j, s) in m.particle_slots(&p.particle).into_iter().flatten().enumerate() {
                open.push((
                    OpenLabel {
                        leg: u32::try_from(k + 1).map_err(|e| refuse(INPUT, e.to_string()))?,
                        slot: u32::try_from(j).map_err(|e| refuse(INPUT, e.to_string()))?,
                    },
                    s.clone(),
                ));
            }
        }
        open.sort();
        let gauge_open: Vec<(OpenLabel, String)> = open.iter().filter(|(_, s)| !gens.contains_key(s)).cloned().collect();
        let mut walked = Vec::new();
        let mut words: BTreeSet<FlavourFactor> = BTreeSet::new();
        for row in 0..n_rows {
            let terms = walk_row(m, rule, row)?;
            words.extend(terms.iter().map(|t| t.flavour.clone()));
            let net = m
                .vm
                .row_explicit(rule, row)
                .map_err(|e| refuse(INPUT, format!("rules.{rule}, row {row}: [{}] {}", e.name(), e.context)))?;
            walked.push((net, terms));
        }
        report.rules += 1;
        report.rows += n_rows;
        report.words.extend(words.iter().map(ToString::to_string));
        let words: Vec<FlavourFactor> = words.into_iter().collect();
        let n_tables = words.len() + margin;
        // per field: rows equal on every table
        let mut equal = vec![true; df.len()];
        for (fi, f) in df.iter().enumerate() {
            let fl = &f.field;
            let base = values::concrete_tables(block, set, fl)
                .map_err(|e| refuse(INPUT, format!("values.{set}: [{}] {}", e.name(), e.context)))?;
            for t in 0..n_tables {
                let mut tables = base.clone();
                for s in gens.keys() {
                    tables.dims.insert(s.clone(), dim);
                }
                for (ti, (name, rank)) in gen_tensors.iter().enumerate() {
                    let shape = vec![dim; *rank];
                    let total: usize = shape.iter().product();
                    let data: Vec<u64> = (0..total)
                        .map(|c| mix(&[fl.p(), t as u64, ti as u64, c as u64]) % fl.p())
                        .collect();
                    let d = Dense { shape, data };
                    tables.plus.insert(name.clone(), d.clone());
                    tables.minus.insert(name.clone(), d);
                }
                for (row, (net, terms)) in walked.iter().enumerate() {
                    let full = values::evaluate(&tables, decl, net, &open)
                        .ok_or_else(|| refuse(INPUT, format!("{rule}, row {row}: the evaluator does not take the row")))?;
                    // the walker's sum, entry by entry
                    let mut parts = Vec::new();
                    for term in terms {
                        let g = values::evaluate(
                            &tables,
                            decl,
                            &ExplicitNetwork {
                                terms: vec![term.gauge.clone()],
                            },
                            &gauge_open,
                        )
                        .ok_or_else(|| refuse(INPUT, format!("{rule}, row {row}: a gauge part the evaluator does not take")))?;
                        parts.push((g, &term.flavour));
                    }
                    let mut index = vec![0usize; open.len()];
                    for x in &full.data {
                        let comp: BTreeMap<OpenLabel, usize> = open
                            .iter()
                            .zip(&index)
                            .filter(|((_, s), _)| gens.contains_key(s))
                            .map(|((o, _), i)| (*o, *i))
                            .collect();
                        let gi: Vec<usize> = open
                            .iter()
                            .zip(&index)
                            .filter(|((_, s), _)| !gens.contains_key(s))
                            .map(|(_, i)| *i)
                            .collect();
                        let mut s = 0u64;
                        for (g, w) in &parts {
                            let gv = g.get(&gi);
                            if gv != 0 {
                                s = fl.add(s, fl.mul(gv, factor_value(&tables, &ctx, w, &comp, dim, None)?));
                            }
                        }
                        report.numbers += 1;
                        if s != *x {
                            equal[fi] = false;
                        }
                        for a in (0..index.len()).rev() {
                            index[a] += 1;
                            if index[a] < full.shape[a] {
                                break;
                            }
                            index[a] = 0;
                        }
                    }
                }
            }
        }
        match decide_in_fields(|i, _| Ok::<bool, String>(equal[i]), |x| x.to_string()) {
            Ok(true) => {}
            Ok(false) => report
                .failures
                .push(format!("{WALKER}: {rule}: a row's written value is not the walker's sum")),
            Err(x) => report.failures.push(format!("{WALKER}: {rule}: [{x}]")),
        }
    }
    // the rank certificate on the joint support of the siblings, N_g independent of M
    let joint = joint_rank(m, rules, dim, margin, Multiplicity::Independent)?;
    report.ranks = joint.ranks;
    report.failures.extend(joint.failures);
    Ok(report)
}
