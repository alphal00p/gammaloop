//! The occurrence-label carrier probe.
//!
//! In the multiplet design every internal index stays outside the engine: a vertex rule with several rows reaches it
//! as scalar OCCURRENCE LABELS `lab(<label id>, <DOT vertex id>)`, carried like couplings and read back by our Rust.
//! This module probes the two carriers of the design on the present component model (colour native), before anything
//! is built on them:
//!
//! - **carrier 1** (`lab(<id>, dummy(n))`): removed: carrier 2 is the one form, a row in its form is refused by name
//!   by the label table (`carrier1_label`), and a DOT label in its form by the checker (`index_tagged_label`); no
//!   tool reads it (no legacy form);
//! - **carrier 2** (`Carrier::Bare`), THE CARRIER: a labelled row is written `<row> * lab(<id>)`; the generator
//!   leaves it as it is (bare integers are localised only inside its closed list of UFO heads).
//!
//! Either way the rewrite ([`rewrite_diagram`], called by `group_graphs::for_each_graph` after generation and
//! BEFORE the DOT and its id are written) makes every label `lab(<id>, <v>)`, `v` the DOT vertex id, in each vertex
//! numerator; the graph numerator is rebuilt by FeynKit as the product of the fragments
//! (`FeynmanDiagram::with_numerator_fragments`; a graph without an occurrence of a labelled rule is left as it is).
//! The DOT checker ([`check_dot`]: the subcommand `feynkit-group-graphs check-labels`, and the network builder on
//! every DOT it reads) refuses by name anything off this contract; [`check_diagram`] runs the same checks on the
//! diagram in memory (on every generated graph of a labelled model, in `group_graphs::for_each_graph`).
//!
//! THE PROBE MODELS ([`probe_model`]) are built from a format-2 model (the run's `model_order2_minimal.json`) by
//! changing only the labelled rules: rows AS WRITTEN (`Form::Written`: one label per colour structure, couplings
//! unchanged) or FACTORISED (`Form::Factorised`: one row per Lorentz column, the row's colour combination with exact
//! rational coefficients, its coupling one coupling of the column of which every other coupling of the column is an
//! exact rational multiple, checked from the coupling expressions, else refused), with labels of a carrier or none
//! (the baseline). [`check_rule_matrix`] proves for each labelled rule that rows x couplings with every label set to
//! 1 equal the source model's colour x Lorentz matrix over Q(i).
//!
//! THE LABEL TABLE ([`label_table`]) is read from the model's own `color_structures` (for a model with an
//! index-model block the authority is `index_model.rules`): every row of a labelled rule holds exactly one
//! `lab(<integer id>)` (carrier 2), ids unique in the model; a row in carrier 1's form is refused by name.
//!
//! These are PROBE models, not the writer's: the writer's rank factorisation, label rows and index model are its
//! own.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, LazyLock};

use feynkit_graph::{DiagramVertex, FeynmanDiagram, NumeratorInterface, contains_ufo_lab};
use feynkit_model::Model;
use serde_json::{Value, json};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    parser::ParseSettings,
    symbol,
};

/// The name of the label head (namespace `UFO`, as every symbol of a model's structures).
pub const LABEL_HEAD: &str = "lab";

/// The stamp put into the name of every graph generated with the rewrite switched off (a diagnostic only, never a
/// production DOT): the checker refuses a graph carrying it unless told otherwise.
pub const NO_REWRITE_STAMP: &str = "NOREWRITE";

/// The label head `UFO::lab`.
pub fn label_symbol() -> Symbol {
    static SYM: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::lab"));
    *SYM
}

/// The one carrier: carrier 2 (carrier 1 is refused).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Carrier {
    /// Carrier 2: `lab(<id>)`, left untouched by the generator.
    Bare,
}

impl Carrier {
    pub fn number(self) -> u8 {
        match self {
            Self::Bare => 2,
        }
    }
}

/// How the rows of a labelled rule are written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// One row per colour structure, couplings as the model writes them.
    Written,
    /// One row per Lorentz column (the colour combination of the column), one coupling per row.
    Factorised,
}

/// A refusal, by name.
#[derive(Debug, thiserror::Error)]
pub enum ProbeError {
    #[error("the model: {0}")]
    Model(String),
    #[error("rule {rule}: {detail}")]
    Rule { rule: String, detail: String },
    #[error(
        "rule {rule}, Lorentz column {column}: coupling {coupling} is not an exact rational multiple of {reference} \
         ({detail}): the column is not factorisable (refused)"
    )]
    NotFactorisable {
        rule: String,
        column: String,
        coupling: String,
        reference: String,
        detail: String,
    },
    #[error(
        "rule {rule}, Lorentz column {column}: rows x couplings with every label set to 1 differ from the source \
         model's colour x Lorentz matrix (difference {difference}) (refused)"
    )]
    MatrixMismatch {
        rule: String,
        column: String,
        difference: String,
    },
    #[error("label id {id} is used by two rows (rule {first} and rule {second}): ids are unique in a model (refused)")]
    DuplicateLabelId { id: i64, first: String, second: String },
    #[error("rule {rule}, row {row}: {detail} (refused)")]
    LabelRow {
        rule: String,
        row: usize,
        detail: String,
    },
    #[error("graph {graph}, vertex {vertex} (rule {rule}): {detail} (refused)")]
    Rewrite {
        graph: String,
        vertex: usize,
        rule: String,
        detail: String,
    },
    #[error("DOT {graph}: {kind}: {detail} (refused)")]
    Check {
        graph: String,
        kind: &'static str,
        detail: String,
    },
}

/// Parse a structure or coupling expression of a format-2 model as FeynKit's model reader does (namespace `UFO`).
pub fn parse_ufo(text: &str) -> Result<Atom, String> {
    let normalized = text
        .replace("**", "^")
        .replace("cmath.sqrt", "sqrt")
        .replace("cmath.pi", "pi")
        .replace("math.sqrt", "sqrt")
        .replace("math.pi", "pi");
    Atom::parse(&normalized, "UFO", ParseSettings::default())
        .map_err(|e| format!("cannot parse {text:?}: {e}"))
}

fn is_ufo(symbol: Symbol, name: &str) -> bool {
    symbol.get_stripped_name() == name
        && (symbol.get_namespace() == "UFO" || symbol.get_namespace().starts_with("UFO::"))
}

fn rule_err(rule: &str, detail: impl Into<String>) -> ProbeError {
    ProbeError::Rule {
        rule: rule.to_owned(),
        detail: detail.into(),
    }
}

/// The vertex rules of a model file, by name.
fn rules_by_name(model: &Value) -> Result<BTreeMap<String, &Value>, ProbeError> {
    let rules = model
        .get("vertex_rules")
        .and_then(Value::as_array)
        .ok_or_else(|| ProbeError::Model("no vertex_rules".into()))?;
    let mut out = BTreeMap::new();
    for r in rules {
        let name = r
            .get("name")
            .and_then(Value::as_str)
            .ok_or_else(|| ProbeError::Model("a vertex rule without name".into()))?;
        if out.insert(name.to_owned(), r).is_some() {
            return Err(ProbeError::Model(format!("two vertex rules named {name}")));
        }
    }
    Ok(out)
}

fn named_texts(model: &Value, key: &str, field: &str) -> Result<BTreeMap<String, String>, ProbeError> {
    let list = model
        .get(key)
        .and_then(Value::as_array)
        .ok_or_else(|| ProbeError::Model(format!("no {key}")))?;
    let mut out = BTreeMap::new();
    for item in list {
        let name = item
            .get("name")
            .and_then(Value::as_str)
            .ok_or_else(|| ProbeError::Model(format!("an entry of {key} without name")))?;
        let text = item
            .get(field)
            .and_then(Value::as_str)
            .ok_or_else(|| ProbeError::Model(format!("{key} {name}: no string {field:?}")))?;
        out.insert(name.to_owned(), text.to_owned());
    }
    Ok(out)
}

fn strings(rule: &str, value: &Value, field: &str) -> Result<Vec<String>, ProbeError> {
    value
        .get(field)
        .and_then(Value::as_array)
        .ok_or_else(|| rule_err(rule, format!("no array {field:?}")))?
        .iter()
        .map(|x| {
            x.as_str()
                .map(str::to_owned)
                .ok_or_else(|| rule_err(rule, format!("{field}: not a string")))
        })
        .collect()
}

/// The coupling matrix `couplings[colour row][Lorentz column]` of a rule (`None` for null).
fn coupling_matrix(rule: &str, value: &Value) -> Result<Vec<Vec<Option<String>>>, ProbeError> {
    let rows = value
        .get("couplings")
        .and_then(Value::as_array)
        .ok_or_else(|| rule_err(rule, "no couplings"))?;
    rows.iter()
        .map(|row| {
            row.as_array()
                .ok_or_else(|| rule_err(rule, "a coupling row is not an array"))?
                .iter()
                .map(|c| match c {
                    Value::Null => Ok(None),
                    Value::String(s) => Ok(Some(s.clone())),
                    _ => Err(rule_err(rule, "a coupling entry is neither null nor a name")),
                })
                .collect()
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------------------------------
// The probe models
// ---------------------------------------------------------------------------------------------------------------------

/// One labelled rule of a probe model: its name and the first label id (the rows take `id, id + 1, ..`).
#[derive(Debug, Clone)]
pub struct ProbeRule {
    pub rule: String,
    pub first_id: i64,
}

/// What to build.
#[derive(Debug, Clone)]
pub struct ProbeSpec {
    /// `None`: no label (the baseline, or the source model's rows).
    pub carrier: Option<Carrier>,
    pub form: Form,
    pub rules: Vec<ProbeRule>,
}

/// A built probe model.
#[derive(Debug, Clone)]
pub struct ProbeModel {
    /// The model file's text (JSON).
    pub text: String,
    /// Per labelled rule: rows (colour text, label id), Lorentz columns, the coupling per (row, column), the
    /// carrier-1 number.
    pub report: Value,
}

fn number_atom_ratio(c: &Atom, g: &Atom) -> Option<Atom> {
    // c = r g with r a number: split both into (number, rest) on their product form
    fn split(a: &Atom) -> (Atom, Atom) {
        match a.as_view() {
            AtomView::Mul(m) => {
                let mut num = Atom::num(1);
                let mut rest = Atom::num(1);
                for f in m.iter() {
                    if let AtomView::Num(_) = f {
                        num = num * f.to_owned();
                    } else {
                        rest = rest * f.to_owned();
                    }
                }
                (num, rest)
            }
            AtomView::Num(_) => (a.clone(), Atom::num(1)),
            _ => (Atom::num(1), a.clone()),
        }
    }
    let (nc, rc) = split(&c.expand());
    let (ng, rg) = split(&g.expand());
    if rc != rg || ng.is_zero() {
        return None;
    }
    let r = nc / ng;
    matches!(r.as_view(), AtomView::Num(_)).then_some(r)
}

/// The factorised rows of a rule: per Lorentz column `j`, the reference coupling `g_j` (the first non-null entry of
/// the column in row order) and the colour combination `sum_i (M_ij / g_j) C_i`, each ratio an exact number checked
/// from the coupling expressions (`M_ij - r g_j` expands to zero), else refused.
pub fn factorise(
    rule: &str,
    value: &Value,
    couplings: &BTreeMap<String, String>,
) -> Result<Vec<(String, String, Vec<(usize, Atom)>)>, ProbeError> {
    let colours = strings(rule, value, "color_structures")?;
    let lorentz = strings(rule, value, "lorentz_structures")?;
    let matrix = coupling_matrix(rule, value)?;
    if matrix.len() != colours.len() || matrix.iter().any(|r| r.len() != lorentz.len()) {
        return Err(rule_err(rule, "the coupling matrix is not colour x Lorentz"));
    }
    let expr = |name: &str| -> Result<Atom, ProbeError> {
        let text = couplings
            .get(name)
            .ok_or_else(|| rule_err(rule, format!("coupling {name} not in the model")))?;
        parse_ufo(text).map_err(|e| rule_err(rule, e))
    };
    let mut rows = Vec::new();
    for (j, l) in lorentz.iter().enumerate() {
        let entries: Vec<(usize, &String)> = matrix
            .iter()
            .enumerate()
            .filter_map(|(i, row)| row[j].as_ref().map(|c| (i, c)))
            .collect();
        let Some((_, reference)) = entries.first() else {
            return Err(rule_err(rule, format!("Lorentz column {l} has no coupling")));
        };
        let g = expr(reference)?;
        let mut combination = Vec::new();
        for (i, c) in &entries {
            let ci = expr(c)?;
            let r = number_atom_ratio(&ci, &g).ok_or_else(|| ProbeError::NotFactorisable {
                rule: rule.to_owned(),
                column: l.clone(),
                coupling: (*c).clone(),
                reference: (*reference).clone(),
                detail: "the expressions differ by more than a number".into(),
            })?;
            if !(ci.clone() - r.clone() * g.clone()).expand().is_zero() {
                return Err(ProbeError::NotFactorisable {
                    rule: rule.to_owned(),
                    column: l.clone(),
                    coupling: (*c).clone(),
                    reference: (*reference).clone(),
                    detail: format!("{c} - ({r}) {reference} does not expand to zero"),
                });
            }
            combination.push((*i, r));
        }
        rows.push((l.clone(), (*reference).clone(), combination));
    }
    Ok(rows)
}

fn label_text(carrier: Carrier, id: i64) -> String {
    match carrier {
        Carrier::Bare => format!("lab({id})"),
    }
}

/// Build a probe model from a source model file (module documentation). Everything but the labelled rules'
/// `color_structures` and `couplings` (and, factorised, the row structure) is the source's, value for value.
pub fn probe_model(source_text: &str, spec: &ProbeSpec) -> Result<ProbeModel, ProbeError> {
    let mut model: Value =
        serde_json::from_str(source_text).map_err(|e| ProbeError::Model(format!("not JSON: {e}")))?;
    let _lorentz = named_texts(&model, "lorentz_structures", "structure")?;
    let couplings = named_texts(&model, "couplings", "expression")?;
    let mut report = serde_json::Map::new();
    let mut ids_seen: BTreeMap<i64, String> = BTreeMap::new();
    let mut new_rules: BTreeMap<String, Value> = BTreeMap::new();
    {
        let rules = rules_by_name(&model)?;
        for pr in &spec.rules {
            let value = *rules.get(&pr.rule).ok_or_else(|| rule_err(&pr.rule, "not in the model"))?;
            let colours = strings(&pr.rule, value, "color_structures")?;
            let lorentz_names = strings(&pr.rule, value, "lorentz_structures")?;
            let (row_texts, matrix): (Vec<String>, Vec<Vec<Option<String>>>) = match spec.form {
                Form::Written => (colours.clone(), coupling_matrix(&pr.rule, value)?),
                Form::Factorised => {
                    let rows = factorise(&pr.rule, value, &couplings)?;
                    let mut texts = Vec::new();
                    let mut matrix = Vec::new();
                    for (j, (_, reference, combination)) in rows.iter().enumerate() {
                        let terms: Vec<String> = combination
                            .iter()
                            .map(|(i, r)| format!("({r})*({})", colours[*i]))
                            .collect();
                        texts.push(terms.join("+"));
                        let mut m = vec![None; lorentz_names.len()];
                        m[j] = Some(reference.clone());
                        matrix.push(m);
                    }
                    (texts, matrix)
                }
            };
            let mut rows_out = Vec::new();
            let mut colour_out = Vec::new();
            for (k, text) in row_texts.iter().enumerate() {
                match spec.carrier {
                    None => {
                        colour_out.push(text.clone());
                        rows_out.push(json!({"colour": text, "label": Value::Null}));
                    }
                    Some(carrier) => {
                        let id = pr.first_id + k as i64;
                        if let Some(first) = ids_seen.insert(id, pr.rule.clone()) {
                            return Err(ProbeError::DuplicateLabelId {
                                id,
                                first,
                                second: pr.rule.clone(),
                            });
                        }
                        colour_out.push(format!("({text})*{}", label_text(carrier, id)));
                        rows_out.push(json!({"colour": text, "label": id}));
                    }
                }
            }
            let mut new = value.clone();
            new["color_structures"] = json!(colour_out);
            new["couplings"] = json!(matrix);
            new_rules.insert(pr.rule.clone(), new);
            report.insert(
                pr.rule.clone(),
                json!({
                    "form": match spec.form { Form::Written => "written", Form::Factorised => "factorised" },
                    "carrier": spec.carrier.map(Carrier::number),
                    "rows": rows_out,
                    "lorentz": lorentz_names,
                    "couplings": matrix,
                }),
            );
        }
    }
    if let Some(list) = model.get_mut("vertex_rules").and_then(Value::as_array_mut) {
        for r in list.iter_mut() {
            if let Some(name) = r.get("name").and_then(Value::as_str) {
                if let Some(new) = new_rules.remove(name) {
                    *r = new;
                }
            }
        }
    }
    let text = serde_json::to_string_pretty(&model).expect("JSON");
    Ok(ProbeModel {
        text,
        report: Value::Object(report),
    })
}

/// Every `lab(..)` set to 1.
pub fn labels_to_one(atom: &Atom) -> Atom {
    atom.replace_map(|term, _, out| {
        if let AtomView::Fun(f) = term {
            if is_ufo(f.get_symbol(), LABEL_HEAD) {
                **out = Atom::num(1);
            }
        }
    })
}

/// The value of a rule `sum_{row, col} coupling(row, col) * row * col` with the couplings as their expressions and
/// the Lorentz structures as their text (`labels` false: every label set to 1), expanded.
pub fn expanded_rule_value(model: &Value, rule: &str, labels: bool) -> Result<Atom, ProbeError> {
    let rules = rules_by_name(model)?;
    let value = *rules.get(rule).ok_or_else(|| rule_err(rule, "not in the model"))?;
    let lorentz = named_texts(model, "lorentz_structures", "structure")?;
    let couplings = named_texts(model, "couplings", "expression")?;
    let colours = strings(rule, value, "color_structures")?;
    let names = strings(rule, value, "lorentz_structures")?;
    let matrix = coupling_matrix(rule, value)?;
    let mut sum = Atom::num(0);
    for (i, c) in colours.iter().enumerate() {
        let colour = parse_ufo(c).map_err(|e| rule_err(rule, e))?;
        let colour = if labels { colour } else { labels_to_one(&colour) };
        for (j, l) in names.iter().enumerate() {
            if let Some(name) = &matrix[i][j] {
                let g = parse_ufo(couplings.get(name).ok_or_else(|| rule_err(rule, format!("no coupling {name}")))?)
                    .map_err(|e| rule_err(rule, e))?;
                let lt = parse_ufo(lorentz.get(l).ok_or_else(|| rule_err(rule, format!("no Lorentz {l}")))?)
                    .map_err(|e| rule_err(rule, e))?;
                sum = sum + g * colour.clone() * lt;
            }
        }
    }
    Ok(sum.expand())
}

/// Per Lorentz column `j` of the SOURCE rule: `sum_rows coupling(row, j) row` of the probe rule (labels set to 1)
/// minus `sum_i M_ij C_i` of the source rule, expanded, must be zero (couplings as their expressions, colour
/// structures as parsed). The probe rule's Lorentz structures must be the source's, in the same order.
pub fn check_rule_matrix(source: &Value, probe: &Value, rule: &str) -> Result<(), ProbeError> {
    let column = |model: &Value| -> Result<Vec<(String, Atom)>, ProbeError> {
        let rules = rules_by_name(model)?;
        let value = *rules.get(rule).ok_or_else(|| rule_err(rule, "not in the model"))?;
        let couplings = named_texts(model, "couplings", "expression")?;
        let colours = strings(rule, value, "color_structures")?;
        let names = strings(rule, value, "lorentz_structures")?;
        let matrix = coupling_matrix(rule, value)?;
        if matrix.len() != colours.len() || matrix.iter().any(|r| r.len() != names.len()) {
            return Err(rule_err(rule, "the coupling matrix is not colour x Lorentz"));
        }
        let mut out = Vec::new();
        for (j, l) in names.iter().enumerate() {
            let mut sum = Atom::num(0);
            for (i, c) in colours.iter().enumerate() {
                if let Some(name) = &matrix[i][j] {
                    let g = parse_ufo(
                        couplings
                            .get(name)
                            .ok_or_else(|| rule_err(rule, format!("no coupling {name}")))?,
                    )
                    .map_err(|e| rule_err(rule, e))?;
                    sum = sum + g * labels_to_one(&parse_ufo(c).map_err(|e| rule_err(rule, e))?);
                }
            }
            out.push((l.clone(), sum.expand()));
        }
        Ok(out)
    };
    let a = column(source)?;
    let b = column(probe)?;
    if a.iter().map(|x| &x.0).ne(b.iter().map(|x| &x.0)) {
        return Err(rule_err(rule, "the probe rule's Lorentz structures are not the source's"));
    }
    for ((l, x), (_, y)) in a.iter().zip(&b) {
        let d = (x.clone() - y.clone()).expand();
        if !d.is_zero() {
            return Err(ProbeError::MatrixMismatch {
                rule: rule.to_owned(),
                column: l.clone(),
                difference: d.to_string(),
            });
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------------
// The label table
// ---------------------------------------------------------------------------------------------------------------------

/// The labels of one rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LabelledRule {
    /// Label ids, one per row, in row order.
    pub ids: Vec<i64>,
}

/// The label table of a model (module documentation).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LabelTable {
    pub carrier: Carrier,
    pub rules: BTreeMap<String, LabelledRule>,
}

impl LabelTable {
    /// The rule of a label id.
    pub fn rule_of(&self, id: i64) -> Option<&str> {
        self.rules
            .iter()
            .find(|(_, r)| r.ids.contains(&id))
            .map(|(n, _)| n.as_str())
    }
}

/// The label table read from a model file's `color_structures`; `None` for a model without any label.
pub fn label_table(model: &Value) -> Result<Option<LabelTable>, ProbeError> {
    // a model without any label head in a colour structure has no table (and is not read further here)
    let any = model
        .get("vertex_rules")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|r| r.get("color_structures").and_then(Value::as_array))
        .flatten()
        .any(|c| c.as_str().is_some_and(|s| s.contains(LABEL_HEAD)));
    if !any {
        return Ok(None);
    }
    let mut carrier: Option<(Carrier, String)> = None;
    let mut rules = BTreeMap::new();
    let mut ids_seen: BTreeMap<i64, String> = BTreeMap::new();
    for (name, value) in rules_by_name(model)? {
        let colours = strings(&name, value, "color_structures")?;
        let mut ids = Vec::new();
        let mut labelled_rows = 0;
        for (row, text) in colours.iter().enumerate() {
            if !text.contains(LABEL_HEAD) {
                continue;
            }
            let atom = parse_ufo(text).map_err(|e| rule_err(&name, e))?;
            let mut found = Vec::new();
            atom.as_view().visitor(&mut |v| {
                if let AtomView::Fun(f) = v {
                    if is_ufo(f.get_symbol(), LABEL_HEAD) {
                        found.push(v.to_owned());
                        return false;
                    }
                }
                true
            });
            if found.is_empty() {
                continue;
            }
            labelled_rows += 1;
            let bad = |detail: String| ProbeError::LabelRow {
                rule: name.clone(),
                row: row + 1,
                detail,
            };
            if found.len() != 1 {
                return Err(bad(format!("{} label heads in one row (one wanted)", found.len())));
            }
            // the label must be a factor of the whole row: the row divided by it holds no label and the row
            // expanded holds it to the first power in every term
            let expanded = atom.expand();
            let terms: Vec<AtomView<'_>> = match expanded.as_view() {
                AtomView::Add(a) => a.iter().collect(),
                t => vec![t],
            };
            for t in &terms {
                let mut count = 0;
                let factors: Vec<AtomView<'_>> = match t {
                    AtomView::Mul(m) => m.iter().collect(),
                    f => vec![*f],
                };
                for f in factors {
                    match f {
                        AtomView::Fun(g) if is_ufo(g.get_symbol(), LABEL_HEAD) => count += 1,
                        AtomView::Pow(p) => {
                            if let AtomView::Fun(g) = p.get_base_exp().0 {
                                if is_ufo(g.get_symbol(), LABEL_HEAD) {
                                    count += 2;
                                }
                            }
                        }
                        _ => {}
                    }
                }
                if count != 1 {
                    return Err(bad(format!("a term of the expanded row holds the label {count} times (once wanted)")));
                }
            }
            let AtomView::Fun(f) = found[0].as_view() else {
                unreachable!("found holds functions");
            };
            let args: Vec<AtomView<'_>> = f.iter().collect();
            let id = args
                .first()
                .and_then(|a| i64::try_from(*a).ok())
                .ok_or_else(|| bad(format!("{}: the first argument is not an integer id", found[0])))?;
            let this = match args.len() {
                1 => Carrier::Bare,
                2 => {
                    // carrier 1's row: removed, refused by name, never read
                    return Err(bad(format!(
                        "carrier1_label: {} is carrier 1's form lab(<id>,dummy(n)); the carrier is carrier 2, \
                         lab(<id>) (refused)",
                        found[0]
                    )));
                }
                _ => return Err(bad(format!("{}: one argument wanted", found[0]))),
            };
            match &carrier {
                None => carrier = Some((this, name.clone())),
                Some((c, first)) if *c != this => {
                    return Err(bad(format!(
                        "carrier {} while rule {first} has carrier {}: one carrier per model",
                        this.number(),
                        c.number()
                    )));
                }
                _ => {}
            }
            if let Some(first) = ids_seen.insert(id, name.clone()) {
                return Err(ProbeError::DuplicateLabelId {
                    id,
                    first,
                    second: name.clone(),
                });
            }
            ids.push(id);
        }
        if labelled_rows == 0 {
            continue;
        }
        if labelled_rows != colours.len() {
            return Err(rule_err(
                &name,
                format!("{labelled_rows} of {} rows labelled: all or none (refused)", colours.len()),
            ));
        }
        rules.insert(name, LabelledRule { ids });
    }
    Ok(carrier.map(|(carrier, _)| LabelTable { carrier, rules }))
}

// ---------------------------------------------------------------------------------------------------------------------
// The rewrite
// ---------------------------------------------------------------------------------------------------------------------

fn label(id: i64, vertex: i64) -> Atom {
    FunctionBuilder::new(label_symbol())
        .add_arg(Atom::num(id))
        .add_arg(Atom::num(vertex))
        .finish()
}

/// `lab(<id>)` (carrier 2, THE carrier) becomes `lab(<id>, v)` in every vertex numerator of a labelled rule, `v`
/// the vertex id; a label in any other numerator, a label of another rule, or a label of any other form (carrier
/// 1's included) is refused by name. The graph numerator is rebuilt by FeynKit as the product
/// of the fragments and the diagram re-validated. A diagram without an occurrence of a labelled rule has no fragment
/// to replace: after the same refusals it is returned as it is, validated by FeynKit (`FeynmanDiagram::validate`,
/// free when already done); its graph numerator is the product of its fragments as FeynKit built it.
pub fn rewrite_diagram(diagram: FeynmanDiagram, table: &LabelTable) -> Result<FeynmanDiagram, ProbeError> {
    let graph = diagram.name().to_owned();
    let model = diagram.model_arc();
    let mut changed = Vec::new();
    for (vid, vertex) in diagram.vertices() {
        let rule = match vertex.interaction {
            Some(r) => model
                .vertex_rule_by_id(r)
                .map_err(|e| ProbeError::Model(e.to_string()))?
                .name
                .clone(),
            None => String::new(),
        };
        let err = |detail: String| ProbeError::Rewrite {
            graph: graph.clone(),
            vertex: vid.0,
            rule: rule.clone(),
            detail,
        };
        let Some(lr) = table.rules.get(&rule) else {
            let cached = NumeratorInterface::cached_fragment_export(&vertex.numerator);
            if cached.has_ufo_lab && cached.uncooked.contains_symbol(label_symbol()) {
                return Err(err("a label in the numerator of an unlabelled rule".into()));
            }
            continue;
        };
        let (expr, interface) = NumeratorInterface::export(&vertex.numerator);
        let v = i64::try_from(vid.0).map_err(|_| err("vertex id overflow".into()))?;
        let mut problem = None;
        let mut seen = BTreeSet::new();
        let new = expr.replace_map(|term, _, out| {
            if problem.is_some() {
                return;
            }
            let AtomView::Fun(f) = term else { return };
            if !is_ufo(f.get_symbol(), LABEL_HEAD) {
                return;
            }
            let args: Vec<AtomView<'_>> = f.iter().collect();
            let Some(id) = args.first().and_then(|a| i64::try_from(*a).ok()) else {
                problem = Some(format!("{term}: no integer id"));
                return;
            };
            if !lr.ids.contains(&id) {
                problem = Some(format!("{term}: id {id} is not a label of this rule"));
                return;
            }
            match (table.carrier, args.len()) {
                (Carrier::Bare, 1) => {}
                _ => {
                    problem = Some(format!("{term}: not of the carrier-{} form", table.carrier.number()));
                    return;
                }
            }
            seen.insert(id);
            **out = label(id, v);
        });
        if let Some(p) = problem {
            return Err(err(p));
        }
        let wanted: BTreeSet<i64> = lr.ids.iter().copied().collect();
        if seen != wanted {
            return Err(err(format!("labels {seen:?} where the rule has {wanted:?}")));
        }
        let tensor = NumeratorInterface::admit(new, interface)
            .map_err(|e| err(format!("FeynKit does not admit the rewritten numerator: {e}")))?;
        changed.push((vid, tensor));
    }
    for (eid, _, edge) in diagram.edges() {
        let cached = NumeratorInterface::cached_fragment_export(&edge.numerator);
        if cached.has_ufo_lab && cached.uncooked.contains_symbol(label_symbol()) {
            return Err(ProbeError::Rewrite {
                graph,
                vertex: usize::MAX,
                rule: format!("edge {}", eid.0),
                detail: "a label in an edge numerator".into(),
            });
        }
    }
    if changed.is_empty() {
        // no fragment replaced: rebuilding the product of the unchanged fragments would give the graph numerator
        // FeynKit already holds
        diagram.validate().map_err(|e| ProbeError::Rewrite {
            graph,
            vertex: usize::MAX,
            rule: String::new(),
            detail: format!("FeynKit refuses the graph: {e}"),
        })?;
        return Ok(diagram);
    }
    diagram
        .with_numerator_fragments(changed, std::iter::empty())
        .map_err(|e| ProbeError::Rewrite {
            graph,
            vertex: usize::MAX,
            rule: String::new(),
            detail: format!("FeynKit refuses the rebuilt graph numerator: {e}"),
        })
}

// ---------------------------------------------------------------------------------------------------------------------
// The DOT checker
// ---------------------------------------------------------------------------------------------------------------------

/// What the checker found in one DOT.
#[derive(Debug, Clone, Default)]
pub struct DotLabels {
    /// Per labelled occurrence (DOT vertex id): its rule and its label ids.
    pub occurrences: BTreeMap<i64, (String, BTreeSet<i64>)>,
}

impl DotLabels {
    pub fn to_json(&self) -> Value {
        json!(self
            .occurrences
            .iter()
            .map(|(v, (rule, ids))| json!({"vertex": v, "rule": rule, "labels": ids}))
            .collect::<Vec<_>>())
    }
}

/// The labels of a numerator: every `lab` head, with its arguments.
fn labels_in(expr: &Atom) -> Vec<Atom> {
    let mut found = Vec::new();
    expr.as_view().visitor(&mut |v| {
        if let AtomView::Fun(f) = v {
            if is_ufo(f.get_symbol(), LABEL_HEAD) {
                found.push(v.to_owned());
                return false;
            }
        }
        true
    });
    found
}

/// The DOT checker (module documentation): the DOT read by FeynKit (which validates it, the graph numerator equal
/// to the product of the fragments included), then refused by name: a graph stamped [`NO_REWRITE_STAMP`] (unless
/// `allow_no_rewrite`); at an occurrence of a labelled rule anything but exactly its rule's ids, each in every term of
/// the expanded vertex numerator exactly once, as `lab(<id>, <own DOT vertex id>)` with integer arguments; a label
/// anywhere else (an unlabelled rule, an edge); a one-argument or index-tagged label; two occurrences sharing an
/// integer; a graph numerator whose labels are not those of the fragments. `table` `None`: no label anywhere.
pub fn check_dot(
    text: &str,
    model: &Arc<Model>,
    table: Option<&LabelTable>,
    allow_no_rewrite: bool,
) -> Result<DotLabels, ProbeError> {
    let parsed = crate::group_graphs::dot::parse(text).map_err(|e| ProbeError::Check {
        graph: "?".into(),
        kind: "unreadable",
        detail: e.to_string(),
    })?;
    let graph = parsed
        .graph
        .get("feynkit_name")
        .cloned()
        .unwrap_or_else(|| "?".to_owned());
    let check = |kind: &'static str, detail: String| ProbeError::Check {
        graph: graph.clone(),
        kind,
        detail,
    };
    refuse_no_rewrite(&graph, allow_no_rewrite)?;
    // DOT vertex ids by FeynKit vertex name
    let mut dot_ids: BTreeMap<String, i64> = BTreeMap::new();
    for (node, at) in &parsed.nodes {
        if at.get("interaction").is_none() {
            continue;
        }
        let id = at
            .get("id")
            .and_then(|s| s.parse::<i64>().ok())
            .ok_or_else(|| check("no_vertex_id", format!("node {node} has no integer id")))?;
        let name = at.get("feynkit_name").cloned().unwrap_or_else(|| node.clone());
        dot_ids.insert(name, id);
    }
    let diagram = FeynmanDiagram::from_dot(model.clone(), text)
        .map_err(|e| check("feynkit_refuses", e.to_string()))?;
    check_labels(&diagram, model, &graph, &dot_ids, table, None)
}

/// [`check_dot`] on a diagram held in memory, without writing its DOT and reading it back: the same checks, the same
/// refusals by the same names. `graph` is the name its DOT carries (`feynkit_name`: the graph id in
/// `group_graphs::for_each_graph`); the DOT vertex id of a vertex is its FeynKit vertex id (what
/// `FeynmanDiagram::to_dot` writes); FeynKit's validation is the diagram's own (`FeynmanDiagram::validate`, free
/// when already done), against the diagram's own model.
pub fn check_diagram(
    diagram: &FeynmanDiagram,
    graph: &str,
    table: Option<&LabelTable>,
    allow_no_rewrite: bool,
) -> Result<DotLabels, ProbeError> {
    check_diagram_with_graph_numerator(diagram, graph, table, allow_no_rewrite, None)
}

/// [`check_diagram`] reusing an already-uncooked graph numerator expression when available
/// (for example from [`FeynmanDiagram::to_dot_with_canonical_chunks`]), avoiding a second
/// full-product `NumeratorInterface::export`.
pub fn check_diagram_with_graph_numerator(
    diagram: &FeynmanDiagram,
    graph: &str,
    table: Option<&LabelTable>,
    allow_no_rewrite: bool,
    graph_numerator: Option<&Atom>,
) -> Result<DotLabels, ProbeError> {
    let check = |kind: &'static str, detail: String| ProbeError::Check {
        graph: graph.to_owned(),
        kind,
        detail,
    };
    refuse_no_rewrite(graph, allow_no_rewrite)?;
    // DOT vertex ids by FeynKit vertex name: the nodes `to_dot` writes with an interaction, `id` the vertex id
    let mut dot_ids: BTreeMap<String, i64> = BTreeMap::new();
    for (vid, vertex) in diagram.vertices() {
        if vertex.interaction.is_none() {
            continue;
        }
        let id = i64::try_from(vid.0)
            .map_err(|_| check("no_vertex_id", format!("node v{} has no integer id", vid.0)))?;
        dot_ids.insert(vertex.name.clone(), id);
    }
    diagram
        .validate()
        .map_err(|e| check("feynkit_refuses", e.to_string()))?;
    check_labels(diagram, diagram.model(), graph, &dot_ids, table, graph_numerator)
}

/// The refusal of a graph stamped [`NO_REWRITE_STAMP`] (unless `allow_no_rewrite`).
fn refuse_no_rewrite(graph: &str, allow_no_rewrite: bool) -> Result<(), ProbeError> {
    if graph.contains(NO_REWRITE_STAMP) && !allow_no_rewrite {
        return Err(ProbeError::Check {
            graph: graph.to_owned(),
            kind: "rewrite_off_stamp",
            detail:
                "the graph was generated with the label rewrite switched off (a diagnostic only)"
                    .into(),
        });
    }
    Ok(())
}

/// One vertex of a checked diagram: its cached numerator export and the labels in it.
struct VertexLabels<'a> {
    vertex: &'a DiagramVertex,
    cached: Arc<feynkit_graph::CachedFragmentExport>,
    labels: Vec<Atom>,
}

/// The label checks shared by [`check_dot`] and [`check_diagram`], on a diagram FeynKit has validated, in this order:
/// two occurrences sharing an integer; a label at a vertex of an unlabelled rule, then in an edge numerator; every
/// occurrence of a labelled rule; the labels of the graph numerator. `graph` names the graph in a refusal; `dot_ids`
/// gives the DOT vertex id of a vertex by its FeynKit name; `model` is the one the diagram was read or built with.
fn check_labels(
    diagram: &FeynmanDiagram,
    model: &Model,
    graph: &str,
    dot_ids: &BTreeMap<String, i64>,
    table: Option<&LabelTable>,
    pre_exported_graph_numerator: Option<&Atom>,
) -> Result<DotLabels, ProbeError> {
    let check = |kind: &'static str, detail: String| ProbeError::Check {
        graph: graph.to_owned(),
        kind,
        detail,
    };
    let vertices: Vec<VertexLabels<'_>> = diagram
        .vertices()
        .map(|(_, vertex)| {
            let cached = NumeratorInterface::cached_fragment_export(&vertex.numerator);
            let labels = if cached.has_ufo_lab {
                labels_in(&cached.uncooked)
            } else {
                Vec::new()
            };
            VertexLabels {
                vertex,
                cached,
                labels,
            }
        })
        .collect();
    let mut out = DotLabels::default();
    // first: two occurrences sharing a label integer
    let mut integer_at: BTreeMap<i64, &str> = BTreeMap::new();
    for v in &vertices {
        if v.labels.is_empty() {
            continue;
        }
        let mut integers = BTreeSet::new();
        for l in &v.labels {
            if let AtomView::Fun(f) = l.as_view() {
                if let Some(Ok(k)) = f.iter().nth(1).map(i64::try_from) {
                    integers.insert(k);
                }
            }
        }
        for k in integers {
            if let Some(other) = integer_at.insert(k, v.vertex.name.as_str()) {
                return Err(check(
                    "shared_integer",
                    format!(
                        "the label integer {k} at the two occurrences {other} and {}",
                        v.vertex.name
                    ),
                ));
            }
        }
    }
    let rule_of = |vertex: &DiagramVertex| -> Result<&str, ProbeError> {
        Ok(match vertex.interaction {
            Some(r) => model
                .vertex_rule_by_id(r)
                .map_err(|e| check("model", e.to_string()))?
                .name
                .as_str(),
            None => "",
        })
    };
    // second: a label anywhere but at an occurrence of a labelled rule (an unlabelled rule, an edge)
    let mut rules = Vec::with_capacity(vertices.len());
    for v in &vertices {
        let rule = rule_of(v.vertex)?;
        if table.and_then(|t| t.rules.get(rule)).is_none()
            && let Some(l) = v.labels.first()
        {
            return Err(check(
                "label_elsewhere",
                format!(
                    "{l} at vertex {} of the unlabelled rule {rule:?}",
                    v.vertex.name
                ),
            ));
        }
        rules.push(rule);
    }
    for (eid, _, edge) in diagram.edges() {
        let cached = NumeratorInterface::cached_fragment_export(&edge.numerator);
        if cached.has_ufo_lab
            && let Some(l) = labels_in(&cached.uncooked).first()
        {
            return Err(check("label_elsewhere", format!("{l} in the numerator of edge {}", eid.0)));
        }
    }
    // then every occurrence of a labelled rule
    let mut fragment_labels: BTreeSet<Atom> = BTreeSet::new();
    for (v, &rule) in vertices.iter().zip(&rules) {
        let Some(lr) = table.and_then(|t| t.rules.get(rule)) else {
            continue;
        };
        let vertex = v.vertex;
        let own = *dot_ids
            .get(&vertex.name)
            .ok_or_else(|| check("no_vertex_id", format!("vertex {} not among the DOT's nodes", vertex.name)))?;
        let mut ids = BTreeSet::new();
        for l in &v.labels {
            let AtomView::Fun(f) = l.as_view() else { unreachable!() };
            let args: Vec<AtomView<'_>> = f.iter().collect();
            match args.as_slice() {
                [_] => return Err(check("one_argument_label", format!("{l} at vertex {own}"))),
                [id, at] => {
                    let (Ok(id), Ok(at)) = (i64::try_from(*id), i64::try_from(*at)) else {
                        return Err(check("index_tagged_label", format!("{l} at vertex {own}: arguments not integers")));
                    };
                    if !lr.ids.contains(&id) {
                        return Err(check(
                            "foreign_label",
                            format!("{l} at vertex {own}: id {id} is not a label of rule {rule}"),
                        ));
                    }
                    if at != own {
                        return Err(check(
                            "wrong_vertex",
                            format!("{l} at vertex {own}: the label names vertex {at}"),
                        ));
                    }
                    ids.insert(id);
                }
                _ => return Err(check("malformed_label", format!("{l} at vertex {own}"))),
            }
            fragment_labels.insert(l.clone());
        }
        let wanted: BTreeSet<i64> = lr.ids.iter().copied().collect();
        if ids != wanted {
            let missing: Vec<i64> = wanted.difference(&ids).copied().collect();
            return Err(check(
                "missing_label",
                format!("vertex {own} (rule {rule}) holds labels {ids:?}, the rule has {wanted:?} (missing {missing:?})"),
            ));
        }
        // every term of the expanded numerator: exactly one label
        let expanded = v.cached.uncooked.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            t => vec![t],
        };
        for t in terms {
            let n = labels_in(&t.to_owned()).len()
                + match t {
                    AtomView::Mul(m) => m
                        .iter()
                        .filter(|f| matches!(f, AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Fun(g) if is_ufo(g.get_symbol(), LABEL_HEAD))))
                        .count(),
                    _ => 0,
                };
            if n != 1 {
                return Err(check(
                    "label_count_per_term",
                    format!("vertex {own} (rule {rule}): a term of the expanded numerator holds {n} labels (one wanted)"),
                ));
            }
        }
        if out.occurrences.insert(own, (rule.to_owned(), ids)).is_some() {
            return Err(check("shared_integer", format!("two occurrences with the vertex integer {own}")));
        }
    }
    let exported_owned;
    let graph_numerator = match pre_exported_graph_numerator {
        Some(expr) => expr,
        None => {
            exported_owned = NumeratorInterface::export(diagram.numerator()).0;
            &exported_owned
        }
    };
    if fragment_labels.is_empty() && !contains_ufo_lab(graph_numerator.as_view()) {
        return Ok(out);
    }
    let graph_labels: BTreeSet<Atom> = labels_in(graph_numerator).into_iter().collect();
    if graph_labels != fragment_labels {
        return Err(check(
            "graph_numerator",
            format!(
                "the graph numerator holds labels {} where the fragments hold {}",
                graph_labels.iter().map(|a| a.to_string()).collect::<Vec<_>>().join(" "),
                fragment_labels.iter().map(|a| a.to_string()).collect::<Vec<_>>().join(" ")
            ),
        ));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    //! On the two-gluon graphs through two loops of the written-form probe model of the fixture
    //! `rigid_su2/model_order2_minimal.json.gz` (carrier 2; `S0_G_G_G_G` ids 101-103, `DeltaS1_G_G_G_G` 201-209,
    //! `Delta1_gh_G_Q1_Q1bar` 301): the rewrite of a graph without an occurrence of a labelled rule returns it as it
    //! is, its DOT byte for byte the DOT of the graph numerator rebuilt from its fragments (the rewrite's output
    //! before); the rewrite's refusals hold with and without an occurrence; [`check_diagram`] agrees with
    //! [`check_dot`] on every graph and refuses every planted fault under the name `check_dot` gives it.
    use super::*;
    use std::io::Read;

    use crate::group_graphs::{GroupRequest, Legs, Scheme, dot, for_each_graph_prepared};

    struct TestGraph {
        id: String,
        dot: String,
        diagram: FeynmanDiagram,
    }

    const S0: &str = "S0_G_G_G_G";
    const DS1: &str = "DeltaS1_G_G_G_G";
    const D1: &str = "Delta1_gh_G_Q1_Q1bar";

    fn source_text() -> String {
        let gz: &[u8] = include_bytes!("../tests/fixtures/rigid_su2/model_order2_minimal.json.gz");
        let mut text = String::new();
        flate2::read::GzDecoder::new(gz)
            .read_to_string(&mut text)
            .unwrap();
        text
    }

    /// The written-form probe model with carrier 2: its scheme (rewrite on), FeynKit model and label table.
    fn labelled() -> (Scheme, Arc<Model>, LabelTable) {
        let spec = ProbeSpec {
            carrier: Some(Carrier::Bare),
            form: Form::Written,
            rules: [(S0, 101), (DS1, 201), (D1, 301)]
                .into_iter()
                .map(|(rule, first_id)| ProbeRule {
                    rule: rule.to_owned(),
                    first_id,
                })
                .collect(),
        };
        let text = probe_model(&source_text(), &spec).unwrap().text;
        let scheme = Scheme::from_text(&text).unwrap();
        let model = Model::from_json(&text).unwrap();
        scheme.check_model(&model).unwrap();
        let table = scheme.labels.clone().expect("a labelled model");
        (scheme, Arc::new(model), table)
    }

    fn rewrite_off(scheme: &Scheme) -> Scheme {
        let mut off = scheme.clone();
        off.label_rewrite_off = true;
        off
    }

    /// The graphs of the group `G G` through two loops.
    fn g_g(scheme: &Scheme, model: &Arc<Model>) -> Vec<TestGraph> {
        let request = GroupRequest {
            order: 2,
            legs: Legs::Particles(vec!["G".into(), "G".into()]),
            empty_reason: None,
            one_particle_irreducible: true,
        };
        let mut out = Vec::new();
        for_each_graph_prepared(
            model,
            scheme,
            &request,
            1,
            Arc::new(|d, _| Ok(d.clone())),
            &mut |g, diagram| {
                out.push(TestGraph {
                    id: g.id,
                    dot: g.dot,
                    diagram,
                });
                Ok(())
            },
        )
        .unwrap();
        out
    }

    /// (vertex id, rule) of every interaction vertex.
    fn rules_at(d: &FeynmanDiagram) -> Vec<(i64, String)> {
        d.vertices()
            .filter_map(|(v, vertex)| {
                let rule = d.model().vertex_rule_by_id(vertex.interaction?).unwrap();
                Some((i64::try_from(v.0).unwrap(), rule.name.clone()))
            })
            .collect()
    }

    /// The number of occurrences of a labelled rule.
    fn occurrences(d: &FeynmanDiagram, table: &LabelTable) -> usize {
        rules_at(d)
            .iter()
            .filter(|(_, r)| table.rules.contains_key(r))
            .count()
    }

    /// `lab(<id>)`, a label as the model writes it (before the rewrite).
    fn bare(id: i64) -> Atom {
        FunctionBuilder::new(label_symbol())
            .add_arg(Atom::num(id))
            .finish()
    }

    /// The diagram with vertex numerators replaced (`f(vertex id, numerator)`), the graph numerator rebuilt.
    fn plant(d: &FeynmanDiagram, f: &dyn Fn(i64, Atom) -> Atom) -> FeynmanDiagram {
        let mut changed = Vec::new();
        for (v, vertex) in d.vertices() {
            let (expr, interface) = NumeratorInterface::export(&vertex.numerator);
            let new = f(i64::try_from(v.0).unwrap(), expr.clone());
            if new != expr {
                changed.push((v, NumeratorInterface::admit(new, interface).unwrap()));
            }
        }
        assert!(!changed.is_empty(), "nothing planted");
        d.clone()
            .with_numerator_fragments(changed, std::iter::empty())
            .unwrap()
    }

    /// The diagram with the numerator of its first internal edge multiplied by `factor`, the graph numerator rebuilt.
    fn plant_on_edge(d: &FeynmanDiagram, factor: Atom) -> FeynmanDiagram {
        let (eid, _, edge) = d
            .edges()
            .find(|(_, _, e)| e.external.is_none() && !e.is_dummy)
            .expect("an internal edge");
        let (expr, interface) = NumeratorInterface::export(&edge.numerator);
        let numerator = NumeratorInterface::admit(expr * factor, interface).unwrap();
        d.clone()
            .with_numerator_fragments(std::iter::empty(), vec![(eid, numerator)])
            .unwrap()
    }

    fn kind(e: &ProbeError) -> &'static str {
        match e {
            ProbeError::Check { kind, .. } => *kind,
            other => panic!("not a checker refusal: {other}"),
        }
    }

    /// The rewrite of every graph. Without an occurrence of a labelled rule the diagram comes back as it is: its DOT
    /// is the one of the graph numerator rebuilt from the fragments (what the rewrite returned before), byte for byte.
    /// With one or two occurrences the rewritten graph, whose DOT a second rebuild leaves unchanged. Both checkers
    /// accept every result, with the same occurrences.
    #[test]
    fn rewrite_gives_the_rebuilt_dot_byte_for_byte() {
        let (scheme, model, table) = labelled();
        let raw = g_g(&rewrite_off(&scheme), &model);
        assert_eq!(raw.len(), 137);
        let mut per_count: BTreeMap<usize, usize> = BTreeMap::new();
        for g in &raw {
            let n = occurrences(&g.diagram, &table);
            *per_count.entry(n).or_default() += 1;
            let before = g.diagram.to_dot().unwrap();
            let rewritten = rewrite_diagram(g.diagram.clone(), &table)
                .unwrap_or_else(|e| panic!("{}: {e}", g.id));
            let after = rewritten.to_dot().unwrap();
            let rebuilt = rewritten
                .clone()
                .with_numerator_fragments(std::iter::empty(), std::iter::empty())
                .unwrap()
                .to_dot()
                .unwrap();
            assert_eq!(
                after, rebuilt,
                "{}: the rebuilt graph numerator changes the DOT",
                g.id
            );
            if n == 0 {
                assert_eq!(after, before, "{}", g.id);
            } else {
                assert_ne!(after, before, "{}", g.id);
            }
            let name = format!("G_G-{}", g.diagram.name());
            let found = check_diagram(&rewritten, &name, Some(&table), false)
                .unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(found.occurrences.len(), n, "{}", g.id);
            let text = dot::set_graph_name(&after, &name).unwrap();
            let read =
                check_dot(&text, &model, Some(&table), false).unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(found.occurrences, read.occurrences, "{}", g.id);
        }
        // graphs without, with one and with two occurrences: 13 with S0 (two with two) and one with DeltaS1
        for n in 0..=2 {
            assert!(per_count.get(&n).is_some_and(|c| *c > 0), "{per_count:?}");
        }
        assert_eq!(
            per_count.iter().map(|(n, c)| n * c).sum::<usize>(),
            13 + 2 + 1,
            "{per_count:?}"
        );
    }

    /// The rewrite's refusals hold with and without an occurrence of a labelled rule: a label at a vertex of an
    /// unlabelled rule, a label in an edge numerator; at an occurrence, a dropped label and a label of another rule.
    #[test]
    fn rewrite_refusals_hold_with_and_without_an_occurrence() {
        let (scheme, model, table) = labelled();
        let raw = g_g(&rewrite_off(&scheme), &model);
        let refusal = |d: FeynmanDiagram| -> String {
            match rewrite_diagram(d, &table) {
                Err(ProbeError::Rewrite { detail, .. }) => detail,
                Err(other) => panic!("not a rewrite refusal: {other}"),
                Ok(_) => panic!("not refused"),
            }
        };
        // without an occurrence
        let none = raw
            .iter()
            .find(|g| occurrences(&g.diagram, &table) == 0)
            .unwrap();
        rewrite_diagram(none.diagram.clone(), &table).unwrap();
        let v = rules_at(&none.diagram)[0].0;
        let stray = plant(&none.diagram, &|w, e| {
            if w == v { e * bare(101) } else { e }
        });
        assert!(refusal(stray).contains("unlabelled rule"));
        assert!(refusal(plant_on_edge(&none.diagram, bare(101))).contains("edge numerator"));
        // with one, next to a vertex of an unlabelled rule
        let one = raw
            .iter()
            .find(|g| {
                let r = rules_at(&g.diagram);
                r.iter().filter(|(_, x)| x == S0).count() == 1
                    && r.iter().any(|(_, x)| !table.rules.contains_key(x))
            })
            .unwrap();
        rewrite_diagram(one.diagram.clone(), &table).unwrap();
        let at = rules_at(&one.diagram);
        let a = at.iter().find(|(_, r)| r == S0).unwrap().0;
        let other = at
            .iter()
            .find(|(_, r)| !table.rules.contains_key(r))
            .unwrap()
            .0;
        let stray = plant(&one.diagram, &|w, e| {
            if w == other { e * bare(101) } else { e }
        });
        assert!(refusal(stray).contains("unlabelled rule"));
        assert!(refusal(plant_on_edge(&one.diagram, bare(101))).contains("edge numerator"));
        let dropped = plant(&one.diagram, &|w, e| {
            if w == a {
                e.replace(bare(102).to_pattern()).with(Atom::num(1))
            } else {
                e
            }
        });
        assert!(refusal(dropped).contains("where the rule has"));
        let foreign = plant(&one.diagram, &|w, e| {
            if w == a {
                e.replace(bare(101).to_pattern()).with(bare(201))
            } else {
                e
            }
        });
        assert!(refusal(foreign).contains("is not a label of this rule"));
    }

    /// `check_diagram` and `check_dot` agree on every graph: rewritten (the same occurrences; read without a table, a
    /// label anywhere refused), and generated with the rewrite off (the stamp refused; allowed, a one-argument label
    /// refused at every occurrence).
    #[test]
    fn check_diagram_agrees_with_check_dot_on_every_graph() {
        let (scheme, model, table) = labelled();
        let written = g_g(&scheme, &model);
        assert_eq!(written.len(), 137);
        let mut total = 0;
        for g in &written {
            let a = check_diagram(&g.diagram, &g.id, Some(&table), false)
                .unwrap_or_else(|e| panic!("{e}"));
            let b =
                check_dot(&g.dot, &model, Some(&table), false).unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(a.occurrences, b.occurrences, "{}", g.id);
            assert_eq!(
                a.occurrences.len(),
                occurrences(&g.diagram, &table),
                "{}",
                g.id
            );
            total += a.occurrences.len();
            if !a.occurrences.is_empty() {
                let a = check_diagram(&g.diagram, &g.id, None, false).unwrap_err();
                let b = check_dot(&g.dot, &model, None, false).unwrap_err();
                assert_eq!(
                    (kind(&a), kind(&b)),
                    ("label_elsewhere", "label_elsewhere"),
                    "{}",
                    g.id
                );
            }
        }
        assert_eq!(total, 13 + 2 + 1);
        for g in &g_g(&rewrite_off(&scheme), &model) {
            assert!(g.id.starts_with(NO_REWRITE_STAMP), "{}", g.id);
            let a = check_diagram(&g.diagram, &g.id, Some(&table), false).unwrap_err();
            let b = check_dot(&g.dot, &model, Some(&table), false).unwrap_err();
            assert_eq!(kind(&a), "rewrite_off_stamp");
            assert_eq!(a.to_string(), b.to_string());
            let n = occurrences(&g.diagram, &table);
            match (
                check_diagram(&g.diagram, &g.id, Some(&table), true),
                check_dot(&g.dot, &model, Some(&table), true),
            ) {
                (Ok(a), Ok(b)) => {
                    assert_eq!(n, 0, "{}", g.id);
                    assert!(
                        a.occurrences.is_empty() && b.occurrences.is_empty(),
                        "{}",
                        g.id
                    );
                }
                (Err(a), Err(b)) => {
                    assert!(n > 0, "{}", g.id);
                    assert_eq!(
                        (kind(&a), kind(&b)),
                        ("one_argument_label", "one_argument_label"),
                        "{}",
                        g.id
                    );
                }
                (a, b) => panic!("{}: check_diagram {a:?}, check_dot {b:?}", g.id),
            }
        }
    }

    /// Every planted fault is refused by `check_diagram` under the name `check_dot` gives it on the DOT: two
    /// occurrences sharing an integer; at an occurrence a label left as the model writes it, an index-tagged label, a
    /// label of another rule, a label naming another vertex, a dropped label, a label twice in a term; a label at a
    /// vertex of an unlabelled rule and in an edge numerator; a graph stamped with the rewrite off.
    #[test]
    fn check_diagram_refuses_every_planted_fault_as_check_dot_does() {
        let (scheme, model, table) = labelled();
        let written = g_g(&scheme, &model);
        let refusal = |d: &FeynmanDiagram, graph: &str| -> &'static str {
            let a = check_diagram(d, graph, Some(&table), false).unwrap_err();
            let text = dot::set_graph_name(&d.to_dot().unwrap(), graph).unwrap();
            let b = check_dot(&text, &model, Some(&table), false).unwrap_err();
            assert_eq!(kind(&a), kind(&b), "check_diagram: {a}; check_dot: {b}");
            kind(&a)
        };
        // two occurrences of the four-gluon rule given one integer: b's labels name a
        let two = written
            .iter()
            .find(|g| rules_at(&g.diagram).iter().filter(|(_, r)| r == S0).count() == 2)
            .unwrap();
        let s0: Vec<i64> = rules_at(&two.diagram)
            .iter()
            .filter(|(_, r)| r == S0)
            .map(|(v, _)| *v)
            .collect();
        let (a, b) = (s0[0], s0[1]);
        let shared = plant(&two.diagram, &|v, e| {
            if v == b {
                (101..=103).fold(e, |e, i| {
                    e.replace(label(i, b).to_pattern()).with(label(i, a))
                })
            } else {
                e
            }
        });
        assert_eq!(refusal(&shared, &two.id), "shared_integer");
        // one occurrence next to a vertex of an unlabelled rule
        let one = written
            .iter()
            .find(|g| {
                let r = rules_at(&g.diagram);
                r.iter().filter(|(_, x)| x == S0).count() == 1
                    && r.iter().any(|(_, x)| !table.rules.contains_key(x))
            })
            .unwrap();
        let at = rules_at(&one.diagram);
        let a = at.iter().find(|(_, r)| r == S0).unwrap().0;
        let other = at
            .iter()
            .find(|(_, r)| !table.rules.contains_key(r))
            .unwrap()
            .0;
        let index_tagged = parse_ufo("lab(101,dummy(1))").unwrap();
        let at_a = |from: Atom, to: Atom| {
            plant(&one.diagram, &|v, e| {
                if v == a {
                    e.replace(from.to_pattern()).with(to.clone())
                } else {
                    e
                }
            })
        };
        let faults = [
            (at_a(label(101, a), bare(101)), "one_argument_label"),
            (at_a(label(101, a), index_tagged), "index_tagged_label"),
            (at_a(label(101, a), label(201, a)), "foreign_label"),
            (at_a(label(101, a), label(101, other)), "wrong_vertex"),
            (at_a(label(102, a), Atom::num(1)), "missing_label"),
            (
                plant(&one.diagram, &|v, e| {
                    if v == a { e * label(101, a) } else { e }
                }),
                "label_count_per_term",
            ),
            (
                plant(&one.diagram, &|v, e| {
                    if v == other { e * label(103, other) } else { e }
                }),
                "label_elsewhere",
            ),
            (
                plant_on_edge(&one.diagram, label(101, a)),
                "label_elsewhere",
            ),
        ];
        for (planted, expected) in &faults {
            assert_eq!(refusal(planted, &one.id), *expected, "{}", one.id);
        }
        // the stamp alone
        let stamped = format!("{NO_REWRITE_STAMP}-{}", one.id);
        assert_eq!(refusal(&one.diagram, &stamped), "rewrite_off_stamp");
        check_diagram(&one.diagram, &one.id, Some(&table), false).unwrap();
    }
}
