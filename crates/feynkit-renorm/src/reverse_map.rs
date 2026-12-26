//! The reverse map's table of parameters of a written model file (`extensions.hepkit_renorm.reverse_map.parameters`)
//! checked row by row against what the writer writes ([`crate::writer`], its table of symbols): THE one check of those
//! rows. M13-ng's admission refuses by it ([`crate::m13_ng::names::REVERSE_MAP`], with the port model), and the ONE
//! model reader [`crate::forest_keys::ForestCouplings::from_model_json`] calls it first, with the reader's port, and
//! refuses a file with any finding ([`crate::forest_keys::KeyError::ReverseMapRow`]).
//!
//! [`check_rows`] takes the file's JSON and, optionally, the port model. A row is the file's name and `[kind, target]`.
//!
//! **The checks that need the file alone** (always run):
//! - the table exists and is an object; every row is exactly two strings, a kind and a target;
//! - `["parameter", t]`: `t` is the row's own name, and the file declares a parameter of that name;
//! - `["coupling", f]`: the file declares a parameter of the row's name;
//! - `["regulator", x]`: the row's name is one of the writer's two regulators, the regulator and the evanescent tag
//!   ([`crate::writer::WriterOptions::default`], its fields `regulator` and `tag`), and `x` is exactly the target the
//!   writer writes for it ([`REGULATOR_TARGET`], [`TAG_TARGET`]);
//! - `["matrix_entry", "B(i,j)"]`, `["matrix_entry_real", ..]`, `["matrix_entry_imaginary", ..]` (the flavour-matrix
//!   entries of the general basis; `writer.rs`, `FlavourParams`, and the oracle's `_FlavourParameters._general`): the
//!   target is an entry `B(i,j)` with `i, j >= 1`; the row's name is the one the writer gives that entry of that kind
//!   (`B_i_j`, `Re_B_i_j`, `Im_B_i_j`); the file declares a parameter of the row's name; a declared EXTERNAL one sits
//!   in the matrix's block (`B` upper-cased, `IM` before it for the imaginary part) with the code `[i, j]`; an entry
//!   declared otherwise is a `matrix_entry` of a complex matrix, and the file then carries its two parts' rows
//!   (`Re_B_i_j`, `Im_B_i_j`) with the same target;
//! - `["coefficient", r]`, `["coefficient_total", r]`, `["coefficient_class", r]` (the renormalisation parameters of the
//!   internal-parameter form; `writer/params.rs`, `ParamForm::declare`, and the oracle's `declare`): the file declares an
//!   INTERNAL parameter of the row's name with an expression (the reader resolves it from that expression); `r` is not
//!   empty; a total's `r` names its total (`:total`); every `+` part of a total's or a class's expression is a row of
//!   kind `coefficient`;
//! - any other kind is refused (the reader reads no other kind; [`KINDS`]).
//!
//! **The checks that need the port** (run only when a port is given; [`RowCheck::port_checked`] says whether):
//! - `["parameter", t]`: the port declares a parameter `t`;
//! - `["coupling", f]`: the port has the gauge factor `f`, and that factor's coupling is the row's name;
//! - a matrix kind `B(i,j)`: the port has the flavour matrix `B`, and `i, j` are at most its number of generations;
//!   for a symbolic port, `Model::generations` is the sampling size M (`spec.rs:1651-1658`), not the multiplicity: the
//!   bound `i, j <= M` is checked at the size the port is sampled at.
//!
//! The kinds `regulator` and `coefficient*` have no check that needs the port: the regulators are the writer's, and a
//! renormalisation parameter is the file's own, resolved from its expression.
//!
//! No name of a model is written into this module: every name comes from the file, the port or the writer.
//!
//! **Named limits**:
//! - [`check_rows`] checks the rows present. A declared parameter with no row is not refused. This is harmless to the
//!   propagator gate, which values parameters by their own name (`m13_ng/propagators.rs`).
//! - [`check_rows`] names no model; the caller's port decides. The caller passes the admission's own port (as the stage
//!   `names` does). A crossed port finds nothing (each run model with the other's port: no finding): a row true for the
//!   port passed but not for the file's own model is not refused.
//! - this module checks the table of parameters only. The reverse map's `particles` table is read
//!   (`m13_ng/propagators.rs`, `PropagatorInputs::from_model`; `m13_ng/values.rs`; `m13_ng.rs`) and no stage checks it
//!   as a table (the fields of two rows swapped, is refused through `admit` by the written side;
//!   `m13_ng/propagators.rs`).
//!
//! Interim.

use std::collections::BTreeMap;

use serde_json::Value;

use crate::spec::Model;

/// The target the writer writes for its regulator (`writer.rs`: `reference: "hepkit_renorm_output::eps"`, the
/// `SymKind::Regulator` record of `options.regulator`). The writer has no constant for it.
pub const REGULATOR_TARGET: &str = "hepkit_renorm_output::eps";
/// The target the writer writes for its evanescent tag (`writer.rs`: `reference: "hepkit_renorm::eta"`, the
/// `SymKind::Regulator` record of `options.tag`). The writer has no constant for it.
pub const TAG_TARGET: &str = "hepkit_renorm::eta";
/// The kinds this check has a check for: the nine kinds the model reader reads, each with a writer. A row of any
/// other kind is refused (module documentation).
pub const KINDS: [&str; 9] = [
    "parameter",
    "coupling",
    "regulator",
    "matrix_entry",
    "matrix_entry_real",
    "matrix_entry_imaginary",
    "coefficient",
    "coefficient_total",
    "coefficient_class",
];

/// The entry `B(i,j)` of a matrix target: `(B, i, j)` with `i, j >= 1`, as the writer writes it (no spaces).
fn matrix_target(target: &str) -> Option<(&str, u64, u64)> {
    let (base, rest) = target.split_once('(')?;
    let (i, j) = rest.strip_suffix(')')?.split_once(',')?;
    let digits = |t: &str| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit());
    if base.is_empty() || base.contains([')', ',']) || !digits(i) || !digits(j) {
        return None;
    }
    let (i, j) = (i.parse().ok()?, j.parse().ok()?);
    (i >= 1 && j >= 1).then_some((base, i, j))
}

/// The row's kind, when it is a row of two strings.
fn row_kind(row: Option<&Value>) -> Option<&str> {
    row.and_then(Value::as_array).filter(|a| a.len() == 2).and_then(|a| a[0].as_str())
}

/// What [`check_rows`] found.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RowCheck {
    /// One line per refused row (`row <name> -> <row>: <why>[; the port's: <row>]`), and one for a missing table.
    pub findings: Vec<String>,
    /// Whether the checks that need the port ran: `false` when no port was given.
    pub port_checked: bool,
    /// The rows read.
    pub rows: usize,
}

impl RowCheck {
    /// Which checks ran, in words.
    #[must_use]
    pub fn scope(&self) -> &'static str {
        if self.port_checked {
            "the checks of the file and of the port were run"
        } else {
            "the port checks were NOT run (no port given): the checks of the file alone"
        }
    }
}

/// The writer's regulator rows: (name, target), the names from [`crate::writer::WriterOptions::default`].
fn regulator_rows() -> [(String, &'static str); 2] {
    let o = crate::writer::WriterOptions::default();
    [(o.regulator, REGULATOR_TARGET), (o.tag, TAG_TARGET)]
}

/// The row the writer writes for `name` with the port `port`, as text (`"no row"` when it writes none).
fn port_row(port: &Model, name: &str) -> String {
    if port.spec().parameters.iter().any(|q| q.name == name) {
        return format!("[\"parameter\", \"{name}\"]");
    }
    if let Some(f) = port.group().factors().iter().find(|f| f.coupling() == name) {
        return format!("[\"coupling\", \"{}\"]", f.name());
    }
    if let Some((_, t)) = regulator_rows().iter().find(|(n, _)| n == name) {
        return format!("[\"regulator\", \"{t}\"]");
    }
    "no row".to_owned()
}

/// THE check of the reverse map's parameter rows of the model file `doc` (its parsed JSON), with the port model
/// `port` when one is given (module documentation). Never refuses as a whole: every refusal is a line of
/// [`RowCheck::findings`].
///
/// The caller passes the admission's OWN port: the function names no model, so a crossed port (another model's)
/// finds nothing wrong with a row that is true for that port, and checks nothing of the file's own model (a
/// named limit). Only the rows present are checked: a declared parameter with no row is not refused (a named
/// limit; harmless to the gate, which values parameters by their own name).
#[must_use]
pub fn check_rows(doc: &Value, port: Option<&Model>) -> RowCheck {
    let mut out = RowCheck {
        port_checked: port.is_some(),
        ..RowCheck::default()
    };
    let Some(rows) = doc
        .pointer("/extensions/hepkit_renorm/reverse_map/parameters")
        .and_then(Value::as_object)
    else {
        out.findings.push("the file has no table extensions.hepkit_renorm.reverse_map.parameters (an object)".to_owned());
        return out;
    };
    out.rows = rows.len();
    let declared: BTreeMap<&str, &Value> =
        doc["parameters"].as_array().into_iter().flatten().filter_map(|p| Some((p["name"].as_str()?, p))).collect();
    let regulators = regulator_rows();
    for (name, row) in rows {
        let pair = row.as_array().filter(|a| a.len() == 2);
        let mut why: Vec<String> = Vec::new();
        match (pair.and_then(|a| a[0].as_str()), pair.and_then(|a| a[1].as_str())) {
            (Some(kind), Some(target)) => {
                let undeclared = || format!("the file declares no parameter {name}");
                match kind {
                    "parameter" => {
                        if target != name {
                            why.push(format!("the target {target} is not the row's own name"));
                        }
                        if !declared.contains_key(name.as_str()) {
                            why.push(undeclared());
                        }
                        if let Some(p) = port
                            && !p.spec().parameters.iter().any(|q| q.name == target)
                        {
                            why.push(format!("the port model {} declares no parameter {target}", p.name()));
                        }
                    }
                    "coupling" => {
                        if !declared.contains_key(name.as_str()) {
                            why.push(undeclared());
                        }
                        if let Some(p) = port {
                            match p.group().factors().iter().find(|f| f.name() == target) {
                                None => why.push(format!("the port model {} has no gauge factor {target}", p.name())),
                                Some(f) if f.coupling() != name => {
                                    why.push(format!("the coupling of the port's factor {target} is {}, not {name}", f.coupling()));
                                }
                                Some(_) => {}
                            }
                        }
                    }
                    "regulator" => match regulators.iter().find(|(n, _)| n == name) {
                        None => why.push(format!(
                            "{name} is not one of the writer's two regulators ({}, {})",
                            regulators[0].0, regulators[1].0
                        )),
                        Some((_, want)) if *want != target => why.push(format!("the writer writes the target {want}")),
                        Some(_) => {}
                    },
                    "matrix_entry" | "matrix_entry_real" | "matrix_entry_imaginary" => {
                        matrix_row(name, kind, target, &declared, rows, port, &mut why);
                    }
                    "coefficient" | "coefficient_total" | "coefficient_class" => {
                        coefficient_row(name, kind, target, &declared, rows, &mut why);
                    }
                    other => why.push(format!("the kind {other} is not one the reader reads (the kinds: {})", KINDS.join(", "))),
                }
            }
            _ => why.push("not a kind and a target (two strings)".to_owned()),
        }
        if !why.is_empty() {
            let theirs = port.map(|p| format!("; the port's: {}", port_row(p, name))).unwrap_or_default();
            out.findings.push(format!("row {name} -> {row}: {}{theirs}", why.join(", ")));
        }
    }
    out
}

/// The checks of a matrix-entry row (module documentation): the file's, then the port's when one is given.
fn matrix_row(
    name: &str,
    kind: &str,
    target: &str,
    declared: &BTreeMap<&str, &Value>,
    rows: &serde_json::Map<String, Value>,
    port: Option<&Model>,
    why: &mut Vec<String>,
) {
    let Some((base, i, j)) = matrix_target(target) else {
        why.push(format!("the target {target} is not an entry B(i,j) of a matrix B with i, j >= 1"));
        return;
    };
    let entry = format!("{base}_{i}_{j}");
    let block = base.to_uppercase();
    let (want, block) = match kind {
        "matrix_entry" => (entry, block),
        "matrix_entry_real" => (format!("Re_{entry}"), block),
        _ => (format!("Im_{entry}"), format!("IM{block}")),
    };
    if name != want {
        why.push(format!("the writer names the {kind} row of {target} {want}"));
    }
    match declared.get(name) {
        None => why.push(format!("the file declares no parameter {name}")),
        Some(p) if p["nature"].as_str() == Some("external") => {
            if p["lhablock"].as_str() != Some(block.as_str()) || p["lhacode"] != serde_json::json!([i, j]) {
                why.push(format!(
                    "the file declares {name} in the block {} with the code {}, not in the block {block} with the code [{i},{j}]",
                    p["lhablock"], p["lhacode"]
                ));
            }
        }
        Some(_) if kind == "matrix_entry" => {
            for (part, part_kind) in [("Re_", "matrix_entry_real"), ("Im_", "matrix_entry_imaginary")] {
                let part_name = format!("{part}{name}");
                let part_row = rows.get(&part_name).and_then(Value::as_array);
                if part_row.is_none_or(|a| a.len() != 2 || a[0].as_str() != Some(part_kind) || a[1].as_str() != Some(target)) {
                    why.push(format!("the entry {name} is not external and the file has no row {part_name} -> [{part_kind}, {target}]"));
                }
            }
        }
        Some(_) => why.push(format!("the file declares {name} other than as an external parameter")),
    }
    if let Some(p) = port {
        let n = u64::try_from(p.generations()).unwrap_or(u64::MAX);
        if !p.is_matrix(base) {
            why.push(format!("the port model {} has no flavour matrix {base}", p.name()));
        } else if i > n || j > n {
            why.push(format!("the port model {} has {n} generations, not the entry ({i},{j})", p.name()));
        }
    }
}

/// The checks of a renormalisation-parameter row (module documentation); they need the file alone.
fn coefficient_row(
    name: &str,
    kind: &str,
    target: &str,
    declared: &BTreeMap<&str, &Value>,
    rows: &serde_json::Map<String, Value>,
    why: &mut Vec<String>,
) {
    if target.is_empty() {
        why.push("the target is empty".to_owned());
    }
    if kind == "coefficient_total" && !target.contains(":total") {
        why.push(format!("the target {target} does not name a total (:total)"));
    }
    let Some(p) = declared.get(name) else {
        why.push(format!("the file declares no parameter {name}"));
        return;
    };
    let expression = p["expression"].as_str();
    let Some(expression) = expression.filter(|_| p["nature"].as_str() == Some("internal")) else {
        why.push(format!("the file declares {name} other than as an internal parameter with an expression"));
        return;
    };
    if kind != "coefficient"
        && let Some(part) = expression.split('+').map(str::trim).find(|t| row_kind(rows.get(*t)) != Some("coefficient"))
    {
        why.push(format!("the part {part} of the expression of {name} is not a row of kind coefficient"));
    }
}
