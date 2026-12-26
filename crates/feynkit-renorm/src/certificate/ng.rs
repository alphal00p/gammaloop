//! The boundary [`Boundary::ModelValuesNg`]'s gauge axes, axes table, groups, scope, obligations and operand. ONE
//! obligation is ONE [`Identity`] whose every coordinate is typed and none folded into another: the operator in
//! `key`, the eps power in `power`, the flavour factor without `N_g^k` in `word`, `k` in `multiplicity`, the eta
//! power `r` in `eta_power` and the gauge component tuple in `components`. The CONSUMER derives every obligation
//! before any value is computed and verifies the records with the unchanged [`super::verify`].
//!
//! No model name, group, count or dimension is written here: the axes come from the declared model through the
//! consumer (`m13_ng::gauge_axes`), and a class without gauge axes has the one empty tuple.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::path::Path;

use super::{Boundary, GateRefusal, Identity, RefusalName, sha256_hex};

/// The schema of [`AxesTable::text`].
pub const AXES_SCHEMA: &str = "gamma5-ng-axes/1";

/// One gauge axis of a class: one declared index slot of one canonical leg whose label kind is the adjoint or a
/// fundamental of a declared gauge factor (`(leg, group, adjoint, dimension)`, with fixed-width integers).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct GaugeAxis {
    /// The canonical leg, counted from 1.
    pub leg: u32,
    /// The gauge factor's name as the DECLARED model spells it.
    pub group: String,
    /// True for the factor's adjoint slot, false for a fundamental one.
    pub adjoint: bool,
    /// The slot's dimension in the declared representation (at least 1; a row with an axis of dimension 0 gives no
    /// obligation and is refused by [`ng_value_obligations`]).
    pub dimension: u32,
}

/// The axes of every `(operator, class)` that M13-ng compares, written or expected (C2: two-leg classes included),
/// built by the consumer from the declared model before any value is computed. The rows are kept SORTED by
/// `(operator, class)`. A row binds its axes ONCE, by its digest in [`Self::text`]; no record carries an axes digest
/// (the scope binds the table, [`ng_scope`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AxesTable {
    /// `(operator, class)` to the class's axes, in the row's order (canonical legs in class order, each leg's declared
    /// slots in declaration order).
    pub rows: BTreeMap<(String, Vec<String>), Vec<GaugeAxis>>,
}

/// A JSON string literal of `s` (serde_json's escaping of one string: no map is involved, so the text does not
/// depend on the map order of the built crate).
fn quoted(s: &str) -> String {
    serde_json::to_string(s).unwrap_or_else(|_| "\"\"".to_owned())
}

impl AxesTable {
    /// The text of one row WITHOUT its `"sha256"` member, whose sha256 is the row's digest.
    fn row_body(operator: &str, class: &[String], axes: &[GaugeAxis]) -> String {
        let class: Vec<String> = class.iter().map(|c| quoted(c)).collect();
        let axes: Vec<String> = axes
            .iter()
            .map(|a| {
                format!(
                    "{{\"leg\":{},\"group\":{},\"adjoint\":{},\"dimension\":{}}}",
                    a.leg,
                    quoted(&a.group),
                    a.adjoint,
                    a.dimension
                )
            })
            .collect();
        format!(
            "{{\"operator\":{},\"class\":[{}],\"axes\":[{}]",
            quoted(operator),
            class.join(","),
            axes.join(",")
        )
    }

    /// The sha256 of the row of `(operator, class)`: of that row's own text without its `"sha256"` member, or `None`
    /// for a pair without a row.
    pub fn row_sha256(&self, operator: &str, class: &[String]) -> Option<String> {
        let axes = self.rows.get(&(operator.to_owned(), class.to_vec()))?;
        Some(sha256_hex(
            format!("{}}}", Self::row_body(operator, class, axes)).as_bytes(),
        ))
    }

    /// The table's CANONICAL text, made by this one function and byte for byte the same whatever `serde_json`'s map
    /// order: `{"schema":"gamma5-ng-axes/1","rows":[{"operator":…,"class":[…],"axes":[{"leg":…,"group":…,
    /// "adjoint":…,"dimension":…},…],"sha256":…},…]}`, the rows sorted by `(operator, class)`, each row's `"sha256"`
    /// the sha256 of that row's own text without its `"sha256"` member.
    pub fn text(&self) -> String {
        let rows: Vec<String> = self
            .rows
            .iter()
            .map(|((operator, class), axes)| {
                let body = Self::row_body(operator, class, axes);
                let sha = sha256_hex(format!("{body}}}").as_bytes());
                format!("{body},\"sha256\":\"{sha}\"}}")
            })
            .collect();
        format!(
            "{{\"schema\":{},\"rows\":[{}]}}",
            quoted(AXES_SCHEMA),
            rows.join(",")
        )
    }

    /// The sha256 of [`Self::text`] (the `axes` digest of [`ng_scope`] and of M13-ng's report).
    pub fn sha256(&self) -> String {
        sha256_hex(self.text().as_bytes())
    }

    /// Writes [`Self::text`] ONCE at `path`, beside the records: the path is opened `create_new`, so an existing path
    /// is refused, naming it, and nothing is written or truncated; then the file is read back and hashed (as
    /// [`super::write_jsonl`] hashes, not in its open mode). Returns the sha256 of the bytes on disk.
    ///
    /// # Errors
    ///
    /// An existing path; an I/O error with the path; bytes on disk that differ from the text.
    pub fn write(&self, path: &Path) -> Result<String, String> {
        let text = self.text();
        let io = |e: std::io::Error| format!("{}: {e}", path.display());
        let mut f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .map_err(|e| {
                format!(
                    "{}: the axes table is written once, the path is not new: {e} (refused)",
                    path.display()
                )
            })?;
        f.write_all(text.as_bytes()).map_err(io)?;
        f.sync_all().map_err(io)?;
        drop(f);
        let back = std::fs::read(path).map_err(io)?;
        let (want, got) = (sha256_hex(text.as_bytes()), sha256_hex(&back));
        if got != want {
            return Err(format!(
                "{}: the bytes on disk (sha256 {got}) differ from the axes table's text ({want}) (refused)",
                path.display()
            ));
        }
        Ok(got)
    }
}

/// One group of M13-ng's decisions (the union of the WRITTEN groups, from the run model's rules, and the EXPECTED
/// groups, from the lower input's functionals; the front end enumerates them before any evaluation).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NgGroup {
    /// The operator's name (the identity's `key`).
    pub operator: String,
    /// The class's fields, sorted (the canonical legs).
    pub class: Vec<String>,
    /// The canonical flavour factor WITHOUT `N_g^k` (`"1"` for a model without generations).
    pub word: String,
    /// `k`, the power of `N_g`.
    pub multiplicity: u32,
    /// `r`, the eta power of the store key `(r, e)`.
    pub eta_power: u32,
    /// `e`, the power of eps.
    pub eps_power: i64,
}

/// The scope of ONE M13-ng call: `sha256_hex("m13ng|{model}|{lower}|{axes}")`. `model` is the sha256 of the run
/// model's final bytes as M13-ng reads them; `lower` the digest M13-ng states for its lower input (the lower store's
/// bytes, or in the direct arm the composition's canonical text); `axes` is [`AxesTable::sha256`]. A record made
/// under another table therefore has another scope.
pub fn ng_scope(model_sha256: &str, lower_sha256: &str, axes_sha256: &str) -> String {
    sha256_hex(format!("m13ng|{model_sha256}|{lower_sha256}|{axes_sha256}").as_bytes())
}

/// The identity of a group's decision with `check`, `power`, `eta_power` and `components`.
fn group_identity(
    scope: &str,
    stage: &str,
    check: &str,
    g: &NgGroup,
    power: Option<i64>,
    eta_power: u32,
    components: Vec<u32>,
) -> Identity {
    Identity {
        key: g.operator.clone(),
        power,
        word: Some(g.word.clone()),
        multiplicity: g.multiplicity,
        eta_power,
        components,
        ..Identity::new(Boundary::ModelValuesNg, scope, stage, check, &g.class)
    }
}

/// THE VALUE OBLIGATIONS (`check = "value"`): the groups taken sorted, duplicates merged; for each group, every tuple
/// of its row enumerated in mixed radix with the LAST axis fastest, each tuple ONE identity (`key` the operator,
/// `power` `Some(e)`, `word` the factor, `multiplicity` `k`, `eta_power` `r`, `components` the tuple). A group has as
/// many obligations as the product of its row's dimensions; a row with no axes gives exactly one, with
/// `components = []`.
///
/// # Errors
///
/// [`GateRefusal`] `UnaccountedDecision` naming the group: a group without a row; an axis of dimension 0; a product of
/// the dimensions that overflows `u32` (checked arithmetic).
pub fn ng_value_obligations(
    scope: &str,
    stage: &str,
    groups: &[NgGroup],
    axes: &AxesTable,
) -> Result<Vec<Identity>, GateRefusal> {
    let groups: BTreeSet<&NgGroup> = groups.iter().collect();
    let mut out = Vec::new();
    for g in groups {
        let refuse = |detail: String| GateRefusal {
            name: RefusalName::UnaccountedDecision,
            identity: Some(Box::new(group_identity(
                scope,
                stage,
                "value",
                g,
                Some(g.eps_power),
                g.eta_power,
                Vec::new(),
            ))),
            detail: format!(
                "the group (operator {}, class {:?}, word {}, k {}, r {}, e {}): {detail}",
                g.operator, g.class, g.word, g.multiplicity, g.eta_power, g.eps_power
            ),
        };
        let Some(row) = axes.rows.get(&(g.operator.clone(), g.class.clone())) else {
            return Err(refuse(
                "has no row in the axes table: its obligations cannot be derived".into(),
            ));
        };
        let dims: Vec<u32> = row.iter().map(|a| a.dimension).collect();
        if let Some(i) = dims.iter().position(|d| *d == 0) {
            return Err(refuse(format!(
                "its axis {i} (leg {}, {}) has dimension 0",
                row[i].leg, row[i].group
            )));
        }
        let count = dims
            .iter()
            .try_fold(1u32, |n, d| n.checked_mul(*d))
            .ok_or_else(|| {
                refuse(format!(
                    "the product of its dimensions {dims:?} overflows u32"
                ))
            })?;
        // mixed radix, the LAST axis fastest: an odometer from all zeros
        let mut tuple = vec![0u32; dims.len()];
        for _ in 0..count {
            out.push(group_identity(
                scope,
                stage,
                "value",
                g,
                Some(g.eps_power),
                g.eta_power,
                tuple.clone(),
            ));
            for i in (0..dims.len()).rev() {
                tuple[i] += 1;
                if tuple[i] < dims[i] {
                    break;
                }
                tuple[i] = 0;
            }
        }
    }
    Ok(out)
}

/// THE NON-ZERO OBLIGATIONS (`check = "expected_nonzero"`): one identity per distinct `(operator, class, word,
/// multiplicity)` of the groups, sorted; `power` `None`, `eta_power` 0, `components` `[]`.
pub fn ng_nonzero_obligations(scope: &str, stage: &str, groups: &[NgGroup]) -> Vec<Identity> {
    let coverage: BTreeSet<(&str, &[String], &str, u32)> = groups
        .iter()
        .map(|g| {
            (
                g.operator.as_str(),
                g.class.as_slice(),
                g.word.as_str(),
                g.multiplicity,
            )
        })
        .collect();
    coverage
        .into_iter()
        .map(|(operator, class, word, multiplicity)| Identity {
            key: operator.to_owned(),
            word: Some(word.to_owned()),
            multiplicity,
            ..Identity::new(
                Boundary::ModelValuesNg,
                scope,
                stage,
                "expected_nonzero",
                class,
            )
        })
        .collect()
}

/// The canonical text of a `model_values_ng` decision's operand:
/// `"m13ng|{check}|{key}|{class joined by ' '}|{word}|{multiplicity}|{eta_power}|{power or '-'}|{components joined by
/// ','}|{model}|{lower}|{axes}"` (a missing word is written `-` as a missing power is). The operand is
/// `Operand::of_text(&text, &[model, lower, axes])`; the consumer's replay recomputes it from ITS OWN obligation and
/// its bound digests. It binds a group to its inputs and carries no values.
pub fn ng_operand_text(identity: &Identity, model: &str, lower: &str, axes: &str) -> String {
    let components: Vec<String> = identity.components.iter().map(u32::to_string).collect();
    format!(
        "m13ng|{}|{}|{}|{}|{}|{}|{}|{}|{model}|{lower}|{axes}",
        identity.check,
        identity.key,
        identity.class.join(" "),
        identity.word.as_deref().unwrap_or("-"),
        identity.multiplicity,
        identity.eta_power,
        identity
            .power
            .map_or_else(|| "-".to_owned(), |p| p.to_string()),
        components.join(","),
    )
}
