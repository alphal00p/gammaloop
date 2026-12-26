//! The ROLES of the spinor indices of a model file's vertex rules: ONE public check, [`check`], of every term of every
//! Lorentz structure every vertex rule uses, on the model's JSON `Value` alone. It refuses BY KIND
//! ([`SpinorRoleKind`]), never panics, and reads the particles' `name`, `spin` and `pdg_code`, the vertex rules'
//! `name`, `operator`, `particles` and `lorentz_structures`, and the Lorentz structures' `name` and `structure`;
//! nothing else (no coupling, no parameter, no outgoing or `source` flag). It parses the structures with
//! `rules_min::lorentz` (`split_top`, `parse_product`), the parser M13-ng's comparison evaluates them with; it calls
//! neither `model_equivalence` nor `model_values` (the field reader).
//!
//! A spinor matrix of a term (`Gamma(mu, row, col)`, `Identity`, `ProjM`, `ProjP`, `Gamma5` `(row, col)`) has a ROW
//! and a COLUMN label; a label is a leg's (`idx(1,k)`) or a summed one (`dummy(n)`). Per term, in this order:
//!
//! - **(i)** every summed spinor label is used exactly once as a row and once as a column (a matrix product); the
//!   first other one, in the order of first appearance, is refused ("a dummy used once", "used twice as a row",
//!   "used twice as a column", "used N times"). A chain of summed labels with two ends (`Identity(dummy(1),dummy(2))`)
//!   is "a dummy used once";
//! - **(ii)** every leg label in spinor position is a leg of the rule and is used once; the label of every fermion leg
//!   is used (a term of a rule with fermion legs carries every one of them);
//! - **(iii)** every OPEN chain (a component of the labels joined by the matrices with a leg's label at an end) runs
//!   from its row end, the leg of a barred fermion (the declared antiparticle: `pdg_code < 0`), to its column end, the
//!   leg of an unbarred fermion (`pdg_code > 0`).
//!
//! The convention of (iii), derived from FeynKit's code: a vertex
//! rule's legs are all incoming (`feynkit-model`, `CountertermVertexNormalization`: "all momenta incoming"); an
//! incoming particle carries `u` (a column) and an incoming antiparticle `vbar` (a row) (`feynkit-generator`,
//! `external_wavefunction`; the same rule in `feynkit-amplitude`, `sum_spins`: `column = (Incoming) !=
//! is_antiparticle()`); `is_antiparticle()` is `pdg_code < 0` and `is_fermion()` is `spin % 2 == 0` (`feynkit-model`,
//! `Particle`). So the row end of an open chain is the leg whose particle has `pdg_code < 0`.
//!
//! Closed chains (cycles) are not refused here: M13-ng refuses them by its own name (`m13ng_spinor_cycle`). A model
//! this check cannot read (no `vertex_rules` array, a rule's particle or structure not declared, a term the structure
//! parser refuses) is refused [`SpinorRoleKind::Unreadable`] (fail closed). Every vertex rule of the file is read,
//! whatever its operator or loop order.

use std::{collections::BTreeMap, fmt};

use serde_json::Value;

use crate::rules_min::lorentz::{Factor, Name, parse_product, split_top};

/// The kind of a refusal of [`check`].
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SpinorRoleKind {
    /// (i): a summed spinor label not used exactly once as a row and once as a column.
    Dummy,
    /// (ii): a leg's spinor label used more than once or not a leg's, or a fermion leg's label missing.
    Leg,
    /// (iii): an open chain not from the barred-fermion leg (row) to the unbarred-fermion leg (column).
    Orientation,
    /// The model (or a term) cannot be read; fail closed.
    Unreadable,
}

impl SpinorRoleKind {
    /// `(i)`, `(ii)`, `(iii)` or `(unreadable)`.
    #[must_use]
    pub fn tag(self) -> &'static str {
        match self {
            Self::Dummy => "(i)",
            Self::Leg => "(ii)",
            Self::Orientation => "(iii)",
            Self::Unreadable => "(unreadable)",
        }
    }
}

/// A refusal of [`check`]: its kind and where (the rule, its operator, the Lorentz structure, the term numbered from
/// 1 with its text, the label), and what. `Display` is the detail: `"<kind> rule <rule> (<operator>), Lorentz
/// structure <structure>, term <n> \"<text>\": <what>"` (the parts known).
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SpinorRoleRefusal {
    /// The kind.
    pub kind: SpinorRoleKind,
    /// The vertex rule's name (empty: not at a rule).
    pub rule: String,
    /// The rule's operator.
    pub operator: String,
    /// The Lorentz structure's name (empty: not at a structure).
    pub structure: String,
    /// The term, from 1 (0: not at a term).
    pub term: usize,
    /// The term's text.
    pub text: String,
    /// The label concerned (`dummy(n)`, `idx(1,k)`; empty: none).
    pub label: String,
    /// What is refused.
    pub what: String,
}

impl fmt::Display for SpinorRoleRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.kind.tag())?;
        if !self.rule.is_empty() {
            write!(f, " rule {} ({})", self.rule, self.operator)?;
        }
        if !self.structure.is_empty() {
            write!(f, ", Lorentz structure {}", self.structure)?;
        }
        if self.term > 0 {
            write!(f, ", term {} {:?}", self.term, self.text)?;
        }
        write!(f, ": {}", self.what)
    }
}

impl std::error::Error for SpinorRoleRefusal {}

/// The declared role of a leg's particle.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct LegRole {
    /// The particle's name.
    pub particle: String,
    /// Its `pdg_code`.
    pub pdg_code: i64,
    /// Its `spin` (`2s + 1`).
    pub spin: i64,
}

impl LegRole {
    /// A fermion: `spin % 2 == 0` (FeynKit's `is_fermion`).
    #[must_use]
    pub fn is_fermion(&self) -> bool {
        self.spin % 2 == 0
    }

    /// The declared antiparticle: `pdg_code < 0` (FeynKit's `is_antiparticle`).
    #[must_use]
    pub fn is_barred(&self) -> bool {
        self.pdg_code < 0
    }

    fn describe(&self) -> String {
        let what = if !self.is_fermion() {
            format!("not a fermion, spin {}", self.spin)
        } else if self.is_barred() {
            "a barred fermion".to_owned()
        } else {
            "an unbarred fermion".to_owned()
        };
        format!("{}, pdg_code {}, {what}", self.particle, self.pdg_code)
    }
}

/// What [`census`] counted: the vertex rules read; the USES (a rule and one of its Lorentz columns) whose structure
/// has a spinor matrix; over those uses, the terms with a spinor matrix (`chain_terms`), the open chains, those of
/// them from a barred-fermion leg (row) to an unbarred-fermion leg (column) (`oriented`), and the closed chains.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct SpinorRoleCensus {
    /// Vertex rules read.
    pub rules: usize,
    /// (rule, column) uses whose structure has a spinor matrix.
    pub uses: usize,
    /// Terms with a spinor matrix, over those uses.
    pub chain_terms: usize,
    /// Open chains, over those uses.
    pub chains: usize,
    /// Open chains from a barred-fermion leg (row) to an unbarred-fermion leg (column).
    pub oriented: usize,
    /// Closed chains (cycles), over those uses.
    pub closed: usize,
}

fn unreadable(what: String) -> SpinorRoleRefusal {
    SpinorRoleRefusal {
        kind: SpinorRoleKind::Unreadable,
        rule: String::new(),
        operator: String::new(),
        structure: String::new(),
        term: 0,
        text: String::new(),
        label: String::new(),
        what,
    }
}

fn label(n: Name) -> String {
    match n {
        Name::E(k) => format!("idx(1,{k})"),
        Name::D(i) => format!("dummy({i})"),
    }
}

/// The declared role of every particle of `model` (`particles[]`: `name`, `pdg_code`, `spin`).
///
/// # Errors
///
/// [`SpinorRoleKind::Unreadable`]: no `particles` array, or a particle without a string `name` or an integer
/// `pdg_code` or `spin`.
#[allow(clippy::result_large_err)] // the refusal carries its typed location by value
pub fn declared_roles(model: &Value) -> Result<BTreeMap<String, LegRole>, SpinorRoleRefusal> {
    let ps = model["particles"].as_array().ok_or_else(|| unreadable("the model has no `particles` array".to_owned()))?;
    let mut out = BTreeMap::new();
    for (i, p) in ps.iter().enumerate() {
        let name = p["name"].as_str().ok_or_else(|| unreadable(format!("particle {i} has no string `name`")))?;
        let int = |key: &str| p[key].as_i64().ok_or_else(|| unreadable(format!("particle {name} has no integer `{key}`")));
        out.insert(
            name.to_owned(),
            LegRole {
                particle: name.to_owned(),
                pdg_code: int("pdg_code")?,
                spin: int("spin")?,
            },
        );
    }
    Ok(out)
}

/// The spinor matrices of one term, (row, column), in the order written; or the parser's message.
fn spinor_matrices(term: &str) -> Result<Vec<(Name, Name)>, String> {
    let (_, fs) = parse_product(term)?;
    Ok(fs
        .into_iter()
        .filter_map(|f| match f {
            Factor::Gamma(_, r, c) | Factor::Mat(_, r, c) => Some((r, c)),
            _ => None,
        })
        .collect())
}

/// A refusal of one part: (kind, label, what).
type PartRefusal = (SpinorRoleKind, String, String);

/// What one term holds: (open chains, oriented ones, closed chains); or the first part's refusal. The three parts in
/// order, each a function of its own that is total on ANY term (no panic, whatever the others would find).
fn check_term(ms: &[(Name, Name)], legs: &[LegRole]) -> Result<(usize, usize, usize), PartRefusal> {
    part_i(ms)?;
    part_ii(ms, legs)?;
    part_iii(ms, legs)
}

/// The spinor labels of a term in the order of first appearance, with their (row, column) counts.
fn label_counts(ms: &[(Name, Name)]) -> (Vec<Name>, BTreeMap<Name, (usize, usize)>) {
    let mut order: Vec<Name> = Vec::new();
    let mut count: BTreeMap<Name, (usize, usize)> = BTreeMap::new();
    for &(r, c) in ms {
        for (n, row) in [(r, true), (c, false)] {
            if !order.contains(&n) {
                order.push(n);
            }
            let e = count.entry(n).or_default();
            if row {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
        }
    }
    (order, count)
}

/// (i): every summed label once as a row and once as a column; the first other one in the order of first appearance.
fn part_i(ms: &[(Name, Name)]) -> Result<(), PartRefusal> {
    let (order, count) = label_counts(ms);
    for &n in &order {
        let Name::D(_) = n else { continue };
        let (r, c) = count[&n];
        let what = match (r, c) {
            (1, 1) => continue,
            (1, 0) => format!("a dummy used once: {} (as a row)", label(n)),
            (0, 1) => format!("a dummy used once: {} (as a column)", label(n)),
            (2, 0) => format!("a dummy used twice as a row: {}", label(n)),
            (0, 2) => format!("a dummy used twice as a column: {}", label(n)),
            _ => format!("a dummy used {} times: {} ({r} as a row, {c} as a column)", r + c, label(n)),
        };
        return Err((SpinorRoleKind::Dummy, label(n), what));
    }
    Ok(())
}

/// (ii): every leg label a leg's and used once; every fermion leg's label used.
fn part_ii(ms: &[(Name, Name)], legs: &[LegRole]) -> Result<(), PartRefusal> {
    let (order, count) = label_counts(ms);
    for &n in &order {
        let Name::E(k) = n else { continue };
        let (r, c) = count[&n];
        if r + c > 1 {
            return Err((SpinorRoleKind::Leg, label(n), format!("a leg label used {} times in spinor position: {}", r + c, label(n))));
        }
        if k == 0 || k > legs.len() {
            return Err((
                SpinorRoleKind::Leg,
                label(n),
                format!("a spinor label of no leg: {} (the rule has {} legs)", label(n), legs.len()),
            ));
        }
    }
    for (i, leg) in legs.iter().enumerate() {
        let n = Name::E(i + 1);
        if leg.is_fermion() && !count.contains_key(&n) {
            return Err((
                SpinorRoleKind::Leg,
                label(n),
                format!("a fermion leg's label missing: {} (leg {}, {})", label(n), i + 1, leg.describe()),
            ));
        }
    }
    Ok(())
}

/// The leg `k` (from 1) of `legs`, described; "no leg" outside.
fn leg_text(legs: &[LegRole], k: usize) -> String {
    k.checked_sub(1).and_then(|i| legs.get(i)).map_or_else(|| "no leg".to_owned(), LegRole::describe)
}

/// (iii): every OPEN chain, followed from a leg's label in a row through summed labels (each to the matrix whose row
/// it is) to a leg's label in a column, runs from a barred-fermion leg to an unbarred-fermion leg; then the closed
/// chains (the matrices on no open chain) are counted. A walk that does not end on a leg's column label (possible
/// only when (i) or (ii) would refuse) is not a chain here.
fn part_iii(ms: &[(Name, Name)], legs: &[LegRole]) -> Result<(usize, usize, usize), PartRefusal> {
    let mut next: BTreeMap<Name, usize> = BTreeMap::new(); // a row label -> its (first) matrix
    for (j, &(r, _)) in ms.iter().enumerate() {
        next.entry(r).or_insert(j);
    }
    let mut seen = vec![false; ms.len()];
    let (mut open, mut oriented, mut closed) = (0, 0, 0);
    for start in 0..ms.len() {
        let Name::E(a) = ms[start].0 else { continue };
        let mut j = start;
        let mut end = None;
        for _ in 0..ms.len() {
            seen[j] = true;
            match ms[j].1 {
                Name::E(b) => {
                    end = Some(b);
                    break;
                }
                c @ Name::D(_) => match next.get(&c) {
                    Some(&k) if !seen[k] => j = k,
                    _ => break,
                },
            }
        }
        let Some(b) = end else { continue };
        open += 1;
        let role = |k: usize| k.checked_sub(1).and_then(|i| legs.get(i));
        if role(a).is_some_and(|r| r.is_fermion() && r.is_barred()) && role(b).is_some_and(|c| c.is_fermion() && !c.is_barred()) {
            oriented += 1;
        } else {
            return Err((
                SpinorRoleKind::Orientation,
                label(Name::E(a)),
                format!(
                    "an open chain from {} (row; leg {a}, {}) to {} (column; leg {b}, {}): not from the barred-fermion leg (row) to the fermion leg (column)",
                    label(Name::E(a)),
                    leg_text(legs, a),
                    label(Name::E(b)),
                    leg_text(legs, b)
                ),
            ));
        }
    }
    for start in 0..ms.len() {
        if seen[start] {
            continue;
        }
        closed += 1;
        let mut j = start;
        loop {
            seen[j] = true;
            match ms[j].1 {
                c @ Name::D(_) => match next.get(&c) {
                    Some(&k) if !seen[k] => j = k,
                    _ => break,
                },
                Name::E(_) => break,
            }
        }
    }
    Ok((open, oriented, closed))
}

/// The census of the spinor roles of `model` ([`SpinorRoleCensus`]), refusing as [`check`] does.
///
/// # Errors
///
/// The first role violation in the file's order (rules, their Lorentz columns, terms): [`SpinorRoleKind`] (i), (ii),
/// (iii); or [`SpinorRoleKind::Unreadable`].
#[allow(clippy::result_large_err)] // the refusal carries its typed location by value
pub fn census(model: &Value) -> Result<SpinorRoleCensus, SpinorRoleRefusal> {
    let roles = declared_roles(model)?;
    let structures: BTreeMap<&str, &str> = model["lorentz_structures"]
        .as_array()
        .ok_or_else(|| unreadable("the model has no `lorentz_structures` array".to_owned()))?
        .iter()
        .filter_map(|l| Some((l["name"].as_str()?, l["structure"].as_str()?)))
        .collect();
    let rules = model["vertex_rules"].as_array().ok_or_else(|| unreadable("the model has no `vertex_rules` array".to_owned()))?;
    let mut out = SpinorRoleCensus::default();
    for (ri, r) in rules.iter().enumerate() {
        let name = r["name"].as_str().ok_or_else(|| unreadable(format!("vertex rule {ri} has no string `name`")))?;
        let op = r["operator"].as_str().unwrap_or_default();
        let at = |kind, structure: &str, term: usize, text: &str, label: String, what: String| SpinorRoleRefusal {
            kind,
            rule: name.to_owned(),
            operator: op.to_owned(),
            structure: structure.to_owned(),
            term,
            text: text.to_owned(),
            label,
            what,
        };
        let legs: Vec<LegRole> = r["particles"]
            .as_array()
            .ok_or_else(|| at(SpinorRoleKind::Unreadable, "", 0, "", String::new(), "no `particles` array".to_owned()))?
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let pn = p.as_str().unwrap_or_default();
                roles.get(pn).cloned().ok_or_else(|| {
                    at(SpinorRoleKind::Unreadable, "", 0, "", String::new(), format!("leg {}: the particle {p} is not declared", i + 1))
                })
            })
            .collect::<Result<_, _>>()?;
        out.rules += 1;
        let cols = r["lorentz_structures"]
            .as_array()
            .ok_or_else(|| at(SpinorRoleKind::Unreadable, "", 0, "", String::new(), "no `lorentz_structures` array".to_owned()))?;
        for c in cols {
            let ln = c.as_str().ok_or_else(|| at(SpinorRoleKind::Unreadable, "", 0, "", String::new(), format!("a column {c} not a name")))?;
            let text = structures.get(ln).ok_or_else(|| {
                at(SpinorRoleKind::Unreadable, ln, 0, "", String::new(), "the Lorentz structure is not declared".to_owned())
            })?;
            let mut used = false;
            for (ti, term) in split_top(text.trim(), '+').iter().enumerate() {
                let t = term.trim();
                let ms = spinor_matrices(t).map_err(|e| {
                    at(SpinorRoleKind::Unreadable, ln, ti + 1, t, String::new(), format!("the structure parser refuses the term: {e}"))
                })?;
                let (open, oriented, closed) =
                    check_term(&ms, &legs).map_err(|(kind, label, what)| at(kind, ln, ti + 1, t, label, what))?;
                if !ms.is_empty() {
                    used = true;
                    out.chain_terms += 1;
                }
                out.chains += open;
                out.oriented += oriented;
                out.closed += closed;
            }
            if used {
                out.uses += 1;
            }
        }
    }
    Ok(out)
}

/// The spinor-role check of a model file: every term of every Lorentz structure of every vertex rule, (i), (ii) and
/// (iii) above, on the JSON `Value` alone.
///
/// # Errors
///
/// The first violation in the file's order, by kind ([`SpinorRoleRefusal`]); never a panic.
///
/// ```
/// use feynkit_renorm::index_model::spinor_roles::{SpinorRoleKind, check};
/// let model = |s: &str| serde_json::json!({
///     "particles": [{"name": "f", "pdg_code": 1, "spin": 2}, {"name": "f~", "pdg_code": -1, "spin": 2}],
///     "lorentz_structures": [{"name": "Lor", "spins": [2, 2], "structure": s}],
///     "vertex_rules": [{"name": "V", "operator": "op", "particles": ["f~", "f"], "lorentz_structures": ["Lor"]}],
/// });
/// assert!(check(&model("Identity(idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))")).is_ok());
/// let e = check(&model("Identity(idx(1,2),idx(1,1))")).unwrap_err();
/// assert_eq!(e.kind, SpinorRoleKind::Orientation);
/// assert_eq!(e.to_string(), "(iii) rule V (op), Lorentz structure Lor, term 1 \"Identity(idx(1,2),idx(1,1))\": an open chain from idx(1,2) (row; leg 2, f, pdg_code 1, an unbarred fermion) to idx(1,1) (column; leg 1, f~, pdg_code -1, a barred fermion): not from the barred-fermion leg (row) to the fermion leg (column)");
/// ```
#[allow(clippy::result_large_err)] // the refusal carries its typed location by value
pub fn check(model: &Value) -> Result<(), SpinorRoleRefusal> {
    census(model).map(|_| ())
}
