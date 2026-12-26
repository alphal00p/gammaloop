//! The check of the multiplet rules: every rule of a model with an index-model
//! block, EXPANDED over the components of its declared slots with the block's
//! declared values, equals the rule(s) of the component model (MJ) it pairs
//! with, exactly, rule by rule.
//!
//! # What is compared
//!
//! A rule's value is `sum_r C_r (x) N_r (x) sum_c L_c GC_rc`: `C_r` a native
//! colour structure (UFO heads, or `1`), `N_r` the row's network (or `1`),
//! `L_c` a Lorentz structure, `GC_rc` a coupling. The Lorentz side is taken on
//! the canonical monomials of the full split ([`crate::rules_min::lorentz`]),
//! the coupling side on the monomials of its Laurent polynomial
//! ([`crate::rules_min::poly`]); the group side is evaluated at EVERY component
//! of every colour leg (`3`, `-3`, `8`) and, for the legs with SU(2) slots, at
//! every SU(2) component tuple that MJ writes (components non-decreasing on
//! identical legs, the writer's choice). Values in `GF(p)` in every field of
//! the crate's decisions ([`crate::index_model::values::fields`], which are
//! [`crate::exact::decision_fields`]): the group tables of SU(3) are not
//! rational (`lambda_8`); the Lorentz and coupling coefficients are exact.
//!
//! # The component model's colour heads, derived
//!
//! MJ's `T(a, i, jb)` is the generator with its row on the colour-3 leg `i`
//! (the engine's chain order) and its `f`, `d` are DEFINED by the engine as the
//! structure constants of those matrices. Here the matrices are the declared
//! generator read with convention (ii), `t^a_{i jb} = TG(a, jb, i)` (the
//! builtin `generator_F` of `fr/groups`, NOT the values of the model under
//! test), and `f`, `d` are COMPUTED from `[t^a, t^b] = i f^{abc} t^c` and
//! `{t^a, t^b} = (delta^{ab}/N) 1 + d^{abc} t^c` (projected with the inverse of
//! `Tr(t^c t^e)`; the relation is then verified exactly). The sign of `f`
//! (and of `d`) against the declared `fG` (`dG`) of the model is reported: it
//! comes out of this computation, it is not an input.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde_json::Value;
use sha2::{Digest, Sha256};

use crate::{
    closed_list::{ReaderRefusal, ReaderRefusalKind},
    exact::PrimeField,
    index_model::{
        Arg, Dual, Entries, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Head, IndexModel, Label,
        OpenLabel, Qi, ValueTable,
        canon::Declarations,
        values::{self, ConcreteTables},
    },
    rules_min::{lorentz::split_structure, num::Q, poly},
    writer::index_rules::{IndexLayout, skeleton},
};

type Coord = (String, String);
/// (row, column) of a rule -> its coordinates and coefficients.
type Cells = BTreeMap<(usize, usize), Vec<(Coord, Q)>>;

/// A rule of a format-2 file.
#[derive(Clone, Debug)]
struct Rule {
    name: String,
    particles: Vec<String>,
    operator: String,
    role: String,
    loop_order: i64,
    orders: BTreeMap<String, i64>,
    colours: Vec<String>,
}

/// The data of one particle: its field (`multiplet.name`), its SU(2)
/// component, its colour code.
#[derive(Clone, Debug)]
struct Part {
    field: String,
    wcomp: Option<i64>,
    colour: i64,
    antiname: String,
}

struct File {
    parts: HashMap<String, Part>,
    rules: Vec<Rule>,
    /// (row, column) of a rule -> its coordinates (Lorentz monomial, coupling monomial).
    cells: HashMap<String, Cells>,
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or_default().to_owned()
}

fn read_file(doc: &Value) -> Result<File, String> {
    let mut parts = HashMap::new();
    for p in doc["particles"].as_array().ok_or("no particles")? {
        parts.insert(
            s(&p["name"]),
            Part {
                field: s(&p["multiplet"]["name"]),
                wcomp: p["multiplet"]["components"]["W"].as_i64(),
                colour: p["color"].as_i64().unwrap_or(1),
                antiname: s(&p["antiname"]),
            },
        );
    }
    let mut orders: HashMap<String, BTreeMap<String, i64>> = HashMap::new();
    let mut polys: HashMap<String, poly::Poly> = HashMap::new();
    for c in doc["couplings"].as_array().ok_or("no couplings")? {
        let n = s(&c["name"]);
        let mut o = BTreeMap::new();
        for x in c["orders"].as_array().into_iter().flatten() {
            o.insert(s(&x[0]), x[1].as_i64().unwrap_or(0));
        }
        orders.insert(n.clone(), o);
        let e = c["expression"]
            .as_str()
            .ok_or_else(|| format!("coupling {n}: no expression"))?;
        polys.insert(n, poly::parse(e)?);
    }
    let mut lor: HashMap<String, Vec<(String, Q)>> = HashMap::new();
    for l in doc["lorentz_structures"]
        .as_array()
        .ok_or("no lorentz_structures")?
    {
        let split = split_structure(l["structure"].as_str().unwrap_or_default())?;
        lor.insert(
            s(&l["name"]),
            split
                .into_iter()
                .map(|(m, c)| (format!("{m:?}"), c))
                .collect(),
        );
    }
    let mut rules = Vec::new();
    let mut cells = HashMap::new();
    for r in doc["vertex_rules"].as_array().ok_or("no vertex_rules")? {
        let name = s(&r["name"]);
        let strs = |v: &Value| -> Vec<String> {
            v.as_array()
                .into_iter()
                .flatten()
                .map(|x| x.as_str().unwrap_or_default().to_owned())
                .collect()
        };
        let lorentz = strs(&r["lorentz_structures"]);
        let couplings: Vec<Vec<Option<String>>> = r["couplings"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|row| {
                row.as_array()
                    .into_iter()
                    .flatten()
                    .map(|x| x.as_str().map(str::to_owned))
                    .collect()
            })
            .collect();
        let mut ords: BTreeSet<BTreeMap<String, i64>> = BTreeSet::new();
        let mut cell: BTreeMap<(usize, usize), Vec<(Coord, Q)>> = BTreeMap::new();
        for (i, row) in couplings.iter().enumerate() {
            for (j, g) in row.iter().enumerate() {
                let Some(g) = g else { continue };
                ords.insert(orders.get(g).cloned().unwrap_or_default());
                let p = polys
                    .get(g)
                    .ok_or_else(|| format!("{name}: unknown coupling {g}"))?;
                let l = lor
                    .get(&lorentz[j])
                    .ok_or_else(|| format!("{name}: unknown structure {}", lorentz[j]))?;
                let mut v = Vec::new();
                for (lm, lc) in l {
                    for (pm, pc) in p {
                        v.push(((lm.clone(), poly::mono_text(pm)), lc.mul(pc)));
                    }
                }
                cell.insert((i, j), v);
            }
        }
        if ords.len() > 1 {
            return Err(format!("{name}: couplings of {} order classes", ords.len()));
        }
        cells.insert(name.clone(), cell);
        rules.push(Rule {
            name,
            particles: strs(&r["particles"]),
            operator: s(&r["operator"]),
            role: s(&r["role"]),
            loop_order: r["loop_order"].as_i64().unwrap_or(-1),
            orders: ords.into_iter().next().unwrap_or_default(),
            colours: strs(&r["color_structures"]),
        });
    }
    Ok(File {
        parts,
        rules,
        cells,
    })
}

// ------------------------------------------------------------------------------ colour

/// The component model's colour tables in one field: `t[a][i][jb]`, `f`, `d`.
#[derive(Clone, Debug)]
pub struct ColourTables {
    t: Vec<u64>,
    f: Vec<u64>,
    d: Vec<u64>,
    n: usize,
    na: usize,
}

impl ColourTables {
    fn t(&self, a: usize, i: usize, j: usize) -> u64 {
        self.t[(a * self.n + i) * self.n + j]
    }
}

fn inverse(field: &PrimeField, m: &[Vec<u64>]) -> Result<Vec<Vec<u64>>, String> {
    let n = m.len();
    let mut a: Vec<Vec<u64>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut x = r.clone();
            x.extend((0..n).map(|j| u64::from(i == j)));
            x
        })
        .collect();
    for c in 0..n {
        let p = (c..n)
            .find(|&r| a[r][c] != 0)
            .ok_or("the trace form is singular")?;
        a.swap(c, p);
        let inv = field.inv(a[c][c]).map_err(|e| e.to_string())?;
        for x in a[c].iter_mut() {
            *x = field.mul(*x, inv);
        }
        for r in 0..n {
            if r != c && a[r][c] != 0 {
                let k = a[r][c];
                let rowc = a[c].clone();
                for (x, y) in a[r].iter_mut().zip(&rowc) {
                    *x = field.sub(*x, field.mul(k, *y));
                }
            }
        }
    }
    Ok(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

/// The component model's colour tables derived in `field` from the builtin
/// generator of the SU(3) factor `factor` of `model` (module documentation):
/// `t^a_{i jb} = TG(a, jb, i)`, `f` and `d` computed and verified.
///
/// # Errors
///
/// The block's tables, a singular trace form, a relation that fails.
pub fn colour_tables(
    model: &crate::spec::Model,
    factor: &str,
    field: &PrimeField,
) -> Result<ColourTables, String> {
    let lay = IndexLayout {
        declared: BTreeSet::from([factor.to_owned()]),
    };
    let sk = skeleton(model, &lay, None);
    let tabs = values::concrete_tables(&sk, model.name(), field).map_err(|e| e.to_string())?;
    let tg = tabs
        .plus
        .get(&format!("T{factor}"))
        .ok_or("no generator table")?;
    let (na, n) = (tg.shape[0], tg.shape[1]);
    let mut t = vec![0u64; na * n * n];
    for a in 0..na {
        for i in 0..n {
            for j in 0..n {
                // the row of the component model's T is the colour-3 leg i
                t[(a * n + i) * n + j] = tg.get(&[a, j, i]);
            }
        }
    }
    let mat = |a: usize| -> Vec<Vec<u64>> {
        (0..n)
            .map(|i| (0..n).map(|j| t[(a * n + i) * n + j]).collect())
            .collect()
    };
    let mm = |x: &[Vec<u64>], y: &[Vec<u64>]| -> Vec<Vec<u64>> {
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|k| (0..n).fold(0, |acc, j| field.add(acc, field.mul(x[i][j], y[j][k]))))
                    .collect()
            })
            .collect()
    };
    let tr = |x: &[Vec<u64>]| (0..n).fold(0, |acc, i| field.add(acc, x[i][i]));
    let ms: Vec<Vec<Vec<u64>>> = (0..na).map(mat).collect();
    let k: Vec<Vec<u64>> = (0..na)
        .map(|c| (0..na).map(|e| tr(&mm(&ms[c], &ms[e]))).collect())
        .collect();
    let kinv = inverse(field, &k)?;
    let i = field.i().map_err(|e| e.to_string())?;
    let minus_i = field.neg(i);
    let ninv = field.inv(n as u64 % field.p()).map_err(|e| e.to_string())?;
    let mut f = vec![0u64; na * na * na];
    let mut d = vec![0u64; na * na * na];
    for a in 0..na {
        for b in 0..na {
            let ab = mm(&ms[a], &ms[b]);
            let ba = mm(&ms[b], &ms[a]);
            let comm: Vec<Vec<u64>> = (0..n)
                .map(|x| (0..n).map(|y| field.sub(ab[x][y], ba[x][y])).collect())
                .collect();
            let anti: Vec<Vec<u64>> = (0..n)
                .map(|x| {
                    (0..n)
                        .map(|y| {
                            let mut v = field.add(ab[x][y], ba[x][y]);
                            if x == y && a == b {
                                v = field.sub(v, ninv);
                            }
                            v
                        })
                        .collect()
                })
                .collect();
            let pc: Vec<u64> = (0..na).map(|e| tr(&mm(&comm, &ms[e]))).collect();
            let pa: Vec<u64> = (0..na).map(|e| tr(&mm(&anti, &ms[e]))).collect();
            for c in 0..na {
                let mut fc = 0;
                let mut dc = 0;
                for e in 0..na {
                    fc = field.add(fc, field.mul(pc[e], kinv[e][c]));
                    dc = field.add(dc, field.mul(pa[e], kinv[e][c]));
                }
                f[(a * na + b) * na + c] = field.mul(minus_i, fc);
                d[(a * na + b) * na + c] = dc;
            }
            // verify both relations exactly
            for x in 0..n {
                for y in 0..n {
                    let mut rc = 0;
                    let mut ra = if x == y && a == b { ninv } else { 0 };
                    for c in 0..na {
                        rc = field.add(rc, field.mul(f[(a * na + b) * na + c], ms[c][x][y]));
                        ra = field.add(ra, field.mul(d[(a * na + b) * na + c], ms[c][x][y]));
                    }
                    if comm[x][y] != field.mul(i, rc) || field.add(ab[x][y], ba[x][y]) != ra {
                        return Err(format!(
                            "the component model's colour relations fail at ({a},{b},{x},{y})"
                        ));
                    }
                }
            }
        }
    }
    Ok(ColourTables { t, f, d, n, na })
}

/// The sign `s` with `table = s * reference` elementwise (`None` if neither).
fn sign_of(field: &PrimeField, table: &[u64], reference: &[u64]) -> Option<i64> {
    if table == reference {
        Some(1)
    } else if table
        .iter()
        .zip(reference)
        .all(|(x, y)| *x == field.neg(*y))
    {
        Some(-1)
    } else {
        None
    }
}

/// The refusal of a colour factor whose arguments cannot be evaluated (it was a panic): an argument that names a
/// leg of the rule without colour (colour code `1`) or no leg of the rule, the argument `0`, `T`, `f` or `d`
/// without three arguments or `Identity` without two, a dummy no head gives a dimension.
pub const COLOUR_ARGUMENT: &str = "ColourArgument";

/// The factors `(head, arguments)` of a UFO colour structure over legs of the colour codes `legs` (`legs[k]` the code
/// of leg `k + 1`, `1` for none), EVERY argument checked before any value is computed. A head outside `T`, `f`, `d`
/// and `Identity`, the arity, the argument `0`, a leg outside the rule, a leg without colour. THE REPRESENTATION of
/// each argument against the colour code of the leg it names. The conventions are those of the UFO colour objects as
/// this crate reads them (the tables of [`colour_tables`]: `t[a][i][jb]`, and the evaluation in `ufo_colour`):
/// `T(a,i,j)` is (8, 3, -3), `a` an adjoint index, `i` a triplet leg's, `j` an antitriplet leg's; `f(a,b,c)` and
/// `d(a,b,c)` are (8, 8, 8); `Identity(i,j)` joins conjugate legs, (8, 8), (3, -3) or (-3, 3). `Epsilon` and
/// `EpsilonBar` are not read (a head outside the four is refused). A colour leg is 3, -3 or
/// 8. A dummy (a negative argument) takes the representation of its FIRST use; its other use is the conjugate slot
/// (adjoint with adjoint, a 3-slot with a -3-slot), and a dummy is used exactly twice. Otherwise an adjoint leg in a
/// fundamental slot would index `ColourTables::t` out of range (a panic), and a leg of another representation of the
/// same dimension was evaluated silently. The callers read a structure that starts with the label head `lab(` as
/// `"1"` before this check (multiplet_check.rs, `m1` and `m4`: the label rows of carrier 2, `crate::label_probe`, on
/// colour-1 legs), so a label is never checked here.
///
/// # Errors
///
/// [`COLOUR_ARGUMENT`] ([`ReaderRefusalKind::ColourArgument`], naming the factor or the dummy); a head outside the
/// four and an unreadable factor: [`ReaderRefusalKind::Unreadable`].
pub(crate) fn colour_arguments(
    text: &str,
    legs: &[i64],
) -> Result<Vec<(String, Vec<i64>)>, ReaderRefusal> {
    let colour_argument = |factor: String, text: String| {
        ReaderRefusal::new(ReaderRefusalKind::ColourArgument, factor, text)
    };
    if text.trim() == "1" {
        return Ok(Vec::new());
    }
    // factors (head, args)
    let mut factors: Vec<(String, Vec<i64>)> = Vec::new();
    for f in text.split('*') {
        let f = f.trim();
        let (h, rest) = f
            .split_once('(')
            .ok_or_else(|| format!("colour factor {f:?} in {text:?}"))?;
        let args: Vec<i64> = rest
            .trim_end_matches(')')
            .split(',')
            .map(|x| x.trim().parse::<i64>())
            .collect::<Result<_, _>>()
            .map_err(|_| format!("colour arguments of {f:?}"))?;
        factors.push((h.to_owned(), args));
    }
    // Every argument checked BEFORE evaluation, by name, never a panic
    for (h, a) in &factors {
        let n = match h.as_str() {
            "T" | "f" | "d" => 3,
            "Identity" => 2,
            // before: a head outside the four WITHOUT a dummy was evaluated as `Identity` (or panicked on `a[1]`)
            other => return Err(format!("colour head {other} in {text:?}").into()),
        };
        if a.len() != n {
            return Err(colour_argument(
                format!("{h}{a:?}"),
                format!(
                    "{COLOUR_ARGUMENT}: the colour factor {h}{a:?} in {text:?} has {} arguments, not {n}",
                    a.len()
                ),
            ));
        }
        for &x in a {
            if x == 0 {
                return Err(colour_argument(
                    format!("{h}{a:?}"),
                    format!(
                        "{COLOUR_ARGUMENT}: the colour factor {h}{a:?} in {text:?} has the argument 0, neither a leg nor a dummy"
                    ),
                ));
            }
            if x > 0 {
                match usize::try_from(x - 1).ok().and_then(|k| legs.get(k)) {
                    None => {
                        return Err(colour_argument(
                            format!("{h}{a:?}"),
                            format!(
                                "{COLOUR_ARGUMENT}: the colour factor {h}{a:?} in {text:?} names leg {x}; the rule has {} legs",
                                legs.len()
                            ),
                        ));
                    }
                    Some(1) => {
                        return Err(colour_argument(
                            format!("{h}{a:?}"),
                            format!(
                                "{COLOUR_ARGUMENT}: the colour factor {h}{a:?} in {text:?} names leg {x}, which carries no colour (its colour code is 1)"
                            ),
                        ));
                    }
                    Some(_) => {}
                }
            }
        }
    }
    // THE REPRESENTATION (the conventions above)
    let conj = |c: i64| if c == 8 { 8 } else { -c };
    let leg = |x: i64| {
        usize::try_from(x - 1)
            .ok()
            .and_then(|k| legs.get(k))
            .copied()
    };
    let mut dummies: BTreeMap<i64, Vec<(String, Option<i64>)>> = BTreeMap::new();
    for (h, a) in &factors {
        let factor = format!("{h}{a:?}");
        // the slot codes: an `Identity` takes them from its leg (the other slot the conjugate); of two dummies, none
        let slots: [Option<i64>; 3] = match h.as_str() {
            "T" => [Some(8), Some(3), Some(-3)],
            "f" | "d" => [Some(8), Some(8), Some(8)],
            _ => match (a[0] > 0, a[1] > 0) {
                (true, _) => [leg(a[0]), leg(a[0]).map(conj), None],
                (false, true) => [leg(a[1]).map(conj), leg(a[1]), None],
                (false, false) => [None, None, None],
            },
        };
        for (&x, s) in a.iter().zip(slots) {
            if x < 0 {
                dummies.entry(x).or_default().push((factor.clone(), s));
                continue;
            }
            let Some(c) = leg(x) else {
                return Err(colour_argument(
                    factor.clone(),
                    format!(
                        "{COLOUR_ARGUMENT}: the colour factor {factor} in {text:?} names leg {x}; the rule has {} legs",
                        legs.len()
                    ),
                ));
            };
            if !matches!(c, 3 | -3 | 8) {
                return Err(colour_argument(
                    factor.clone(),
                    format!(
                        "{COLOUR_ARGUMENT}: the colour factor {factor} in {text:?} names leg {x} of colour code {c}; this reader evaluates the codes 3, -3 and 8"
                    ),
                ));
            }
            if let Some(s) = s
                && c != s
            {
                return Err(colour_argument(
                    factor.clone(),
                    format!(
                        "{COLOUR_ARGUMENT}: the colour factor {factor} in {text:?} names leg {x} of colour code {c} in a slot of the representation {s} (T(a,i,j) = (8, 3, -3), f and d (8, 8, 8), Identity conjugate legs)"
                    ),
                ));
            }
        }
    }
    // in the order of their first use (the first dummy of the text is named first)
    let mut first_use: Vec<i64> = Vec::new();
    for (_, a) in &factors {
        for &x in a {
            if x < 0 && !first_use.contains(&x) {
                first_use.push(x);
            }
        }
    }
    for x in &first_use {
        let uses = &dummies[x];
        if uses.len() != 2 {
            return Err(colour_argument(
                format!("dummy {x}"),
                format!(
                    "{COLOUR_ARGUMENT}: the dummy {x} in {text:?} is used {} times; a dummy is a contracted pair, used exactly twice",
                    uses.len()
                ),
            ));
        }
        if let (Some(s0), Some(s1)) = (uses[0].1, uses[1].1)
            && s1 != conj(s0)
        {
            return Err(colour_argument(
                format!("dummy {x}"),
                format!(
                    "{COLOUR_ARGUMENT}: the dummy {x} in {text:?} takes the representation {s0} at its first use ({}) and {s1} at its second ({}), not the conjugate {}",
                    uses[0].0,
                    uses[1].0,
                    conj(s0)
                ),
            ));
        }
    }
    Ok(factors)
}

/// The value of a UFO colour structure over the colour legs (`legs[k]` the
/// colour code of leg `k + 1`, `1` for none), row-major over the legs with a
/// colour code other than `1`.
///
/// # Errors
///
/// [`COLOUR_ARGUMENT`] (every argument checked before any value is computed, by [`colour_arguments`]: refused
/// [`ReaderRefusalKind::ColourArgument`], naming the factor); a head outside `T`, `f`, `d` and `Identity` and an
/// unreadable factor: [`ReaderRefusalKind::Unreadable`].
fn ufo_colour(
    field: &PrimeField,
    tabs: &ColourTables,
    text: &str,
    legs: &[i64],
) -> Result<Vec<u64>, ReaderRefusal> {
    let colour_argument = |factor: String, text: String| {
        ReaderRefusal::new(ReaderRefusalKind::ColourArgument, factor, text)
    };
    let open: Vec<usize> = (0..legs.len()).filter(|&k| legs[k] != 1).collect();
    let dim = |c: i64| if c == 8 { tabs.na } else { tabs.n };
    let dims: Vec<usize> = open.iter().map(|&k| dim(legs[k])).collect();
    let total: usize = dims.iter().product();
    if text.trim() == "1" {
        return Ok(vec![1; total]);
    }
    let factors = colour_arguments(text, legs)?;
    // dummy dimensions from the heads
    let mut ddim: BTreeMap<i64, usize> = BTreeMap::new();
    for (h, a) in &factors {
        for (p, x) in a.iter().enumerate() {
            if *x < 0 {
                let dm = match h.as_str() {
                    "T" => {
                        if p == 0 {
                            tabs.na
                        } else {
                            tabs.n
                        }
                    }
                    "f" | "d" => tabs.na,
                    "Identity" => {
                        // the other argument's dimension
                        let o = a[1 - p];
                        if o > 0 { dim(legs[o as usize - 1]) } else { 0 }
                    }
                    other => return Err(format!("colour head {other} in {text:?}").into()),
                };
                if dm > 0 {
                    ddim.insert(*x, dm);
                }
            }
        }
    }
    // Every dummy has a dimension (an `Identity` of two dummies, or of a dummy and a leg without colour, gives none)
    if let Some(x) = factors
        .iter()
        .flat_map(|(_, a)| a.iter())
        .find(|x| **x < 0 && !ddim.contains_key(x))
    {
        return Err(colour_argument(
            format!("dummy {x}"),
            format!(
                "{COLOUR_ARGUMENT}: the dummy {x} in {text:?} has no dimension (no head gives it one)"
            ),
        ));
    }
    let dummies: Vec<(i64, usize)> = ddim.into_iter().collect();
    let mut out = vec![0u64; total];
    let mut open_ix = vec![0usize; open.len()];
    for (slot, o) in out.iter_mut().enumerate() {
        let mut rem = slot;
        for q in (0..open.len()).rev() {
            open_ix[q] = rem % dims[q];
            rem /= dims[q];
        }
        let nd: usize = dummies.iter().map(|(_, d)| d).product();
        let mut acc = 0u64;
        let mut dix = vec![0usize; dummies.len()];
        for dslot in 0..nd {
            let mut r2 = dslot;
            for q in (0..dummies.len()).rev() {
                dix[q] = r2 % dummies[q].1;
                r2 /= dummies[q].1;
            }
            let val = |x: i64| -> usize {
                if x > 0 {
                    let k = x as usize - 1;
                    open_ix[open
                        .iter()
                        .position(|&o| o == k)
                        .expect("an open colour leg")]
                } else {
                    dix[dummies.iter().position(|(d, _)| *d == x).expect("a dummy")]
                }
            };
            let mut prod = 1u64;
            for (h, a) in &factors {
                let v = match h.as_str() {
                    "T" => tabs.t(val(a[0]), val(a[1]), val(a[2])),
                    "f" => tabs.f[(val(a[0]) * tabs.na + val(a[1])) * tabs.na + val(a[2])],
                    "d" => tabs.d[(val(a[0]) * tabs.na + val(a[1])) * tabs.na + val(a[2])],
                    _ => u64::from(val(a[0]) == val(a[1])),
                };
                prod = field.mul(prod, v);
                if prod == 0 {
                    break;
                }
            }
            acc = field.add(acc, prod);
        }
        *o = acc;
    }
    Ok(out)
}

// ------------------------------------------------------------------------------ the block

struct Block {
    model: IndexModel,
    decl: Declarations,
    /// particle -> its slot spaces (written, or the duals of the partner's).
    slots: HashMap<String, Vec<String>>,
}

fn read_block(doc: &Value, file: &File) -> Result<Option<Block>, String> {
    let Some(model) = IndexModel::from_model(doc).map_err(|e| e.to_string())? else {
        return Ok(None);
    };
    let dual_of = |sp: &str| -> String {
        model
            .index_spaces
            .iter()
            .find(|x| x.name == sp)
            .map(|x| match &x.dual {
                Dual::SelfDual => sp.to_owned(),
                Dual::Space(d) => d.clone(),
            })
            .unwrap_or_else(|| sp.to_owned())
    };
    let mut slots = HashMap::new();
    for (name, p) in &file.parts {
        let v = match model.particles.get(name) {
            Some(e) => e.slots.clone(),
            None => match model.particles.get(&p.antiname) {
                Some(e) => e.slots.iter().map(|x| dual_of(x)).collect(),
                None => return Err(format!("particle {name} not covered by the block")),
            },
        };
        slots.insert(name.clone(), v);
    }
    let decl = Declarations::from_model(&model);
    Ok(Some(Block { model, decl, slots }))
}

fn row_network(block: &Block, rule: &Rule, row: usize) -> Result<ExplicitNetwork, String> {
    let entry = block
        .model
        .rules
        .get(&rule.name)
        .ok_or_else(|| format!("{}: no index_model.rules entry", rule.name))?;
    let net = &entry
        .rows
        .get(row)
        .ok_or_else(|| format!("{}: no row {row}", rule.name))?
        .network;
    let mut out = ExplicitNetwork::default();
    for t in &net.terms {
        let mut factors = Vec::new();
        for f in &t.factors {
            let spaces: Vec<String> = match &f.head {
                Head::Tensor(n) => block.decl.tensors.get(n).ok_or("unknown tensor")?.0.clone(),
                Head::Delta(sp) => vec![
                    sp.clone(),
                    block.decl.spaces.get(sp).ok_or("unknown space")?.1.clone(),
                ],
            };
            let mut args = Vec::new();
            for (a, sp) in f.args.iter().zip(&spaces) {
                args.push(match *a {
                    Arg::Sum(n) => Label::Summed(n),
                    Arg::Leg { leg, nth } => {
                        let ps = &block.slots[&rule.particles[leg as usize - 1]];
                        let cands: Vec<usize> = ps
                            .iter()
                            .enumerate()
                            .filter(|(_, x)| *x == sp)
                            .map(|(k, _)| k)
                            .collect();
                        let k = *cands
                            .get(nth.map_or(0, |n| n as usize - 1))
                            .ok_or_else(|| format!("{}: leg {leg} has no slot {sp}", rule.name))?;
                        Label::Open(OpenLabel {
                            leg,
                            slot: k as u32,
                        })
                    }
                });
            }
            factors.push(ExplicitFactor {
                head: f.head.clone(),
                args,
            });
        }
        out.terms.push(ExplicitTerm {
            coef: t.coef.clone(),
            params: t.params.clone(),
            dims: Default::default(),
            factors,
        });
    }
    Ok(out)
}

// ------------------------------------------------------------------------------ the comparison

/// The result of rung M1 on one model.
///
/// A name repeated within a kind (two particles, parameters, Lorentz structures or couplings of one file with the same
/// name) is REFUSED by name in the admission of either file ([`crate::closed_list::repeated_names`]), never merged.
#[derive(Clone, Debug, Default)]
pub struct M1Report {
    /// Rules of the model.
    pub model_rules: usize,
    /// Rules of MJ.
    pub mj_rules: usize,
    /// MJ rules paired with a rule of the model (and compared).
    pub mj_covered: usize,
    /// (rule, SU(2) tuple) comparisons.
    pub comparisons: usize,
    /// Of those, with a non-zero value.
    pub nonzero: usize,
    /// (coordinate x colour component) values compared, over both primes.
    pub values: usize,
    /// Failures, each named.
    pub failures: Vec<String>,
    /// model rule -> the MJ rules it pairs with.
    pub pairing: BTreeMap<String, BTreeSet<String>>,
    /// The derived sign of MJ's `f` against the model's `fG`, and of `d` against `dG`.
    pub colour_signs: (Option<i64>, Option<i64>),
    /// Rules of the model whose value is zero at every tuple.
    pub zero_rules: Vec<String>,
    /// Rules of MJ paired with no rule of the model, each ZERO by its own value
    /// (the colour heads evaluated: a cancellation by the Lie algebra).
    pub mj_zero_unpaired: Vec<String>,
    /// [`crate::closed_list::PI_STATEMENT`] verbatim when either file reads a named indeterminate.
    pub statement: Option<&'static str>,
}

fn image(field: &PrimeField, q: &Q) -> Result<u64, String> {
    let re = field.rational(&q.re).map_err(|e| e.to_string())?;
    let im = field.rational(&q.im).map_err(|e| e.to_string())?;
    let i = field.i().map_err(|e| e.to_string())?;
    Ok(field.add(re, field.mul(im, i)))
}

type Value2 = BTreeMap<Coord, Vec<u64>>;

fn add_cells(
    field: &PrimeField,
    out: &mut Value2,
    cells: &[(Coord, Q)],
    colour: &[u64],
) -> Result<(), String> {
    for (c, q) in cells {
        let x = image(field, q)?;
        if x == 0 {
            continue;
        }
        let e = out
            .entry(c.clone())
            .or_insert_with(|| vec![0; colour.len()]);
        for (v, col) in e.iter_mut().zip(colour) {
            if *col != 0 {
                *v = field.add(*v, field.mul(x, *col));
            }
        }
    }
    Ok(())
}

/// Rung M1: the model `doc` against the component model `mj`.
///
/// # Errors
///
/// A file this check cannot read (the failures of the comparison itself are
/// in the report).
pub fn m1(spec: &crate::spec::Model, mj: &Value, doc: &Value) -> Result<M1Report, String> {
    // BOTH inputs under the closed list (crate::closed_list) before anything is read: every coupling's expression (its
    // names resolved: declared parameters, internal ones through their own admitted expressions) and structure
    let mut admission = crate::closed_list::admit_model(mj).map_err(|e| format!("MJ: {e}"))?;
    admission.join(&crate::closed_list::admit_model(doc).map_err(|e| format!("the model: {e}"))?);
    // The two files are read by name together (`rules_min::poly`): one's epsilon is no parameter of the other
    crate::closed_list::admit_pair(mj, doc).map_err(|e| format!("MJ and the model: {e}"))?;
    let fm = read_file(mj)?;
    let fx = read_file(doc)?;
    let block = read_block(doc, &fx)?;
    let mut rep = M1Report {
        model_rules: fx.rules.len(),
        mj_rules: fm.rules.len(),
        statement: admission.statement(),
        ..Default::default()
    };
    // MJ particles by (field, SU(2) component)
    let mut mj_part: HashMap<(String, Option<i64>), String> = HashMap::new();
    for (n, p) in &fm.parts {
        mj_part.insert((p.field.clone(), p.wcomp), n.clone());
    }
    type Key = (String, String, i64, BTreeMap<String, i64>, Vec<String>);
    let mut mj_rules: HashMap<Key, Vec<usize>> = HashMap::new();
    for (i, r) in fm.rules.iter().enumerate() {
        mj_rules
            .entry((
                r.operator.clone(),
                r.role.clone(),
                r.loop_order,
                r.orders.clone(),
                r.particles.clone(),
            ))
            .or_default()
            .push(i);
    }
    let colour_factor: Option<String> = spec
        .group()
        .factors()
        .iter()
        .find(|f| !f.is_abelian() && f.n() == 3)
        .map(|f| f.name().to_owned());
    let fields = values::fields();
    let mut ctabs = Vec::new();
    let mut xtabs: Vec<Option<ConcreteTables>> = Vec::new();
    for field in &fields {
        let ct = match &colour_factor {
            Some(f) => Some(colour_tables(spec, f, field)?),
            None => None,
        };
        ctabs.push(ct);
        xtabs.push(match &block {
            Some(b) => Some(
                values::concrete_tables(&b.model, spec.name(), field).map_err(|e| e.to_string())?,
            ),
            None => None,
        });
    }
    if let (Some(f), Some(ct), Some(xt)) = (&colour_factor, &ctabs[0], &xtabs[0]) {
        let fg = xt.plus.get(&format!("f{f}")).map(|d| d.data.clone());
        let dg = xt.plus.get(&format!("d{f}")).map(|d| d.data.clone());
        rep.colour_signs = (
            fg.and_then(|x| sign_of(&fields[0], &ct.f, &x)),
            dg.and_then(|x| sign_of(&fields[0], &ct.d, &x)),
        );
    }
    let mut covered: HashMap<usize, String> = HashMap::new();
    for rule in &fx.rules {
        let legs = &rule.particles;
        // the declared slots of the legs: (leg, slot, space)
        let mut open: Vec<(OpenLabel, String)> = Vec::new();
        if let Some(b) = &block {
            for (k, p) in legs.iter().enumerate() {
                for (s, sp) in b.slots[p].iter().enumerate() {
                    open.push((
                        OpenLabel {
                            leg: k as u32 + 1,
                            slot: s as u32,
                        },
                        sp.clone(),
                    ));
                }
            }
        }
        let has_rows = block
            .as_ref()
            .is_some_and(|b| b.model.rules.contains_key(&rule.name));
        if !open.is_empty() && !has_rows {
            rep.failures.push(format!(
                "{}: declared slots without an index_model.rules entry",
                rule.name
            ));
            continue;
        }
        // SU(2) slots per leg
        let wdim: Vec<Option<(usize, usize)>> = (0..legs.len())
            .map(|k| {
                open.iter()
                    .position(|(o, sp)| o.leg as usize == k + 1 && sp.starts_with("W."))
                    .map(|i| (i, if open[i].1 == "W.A" { 3 } else { 2 }))
            })
            .collect();
        // the component tuples MJ writes: non-decreasing on identical legs
        let mut tuples: Vec<Vec<usize>> = vec![Vec::new()];
        for w in &wdim {
            let n = w.map_or(1, |x| x.1);
            tuples = tuples
                .into_iter()
                .flat_map(|t| {
                    (0..n).map(move |c| {
                        let mut t = t.clone();
                        t.push(c);
                        t
                    })
                })
                .collect();
        }
        tuples.retain(|t| {
            (0..legs.len()).all(|i| (i + 1..legs.len()).all(|j| legs[i] != legs[j] || t[i] <= t[j]))
        });
        // row networks
        let nets: Vec<Option<ExplicitNetwork>> = if has_rows {
            let b = block.as_ref().expect("block");
            let entry = &b.model.rules[&rule.name];
            let single = entry.rows.len() == 1 && entry.rows[0].label.is_none();
            if !single {
                if entry.rows.len() != rule.colours.len() {
                    return Err(format!(
                        "{}: {} label rows for {} colour rows",
                        rule.name,
                        entry.rows.len(),
                        rule.colours.len()
                    ));
                }
                for (row, c) in entry.rows.iter().zip(&rule.colours) {
                    if row.label.map(|l| format!("lab({l})")).as_deref() != Some(c.as_str()) {
                        return Err(format!(
                            "{}: colour row {c} against label {:?}",
                            rule.name, row.label
                        ));
                    }
                }
            }
            (0..rule.colours.len())
                .map(|r| row_network(b, rule, if single { 0 } else { r }).map(Some))
                .collect::<Result<_, _>>()?
        } else {
            vec![None; rule.colours.len()]
        };
        let mut paired: BTreeSet<String> = BTreeSet::new();
        let mut any_nonzero = false;
        for t in &tuples {
            // the MJ particles of this tuple
            let mut mj_parts = Vec::new();
            let mut colours = Vec::new();
            let mut ok = true;
            for (k, p) in legs.iter().enumerate() {
                let xp = &fx.parts[p];
                let comp = match wdim[k] {
                    Some(_) => Some(t[k] as i64 + 1),
                    None => xp.wcomp,
                };
                match mj_part.get(&(xp.field.clone(), comp)) {
                    Some(n) => {
                        mj_parts.push(n.clone());
                        colours.push(fm.parts[n].colour);
                    }
                    None => ok = false,
                }
            }
            if !ok {
                rep.failures.push(format!(
                    "{} at {t:?}: no component particle of MJ",
                    rule.name
                ));
                continue;
            }
            let key = (
                rule.operator.clone(),
                rule.role.clone(),
                rule.loop_order,
                rule.orders.clone(),
                mj_parts.clone(),
            );
            let matched = mj_rules.get(&key).cloned().unwrap_or_default();
            rep.comparisons += 1;
            // every field: equal only if equal in all, a disagreement named
            let mut equal: Vec<bool> = Vec::with_capacity(fields.len());
            let mut first_failure: Option<String> = None;
            for (g, field) in fields.iter().enumerate() {
                let ct = ctabs[g].as_ref();
                // the model's value
                let mut xv: Value2 = BTreeMap::new();
                for (r, ufo) in rule.colours.iter().enumerate() {
                    let ufo_text = if ufo.starts_with("lab(") { "1" } else { ufo };
                    let base = match ct {
                        Some(ct) => {
                            ufo_colour(field, ct, ufo_text, &colours).map_err(|e| e.text)?
                        }
                        None => {
                            if ufo_text != "1" {
                                return Err(format!("{}: colour without SU(3)", rule.name));
                            }
                            vec![1]
                        }
                    };
                    let col = match &nets[r] {
                        None => base,
                        Some(net) => {
                            let xt = xtabs[g].as_ref().expect("tables");
                            let dense = values::evaluate(
                                xt,
                                &block.as_ref().expect("block").decl,
                                net,
                                &open,
                            )
                            .ok_or_else(|| format!("{}: row {r} cannot be evaluated", rule.name))?;
                            // colour legs in leg order and their positions in `open`
                            let cl: Vec<usize> =
                                (0..legs.len()).filter(|&k| colours[k] != 1).collect();
                            let cdims: Vec<usize> = cl
                                .iter()
                                .map(|&k| if colours[k] == 8 { 8 } else { 3 })
                                .collect();
                            let mut v = vec![0u64; base.len()];
                            for (slot, x) in v.iter_mut().enumerate() {
                                let mut rem = slot;
                                let mut cix = vec![0usize; cl.len()];
                                for q in (0..cl.len()).rev() {
                                    cix[q] = rem % cdims[q];
                                    rem /= cdims[q];
                                }
                                let mut index = Vec::with_capacity(open.len());
                                for (o, sp) in &open {
                                    let k = o.leg as usize - 1;
                                    if sp.starts_with("W.") {
                                        index.push(t[k]);
                                    } else {
                                        let q =
                                            cl.iter().position(|&c| c == k).ok_or_else(|| {
                                                format!(
                                                    "{}: a declared slot {sp} on a colourless leg",
                                                    rule.name
                                                )
                                            })?;
                                        index.push(cix[q]);
                                    }
                                }
                                *x = field.mul(base[slot], dense.get(&index));
                            }
                            v
                        }
                    };
                    let cells: Vec<(Coord, Q)> = fx.cells[&rule.name]
                        .iter()
                        .filter(|((i, _), _)| *i == r)
                        .flat_map(|(_, v)| v.clone())
                        .collect();
                    add_cells(field, &mut xv, &cells, &col)?;
                }
                // MJ's value
                let mut mv: Value2 = BTreeMap::new();
                for &mi in &matched {
                    let mr = &fm.rules[mi];
                    for (k, ufo) in mr.colours.iter().enumerate() {
                        let col = match ct {
                            Some(ct) => ufo_colour(field, ct, ufo, &colours).map_err(|e| e.text)?,
                            None => vec![1],
                        };
                        let cells: Vec<(Coord, Q)> = fm.cells[&mr.name]
                            .iter()
                            .filter(|((i, _), _)| *i == k)
                            .flat_map(|(_, v)| v.clone())
                            .collect();
                        add_cells(field, &mut mv, &cells, &col)?;
                    }
                }
                xv.retain(|_, v| v.iter().any(|x| *x != 0));
                mv.retain(|_, v| v.iter().any(|x| *x != 0));
                if g == 0 && !xv.is_empty() {
                    rep.nonzero += 1;
                    any_nonzero = true;
                }
                rep.values += xv.values().map(Vec::len).sum::<usize>();
                equal.push(xv == mv);
                if xv != mv && first_failure.is_none() {
                    let first = xv
                        .keys()
                        .chain(mv.keys())
                        .find(|c| xv.get(*c) != mv.get(*c))
                        .cloned();
                    first_failure = Some(format!(
                        "{} at {t:?} (MJ {:?}, field {g}): values differ, first at {first:?}",
                        rule.name,
                        matched
                            .iter()
                            .map(|&i| fm.rules[i].name.clone())
                            .collect::<Vec<_>>()
                    ));
                }
            }
            match crate::exact::fields_verdict(&equal) {
                Ok(true) => {}
                Ok(false) => rep
                    .failures
                    .push(first_failure.unwrap_or_else(|| format!("{} at {t:?}", rule.name))),
                Err(e) => rep.failures.push(format!("{} at {t:?}: {e}", rule.name)),
            }
            for &mi in &matched {
                let mn = fm.rules[mi].name.clone();
                if let Some(prev) = covered.get(&mi)
                    && *prev != rule.name
                {
                    rep.failures
                        .push(format!("MJ rule {mn} paired with {prev} and {}", rule.name));
                }
                covered.insert(mi, rule.name.clone());
                paired.insert(mn);
            }
        }
        if !any_nonzero {
            rep.zero_rules.push(rule.name.clone());
        }
        rep.pairing.insert(rule.name.clone(), paired);
    }
    rep.mj_covered = covered.len();
    for (i, r) in fm.rules.iter().enumerate() {
        if covered.contains_key(&i) {
            continue;
        }
        // an unpaired rule of MJ is admitted only if its own value is zero
        let colours: Vec<i64> = r.particles.iter().map(|p| fm.parts[p].colour).collect();
        let mut zero: Vec<bool> = Vec::with_capacity(fields.len());
        for (g, field) in fields.iter().enumerate() {
            let mut mv: Value2 = BTreeMap::new();
            for (k, ufo) in r.colours.iter().enumerate() {
                let col = match ctabs[g].as_ref() {
                    Some(ct) => ufo_colour(field, ct, ufo, &colours).map_err(|e| e.text)?,
                    None => vec![1],
                };
                let cells: Vec<(Coord, Q)> = fm.cells[&r.name]
                    .iter()
                    .filter(|((x, _), _)| *x == k)
                    .flat_map(|(_, v)| v.clone())
                    .collect();
                add_cells(field, &mut mv, &cells, &col)?;
            }
            zero.push(mv.values().all(|v| v.iter().all(|x| *x == 0)));
        }
        match crate::exact::fields_verdict(&zero) {
            Ok(true) => rep.mj_zero_unpaired.push(r.name.clone()),
            Ok(false) => rep.failures.push(format!(
                "MJ rule {} paired with no rule of the model",
                r.name
            )),
            Err(e) => rep.failures.push(format!(
                "MJ rule {} paired with no rule of the model and its zero test refused: {e}",
                r.name
            )),
        }
    }
    Ok(rep)
}

// ------------------------------------------------------------------------------ rung M4

/// The result of rung M4 (conjugate rules conjugate) on one model.
#[derive(Clone, Debug, Default)]
pub struct M4Report {
    /// Rules checked against their conjugate rule.
    pub checked: usize,
    /// (rule, component tuple) comparisons.
    pub comparisons: usize,
    /// Rules excluded, each with its reason.
    pub excluded: Vec<(String, String)>,
    /// Failures, each named.
    pub failures: Vec<String>,
    /// The sign of a fermion bilinear's conjugation, as measured (the convention
    /// is verified on the component model first).
    pub fermion_sign: i64,
}

/// A canonical Lorentz monomial with its legs relabelled by `pi` (leg `k` ->
/// `pi[k - 1]`) and, for a conjugation, its Dirac line reversed: `gamma^0
/// Gamma^dagger gamma^0` (the chain's row and column exchanged, the gammas in
/// reverse order, a trailing `gamma5` moved back to the right through the
/// gammas: `-1` per barred gamma, `+1` per hatted one, times `-1` for
/// `gamma5^dagger`). Returns the monomial, its sign and its momentum degree;
/// `None` for a line of more than one gamma or a Levi-Civita tensor (not
/// handled: the rule is excluded and named).
fn conjugate_mono(
    m: &crate::rules_min::lorentz::Mono,
    pi: &[usize],
) -> Option<(crate::rules_min::lorentz::Mono, i64, usize)> {
    use crate::rules_min::lorentz::{Chain, LAtom, Mono, Shape, Slot, Sp};
    let p = |k: usize| pi[k - 1];
    let mut deg = 0;
    let mut atoms: Vec<LAtom> = Vec::new();
    for a in &m.atoms {
        let shape = match a.shape {
            Shape::G(i, j) => {
                let (x, y) = (p(i), p(j));
                Shape::G(x.min(y), x.max(y))
            }
            Shape::P(k, l) => {
                deg += 1;
                Shape::P(p(k), p(l))
            }
            Shape::Dot(k, l) => {
                deg += 2;
                let (x, y) = (p(k), p(l));
                Shape::Dot(x.min(y), x.max(y))
            }
            Shape::Dim => Shape::Dim,
            Shape::Eps(_) => return None,
        };
        atoms.push(LAtom { shape, sp: a.sp });
    }
    atoms.sort();
    let mut sign = 1i64;
    let chain = match &m.chain {
        None => None,
        Some(c) => {
            if c.gammas.len() > 1 {
                return None;
            }
            let gammas: Vec<(Sp, Slot)> = c
                .gammas
                .iter()
                .rev()
                .map(|(sp, s)| {
                    (
                        *sp,
                        match s {
                            Slot::Leg(k) => Slot::Leg(p(*k)),
                            Slot::Mom(k) => {
                                deg += 1;
                                Slot::Mom(p(*k))
                            }
                        },
                    )
                })
                .collect();
            if c.g5 {
                sign = -sign;
                for (sp, _) in &gammas {
                    if *sp == Sp::B {
                        sign = -sign;
                    }
                }
            }
            Some(Chain {
                row: p(c.col),
                col: p(c.row),
                gammas,
                g5: c.g5,
            })
        }
    };
    Some((Mono { atoms, chain }, sign, deg))
}

/// Rung M4: every rule against its conjugate rule (each particle replaced by
/// its antiparticle; the conjugate rule found by operator, role, loop order,
/// orders and particles up to the order of the legs). For a written vertex `X =
/// i V` of a hermitian action, `X_conj(p) = -conj(X(-p))`: on the coordinates
/// (canonical Lorentz monomial, coupling monomial) a monomial of momentum
/// degree `k` gets `-(-1)^k`, the coefficients and the group values their
/// complex conjugates (the conjugate tables of the block's values, the network
/// coefficients conjugated), a Dirac line `gamma^0 Gamma^dagger gamma^0` and
/// the fermion sign `eta` (measured: the one sign that passes on the component
/// model). Excluded and named: rules with a ghost, an antighost or a source
/// leg, a Dirac line of more than one gamma, a Levi-Civita tensor. Every
/// comparison is evaluated in every field of [`values::fields`]: it passes only
/// if it passes in all of them, the fields disagreeing is a failure named by
/// [`crate::exact::fields_verdict`] (`FieldsDisagree`); the sign `eta` is
/// measured on the signs that pass in every field.
///
/// # Errors
///
/// A file this check cannot read.
pub fn m4(
    spec: &crate::spec::Model,
    doc: &Value,
    fermion_sign: Option<i64>,
) -> Result<M4Report, String> {
    use crate::rules_min::lorentz::{Mono, split_structure};
    let fx = read_file(doc)?;
    let block = read_block(doc, &fx)?;
    let fields = values::fields();
    let colour_factor: Option<String> = spec
        .group()
        .factors()
        .iter()
        .find(|f| !f.is_abelian() && f.n() == 3)
        .map(|f| f.name().to_owned());
    // structured splits and coupling polynomials
    let mut lsplit: HashMap<String, Vec<(Mono, Q)>> = HashMap::new();
    for l in doc["lorentz_structures"]
        .as_array()
        .ok_or("no lorentz_structures")?
    {
        lsplit.insert(
            s(&l["name"]),
            split_structure(l["structure"].as_str().unwrap_or_default())?
                .into_iter()
                .collect(),
        );
    }
    let mut polys: HashMap<String, poly::Poly> = HashMap::new();
    for c in doc["couplings"].as_array().ok_or("no couplings")? {
        polys.insert(
            s(&c["name"]),
            poly::parse(c["expression"].as_str().unwrap_or_default())?,
        );
    }
    let raw_rules: HashMap<String, &Value> = doc["vertex_rules"]
        .as_array()
        .ok_or("no vertex_rules")?
        .iter()
        .map(|r| (s(&r["name"]), r))
        .collect();
    let kinds: HashMap<String, String> = doc["particles"]
        .as_array()
        .ok_or("no particles")?
        .iter()
        .map(|p| (s(&p["name"]), s(&p["field_kind"])))
        .collect();
    let spins: HashMap<String, i64> = doc["particles"]
        .as_array()
        .ok_or("no particles")?
        .iter()
        .map(|p| (s(&p["name"]), p["spin"].as_i64().unwrap_or(0)))
        .collect();
    let mut rep = M4Report::default();
    // per rule: its value as coordinates over (colour legs x declared components)
    // evaluated in one field, plain or conjugated
    type Coords = BTreeMap<(Mono, String), Vec<u64>>;
    let value = |rule: &Rule,
                 g: usize,
                 conj: bool,
                 pi: &[usize],
                 tuple: &[usize],
                 colours: &[i64]|
     -> Result<Option<Coords>, String> {
        let field = &fields[g];
        let ct = match &colour_factor {
            Some(f) => Some(colour_tables(spec, f, field)?),
            None => None,
        };
        let raw = raw_rules[&rule.name];
        let lnames: Vec<String> = raw["lorentz_structures"]
            .as_array()
            .into_iter()
            .flatten()
            .map(s)
            .collect();
        // the declared slots of the legs
        let mut open: Vec<(OpenLabel, String)> = Vec::new();
        if let Some(b) = &block {
            for (k, p) in rule.particles.iter().enumerate() {
                for (sl, sp) in b.slots[p].iter().enumerate() {
                    open.push((
                        OpenLabel {
                            leg: k as u32 + 1,
                            slot: sl as u32,
                        },
                        sp.clone(),
                    ));
                }
            }
        }
        let has_rows = block
            .as_ref()
            .is_some_and(|b| b.model.rules.contains_key(&rule.name));
        let single = has_rows && {
            let e = &block.as_ref().expect("block").model.rules[&rule.name];
            e.rows.len() == 1 && e.rows[0].label.is_none()
        };
        let mut tables = None;
        if has_rows {
            let b = block.as_ref().expect("block");
            let mut t =
                values::concrete_tables(&b.model, spec.name(), field).map_err(|e| e.to_string())?;
            if conj {
                std::mem::swap(&mut t.plus, &mut t.minus);
            }
            tables = Some(t);
        }
        let cl: Vec<usize> = (0..rule.particles.len())
            .filter(|&k| colours[k] != 1)
            .collect();
        let cdims: Vec<usize> = cl
            .iter()
            .map(|&k| if colours[k] == 8 { 8 } else { 3 })
            .collect();
        let total: usize = cdims.iter().product();
        let mut out: Coords = BTreeMap::new();
        for (r, ufo) in rule.colours.iter().enumerate() {
            let ufo_text = if ufo.starts_with("lab(") {
                "1"
            } else {
                ufo.as_str()
            };
            let base = match &ct {
                Some(ct) => {
                    let v = ufo_colour(field, ct, ufo_text, colours).map_err(|e| e.text)?;
                    if conj && ufo_text != "1" {
                        return Ok(None); // native colour conjugation: not handled here
                    }
                    v
                }
                None => vec![1; total.max(1)],
            };
            let col: Vec<u64> = if has_rows {
                let b = block.as_ref().expect("block");
                let mut net = row_network(b, rule, if single { 0 } else { r })?;
                if conj {
                    for t in net.terms.iter_mut() {
                        t.coef = t.coef.conj();
                    }
                }
                let dense =
                    values::evaluate(tables.as_ref().expect("tables"), &b.decl, &net, &open)
                        .ok_or_else(|| format!("{}: row {r} cannot be evaluated", rule.name))?;
                let mut v = vec![0u64; base.len()];
                for (slot, x) in v.iter_mut().enumerate() {
                    let mut rem = slot;
                    let mut cix = vec![0usize; cl.len()];
                    for q in (0..cl.len()).rev() {
                        cix[q] = rem % cdims[q];
                        rem /= cdims[q];
                    }
                    let mut index = Vec::with_capacity(open.len());
                    for (o, sp) in &open {
                        let k = o.leg as usize - 1;
                        if sp.starts_with("W.") {
                            index.push(tuple[k]);
                        } else {
                            let q = cl.iter().position(|&c| c == k).ok_or("colour slot")?;
                            index.push(cix[q]);
                        }
                    }
                    *x = field.mul(base[slot], dense.get(&index));
                }
                v
            } else {
                base
            };
            let crow = raw["couplings"][r].as_array().cloned().unwrap_or_default();
            for (c, gname) in crow.iter().enumerate() {
                let Some(gname) = gname.as_str() else {
                    continue;
                };
                for (lm, lc) in &lsplit[&lnames[c]] {
                    let (mono, sign, deg) = if conj {
                        match conjugate_mono(lm, pi) {
                            Some(x) => x,
                            None => return Ok(None),
                        }
                    } else {
                        (lm.clone(), 1, 0)
                    };
                    for (pm, pc) in &polys[gname] {
                        let mut q = lc.mul(pc);
                        if conj {
                            q = Q {
                                re: q.re.clone(),
                                im: -q.im.clone(),
                            };
                            // -(-1)^deg
                            let s2 = if deg % 2 == 0 { -sign } else { sign };
                            if s2 < 0 {
                                q = q.neg();
                            }
                        }
                        let x = image(field, &q)?;
                        let e = out
                            .entry((mono.clone(), poly::mono_text(pm)))
                            .or_insert_with(|| vec![0; col.len()]);
                        for (v, cc) in e.iter_mut().zip(&col) {
                            *v = field.add(*v, field.mul(x, *cc));
                        }
                    }
                }
            }
        }
        out.retain(|_, v| v.iter().any(|x| *x != 0));
        Ok(Some(out))
    };
    // the conjugate of each particle
    let anti: HashMap<String, String> = fx
        .parts
        .iter()
        .map(|(n, p)| (n.clone(), p.antiname.clone()))
        .collect();
    let mut eta_votes: BTreeMap<i64, usize> = BTreeMap::new();
    // per fermion comparison: its name, the sign of the leg permutation, and (conjugated rule,
    // partner) per field of `fields` (every field)
    #[allow(clippy::type_complexity)]
    let mut pending_fermion: Vec<(String, i64, Vec<(Coords, Coords)>)> = Vec::new();
    let mut done: BTreeSet<(String, String)> = BTreeSet::new();
    for rule in &fx.rules {
        let excluded = rule.particles.iter().find_map(|p| {
            let k = kinds.get(p).map(String::as_str).unwrap_or("");
            matches!(k, "ghost" | "antighost" | "brst_source")
                .then(|| format!("leg {p} of kind {k}"))
        });
        if let Some(why) = excluded {
            rep.excluded.push((rule.name.clone(), why));
            continue;
        }
        let cparts: Vec<String> = rule.particles.iter().map(|p| anti[p].clone()).collect();
        let partner = fx.rules.iter().find(|r2| {
            r2.operator == rule.operator
                && r2.role == rule.role
                && r2.loop_order == rule.loop_order
                && r2.orders == rule.orders
                && {
                    let mut a = r2.particles.clone();
                    let mut b = cparts.clone();
                    a.sort();
                    b.sort();
                    a == b
                }
        });
        let Some(partner) = partner else {
            rep.failures
                .push(format!("{}: no conjugate rule {cparts:?}", rule.name));
            continue;
        };
        if !done.insert((rule.name.clone(), partner.name.clone())) {
            continue;
        }
        // pi: leg k of the rule -> the leg of the partner holding its conjugate
        let mut used = vec![false; cparts.len()];
        let mut pi = Vec::new();
        for c in &cparts {
            let j = (0..cparts.len())
                .find(|&j| !used[j] && partner.particles[j] == *c)
                .ok_or("a conjugate leg")?;
            used[j] = true;
            pi.push(j + 1);
        }
        let fermionic = rule.particles.iter().any(|p| spins.get(p) == Some(&2));
        // the Grassmann order of the rule mapped onto the partner's legs, against the
        // partner's own: the sign of that permutation (functional derivatives of odd
        // fields taken in another order)
        let gorder = |name: &str| -> Vec<usize> {
            raw_rules[name]["grassmann_order"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_u64().map(|v| v as usize))
                .collect()
        };
        let mapped: Vec<usize> = gorder(&rule.name).iter().map(|g| pi[*g] - 1).collect();
        let target = gorder(&partner.name);
        let mut perm: Vec<usize> = mapped
            .iter()
            .map(|m| target.iter().position(|t| t == m).unwrap_or(usize::MAX))
            .collect();
        let mut gsign = 1i64;
        for i in 0..perm.len() {
            for j in 0..perm.len() - i - 1 {
                if perm[j] > perm[j + 1] {
                    perm.swap(j, j + 1);
                    gsign = -gsign;
                }
            }
        }
        // the colour code of a leg: native, or from its declared colour slot
        let code = |p: &String| -> i64 {
            let declared = block.as_ref().and_then(|b| {
                b.slots[p].iter().find_map(|sp| match sp.rsplit_once('.') {
                    Some((f, "A")) if Some(f) == colour_factor.as_deref() => Some(8),
                    Some((f, "F")) if Some(f) == colour_factor.as_deref() => Some(3),
                    Some((f, "Fbar")) if Some(f) == colour_factor.as_deref() => Some(-3),
                    _ => None,
                })
            });
            declared.unwrap_or(fx.parts[p].colour)
        };
        let colours: Vec<i64> = rule.particles.iter().map(code).collect();
        let pcolours: Vec<i64> = partner.particles.iter().map(code).collect();
        if colours.iter().any(|c| *c != 1) || pcolours.iter().any(|c| *c != 1) {
            // native colour: the conjugation of a UFO colour structure is not handled
            if block.is_none()
                || rule
                    .colours
                    .iter()
                    .any(|c| c != "1" && !c.starts_with("lab("))
            {
                rep.excluded
                    .push((rule.name.clone(), "native colour structure".into()));
                continue;
            }
        }
        // the SU(2) component tuples of the declared slots
        let wdim: Vec<usize> = (0..rule.particles.len())
            .map(|k| match &block {
                Some(b) => b.slots[&rule.particles[k]]
                    .iter()
                    .find(|sp| sp.starts_with("W."))
                    .map_or(1, |sp| if sp == "W.A" { 3 } else { 2 }),
                None => 1,
            })
            .collect();
        let mut tuples: Vec<Vec<usize>> = vec![Vec::new()];
        for n in &wdim {
            tuples = tuples
                .into_iter()
                .flat_map(|t| {
                    (0..*n).map(move |c| {
                        let mut t = t.clone();
                        t.push(c);
                        t
                    })
                })
                .collect();
        }
        let mut excluded = None;
        for t in &tuples {
            let mut pt = vec![0usize; t.len()];
            for (k, &c) in t.iter().enumerate() {
                pt[pi[k] - 1] = c;
            }
            let ident: Vec<usize> = (1..=rule.particles.len()).collect();
            // every field of `fields`: the comparison holds only if it holds in all of them, a
            // disagreement refused by name
            let mut per_field: Vec<(Coords, Coords)> = Vec::with_capacity(fields.len());
            for g in 0..fields.len() {
                // the colour legs of the conjugated value follow the rule's legs; the
                // partner's are relabelled by pi (colour components are equal on
                // conjugate legs, the dual space's index)
                let lhs = value(rule, g, true, &pi, t, &colours)?;
                let rhs0 = value(partner, g, false, &ident, &pt, &pcolours)?;
                let (Some(lhs), Some(rhs0)) = (lhs, rhs0) else {
                    excluded = Some("a Dirac line of more than one gamma or a Levi-Civita tensor");
                    break;
                };
                // the partner's colour vector reordered into the rule's leg order
                let cl: Vec<usize> = (0..colours.len()).filter(|&k| colours[k] != 1).collect();
                let pcl: Vec<usize> = (0..pcolours.len()).filter(|&k| pcolours[k] != 1).collect();
                let mut rhs: Coords = BTreeMap::new();
                for (key, v) in rhs0 {
                    let cd: Vec<usize> = cl
                        .iter()
                        .map(|&k| if colours[k] == 8 { 8 } else { 3 })
                        .collect();
                    let pd: Vec<usize> = pcl
                        .iter()
                        .map(|&k| if pcolours[k] == 8 { 8 } else { 3 })
                        .collect();
                    let mut w = vec![0u64; v.len()];
                    for (slot, x) in w.iter_mut().enumerate() {
                        let mut rem = slot;
                        let mut cix = vec![0usize; cl.len()];
                        for q in (0..cl.len()).rev() {
                            cix[q] = rem % cd[q];
                            rem /= cd[q];
                        }
                        let mut pix = vec![0usize; pcl.len()];
                        for (q, &k) in cl.iter().enumerate() {
                            let j = pi[k] - 1;
                            let pq = pcl.iter().position(|&x| x == j).ok_or("colour leg")?;
                            pix[pq] = cix[q];
                        }
                        let off = pix.iter().zip(&pd).fold(0, |a, (i, d)| a * d + i);
                        *x = v[off];
                    }
                    rhs.insert(key, w);
                }
                per_field.push((lhs, rhs));
            }
            if excluded.is_some() {
                break;
            }
            rep.comparisons += 1;
            if fermionic {
                pending_fermion.push((
                    format!("{} / {} at {t:?}", rule.name, partner.name),
                    gsign,
                    per_field,
                ));
            } else {
                let equal: Vec<bool> = per_field.iter().map(|(l, r)| l == r).collect();
                let failure = match crate::exact::fields_verdict(&equal) {
                    Ok(true) => None,
                    Ok(false) => Some("the conjugate rule is not the conjugate".to_owned()),
                    Err(e) => Some(e.to_string()),
                };
                if let Some(why) = failure {
                    rep.failures
                        .push(format!("{} / {} at {t:?}: {why}", rule.name, partner.name));
                    break;
                }
            }
        }
        if let Some(why) = excluded {
            rep.excluded.push((rule.name.clone(), why.into()));
            continue;
        }
        rep.checked += 1;
    }
    // fermion rules: the one sign eta of the convention (given, or measured: the
    // sign that passes on every fermion rule)
    // (in field g of `fields`; a sign votes only where it passes in every field)
    let passes = |eta: i64, g: usize, l: &Coords, r: &Coords| -> bool {
        if eta == 1 {
            return l == r;
        }
        let field = &fields[g];
        let neg: Coords = l
            .iter()
            .map(|(k, v)| (k.clone(), v.iter().map(|x| field.neg(*x)).collect()))
            .collect();
        &neg == r
    };
    let each = |eta: i64, per: &[(Coords, Coords)]| -> Vec<bool> {
        per.iter()
            .enumerate()
            .map(|(g, (l, r))| passes(eta, g, l, r))
            .collect()
    };
    for (_, gs, per) in &pending_fermion {
        for eta in [1, -1] {
            if each(eta * gs, per).iter().all(|x| *x) {
                *eta_votes.entry(eta).or_default() += 1;
            }
        }
    }
    let eta = fermion_sign.unwrap_or_else(|| {
        eta_votes
            .iter()
            .max_by_key(|(_, n)| **n)
            .map_or(1, |(e, _)| *e)
    });
    rep.fermion_sign = eta;
    for (name, gs, per) in &pending_fermion {
        match crate::exact::fields_verdict(&each(eta * gs, per)) {
            Ok(true) => {}
            Ok(false) => rep.failures.push(format!(
                "{name}: the conjugate rule is not the conjugate (fermion sign {eta})"
            )),
            Err(e) => rep
                .failures
                .push(format!("{name}: {e} (fermion sign {eta})")),
        }
    }
    Ok(rep)
}

// ------------------------------------------------------------------------------ rungs M2, M3, O4

/// The result of rungs M2 and M3 on one model.
#[derive(Clone, Debug, Default)]
pub struct PremiseReport {
    /// M2: rows checked (every row of every rule with declared slots).
    pub rows: usize,
    /// M2: (row, group, generator) variations computed, over both primes.
    pub variations: usize,
    /// M3: normalisation identities checked, over both primes.
    pub identities: usize,
    /// M3: the values found, per group (index of the fundamental, C_F, C_A, d d).
    pub normalisation: Vec<String>,
    /// Failures, each named.
    pub failures: Vec<String>,
}

/// A declared group: name, N, generator, structure tensor, dsym, epsilon tensors.
type DeclaredGroup = (
    String,
    usize,
    String,
    String,
    Option<String>,
    Option<Vec<String>>,
);

/// The declared groups of a block with their generator and structure tensors.
fn declared_groups(b: &IndexModel) -> Vec<DeclaredGroup> {
    let mut out = Vec::new();
    for g in b.groups.iter().flatten() {
        if g.native {
            continue;
        }
        let Some(h) = &g.heads else { continue };
        let (Some(t), Some(f)) = (&h.generator, &h.structure) else {
            continue;
        };
        let Some(sp) = &g.spaces else { continue };
        let Some(fspace) = sp.get("F") else { continue };
        let n = match b
            .index_spaces
            .iter()
            .find(|x| &x.name == fspace)
            .map(|x| &x.dim)
        {
            Some(crate::index_model::Dim::Int(n)) => *n as usize,
            _ => continue,
        };
        out.push((
            g.name.clone(),
            n,
            t.clone(),
            f.clone(),
            h.dsym.clone(),
            h.epsilon.clone(),
        ));
    }
    out
}

/// Rung M2 (every row network invariant under every generator of every declared
/// group, exactly: the variation `sum_k N(.. i_k ..) (T_{R_k})_{i_k j}` vanishes,
/// `R_k` the representation of slot `k`'s index space: `F` the generator matrix
/// `T(a, row, column)`, `Fbar` its negative transpose, `A` `-i f(a, b, c)`; the
/// block's own values) and rung M3 (the absolute normalisation of every
/// declared group: `Tr(T^a T^b) = delta/2`, `sum_a T^a T^a = C_F`,
/// `f^{acd} f^{bcd} = N delta`, for SU(3) `d^{acd} d^{bcd} = (N^2-4)/N delta`,
/// for SU(2) `eps^{123} = +1` and `epsF_12 = +1`).
///
/// # Errors
///
/// A file this check cannot read.
pub fn m2_m3(spec: &crate::spec::Model, doc: &Value) -> Result<PremiseReport, String> {
    let fx = read_file(doc)?;
    let Some(block) = read_block(doc, &fx)? else {
        return Err("the model has no index_model block".into());
    };
    let mut rep = PremiseReport::default();
    let groups = declared_groups(&block.model);
    // per field: no failure in it (the fields disagreeing is named)
    let mut passes: Vec<bool> = Vec::new();
    for field in values::fields() {
        let before = rep.failures.len();
        let tabs = values::concrete_tables(&block.model, spec.name(), &field)
            .map_err(|e| e.to_string())?;
        let q = |a: i64, b: i64| {
            field
                .rational(&symbolica::domains::rational::Rational::new(a, b))
                .unwrap_or(0)
        };
        let i = field.i().map_err(|e| e.to_string())?;
        // ---- M3
        for (g, n, tn, fname, dn, eps) in &groups {
            let t = tabs.plus.get(tn).ok_or_else(|| format!("no table {tn}"))?;
            let f = tabs
                .plus
                .get(fname)
                .ok_or_else(|| format!("no table {fname}"))?;
            let na = t.shape[0];
            let tm = |a: usize, r: usize, c: usize| t.get(&[a, r, c]);
            let (nn, n2) = (*n as i64, (*n * *n) as i64);
            let half = q(1, 2);
            let cf = q(n2 - 1, 2 * nn);
            let ca = q(nn, 1);
            let mut ok = true;
            for a in 0..na {
                for b in 0..na {
                    // Tr(T^a T^b)
                    let mut tr = 0;
                    for r in 0..*n {
                        for c in 0..*n {
                            tr = field.add(tr, field.mul(tm(a, r, c), tm(b, c, r)));
                        }
                    }
                    let want = if a == b { half } else { 0 };
                    rep.identities += 1;
                    if tr != want {
                        ok = false;
                        rep.failures
                            .push(format!("M3 {g}: Tr(T^{a} T^{b}) is not delta/2"));
                    }
                    // f f
                    let mut ff = 0;
                    for c in 0..na {
                        for d in 0..na {
                            ff = field.add(ff, field.mul(f.get(&[a, c, d]), f.get(&[b, c, d])));
                        }
                    }
                    rep.identities += 1;
                    if ff != if a == b { ca } else { 0 } {
                        ok = false;
                        rep.failures.push(format!(
                            "M3 {g}: f^(a c d) f^(b c d) is not N delta at ({a},{b})"
                        ));
                    }
                    if let Some(dn) = dn {
                        let d = tabs.plus.get(dn).ok_or_else(|| format!("no table {dn}"))?;
                        let mut dd = 0;
                        for c in 0..na {
                            for e in 0..na {
                                dd = field.add(dd, field.mul(d.get(&[a, c, e]), d.get(&[b, c, e])));
                            }
                        }
                        rep.identities += 1;
                        if dd != if a == b { q(n2 - 4, nn) } else { 0 } {
                            ok = false;
                            rep.failures.push(format!(
                                "M3 {g}: d^(a c d) d^(b c d) is not (N^2-4)/N delta at ({a},{b})"
                            ));
                        }
                    }
                }
            }
            // C_F
            for r in 0..*n {
                for c in 0..*n {
                    let mut s = 0;
                    for a in 0..na {
                        for k in 0..*n {
                            s = field.add(s, field.mul(tm(a, r, k), tm(a, k, c)));
                        }
                    }
                    rep.identities += 1;
                    if s != if r == c { cf } else { 0 } {
                        ok = false;
                        rep.failures
                            .push(format!("M3 {g}: sum_a T^a T^a is not C_F at ({r},{c})"));
                    }
                }
            }
            if *n == 2 {
                rep.identities += 1;
                if f.get(&[0, 1, 2]) != 1 {
                    ok = false;
                    rep.failures
                        .push(format!("M3 {g}: the structure tensor at (1,2,3) is not +1"));
                }
                for e in eps.iter().flatten() {
                    if let Some(x) = tabs.plus.get(e) {
                        rep.identities += 1;
                        if x.get(&[0, 1]) != 1 {
                            ok = false;
                            rep.failures.push(format!("M3 {g}: {e}_12 is not +1"));
                        }
                    }
                }
            }
            if field == values::fields()[0] && ok {
                rep.normalisation.push(format!(
                    "{g} = SU({n}): Tr(T T) = delta/2, C_F = {}, C_A = {n}{}",
                    symbolica::domains::rational::Rational::new(n2 - 1, 2 * nn),
                    if dn.is_some() {
                        format!(", d d = {}/{} delta", n2 - 4, nn)
                    } else {
                        String::new()
                    }
                ));
            }
        }
        // ---- M2
        for rule in &fx.rules {
            let Some(entry) = block.model.rules.get(&rule.name) else {
                continue;
            };
            let mut open: Vec<(OpenLabel, String)> = Vec::new();
            for (k, p) in rule.particles.iter().enumerate() {
                for (sl, sp) in block.slots[p].iter().enumerate() {
                    open.push((
                        OpenLabel {
                            leg: k as u32 + 1,
                            slot: sl as u32,
                        },
                        sp.clone(),
                    ));
                }
            }
            for r in 0..entry.rows.len() {
                if field == values::fields()[0] {
                    rep.rows += 1;
                }
                let net = row_network(&block, rule, r)?;
                let dense = values::evaluate(&tabs, &block.decl, &net, &open)
                    .ok_or_else(|| format!("{}: row {r} cannot be evaluated", rule.name))?;
                let shape = dense.shape.clone();
                let total: usize = shape.iter().product();
                for (g, _n, tn, fname, _, _) in &groups {
                    let t = &tabs.plus[tn];
                    let f = &tabs.plus[fname];
                    let na = t.shape[0];
                    let slots: Vec<(usize, &str)> = open
                        .iter()
                        .enumerate()
                        .filter_map(|(k, (_, sp))| {
                            let (gg, kind) = sp.rsplit_once('.')?;
                            (gg == g).then_some((k, kind))
                        })
                        .collect();
                    if slots.is_empty() {
                        continue;
                    }
                    for a in 0..na {
                        // the representation matrix of generator a on a slot kind
                        let m = |kind: &str, x: usize, y: usize| -> u64 {
                            match kind {
                                "F" => t.get(&[a, x, y]),
                                "Fbar" => field.neg(t.get(&[a, y, x])),
                                _ => field.mul(field.neg(i), f.get(&[a, x, y])),
                            }
                        };
                        let mut var = vec![0u64; total];
                        let mut index = vec![0usize; shape.len()];
                        for (off, v) in dense.data.iter().enumerate() {
                            if *v == 0 {
                                continue;
                            }
                            let mut rem = off;
                            for s in (0..shape.len()).rev() {
                                index[s] = rem % shape[s];
                                rem /= shape[s];
                            }
                            for (s, kind) in &slots {
                                let x = index[*s];
                                for y in 0..shape[*s] {
                                    let c = m(kind, x, y);
                                    if c == 0 {
                                        continue;
                                    }
                                    let mut j = index.clone();
                                    j[*s] = y;
                                    let o = j.iter().zip(&shape).fold(0, |acc, (i, d)| acc * d + i);
                                    var[o] = field.add(var[o], field.mul(*v, c));
                                }
                            }
                        }
                        rep.variations += 1;
                        if var.iter().any(|x| *x != 0) {
                            rep.failures.push(format!(
                                "M2 {} row {r}: not invariant under generator {a} of {g}",
                                rule.name
                            ));
                            break;
                        }
                    }
                }
            }
        }
        passes.push(rep.failures.len() == before);
    }
    if let Err(e) = crate::exact::fields_verdict(&passes) {
        rep.failures.push(format!("M2/M3: {e}"));
    }
    Ok(rep)
}

/// O4: the gradings a model declares (hypercharge `Y`, `baryon`, `lepton`)
/// checked against the port's field table (`FieldInfo::charges` of the U(1)
/// factor; a source carries minus its field's charges) and against the
/// hypercharges the component model writes as text (`representations.B` of
/// MJ's particles of the same field). Returns the failures and the number of
/// particle charges compared.
///
/// # Errors
///
/// A file this check cannot read.
pub fn o4(
    spec: &crate::spec::Model,
    doc: &Value,
    mj: &Value,
) -> Result<(usize, Vec<String>), String> {
    let fx = read_file(doc)?;
    let block = IndexModel::from_model(doc)
        .map_err(|e| e.to_string())?
        .ok_or("no block")?;
    let table = spec.fields();
    let u1: Vec<String> = spec
        .group()
        .factors()
        .iter()
        .filter(|f| f.is_abelian())
        .map(|f| f.name().to_owned())
        .collect();
    let mut mj_y: HashMap<String, String> = HashMap::new();
    for p in mj["particles"].as_array().ok_or("MJ has no particles")? {
        if let Some(y) = p["representations"]["B"].as_str() {
            mj_y.insert(s(&p["multiplet"]["name"]), y.to_owned());
        }
    }
    let mut n = 0;
    let mut failures = Vec::new();
    let grading = |name: &str| block.gradings.iter().find(|g| g.name == name);
    let (Some(gy), Some(gb), Some(gl)) = (grading("Y"), grading("baryon"), grading("lepton"))
    else {
        return Ok((
            0,
            vec!["the block does not declare Y, baryon and lepton".into()],
        ));
    };
    for name in block.particles.keys() {
        let field = &fx
            .parts
            .get(name)
            .ok_or_else(|| format!("{name}: no particle"))?
            .field;
        let info = table.field(field).map_err(|e| e.to_string())?;
        let (src, base) = match (&info.source_of, info.is_source()) {
            (Some(of), true) => (true, table.field(of).map_err(|e| e.to_string())?),
            _ => (false, info),
        };
        let zero = symbolica::domains::rational::Rational::from(0);
        let mut y: symbolica::domains::rational::Rational = u1
            .iter()
            .map(|f| base.charges.get(f).cloned().unwrap_or_else(|| zero.clone()))
            .fold(zero.clone(), |a, b| a + b);
        if src {
            y = -y;
        }
        let declared = gy
            .charges
            .get(name)
            .cloned()
            .unwrap_or_else(|| zero.clone());
        n += 1;
        if declared != y {
            failures.push(format!(
                "{name}: declared Y {declared}, the port's field table {y}"
            ));
        }
        if let Some(t) = mj_y.get(field) {
            let v = crate::index_model::Qi::parse(t)
                .map_err(|_| format!("MJ Y {t}"))?
                .re;
            n += 1;
            if v != declared {
                failures.push(format!(
                    "{name}: declared Y {declared}, the component model's representations.B {t}"
                ));
            }
        }
        // baryon number: 1/3 per fundamental colour slot of the field (or of its target)
        let mut bnum = zero.clone();
        for sl in &base.slots {
            if let Some(f) = &sl.factor
                && spec
                    .group()
                    .factor(f)
                    .is_some_and(|x| !x.is_abelian() && x.n() == 3)
            {
                match sl.rep {
                    Some(crate::groups::Rep::Fundamental) => {
                        bnum += symbolica::domains::rational::Rational::new(1, 3)
                    }
                    Some(crate::groups::Rep::Antifundamental) => {
                        bnum -= symbolica::domains::rational::Rational::new(1, 3)
                    }
                    _ => {}
                }
            }
        }
        if src {
            bnum = -bnum;
        }
        n += 1;
        if gb
            .charges
            .get(name)
            .cloned()
            .unwrap_or_else(|| zero.clone())
            != bnum
        {
            failures.push(format!(
                "{name}: declared baryon number differs from its colour slots"
            ));
        }
        // lepton number: a colourless Dirac field
        let coloured = base.slots.iter().any(|sl| {
            sl.factor.as_ref().is_some_and(|f| {
                spec.group()
                    .factor(f)
                    .is_some_and(|x| !x.is_abelian() && x.n() == 3)
            })
        });
        let mut l = match (coloured, base.kind) {
            (false, crate::fields::FieldKind::Fermion) => 1,
            (false, crate::fields::FieldKind::FermionBar) => -1,
            _ => 0,
        };
        if src {
            l = -l;
        }
        n += 1;
        if gl
            .charges
            .get(name)
            .cloned()
            .unwrap_or_else(|| zero.clone())
            != l
        {
            failures.push(format!(
                "{name}: declared lepton number differs from the field's kind and colour"
            ));
        }
    }
    Ok((n, failures))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tables() -> ColourTables {
        ColourTables {
            t: vec![0; 8 * 3 * 3],
            f: vec![0; 8 * 8 * 8],
            d: vec![0; 8 * 8 * 8],
            n: 3,
            na: 8,
        }
    }

    /// A colour factor that names a leg without colour is refused `ColourArgument` naming the leg, never a panic;
    /// with it an argument beyond the rule's legs, the argument 0, a factor with the wrong number of arguments and a
    /// dummy without a dimension. The control: an honest factor is evaluated.
    #[test]
    fn a_colour_factor_naming_a_leg_without_colour_is_refused_by_name() {
        let field = PrimeField::new(1_000_003).unwrap();
        let tabs = tables();
        ufo_colour(&field, &tabs, "T(1,2,3)", &[8, 3, -3])
            .expect("the control: T on three colour legs");
        let mut missed: Vec<String> = Vec::new();
        for (text, legs, named) in [
            (
                "T(1,2,3)",
                &[1, 3, -3][..],
                "names leg 1, which carries no colour",
            ),
            (
                "Identity(1,3)",
                &[3, -3, 1][..],
                "names leg 3, which carries no colour",
            ),
            (
                "T(1,2,4)",
                &[8, 3, -3][..],
                "names leg 4; the rule has 3 legs",
            ),
            ("T(1,2,0)", &[8, 3, -3][..], "the argument 0"),
            ("T(1,2)", &[8, 3, -3][..], "has 2 arguments, not 3"),
            ("Identity(-1,-2)", &[3, -3][..], "the dummy -1 in"),
            // a head outside the four, without a dummy: refused by name (before: evaluated as `Identity`)
            ("X(1,2)", &[3, -3][..], "colour head X"),
        ] {
            // every plant run, a panic caught (without the fix each one panicked or evaluated)
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                ufo_colour(&field, &tabs, text, legs)
            }));
            // Matched by the TYPED kind (the text keeps its name at its start)
            match r {
                Ok(Err(e))
                    if e.text.contains(named)
                        && ((e.kind == ReaderRefusalKind::ColourArgument
                            && e.text.starts_with(COLOUR_ARGUMENT))
                            || (named.starts_with("colour head")
                                && e.kind == ReaderRefusalKind::Unreadable)) =>
                {
                    println!(
                        "PLANT\tColourArgument\t{text} on {legs:?}\t{:?}\t{}\t{}",
                        e.kind, e.name, e.text
                    );
                }
                Ok(Err(e)) => missed.push(format!(
                    "{text}: refused, not by {named:?}: {:?} {}",
                    e.kind, e.text
                )),
                Ok(Ok(_)) => missed.push(format!("{text}: EVALUATED")),
                Err(_) => missed.push(format!("{text}: PANICKED")),
            }
        }
        assert!(missed.is_empty(), "{missed:#?}");
    }
}

/// The plants and the dummy given two representations, through `ufo_colour`: each refused
/// [`ReaderRefusalKind::ColourArgument`] before any value is computed; the control `T(1,2,3)` on (8, 3, -3) evaluated.
/// Every outcome is printed (a panic caught) before the assertion.
#[cfg(test)]
mod colour_representation {
    use super::*;

    #[test]
    fn colour_arguments_of_another_representation_are_refused_by_name() {
        let field = PrimeField::new(1_000_003).unwrap();
        let tabs = ColourTables {
            t: (0..8 * 3 * 3).map(|x| x as u64 + 1).collect(),
            f: (0..8 * 8 * 8).map(|x| x as u64 + 1).collect(),
            d: (0..8 * 8 * 8).map(|x| x as u64 + 1).collect(),
            n: 3,
            na: 8,
        };
        let run = |text: &str, legs: &[i64]| {
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                ufo_colour(&field, &tabs, text, legs)
            }));
            let line = match &r {
                Err(_) => "PANICKED".to_owned(),
                Ok(Ok(v)) => format!("evaluated ({} entries)", v.len()),
                Ok(Err(e)) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
            };
            println!("PLANT\t{text} on {legs:?}\tufo_colour\t{line}");
            r
        };
        let control = run("T(1,2,3)", &[8, 3, -3]);
        let mut missed = Vec::new();
        for (text, legs) in [
            ("T(1,2,3)", &[8, 8, 8][..]),
            ("T(1,2,3)", &[8, 8, -3][..]),
            ("T(1,2,3)", &[3, 8, 8][..]),
            ("T(1,2,3)", &[3, 3, -3][..]),
            ("f(1,2,3)", &[3, 3, -3][..]),
            ("Identity(1,2)", &[8, 3][..]),
            ("T(-1,2,3)*Identity(-1,1)", &[3, 3, -3][..]),
            ("Identity(-1,1)*T(-1,2,3)", &[3, 3, -3][..]),
        ] {
            match run(text, legs) {
                Ok(Err(e)) if e.kind == ReaderRefusalKind::ColourArgument => {}
                Ok(Err(e)) => missed.push(format!("{text} on {legs:?}: {:?} {}", e.kind, e.text)),
                Ok(Ok(_)) => missed.push(format!("{text} on {legs:?}: evaluated")),
                Err(_) => missed.push(format!("{text} on {legs:?}: PANICKED")),
            }
        }
        assert!(
            matches!(control, Ok(Ok(_))),
            "the control T(1,2,3) on [8, 3, -3]"
        );
        assert!(missed.is_empty(), "{missed:#?}");
    }
}

// ------------------------------------------------------------------------------ the N_g model at one generation

/// The concrete model of [`n_g_at_one`]: `N_g = 1`, the Yukawa tables 1x1. A value set for this check only: it
/// is never written into the `N_g` model (a value set there would let a reduction evaluate the generation index
/// at one generation).
pub const NG_N1: &str = "sm_ng_n1";

/// The Yukawa entries of [`NG_N1`]: `(y, a_y)`, distinct real rationals (not 0, not +-1) so that a Yukawa of
/// the wrong family, a lost factor or a wrong sign shows by value.
pub fn ng_n1_yukawas() -> Vec<(String, Qi)> {
    use symbolica::domains::rational::Rational;
    [("y_u", 3, 7), ("y_d", -5, 11), ("y_e", 2, 13)]
        .into_iter()
        .map(|(y, n, d)| (y.to_owned(), Qi::real(Rational::new(n, d))))
        .collect()
}

/// The result of [`n_g_at_one`].
#[derive(Clone, Debug, Default)]
pub struct NgReport {
    /// Rules of the `N_g` model compared.
    pub rules: usize,
    /// Cells (colour row x Lorentz column) of the paired rules compared EXACTLY over `Q(i)` (the verdict).
    pub exact: usize,
    /// (coordinate x component) values of the modular cross-check, over both primes.
    pub values: usize,
    /// Of those, non-zero.
    pub nonzero: usize,
    /// Failures, each named; a model refused as an artifact is the one failure `artifact [<name>]`, one refused at
    /// admission `admit [<name>]`.
    pub failures: Vec<String>,
    /// The conjugation relations of the Yukawa tensors and where they were checked by value.
    pub conjugations: Vec<String>,
    /// The loop orders compared: 0 to `scope`.
    pub scope: i64,
    /// Rules of the one-family model above a STATED scope, not compared: `loop order k: n rules`.
    pub excluded: Vec<String>,
    /// Groups (operator, legs) of loop order >= 1 compared as sums at `N_g = 1`.
    pub groups: usize,
    /// (coordinate x component) values of those group sums, over the fields.
    pub group_values: usize,
    /// sha256 of the ALIGNED NUMERICAL OPERANDS of the value comparisons: per value compared in steps 4 and 5 its
    /// label (the rule; the operator and legs), its sample coordinate (the field, the Lorentz and coupling
    /// monomial) and both sides' components. The Yukawa point itself is not hashed: two points give different
    /// digests only through the numbers compared. Equal digests: the same numbers compared; a consumer that read
    /// anything else (a card) changes them.
    pub digest: String,
}

/// The seeds of ng-check's two Yukawa points: fixed constants, independent of every producer.
pub const NG_CHECK_SEEDS: [u64; 2] = [0x6E67_5F70_6F69_6E31, 0x6E67_5F70_6F69_6E32];

fn point_mix(parts: &[u64]) -> u64 {
    let mut z: u64 = 0x1D0C_A11E_D5EE_D5A1;
    for p in parts {
        z ^= p.wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_add(z << 6).wrapping_add(z >> 2);
        let mut x = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z = x ^ (x >> 31);
    }
    z
}

/// ng-check's two INDEPENDENT EXACT Yukawa points: per seed of [`NG_CHECK_SEEDS`], each Yukawa of [`ng_n1_yukawas`]
/// a random real rational `n/d` (SplitMix64 of (seed, tensor, draw): `n` in `[-997, 997]`, `d` in `[2, 997]`,
/// reduced), drawn again while it is `0` or `+-1` or its absolute value is another's of the point. Exact and seeded:
/// the same on every run, chosen by no producer.
pub fn ng_check_points() -> Vec<Vec<(String, Qi)>> {
    use symbolica::domains::rational::Rational;
    fn gcd(a: i64, b: i64) -> i64 {
        if b == 0 { a.abs() } else { gcd(b, a % b) }
    }
    let names: Vec<String> = ng_n1_yukawas().into_iter().map(|(y, _)| y).collect();
    NG_CHECK_SEEDS
        .iter()
        .map(|seed| {
            let mut out = Vec::with_capacity(names.len());
            let mut taken: Vec<(i64, i64)> = Vec::new();
            for (ti, y) in names.iter().enumerate() {
                let mut draw = 0u64;
                loop {
                    let n = i64::try_from(point_mix(&[*seed, ti as u64, draw, 0]) % 1995).unwrap_or(0) - 997;
                    let d = i64::try_from(point_mix(&[*seed, ti as u64, draw, 1]) % 996).unwrap_or(0) + 2;
                    draw += 1;
                    let g = gcd(n, d).max(1);
                    let (rn, rd) = (n / g, d / g);
                    if rn == 0 || (rn.abs() == 1 && rd == 1) || taken.contains(&(rn.abs(), rd)) {
                        continue;
                    }
                    taken.push((rn.abs(), rd));
                    out.push((y.clone(), Qi::real(Rational::new(rn, rd))));
                    break;
                }
            }
            out
        })
        .collect()
}

/// The result of [`ng_check`]: [`n_g_at_one_within`]'s report at each point of [`ng_check_points`].
#[derive(Clone, Debug, Default)]
pub struct NgCheck {
    /// (the point, its report), in the order of [`NG_CHECK_SEEDS`].
    pub points: Vec<(Vec<(String, Qi)>, NgReport)>,
}

impl NgCheck {
    /// The failures of every point, each prefixed with its point (`point 1: ...`).
    pub fn failures(&self) -> Vec<String> {
        self.points
            .iter()
            .enumerate()
            .flat_map(|(i, (_, r))| r.failures.iter().map(move |f| format!("point {}: {f}", i + 1)))
            .collect()
    }

    /// sha256 of the points' digests ([`NgReport::digest`]) in order.
    pub fn digest(&self) -> String {
        let mut h = Sha256::new();
        for (_, r) in &self.points {
            h.update(r.digest.as_bytes());
            h.update(b"\n");
        }
        format!("{:x}", h.finalize())
    }
}

/// ng-check: [`n_g_at_one_within`] at the TWO independent exact Yukawa points of [`ng_check_points`]: a store or
/// writer error that vanishes at one point (a polynomial in the Yukawas with a root there, e.g. `1225 y_u^2 - 1089
/// y_d^2` at the single table of [`ng_n1_yukawas`]) shows at the other.
///
/// # Errors
///
/// A file this check cannot read.
pub fn ng_check(ng: &Value, one: &Value, max_loop_order: Option<i64>) -> Result<NgCheck, String> {
    let mut out = NgCheck::default();
    for y in ng_check_points() {
        let r = n_g_at_one_within(ng, one, &y, max_loop_order)?;
        out.points.push((y, r));
    }
    Ok(out)
}

/// The refusal of a one-family model with rules outside the check's scope (275 rules of loop order 1 were
/// ignored).
pub const NG_CHECK_SCOPE: &str = "ng_check_scope";

/// The highest loop order [`n_g_at_one_within`] compares (the `N_g` model of loop orders 1 to `c - 1 = 2`). Every
/// step reads the loop orders >= 1 alike: the artifact's flavour networks, the loop-order-0 part ([`loop0_part`])
/// admitted, the group sums of step 5.
pub const NG_CHECK_MAX_LOOP_ORDER: i64 = 2;

fn single_value_set(b: &IndexModel, what: &str) -> Result<String, String> {
    let sets: Vec<&String> = b.values.iter().flat_map(|v| v.keys()).collect();
    match sets.as_slice() {
        [one] => Ok((*one).clone()),
        _ => Err(format!(
            "{what}: {} value sets {sets:?} (one expected)",
            sets.len()
        )),
    }
}

/// The coupling polynomials of a model with the scalar Yukawas substituted (`y -> a_y`), exactly.
fn substitute_yukawas(doc: &Value, yukawa: &[(String, Qi)]) -> Result<Value, String> {
    let mut out = doc.clone();
    for c in out["couplings"]
        .as_array_mut()
        .ok_or("no couplings")?
        .iter_mut()
    {
        let e = c["expression"]
            .as_str()
            .ok_or("coupling without expression")?;
        let p = poly::parse(e)?;
        let mut q = poly::Poly::new();
        for (mono, coef) in p {
            let mut k = coef;
            let mut rest = poly::Mono::new();
            for (s, n) in mono {
                match yukawa.iter().find(|(y, _)| *y == s) {
                    Some((_, a)) => {
                        let a = Q {
                            re: a.re.clone(),
                            im: a.im.clone(),
                        };
                        let a = if n < 0 { a.inv() } else { a };
                        for _ in 0..n.unsigned_abs() {
                            k = k.mul(&a);
                        }
                    }
                    None => rest.push((s, n)),
                }
            }
            q = poly::add(&q, &poly::Poly::from([(rest, k)]), &Q::one());
        }
        let text = poly::text(&q);
        if poly::parse(&text)? != q {
            return Err(format!(
                "coupling {e}: the substituted text {text} does not read back"
            ));
        }
        c["expression"] = Value::String(text);
    }
    Ok(out)
}

/// The flavoured fermion multiplets of the Standard Model with `N_g` generations: multiplet `X` carries `gen.X`,
/// its conjugate `gen.Xbar`. A FIXED table of the check, not the writer's.
pub const SM_NG_MULTIPLETS: [&str; 5] = ["Q", "U", "D", "L", "E"];

/// The Yukawa tensors of the `N_g` model (`models/sm.toml`'s header: `-y_u(i,j) Qbar_i Htilde P_R U_j`): (name,
/// slots with the row = the barred leg first, the conjugate it declares, the scalar of the one-family map of
/// the model format). A FIXED table of the check, not the writer's.
pub const SM_NG_TENSORS: [(&str, [&str; 2], Option<&str>, &str); 6] = [
    ("y_u", ["gen.Qbar", "gen.U"], Some("y_u_dag"), "y_u"),
    ("y_d", ["gen.Qbar", "gen.D"], Some("y_d_dag"), "y_d"),
    ("y_e", ["gen.Lbar", "gen.E"], Some("y_e_dag"), "y_e"),
    ("y_u_dag", ["gen.Ubar", "gen.Q"], None, "y_u"),
    ("y_d_dag", ["gen.Dbar", "gen.Q"], None, "y_d"),
    ("y_e_dag", ["gen.Ebar", "gen.L"], None, "y_e"),
];

fn gen_dual(space: &str) -> String {
    match space.strip_suffix("bar") {
        Some(s) => s.to_owned(),
        None => format!("{space}bar"),
    }
}

/// Whether a factor sits on a generation space (a delta of one, or a tensor with a slot in one).
fn generation_factor(b: &IndexModel, head: &Head) -> bool {
    match head {
        Head::Delta(s) => s.starts_with("gen."),
        Head::Tensor(t) => b
            .tensors
            .iter()
            .find(|x| &x.name == t)
            .is_some_and(|x| x.slots.iter().any(|s| s.starts_with("gen."))),
    }
}

/// The generation space each format-2 particle must carry, from its field (`multiplet.name`): `gen.X` for the
/// multiplet `X` of [`SM_NG_MULTIPLETS`], `gen.Xbar` for `Xbar`, for a source the dual of the space of the particle
/// it is the source of (`source_of`); `None` for any other particle.
fn sm_ng_particle_spaces(doc: &Value) -> Result<BTreeMap<String, Option<String>>, String> {
    let parts = doc["particles"].as_array().ok_or("no particles")?;
    let own = |p: &Value| -> Option<String> {
        let f = p["multiplet"]["name"].as_str()?;
        SM_NG_MULTIPLETS.iter().find_map(|x| {
            if f == *x {
                Some(format!("gen.{x}"))
            } else if f == format!("{x}bar") {
                Some(format!("gen.{x}bar"))
            } else {
                None
            }
        })
    };
    let mut out = BTreeMap::new();
    for p in parts {
        let name = p["name"].as_str().ok_or("a particle without name")?;
        let space = match own(p) {
            Some(s) => Some(s),
            None => match p["source_of"].as_str() {
                Some(of) => {
                    let q = parts
                        .iter()
                        .find(|x| x["name"] == of)
                        .ok_or_else(|| format!("particle {name}: source of {of}, not declared"))?;
                    own(q).map(|s| gen_dual(&s))
                }
                None => None,
            },
        };
        out.insert(name.to_owned(), space);
    }
    Ok(out)
}

/// The admission of the `N_g` model of the Standard Model as an ARTIFACT, against the fixed tables
/// [`SM_NG_MULTIPLETS`] and [`SM_NG_TENSORS`], independently of the writer and of rule names: `sm_ng_spaces`
/// (exactly the ten generation spaces, each of dimension `N_g`, duals paired), `sm_ng_group` (one group `Fl` of kind
/// `flavour` holding exactly them under the labels `X`, `Xbar`), `sm_ng_tensor` (the tensors on generation spaces
/// are exactly the six, with their slots, group `Fl`, no orders, no symmetry), `sm_ng_conjugate` (each `y` declares
/// `{y_dag, [1, 0], 1}`, each adjoint none), `sm_ng_parameter` (no scalar parameter named like a Yukawa tensor),
/// `sm_ng_particle` (each written particle carries its field's generation space, last, and no other),
/// `sm_ng_flavour_factor` (every term of every row of a rule carries exactly the ONE flavour factor its legs
/// prescribe: `delta[gen.X](unbarred, barred)` for two legs of one multiplet, the tensor of the table on (barred,
/// unbarred) for two legs of different multiplets, none without generation legs).
///
/// # Errors
///
/// `(refusal name, context)`.
pub fn sm_ng_artifact(ng: &Value) -> Result<(), (&'static str, String)> {
    use crate::index_model::{Arg, Conjugate, Dim, Factor, GroupKind};
    let fail = |n: &'static str, c: String| Err((n, c));
    let b = match IndexModel::from_model(ng) {
        Ok(Some(b)) => b,
        Ok(None) => return fail("sm_ng_spaces", "no index-model block".into()),
        Err(e) => return fail("sm_ng_spaces", e.to_string()),
    };
    // the spaces
    let mut want: BTreeMap<String, String> = BTreeMap::new();
    for x in SM_NG_MULTIPLETS {
        want.insert(format!("gen.{x}"), format!("gen.{x}bar"));
        want.insert(format!("gen.{x}bar"), format!("gen.{x}"));
    }
    let have: Vec<&crate::index_model::IndexSpace> = b
        .index_spaces
        .iter()
        .filter(|s| s.name.starts_with("gen."))
        .collect();
    let names: BTreeSet<&String> = have.iter().map(|s| &s.name).collect();
    if names != want.keys().collect::<BTreeSet<_>>() || names.len() != have.len() {
        return fail(
            "sm_ng_spaces",
            format!("generation spaces {names:?}, expected {:?}", want.keys()),
        );
    }
    for s in &have {
        if s.dim != Dim::Symbol(crate::writer::generations::N_G.into())
            || s.dual != Dual::Space(want[&s.name].clone())
        {
            return fail(
                "sm_ng_spaces",
                format!(
                    "space {}: dimension {:?}, dual {:?}; expected N_g and {}",
                    s.name, s.dim, s.dual, want[&s.name]
                ),
            );
        }
    }
    // the group
    let groups: Vec<&crate::index_model::Group> = b
        .groups
        .iter()
        .flatten()
        .filter(|g| {
            g.spaces
                .iter()
                .flatten()
                .any(|(_, s)| s.starts_with("gen."))
        })
        .collect();
    let labels: BTreeMap<String, String> = SM_NG_MULTIPLETS
        .iter()
        .flat_map(|x| {
            [
                (x.to_string(), format!("gen.{x}")),
                (format!("{x}bar"), format!("gen.{x}bar")),
            ]
        })
        .collect();
    match groups.as_slice() {
        [g] if g.name == "Fl"
            && g.kind == GroupKind::Flavour
            && g.n.is_none()
            && g.heads.is_none()
            && g.spaces.as_ref() == Some(&labels) => {}
        _ => {
            return fail(
                "sm_ng_group",
                format!(
                    "the groups holding generation spaces: {:?}; expected one group Fl of kind flavour with {labels:?}",
                    groups
                        .iter()
                        .map(|g| (&g.name, g.kind, &g.spaces))
                        .collect::<Vec<_>>()
                ),
            );
        }
    }
    // the tensors and their conjugates
    let on_gen: BTreeSet<&str> = b
        .tensors
        .iter()
        .filter(|t| t.slots.iter().any(|s| s.starts_with("gen.")))
        .map(|t| t.name.as_str())
        .collect();
    let six: BTreeSet<&str> = SM_NG_TENSORS.iter().map(|t| t.0).collect();
    if on_gen != six {
        return fail(
            "sm_ng_tensor",
            format!("tensors on generation spaces {on_gen:?}, expected {six:?}"),
        );
    }
    for (name, slots, conj, _) in SM_NG_TENSORS {
        let t = b
            .tensors
            .iter()
            .find(|t| t.name == name)
            .expect("one of the six");
        if t.slots != slots
            || t.group.as_deref() != Some("Fl")
            || t.orders.is_some()
            || !t.symmetric.is_empty()
            || !t.antisymmetric.is_empty()
        {
            return fail(
                "sm_ng_tensor",
                format!(
                    "tensor {name}: slots {:?}, group {:?}, orders {:?}, symmetries {:?} {:?}; expected {slots:?}, Fl, none",
                    t.slots, t.group, t.orders, t.symmetric, t.antisymmetric
                ),
            );
        }
        let expected = conj.map(|c| Conjugate {
            tensor: c.to_owned(),
            perm: vec![1, 0],
            factor: Qi::one(),
        });
        if t.conjugate != expected {
            return fail(
                "sm_ng_conjugate",
                format!(
                    "tensor {name}: conjugate {:?}, expected {expected:?}",
                    t.conjugate
                ),
            );
        }
    }
    // the parameters (the matrix is the tensor, never a scalar of the same name)
    for p in ng["parameters"].as_array().into_iter().flatten() {
        if let Some(n) = p["name"].as_str()
            && six.contains(n)
        {
            return fail(
                "sm_ng_parameter",
                format!("parameter {n}: a scalar named like a Yukawa tensor"),
            );
        }
    }
    // the particles
    let spaces = sm_ng_particle_spaces(ng).map_err(|e| ("sm_ng_particle", e))?;
    for (p, e) in &b.particles {
        let want = spaces.get(p).cloned().flatten();
        let gens: Vec<&String> = e.slots.iter().filter(|s| s.starts_with("gen.")).collect();
        let ok = match &want {
            None => gens.is_empty(),
            Some(s) => gens == [s] && e.slots.last() == Some(s),
        };
        if !ok {
            return fail(
                "sm_ng_particle",
                format!(
                    "particle {p}: slots {:?}; its field's generation space is {want:?}, the last slot",
                    e.slots
                ),
            );
        }
    }
    // the flavour factor of every rule
    for r in ng["vertex_rules"].as_array().into_iter().flatten() {
        let rn = r["name"].as_str().unwrap_or_default();
        // a rule of loop order >= 1 carries a flavour NETWORK (open chain, traces): its words are typed by the
        // admission and compared by value at N_g = 1 (group sums), its legs checked here
        let loop1 = r["loop_order"].as_i64().unwrap_or(0) >= 1;
        let mut legs: Vec<(u32, String)> = Vec::new();
        for (k, p) in r["particles"].as_array().into_iter().flatten().enumerate() {
            let p = p.as_str().unwrap_or_default();
            if let Some(Some(s)) = spaces.get(p) {
                legs.push((u32::try_from(k + 1).unwrap_or(u32::MAX), s.clone()));
            }
        }
        let leg = |l: u32| Arg::Leg { leg: l, nth: None };
        let prescribed: Option<Factor> = match legs.as_slice() {
            [] => None,
            [(a, sa), (c, sc)] if sa.ends_with("bar") != sc.ends_with("bar") => {
                let ((u, su), (br, sb)) = if sa.ends_with("bar") {
                    ((*c, sc), (*a, sa))
                } else {
                    ((*a, sa), (*c, sc))
                };
                if *sb == gen_dual(su) {
                    Some(Factor {
                        head: Head::Delta(su.clone()),
                        args: vec![leg(u), leg(br)],
                    })
                } else {
                    let Some((t, ..)) = SM_NG_TENSORS
                        .iter()
                        .find(|t| t.1[0] == sb.as_str() && t.1[1] == su.as_str())
                    else {
                        return fail(
                            "sm_ng_flavour_factor",
                            format!(
                                "rule {rn}: legs {u} ({su}) and {br} ({sb}): no Yukawa coupling joins them"
                            ),
                        );
                    };
                    Some(Factor {
                        head: Head::Tensor((*t).to_owned()),
                        args: vec![leg(br), leg(u)],
                    })
                }
            }
            _ => {
                return fail(
                    "sm_ng_flavour_factor",
                    format!(
                        "rule {rn}: generation legs {legs:?} (none, or one unbarred and one barred)"
                    ),
                );
            }
        };
        let entry = b.rules.get(rn);
        if prescribed.is_some() && entry.is_none() {
            return fail(
                "sm_ng_flavour_factor",
                format!("rule {rn}: generation legs and no rule entry"),
            );
        }
        for (i, row) in entry.iter().flat_map(|e| e.rows.iter()).enumerate() {
            for t in &row.network.terms {
                let found: Vec<&Factor> = t
                    .factors
                    .iter()
                    .filter(|f| generation_factor(&b, &f.head))
                    .collect();
                let ok = match &prescribed {
                    _ if loop1 => prescribed.is_some() || found.iter().all(|f| matches!(f.head, Head::Tensor(_))),
                    None => found.is_empty(),
                    Some(f) => found == [f],
                };
                if !ok {
                    return fail(
                        "sm_ng_flavour_factor",
                        format!(
                            "rule {rn}, row {i}: generation factors {found:?}; prescribed exactly {prescribed:?}"
                        ),
                    );
                }
            }
        }
    }
    Ok(())
}

/// The format-2 colour row `i` of a rule -> its row in `index_model.rules` (`rows` rows written; a rank-1 entry
/// serves every colour row).
fn block_row(rows: usize, colours: usize, i: usize, rule: &str) -> Result<usize, String> {
    if rows == colours {
        Ok(i)
    } else if rows == 1 {
        Ok(0)
    } else {
        Err(format!("{rule}: {rows} rows for {colours} colour rows"))
    }
}

/// Coupling name -> (polynomial, orders).
type CouplingTable = HashMap<String, (poly::Poly, BTreeMap<String, i64>)>;

/// Every coupling of a model file: name -> (polynomial, orders).
fn coupling_table(doc: &Value) -> Result<CouplingTable, String> {
    let mut out = HashMap::new();
    for c in doc["couplings"].as_array().ok_or("no couplings")? {
        let n = s(&c["name"]);
        let e = c["expression"]
            .as_str()
            .ok_or_else(|| format!("coupling {n}: no expression"))?;
        let mut o = BTreeMap::new();
        for x in c["orders"].as_array().into_iter().flatten() {
            o.insert(s(&x[0]), x[1].as_i64().unwrap_or(0));
        }
        out.insert(n, (poly::parse(e)?, o));
    }
    Ok(out)
}

/// Every Lorentz structure of a model file: name -> its canonical monomials and exact coefficients.
fn lorentz_table(doc: &Value) -> Result<HashMap<String, BTreeMap<String, Q>>, String> {
    let mut out = HashMap::new();
    for l in doc["lorentz_structures"]
        .as_array()
        .ok_or("no lorentz_structures")?
    {
        let split = split_structure(l["structure"].as_str().unwrap_or_default())?;
        let mut m: BTreeMap<String, Q> = BTreeMap::new();
        for (k, c) in split {
            let e = m.entry(format!("{k:?}")).or_insert_with(Q::zero);
            *e = e.add(&c);
        }
        m.retain(|_, c| !c.is_zero());
        out.insert(s(&l["name"]), m);
    }
    Ok(out)
}

/// The row of the `N_g` model without its flavour factor, and the factor's scalar under the one-family map
/// (`None` for a delta or no factor: 1; `Some(y)` for `y` or `y_dag`). Every term carries at most one generation
/// factor, all terms the same (the artifact check prescribes which).
fn strip_flavour(
    b: &IndexModel,
    net: &ExplicitNetwork,
    rule: &str,
) -> Result<(ExplicitNetwork, Option<&'static str>), String> {
    let mut out = ExplicitNetwork::default();
    let mut scalar: Option<Option<Option<&'static str>>> = None;
    for t in &net.terms {
        let (flav, rest): (Vec<&ExplicitFactor>, Vec<&ExplicitFactor>) = t
            .factors
            .iter()
            .partition(|f| generation_factor(b, &f.head));
        // per term: no generation factor (a rule without generation legs), or one: a delta (None) or a Yukawa
        let y: Option<Option<&'static str>> = match flav.as_slice() {
            [] => None,
            [g] => Some(match &g.head {
                Head::Delta(_) => None,
                Head::Tensor(name) => Some(
                    SM_NG_TENSORS
                        .iter()
                        .find(|x| x.0 == name.as_str())
                        .map(|x| x.3)
                        .ok_or_else(|| format!("{rule}: tensor {name} of no Yukawa"))?,
                ),
            }),
            more => {
                return Err(format!(
                    "{rule}: {} generation factors in a term",
                    more.len()
                ));
            }
        };
        match scalar {
            None => scalar = Some(y),
            Some(s0) if s0 != y => {
                return Err(format!(
                    "{rule}: flavour factors {s0:?} and {y:?} in one row"
                ));
            }
            Some(_) => {}
        }
        out.terms.push(ExplicitTerm {
            coef: t.coef.clone(),
            params: t.params.clone(),
            dims: t.dims.clone(),
            factors: rest.into_iter().cloned().collect(),
        });
    }
    Ok((out, scalar.flatten().flatten()))
}

/// The exact comparison and the coupling orders: per rule of `fng`, over `Q(i)`, as polynomials in every
/// parameter, under the one-family map of the model format (`y`, `y_dag` -> the real scalar `y`): the same
/// coupling orders; per column the same Lorentz structure (canonical monomials, exact); per row the `N_g` row
/// without its flavour factor equal to the one-family row in canonical form (bytes of `index_model::canon`), and
/// per cell `GC_ng x (the factor's scalar) = GC_1f` exactly. No prime, no point.
#[allow(clippy::too_many_arguments)]
fn exact_rules(
    report: &mut NgReport,
    vng: &crate::index_model::ValidatedModel,
    v1: &crate::index_model::ValidatedModel,
    bng: &IndexModel,
    b1: &IndexModel,
    ng: &Value,
    one: &Value,
    fng: &File,
    f1: &File,
) -> Result<(), String> {
    let (cng, c1) = (coupling_table(ng)?, coupling_table(one)?);
    let (lng, l1) = (lorentz_table(ng)?, lorentz_table(one)?);
    let raw = |doc: &Value, name: &str| -> Option<Value> {
        doc["vertex_rules"]
            .as_array()?
            .iter()
            .find(|r| r["name"] == name)
            .cloned()
    };
    let strs = |v: &Value, k: &str| -> Vec<Option<String>> {
        v[k].as_array()
            .into_iter()
            .flatten()
            .map(|x| x.as_str().map(str::to_owned))
            .collect()
    };
    let unit = ExplicitNetwork {
        terms: vec![ExplicitTerm {
            coef: Qi::one(),
            params: Default::default(),
            dims: Default::default(),
            factors: Vec::new(),
        }],
    };
    for rule in fng.rules.iter().filter(|r| r.loop_order == 0) {
        let name = &rule.name;
        let Some(r1) = f1.rules.iter().find(|x| &x.name == name) else {
            report.failures.push(format!(
                "{name}: no rule of that name in the one-family model"
            ));
            continue;
        };
        if rule.loop_order != 0 {
            report
                .failures
                .push(format!("{name}: loop order {}", rule.loop_order));
        }
        let (a, b) = (raw(ng, name), raw(one, name));
        let (Some(a), Some(b)) = (a, b) else {
            return Err(format!("{name}: not read back"));
        };
        for k in [
            "particles",
            "operator",
            "role",
            "loop_order",
            "grassmann_order",
        ] {
            if a[k] != b[k] {
                report.failures.push(format!("{name}: {k} differs"));
            }
        }
        // coupling orders
        if rule.orders != r1.orders {
            report.failures.push(format!(
                "{name}: coupling orders {:?} and {:?}",
                rule.orders, r1.orders
            ));
        }
        // colour rows: equal, a label row against a label row (the label's number is the model's identifier of
        // the row, numbered over the model's rules; the rows are paired by position)
        let label = |c: &String| c.starts_with("lab(");
        if rule.colours.len() != r1.colours.len()
            || rule
                .colours
                .iter()
                .zip(&r1.colours)
                .any(|(x, y)| x != y && !(label(x) && label(y)))
        {
            report.failures.push(format!(
                "{name}: colour rows {:?} and {:?}",
                rule.colours, r1.colours
            ));
            continue;
        }
        // Lorentz columns, exactly
        let (la, lb) = (
            strs(&a, "lorentz_structures"),
            strs(&b, "lorentz_structures"),
        );
        if la.len() != lb.len()
            || la.iter().zip(&lb).any(|(x, y)| {
                x.as_ref().and_then(|x| lng.get(x)) != y.as_ref().and_then(|y| l1.get(y))
                    || x.is_none()
            })
        {
            report.failures.push(format!(
                "{name}: Lorentz structures {la:?} and {lb:?} differ"
            ));
            continue;
        }
        // rows and cells, exactly
        let rows_ng = bng.rules.get(name).map_or(0, |e| e.rows.len());
        let rows_1 = b1.rules.get(name).map_or(0, |e| e.rows.len());
        let (ga, gb) = (&a["couplings"], &b["couplings"]);
        for i in 0..rule.colours.len() {
            let (net_ng, y) = if rows_ng == 0 {
                (unit.clone(), None)
            } else {
                let idx = block_row(rows_ng, rule.colours.len(), i, name)?;
                let full = vng.row_explicit(name, idx).map_err(|e| e.to_string())?;
                strip_flavour(bng, &full, name)?
            };
            let net_1 = if rows_1 == 0 {
                unit.clone()
            } else {
                let idx = block_row(rows_1, r1.colours.len(), i, name)?;
                v1.row_explicit(name, idx).map_err(|e| e.to_string())?
            };
            let ca = vng.canonical(&net_ng).map_err(|e| e.to_string())?;
            let cb = v1.canonical(&net_1).map_err(|e| e.to_string())?;
            if ca.to_bytes() != cb.to_bytes() {
                report.failures.push(format!(
                    "{name}: colour row {i}: the row without its flavour factor is not the one-family row (canonical forms differ)"
                ));
                continue;
            }
            let factor = match y {
                None => poly::constant(Q::one()),
                Some(y) => poly::Poly::from([(vec![(y.to_owned(), 1)], Q::one())]),
            };
            let (ra, rb) = (&ga[i], &gb[i]);
            let n = la.len();
            for c in 0..n {
                let (x, z) = (ra[c].as_str(), rb[c].as_str());
                report.exact += 1;
                let ok = match (x, z) {
                    (None, None) => true,
                    (Some(x), Some(z)) => match (cng.get(x), c1.get(z)) {
                        (Some((px, _)), Some((pz, _))) => poly::mul(px, &factor) == *pz,
                        _ => return Err(format!("{name}: coupling {x} or {z} not declared")),
                    },
                    _ => false,
                };
                if !ok {
                    report.failures.push(format!(
                        "{name}: cell ({i}, {c}): {x:?} x {y:?} is not {z:?} exactly"
                    ));
                }
            }
        }
    }
    Ok(())
}

/// The loop-order-0 part of a model document: its rules of loop order 0 (their index-model entries, the operators'
/// lists without the others), its operators of loop order 0 (the extension and index-model entries of the others
/// dropped, and their names among the remainders), the couplings only rules of higher loop order use dropped. What
/// [`n_g_at_one_within`] admits with the concrete model [`NG_N1`].
pub fn loop0_part(doc: &Value) -> Value {
    let lo = |x: &Value| x["loop_order"].as_i64().unwrap_or(0);
    let names = |key: &str, above: bool| -> BTreeSet<String> {
        doc[key]
            .as_array()
            .into_iter()
            .flatten()
            .filter(|x| (lo(x) > 0) == above)
            .filter_map(|x| x["name"].as_str().map(str::to_owned))
            .collect()
    };
    let (rules, ops) = (names("vertex_rules", true), names("operators", true));
    if rules.is_empty() && ops.is_empty() {
        return doc.clone();
    }
    let cells = |above: bool| -> BTreeSet<String> {
        doc["vertex_rules"]
            .as_array()
            .into_iter()
            .flatten()
            .filter(|r| (lo(r) > 0) == above)
            .flat_map(|r| r["couplings"].as_array().into_iter().flatten())
            .flat_map(|row| row.as_array().into_iter().flatten())
            .filter_map(|c| c.as_str().map(str::to_owned))
            .collect()
    };
    let only_above: BTreeSet<String> = cells(true).difference(&cells(false)).cloned().collect();
    let has = |set: &BTreeSet<String>, v: &Value| v.as_str().is_some_and(|x| set.contains(x));
    let mut d = doc.clone();
    if let Some(a) = d["vertex_rules"].as_array_mut() {
        a.retain(|r| lo(r) == 0);
    }
    if let Some(a) = d["couplings"].as_array_mut() {
        a.retain(|c| !has(&only_above, &c["name"]));
    }
    if let Some(a) = d["operators"].as_array_mut() {
        a.retain(|o| lo(o) == 0);
        for o in a.iter_mut() {
            if let Some(l) = o["vertex_rules"].as_array_mut() {
                l.retain(|r| !has(&rules, r));
            }
        }
    }
    for p in ["/extensions/hepkit_renorm/operators", "/extensions/hepkit_renorm/index_model/operators"] {
        if let Some(o) = d.pointer_mut(p).and_then(Value::as_object_mut) {
            o.retain(|k, _| !ops.contains(k));
        }
    }
    if let Some(o) = d.pointer_mut("/extensions/hepkit_renorm/index_model/rules").and_then(Value::as_object_mut) {
        o.retain(|k, _| !rules.contains(k));
    }
    if let Some(a) = d.pointer_mut("/extensions/hepkit_renorm/insertion_model/remainders").and_then(Value::as_array_mut) {
        a.retain(|x| !has(&ops, x));
    }
    d
}

/// Check 3(b): the `N_g` model `ng` against the one-family model `one` at `N_g = 1`. In this order, the first failure
/// ending the check where the next step needs it:
///
/// 1. the ARTIFACT ([`sm_ng_artifact`]): the spaces, the group, the six Yukawa tensors, their conjugates, the
///    parameters, the particles' generation slots and every row's ONE flavour factor, against the fixed tables of the
///    model format, independently of the writer and of rule names; a refusal is the one failure `artifact [<name>]`;
/// 2. the ADMISSION of `ng` as written ([`crate::index_model::admit_for_run`] on its own concrete model: every rule's
///    slots, rows and rank), then of its loop-order-0 part ([`loop0_part`]) with the concrete model [`NG_N1`] (`N_g =
///    1`; the gauge tables of its own value set; each Yukawa tensor `y` the 1x1 table `a_y`, its adjoint `conj(a_y)`:
///    slot typing, duals, the conjugation of every Yukawa tensor by value: the rules of loop order >= 1 are not
///    admitted at `N_g = 1`, where two rows of one rule that differ only by their flavour word are proportional and
///    the rank by value says nothing of the `N_g` model); a refusal is the one failure `admit [<name>]`;
/// 3. the EXACT comparison ([`exact_rules`]): per rule (each of loop order 0, every rule of loop order 0 of `one`
///    present) metadata, coupling orders, colour rows, Lorentz columns, rows in canonical form and every coupling
///    cell over `Q(i)` as polynomials in all parameters under the one-family map of the model format: the VERDICT;
/// 4. a modular cross-check: the value `sum_r N_r (x) sum_c L_c GC_rc` per (canonical Lorentz monomial, coupling
///    monomial) and component of the legs' slots, with `y = a_y`, in the two prime fields of
///    [`crate::index_model::values::fields`] (counted in `values`; it also runs the gauge tables).
///
/// `yukawa`: `(y, a_y)`, `a_y` real (the one-family model writes the real `y` also on the conjugate vertex).
///
/// # Errors
///
/// A file this check cannot read (the failures of the comparison are in the report).
pub fn n_g_at_one(ng: &Value, one: &Value, yukawa: &[(String, Qi)]) -> Result<NgReport, String> {
    n_g_at_one_within(ng, one, yukawa, None)
}

/// [`n_g_at_one`] with the scope: the loop orders compared are 0 to `max_loop_order`
/// (stated) or to the largest loop order of the `N_g` model's rules (not stated); the check covers loop orders 0 to
/// [`NG_CHECK_MAX_LOOP_ORDER`]. Refused `scope [ng_check_scope]` ([`NG_CHECK_SCOPE`]): a scope above that; rules of the
/// `N_g` model above the scope; rules of the one-family model above it when the scope is NOT stated (they would be
/// ignored). With a stated scope they are listed in [`NgReport::excluded`]. Rules of every loop order >= 1 are compared
/// as SUMS per (operator, legs) at `N_g = 1` (the `N_g` model's rows with the 1x1 tables of [`NG_N1`], its couplings
/// with `N_g = 1`; the one-family couplings with `y = a_y`), per (canonical Lorentz monomial, coupling monomial) and
/// component, both ways (a group of one side only is compared with zero), each group decided "equal" through
/// [`crate::exact::decide_in_fields`] in the fields (never [`values::fields`]); a disagreement between fields is its
/// own failure.
///
/// # Errors
///
/// A file this check cannot read.
pub fn n_g_at_one_within(
    ng: &Value,
    one: &Value,
    yukawa: &[(String, Qi)],
    max_loop_order: Option<i64>,
) -> Result<NgReport, String> {
    use crate::writer::generations::{ADJOINT_SUFFIX, N_G};
    let mut report = NgReport::default();
    let mut digest = Sha256::new();
    let census = |doc: &Value| -> BTreeMap<i64, usize> {
        let mut out = BTreeMap::new();
        for r in doc["vertex_rules"].as_array().into_iter().flatten() {
            *out.entry(r["loop_order"].as_i64().unwrap_or(0)).or_insert(0) += 1;
        }
        out
    };
    let (cng, c1) = (census(ng), census(one));
    let scope = max_loop_order.unwrap_or_else(|| cng.keys().copied().max().unwrap_or(0));
    report.scope = scope;
    if !(0..=NG_CHECK_MAX_LOOP_ORDER).contains(&scope) {
        report.failures.push(format!(
            "scope [{NG_CHECK_SCOPE}]: loop order {scope}: the check compares loop orders 0 to {NG_CHECK_MAX_LOOP_ORDER}"
        ));
        return Ok(report);
    }
    let above = |c: &BTreeMap<i64, usize>| -> Vec<(i64, usize)> {
        c.iter().filter(|(k, _)| **k > scope).map(|(k, n)| (*k, *n)).collect()
    };
    if let Some((k, n)) = above(&cng).first() {
        report.failures.push(format!(
            "scope [{NG_CHECK_SCOPE}]: the N_g model has {n} rules of loop order {k}, above the scope {scope}"
        ));
        return Ok(report);
    }
    let out1 = above(&c1);
    if !out1.is_empty() {
        let text: Vec<String> = out1.iter().map(|(k, n)| format!("loop order {k}: {n} rules")).collect();
        if max_loop_order.is_none() {
            report.failures.push(format!(
                "scope [{NG_CHECK_SCOPE}]: the one-family model has rules outside the check's scope (loop orders 0 to {scope}, the N_g model's): {}; state the scope to compare the rest",
                text.join(", ")
            ));
            return Ok(report);
        }
        report.excluded = text;
    }
    // 1. the artifact
    if let Err((name, context)) = sm_ng_artifact(ng) {
        report
            .failures
            .push(format!("artifact [{name}]: {context}"));
        return Ok(report);
    }
    // 2. the N_g model with the value set of this check, admitted
    let mut block = IndexModel::from_model(ng)
        .map_err(|e| e.to_string())?
        .ok_or("the N_g model has no index-model block")?;
    let base = single_value_set(&block, "the N_g model")?;
    let mut n1 = block.values.as_ref().ok_or("no values")?[&base].clone();
    n1.dimensions.insert(N_G.into(), 1);
    for (y, a) in yukawa {
        for (t, v) in [
            (y.clone(), a.clone()),
            (format!("{y}{ADJOINT_SUFFIX}"), a.conj()),
        ] {
            if !block.tensors.iter().any(|x| x.name == t) {
                return Err(format!("the N_g model declares no tensor {t}"));
            }
            n1.tables.insert(
                t,
                ValueTable::Entries(Entries::List(vec![Entries::List(vec![Entries::Leaf(v)])])),
            );
        }
    }
    for t in &block.tensors {
        if t.slots.iter().any(|s| s.starts_with("gen.")) && !n1.tables.contains_key(&t.name) {
            return Err(format!(
                "tensor {} on a generation space has no value given",
                t.name
            ));
        }
    }
    block
        .values
        .get_or_insert_with(BTreeMap::new)
        .insert(NG_N1.into(), n1);
    let mut ng1 = ng.clone();
    *ng1.pointer_mut(crate::index_model::BLOCK_POINTER)
        .ok_or("no block pointer")? = block.write();
    if let Err(e) = crate::index_model::admit_for_run(ng) {
        report
            .failures
            .push(format!("admit [{}]: {}", e.kind.name(), e.context));
        return Ok(report);
    }
    let vng = match crate::index_model::admit_for_run(&loop0_part(&ng1)) {
        Err(e) => {
            report
                .failures
                .push(format!("admit [{}]: {}", e.kind.name(), e.context));
            return Ok(report);
        }
        Ok(v) => v,
    };
    for (t, _, conj, _) in SM_NG_TENSORS {
        let Some(c) = vng.conjugations.iter().find(|c| c.tensor == t) else {
            report
                .failures
                .push(format!("conjugation of {t}: none recorded"));
            continue;
        };
        report.conjugations.push(format!(
            "{} -> {} perm {:?} factor {} checked by value in {:?}",
            c.tensor, c.target, c.perm, c.factor, c.checked_by_value_in
        ));
        if !c.checked_by_value_in.iter().any(|m| m == NG_N1) || c.declared != conj.is_some() {
            report.failures.push(format!(
                "conjugation {} -> {}: declared {}, checked by value in {:?}",
                c.tensor, c.target, c.declared, c.checked_by_value_in
            ));
        }
    }
    // 3. the exact comparison
    let v1 = crate::index_model::validate(one).map_err(|e| format!("the one-family model: {e}"))?;
    let (fng, f1) = (read_file(&ng1)?, read_file(one)?);
    let bng = read_block(&ng1, &fng)?.ok_or("the N_g model: no block")?;
    let b1x = read_block(one, &f1)?.ok_or("the one-family model: no block")?;
    let ng_names: BTreeSet<&str> = fng.rules.iter().map(|r| r.name.as_str()).collect();
    for r in f1.rules.iter().filter(|r| r.loop_order == 0) {
        if !ng_names.contains(r.name.as_str()) {
            report.failures.push(format!(
                "{}: a rule of loop order 0 of the one-family model missing",
                r.name
            ));
        }
    }
    exact_rules(
        &mut report,
        &vng,
        &v1,
        &bng.model,
        &b1x.model,
        &ng1,
        one,
        &fng,
        &f1,
    )?;
    // 4. the modular cross-check
    let one1 = substitute_yukawas(one, yukawa)?;
    let f1 = read_file(&one1)?;
    let b1 = read_block(&one1, &f1)?.ok_or("the one-family model: no block")?;
    let set1 = single_value_set(&b1.model, "the one-family model")?;
    let open = |b: &Block, rule: &Rule| -> Result<Vec<(OpenLabel, String)>, String> {
        let mut v = Vec::new();
        for (k, p) in rule.particles.iter().enumerate() {
            let slots = b
                .slots
                .get(p)
                .ok_or_else(|| format!("{}: particle {p}", rule.name))?;
            for (j, s) in slots.iter().enumerate() {
                v.push((
                    OpenLabel {
                        leg: u32::try_from(k + 1).map_err(|e| e.to_string())?,
                        slot: u32::try_from(j).map_err(|e| e.to_string())?,
                    },
                    s.clone(),
                ));
            }
        }
        Ok(v)
    };
    for field in values::fields() {
        let tng = values::concrete_tables(&bng.model, NG_N1, &field).map_err(|e| e.to_string())?;
        let t1 = values::concrete_tables(&b1.model, &set1, &field).map_err(|e| e.to_string())?;
        for rule in fng.rules.iter().filter(|r| r.loop_order == 0) {
            let Some(r1) = f1.rules.iter().find(|x| x.name == rule.name) else {
                continue;
            };
            if rule.colours.len() != r1.colours.len() {
                continue;
            }
            let mut sides: Vec<Value2> = Vec::new();
            for (b, f, t, rl) in [(&bng, &fng, &tng, rule), (&b1, &f1, &t1, r1)] {
                let labels = open(b, rl)?;
                let rows = b.model.rules.get(&rl.name).map_or(0, |e| e.rows.len());
                let cells = &f.cells[&rl.name];
                let mut v = Value2::new();
                for i in 0..rl.colours.len() {
                    let colour = if rows == 0 {
                        if !labels.is_empty() {
                            return Err(format!("{}: slots but no rule entry", rl.name));
                        }
                        vec![1]
                    } else {
                        let idx = block_row(rows, rl.colours.len(), i, &rl.name)?;
                        let net = row_network(b, rl, idx)?;
                        values::evaluate(t, &b.decl, &net, &labels)
                            .ok_or_else(|| format!("{}: row {idx} not evaluated", rl.name))?
                            .data
                    };
                    let row: Vec<(Coord, Q)> = cells
                        .iter()
                        .filter(|((r, _), _)| *r == i)
                        .flat_map(|(_, c)| c.iter().cloned())
                        .collect();
                    add_cells(&t.field, &mut v, &row, &colour)?;
                }
                sides.push(v);
            }
            let coords: BTreeSet<&Coord> = sides[0].keys().chain(sides[1].keys()).collect();
            let mut bad = 0usize;
            for c in coords {
                let (x, y) = (sides[0].get(c), sides[1].get(c));
                let n = x.or(y).map_or(0, Vec::len);
                let zero = vec![0u64; n];
                let (x, y) = (x.unwrap_or(&zero), y.unwrap_or(&zero));
                digest.update(format!("4 {} {} {c:?} {x:?} {y:?}\n", field.p(), rule.name).as_bytes());
                if x.len() != y.len() {
                    report.failures.push(format!(
                        "{}: {c:?}: {} and {} components",
                        rule.name,
                        x.len(),
                        y.len()
                    ));
                    bad += 1;
                    continue;
                }
                report.values += x.len();
                report.nonzero += x.iter().filter(|v| **v != 0).count();
                if x != y {
                    bad += 1;
                }
            }
            if bad > 0 {
                report.failures.push(format!(
                    "{}: {bad} coordinates differ by value (p = {})",
                    rule.name,
                    field.p()
                ));
            }
        }
    }
    // 5. the rules of loop order >= 1: group sums at N_g = 1 in the fields
    if scope >= 1 {
        group_sums(&mut report, &mut digest, &ng1, &b1, &f1, &set1, N_G, &open)?;
    }
    report.rules = fng.rules.len();
    report.digest = format!("{:x}", digest.finalize());
    Ok(report)
}

/// The open labels of a rule's legs in a block (step 4's closure).
type OpenLabels<'a> = dyn Fn(&Block, &Rule) -> Result<Vec<(OpenLabel, String)>, String> + 'a;

/// Step 5 of [`n_g_at_one_within`]: per (operator, legs) of loop order >= 1, the sum of the rules' values on both
/// sides, compared per coordinate and component in every field; each group decided by
/// [`crate::exact::decide_in_fields`].
#[allow(clippy::too_many_arguments)]
fn group_sums(
    report: &mut NgReport,
    digest: &mut Sha256,
    ng1: &Value,
    b1: &Block,
    f1: &File,
    set1: &str,
    n_g: &str,
    open: &OpenLabels<'_>,
) -> Result<(), String> {
    let ngv = substitute_yukawas(ng1, &[(n_g.to_owned(), Qi::one())])?;
    let fng = read_file(&ngv)?;
    let bng = read_block(&ngv, &fng)?.ok_or("the N_g model: no block")?;
    type Group = (String, Vec<String>);
    let keys: BTreeSet<Group> = fng
        .rules
        .iter()
        .chain(f1.rules.iter())
        .filter(|r| r.loop_order >= 1)
        .map(|r| (r.operator.clone(), r.particles.clone()))
        .collect();
    let mut equal: BTreeMap<Group, Vec<bool>> = BTreeMap::new();
    for df in crate::exact::decision_fields() {
        let field = &df.field;
        let tng = values::concrete_tables(&bng.model, NG_N1, field).map_err(|e| e.to_string())?;
        let t1 = values::concrete_tables(&b1.model, set1, field).map_err(|e| e.to_string())?;
        let mut sums: BTreeMap<Group, [Value2; 2]> = BTreeMap::new();
        for (side, (b, f, t)) in [(&bng, &fng, &tng), (b1, f1, &t1)].into_iter().enumerate() {
            for rl in f.rules.iter().filter(|r| r.loop_order >= 1) {
                let labels = open(b, rl)?;
                let rows = b.model.rules.get(&rl.name).map_or(0, |e| e.rows.len());
                let cells = &f.cells[&rl.name];
                let v = &mut sums.entry((rl.operator.clone(), rl.particles.clone())).or_default()[side];
                for i in 0..rl.colours.len() {
                    let colour = if rows == 0 {
                        if !labels.is_empty() {
                            return Err(format!("{}: slots but no rule entry", rl.name));
                        }
                        vec![1]
                    } else {
                        let idx = block_row(rows, rl.colours.len(), i, &rl.name)?;
                        let net = row_network(b, rl, idx)?;
                        values::evaluate(t, &b.decl, &net, &labels)
                            .ok_or_else(|| format!("{}: row {idx} not evaluated", rl.name))?
                            .data
                    };
                    let row: Vec<(Coord, Q)> = cells
                        .iter()
                        .filter(|((r, _), _)| *r == i)
                        .flat_map(|(_, c)| c.iter().cloned())
                        .collect();
                    add_cells(field, v, &row, &colour)?;
                }
            }
        }
        for k in &keys {
            let empty: [Value2; 2] = Default::default();
            let [a, b] = sums.get(k).unwrap_or(&empty);
            let coords: BTreeSet<&Coord> = a.keys().chain(b.keys()).collect();
            let mut same = true;
            for c in coords {
                let (x, y) = (a.get(c), b.get(c));
                let n = x.or(y).map_or(0, Vec::len);
                let zero = vec![0u64; n];
                let (x, y) = (x.unwrap_or(&zero), y.unwrap_or(&zero));
                digest.update(format!("5 {} {} {:?} {c:?} {x:?} {y:?}\n", df.name, k.0, k.1).as_bytes());
                report.group_values += x.len().max(y.len());
                same &= x == y;
            }
            equal.entry(k.clone()).or_default().push(same);
        }
    }
    for k in &keys {
        let e = &equal[k];
        match crate::exact::decide_in_fields(|i, _| Ok::<bool, String>(e[i]), |r| r.to_string()) {
            Ok(true) => {}
            Ok(false) => report.failures.push(format!(
                "group {} {:?}: the rules of loop order >= 1 differ by value at N_g = 1",
                k.0, k.1
            )),
            Err(x) => report.failures.push(format!("group {} {:?}: [{x}]", k.0, k.1)),
        }
    }
    report.groups = keys.len();
    Ok(())
}
