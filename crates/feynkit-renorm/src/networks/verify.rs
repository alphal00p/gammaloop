//! Read-back verification of the DOT-only outputs: a check of the WRITTEN files beside the computation that wrote
//! them. Per class: every basis expression as written in `class_bases.jsonl` (port heads with their coefficients, on
//! the class's leg labels) is evaluated with the model's tables over every component of the class's open labels, in
//! every embedding of the first prime; its Gram matrix must equal the written `gram` (and `normalisation`); and every
//! `coordinates.jsonl` line must satisfy `C_d - sum_j c_j B_j = 0` at every component, `C_d` evaluated from the
//! written `networks.jsonl` terms and `c_j` the written coordinates. Refusals by name: `written_gram`,
//! `written_residual`, `written_join` (a coordinates line without its networks line or the other way). A class whose
//! coordinates carry flavour factors (a model with a flavour group) is not read back here (`written_flavour`: its
//! flavour part has no table under the production values) but by [`verify_flavour`], the numeric check at a numeric
//! generation dimension.
//!
//! Both checks: (a) the field of every zero decision here is INDEPENDENT of the producer's: the [`CHECK_FIELDS`]
//! primes of [`PrimeSequence::standard`] from position [`super::project::MAX_PRIMES`] on, which no reconstruction of
//! the producer can reach (it refuses after `MAX_PRIMES` primes), and refused `check_prime` if a written line names
//! one among its primes; every table and embedding is rebuilt in each, and a line that is zero in one and not in
//! another is refused `check_primes_disagree`;
//! (b) networks and coordinates are a BIJECTION ([`check_join`]: every (graph, decoration) once in
//! each file, the same set in both, their numbers those of the class line's counts; `written_join`), and a generated
//! class with no line or no evaluation is refused `written_empty`, never verified; (c) a coordinate on an element
//! outside the basis is refused `written_index`, never a panic.

use std::collections::BTreeMap;

use super::build::{NetModel, NetRefusal, refuse};
use super::components::Components;
use super::contract::{Arr, contract};
use super::formats::{Basis, BasisTerm, ClassBasisLine, CoordinatesLine, LabelRef, Monomial, NetworksLine};
use super::project::{ClassProjector, MAX_PRIMES};
use crate::exact::{PrimeField, PrimeSequence};
use crate::index_model::values::qi_image;
use crate::index_model::{Label, OpenLabel};

/// What a verification read.
#[derive(Debug, Default, Clone)]
pub struct VerifyOutcome {
    /// Basis elements evaluated.
    pub elements: usize,
    /// Coordinates lines checked.
    pub lines: usize,
    /// Components x lines x embeddings checked.
    pub evaluations: u64,
}

pub(super) fn label_of(a: &LabelRef) -> Label {
    match a {
        LabelRef::Open { leg, slot } => Label::Open(OpenLabel { leg: *leg, slot: *slot }),
        LabelRef::Sum(n) => Label::Summed(*n),
    }
}

pub(super) fn identity(n: usize) -> Arr {
    let mut a = Arr::zeros(&[n, n]);
    for k in 0..n {
        a.data[k * n + k] = 1;
    }
    a
}

/// The number of independent fields of every read-back check (at least two).
pub const CHECK_FIELDS: usize = 2;

/// The fields of the read-back checks: the [`CHECK_FIELDS`] primes of the standard sequence from position
/// `MAX_PRIMES` on, which no producer's reconstruction reaches; refused `check_prime` if a written line names one of
/// them among its primes.
pub fn check_fields(coords: &[CoordinatesLine], ctx: &str) -> Result<Vec<PrimeField>, NetRefusal> {
    let fields: Vec<PrimeField> = PrimeSequence::standard().skip(MAX_PRIMES).take(CHECK_FIELDS).collect();
    for field in &fields {
        if let Some(cl) = coords.iter().find(|c| c.primes.contains(&field.p())) {
            return Err(refuse(
                "check_prime",
                ctx,
                format!("graph {} {:?} was produced in the check's prime {}", cl.graph, cl.labels, field.p()),
            ));
        }
    }
    Ok(fields)
}

/// The elements of the written basis with the sign of every term of element `plant` flipped (tests of the check only).
/// An element the class does not have is refused `plant`: a plant that changes nothing would test nothing.
pub(super) fn elements_with_plant(basis: &Basis, plant: Option<usize>, ctx: &str) -> Result<Vec<Vec<BasisTerm>>, NetRefusal> {
    let mut elements: Vec<Vec<BasisTerm>> = basis.elements.iter().map(|e| e.expression.clone()).collect();
    if let Some(j) = plant {
        let n = elements.len();
        let element = elements
            .get_mut(j)
            .ok_or_else(|| refuse("plant", ctx, format!("no element {j} in a basis of {n}")))?;
        for t in element.iter_mut() {
            t.coef = t.coef.neg(); // PLANT: the coefficient's sign flipped
        }
    }
    Ok(elements)
}

/// The networks and coordinates of a class are a BIJECTION: every (graph, decoration) once in `networks.jsonl` and
/// once in `coordinates.jsonl`, the same set in both, joined by the network's sha256; their numbers the class line's
/// counts (decorations, graphs); a generated class without a line is refused `written_empty`. Refusals `written_join`,
/// `written_empty`.
pub fn check_join<'a>(
    line: &ClassBasisLine,
    nets: &'a [NetworksLine],
    coords: &[CoordinatesLine],
) -> Result<BTreeMap<(&'a str, &'a Monomial), &'a NetworksLine>, NetRefusal> {
    let ctx = format!("class {}", line.class);
    if line.status == "generated" && (line.counts.decorations == 0 || nets.is_empty() || coords.is_empty()) {
        return Err(refuse(
            "written_empty",
            &ctx,
            format!(
                "a generated class with {} decorations counted, {} networks lines, {} coordinates lines",
                line.counts.decorations,
                nets.len(),
                coords.len()
            ),
        ));
    }
    let mut by: BTreeMap<(&str, &Monomial), &NetworksLine> = BTreeMap::new();
    for n in nets {
        if n.class != line.class {
            return Err(refuse("written_join", &n.graph, format!("a networks line of class {}", n.class)));
        }
        if by.insert((n.graph.as_str(), &n.labels), n).is_some() {
            return Err(refuse("written_join", &n.graph, format!("decoration {:?} twice in networks.jsonl", n.labels)));
        }
    }
    let mut seen: std::collections::BTreeSet<(&str, &Monomial)> = std::collections::BTreeSet::new();
    for c in coords {
        if c.class != line.class {
            return Err(refuse("written_join", &c.graph, format!("a coordinates line of class {}", c.class)));
        }
        let key = (c.graph.as_str(), &c.labels);
        if !seen.insert(key) {
            return Err(refuse("written_join", &c.graph, format!("decoration {:?} twice in coordinates.jsonl", c.labels)));
        }
        let n = by
            .get(&key)
            .ok_or_else(|| refuse("written_join", &c.graph, format!("no networks line for {:?}", c.labels)))?;
        if n.network.sha256 != c.network_sha256 {
            return Err(refuse("written_join", &c.graph, "network sha256 differs"));
        }
    }
    if let Some((g, l)) = by.keys().find(|k| !seen.contains(*k)) {
        return Err(refuse("written_join", g, format!("decoration {l:?} without its coordinates line")));
    }
    let graphs: std::collections::BTreeSet<&str> = by.keys().map(|(g, _)| *g).collect();
    if by.len() as u64 != line.counts.decorations || graphs.len() as u64 != line.counts.graphs {
        return Err(refuse(
            "written_join",
            &ctx,
            format!(
                "{} decorations of {} graphs written, the class line counts {} of {}",
                by.len(),
                graphs.len(),
                line.counts.decorations,
                line.counts.graphs
            ),
        ));
    }
    Ok(by)
}

/// Verifies one class's written files in each of [`check_fields`]; `plant_drop_sign` (tests of the check only): the sign
/// of the coefficient of every term of written element `j` flipped before the evaluation.
pub fn verify_class(
    m: &NetModel,
    line: &ClassBasisLine,
    nets: &[NetworksLine],
    coords: &[CoordinatesLine],
    plant_drop_sign: Option<usize>,
) -> Result<VerifyOutcome, NetRefusal> {
    let mut out = VerifyOutcome::default();
    for field in check_fields(coords, &format!("class {}", line.class))? {
        let one = verify_class_in(m, line, nets, coords, plant_drop_sign, &field)?;
        out = VerifyOutcome { evaluations: out.evaluations + one.evaluations, ..one };
    }
    Ok(out)
}

/// [`verify_class`] in one field.
fn verify_class_in(
    m: &NetModel,
    line: &ClassBasisLine,
    nets: &[NetworksLine],
    coords: &[CoordinatesLine],
    plant_drop_sign: Option<usize>,
    field: &PrimeField,
) -> Result<VerifyOutcome, NetRefusal> {
    let class = line.class.as_str();
    let ctx = format!("class {class}");
    let basis: Basis = line
        .basis
        .clone()
        .ok_or_else(|| refuse("written_basis", &ctx, "no basis"))?;
    let concrete = line
        .concrete_model
        .clone()
        .ok_or_else(|| refuse("written_basis", &ctx, "no concrete model"))?;
    let by = check_join(line, nets, coords)?;
    let proj = ClassProjector::new(m, class, &line.legs, &concrete)?;
    let tables = proj.tables(field)?;
    // the open labels of the class, in (leg, slot) order, with their dimensions
    let mut open: Vec<Label> = Vec::new();
    let mut dims_of: BTreeMap<Label, usize> = BTreeMap::new();
    for l in &line.legs {
        for (s, info) in l.slots.iter().enumerate() {
            let lab = Label::Open(OpenLabel { leg: l.leg, slot: s as u32 });
            let d = *tables
                .dims
                .get(&info.space)
                .ok_or_else(|| refuse("written_basis", &ctx, format!("space {} without dimension", info.space)))?;
            open.push(lab);
            dims_of.insert(lab, d);
        }
    }
    let group_n: BTreeMap<String, usize> = proj.groups.iter().map(|g| (g.name.clone(), g.n)).collect();
    let mut out = VerifyOutcome::default();
    let embs = proj.embeddings();
    let elements = elements_with_plant(&basis, plant_drop_sign, &ctx)?;
    // the written elements in every embedding
    let mut vals: Vec<Vec<Arr>> = Vec::new();
    for (e, emb) in embs.iter().enumerate() {
        let mut per = Vec::new();
        for expr in &elements {
            let mut acc: Option<Arr> = None;
            for t in expr {
                let mut list = Vec::new();
                for f in &t.factors {
                    let n = *group_n
                        .get(&f.group)
                        .ok_or_else(|| refuse("written_basis", &ctx, format!("group {} not in the class", f.group)))?;
                    let arr = match f.head.as_str() {
                        "T" => tables.port_t[e][&f.group].clone(),
                        "epsf" => tables.port_eps[&f.group].clone(),
                        "delta" => {
                            let d = f
                                .args
                                .iter()
                                .find_map(|a| dims_of.get(&label_of(a)).copied())
                                .unwrap_or(n);
                            identity(d)
                        }
                        other => return Err(refuse("written_basis", &ctx, format!("head {other}"))),
                    };
                    list.push((arr, f.args.iter().map(label_of).collect()));
                }
                let mut a = contract(field, list, &open).map_err(|d| refuse("written_basis", &ctx, d))?;
                let c = qi_image(field, &t.coef, emb.conj_i).map_err(|r| refuse("written_basis", &ctx, r.context))?;
                a.data.iter_mut().for_each(|x| *x = field.mul(*x, c));
                acc = Some(match acc {
                    None => a,
                    Some(mut b) => {
                        for (x, y) in b.data.iter_mut().zip(&a.data) {
                            *x = field.add(*x, *y);
                        }
                        b
                    }
                });
            }
            per.push(acc.unwrap_or_else(|| Arr::scalar(1)));
        }
        out.elements = per.len();
        vals.push(per);
    }
    // the Gram matrix against the written one
    for (e, emb) in embs.iter().enumerate() {
        let ce = embs
            .iter()
            .position(|x| x.conj_i != emb.conj_i && x.flip_s3 == emb.flip_s3)
            .expect("conjugate");
        for (j, bj) in vals[ce].iter().enumerate() {
            for (k, bk) in vals[e].iter().enumerate() {
                let g = bj.data.iter().zip(&bk.data).fold(0u64, |acc, (x, y)| field.add(acc, field.mul(*x, *y)));
                let w = qi_image(field, &basis.gram[j][k], emb.conj_i).map_err(|r| refuse("written_gram", &ctx, r.context))?;
                if g != w {
                    return Err(refuse(
                        "written_gram",
                        &ctx,
                        format!("<B_{j}*, B_{k}> of the written expressions is not the written {} (embedding {e})", basis.gram[j][k]),
                    ));
                }
            }
        }
    }
    // the residual of every coordinates line against its networks line (joined one to one by `check_join`)
    let bound: BTreeMap<String, i64> = m
        .block()
        .values
        .as_ref()
        .and_then(|v| v.get(&concrete))
        .map(|cv| cv.dimensions.iter().map(|(s, n)| (s.clone(), *n as i64)).collect())
        .unwrap_or_default();
    for cl in coords {
        if cl.coordinates.iter().any(|c| c.flavour.is_some()) {
            return Err(refuse(
                "written_flavour",
                &cl.graph,
                "coordinates with flavour factors: read back by the numeric flavour check (verify_flavour)",
            ));
        }
        let n = by
            .get(&(cl.graph.as_str(), &cl.labels))
            .ok_or_else(|| refuse("written_join", &cl.graph, format!("no networks line for {:?}", cl.labels)))?;
        if n.network.sha256 != cl.network_sha256 {
            return Err(refuse("written_join", &cl.graph, "network sha256 differs"));
        }
        for (e, emb) in embs.iter().enumerate() {
            let mut c = Arr::zeros(&open.iter().map(|l| dims_of[l]).collect::<Vec<_>>());
            for t in &n.network.terms {
                if !t.params.is_empty() {
                    return Err(refuse("written_residual", &cl.graph, "a term with parameters"));
                }
                let mut coef = qi_image(field, &t.coef, emb.conj_i).map_err(|r| refuse("written_residual", &cl.graph, r.context))?;
                coef = field.mul(coef, t.dims_number % field.p());
                for (s, k) in &t.dims_symbols {
                    let v = bound
                        .get(s)
                        .ok_or_else(|| refuse("written_residual", &cl.graph, format!("unbound symbol {s}")))?;
                    coef = field.mul(coef, field.pow(field.int(*v), u64::from(*k)));
                }
                let mut list = Vec::new();
                for f in &t.factors {
                    let arr = if f.head == "delta" {
                        let space = f.space.as_ref().expect("a delta has its space");
                        identity(*tables.dims.get(space).ok_or_else(|| refuse("written_residual", &cl.graph, space.clone()))?)
                    } else {
                        tables.declared[e]
                            .get(&f.head)
                            .cloned()
                            .ok_or_else(|| refuse("written_residual", &cl.graph, format!("{} has no values", f.head)))?
                    };
                    list.push((arr, f.args.iter().map(label_of).collect()));
                }
                let a = contract(field, list, &open).map_err(|d| refuse("written_residual", &cl.graph, d))?;
                for (x, y) in c.data.iter_mut().zip(&a.data) {
                    *x = field.add(*x, field.mul(coef, *y));
                }
            }
            for co in &cl.coordinates {
                if !co.dimension_factor.is_empty() {
                    return Err(refuse("written_residual", &cl.graph, "an unbound dimension factor"));
                }
                if co.j >= vals[e].len() {
                    return Err(refuse("written_index", &cl.graph, format!("a coordinate on element {} of a basis of {}", co.j, vals[e].len())));
                }
                let x = qi_image(field, &co.value, emb.conj_i).map_err(|r| refuse("written_residual", &cl.graph, r.context))?;
                for (r, b) in c.data.iter_mut().zip(&vals[e][co.j].data) {
                    *r = field.sub(*r, field.mul(x, *b));
                }
            }
            if let Some(k) = c.data.iter().position(|x| *x != 0) {
                return Err(NetRefusal {
                    name: "written_residual".into(),
                    graph: cl.graph.clone(),
                    labels: Some(cl.labels.clone()),
                    detail: format!("C - sum_j c_j B_j is not zero at component {k} (prime {}, embedding {e})", field.p()),
                });
            }
            out.evaluations += c.data.len() as u64;
        }
        out.lines += 1;
    }
    if out.lines == 0 || out.evaluations == 0 {
        return Err(refuse("written_empty", &ctx, format!("{} lines, {} evaluations", out.lines, out.evaluations)));
    }
    Ok(out)
}

/// What the numeric flavour check read and found in one class ([`verify_flavour`]).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct FlavourCheck {
    /// Coordinates lines (decorations) checked.
    pub lines: u64,
    /// Network terms checked, each through the walk.
    pub terms: u64,
    /// Terms whose walked flavour factor differs from the component contraction of their generation factors.
    pub term_mismatches: u64,
    /// Lines whose written coordinates differ from the component contraction of the written network.
    pub line_mismatches: u64,
    /// Components x embeddings x fields evaluated (terms and lines).
    pub evaluations: u64,
    /// The primes of the check's fields ([`check_fields`]).
    pub primes: Vec<u64>,
    /// sha256 (hex) of the canonical JSON bytes of the numeric concrete model (its dimensions and tables).
    pub tables_sha256: String,
    /// The first mismatch, described.
    pub first_mismatch: Option<String>,
}

impl FlavourCheck {
    /// Every mismatch, terms and lines.
    pub fn mismatches(&self) -> u64 {
        self.term_mismatches + self.line_mismatches
    }
}

/// The explicit term of a written `networks.jsonl` term (a term with parameters is refused).
pub fn explicit_of(t: &super::formats::NetTerm, graph: &str) -> Result<crate::index_model::ExplicitTerm, NetRefusal> {
    use crate::index_model::{DimFactor, ExplicitFactor, ExplicitTerm, Head};
    if !t.params.is_empty() {
        return Err(refuse("written_residual", graph, "a term with parameters"));
    }
    Ok(ExplicitTerm {
        coef: t.coef.clone(),
        params: Default::default(),
        dims: DimFactor {
            number: t.dims_number,
            symbols: t.dims_symbols.clone(),
        },
        factors: t
            .factors
            .iter()
            .map(|f| ExplicitFactor {
                head: match (&f.space, f.head.as_str()) {
                    (Some(s), "delta") => Head::Delta(s.clone()),
                    _ => Head::Tensor(f.head.clone()),
                },
                args: f.args.iter().map(label_of).collect(),
            })
            .collect(),
    })
}

/// The model of the numeric flavour check (the N = 3 tables live in a SEPARATE file bound by digest, never in the
/// model): the production model's text with the value set of the file installed IN MEMORY under the file's name. The
/// file is a JSON object with exactly the keys `name` (the concrete model's name) and `values` (a value set as under
/// `index_model.values`); its bytes must have the sha256 `sha256` (refused `flavour_values_digest`); a name the model
/// already has, or a file that is not that object, is refused `flavour_values`. Returns the check's model and the
/// set's name; the written files are read in the form of the production model and checked with this one
/// (`verify_flavour`).
pub fn model_with_values(model_text: &str, values_bytes: &[u8], sha256: &str) -> Result<(NetModel, String), NetRefusal> {
    let have = crate::group_graphs::sha256_hex(values_bytes);
    if have != sha256 {
        return Err(refuse("flavour_values_digest", "-", format!("the values file has sha256 {have}, {sha256} was given")));
    }
    let side: serde_json::Value =
        serde_json::from_slice(values_bytes).map_err(|e| refuse("flavour_values", "-", format!("not JSON: {e}")))?;
    let o = side
        .as_object()
        .filter(|o| o.len() == 2 && o.contains_key("name") && o.contains_key("values"))
        .ok_or_else(|| refuse("flavour_values", "-", "not an object with exactly the keys name and values"))?;
    let name = o["name"]
        .as_str()
        .filter(|n| !n.is_empty())
        .ok_or_else(|| refuse("flavour_values", "-", "name: not a non-empty string"))?
        .to_owned();
    let mut model: serde_json::Value =
        serde_json::from_str(model_text).map_err(|e| refuse("flavour_values", "-", format!("the model: {e}")))?;
    let block = model
        .pointer_mut(crate::index_model::BLOCK_POINTER)
        .and_then(serde_json::Value::as_object_mut)
        .ok_or_else(|| refuse("flavour_values", "-", "the model has no index-model block"))?;
    let values = block
        .entry("values")
        .or_insert_with(|| serde_json::json!({}))
        .as_object_mut()
        .ok_or_else(|| refuse("flavour_values", "-", "the model's values are not an object"))?;
    if values.contains_key(&name) {
        return Err(refuse("flavour_values", "-", format!("the model already has a value set {name} (never replaced)")));
    }
    values.insert(name.clone(), o["values"].clone());
    let text = serde_json::to_string(&model).map_err(|e| refuse("flavour_values", "-", e.to_string()))?;
    // The installed set is left out of the over-complete check BY VALUE only: in it the flavour traces that keep a
    // rule's rows apart (writer::flavour_rows) are numbers, so those rows are proportional there; every other check
    // runs on it, and the production model's own sets keep the whole check (`NetModel::from_text`)
    Ok((NetModel::from_text_excluding(&text, &std::collections::BTreeSet::from([name.clone()]))?, name))
}

/// THE NUMERIC FLAVOUR CHECK: a class of a model with a flavour group, its WRITTEN files, checked at a numeric
/// generation dimension. The concrete model `numeric` holds the class's gauge tables, a value of every flavour
/// dimension symbol and exact tables of every Yukawa tensor (e.g. `N_g = 3` and random entries); everything is
/// evaluated in both embeddings of `i` of each of [`check_fields`], at EVERY component. Two comparisons, both counted
/// (a mismatch is counted, not refused, so that a run reports them all):
/// - per TERM of every written network: the walk of production (`networks::flavour`, the code under check) gives the
///   term's flavour factor `F`; the term's generation factors (letters and generation deltas) contracted with the
///   tables over the class's generation labels (the existing numeric path, `contract`), times the values of the
///   powers of the flavour symbols in the written dimension factor, must equal `F` evaluated by
///   `flavour_words::Alphabet::evaluate` on the same tables;
/// - per LINE: `C_d = sum_(j, flavour) c_(j, flavour) B_j (x) F` at every component of ALL the class's open labels,
///   `C_d` the written network contracted with the tables (generation deltas `identity(N)`, closed loops as written)
///   and `F` the written flavour text read by `FlavourFactor::parse` (independent of the walk).
///
/// `plant_drop_sign` (tests of the check only): the sign of written element `j` flipped, as in [`verify_class`].
///
/// Refusals by name (not counted: the check cannot run): `written_flavour` (not a flavoured class, another basis under
/// the numeric model, a value or a dimension missing), `check_primes_disagree` (a term or a line zero in one field and
/// not in another), `plant` (a planted element the class does not have), the walk's and the reading's own.
pub fn verify_flavour(
    m: &NetModel,
    line: &ClassBasisLine,
    nets: &[NetworksLine],
    coords: &[CoordinatesLine],
    numeric: &str,
    plant_drop_sign: Option<usize>,
) -> Result<FlavourCheck, NetRefusal> {
    let class = line.class.as_str();
    let ctx = format!("class {class}");
    if line.basis.is_none() {
        return Err(refuse("written_basis", &ctx, "no basis"));
    }
    let proj = ClassProjector::new(m, class, &line.legs, numeric)?;
    if proj.flavour.is_none() {
        return Err(refuse("written_flavour", &ctx, "the model has no flavour group"));
    }
    let by = check_join(line, nets, coords)?;
    let mut out = FlavourCheck {
        lines: coords.len() as u64,
        terms: nets.iter().map(|n| n.network.terms.len() as u64).sum(),
        tables_sha256: values_sha256(m, numeric, &ctx)?,
        ..Default::default()
    };
    // what each field finds: the mismatched terms and lines, described
    let mut found: Option<[BTreeMap<String, String>; 2]> = None;
    for field in check_fields(coords, &ctx)? {
        let mut at = Components::new(m, &proj, line, numeric, &field, plant_drop_sign)?;
        let here = [
            term_mismatches(m, &proj, &at, nets, &mut out.evaluations)?,
            line_mismatches(&mut at, &by, coords, &mut out.evaluations)?,
        ];
        out.primes.push(field.p());
        match &found {
            None => found = Some(here),
            Some(first) => agree(first.iter().flat_map(|x| x.keys()), here.iter().flat_map(|x| x.keys()), &ctx)?,
        }
    }
    let [terms, lines] = found.expect("at least one field");
    out.term_mismatches = terms.len() as u64;
    out.line_mismatches = lines.len() as u64;
    out.first_mismatch = terms.values().chain(lines.values()).next().cloned();
    if out.lines == 0 || out.evaluations == 0 {
        return Err(refuse(
            "written_empty",
            &ctx,
            format!("{} lines, {} terms, {} evaluations", out.lines, out.terms, out.evaluations),
        ));
    }
    Ok(out)
}

/// sha256 (hex) of the canonical JSON bytes of the concrete model `numeric` (its dimensions and tables).
pub fn values_sha256(m: &NetModel, numeric: &str, ctx: &str) -> Result<String, NetRefusal> {
    let raw = m
        .value
        .pointer(crate::index_model::BLOCK_POINTER)
        .and_then(|b| b.get("values"))
        .and_then(|v| v.get(numeric))
        .ok_or_else(|| refuse("written_flavour", ctx, format!("no concrete model {numeric}")))?;
    Ok(crate::group_graphs::sha256_hex(&crate::index_model::canonical_json_bytes(raw)))
}

/// Two fields of a check must find the same mismatches: a difference is refused `check_primes_disagree`.
pub fn agree<'a>(
    first: impl Iterator<Item = &'a String>,
    other: impl Iterator<Item = &'a String>,
    ctx: &str,
) -> Result<(), NetRefusal> {
    let first: std::collections::BTreeSet<_> = first.collect();
    let other: std::collections::BTreeSet<_> = other.collect();
    match first.symmetric_difference(&other).next() {
        None => Ok(()),
        Some(x) => Err(refuse("check_primes_disagree", ctx, format!("{x}: zero in one field of the check, not in another"))),
    }
}

/// Per written term whose walked flavour factor is not the component contraction of its generation factors: where, and
/// what the walk wrote.
fn term_mismatches(
    m: &NetModel,
    proj: &ClassProjector<'_>,
    at: &Components<'_>,
    nets: &[NetworksLine],
    evaluations: &mut u64,
) -> Result<BTreeMap<String, String>, NetRefusal> {
    let fc = proj.flavour.as_ref().expect("a flavoured class");
    let (open, _) = at.flavour_open();
    let field = at.field();
    let mut out = BTreeMap::new();
    for n in nets {
        for (ti, t) in n.network.terms.iter().enumerate() {
            let split = fc.split(m, &explicit_of(t, &n.graph)?, &n.graph)?;
            let generation = |f: &&super::formats::NetFactor| match (&f.space, f.head.as_str()) {
                (Some(s), "delta") => fc.alphabet.spaces.contains_key(s),
                _ => fc.alphabet.tensors.contains_key(&f.head),
            };
            let coef = at.power(&t.dims_symbols, |s| fc.symbols.contains(s), &n.graph)?;
            for e in 0..at.embeddings() {
                let list = t
                    .factors
                    .iter()
                    .filter(generation)
                    .map(|f| Ok((at.factor(e, f.space.as_deref(), &f.head, &n.graph)?, f.args.iter().map(label_of).collect())))
                    .collect::<Result<Vec<_>, NetRefusal>>()?;
                let a = contract(field, list, &open).map_err(|d| refuse("written_residual", &n.graph, d))?;
                let want = at.flavour_value(e, &split.flavour, &n.graph)?;
                *evaluations += a.data.len() as u64;
                if a.data.len() != want.data.len() || a.data.iter().zip(&want.data).any(|(x, y)| field.mul(coef, *x) != *y) {
                    let place = format!("graph {} {:?} term {ti}", n.graph, n.labels);
                    out.insert(place.clone(), format!("{place}: the walk wrote {}", split.flavour));
                }
            }
        }
    }
    Ok(out)
}

/// Per coordinates line that is not its written network at every component: where, and the first such component.
fn line_mismatches(
    at: &mut Components<'_>,
    by: &BTreeMap<(&str, &Monomial), &NetworksLine>,
    coords: &[CoordinatesLine],
    evaluations: &mut u64,
) -> Result<BTreeMap<String, String>, NetRefusal> {
    let field = at.field().clone();
    let mut out = BTreeMap::new();
    for cl in coords {
        let n = by
            .get(&(cl.graph.as_str(), &cl.labels))
            .ok_or_else(|| refuse("written_join", &cl.graph, format!("no networks line for {:?}", cl.labels)))?;
        for e in 0..at.embeddings() {
            let mut c = at.network(e, &n.network.terms, &cl.graph)?;
            for co in &cl.coordinates {
                if !co.dimension_factor.is_empty() {
                    return Err(refuse("written_flavour", &cl.graph, "an unbound dimension factor"));
                }
                let b = at.invariant(e, co.j, co.flavour.as_deref(), &cl.graph)?;
                let x = at.number(e, &co.value, &cl.graph)?;
                at.add(&mut c, field.neg(x), &b);
            }
            *evaluations += c.data.len() as u64;
            if let Some(k) = c.data.iter().position(|x| *x != 0) {
                let place = format!("graph {} {:?}", cl.graph, cl.labels);
                out.entry(place.clone()).or_insert_with(|| {
                    format!(
                        "{place}: C - sum c B (x) F is not zero at component {k} of {:?} (prime {}, embedding {e})",
                        at.shape(),
                        field.p()
                    )
                });
            }
        }
    }
    Ok(out)
}
