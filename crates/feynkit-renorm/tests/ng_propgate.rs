//! Hand tests, controls and plants of `m13_ng::propagators`.
//!
//! - Every plant is refused by its EXACT name, no earlier check refusing first ([`assert_refused`]).
//! - Every plant's raw UNARMED run (the same input through the same loading steps, the gate stubbed to "pass" in this
//!   test-only code) is written to `$PROPGATE_EVIDENCE/plants/<id>/unarmed.txt`, the armed run to `armed.txt`; nothing
//!   is written when that variable is not set.
//! - Models, entries and plants are written in this file; the entries reach the gate as texts, past FeynKit's load check
//!   ([`PropagatorInputs::from_texts`], route T of [`plant`]). No test of this repository runs the gate on the model file
//!   of a run (route F: an edited file through `NetModel::from_text`).

use feynkit_renorm::exact::{PrimeField, decision_fields};
use feynkit_renorm::fingerprint::Fingerprinter;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::m13_ng::propagators::{self as pg, Kinematics, PropagatorInputs, Sp};
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::spec::Model;

// ======================================================================================= A1: the evaluator, the inputs

const MODEL_SHA256: &str = "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae";

const PORT: &str = "sm_one_family";

/// The imaginary unit as FeynKit's texts write it (built from its code point: no escape in this file).
fn iu() -> String {
    char::from_u32(0x1D456).expect("a char").to_string()
}

fn load(text: &str) -> Result<(NetModel, PropagatorInputs), String> {
    let m = NetModel::from_text(text).map_err(|e| format!("NetModel::from_text refused: [{}] {}", e.name, e.detail))?;
    let inputs = PropagatorInputs::from_model(&m).map_err(|e| format!("PropagatorInputs::from_model refused: [{}] {}", e.name, e.detail))?;
    Ok((m, inputs))
}

fn hand_fp(dim: usize) -> Fingerprinter<'static> {
    let spec: &'static Model = Box::leak(Box::new(Model::builtin(PORT).expect("port")));
    Fingerprinter::new(spec, decision_fields()[0].field.clone(), dim).expect("fp").with_seed(1).expect("seed")
}

fn kk(f: &PrimeField, metric: &[u64], k: &[u64], mask: Option<&[u64]>) -> u64 {
    let mut s = 0;
    for mu in 0..k.len() {
        let m = mask.map_or(1, |m| m[mu]);
        s = f.add(s, f.mul(m, f.mul(metric[mu], f.mul(k[mu], k[mu]))));
    }
    s
}

#[test]
fn a1_evaluator_hand_values() {
    let no_param = |n: &str| -> Result<u64, String> { Err(format!("no parameter {n}")) };
    for dim in [4usize, 6, 8] {
        let fp = hand_fp(dim);
        let rep = fp.representation();
        let f = rep.field();
        let k: Vec<u64> = (0..dim).map(|mu| 3 + 2 * mu as u64).collect();
        let kin = Kinematics { rep, k: k.clone(), param: &no_param };
        let k2 = kk(f, rep.metric(), &k, None);
        let ds = rep.spinor_dim();
        let parse = |t: &str| pg::parse_ufo(t).expect("parses");
        // Metric(idx(1,2),idx(1,1)) = g^{mu nu}
        let m = pg::numerator_matrix(&parse("Metric(idx(1,2),idx(1,1))"), &kin, Some(Sp::L), Some(Sp::L)).expect("metric");
        assert_eq!(m.len(), dim);
        for (a, row) in m.iter().enumerate() {
            for (b, x) in row.iter().enumerate() {
                assert_eq!(*x, if a == b { rep.metric()[a] } else { 0 }, "metric D = {dim}");
            }
        }
        // kslash kslash = k^2 1 (Clifford, the metric weights)
        let m = pg::numerator_matrix(&parse("PSlash(idx(1,2),dummy(1))*PSlash(dummy(1),idx(1,1))"), &kin, Some(Sp::S), Some(Sp::S)).expect("kslash^2");
        assert_eq!(m.len(), ds);
        for (a, row) in m.iter().enumerate() {
            for (b, x) in row.iter().enumerate() {
                assert_eq!(*x, if a == b { k2 } else { 0 }, "kslash^2 D = {dim}");
            }
        }
        // gamma_mu gamma^mu = D 1 (a summed Lorentz label weighted by g_{mu mu})
        let m = pg::numerator_matrix(&parse("Gamma(dummy(1),idx(1,2),dummy(2))*Gamma(dummy(1),dummy(2),idx(1,1))"), &kin, Some(Sp::S), Some(Sp::S)).expect("gamma.gamma");
        assert_eq!(m.len(), ds);
        for (a, row) in m.iter().enumerate() {
            for (b, x) in row.iter().enumerate() {
                assert_eq!(*x, if a == b { dim as u64 } else { 0 }, "gamma.gamma D = {dim}");
            }
        }
        // the trace of the barred metric is 4, of the full metric D
        let m = pg::numerator_matrix(&parse("Metric(Bar(dummy(1)),Bar(dummy(1)))"), &kin, None, None).expect("bar trace");
        assert_eq!(m, vec![vec![4]], "bar trace D = {dim}");
        let m = pg::numerator_matrix(&parse("Metric(dummy(1),dummy(1))"), &kin, None, None).expect("trace");
        assert_eq!(m, vec![vec![dim as u64]], "trace D = {dim}");
        // a scalar numerator with the imaginary unit: i * i = -1
        let m = pg::numerator_matrix(&parse(&format!("(1)*1{}", iu())), &kin, None, None).expect("i");
        assert_eq!(f.mul(m[0][0], m[0][0]), f.neg(1), "i^2 D = {dim}");
        // FeynKit's denominator P(idx(1,1))^2 is k^2; P(Bar(x))^2 the barred square
        assert_eq!(pg::scalar_value(parse("((P(idx(1,1)))^2)").as_view(), &kin).expect("P^2"), k2);
        let bar = rep.bar();
        assert_eq!(pg::scalar_value(parse("P(Bar(dummy(1)))^2").as_view(), &kin).expect("Pbar^2"), kk(f, rep.metric(), &k, Some(bar.as_slice())));
        assert_eq!(pg::scalar_value(parse("P(dummy(1))^(-2)").as_view(), &kin).expect("1/P^2"), f.inv(k2).expect("k^2 != 0"));
        // refusals of the vocabulary: a foreign head, idx(1,3), a label three times, a wrong space
        let bad = |t: &str, r: Option<Sp>, c: Option<Sp>| pg::numerator_matrix(&parse(t), &kin, r, c).expect_err(t);
        assert!(bad("Foo(idx(1,2),idx(1,1))", Some(Sp::L), Some(Sp::L)).contains("vocabulary"));
        assert!(bad("Metric(idx(1,3),idx(1,1))", Some(Sp::L), Some(Sp::L)).contains("idx(1,1) or idx(1,2)"));
        assert!(bad("Metric(idx(1,2),dummy(1))*Metric(dummy(1),dummy(1))*P(idx(1,1))", Some(Sp::L), Some(Sp::L)).contains("dummy(1) 3 times"));
        assert!(bad("PSlash(idx(1,2),idx(1,1))", Some(Sp::L), Some(Sp::L)).contains("idx(1,"));
        assert!(bad("Metric(idx(1,2),idx(1,1))", None, None).contains("idx(1,"));
    }
}

// ============================================================================ A2: FeynKit's lookup, coverage both ways

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::Write as _;
use std::os::unix::fs::{DirBuilderExt, OpenOptionsExt};
use std::path::PathBuf;

use feynkit_renorm::brst::Brst;
use feynkit_renorm::fields::FieldKind;
use feynkit_renorm::functional::LocalFunctional;
use feynkit_renorm::m13_ng::propagators::{ORDER, PropagatorReport};
use feynkit_renorm::m13_ng::values::ValueOptions;
use symbolica::atom::Atom;

/// Write `<evidence>/<kind>/<id>/<file>` (mode 600, directories 700); nothing without `PROPGATE_EVIDENCE`.
fn evidence(kind: &str, id: &str, file: &str, text: &str) {
    let Ok(dir) = std::env::var("PROPGATE_EVIDENCE") else {
        return;
    };
    let d: PathBuf = [dir.as_str(), kind, id].iter().collect();
    std::fs::DirBuilder::new().recursive(true).mode(0o700).create(&d).expect("evidence directory");
    let mut f = std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .mode(0o600)
        .open(d.join(file))
        .expect("evidence file");
    f.write_all(text.as_bytes()).expect("evidence write");
}

fn now() -> String {
    // the test's own clock line (the unit's log carries date -u stamps)
    format!("{:?}", std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).expect("clock"))
}

/// The first failure is `expect`, and no failure of an earlier name exists.
fn assert_refused(report: &PropagatorReport, expect: &str) {
    let first = report.first_failure().err().map(|r| r.name);
    assert_eq!(first.as_deref(), Some(expect), "failures: {:#?}", report.failures);
    let at = ORDER.iter().position(|n| *n == expect).expect("a name of ORDER");
    for l in &report.failures {
        let n = l.split(':').next().unwrap_or("");
        let p = ORDER.iter().position(|x| *x == n).unwrap_or_else(|| panic!("a failure outside ORDER: {l}"));
        assert!(p >= at, "an earlier check refuses: {l}");
    }
}

fn report_text(r: &PropagatorReport) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "first failure: {:?}", r.first_failure().err().map(|x| x.name));
    let _ = writeln!(s, "dims {:?} seeds {:?} samples {} fields {}", r.dims, r.seeds, r.samples, r.fields);
    let _ = writeln!(s, "values {} on_shell {} digest {}", r.values, r.on_shell, r.digest);
    let _ = writeln!(s, "gauge: {}", r.gauge);
    let _ = writeln!(s, "statement: {}", r.statement);
    let _ = writeln!(s, "V: {:?}", r.vertex_fields);
    let _ = writeln!(s, "kept pairs: {:?}", r.kept_pairs);
    for c in &r.components {
        let _ = writeln!(s, "component: {c}");
    }
    for l in &r.lookup {
        let _ = writeln!(s, "lookup: {l}");
    }
    for f in &r.failures {
        let _ = writeln!(s, "FAILURE {f}");
    }
    for n in &r.notes {
        let _ = writeln!(s, "note: {n}");
    }
    s
}

/// A plant on the port `spec` with `s0` and `v`: route F (`f_text`, loaded) if it loads, else route T (`t_inputs`).
/// The unarmed run: the same loading steps, the gate stubbed to pass. Returns the armed report.
#[allow(clippy::too_many_arguments)]
fn plant(
    id: &str,
    what: &str,
    expect: &str,
    spec: &Model,
    s0: &LocalFunctional,
    v: &BTreeSet<String>,
    f_text: Option<String>,
    t_inputs: Option<Box<dyn FnOnce() -> PropagatorInputs>>,
    opts: &ValueOptions,
) -> PropagatorReport {
    let mut unarmed = String::new();
    let _ = writeln!(unarmed, "plant {id}: {what}");
    let _ = writeln!(unarmed, "expected refusal (armed): {expect}");
    let _ = writeln!(unarmed, "clock (unix, test process): {}", now());
    let mut inputs = None;
    let mut route = "";
    if let Some(text) = f_text {
        let _ = writeln!(unarmed, "route F: the edited run model, sha256 {}", sha256_hex(text.as_bytes()));
        match load(&text) {
            Ok((m, i)) => {
                let _ = writeln!(unarmed, "load: NetModel::from_text ok (FeynKit model {}), PropagatorInputs::from_model ok", m.model.name());
                inputs = Some(i);
                route = "F";
            }
            Err(e) => {
                let _ = writeln!(unarmed, "load: {e}");
            }
        }
    }
    if inputs.is_none()
        && let Some(t) = t_inputs
    {
        let _ = writeln!(unarmed, "route T: the entries as texts past the load check (PropagatorInputs::with_texts / from_texts)");
        inputs = Some(t());
        route = "T";
    }
    let inputs = inputs.unwrap_or_else(|| {
        let _ = writeln!(unarmed, "NO ROUTE reaches the gate");
        evidence("plants", id, "unarmed.txt", &unarmed);
        panic!("plant {id}: no route reaches the gate:\n{unarmed}")
    });
    let _ = writeln!(unarmed, "inputs: {} entries, {} particles", inputs.entries.len(), inputs.particles.len());
    for e in &inputs.entries {
        let _ = writeln!(unarmed, "entry {} {}: numerator {} | denominator {}", e.index, e.name, e.numerator, e.denominator);
    }
    for p in &inputs.particles {
        let _ = writeln!(unarmed, "particle {} (anti {}, field {:?}): M^2 {}; FeynKit lookup {:?}", p.name, p.antiname, p.field, p.mass_squared, p.feynkit);
    }
    let _ = writeln!(unarmed, "gate: STUBBED to pass (test-only; m13_ng::propagators::check not called)");
    let _ = writeln!(unarmed, "outcome (unarmed): PASS, route {route}");
    evidence("plants", id, "unarmed.txt", &unarmed);
    let report = pg::check(spec, s0, &inputs, v, opts).unwrap_or_else(|e| panic!("plant {id}: check refused as a whole: {e}"));
    let armed = format!("plant {id}: {what}\nroute {route}\nexpected: {expect}\n{}", report_text(&report));
    evidence("plants", id, "armed.txt", &armed);
    assert_refused(&report, expect);
    report
}

// ============================================================================= A3: the components, the inverse, G6-G10

use std::collections::BTreeMap;

use feynkit_renorm::functional::{Density, Occurrence, fresh};

#[test]
fn a3_inverse_by_hand() {
    let f = &decision_fields()[0].field;
    let m = vec![vec![1, 2], vec![3, 4]];
    let inv = pg::inverse(f, &m).expect("invertible");
    let product: Vec<Vec<u64>> =
        m.iter().map(|row| (0..2).map(|j| row.iter().zip(&inv).fold(0, |s, (x, r)| f.add(s, f.mul(*x, r[j])))).collect()).collect();
    assert_eq!(product, vec![vec![1, 0], vec![0, 1]]);
    assert_eq!(pg::inverse(f, &[vec![1, 2], vec![2, 4]]).expect_err("singular"), 1);
    assert_eq!(pg::inverse(f, &[vec![0, 0], vec![0, 0]]).expect_err("zero"), 0);
}

const REGULARISATION: &str = r#"
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
[regularisation]
scheme = "BMHV"
sterile_partners = true
fermion_kinetic = "d_dimensional"
gauge_vertex = "barred_physical"
bosonic = "d_dimensional"
"#;

const TWO_U1: &str = r#"
name = "two_u1"
generations = 1
[gauge]
B = { group = "U(1)", coupling = "gp" }
X = { group = "U(1)", coupling = "gx" }
[fermions]
E = { chirality = "R", B = "-1", X = "1" }
[scalars]
S = { complex = true, B = "1", X = "-1" }
[parameters]
m2 = {}
[[potential]]
coupling = "m2"
bilinears = [["S", "S"]]
"#;

const MIX_U1: &str = r#"
name = "mix_u1"
generations = 1
[gauge]
A = { group = "U(1)", coupling = "ga" }
[fermions]
E = { chirality = "R", A = "1" }
[scalars]
S1 = { complex = true, A = "1" }
S2 = { complex = true, A = "1" }
[parameters]
m2 = {}
m3 = {}
mu = {}
[[potential]]
coupling = "m2"
bilinears = [["S1", "S1"]]
[[potential]]
coupling = "m3"
bilinears = [["S2", "S2"]]
[[potential]]
coupling = "mu"
bilinears = [["S1", "S2"]]
[[potential]]
coupling = "mu"
bilinears = [["S2", "S1"]]
"#;

/// Honest-form entries for a test port model (route T): one entry per unbarred field of a pair (Feynman gauge),
/// its partner reading it reversed; `mass` gives a field's `M^2` text (`"0"`: massless).
fn generic_inputs(spec: &Model, mass: &dyn Fn(&str) -> String, params: &[&str]) -> PropagatorInputs {
    let table = spec.fields();
    let i = iu();
    let mut particles = Vec::new();
    let mut rows: Vec<(String, String, String, String)> = Vec::new();
    for info in table.iter() {
        if matches!(info.kind, FieldKind::FermionBar | FieldKind::Antighost | FieldKind::ScalarConj) {
            continue;
        }
        let Some(partner) = pg::partner(table, &info.name) else { continue };
        let x = info.name.clone();
        let anti = if partner == x { x.clone() } else { format!("{x}~") };
        let m = mass(&x);
        let m_atom = pg::parse_ufo(&m).expect("mass");
        particles.push(pg::ParticleRow::new(&x, &anti, &x, m_atom.clone()));
        if partner != x {
            particles.push(pg::ParticleRow::new(&anti, &x, &partner, m_atom));
        }
        let num = match info.kind {
            FieldKind::Gauge => format!("(-1)*1{i}*Metric(idx(1,2),idx(1,1))"),
            FieldKind::Fermion => format!("(1)*1{i}*PSlash(idx(1,2),idx(1,1))"),
            _ => format!("(1)*1{i}"),
        };
        let den = if m == "0" { "P(idx(1,1))^2".to_owned() } else { format!("(-1)*{m}+P(idx(1,1))^2") };
        rows.push((format!("{x}_prop"), x.clone(), num, den));
    }
    let r: Vec<(&str, &str, &str, &str)> = rows.iter().map(|(a, b, c, d)| (a.as_str(), b.as_str(), c.as_str(), d.as_str())).collect();
    PropagatorInputs::from_texts(&r, particles, params.iter().map(|s| (*s).to_owned()).collect()).expect("texts")
}

fn toml_model(text: &str) -> Model {
    Model::from_toml(&format!("{text}{REGULARISATION}")).expect("a test port model")
}

fn s0_of(spec: &Model) -> LocalFunctional {
    Brst::new(spec).action().expect("S0").clone()
}

fn v_of(spec: &Model, s0: &LocalFunctional) -> BTreeSet<String> {
    pg::vertex_fields(spec.fields(), &pg::s0_vertex_classes(spec.fields(), s0).expect("classes"))
}

fn mass_of(table: &feynkit_renorm::fields::FieldTable, scalars: &[(&str, &str)]) -> impl Fn(&str) -> String {
    let m: BTreeMap<String, String> = scalars.iter().map(|(a, b)| ((*a).to_owned(), (*b).to_owned())).collect();
    let _ = table;
    move |x: &str| m.get(x).cloned().unwrap_or_else(|| "0".to_owned())
}

#[test]
fn control_two_u1_passes() {
    let spec = toml_model(TWO_U1);
    let s0 = s0_of(&spec);
    let v = v_of(&spec, &s0);
    let inputs = generic_inputs(&spec, &mass_of(spec.fields(), &[("S", "m2")]), &["m2"]);
    let r = pg::check(&spec, &s0, &inputs, &v, &ValueOptions::default()).expect("check");
    evidence("controls", "two_u1", "report.txt", &report_text(&r));
    assert!(r.failures.is_empty(), "{:#?}", r.failures);
}

#[test]
fn scalar_mass_mixing() {
    let spec = toml_model(MIX_U1);
    let s0 = s0_of(&spec);
    let v = v_of(&spec, &s0);
    let sp = spec.clone();
    let t: Box<dyn FnOnce() -> PropagatorInputs> =
        Box::new(move || generic_inputs(&sp, &mass_of(sp.fields(), &[("S1", "m2"), ("S2", "m3")]), &["m2", "m3", "mu"]));
    let r = plant("M1", "a U(1) model, two complex scalars of one charge with a mass mixing mu (S1^dag S2 + S2^dag S1), route T", pg::MIXING, &spec, &s0, &v, None, Some(t), &ValueOptions::default());
    assert!(r.failures.iter().any(|l| l.contains("S1") && l.contains("S2")), "{:?}", r.failures);
}

#[test]
fn mixing_induced_through_b() {
    let spec = toml_model(TWO_U1);
    let s0 = s0_of(&spec);
    let f = spec.fields();
    let mu = fresh(&f.field("X").expect("X").slots[0].space);
    let term = Density::monomial(f, Atom::num(1), vec![Occurrence::new("b_B", vec![]), Occurrence::new("X", vec![mu.clone()]).with_derivatives(vec![mu])])
        .expect("b_B d.X");
    let s0p = LocalFunctional::integrate(s0.density() + &term).expect("S0 + b_B d.X");
    let v = v_of(&spec, &s0p);
    let sp = spec.clone();
    let t: Box<dyn FnOnce() -> PropagatorInputs> = Box::new(move || generic_inputs(&sp, &mass_of(sp.fields(), &[("S", "m2")]), &["m2"]));
    let r = plant("M2", "two U(1) factors, one term b_B d.X added to S0 (no direct B X term), route T", pg::MIXING, &spec, &s0p, &v, None, Some(t), &ValueOptions::default());
    assert!(r.failures.iter().any(|l| l.contains("between B and X") || l.contains("between X and B")), "{:?}", r.failures);
}

// ================================================================================================= A4: the store route

#[test]
fn a4_statement_and_gauge_line() {
    let spec = Model::builtin(PORT).expect("port");
    assert_eq!(pg::NOT_COMPARED, "propagators: checked except on a port with a symbolic multiplicity (not run) and widths (not read); decided in four fixed public prime fields; a term crafted as a multiple of their product is not caught (M13-ng)");
    assert_eq!(pg::gauge_line(&spec), "gauge parameter xi = 1 (WriterOptions::feynman_gauge; declared by neither the file nor the store)");
    let s = pg::statement(MODEL_SHA256, "p32-run1", &pg::gauge_line(&spec));
    assert!(s.starts_with("propagators: compared with S0 (M13-ng propagator gate, m13_ng::propagators) on 829a8ed5"), "{s}");
}
