//! The restoring solve of `sm_ng` per power of `N_g` (`st_solve::graded`). Every refusal of the graded route is
//! planted here and asserted by name (the first refusal is the one returned, so no other check refused before it):
//! an unrestricted anomaly, an N4 obstruction with its witness, an N1-N3 obstruction, a non-hermitian restoring
//! column (on the certificate and on reconstructed coefficients), the power-dependent case (a column with one
//! trace admissible at `N_g^0`, not at `N_g^1`), a non-unique system, the two fields disagreeing, a failed
//! reconstruction after passed certificates, a failed verification, a multiplicity in an operator row, a breaking
//! power above the order, and a normalisation not imposed in full. The accepted case recovers the planted
//! coefficients exactly.
//!
//! All on `sm_ng` sampled at the order-1 step minimum, the order-1 bases of `sm_ng` (`Q` restricted to a few
//! columns per test, `N` complete for the witness words), the breaking `X = -sum c_alpha b Q_alpha` planted.

mod ng_fits_support;

use std::{cell::RefCell, collections::BTreeMap};

use feynkit_renorm::{
    bases::native::OrderBases,
    fingerprint::{Fingerprinter, Samples},
    functional::LocalFunctional,
    matching::{Basis, ClassData, Element, FunctionalData, MatchingError, OrderContext, poly_at},
    params::{GaussianRational, ParameterSpace, ParametricMatrix, Polynomial},
    readout::Readout,
    spec::Model,
    st_solve::{
        Condition, Mode, Normalisation, StError,
        graded::{ObstructionKind, check_real_coefficients},
        solve_restoring, standard_normalisation,
    },
};
use ng_fits_support::{scale, sm_ng, sum};
use symbolica::atom::Atom;

// ------------------------------------------------------------------------------ set-up

struct Setup {
    model: Model,
    q: Basis,
    n: Basis,
}

fn setup() -> Setup {
    let model = sm_ng(1);
    let bases = OrderBases::generate_at(&model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    Setup { model, q, n }
}

fn context<'m>(s: &'m Setup, columns: &[&Element]) -> OrderContext<'m> {
    let q = Basis::new(columns.iter().map(|e| (*e).clone()).collect()).unwrap();
    OrderContext::new(&s.model, 1, q, Some(s.n.clone()), None).unwrap()
}

fn traces(e: &Element) -> usize {
    e.flavour.as_ref().map_or(0, |s| s.traces.len())
}

fn trivial(e: &Element) -> bool {
    e.flavour
        .as_ref()
        .is_none_or(|s| s.traces.is_empty() && s.chains.iter().all(|(_, w, _)| w.is_empty()))
}

fn image(ctx: &OrderContext, e: &Element) -> LocalFunctional {
    ctx.image("b", &e.name, &e.functional).unwrap()
}

/// A class with a source and a non-abelian ghost (no normalisation condition selects it): a column with ONE trace
/// and a column with the trivial structure there, both with a non-zero `b` image (`alpha`, `alpha'`).
fn trace_pair(s: &Setup) -> (Element, Element) {
    let ctx = context(s, &[]);
    let ok = |e: &&Element| {
        let c = &e.classes[0];
        // a matter source (not the gauge source of the N3 vertex), a matter field, a non-abelian ghost
        c.iter().any(|f| f.starts_with("src_"))
            && c.iter().any(|f| f == "gh_G" || f == "gh_W")
            && !c
                .iter()
                .any(|f| ["G", "W", "B", "src_G", "src_W", "src_B"].contains(&f.as_str()))
            && c.len() == 3
            && !image(&ctx, e).is_zero()
    };
    for a in s.q.elements.iter().filter(|e| traces(e) == 1).filter(ok) {
        if let Some(b) =
            s.q.elements
                .iter()
                .filter(ok)
                .find(|b| b.classes[0] == a.classes[0] && trivial(b) && b.degree == a.degree)
        {
            eprintln!(
                "trace pair: {} [{}] and {} [{}] in the class {}",
                a.name,
                a.flavour.as_ref().unwrap(),
                b.name,
                b.flavour
                    .as_ref()
                    .map_or_else(|| "-".to_owned(), ToString::to_string),
                a.classes[0].join(" ")
            );
            return (a.clone(), b.clone());
        }
    }
    panic!("no trace pair");
}

/// The first support monomial of the coefficient of `e` with `N_g^k`: its exponents and its atom.
fn monomial(ctx: &OrderContext, e: &Element, k: i64) -> (Vec<i64>, Atom) {
    let (m, _) = ctx.space.multiplicity_axis().unwrap();
    let ex = ctx
        .support(&e.functional)
        .unwrap()
        .into_iter()
        .find(|x| x[m] == k)
        .expect("a monomial with that power of N_g");
    let p: Polynomial = [(ex.clone(), GaussianRational::real(1.into()))].into();
    (ex, ctx.space.expression(&p))
}

/// `X = -c b Q` (one part).
fn minus_image(ctx: &OrderContext, e: &Element, c: &Atom) -> LocalFunctional {
    scale(ctx.model, &image(ctx, e), &(Atom::num(-1) * c))
}

fn solve(
    ctx: &OrderContext,
    x: &LocalFunctional,
) -> Result<feynkit_renorm::st_solve::RestoringResult, StError> {
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(x.clone())).unwrap();
    solve_restoring(ctx, &data, None, None, 6)
}

fn refused(r: Result<feynkit_renorm::st_solve::RestoringResult, StError>, name: &str) -> StError {
    match r {
        Ok(_) => panic!("accepted; expected the refusal {name}"),
        Err(e) => {
            eprintln!("refusal: {e}");
            assert_eq!(e.refusal(), name, "{e}");
            e
        }
    }
}

// ------------------------------------------------------------------------------ planted data

#[derive(Clone)]
enum Plant {
    /// `parametric` shifted on the field `p` (one of the two of the decisions).
    FieldShift(u64),
    /// `parametric` shifted on these primes (the reconstruction's).
    PrimesShift(Vec<u64>),
    /// `parametric` scaled by a factor per prime `(p, factor)` (a reconstruction that does not stabilise).
    PrimesScale(Vec<(u64, u64)>),
    /// `values` shifted (the verification's class check only).
    ValuesShift,
    /// every `N_g` exponent of `parametric` raised by two.
    RaisePower,
}

struct Planted<'a> {
    inner: &'a dyn ClassData,
    plant: Plant,
}

fn shifted(m: &ParametricMatrix, fp: &Fingerprinter, nvars: usize) -> ParametricMatrix {
    let m = m.padded(nvars);
    let mut terms = m.terms().clone();
    let (rows, cols) = m.shape();
    let entry = terms
        .entry(vec![0; nvars])
        .or_insert_with(|| vec![0; rows * cols]);
    for v in entry.iter_mut() {
        *v = fp.field().add(*v, 1);
    }
    ParametricMatrix::new(fp.field().clone(), (rows, cols), terms)
}

impl ClassData for Planted<'_> {
    fn order(&self) -> Option<u32> {
        self.inner.order()
    }
    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        let m = self.inner.parametric(readout, class, fp, space, samples)?;
        let p = fp.field().p();
        Ok(match &self.plant {
            Plant::FieldShift(q) if *q == p => shifted(&m, fp, space.len()),
            Plant::PrimesShift(qs) if qs.contains(&p) => shifted(&m, fp, space.len()),
            Plant::PrimesScale(qs) => match qs.iter().find(|(q, _)| *q == p) {
                Some((_, c)) => m.scale(*c),
                None => m,
            },
            Plant::RaisePower => {
                let (ax, _) = space.multiplicity_axis().unwrap();
                let m = m.padded(space.len());
                let terms = m
                    .terms()
                    .iter()
                    .map(|(e, v)| {
                        let mut e = e.clone();
                        e[ax] += 2;
                        (e, v.clone())
                    })
                    .collect();
                ParametricMatrix::new(fp.field().clone(), m.shape(), terms)
            }
            _ => m,
        })
    }
    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        let v = self.inner.values(readout, class, fp, samples)?;
        Ok(match self.plant {
            Plant::ValuesShift => v.iter().map(|x| fp.field().add(*x, 1)).collect(),
            _ => v,
        })
    }
    fn term_bound(
        &self,
        classes: &[Vec<String>],
    ) -> Result<Option<feynkit_renorm::orders::DataBound>, MatchingError> {
        self.inner.term_bound(classes)
    }
    fn has_key_text(&self) -> bool {
        self.inner.has_key_text()
    }
}

fn solve_planted(
    ctx: &OrderContext,
    x: &LocalFunctional,
    plant: Plant,
) -> Result<feynkit_renorm::st_solve::RestoringResult, StError> {
    solve_planted_with(ctx, x, plant, 6)
}

fn solve_planted_with(
    ctx: &OrderContext,
    x: &LocalFunctional,
    plant: Plant,
    max_primes: usize,
) -> Result<feynkit_renorm::st_solve::RestoringResult, StError> {
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(x.clone())).unwrap();
    let planted = Planted {
        inner: &data,
        plant,
    };
    solve_restoring(ctx, &planted, None, None, max_primes)
}

// ------------------------------------------------------------------------------ accepted

/// `X = -c b Q_alpha - c' N_g b Q_alpha'` on `{Q_alpha (one trace), Q_alpha' (trivial)}`: accepted, the planted
/// coefficients recovered exactly, the trace column excluded at `N_g^1`, every stage consistent on both fields,
/// unique, every coefficient real, verified.
#[test]
fn accepted_breaking_is_recovered_exactly_per_power() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (ea, ca) = monomial(&ctx, &a, 0);
    let (eb, cb) = monomial(&ctx, &b, 1);
    let x = sum(&[&minus_image(&ctx, &a, &ca), &minus_image(&ctx, &b, &cb)]);
    let res = solve(&ctx, &x).unwrap();
    let one = GaussianRational::real(1.into());
    let want_a: Polynomial = [(ea, one.clone())].into();
    let want_b: Polynomial = [(eb, one)].into();
    assert_eq!(res.coefficients[&a.name], want_a);
    assert_eq!(res.coefficients[&b.name], want_b);
    assert!(res.unique() && res.flag().is_none());
    let g = res.graded.as_ref().expect("the graded report");
    assert_eq!(g.powers.len(), 2);
    assert_eq!(g.powers[0].columns, 2);
    assert_eq!(g.powers[1].columns, 1);
    assert_eq!(g.powers[1].excluded, vec![a.name.clone()]);
    assert!(
        g.powers
            .iter()
            .all(|p| p.unique && p.stages.iter().all(|st| st.consistent))
    );
    // the fields of every decision: the four of the one function
    assert_eq!(g.fields.len(), feynkit_renorm::exact::decision_fields().len());
    assert!(g.verified_classes > 0 && g.verified_samples > 2 * g.verified_classes);
    eprintln!("graded report: {}", g.to_json());
}

/// The whole order-1 `Q` of `sm_ng` (571 columns, (N1)-(N4) of the report): `X = -c b Q_alpha` on the trace
/// column: accepted and unique, `r_alpha = c`, every other coefficient zero (the uniqueness of the full order-1
/// system of `sm_ng` and the cost of one graded solve, measured).
#[test]
#[ignore = "slow (the whole order-1 Q of sm_ng: certificates, reconstruction, verification)"]
fn whole_order1_q_is_unique_and_recovers_the_column() {
    let s = setup();
    let (a, _) = trace_pair(&s);
    let all: Vec<&Element> = s.q.elements.iter().collect();
    let ctx = context(&s, &all);
    let (ea, ca) = monomial(&ctx, &a, 0);
    let t = std::time::Instant::now();
    let res = solve(&ctx, &minus_image(&ctx, &a, &ca)).unwrap();
    eprintln!(
        "whole Q: {} columns, {:.1} s",
        res.unknowns,
        t.elapsed().as_secs_f64()
    );
    let want: Polynomial = [(ea, GaussianRational::real(1.into()))].into();
    assert_eq!(res.coefficients[&a.name], want);
    assert_eq!(res.nonzero().len(), 1);
    assert!(res.unique());
    let g = res.graded.as_ref().unwrap();
    eprintln!(
        "allowed {}, rank_allowed {}, rank_all {}, conditions {:?}; report {}",
        res.allowed,
        res.rank_allowed,
        res.rank_all,
        res.conditions
            .iter()
            .map(|c| (c.name.clone(), c.rows, c.fixed))
            .collect::<Vec<_>>(),
        g.to_json()
    );
}

/// The order loop's solve (`order_loop::restoring_solve`) on `sm_ng`: the graded route, then the residual `b
/// DeltaS + P X` decided zero class by class by the zero route (`restoring_residual_check`; for the exact
/// planted solution it cancels as written); the same check on a wrong counterterm (twice the solution) runs the
/// zero route on the pieces left and refuses `RestoringResidual` naming a class.
#[test]
fn order_loop_residual_is_decided_by_the_zero_route() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let (_, cb) = monomial(&ctx, &b, 1);
    let x = sum(&[&minus_image(&ctx, &a, &ca), &minus_image(&ctx, &b, &cb)]);
    let rs = feynkit_renorm::order_loop::restoring_solve(&ctx, &x, None, 6).unwrap();
    assert!(rs.result.graded.is_some());
    // the exact solution: the residual cancels as written (no class left to decide)
    let n = rs
        .residual_classes
        .expect("the residual check of a symbolic model");
    eprintln!("residual decided zero on {n} classes (0: it cancels as written)");
    let twice = scale(&s.model, &rs.functional, &Atom::num(2));
    let e = feynkit_renorm::order_loop::restoring_residual_check(&ctx, &x, &twice, 6)
        .expect_err("twice the solution");
    let text = e.to_string();
    eprintln!("refusal: {text}");
    assert!(
        text.contains("RestoringResidual") && text.contains("!= 0 on"),
        "{text}"
    );
}

// ------------------------------------------------------------------------------ the classified refusals

/// `X = -c b Q_alpha` on `{Q_alpha'}` alone: outside `b(Q)` at `N_g^0`: `UnrestrictedAnomaly`, the witness
/// naming a class, a direction of `N` with its word (a trace) and the power 0.
#[test]
fn p3a_breaking_outside_bq_is_an_unrestricted_anomaly() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, &a, &ca)),
        "UnrestrictedAnomaly",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(
        (ob.kind, ob.power),
        (ObstructionKind::UnrestrictedAnomaly, 0)
    );
    assert!(!ob.entries.is_empty());
    assert!(ob.entries.iter().all(|w| w.ng_power == 0));
    assert!(
        ob.entries.iter().any(|w| w.word.contains("Tr(")),
        "a direction of N with the trace word: {ob}"
    );
}

/// The power-dependent case: `X = -c N_g b Q_alpha` with `Q_alpha` carrying one trace: admissible at `N_g^0`, not
/// at `N_g^1` (one loop): `UnrestrictedAnomaly` at the power 1, although `b Q_alpha` is in the basis' image.
#[test]
fn power_dependent_trace_column_is_refused_at_ng1() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 1);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, &a, &ca)),
        "UnrestrictedAnomaly",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(
        (ob.kind, ob.power),
        (ObstructionKind::UnrestrictedAnomaly, 1)
    );
    assert!(ob.entries.iter().all(|w| w.ng_power == 1));
    assert!(ob.entries.iter().any(|w| w.word.contains("Tr(")), "{ob}");
}

/// `X = -i c b Q_alpha'` (a hermitian column with an imaginary coefficient): in the complex image, not in the
/// real one: `NonHermitianRestoring`, the witness naming the column and its imaginary part.
#[test]
fn p3c_non_hermitian_restoring_column_is_refused() {
    let s = setup();
    let (_, b) = trace_pair(&s);
    let ctx = context(&s, &[&b]);
    let (_, cb) = monomial(&ctx, &b, 0);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, &b, &(Atom::i() * cb))),
        "NonHermitianRestoring",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(ob.kind, ObstructionKind::NonHermitian);
    assert_eq!(ob.stage, "b(Q) real");
    assert_eq!(ob.entries.len(), 1, "{ob}");
    assert_eq!(ob.entries[0].item, format!("column {}", b.name));
    assert!(ob.entries[0].residual.contains("imaginary part"));
}

/// The reality check of reconstructed coefficients (defence in depth after the certificate): a planted imaginary
/// part on a hermitian column is `NonHermitianRestoring` naming the column, the monomial and the part; real
/// coefficients pass.
#[test]
fn reconstructed_imaginary_part_is_refused() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (ea, _) = monomial(&ctx, &a, 0);
    let real: BTreeMap<String, Polynomial> = [
        (
            a.name.clone(),
            [(ea.clone(), GaussianRational::real(2.into()))].into(),
        ),
        (b.name.clone(), Polynomial::new()),
    ]
    .into();
    check_real_coefficients(&ctx, ctx.q(), &real, &[1, 2]).unwrap();
    let mut planted = real.clone();
    planted.insert(
        a.name.clone(),
        [(
            ea,
            GaussianRational {
                re: 2.into(),
                im: 3.into(),
            },
        )]
        .into(),
    );
    let e = check_real_coefficients(&ctx, ctx.q(), &planted, &[1, 2])
        .expect_err("the planted imaginary part");
    assert_eq!(e.refusal(), "NonHermitianRestoring", "{e}");
    let ob = e.obstruction().unwrap();
    assert_eq!(ob.stage, "reconstructed coefficients");
    assert!(
        ob.entries[0]
            .item
            .starts_with(&format!("column {}", a.name))
    );
    assert_eq!(ob.entries[0].residual, "imaginary part 3");
}

/// a column with the abelian ghost (outside every N1-N3 condition) and `X = -c b` of it, alone: in `b(U_123)`, not
/// in `b(U_1234)`: `N4Obstruction` at the stage `N1+N2+N3+N4`, the witness naming that column.
#[test]
fn direction_excluded_by_n4_is_an_n4_obstruction() {
    let s = setup();
    let probe = context(&s, &[]);
    let g =
        s.q.elements
            .iter()
            .find(|e| {
                let c = &e.classes[0];
                c.len() >= 3 && c.iter().any(|f| f == "gh_B") && !image(&probe, e).is_zero()
            })
            .expect("a column with the abelian ghost");
    eprintln!("N4 column: {} in {}", g.name, g.classes[0].join(" "));
    let ctx = context(&s, &[g]);
    let (_, c) = monomial(&ctx, g, 0);
    let e = refused(solve(&ctx, &minus_image(&ctx, g, &c)), "N4Obstruction");
    let ob = e.obstruction().unwrap();
    assert_eq!(ob.kind, ObstructionKind::N4);
    assert_eq!(ob.condition.as_deref(), Some("N4"));
    assert_eq!(ob.stage, "N1+N2+N3+N4");
    assert!(ob.entries.iter().any(|w| w.item.contains(&g.name)), "{ob}");
}

/// An N1-N3 obstruction: the ghost-source two-point column of a non-abelian factor (selected by N3) and `X = -c b`
/// of it, alone: the first failed cumulative inclusion is where N3 is added: `NormalisationObstruction`.
#[test]
fn ghost_source_direction_is_an_n123_obstruction() {
    let s = setup();
    let probe = context(&s, &[]);
    let g =
        s.q.elements
            .iter()
            .find(|e| {
                let c = &e.classes[0];
                c.len() == 2
                    && c.iter().any(|f| f.starts_with("src_"))
                    && c.iter().any(|f| f == "gh_G" || f == "gh_W")
                    && !image(&probe, e).is_zero()
            })
            .expect("a ghost-source two-point column");
    eprintln!("N3 column: {} in {}", g.name, g.classes[0].join(" "));
    let ctx = context(&s, &[g]);
    let (_, c) = monomial(&ctx, g, 0);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, g, &c)),
        "NormalisationObstruction",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(ob.kind, ObstructionKind::Normalisation);
    assert_eq!(ob.condition.as_deref(), Some("N3"));
    assert_eq!(ob.stage, "N1+N2+N3");
}

/// A combined obstruction: `X` needs the N3 column AND the N4 column; relaxing either condition alone does not
/// restore it. The refusal is the FIRST failed cumulative inclusion (where N3 is added), its witness names the N3
/// column only, and it says that it is cumulative.
#[test]
fn combined_obstruction_reports_the_first_cumulative_failure() {
    let s = setup();
    let probe = context(&s, &[]);
    let pick = |want: &dyn Fn(&[String]) -> bool| -> Element {
        s.q.elements
            .iter()
            .find(|e| want(&e.classes[0]) && !image(&probe, e).is_zero())
            .expect("a column")
            .clone()
    };
    let n3 = pick(&|c| {
        c.len() == 2
            && c.iter().any(|f| f.starts_with("src_"))
            && c.iter().any(|f| f == "gh_G" || f == "gh_W")
    });
    let n4 = pick(&|c| c.len() >= 3 && c.iter().any(|f| f == "gh_B"));
    let ctx = context(&s, &[&n3, &n4]);
    let (_, c3) = monomial(&ctx, &n3, 0);
    let (_, c4) = monomial(&ctx, &n4, 0);
    let x = sum(&[&minus_image(&ctx, &n3, &c3), &minus_image(&ctx, &n4, &c4)]);
    let e = refused(solve(&ctx, &x), "NormalisationObstruction");
    let ob = e.obstruction().unwrap();
    assert_eq!(
        (ob.stage.as_str(), ob.condition.as_deref()),
        ("N1+N2+N3", Some("N3"))
    );
    assert!(ob.note.contains("cumulative"));
    assert!(
        ob.entries
            .iter()
            .all(|w| w.item.contains(&n3.name) && !w.item.contains(&n4.name)),
        "{ob}"
    );
    assert!(!ob.entries.is_empty());
}

/// A kernel no condition fixes: every column of the class `B B` (the transverse combination is `b`-closed) with
/// (N2) left out of the normalisation: `RestoringNotUnique`.
#[test]
fn closed_direction_left_free_is_not_unique() {
    let s = setup();
    let probe = context(&s, &[]);
    let cols: Vec<&Element> =
        s.q.elements
            .iter()
            .filter(|e| e.classes[0] == vec!["B".to_owned(), "B".to_owned()] && trivial(e))
            .collect();
    assert!(
        cols.len() >= 2,
        "the class B B has {} trivial columns",
        cols.len()
    );
    let live = cols.iter().find(|e| !image(&probe, e).is_zero()).unwrap();
    let ctx = context(&s, &cols);
    let (_, c) = monomial(&ctx, live, 0);
    let x = minus_image(&ctx, live, &c);
    let mut norm = standard_normalisation(&s.model, Mode::Full, false).unwrap();
    norm.conditions.remove(1);
    assert_eq!(
        norm.conditions
            .iter()
            .map(|c| c.name().to_owned())
            .collect::<Vec<_>>(),
        vec!["N1", "N3", "N4"]
    );
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(x)).unwrap();
    refused(
        solve_restoring(&ctx, &data, Some(&norm), None, 6),
        "RestoringNotUnique",
    );
}

// No prime literal

/// Every prime literal (an integer of six or more digits) and every call that fixes a field
/// (`PrimeField::standard`, `PrimeField::second`, `ZeroFields::standard`, `verification_field`, `PrimeSequence`)
/// in a source text, outside comments.
fn fixed_primes(src: &str) -> Vec<String> {
    let mut hits = Vec::new();
    for (n, line) in src.lines().enumerate() {
        let code = line.split("//").next().unwrap_or("");
        for pat in [
            "PrimeField::standard",
            "PrimeField::second",
            "ZeroFields::standard",
            "verification_field",
            "PrimeSequence",
        ] {
            if code.contains(pat) {
                hits.push(format!("{}: {pat}", n + 1));
            }
        }
        let mut digits = 0;
        for ch in code.chars().chain(std::iter::once(' ')) {
            if ch.is_ascii_digit() {
                digits += 1;
            } else {
                if digits >= 6 {
                    hits.push(format!("{}: a literal of {digits} digits", n + 1));
                }
                digits = 0;
            }
        }
    }
    hits
}

/// The graded route fixes no prime (its fields are the zero route's, `OrderContext::zero_fields`); the scanner's
/// planted control fires on both kinds.
#[test]
fn graded_route_fixes_no_prime() {
    let planted =
        "let f = PrimeField::standard();\nlet p = 1107298369; // 2147483647 in a comment\n";
    assert_eq!(
        fixed_primes(planted),
        vec!["1: PrimeField::standard", "2: a literal of 10 digits"]
    );
    let src = include_str!("../src/st_solve/graded.rs");
    assert_eq!(fixed_primes(src), Vec::<String>::new());
    assert!(src.contains("ctx.zero_fields()"));
}

// ------------------------------------------------------------------------------ the other refusals

/// The two fields of a decision disagree (the data shifted on the second field only): `RestoringUndecided`.
#[test]
fn fields_that_disagree_are_undecided() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let second = ctx.zero_fields().primes()[1];
    refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), Plant::FieldShift(second)),
        "RestoringUndecided",
    );
}

/// Data shifted on BOTH fields of the independent pair (a value right modulo the standard pair only, the
/// signature of a wrong reconstruction): the certificates refuse `RestoringUndecided` naming `FieldsDisagree`;
/// shifted on the standard pair (the reconstruction's first primes): the same.
#[test]
fn a_residual_divisible_by_the_standard_pair_is_refused_fields_disagree() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let independent: Vec<u64> = feynkit_renorm::exact::decision_fields()
        .iter()
        .filter(|f| f.role == feynkit_renorm::exact::FieldRole::Independent)
        .map(|f| f.field.p())
        .collect();
    let e = refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), Plant::PrimesShift(independent)),
        "RestoringUndecided",
    );
    assert!(e.to_string().contains("FieldsDisagree:"), "{e}");
    let standard = vec![ctx.prime(0).unwrap().p(), ctx.prime(1).unwrap().p()];
    let e = refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), Plant::PrimesShift(standard)),
        "RestoringUndecided",
    );
    assert!(e.to_string().contains("FieldsDisagree:"), "{e}");
    let counts = feynkit_renorm::ng_cert::hook_counts();
    let refused_here = counts
        .get(&(feynkit_renorm::ng_cert::Boundary::RestoringCertificate, feynkit_renorm::ng_cert::Outcome::Refused))
        .copied()
        .unwrap_or(0);
    assert!(refused_here >= 2, "{counts:?}");
}

/// The certificates pass (every field of the one function) but the data on the reconstruction's primes are shifted:
/// `RestoringReconstruction`, not an anomaly.
#[test]
fn reconstruction_failure_after_certificates_is_named() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    // the reconstruction's primes (positions 0..6 for six primes); the zero route's fields are positions 8 and 9
    let primes: Vec<u64> = (0..6).map(|k| ctx.prime(k).unwrap().p()).collect();
    assert!(
        ctx.zero_fields()
            .primes()
            .iter()
            .all(|p| !primes.contains(p))
    );
    // The certificates now take the standard pair too (positions 0 and 1, the reconstruction's first primes), where
    // a SHIFT changes their outcome (a disagreement of the fields, refused before the reconstruction:
    // `a_residual_divisible_by_the_standard_pair_is_refused_fields_disagree`); a SCALING of the data by 2 and 3 on
    // the reconstruction's first two primes leaves every certificate's outcome alone and breaks the reconstruction
    let plant = Plant::PrimesScale(vec![(primes[0], 2), (primes[1], 3)]);
    let e = refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), plant),
        "RestoringReconstruction",
    );
    assert!(e.to_string().contains("the certificates passed"), "{e}");
}

/// The class values the verification compares with are shifted (the rows of the solve are not):
/// `RestoringVerification`.
#[test]
fn verification_failure_is_named() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let e = refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), Plant::ValuesShift),
        "RestoringVerification",
    );
    assert!(e.to_string().contains("b DeltaS + X != 0 on"));
}

/// The breaking with `N_g^2` at one loop: `BreakingOutOfSupport`.
#[test]
fn breaking_power_above_the_order_is_refused() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    refused(
        solve_planted(&ctx, &minus_image(&ctx, &a, &ca), Plant::RaisePower),
        "BreakingOutOfSupport",
    );
}

/// A normalisation row that holds `N_g`.
struct WithMultiplicity;

impl Condition for WithMultiplicity {
    fn name(&self) -> &str {
        "N_g row"
    }
    fn description(&self) -> &str {
        "a planted row with N_g"
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        let (m, _) = ctx.space.multiplicity_axis().unwrap();
        let mut e = vec![0i64; ctx.space.len()];
        e[m] = 1;
        let mut row = vec![0u64; basis.len()];
        row[0] = 1;
        Ok(ParametricMatrix::new(
            fp.field().clone(),
            (1, basis.len()),
            [(e, row)].into(),
        ))
    }
}

/// `MultiplicityInOperator`: a normalisation row with `N_g`.
#[test]
fn normalisation_row_with_the_multiplicity_is_refused() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(minus_image(&ctx, &a, &ca))).unwrap();
    let norm = Normalisation {
        conditions: vec![Box::new(WithMultiplicity)],
        mode: Mode::Full,
        fallback: false,
    };
    refused(
        solve_restoring(&ctx, &data, Some(&norm), None, 6),
        "MultiplicityInOperator",
    );
}

/// `NotStrict`: mode minimal on a symbolic model.
#[test]
fn minimal_mode_is_refused() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(minus_image(&ctx, &a, &ca))).unwrap();
    let norm = standard_normalisation(&s.model, Mode::Minimal, true).unwrap();
    refused(
        solve_restoring(&ctx, &data, Some(&norm), None, 6),
        "NotStrict",
    );
}

// -------------------------------------------------------------------------- the fields and their calls

/// the residual check takes the field check FIRST, also when the residual cancels as written (no class left). Since
/// the merge into `ng-cert` the step's fields are after the step's window whatever the solve's `primes`
/// (`OrderContext::zero_fields()`, `reconstruct_with` keeps every reconstruction of the step inside the window) and
/// every decision is taken in the four fields of the one function: `primes` 0 and 1 can no longer make the fields
/// producing, so the check passes for them as for 6 (the guard stays in front of it).
#[test]
fn written_zero_residual_takes_the_field_check() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let x = minus_image(&ctx, &a, &ca);
    let rs = feynkit_renorm::order_loop::restoring_solve(&ctx, &x, None, 6).unwrap();
    assert_eq!(
        rs.residual_classes,
        Some(0),
        "the exact solution cancels as written"
    );
    for primes in [0, 1] {
        let ok = feynkit_renorm::order_loop::restoring_residual_check(&ctx, &x, &rs.functional, primes).unwrap();
        assert!(ok.is_empty(), "primes {primes}: {ok:?}");
    }
    let ok =
        feynkit_renorm::order_loop::restoring_residual_check(&ctx, &x, &rs.functional, 6).unwrap();
    assert!(ok.is_empty());
}

/// A column of the symbolic model without its flavour structure (the trace column with its structure removed) is
/// refused `FlavourStructureMissing`; before the fix `X = -c N_g b Q_alpha` was accepted on it at `N_g^1`.
#[test]
fn column_without_flavour_structure_is_refused() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let mut stripped = a.clone();
    stripped.flavour = None;
    let ctx = context(&s, &[&stripped, &b]);
    let (_, ca) = monomial(&ctx, &a, 1);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, &a, &ca)),
        "FlavourStructureMissing",
    );
    assert!(e.to_string().contains(&a.name));
}

/// The certificates pass (zero route's fields) but the data are scaled by 2 and 3 on the two reconstruction
/// primes (`max_primes` 2): the rational reconstruction does not stabilise: `RestoringReconstruction`, not
/// `Matching`.
#[test]
fn failed_rational_reconstruction_is_restoring_reconstruction() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (_, ca) = monomial(&ctx, &a, 0);
    let plant = Plant::PrimesScale(vec![(ctx.prime(0).unwrap().p(), 2), (ctx.prime(1).unwrap().p(), 3)]);
    assert!(
        ctx.zero_fields()
            .primes()
            .iter()
            .all(|p| *p != ctx.prime(0).unwrap().p() && *p != ctx.prime(1).unwrap().p())
    );
    let e = refused(
        solve_planted_with(&ctx, &minus_image(&ctx, &a, &ca), plant, 2),
        "RestoringReconstruction",
    );
    assert!(e.to_string().contains("the certificates passed"));
}

/// A projected condition (the N3 antisymmetric vertex) obstructs a TRACE column of `G gh_G src_G` with every
/// column of the class in `Q`: `NormalisationObstruction` at `N1+N2+N3`; the witness names the planted column with
/// its own word (not the first column's `1`), each column once (no entry per row or per embedding). The column is
/// the first trace column on which the vertex condition's rows are not zero (one evaluation, no solve per column).
#[test]
fn projected_obstruction_names_the_trace_word() {
    let s = setup();
    let cls = vec!["G".to_owned(), "gh_G".to_owned(), "src_G".to_owned()];
    let cols: Vec<&Element> =
        s.q.elements
            .iter()
            .filter(|e| e.classes.contains(&cls))
            .collect();
    let ctx = context(&s, &cols);
    let vertex = feynkit_renorm::st_solve::antisymmetric_vertex(&s.model, "G").unwrap();
    let field = ctx.zero_fields().fields()[0].clone();
    let fp = ctx
        .fingerprinter(&field, 4, feynkit_renorm::fingerprint::ISign::Plus)
        .unwrap();
    let rows = vertex.rows(&ctx, ctx.q(), &fp).unwrap();
    let point = ctx.space.random_points(&field, 1, 7).remove(0);
    let m = rows.at(&point);
    let cand = cols
        .iter()
        .enumerate()
        .find(|(j, e)| traces(e) == 1 && m.iter().any(|r| r[*j] != 0))
        .map(|(_, e)| *e)
        .expect("a trace column with an antisymmetric part");
    let (_, c) = monomial(&ctx, cand, 0);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, cand, &c)),
        "NormalisationObstruction",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(
        (ob.stage.as_str(), ob.condition.as_deref()),
        ("N1+N2+N3", Some("N3"))
    );
    let word = cand.flavour.as_ref().unwrap().to_string();
    assert_eq!(ob.entries.len(), 1, "{ob}");
    assert!(ob.entries[0].item.contains(&cand.name), "{ob}");
    assert_eq!(ob.entries[0].word, word);
}

/// A condition with one row on the first field of the zero route only (none on the second).
struct FirstFieldOnly {
    first: u64,
}

impl Condition for FirstFieldOnly {
    fn name(&self) -> &str {
        "N_first_field_only"
    }
    fn description(&self) -> &str {
        "a planted row on the first field only"
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        if fp.field().p() != self.first {
            return Ok(ParametricMatrix::new(
                fp.field().clone(),
                (0, basis.len()),
                BTreeMap::new(),
            ));
        }
        let mut row = vec![0u64; basis.len()];
        row[0] = 1;
        Ok(ParametricMatrix::new(
            fp.field().clone(),
            (1, basis.len()),
            [(vec![0i64; ctx.space.len()], row)].into(),
        ))
    }
}

/// The two fields agree on every stage but not on the rank of the condition rows (a row on the first field
/// only, `X = 0`): `RestoringUndecided` (accepted before the fix).
#[test]
fn fields_disagreeing_on_the_condition_rank_are_undecided() {
    let s = setup();
    let (_, b) = trace_pair(&s);
    let ctx = context(&s, &[&b]);
    let first = ctx.zero_fields().primes()[0];
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(LocalFunctional::default())).unwrap();
    let norm = Normalisation {
        conditions: vec![Box::new(FirstFieldOnly { first })],
        mode: Mode::Full,
        fallback: false,
    };
    let e = refused(
        solve_restoring(&ctx, &data, Some(&norm), None, 6),
        "RestoringUndecided",
    );
    assert!(e.to_string().contains("rank of the conditions"));
}

/// A non-hermitian breaking on the N4 column (`X = -i c b Q119`): `NonHermitianRestoring`; the conditions leave
/// no complex solution, so the witness takes the solution of `b` alone and names the column.
#[test]
fn non_hermitian_with_n4_names_the_column() {
    let s = setup();
    let probe = context(&s, &[]);
    let g =
        s.q.elements
            .iter()
            .find(|e| {
                let c = &e.classes[0];
                c.len() >= 3 && c.iter().any(|f| f == "gh_B") && !image(&probe, e).is_zero()
            })
            .expect("a column with the abelian ghost");
    let ctx = context(&s, &[g]);
    let (_, c) = monomial(&ctx, g, 0);
    let e = refused(
        solve(&ctx, &minus_image(&ctx, g, &(Atom::i() * c))),
        "NonHermitianRestoring",
    );
    let ob = e.obstruction().unwrap();
    assert_eq!(ob.entries.len(), 1, "{ob}");
    assert_eq!(ob.entries[0].item, format!("column {}", g.name));
    assert!(ob.note.contains("b alone"), "{ob}");
}

/// A condition whose row appears only in the verification (on a field of the zero route after a call on a
/// producing prime: the certificates come before the reconstruction, the verification after it), built so that
/// it vanishes on the solution at the verification's point of each field but not on the coefficient of each power
/// of `N_g` separately.
struct VerificationOnly {
    fields: Vec<u64>,
    rows: Vec<Vec<u64>>,
    /// calls per field: the decision puts the standard pair into the certificates and it is the reconstruction's
    /// own, so "after a producing prime" no longer marks the verification; the certificates (two embeddings) and the
    /// reconstruction (two embeddings, one call each: its evaluators are cached) call the standard field twice each,
    /// the verification's call is the fifth (the verification is lazy: not holding in the first field is final)
    calls: RefCell<BTreeMap<u64, usize>>,
}

impl Condition for VerificationOnly {
    fn name(&self) -> &str {
        "N_per_power"
    }
    fn description(&self) -> &str {
        "a planted row zero on the solution at one N_g, not per power"
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        let empty = ParametricMatrix::new(fp.field().clone(), (0, basis.len()), BTreeMap::new());
        let n = {
            let mut calls = self.calls.borrow_mut();
            let c = calls.entry(fp.field().p()).or_insert(0);
            *c += 1;
            *c
        };
        let Some(fi) = self.fields.iter().position(|q| *q == fp.field().p()) else {
            return Ok(empty);
        };
        if n <= 4 {
            return Ok(empty);
        }
        Ok(ParametricMatrix::new(
            fp.field().clone(),
            (1, basis.len()),
            [(vec![0i64; ctx.space.len()], self.rows[fi].clone())].into(),
        ))
    }
}

/// The verification evaluates every normalisation row on the coefficient of EACH power of `N_g`: a row that
/// vanishes on `r(N_g)` at the verification's one value of `N_g` but not on `r_0` and `r_1` separately is
/// refused `RestoringVerification` (it passed when the rows were evaluated at one `N_g`).
#[test]
fn f7b_condition_rows_are_verified_per_power() {
    let s = setup();
    let (a, b) = trace_pair(&s);
    let ctx = context(&s, &[&a, &b]);
    let (ea, ca) = monomial(&ctx, &a, 0);
    let (eb, cb) = monomial(&ctx, &b, 1);
    let x = sum(&[&minus_image(&ctx, &a, &ca), &minus_image(&ctx, &b, &cb)]);
    // the verification's fields: every field of the one function; the row appears in each of them, so the per-power
    // failure is the verification's (not a disagreement of the fields)
    let dfields: Vec<feynkit_renorm::exact::PrimeField> =
        feynkit_renorm::exact::decision_fields().iter().map(|f| f.field.clone()).collect();
    let one = GaussianRational::real(1.into());
    let pa: Polynomial = [(ea, one.clone())].into();
    let pb: Polynomial = [(eb, one)].into();
    let mut rows = vec![Vec::new(); dfields.len()];
    for (fi, field) in dfields.iter().enumerate() {
        // the verification's point of this field (st_solve::graded::verify)
        let point = ctx
            .space
            .random_points(field, 1, ctx.seed + 919 + 13 * fi as u64)
            .remove(0);
        let iv = ctx
            .fingerprinter(field, 4, feynkit_renorm::fingerprint::ISign::Plus)
            .unwrap()
            .representation()
            .i();
        let va = poly_at(&pa, &point, field, iv).unwrap();
        let vb = poly_at(&pb, &point, field, iv).unwrap();
        // r . (va, vb) = 0, while r . (va, 0) and r . (0, vb / N_g) are not
        rows[fi] = vec![vb, field.neg(va)];
    }
    let data = FunctionalData::one_loop(&ctx.brst, None, Some(x)).unwrap();
    let norm = Normalisation {
        conditions: vec![Box::new(VerificationOnly {
            fields: dfields.iter().map(|f| f.p()).collect(),
            rows,
            calls: RefCell::new(BTreeMap::new()),
        })],
        mode: Mode::Full,
        fallback: false,
    };
    let e = refused(
        solve_restoring(&ctx, &data, Some(&norm), None, 6),
        "RestoringVerification",
    );
    assert!(
        e.to_string()
            .contains("N_per_power fails on the solution at N_g^0"),
        "{e}"
    );
}
