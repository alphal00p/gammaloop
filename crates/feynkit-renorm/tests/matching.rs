//! Matching at order 1 on the frozen order data of the oracle.
//!
//! The data: `C` and `X_1` of `sm_one_family_order_data.json.gz` (and of
//! `sm_order_data.json.gz` for three families), served through
//! `FunctionalData` exactly as loop data. The bases: the oracle's exported
//! `Q`, `N` and singular basis (names and order pinned to the oracle). Every
//! expected number comes from the oracle's files at test time: the run
//! fixture (`runs/sm_one_family.json.gz`: constants, beta functions,
//! anomalous dimensions, evanescent coefficients and closedness, singular and
//! breaking coefficients, the check details with the counts),
//! `golden/stage_a_one_family_bases.json` (rank of `b`), and
//! `golden/final_counterterms.json` (the report's Z factors).

mod matching_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    brst::Brst,
    matching::{
        Basis, FunctionalData, MatchingError, OrderContext, anomalous_dimensions, beta_functions,
        components, counts, linalg, match_breaking, match_singular,
    },
    params::Polynomial,
    spec::Model,
};
use matching_support::*;

const RUN1: &str = "runs/sm_one_family.json.gz";

fn one_family() -> (Model, Basis, Basis, Basis) {
    let model = Model::builtin("sm_one_family").unwrap();
    let q = oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz");
    let n = oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz");
    let s = oracle_singular(&model, "bases_rows/singular1.json.gz", &q);
    (model, q, n, s)
}

fn flat(m: &BTreeMap<String, BTreeMap<String, Polynomial>>) -> BTreeMap<String, Polynomial> {
    m.iter()
        .map(|(k, per)| {
            assert!(
                per.keys().all(|w| w == "1"),
                "{k}: flavour structures in a one-family model"
            );
            (k.clone(), per.get("1").cloned().unwrap_or_default())
        })
        .collect()
}

#[test]
fn the_layout_counts_elements_per_class_plus_the_margin() {
    let (model, q, _, s) = one_family();
    let classes = model_classes(&model, 0);
    let layout = counts(&s.elements, &classes, 4);
    let rows: usize = layout.iter().map(|(_, n)| n).sum();
    // the oracle's check detail: "<rows> exact equations on <classes> classes (D = 6, ...)"
    let detail = check_detail(
        RUN1,
        "ghost-number-0 poles in the span of the singular basis",
    );
    let ints = integers(&detail);
    assert_eq!(
        (rows, classes.len()),
        (ints[0] as usize, ints[1] as usize),
        "{detail}"
    );
    // every element lives in a fitted class, and the components cover every element once
    let comps = components(&s.elements, &classes);
    let mut seen: Vec<usize> = comps.iter().flat_map(|(_, cols)| cols.clone()).collect();
    seen.sort_unstable();
    assert_eq!(seen, (0..s.len()).collect::<Vec<_>>());
    assert_eq!(
        comps.iter().map(|(c, _)| c.len()).sum::<usize>(),
        classes.len()
    );
    // the continued elements are Q in its order
    assert_eq!(s.names()[..q.len()], q.names()[..]);
}

fn model_classes(model: &Model, g: i32) -> Vec<Vec<String>> {
    feynkit_renorm::classes::leg_classes(model, g, None, true, None)
        .unwrap()
        .into_iter()
        .map(|c| c.fields)
        .collect()
}

#[test]
fn a_fit_with_a_kernel_is_refused_by_name() {
    // two copies of one element in one class: no row layout separates them
    let (model, q, _, _) = one_family();
    let f = feynkit_renorm::exact::PrimeField::standard();
    let mut dup = q.elements[..2].to_vec();
    dup[1].functional = dup[0].functional.clone();
    dup[1].classes = dup[0].classes.clone();
    let classes = vec![dup[0].classes[0].clone()];
    let comps = components(&dup, &classes);
    let fp = feynkit_renorm::fingerprint::Fingerprinter::new(&model, f.clone(), 4).unwrap();
    let smp = fp.samples(&classes[0], 6, 0).unwrap();
    let cols: Vec<Vec<u64>> = dup
        .iter()
        .map(|e| fp.functional(&e.functional, &smp).unwrap())
        .collect();
    let a = linalg::transpose(&cols, 6);
    let rows_of =
        std::collections::HashMap::from([(classes[0].clone(), (0..6).collect::<Vec<_>>())]);
    let names: Vec<String> = dup.iter().map(|e| e.name.clone()).collect();
    let r = cols[0].clone();
    let err =
        feynkit_renorm::matching::solve_components(&f, &a, &r, &comps, &rows_of, &names, "test")
            .unwrap_err();
    assert!(
        matches!(&err, MatchingError::Kernel { free, classes: c, .. } if free == &vec![names[1].clone()] && c == &classes),
        "{err}"
    );
    // data outside the span: refused naming the class
    let other = q
        .elements
        .iter()
        .find(|e| e.classes[0] != classes[0])
        .unwrap();
    let smp2 = fp.samples(&other.classes[0], 6, 0).unwrap();
    let _ = smp2;
    let one = vec![dup[0].clone()];
    let comps1 = components(&one, &classes);
    let a1 = linalg::transpose(&cols[..1], 6);
    let bad: Vec<u64> = (0..6u64)
        .map(|k| f.add(cols[0][k as usize], k + 1))
        .collect();
    let err = feynkit_renorm::matching::solve_components(
        &f,
        &a1,
        &bad,
        &comps1,
        &rows_of,
        &names[..1],
        "test",
    )
    .unwrap_err();
    assert!(
        matches!(&err, MatchingError::NotInSpan { classes: c, .. } if c == &classes),
        "{err}"
    );
}

/// The singular counterterm of one family: every coefficient, constant, beta
/// function, anomalous dimension and evanescent coefficient equal to the
/// oracle's run; the closure rank equal to the rank of `b`.
#[test]
#[ignore = "slow (the one-family singular fit with its verification)"]
fn one_family_singular_counterterm_equals_the_oracle() {
    let (model, q, n, s) = one_family();
    let ctx = OrderContext::new(&model, 1, q, Some(n), Some(s)).unwrap();
    let (c, _) = order_data(&model, "golden/sm_one_family_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c), None).unwrap();
    let res = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap();
    let run = run_results(RUN1);
    let sp = &ctx.space;
    let bad = mismatches(
        sp,
        &res.coefficients,
        run["singular_coefficients"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "singular coefficients: {bad:#?}");
    let bad = mismatches(sp, &res.constants, run["constants"].as_object().unwrap());
    assert!(bad.is_empty(), "constants: {bad:#?}");
    let bad = mismatches(
        sp,
        &flat(&beta_functions(&res, 1)),
        run["beta"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "beta functions: {bad:#?}");
    let bad = mismatches(
        sp,
        &flat(&anomalous_dimensions(&res, 1)),
        run["gamma"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "anomalous dimensions: {bad:#?}");
    // evanescent: "<coefficient> [closed]" / "[not closed]"
    let ev = run["evanescent"].as_object().unwrap();
    assert_eq!(res.evanescent.len(), ev.len());
    for (name, text) in ev {
        let text = text.as_str().unwrap();
        let (coef, flag) = text.split_once(" [").unwrap();
        let (poly, closed) = &res.evanescent[name];
        assert!(same(sp, poly, coef), "{name}: {} vs {coef}", atom(sp, poly));
        assert_eq!(closed.agreed(), Some(flag == "closed]"), "{name}");
    }
    // closure: all rank(b on Q) relations hold
    let stage_a = json("golden/stage_a_one_family_bases.json");
    assert_eq!(res.closure_rank as u64, stage_a["rank"].as_u64().unwrap());
    let detail = check_detail(RUN1, "four-dimensional limit of deltaS is b-closed");
    assert_eq!(integers(&detail), vec![res.closure_rank as i64]);
    let detail = check_detail(RUN1, "deltaS spanned by field and parameter directions");
    assert_eq!(integers(&detail)[0] as usize, res.directions.len());
    assert!(res.unmatched_directions.is_empty());
    assert_eq!(
        res.fit_rows as i64,
        integers(&check_detail(
            RUN1,
            "ghost-number-0 poles in the span of the singular basis"
        ))[0]
    );
    // the report's Z factors (final_counterterms.json, values in kappa units)
    let z =
        &json("golden/final_counterterms.json")["delta_S"]["Z_factors"]["values_in_kappa_units"];
    for r in ["G", "W", "B"] {
        assert!(
            same(
                sp,
                &res.constants[&format!("Z[{r}]")],
                z["dZ_A"][r].as_str().unwrap()
            ),
            "Z[{r}]"
        );
        assert!(
            same(
                sp,
                &res.constants[&format!("Z[gh_{r}]")],
                z["dZ_omega"][r].as_str().unwrap()
            ),
            "Z[gh_{r}]"
        );
    }
    for f in ["Q", "U", "D", "L", "E"] {
        assert!(
            same(
                sp,
                &res.constants[&format!("Z[{f}]")],
                z["dZ_f"][f].as_str().unwrap()
            ),
            "Z[{f}]"
        );
    }
    assert!(same(
        sp,
        &res.constants["Z[H]"],
        z["dZ_H"].as_str().unwrap()
    ));
    for k in ["u", "d", "e"] {
        assert!(
            same(
                sp,
                &res.constants[&format!("d[y_{k}]")],
                z["dy"][k].as_str().unwrap()
            ),
            "y_{k}"
        );
    }
    assert!(same(
        sp,
        &res.constants["d[lambda]"],
        z["dlambda"].as_str().unwrap()
    ));
    assert!(same(
        sp,
        &res.constants["d[m2]"],
        z["dm2"].as_str().unwrap()
    ));
    // the frozen store: deltaS1 = C / (16 pi^2 eps) and bd_deltaS1 = b_d deltaS1, equal as values
    let fitted = res.functional(&ctx).unwrap();
    higgs_kinetic_yukawa_part(&model, &fitted, &ctx.q().elements, &res.elements);
    let store = "golden/sm_one_family_store.json.gz";
    assert!(
        equal_value(&model, &fitted, &stored_unit(&model, store, "deltaS1", -1)),
        "deltaS1"
    );
    assert!(
        equal_value(
            &model,
            &bd(&model, &fitted),
            &stored_unit(&model, store, "bd_deltaS1", -1)
        ),
        "bd_deltaS1"
    );
}

/// `X_1` of one family on `N`: closed, not anomalous, `rank b(span Q)` and
/// every component equal to the oracle's run.
#[test]
#[ignore = "slow (the one-family breaking with its reconstruction)"]
fn one_family_breaking_equals_the_oracle() {
    let (model, q, n, s) = one_family();
    let nlen = n.len();
    let ctx = OrderContext::new(&model, 1, q, Some(n), Some(s)).unwrap();
    let (_, x) = order_data(&model, "golden/sm_one_family_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let res = match_breaking(&ctx, &data, true, 6).unwrap();
    assert!(res.closed && !res.anomaly.anomalous());
    let detail = check_detail(RUN1, "no anomaly (X in b(span Q))");
    assert_eq!(integers(&detail)[0] as usize, res.anomaly.image_rank);
    assert_eq!(res.anomaly.complement.len(), nlen - res.anomaly.image_rank);
    assert_eq!(
        integers(&check_detail(RUN1, "b X = 0"))[0] as usize,
        res.closure_rows
    );
    let run = run_results(RUN1);
    let polys = res.polynomials.unwrap();
    let nonzero = polys.values().filter(|p| !p.is_empty()).count();
    assert_eq!(nonzero as u64, run["breaking"]["nonzero"].as_u64().unwrap());
    let bad = mismatches(
        &ctx.space,
        &polys,
        run["breaking"]["coefficients"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "X_1 components: {bad:#?}");
}

// ------------------------------------------------------------------------------------------ three families

const RUN3: &str = "matching/sm_run.json.gz";

fn three_families() -> (Model, Basis, Basis, Basis) {
    let model = Model::builtin("sm").unwrap();
    let q = oracle_basis(&model, "bases/sm_counterterm_Q.json.gz");
    let n = oracle_basis(&model, "bases_rows/n3.json.gz");
    let s = oracle_singular(&model, "bases_rows/singular3.json.gz", &q);
    (model, q, n, s)
}

/// The continued elements of the oracle's one-family singular basis equal
/// the crate's continuation of the oracle's `Q` (as values, `D = 6, 8, 10`):
/// the three-family export lists no continued densities and is continued here.
#[test]
#[ignore = "slow (109 value comparisons in D = 6, 8, 10 on two primes)"]
fn the_continuation_of_q_equals_the_oracles_continued_elements() {
    let (model, q, _, s) = one_family();
    for (k, e) in q.elements.iter().enumerate() {
        let be = feynkit_renorm::bases::BasisElement {
            name: e.name.clone(),
            functional: e.functional.clone(),
            leg_class: e.classes[0].clone(),
            classes: e.classes.clone(),
            degree: e.degree.unwrap_or(usize::MAX),
            kind: "continued".into(),
            origin: e.name.clone(),
            flavour: None,
        };
        let c = feynkit_renorm::bases::continuation(&model, &be).unwrap();
        assert!(
            equal_value(&model, &c.functional, &s.elements[k].functional),
            "{}",
            e.name
        );
    }
}

#[test]
#[ignore = "slow (the three-family singular fit with its verification)"]
fn three_family_singular_counterterm_equals_the_oracle() {
    let (model, q, n, s) = three_families();
    let ctx = OrderContext::new(&model, 1, q, Some(n), Some(s)).unwrap();
    let (c, _) = order_data(&model, "golden/sm_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c), None).unwrap();
    let res = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap();
    let run = run_results(RUN3);
    let sp = &ctx.space;
    let bad = mismatches(
        sp,
        &res.coefficients,
        run["singular_coefficients"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "singular coefficients: {bad:#?}");
    let golden = json("golden/sm_solve_golden.json");
    let bad = tensor_mismatches(
        sp,
        &res.matrices(),
        golden["constants"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "constants: {bad:#?}");
    let bad = tensor_mismatches(
        sp,
        &beta_functions(&res, 1),
        golden["beta"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "beta functions: {bad:#?}");
    let bad = tensor_mismatches(
        sp,
        &anomalous_dimensions(&res, 1),
        golden["gamma"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "anomalous dimensions: {bad:#?}");
    let ev = run["evanescent"].as_object().unwrap();
    assert_eq!(res.evanescent.len(), ev.len());
    for (name, text) in ev {
        let (coef, flag) = text.as_str().unwrap().split_once(" [").unwrap();
        let (poly, closed) = &res.evanescent[name];
        assert!(same(sp, poly, coef), "{name}");
        assert_eq!(closed.agreed(), Some(flag == "closed]"), "{name}");
    }
    let detail = check_detail(RUN3, "four-dimensional limit of deltaS is b-closed");
    assert_eq!(integers(&detail), vec![res.closure_rank as i64]);
    let detail = check_detail(RUN3, "deltaS spanned by field and parameter directions");
    assert_eq!(integers(&detail)[0] as usize, res.directions.len());
    assert!(res.unmatched_directions.is_empty());
    assert_eq!(
        res.fit_rows as i64,
        integers(&check_detail(
            RUN3,
            "ghost-number-0 poles in the span of the singular basis"
        ))[0]
    );
    let fitted = res.functional(&ctx).unwrap();
    let store = "golden/sm_store.json.gz";
    assert!(
        equal_value(&model, &fitted, &stored_unit(&model, store, "deltaS1", -1)),
        "deltaS1"
    );
    assert!(
        equal_value(
            &model,
            &bd(&model, &fitted),
            &stored_unit(&model, store, "bd_deltaS1", -1)
        ),
        "bd_deltaS1"
    );
}

#[test]
#[ignore = "slow (the three-family breaking with its reconstruction)"]
fn three_family_breaking_equals_the_oracle() {
    let (model, q, n, s) = three_families();
    let nlen = n.len();
    let ctx = OrderContext::new(&model, 1, q, Some(n), Some(s)).unwrap();
    let (_, x) = order_data(&model, "golden/sm_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let res = match_breaking(&ctx, &data, true, 6).unwrap();
    assert!(res.closed && !res.anomaly.anomalous());
    assert_eq!(
        integers(&check_detail(RUN3, "no anomaly (X in b(span Q))"))[0] as usize,
        res.anomaly.image_rank
    );
    assert_eq!(res.anomaly.complement.len(), nlen - res.anomaly.image_rank);
    assert_eq!(
        integers(&check_detail(RUN3, "b X = 0"))[0] as usize,
        res.closure_rows
    );
    let run = run_results(RUN3);
    let polys = res.polynomials.unwrap();
    assert_eq!(
        polys.values().filter(|p| !p.is_empty()).count() as u64,
        run["breaking"]["nonzero"].as_u64().unwrap()
    );
    let bad = mismatches(
        &ctx.space,
        &polys,
        run["breaking"]["coefficients"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "X_1 components: {bad:#?}");
}

/// In the one-family store the Yukawa part of the
/// Higgs kinetic counterterm is `-(T/eps)(pbar^2 + (2/3) phat^2)`, `T = 3 y_u^2
/// + 3 y_d^2 + y_e^2` (evanescent weight 2/3): the `[H Hdag]` part of `C` with
/// every non-Yukawa parameter set to zero equals `T (K + (2/3) Khat)` with `K`
/// the barred kinetic element `Q19[H Hdag]` of `Q` (the coefficient of its
/// continuation in `C` is `+T`; the closed evanescent `E8 = P(K) - K` takes the
/// hatted part of the continuation back out) and `Khat` its hatted copy `E4[H Hdag]`.
fn higgs_kinetic_yukawa_part(
    model: &Model,
    fitted: &feynkit_renorm::functional::LocalFunctional,
    q: &[feynkit_renorm::matching::Element],
    elements: &[feynkit_renorm::matching::Element],
) {
    use feynkit_renorm::functional::{LocalFunctional, coupling, parameter};
    use symbolica::atom::{Atom, AtomCore};
    let fields = model.fields();
    let part = fitted.density().restricted(&["H", "Hdag"]).unwrap();
    let mut zero: Vec<symbolica::atom::Symbol> = ["G", "W", "B"]
        .iter()
        .map(|f| coupling(model, f).unwrap())
        .collect();
    zero.extend(
        ["lambda", "m2"]
            .iter()
            .map(|p| parameter(model, p).unwrap()),
    );
    let yuk = part
        .map_coefficients(fields, |c| {
            let mut c = c.clone();
            for z in &zero {
                c = c
                    .replace(Atom::var(*z).to_pattern())
                    .with(Atom::num(0).to_pattern());
            }
            c.expand()
        })
        .unwrap();
    let y = |n: &str| Atom::var(parameter(model, n).unwrap());
    let t = (Atom::num(3) * y("y_u").pow(Atom::num(2))
        + Atom::num(3) * y("y_d").pow(Atom::num(2))
        + y("y_e").pow(Atom::num(2)))
    .expand();
    let find = |set: &[feynkit_renorm::matching::Element], n: &str| {
        set.iter()
            .find(|e| e.name == n)
            .unwrap()
            .functional
            .density()
            .clone()
    };
    // the barred (four-dimensional) element of Q, not its continuation
    let k = find(q, "Q19[H Hdag]");
    let khat = find(elements, "E4[H Hdag]");
    let two_thirds = Atom::num(2) / Atom::num(3);
    let expected =
        &k.scale(fields, &t).unwrap() + &khat.scale(fields, &(&t * &two_thirds)).unwrap();
    let a = LocalFunctional::integrate(yuk).unwrap();
    let b = LocalFunctional::integrate(expected).unwrap();
    assert!(!a.is_zero());
    assert!(
        equal_value(model, &a, &b),
        "the Yukawa part of the Higgs kinetic counterterm"
    );
    // negative control: evanescent weight 1 instead of 2/3 is detected
    let wrong = LocalFunctional::integrate(
        &k.scale(fields, &t).unwrap() + &khat.scale(fields, &t).unwrap(),
    )
    .unwrap();
    assert!(!equal_value(model, &a, &wrong));
}

// ------------------------------------------------------------------------------------------ toy_flavour (two generations)

const TOY: &str = "runs/toy_flavour.json.gz";

fn toy() -> (Model, Basis) {
    let model = Model::builtin("toy_flavour").unwrap();
    let q = oracle_basis(&model, "bases/toy_flavour_counterterm_Q.json.gz");
    (model, q)
}

/// The flavoured toy of the oracle: the singular counterterm from its frozen
/// order data on the oracle's `Q` and the crate's evanescent operators;
/// coefficients, constants (flavour tensors, complex reconstruction), beta
/// functions, anomalous dimensions and evanescent coefficients equal to the
/// oracle's run.
#[test]
fn toy_flavour_singular_counterterm_equals_the_oracle() {
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    // the evanescent elements are in HATTED form: every monomial carries a hatted object
    for e in s.elements.iter().filter(|e| e.evanescent) {
        let monomials = e.functional.density().monomials().unwrap();
        assert!(!monomials.is_empty(), "{}", e.name);
        for m in monomials {
            assert!(
                feynkit_renorm::functional::is_evanescent(symbolica::atom::AtomCore::as_atom_view(
                    &m.coefficient
                )),
                "{}: a monomial without a hatted object",
                e.name
            );
        }
    }
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, _) = order_data(&model, "golden/toy_flavour_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c), None).unwrap();
    let res = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap();
    let run = run_results(TOY);
    let sp = &ctx.space;
    let bad = mismatches(
        sp,
        &res.coefficients,
        run["singular_coefficients"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "singular coefficients: {bad:#?}");
    let bad = tensor_mismatches(sp, &res.matrices(), run["constants"].as_object().unwrap());
    assert!(bad.is_empty(), "constants: {bad:#?}");
    let bad = tensor_mismatches(
        sp,
        &beta_functions(&res, 1),
        run["beta"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "beta functions: {bad:#?}");
    let bad = tensor_mismatches(
        sp,
        &anomalous_dimensions(&res, 1),
        run["gamma"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "anomalous dimensions: {bad:#?}");
    let ev = run["evanescent"].as_object().unwrap();
    assert_eq!(res.evanescent.len(), ev.len());
    for (name, text) in ev {
        let (coef, flag) = text.as_str().unwrap().split_once(" [").unwrap();
        let (poly, closed) = &res.evanescent[name];
        assert!(same(sp, poly, coef), "{name}");
        assert_eq!(closed.agreed(), Some(flag == "closed]"), "{name}");
    }
    assert_eq!(
        integers(&check_detail(
            TOY,
            "four-dimensional limit of deltaS is b-closed"
        )),
        vec![res.closure_rank as i64]
    );
    assert_eq!(
        integers(&check_detail(
            TOY,
            "deltaS spanned by field and parameter directions"
        ))[0] as usize,
        res.directions.len()
    );
    assert!(res.unmatched_directions.is_empty());
    assert_eq!(
        res.fit_rows as i64,
        integers(&check_detail(
            TOY,
            "ghost-number-0 poles in the span of the singular basis"
        ))[0]
    );
}

/// Data with an operator the basis does not contain (an evanescent element
/// removed from the basis, its operator added to `C`) are refused naming its
/// class, never fitted silently.
#[test]
fn toy_flavour_data_outside_the_basis_are_refused() {
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let extra = s.elements.iter().find(|e| e.evanescent).unwrap().clone();
    // drop one evanescent element from the basis: the data keep its operator
    let reduced: Vec<_> = s
        .elements
        .iter()
        .filter(|e| e.name != extra.name)
        .cloned()
        .collect();
    let ctx = OrderContext::new(&model, 1, q, None, Some(Basis::new(reduced).unwrap())).unwrap();
    let (c, _) = order_data(&model, "golden/toy_flavour_order_data.json.gz");
    let mut cc = c.density().clone();
    cc = &cc + extra.functional.density();
    let c2 = feynkit_renorm::functional::LocalFunctional::integrate(cc).unwrap();
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c2), None).unwrap();
    let err = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap_err();
    // refused by the fit (D = 6 rows) or by the verification (D = 8, 10), naming the class
    assert!(
        matches!(&err, MatchingError::NotInSpan { classes, .. } | MatchingError::Verification { classes, .. }
            if classes.contains(&extra.classes[0])),
        "{err}"
    );
}

/// A fit is verified in dimensions that are not among its fit dimensions. An
/// operator whose coefficient is `d - 6` vanishes on every row of the fit (`D =
/// 6`) and is accepted by the fit; the verification on independent samples in
/// `D = 8, 10` refuses it, naming its class and the dimensions.
#[test]
fn an_operator_invisible_in_the_fit_dimension_is_refused_by_the_verification() {
    use symbolica::atom::Atom;
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let extra = s.elements.iter().find(|e| e.evanescent).unwrap().clone();
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, _) = order_data(&model, "golden/toy_flavour_order_data.json.gz");
    let d = Atom::var(feynkit_renorm::functional::heads().d);
    let hidden = extra
        .functional
        .density()
        .scale(model.fields(), &(d - Atom::num(6)))
        .unwrap();
    let c2 = feynkit_renorm::functional::LocalFunctional::integrate(c.density() + &hidden).unwrap();
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c2), None).unwrap();
    let err = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap_err();
    assert!(
        matches!(&err, MatchingError::Verification { classes, dimensions, .. }
            if classes.contains(&extra.classes[0]) && dimensions == &vec![8, 10]),
        "{err}"
    );
}

/// `constant_matrices` on a non-self-conjugate structure `W` (no order-1
/// field direction has one; from order 2 on they occur, `[y_u y_u^dag y_d
/// y_d^dag]`): `(W + W^dag)/2` (part +1) puts `c/2` on `W` and on `W^dag`, `i (W
/// - W^dag)/2` (part -1) puts `i c/2` on `W` and `-i c/2` on `W^dag`; a
/// parameter direction keeps its structure with `c` (`i c` for part -1).
#[test]
fn constant_matrices_split_the_hermitian_and_antihermitian_parts() {
    use feynkit_renorm::{
        flavour::{Letter, Structure},
        functional::LocalFunctional,
        matching::{Direction, constant_matrices},
        params::GaussianRational,
    };
    use symbolica::domains::rational::Rational;
    let w = Structure {
        chains: vec![(
            0,
            vec![Letter {
                name: "y_a".into(),
                dagger: false,
            }],
            0,
        )],
        traces: vec![],
    };
    let (ws, wds) = (w.to_string(), w.conjugate().to_string());
    assert_ne!(ws, wds);
    let dir = |name: &str, kind: &str, part: i32| Direction {
        name: name.into(),
        kind: kind.into(),
        functional: LocalFunctional::default(),
        constant: "Z[L]".into(),
        structure: Some(w.clone()),
        part,
    };
    let c = |re: i64, im: i64| GaussianRational {
        re: Rational::from(re),
        im: Rational::from(im),
    };
    let poly = |g: GaussianRational| -> Polynomial { [(vec![2], g)].into_iter().collect() };
    let constants: BTreeMap<String, Polynomial> = [
        ("h".to_owned(), poly(c(6, 0))),
        ("a".to_owned(), poly(c(4, 0))),
        ("p".to_owned(), poly(c(2, 0))),
    ]
    .into_iter()
    .collect();
    let m = constant_matrices(&[dir("h", "field", 1), dir("a", "field", -1)], &constants);
    let per = &m["Z[L]"];
    // W: 6/2 + i 4/2; W^dag: 6/2 - i 4/2
    assert_eq!(per[&ws][&vec![2]], c(3, 2));
    assert_eq!(per[&wds][&vec![2]], c(3, -2));
    let m = constant_matrices(&[dir("p", "parameter", -1)], &constants);
    assert_eq!(m["Z[L]"][&ws][&vec![2]], c(0, 2));
    assert!(!m["Z[L]"].contains_key(&wds));
}
