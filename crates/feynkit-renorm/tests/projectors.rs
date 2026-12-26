//! Complete barred structure sets per class at the top order, their Gram
//! matrices, the projected tree rules of the bases and the projected solve.
//!
//! The independent count of the channels per class of the top-order class
//! set (characters and an explicit kernel, computed outside this crate) is
//! read from `tests/fixtures/projectors/rc_channels.json`; the bases, the
//! order-1 data and the oracle's order-1 results from the fixtures of the
//! matching tests (`tests/matching_support`). No count is typed into a test.

mod matching_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    brst::Brst,
    classes,
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::heads,
    matching::{Basis, FunctionalData, OrderContext, linalg},
    projectors::{
        ClassShape, Draws, Projector, ProjectorError, SolveMode, StructureSet, completeness,
        counting::invariants,
        projected_solve,
        projection::{permute_vertex_vector, reconstruction_defect},
    },
    readout::Readout,
    spec::Model,
};
use matching_support::*;
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    coefficient::CoefficientView,
};

/// One class of the independent count.
struct Counted {
    class: Vec<String>,
    per_k: BTreeMap<usize, (u64, u64, Option<u64>)>,
    channels: usize,
}

fn counted() -> Vec<Counted> {
    let doc = json("projectors/rc_channels.json");
    doc["classes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| Counted {
            class: c["class"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect(),
            per_k: c["per_k"]
                .as_object()
                .unwrap()
                .iter()
                .map(|(k, v)| {
                    (
                        k.parse().unwrap(),
                        (
                            v["characters"].as_u64().unwrap(),
                            v["kernel"].as_u64().unwrap(),
                            v["even"].as_u64(),
                        ),
                    )
                })
                .collect(),
            channels: c["channels"].as_u64().unwrap() as usize,
        })
        .collect()
}

fn canonical(model: &Model, class: &[String]) -> Vec<String> {
    classes::canonical(model, class)
}

/// Completeness of one class against the independent count; returns the
/// number of channels.
fn check_class(model: &Model, c: &Counted) -> usize {
    let f = PrimeField::standard();
    let class = canonical(model, &c.class);
    let set = StructureSet::build(model, &class, &f).unwrap();
    let comp = completeness(&set).unwrap();
    assert!(comp.complete(), "{:?}: {:#?}", c.class, comp);
    let ks: Vec<usize> = comp.per_k.iter().map(|x| x.k).collect();
    let want: Vec<usize> = c.per_k.keys().rev().copied().collect();
    assert_eq!(ks, want, "{:?}: degrees", c.class);
    for x in &comp.per_k {
        let (chars, kernel, even) = c.per_k[&x.k];
        assert_eq!(x.characters, chars, "{:?} k={}", c.class, x.k);
        assert_eq!(x.kernel as u64, kernel, "{:?} k={}", c.class, x.k);
        if let Some(e) = even {
            assert_eq!(
                x.rank_even,
                Some(e as usize),
                "{:?} k={}: parity-even",
                c.class,
                x.k
            );
            assert_eq!(
                x.characters_even,
                Some(e),
                "{:?} k={}: parity-even characters",
                c.class,
                x.k
            );
        }
    }
    assert_eq!(comp.channels(), c.channels, "{:?}", c.class);
    // the Gram matrix is numeric and non-singular on a second prime as well
    assert!(
        set.over(&PrimeField::second())
            .unwrap()
            .gram_nonsingular()
            .unwrap()
    );
    comp.channels()
}

const SAMPLE: [&str; 8] = [
    "W W",
    "Q Qbar",
    "L Ebar Hdag",
    "gh_W L src_L",
    "W gh_W",
    "B B gh_B",
    "W W W gh_W",
    "H Hdag",
];

fn sample_classes() -> Vec<Counted> {
    counted()
        .into_iter()
        .filter(|c| SAMPLE.contains(&c.class.join(" ").as_str()))
        .collect()
}

#[test]
fn representative_classes_are_complete_by_characters_and_the_generator_kernel() {
    let model = Model::builtin("sm_one_family").unwrap();
    let sample = sample_classes();
    assert_eq!(sample.len(), SAMPLE.len());
    for c in &sample {
        check_class(&model, c);
    }
}

#[test]
#[ignore = "slow (102 classes, kernels of the generators)"]
fn every_class_of_the_top_order_set_is_complete_one_family() {
    let model = Model::builtin("sm_one_family").unwrap();
    let all = counted();
    let total: usize = all.iter().map(|c| check_class(&model, c)).sum();
    assert_eq!(total, all.iter().map(|c| c.channels).sum::<usize>());
    // the check classes outside the set (five legs included: beyond the independent count's kernel check)
    let f = PrimeField::standard();
    for class in [
        vec!["W", "gh_W", "L", "Lbar"],
        vec!["gh_W", "Q", "Ubar", "H"],
        vec!["G", "G", "G"],
        vec!["G", "G", "G", "G"],
        vec!["G", "G", "W", "gh_W", "B"],
    ] {
        let class: Vec<String> = canonical(
            &model,
            &class.into_iter().map(String::from).collect::<Vec<_>>(),
        );
        let set = StructureSet::build(&model, &class, &f).unwrap();
        let comp = completeness(&set).unwrap();
        assert!(comp.complete(), "{class:?}: {comp:#?}");
        println!(
            "CHECK_CLASS {class:?} channels={} eps={} per_k={:?}",
            comp.channels(),
            set.channels().iter().filter(|c| c.parity_odd).count(),
            comp.per_k
                .iter()
                .map(|x| (x.k, x.characters, x.kernel, x.characters_even))
                .collect::<Vec<_>>()
        );
    }
}

#[test]
#[ignore = "slow (102 classes, kernels of the generators)"]
fn every_class_of_the_top_order_set_is_complete_three_families() {
    let model = Model::builtin("sm").unwrap();
    let all = counted();
    let total: usize = all.iter().map(|c| check_class(&model, c)).sum();
    assert_eq!(total, all.iter().map(|c| c.channels).sum::<usize>());
}

// ------------------------------------------------------------------------------------- refusals

fn replace_head(expr: &Atom, from: symbolica::atom::Symbol, to: symbolica::atom::Symbol) -> Atom {
    let x = Atom::var(symbolica::symbol!("x__"));
    let y = Atom::var(symbolica::symbol!("y__"));
    let pat = symbolica::atom::FunctionBuilder::new(from)
        .add_arg(&x)
        .finish();
    let rhs = symbolica::atom::FunctionBuilder::new(to)
        .add_arg(&x)
        .finish();
    let _ = y;
    expr.replace(pat.to_pattern()).with(rhs.to_pattern())
}

#[test]
fn a_full_or_hatted_object_in_a_projector_is_refused_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let h = heads();
    for (class, from, to, name) in [
        (vec!["W", "W"], h.gbar, h.g, "g"),
        (vec!["W", "W"], h.gbar, h.ghat, "ghat"),
        (vec!["Qbar", "Q"], h.gammabar, h.gamma, "gamma"),
        (vec!["Qbar", "Q"], h.gammabar, h.gammahat, "gammahat"),
    ] {
        let class: Vec<String> = class.into_iter().map(String::from).collect();
        let set = StructureSet::build(&model, &class, &f).unwrap();
        let mut channels = set.channels().to_vec();
        let i = channels
            .iter()
            .position(|c| replace_head(&c.expression, from, to) != c.expression)
            .expect("a channel with the head");
        channels[i].expression = replace_head(&channels[i].expression, from, to);
        let err = StructureSet::from_channels(set.shape.clone(), &f, channels).unwrap_err();
        assert!(
            matches!(&err, ProjectorError::NotBarred { head, .. } if head == name),
            "{err}"
        );
    }
    // a momentum or d in a projector: refused by name as well
    let class: Vec<String> = vec!["W".into(), "W".into()];
    let set = StructureSet::build(&model, &class, &f).unwrap();
    let mut channels = set.channels().to_vec();
    channels[0].expression = &channels[0].expression * Atom::var(h.d);
    let err = StructureSet::from_channels(set.shape.clone(), &f, channels).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::NotBarred { head, .. } if head == "d"),
        "{err}"
    );
}

// ------------------------------------------------------------------------------------- negative controls

/// The vertex-function vector of degree `k` of a random combination of the
/// functionals (independent of the set: fingerprints of the basis).
fn random_vertex_vector(
    proj: &Projector,
    funcs: &[feynkit_renorm::functional::LocalFunctional],
    k: usize,
) -> Vec<u64> {
    let f = &proj.set.field;
    let mut total: Option<Vec<u64>> = None;
    for (a, func) in funcs.iter().enumerate() {
        let c = proj.functional_coefficients(func, 0).unwrap();
        let v = proj.block_vector(&c, k);
        let w = f.int(3 + 7 * a as i64);
        total = Some(match total {
            None => v.iter().map(|x| f.mul(*x, w)).collect(),
            Some(t) => t
                .iter()
                .zip(&v)
                .map(|(x, y)| f.add(*x, f.mul(*y, w)))
                .collect(),
        });
    }
    total.unwrap()
}

fn parity_odd_part(set: &StructureSet, k: usize, v: &[u64]) -> bool {
    // components with an odd number of spatial Lorentz indices (legs and monomial)
    let shape = &set.shape;
    let monos = set.monomials(k);
    let nm = monos.len();
    (0..shape.ld_size()).any(|c| {
        let comps = shape.ld_components(c);
        monos.iter().enumerate().any(|(mi, m)| {
            let spatial = comps
                .iter()
                .zip(&shape.kinds)
                .filter(|(x, kd)| **kd == feynkit_renorm::projectors::SlotKind::Vector && **x != 0)
                .count()
                + m.iter().filter(|x| *x % 4 != 0).count();
            spatial % 2 == 1 && v[c * nm + mi] != 0
        })
    })
}

#[test]
fn a_set_with_one_channel_removed_fails_every_completeness_test() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let n = oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz");
    let q = oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz");
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    for (class, basis, which) in [
        (vec!["W", "W", "W", "gh_W"], &n, "gbar"),
        (vec!["W", "W", "W", "gh_W"], &n, "eps"),
        (vec!["Qbar", "Q"], &q, "chain"),
    ] {
        let class: Vec<String> = canonical(
            &model,
            &class.into_iter().map(String::from).collect::<Vec<_>>(),
        );
        let set = StructureSet::build(&model, &class, &f).unwrap();
        assert!(completeness(&set).unwrap().complete());
        let i = set
            .channels()
            .iter()
            .position(|c| match which {
                "gbar" => !c.parity_odd && !c.chiral,
                "eps" => c.parity_odd,
                _ => c.chiral,
            })
            .unwrap();
        let k = set.channels()[i].k;
        let cut = set.without(i);
        let comp = completeness(&cut).unwrap();
        assert!(!comp.complete(), "{class:?} without {which}");
        let bad = comp.per_k.iter().find(|x| x.k == k).unwrap();
        assert_ne!(
            bad.rank as u64, bad.characters,
            "{class:?} without {which}: count"
        );
        assert!(!bad.spans, "{class:?} without {which}: span");
        // the inverse-Gram reconstruction on a vertex function of the basis
        let funcs: Vec<_> = basis
            .elements
            .iter()
            .filter(|e| e.classes.contains(&class))
            .map(|e| e.functional.clone())
            .collect();
        assert!(!funcs.is_empty());
        let proj = Projector::new(&set, &fp).unwrap();
        let v = random_vertex_vector(&proj, &funcs, k);
        if which == "eps" {
            assert!(
                parity_odd_part(&set, k, &v),
                "the root has a parity-odd part"
            );
        }
        assert_eq!(reconstruction_defect(&set, k, &v).unwrap(), 0, "{class:?}");
        assert!(
            reconstruction_defect(&cut, k, &v).unwrap() > 0,
            "{class:?} without {which}"
        );
    }
}

#[test]
fn the_generator_kernel_contains_the_vertex_functions_mirrors() {
    // the mirrors span the same number of invariants as the kernel: Gram non-singular
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let set = StructureSet::build(&model, &["W", "W", "W", "gh_W"], &f).unwrap();
    for k in set.shape.ks() {
        let g = set.gram(k);
        assert_eq!(linalg::rank(&f, &g), g.len());
        assert_eq!(invariants(&set.shape, &f, k, false).unwrap().len(), g.len());
    }
    // a duplicated channel makes the Gram matrix singular (control of the check)
    let mut channels = set.channels().to_vec();
    channels.push(channels[0].clone());
    let err = StructureSet::from_channels(set.shape.clone(), &f, channels.clone()).unwrap_err();
    assert!(
        err.to_string()
            .contains("depend on the channels before them"),
        "{err}"
    );
    let dup =
        StructureSet::control_from_channels(set.shape.clone(), &f, channels, "a channel twice")
            .unwrap();
    assert!(!dup.gram_nonsingular().unwrap());
}

// ------------------------------------------------------------------------------------- permutations

#[test]
fn permuted_projectors_pair_with_the_permuted_vertex_functions() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let n = oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz");
    let q = oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz");
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    for (class, perm, basis) in [
        (vec!["G", "G"], vec![1, 0], &q),
        (vec!["W", "W", "W", "gh_W"], vec![1, 2, 0, 3], &n),
        (vec!["gh_G", "gh_G", "src_gh_G"], vec![1, 0, 2], &q),
    ] {
        let class: Vec<String> = canonical(
            &model,
            &class.into_iter().map(String::from).collect::<Vec<_>>(),
        );
        let set = StructureSet::build(&model, &class, &f).unwrap();
        let ps = set.permuted(&perm).unwrap();
        let proj = Projector::new(&set, &fp).unwrap();
        let sign = proj.fermi_sign(&perm);
        // by coordinates, on the mirrors (not symmetric under the permutation)
        for k in set.shape.ks() {
            for j in set.of_degree(k) {
                let sx = permute_vertex_vector(&set, k, set.mirror(j), &perm, sign).unwrap();
                for i in set.of_degree(k) {
                    let lhs = linalg::mat_vec(&f, &[ps.projector(i).to_vec()], set.mirror(j))[0];
                    let rhs = linalg::mat_vec(&f, &[set.projector(i).to_vec()], &sx)[0];
                    assert_eq!(lhs, rhs, "{class:?} {perm:?} channel {i} mirror {j}");
                }
            }
        }
        // on the vertex functions of the basis, with the Lorentz-Dirac data and
        // the momenta permuted by the samples (an independent route)
        let pproj = Projector::new(&ps, &fp).unwrap();
        let mut nonzero = false;
        for e in basis.elements.iter().filter(|e| e.classes.contains(&class)) {
            let eval =
                |s: &feynkit_renorm::fingerprint::Samples| Ok(fp.functional(&e.functional, s)?);
            let a = proj.rows_with(Draws(2), Some(&perm), eval).unwrap();
            let b = pproj.rows_with(Draws(2), None, eval).unwrap();
            assert_eq!(a, b, "{class:?} {}", e.name);
            nonzero |= a.iter().any(|x| *x != 0);
        }
        assert!(nonzero, "{class:?}");
        // a permutation of different fields is refused by name
        if class.len() == 4 {
            assert!(matches!(
                set.permuted(&[3, 1, 2, 0]),
                Err(ProjectorError::Permutation { .. })
            ));
        }
    }
}

#[test]
fn the_channel_list_names_every_channel_with_its_gram_block() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let set = StructureSet::build(&model, &["W", "W", "W", "gh_W"], &f).unwrap();
    let list = set.channel_list();
    assert_eq!(list["format"], "feynkit-renorm.projectors/1");
    assert_eq!(
        list["channels"].as_array().unwrap().len(),
        set.channels().len()
    );
    assert_eq!(
        list["channels"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|c| c["parity_odd"] == true)
            .count(),
        set.channels().iter().filter(|c| c.parity_odd).count()
    );
    assert!(list["gram"]["1"].is_array());
    assert!(list["legs"][3]["slot"] == "none");
}

// ------------------------------------------------------------------------------------- the solve

/// The image of a printed polynomial of the oracle at a point of small
/// integers (`values`: plain names).
fn value_at(f: &PrimeField, i: u64, text: &str, values: &[(String, i64)]) -> u64 {
    let mut a = parse(text);
    for (name, v) in values {
        let var = Atom::parse(
            name.replace("conj:", "conj_"),
            "feynkit_renorm_p6test",
            symbolica::parser::ParseSettings::symbolica(),
        )
        .unwrap();
        a = a.replace(var.to_pattern()).with(Atom::num(*v).to_pattern());
    }
    let a = a.expand();
    let AtomView::Num(n) = a.as_view() else {
        panic!("{text} at the point is not a number: {a}");
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(nr, dr, ni, di) => {
            let re = f.div(f.int(nr), f.int(dr)).unwrap();
            let im = f.div(f.int(ni), f.int(di)).unwrap();
            f.add(re, f.mul(im, i))
        }
        CoefficientView::Large(re, im) => f.add(
            f.rational(&re.to_rat()).unwrap(),
            f.mul(f.rational(&im.to_rat()).unwrap(), i),
        ),
        _ => panic!("{text}"),
    }
}

struct Family {
    model: Model,
    q: Basis,
    n: Basis,
    data: &'static str,
    run: &'static str,
}

fn family(three: bool) -> Family {
    if three {
        let model = Model::builtin("sm").unwrap();
        Family {
            q: oracle_basis(&model, "bases/sm_counterterm_Q.json.gz"),
            n: oracle_basis(&model, "bases_rows/n3.json.gz"),
            model,
            data: "golden/sm_order_data.json.gz",
            run: "matching/sm_run.json.gz",
        }
    } else {
        let model = Model::builtin("sm_one_family").unwrap();
        Family {
            q: oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz"),
            n: oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz"),
            model,
            data: "golden/sm_one_family_order_data.json.gz",
            run: "runs/sm_one_family.json.gz",
        }
    }
}

/// The projected solve on the classes `classes` of ghost number `g` (set P's
/// classes or a part of them): the rank of every class's projected rules
/// equals its structure count, the residual is exactly zero, and the
/// solution equals the oracle's order-1 fit (the fit of the order-1 matching) at a
/// point of the parameters; returns the number of compared elements. With
/// `identity` (ghost number 0 only), the physical pole identity on those
/// ghost-number-1 classes adds rows: the projected rules of `b Q` against
/// `-pole(1) = V_{b_d C}` (`P V_{b_d S} = V_{b P S}` at `D = 4`).
fn projected_fit(
    fam: &Family,
    classes_in: &[Vec<String>],
    g: i32,
    identity: &[Vec<String>],
) -> usize {
    let model = &fam.model;
    let f = PrimeField::standard();
    let ctx = OrderContext::new(model, 1, fam.q.clone(), Some(fam.n.clone()), None).unwrap();
    let names: Vec<String> = ctx.space.names().to_vec();
    let point: Vec<u64> = (0..names.len()).map(|k| 3 + 2 * k as u64).collect();
    let values = ctx.space.values(&point);
    let small: Vec<(String, i64)> = values
        .iter()
        .map(|(n, v)| {
            let feynkit_renorm::fingerprint::Value::Scalar(r) = v else {
                panic!("scalar")
            };
            (n.clone(), r.to_string().parse::<i64>().unwrap())
        })
        .collect();
    let fp = Fingerprinter::new(model, f.clone(), 4)
        .unwrap()
        .with_values(values.iter().map(|(n, v)| (n.as_str(), v.clone())))
        .unwrap();
    let i = fp.representation().i();
    let (c, x) = order_data(model, fam.data);
    let brst = Brst::new(model);
    let (basis, data, readout, sign, key) = if g == 0 {
        (
            &fam.q,
            FunctionalData::one_loop(&brst, Some(c), None).unwrap(),
            Readout::pole(1).unwrap(),
            -1i64,
            "singular_coefficients",
        )
    } else {
        (
            &fam.n,
            FunctionalData::one_loop(&brst, None, Some(x)).unwrap(),
            Readout::finite(),
            1,
            "breaking",
        )
    };
    let counts: BTreeMap<Vec<String>, usize> = ctx
        .structure_counts(g)
        .unwrap()
        .into_iter()
        .map(|(c, n)| (c, n - ctx.margin))
        .collect();
    let funcs = basis.functionals();
    let mut support: Vec<Vec<Vec<String>>> =
        basis.elements.iter().map(|e| e.classes.clone()).collect();
    let mut rows = Vec::new();
    for cls in classes_in {
        let class = canonical(model, cls);
        let set = StructureSet::build(model, &class, &f).unwrap();
        let proj = Projector::new(&set, &fp).unwrap();
        let cols: Vec<usize> = (0..funcs.len())
            .filter(|a| support[*a].contains(&class))
            .collect();
        let sub: Vec<_> = cols.iter().map(|a| funcs[*a].clone()).collect();
        let (draws, m_sub, rank) = proj.stable_rows(&sub, 2, 24).unwrap();
        assert_eq!(
            rank, counts[&class],
            "{class:?}: rank of the projected rules"
        );
        let mut s = proj.data_rows(&data, &readout, draws).unwrap();
        if sign < 0 {
            s = s.into_iter().map(|v| f.neg(v)).collect();
        }
        let m: Vec<Vec<u64>> = m_sub
            .iter()
            .map(|row| {
                let mut full = vec![0; funcs.len()];
                for (a, v) in cols.iter().zip(row) {
                    full[*a] = *v;
                }
                full
            })
            .collect();
        rows.push((class, m, s));
    }
    if !identity.is_empty() {
        assert_eq!(g, 0);
        let bq = ctx.b_images(&fam.q).unwrap();
        for cls in identity {
            let class = canonical(model, cls);
            let set = StructureSet::build(model, &class, &f).unwrap();
            let proj = Projector::new(&set, &fp).unwrap();
            let probe = fp.samples(&class, 3, 99).unwrap();
            let cols: Vec<usize> = (0..bq.len())
                .filter(|a| {
                    fp.functional(&bq[*a], &probe)
                        .unwrap()
                        .iter()
                        .any(|v| *v != 0)
                })
                .collect();
            for a in &cols {
                support[*a].push(class.clone());
            }
            let sub: Vec<_> = cols.iter().map(|a| bq[*a].clone()).collect();
            let (draws, m_sub, _) = proj.stable_rows(&sub, 2, 24).unwrap();
            let s: Vec<u64> = proj
                .data_rows(&data, &readout, draws)
                .unwrap()
                .into_iter()
                .map(|v| f.neg(v))
                .collect();
            let m: Vec<Vec<u64>> = m_sub
                .iter()
                .map(|row| {
                    let mut full = vec![0; funcs.len()];
                    for (a, v) in cols.iter().zip(row) {
                        full[*a] = *v;
                    }
                    full
                })
                .collect();
            rows.push((class, m, s));
        }
    }
    let run = run_results(fam.run);
    let printed = if g == 0 {
        run[key].as_object().unwrap().clone()
    } else {
        run[key]["coefficients"].as_object().unwrap().clone()
    };
    let fit: Vec<u64> = basis
        .elements
        .iter()
        .map(|e| {
            printed
                .get(&e.name)
                .map_or(0, |t| value_at(&f, i, t.as_str().unwrap(), &small))
        })
        .collect();
    // the projected tree rules reproduce the order-1 fit on every class: M y_fit = s exactly
    for (class, m, s) in &rows {
        assert_eq!(&linalg::mat_vec(&f, m, &fit), s, "{class:?}: M y_fit != s");
    }
    // the over-determined solve on these classes alone: exact residual, the determined
    // coordinates equal to the fit, the rest reported
    let mode = if identity.is_empty() {
        SolveMode::Partial {
            reason: "the classes of one ghost number alone",
        }
    } else {
        SolveMode::Unique
    };
    let sol = projected_solve(&f, &rows, &basis.names(), &support, "test", mode).unwrap();
    assert!(sol.exact(), "residual on {:?}", sol.failing());
    let mut compared = 0;
    for (a, e) in basis.elements.iter().enumerate() {
        if sol.unfixed.contains(&e.name) || sol.undetermined.contains(&e.name) {
            continue;
        }
        assert_eq!(sol.y[a], fit[a], "{}", e.name);
        compared += 1;
    }
    if !identity.is_empty() {
        // the top-order set with the pole identity fixes every element (unique)
        assert!(
            sol.unfixed.is_empty() && sol.undetermined.is_empty(),
            "{:?} {:?}",
            sol.unfixed,
            sol.kernels
        );
    }
    println!(
        "PROJECTED_FIT g={g} classes={} elements={} compared={compared} unfixed={} undetermined={} kernels={:?}",
        rows.len(),
        basis.len(),
        sol.unfixed.len(),
        sol.undetermined.len(),
        sol.kernels
    );
    compared
}

fn set_p(g: i32) -> Vec<Vec<String>> {
    let model = Model::builtin("sm_one_family").unwrap();
    counted()
        .into_iter()
        .filter(|c| {
            let gh: i32 = c
                .class
                .iter()
                .map(|n| model.fields().field(n).unwrap().ghost_number)
                .sum();
            gh == g
        })
        .map(|c| c.class)
        .collect()
}

#[test]
fn the_projected_solve_reproduces_the_order_one_fit_on_two_point_classes() {
    let fam = family(false);
    let two: Vec<Vec<String>> = set_p(0).into_iter().filter(|c| c.len() == 2).collect();
    assert!(projected_fit(&fam, &two, 0, &[]) > 0);
}

#[test]
#[ignore = "slow (every ghost-number-0 class of the top-order set, one family)"]
fn the_projected_solve_reproduces_the_singular_fit_one_family() {
    projected_fit(&family(false), &set_p(0), 0, &[]);
    projected_fit(&family(false), &set_p(0), 0, &set_p(1));
}

#[test]
#[ignore = "slow (every ghost-number-1 class of the top-order set, one family)"]
fn the_projected_solve_reproduces_the_breaking_one_family() {
    projected_fit(&family(false), &set_p(1), 1, &[]);
}

#[test]
#[ignore = "slow (every ghost-number-0 class of the top-order set, three families)"]
fn the_projected_solve_reproduces_the_singular_fit_three_families() {
    projected_fit(&family(true), &set_p(0), 0, &[]);
    projected_fit(&family(true), &set_p(0), 0, &set_p(1));
}

#[test]
#[ignore = "slow (every ghost-number-1 class of the top-order set, three families)"]
fn the_projected_solve_reproduces_the_breaking_three_families() {
    projected_fit(&family(true), &set_p(1), 1, &[]);
}

#[test]
fn a_basis_with_one_element_removed_leaves_a_residual_on_a_synthetic_class_sum() {
    let fam = family(false);
    let model = &fam.model;
    let f = PrimeField::standard();
    let fp = Fingerprinter::new(model, f.clone(), 4).unwrap();
    for cls in [
        vec!["W", "W"],
        vec!["Qbar", "Q"],
        vec!["W", "W", "W", "gh_W"],
    ] {
        let class = canonical(
            model,
            &cls.into_iter().map(String::from).collect::<Vec<_>>(),
        );
        let basis = if class.iter().any(|n| n.starts_with("gh_")) {
            &fam.n
        } else {
            &fam.q
        };
        let set = StructureSet::build(model, &class, &f).unwrap();
        let proj = Projector::new(&set, &fp).unwrap();
        let elems: Vec<_> = basis
            .elements
            .iter()
            .filter(|e| e.classes.contains(&class))
            .collect();
        let funcs: Vec<_> = elems.iter().map(|e| e.functional.clone()).collect();
        let (draws, m, rank) = proj.stable_rows(&funcs, 2, 24).unwrap();
        assert_eq!(
            rank,
            funcs.len(),
            "{class:?}: the class's elements are independent"
        );
        // synthetic class sum: every element with a non-zero weight
        let w: Vec<u64> = (0..funcs.len()).map(|a| f.int(5 + 3 * a as i64)).collect();
        let s = linalg::mat_vec(&f, &m, &w);
        let names: Vec<String> = elems.iter().map(|e| e.name.clone()).collect();
        let support = vec![vec![class.clone()]; funcs.len()];
        let full = projected_solve(
            &f,
            &[(class.clone(), m.clone(), s.clone())],
            &names,
            &support,
            "full",
            SolveMode::Unique,
        )
        .unwrap();
        assert!(full.exact());
        assert_eq!(full.y, w);
        for drop in 0..funcs.len() {
            let keep: Vec<usize> = (0..funcs.len()).filter(|a| *a != drop).collect();
            let m2 = linalg::columns(&m, &keep);
            let n2: Vec<String> = keep.iter().map(|a| names[*a].clone()).collect();
            // a unique solve refuses the non-zero residual by name; a partial solve returns it
            let err = projected_solve(
                &f,
                &[(class.clone(), m2.clone(), s.clone())],
                &n2,
                &support[1..],
                "cut",
                SolveMode::Unique,
            )
            .unwrap_err();
            assert!(
                matches!(&err, ProjectorError::Residual { classes, .. } if *classes == vec![class.clone()]),
                "{class:?} without {}: {err}",
                names[drop]
            );
            let sol = projected_solve(
                &f,
                &[(class.clone(), m2, s.clone())],
                &n2,
                &support[1..],
                "cut",
                SolveMode::Partial {
                    reason: "a control: one element removed",
                },
            )
            .unwrap();
            assert!(!sol.exact(), "{class:?} without {}", names[drop]);
            assert_eq!(sol.failing(), vec![class.clone()]);
        }
        let _ = draws;
    }
}

#[test]
fn the_shape_reads_slots_degrees_and_monomials() {
    let model = Model::builtin("sm_one_family").unwrap();
    let s = ClassShape::new(&model, &["W", "gh_W"]).unwrap();
    assert_eq!(s.ks(), vec![3, 1]);
    assert_eq!(s.monomials(3).len(), 20);
}

#[test]
fn data_of_the_wrong_degree_are_refused_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    let set = StructureSet::build(&model, &["W", "W"], &f).unwrap();
    let proj = Projector::new(&set, &fp).unwrap();
    // a term of momentum degree 1 in a class of weighted degree 2
    let monos: usize = (0..=2).map(|k| set.shape.monomials(k).len()).sum();
    let mut coeffs = vec![vec![0u64; monos]; set.shape.ld_size()];
    coeffs[0][1] = 1;
    assert!(matches!(
        proj.project(&coeffs),
        Err(ProjectorError::Degree { k: 1, .. })
    ));
    // values that are not a polynomial of degree 2 in the momenta
    let s = proj.samples(0, None).unwrap();
    let values: Vec<u64> = (0..s.n() as i64).map(|j| f.int(j * j * j + 1)).collect();
    assert!(matches!(
        proj.coefficients(&values),
        Err(ProjectorError::Polynomial { .. })
    ));
}

#[test]
fn a_projected_solve_with_a_kernel_is_refused_by_name_when_unique() {
    let f = PrimeField::standard();
    let class = vec!["W".to_string(), "W".to_string()];
    // two identical columns: no row separates them
    let m: Vec<Vec<u64>> = (1..=4u64).map(|r| vec![r, r]).collect();
    let s: Vec<u64> = (1..=4u64).map(|r| f.mul(r, 3)).collect();
    let names = vec!["a".to_string(), "b".to_string()];
    let support = vec![vec![class.clone()]; 2];
    let rows = [(class.clone(), m, s)];
    let err =
        projected_solve(&f, &rows, &names, &support, "kernel", SolveMode::Unique).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::Kernel { free, classes, .. } if free == &vec!["b".to_string()] && classes == &vec![class.clone()]),
        "{err}"
    );
    let sol = projected_solve(
        &f,
        &rows,
        &names,
        &support,
        "kernel",
        SolveMode::Partial {
            reason: "test of the kernel report",
        },
    )
    .unwrap();
    assert!(sol.exact());
    assert_eq!(sol.undetermined, names);
}

// ------------------------------------------------------------------------------------- refusals

/// `eta_mu` of the metric diag(+, -, -, -), written here (not taken from the package).
fn eta(mu: usize) -> i64 {
    if mu == 0 { 1 } else { -1 }
}

/// `eps^{abcd}` with `eps^{0123} = +1`, by the sign of the permutation (written here).
fn levi(v: [usize; 4]) -> i64 {
    let mut seen = [false; 4];
    for x in v {
        if seen[x] {
            return 0;
        }
        seen[x] = true;
    }
    let mut sign = 1;
    for i in 0..4 {
        for j in i + 1..4 {
            if v[i] > v[j] {
                sign = -sign;
            }
        }
    }
    sign
}

fn channel_index(set: &StructureSet, k: usize, name_part: &str) -> usize {
    let idx = set.of_degree(k);
    idx.iter()
        .position(|i| set.channels()[*i].name.ends_with(name_part))
        .unwrap_or_else(|| panic!("no channel {name_part} at k = {k}"))
}

/// The pairing convention of the exported channel list against vertex functions
/// written down by hand (covariant contractions of `eta` and `eps`, coefficients of
/// the momentum monomials): `W W` (`A (p.p)(e1.e2) + B (e1.p)(e2.p) + C (e1.e2)`) and
/// `W W W gh_W` (`eps_{mu nu rho sigma} e1 e2 e3 p1`, all indices lowered); the expected
/// projections and Gram entries are the contractions computed by hand:
/// `<g g_pp, .> = 16 A + 4 B`, `<g_1p g_2p, .> = 4 A + 10 B`, `<g, .> = 4 C`,
/// `<eps(e1,e2,e3,p1), eps-term> = sum eps^abcd eps_abcd = -24`.
#[test]
fn the_exported_pairing_matches_vertex_functions_written_by_hand() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    let int = |x: i64| f.int(x);
    // --- W W
    let set = StructureSet::build(&model, &["W", "W"], &f).unwrap();
    let list = set.channel_list();
    let proj = Projector::new(&set, &fp).unwrap();
    let (a, b, c) = (3i64, 5i64, 7i64);
    let all: Vec<Vec<usize>> = (0..=2).flat_map(|k| set.shape.monomials(k)).collect();
    let mut coeffs = vec![vec![0u64; all.len()]; 16];
    for mu in 0..4 {
        for nu in 0..4 {
            let row = &mut coeffs[4 * mu + nu];
            for (mi, m) in all.iter().enumerate() {
                let mut v = 0i64;
                match m.as_slice() {
                    [] if mu == nu => v += c * eta(mu),
                    [x, y] => {
                        if mu == nu && x == y {
                            v += a * eta(mu) * eta(*x);
                        }
                        let (lo, hi) = (mu.min(nu), mu.max(nu));
                        if (*x, *y) == (lo, hi) {
                            v += b * eta(mu) * eta(nu);
                        }
                    }
                    _ => {}
                }
                row[mi] = int(v);
            }
        }
    }
    let s = proj.project(&coeffs).unwrap();
    let i_gg = set.of_degree(2)[channel_index(&set, 2, "g(e1,e2) g(p1,p1)")];
    let i_pp = set.of_degree(2)[channel_index(&set, 2, "g(e1,p1) g(e2,p1)")];
    let i_0 = set.of_degree(0)[0];
    assert_eq!(s[i_gg], int(16 * a + 4 * b));
    assert_eq!(s[i_pp], int(4 * a + 10 * b));
    assert_eq!(s[i_0], int(4 * c));
    // the exported Gram blocks: <P_i, X_j> with X_j the same structures as vertex functions
    let g2 = &list["gram"]["2"];
    let (r, q) = (
        channel_index(&set, 2, "g(e1,e2) g(p1,p1)"),
        channel_index(&set, 2, "g(e1,p1) g(e2,p1)"),
    );
    let at = |g: &serde_json::Value, i: usize, j: usize| g[i][j].as_u64().unwrap();
    assert_eq!(
        (at(g2, r, r), at(g2, r, q), at(g2, q, r), at(g2, q, q)),
        (int(16), int(4), int(4), int(10))
    );
    assert_eq!(at(&list["gram"]["0"], 0, 0), int(4));
    // --- W W W gh_W, the parity-odd channel on p1
    let class = canonical(&model, &["W", "W", "W", "gh_W"].map(String::from));
    let set = StructureSet::build(&model, &class, &f).unwrap();
    assert_eq!(
        set.shape.kinds[3],
        feynkit_renorm::projectors::SlotKind::Scalar
    );
    let list = set.channel_list();
    let proj = Projector::new(&set, &fp).unwrap();
    let all: Vec<Vec<usize>> = (0..=1).flat_map(|k| set.shape.monomials(k)).collect();
    let mut coeffs = vec![vec![0u64; all.len()]; 64];
    for (ld, row) in coeffs.iter_mut().enumerate() {
        let (a1, a2, a3) = (ld / 16, (ld / 4) % 4, ld % 4);
        for (mi, m) in all.iter().enumerate() {
            if let [x] = m.as_slice()
                && *x < 4
            {
                let d = *x;
                row[mi] = int(eta(a1) * eta(a2) * eta(a3) * eta(d) * levi([a1, a2, a3, d]));
            }
        }
    }
    let s = proj.project(&coeffs).unwrap();
    let e1 = channel_index(&set, 1, "eps(e1,e2,e3,p1)");
    for (pos, i) in set.of_degree(1).into_iter().enumerate() {
        let want = if pos == e1 { int(-24) } else { 0 };
        assert_eq!(s[i], want, "{}", set.channels()[i].name);
    }
    assert_eq!(at(&list["gram"]["1"], e1, e1), int(-24));
    assert!(
        list["channels"][set.of_degree(1)[e1]]["expression"]
            .as_str()
            .unwrap()
            .contains("eps(")
    );
}

/// A solve that must be unique refuses, by name, the elements that have no row
/// (the ghost-number-0 classes of the top-order set alone, with the kernel class
/// `gh_W H src_H` taken out so that the kernel cannot be what refuses); a partial
/// solve asked for with its reason reports them.
#[test]
fn a_unique_solve_refuses_elements_without_rows_by_name() {
    let fam = family(false);
    let model = &fam.model;
    let f = PrimeField::standard();
    let fp = Fingerprinter::new(model, f.clone(), 4).unwrap();
    let kernel_class = canonical(model, &["gh_W", "H", "src_H"].map(String::from));
    let classes: Vec<Vec<String>> = set_p(0)
        .into_iter()
        .map(|c| canonical(model, &c))
        .filter(|c| *c != kernel_class)
        .collect();
    let funcs = fam.q.functionals();
    let support: Vec<Vec<Vec<String>>> = fam.q.elements.iter().map(|e| e.classes.clone()).collect();
    let w: Vec<u64> = (0..funcs.len()).map(|a| f.int(2 + a as i64)).collect();
    let mut rows = Vec::new();
    for class in &classes {
        let set = StructureSet::build(model, class, &f).unwrap();
        let proj = Projector::new(&set, &fp).unwrap();
        let cols: Vec<usize> = (0..funcs.len())
            .filter(|a| support[*a].contains(class))
            .collect();
        let sub: Vec<_> = cols.iter().map(|a| funcs[*a].clone()).collect();
        let (_, m_sub, _) = proj.stable_rows(&sub, 2, 24).unwrap();
        let m: Vec<Vec<u64>> = m_sub
            .iter()
            .map(|row| {
                let mut full = vec![0; funcs.len()];
                for (a, v) in cols.iter().zip(row) {
                    full[*a] = *v;
                }
                full
            })
            .collect();
        let s = linalg::mat_vec(&f, &m, &w);
        rows.push((class.clone(), m, s));
    }
    // the elements without a row, from the supports alone
    let mut want: Vec<String> = fam
        .q
        .elements
        .iter()
        .filter(|e| !e.classes.iter().any(|c| classes.contains(c)))
        .map(|e| e.name.clone())
        .collect();
    want.sort();
    assert!(!want.is_empty());
    let err = projected_solve(
        &f,
        &rows,
        &fam.q.names(),
        &support,
        "ghost 0 alone",
        SolveMode::Unique,
    )
    .unwrap_err();
    match &err {
        ProjectorError::Unfixed { elements, .. } => {
            let mut got = elements.clone();
            got.sort();
            assert_eq!(got, want);
        }
        other => panic!("refused for another reason: {other}"),
    }
    let sol = projected_solve(
        &f,
        &rows,
        &fam.q.names(),
        &support,
        "ghost 0 alone",
        SolveMode::Partial {
            reason: "the ghost-number-0 classes without the pole identity",
        },
    )
    .unwrap();
    assert_eq!(
        sol.partial.as_deref(),
        Some("the ghost-number-0 classes without the pole identity")
    );
    assert!(sol.exact() && sol.kernels.is_empty());
    let mut got = sol.unfixed.clone();
    got.sort();
    assert_eq!(got, want);
    // a column outside the declared support is refused by name
    let mut narrow = support.clone();
    let a = (0..funcs.len())
        .find(|a| narrow[*a].contains(&classes[0]))
        .unwrap();
    narrow[a].retain(|c| *c != classes[0]);
    let err = projected_solve(
        &f,
        &rows,
        &fam.q.names(),
        &narrow,
        "support",
        SolveMode::Unique,
    )
    .unwrap_err();
    assert!(
        matches!(&err, ProjectorError::Support { element, class } if *element == fam.q.names()[a] && *class == classes[0]),
        "{err}"
    );
}

/// Synthetic shapes beyond the top-order set: higher degrees where the
/// four-dimensional identities (Schouten, chain reductions) remove naive
/// structures, chains of two and three barred gammas; every set complete against
/// the characters and the kernel. A four-fermion shape, whose invariant joins two
/// chains by a contracted index, is refused by name.
#[test]
fn synthetic_shapes_with_long_chains_are_complete() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    for (class, degree, needs) in [
        (vec!["W", "Qbar", "Q"], 2usize, "three gammas"),
        (vec!["L", "Ebar", "Hdag"], 2, "two gammas"),
        (vec!["Qbar", "Q"], 3, "three gammas"),
    ] {
        let class: Vec<String> = class.into_iter().map(String::from).collect();
        let shape = ClassShape::with_degree(&model, &class, degree).unwrap();
        let set = StructureSet::build_shape(shape, &f).unwrap();
        let comp = completeness(&set).unwrap();
        assert!(comp.complete(), "{class:?} D={degree} ({needs}): {comp:#?}");
    }
    let shape = ClassShape::with_degree(&model, &["Q", "Q", "Qbar", "Qbar"], 0).unwrap();
    let err = StructureSet::build_shape(shape, &f).unwrap_err();
    assert!(
        matches!(
            &err,
            ProjectorError::Incomplete {
                k: 0,
                found: 0,
                expected: 1,
                ..
            }
        ),
        "{err}"
    );
}

#[test]
fn a_dimension_in_a_denominator_is_refused_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let h = heads();
    let set = StructureSet::build(&model, &["W", "W"], &f).unwrap();
    let mut channels = set.channels().to_vec();
    channels[0].expression = &channels[0].expression / (Atom::var(h.d) - Atom::num(4));
    let err = StructureSet::from_channels(set.shape.clone(), &f, channels).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::NotBarred { head, .. } if head == "d"),
        "{err}"
    );
}

/// As above for bosonic shapes where Schouten identities act (rank-6 tensors of
/// `gbar` and `eps`).
#[test]
#[ignore = "slow (kernels of synthetic higher-degree shapes, about 2 min in debug)"]
fn synthetic_bosonic_shapes_with_schouten_identities_are_complete() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    for (class, degree) in [
        (vec!["G", "G", "G", "G"], 2usize),
        (vec!["G", "G", "gh_G"], 4),
    ] {
        let class: Vec<String> = class.into_iter().map(String::from).collect();
        let shape = ClassShape::with_degree(&model, &class, degree).unwrap();
        let set = StructureSet::build_shape(shape, &f).unwrap();
        let comp = completeness(&set).unwrap();
        assert!(comp.complete(), "{class:?} D={degree}: {comp:#?}");
        assert!(set.channels().iter().any(|c| c.parity_odd));
    }
}

/// The inputs of a projected solve are checked before they are read: a support
/// list shorter than the names (the silent `y = 0` of an element without
/// support), rows of `M` shorter than the names, `s` of another length, a class
/// given twice, a solve of nothing, a partial solve without its reason: each
/// refused by name; a unique solve with a non-zero residual is refused.
#[test]
fn the_inputs_of_a_projected_solve_are_checked() {
    let f = PrimeField::standard();
    let class = vec!["W".to_string(), "W".to_string()];
    let other = vec!["B".to_string(), "B".to_string()];
    let names = vec!["a".to_string(), "b".to_string()];
    let m: Vec<Vec<u64>> = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
    let s: Vec<u64> = vec![3, 0, 3];
    let support = vec![vec![class.clone()]; 2];
    let rows = vec![(class.clone(), m.clone(), s.clone())];
    let ok = projected_solve(&f, &rows, &names, &support, "ok", SolveMode::Unique).unwrap();
    assert_eq!(ok.y, vec![3, 0]);
    let solve_err = |e: ProjectorError, what: &str| {
        assert!(
            matches!(&e, ProjectorError::Solve { problem, .. } if problem.contains(what)),
            "{what}: {e}"
        );
    };
    // N-p1: a support list shorter than the names
    solve_err(
        projected_solve(&f, &rows, &names, &support[..1], "short", SolveMode::Unique).unwrap_err(),
        "1 supports for 2 elements",
    );
    // rows of M shorter than the names: refused, never an index out of bounds
    let short = vec![(class.clone(), vec![vec![1], vec![0], vec![1]], s.clone())];
    solve_err(
        projected_solve(&f, &short, &names, &support, "short M", SolveMode::Unique).unwrap_err(),
        "row 0 of M has 1 entries for 2 elements",
    );
    let short_s = vec![(class.clone(), m.clone(), vec![3, 0])];
    solve_err(
        projected_solve(&f, &short_s, &names, &support, "short s", SolveMode::Unique).unwrap_err(),
        "3 rows of M and 2 entries of s",
    );
    let twice = vec![rows[0].clone(), rows[0].clone()];
    solve_err(
        projected_solve(&f, &twice, &names, &support, "twice", SolveMode::Unique).unwrap_err(),
        "given twice",
    );
    solve_err(
        projected_solve(&f, &[], &[], &[], "nothing", SolveMode::Unique).unwrap_err(),
        "a solve of nothing",
    );
    for reason in ["", " ", "\n\t"] {
        solve_err(
            projected_solve(
                &f,
                &rows,
                &names,
                &support,
                "partial",
                SolveMode::Partial { reason },
            )
            .unwrap_err(),
            "needs the reason",
        );
    }
    // inconsistent rows: a unique solve refuses its residual, naming the class
    let bad = vec![(class.clone(), m.clone(), vec![3, 0, 4])];
    let err =
        projected_solve(&f, &bad, &names, &support, "residual", SolveMode::Unique).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::Residual { classes, .. } if *classes == vec![class.clone()]),
        "{err}"
    );
    // the support is checked on every row, in both modes: element b non-zero only in the
    // second row of a class its support does not list
    let rows2 = vec![
        (class.clone(), m.clone(), s.clone()),
        (other.clone(), vec![vec![1, 0], vec![0, 2]], vec![3, 0]),
    ];
    let narrow = vec![vec![class.clone(), other.clone()], vec![class.clone()]];
    for mode in [
        SolveMode::Unique,
        SolveMode::Partial {
            reason: "the support check in a partial solve",
        },
    ] {
        let err = projected_solve(&f, &rows2, &names, &narrow, "support", mode).unwrap_err();
        assert!(
            matches!(&err, ProjectorError::Support { element, class: c } if element == "b" && *c == other),
            "{err}"
        );
    }
    // the first element without a row is named (as every other)
    let names3 = vec!["z".to_string(), "a".to_string(), "b".to_string()];
    let m3: Vec<Vec<u64>> = m.iter().map(|r| vec![0, r[0], r[1]]).collect();
    let rows3 = vec![(class.clone(), m3, s.clone())];
    let support3 = vec![vec![], vec![class.clone()], vec![class.clone()]];
    let err =
        projected_solve(&f, &rows3, &names3, &support3, "unfixed", SolveMode::Unique).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::Unfixed { elements, .. } if *elements == vec!["z".to_string()]),
        "{err}"
    );
}

/// A structure set made from given channels is checked as a built one: a
/// channel removed (too few invariants), a channel twice (dependent), an
/// empty class; a control set (without a channel, or made as a control) is
/// marked and never projected on; an unbarred head in an exponent is refused.
#[test]
fn a_set_from_given_channels_is_checked_complete() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = PrimeField::standard();
    let set = StructureSet::build(&model, &["W", "W"], &f).unwrap();
    assert!(set.control().is_none());
    let mut fewer = set.channels().to_vec();
    fewer.remove(0);
    let err = StructureSet::from_channels(set.shape.clone(), &f, fewer.clone()).unwrap_err();
    assert!(matches!(err, ProjectorError::Incomplete { .. }), "{err}");
    let err = StructureSet::build(&model, &[] as &[&str], &f).unwrap_err();
    assert!(err.to_string().contains("without legs"), "{err}");
    assert!(
        StructureSet::control_from_channels(set.shape.clone(), &f, fewer.clone(), " ").is_err()
    );
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    for control in [
        set.without(0),
        StructureSet::control_from_channels(set.shape.clone(), &f, fewer, "one channel fewer")
            .unwrap(),
    ] {
        assert!(control.control().is_some());
        let err = Projector::new(&control, &fp)
            .err()
            .expect("a control set is refused");
        assert!(err.to_string().contains("a control set"), "{err}");
    }
    assert!(Projector::new(&set, &fp).is_ok());
    // a power whose exponent holds d
    let h = heads();
    let mut channels = set.channels().to_vec();
    channels[0].expression = &channels[0].expression * Atom::num(2).pow(Atom::var(h.d));
    let err = StructureSet::from_channels(set.shape.clone(), &f, channels).unwrap_err();
    assert!(
        matches!(&err, ProjectorError::NotBarred { head, .. } if head == "d"),
        "{err}"
    );
}
