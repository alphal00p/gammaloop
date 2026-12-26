//! The `b` table against the Python oracle: rank and kernel (84 and 25 for one
//! family, read from the exported tables), the rational table at unit couplings
//! and at the exported random rational point, and the images `b Q` by
//! fingerprints. Then the three-family null directions: the ghost-0 rows of the
//! three-family singular basis (exported from the oracle, two independent
//! sample sets) leave four directions unfixed; they are named, and a fit on
//! synthetic three-family data succeeds only with them removed.

mod bases_support;
mod support;

use std::collections::BTreeMap;

use bases_support::{bases_bytes, bases_json, class_layout, oracle_basis};
use feynkit_renorm::{
    baction::{
        BError, Named, NullDirections, b_images, b_table, fit_unique, nullspace, rational_table,
    },
    bases::{breaking_basis, counterterm_basis, fingerprint_columns},
    brst::Brst,
    exact::{PrimeField, parse_rational},
    fingerprint::Fingerprinter,
    functional::LocalFunctional,
    spec::Model,
};
use support::json;
use symbolica::domains::rational::Rational;

fn oracle_q_n(model: &Model) -> (Named, Named) {
    let mut q = oracle_basis(model, &json("bases/sm_one_family_counterterm_Q.json.gz"));
    q.layout = class_layout(model, 0, |_| 1);
    let mut n = oracle_basis(model, &json("bases/sm_one_family_breaking_N.json.gz"));
    n.layout = class_layout(model, 1, |_| 1);
    (q, n)
}

#[test]
#[ignore = "over 60 s in a debug build: two tables on two primes"]
fn rank_and_kernel_on_the_oracles_bases() {
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let (q, n) = oracle_q_n(&model);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let t = b_table(&model, &brst, &q, &n, &fp).unwrap();
    let unit = json("btable/sm_one_family_unit.json.gz");
    assert_eq!(t.rank as u64, unit["rank"].as_u64().unwrap());
    assert_eq!(
        t.kernel_dimension() as u64,
        unit["kernel_dimension"].as_u64().unwrap()
    );
    assert_eq!(t.source, q.names);
    // every kernel vector is closed: B^T k = 0
    for k in &t.kernel {
        for beta in 0..t.target.len() {
            let s = (0..t.source.len()).fold(0u64, |acc, a| {
                let f = PrimeField::standard();
                f.add(acc, f.mul(k[a], t.matrix[a][beta]))
            });
            assert_eq!(s, 0);
        }
    }
}

#[test]
#[ignore = "over 60 s: the bases are built in Rust first"]
fn rank_and_kernel_on_the_rust_bases() {
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let n = breaking_basis(&model, &fp, 1).unwrap();
    let named = |b: &feynkit_renorm::bases::OperatorBasis| Named {
        names: b.names(),
        functionals: b.functionals(),
        layout: b.layout.clone(),
    };
    let t = b_table(&model, &brst, &named(&q), &named(&n), &fp).unwrap();
    let unit = json("btable/sm_one_family_unit.json.gz");
    assert_eq!(t.rank as u64, unit["rank"].as_u64().unwrap());
    assert_eq!(
        t.kernel_dimension() as u64,
        unit["kernel_dimension"].as_u64().unwrap()
    );
}

/// The table at the exported parameter values, entry by entry (an entry absent
/// from the export is zero).
fn check_rational(fixture: &str) {
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let (q, n) = oracle_q_n(&model);
    let doc = json(fixture);
    let values: Vec<(String, Rational)> = doc["parameters"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (k.clone(), parse_rational(v.as_str().unwrap()).unwrap()))
        .collect();
    let vals: Vec<(&str, Rational)> = values
        .iter()
        .map(|(k, v)| (k.as_str(), v.clone()))
        .collect();
    let (re, im) = rational_table(&model, &brst, &q, &n, &vals, 8).unwrap();
    let rows = doc["rows"].as_object().unwrap();
    let mut checked = 0;
    for (a, qa) in q.names.iter().enumerate() {
        let row = rows
            .get(qa)
            .and_then(|r| r.as_object())
            .cloned()
            .unwrap_or_default();
        for (b, nb) in n.names.iter().enumerate() {
            let (wr, wi) = match row.get(nb) {
                Some(v) => (
                    parse_rational(v[0].as_str().unwrap()).unwrap(),
                    parse_rational(v[1].as_str().unwrap()).unwrap(),
                ),
                None => (Rational::from(0), Rational::from(0)),
            };
            assert_eq!(
                (&re[a][b], &im[a][b]),
                (&wr, &wi),
                "{fixture}: B[{qa}, {nb}]"
            );
            checked += 1;
        }
    }
    assert_eq!(checked, q.names.len() * n.names.len());
}

#[test]
#[ignore = "over 60 s when the crate's tests run in parallel"]
fn rational_table_at_unit_couplings() {
    check_rational("btable/sm_one_family_unit.json.gz");
}

#[test]
#[ignore = "over 60 s when the crate's tests run in parallel"]
fn rational_table_at_a_random_rational_point() {
    check_rational("btable/sm_one_family_random_1.json.gz");
}

/// `b Q` of the Rust BRST operator equals the oracle's images by fingerprints
/// in `D = 4` on two primes.
#[test]
#[ignore = "over 60 s when the crate's tests run in parallel"]
fn images_equal_the_oracles() {
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let (q, n) = oracle_q_n(&model);
    let doc = json("btable/sm_one_family_images.json.gz");
    let theirs: BTreeMap<String, LocalFunctional> = doc["images"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                LocalFunctional::from_oracle(model.fields(), e["density"].as_str().unwrap())
                    .unwrap(),
            )
        })
        .collect();
    let mine = b_images(&model, &brst, &q.functionals).unwrap();
    let theirs: Vec<LocalFunctional> = q.names.iter().map(|n| theirs[n].clone()).collect();
    for (prime, salt) in [(PrimeField::standard(), 3u64), (PrimeField::second(), 0x99)] {
        let fp = Fingerprinter::new(&model, prime, 4).unwrap();
        let a = fingerprint_columns(&fp, &mine, &n.layout, salt).unwrap();
        let b = fingerprint_columns(&fp, &theirs, &n.layout, salt).unwrap();
        for (k, (x, y)) in a.iter().zip(&b).enumerate() {
            assert_eq!(x, y, "b {}", q.names[k]);
        }
    }
}

// ------------------------------------------------------------------------------------------ null directions

struct RowSet {
    field: PrimeField,
    rows: Vec<Vec<u64>>,
    rank: usize,
    oracle_null: Vec<Vec<u64>>,
}

fn row_sets() -> (Vec<String>, Vec<RowSet>) {
    let doc = bases_json("null_rows.json");
    let names: Vec<String> = doc["names"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().to_owned())
        .collect();
    (names.clone(), load_sets(&doc, names.len()))
}

fn load_sets(doc: &serde_json::Value, n_names: usize) -> Vec<RowSet> {
    let names = vec![String::new(); n_names];
    let mut sets = Vec::new();
    for s in doc["sets"].as_array().unwrap() {
        let p = s["prime"].as_u64().unwrap();
        let field = PrimeField::new(p).unwrap();
        let (m, n) = (
            s["shape"][0].as_u64().unwrap() as usize,
            s["shape"][1].as_u64().unwrap() as usize,
        );
        assert_eq!(n, names.len());
        let raw = bases_bytes(s["file"].as_str().unwrap());
        assert_eq!(raw.len(), 4 * m * n);
        let rows: Vec<Vec<u64>> = (0..m)
            .map(|r| {
                (0..n)
                    .map(|c| {
                        let k = 4 * (r * n + c);
                        u64::from(u32::from_le_bytes([
                            raw[k],
                            raw[k + 1],
                            raw[k + 2],
                            raw[k + 3],
                        ]))
                    })
                    .collect()
            })
            .collect();
        let oracle_null = s["nullspace"]
            .as_array()
            .cloned()
            .unwrap_or_default()
            .iter()
            .map(|v| {
                v.as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap())
                    .collect()
            })
            .collect();
        sets.push(RowSet {
            field,
            rows,
            rank: s["rank"].as_u64().unwrap() as usize,
            oracle_null,
        });
    }
    sets
}

/// Rank of a set of vectors over a field.
fn rank(f: &PrimeField, vectors: &[Vec<u64>]) -> usize {
    feynkit_renorm::flavour::independent_columns(f, vectors).len()
}

fn columns_of(set: &RowSet, n: usize) -> Vec<Vec<u64>> {
    (0..n)
        .map(|j| set.rows.iter().map(|r| r[j]).collect())
        .collect()
}

fn synthetic(f: &PrimeField, rows: &[Vec<u64>], n: usize) -> (Vec<u64>, Vec<u64>) {
    let mut state = 0x1234_5678_u64 ^ f.p();
    let x: Vec<u64> = (0..n)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) % f.p()
        })
        .collect();
    let data = rows
        .iter()
        .map(|r| {
            r.iter()
                .zip(&x)
                .fold(0, |acc, (a, b)| f.add(acc, f.mul(*a, *b)))
        })
        .collect();
    (x, data)
}

/// A layout by the four-dimensional count (four-dimensional structure count x flavour
/// multiplicity + 4 rows per class) is row-deficient in `[B B]` (16 rows for 20
/// singular elements): its kernel has dimension 4 on both sample sets, every
/// kernel vector lives on `[B B]` elements, and its span equals the oracle's.
/// The vectors themselves are sample artefacts (they change with the samples),
/// not physical directions.
#[test]
fn the_layout_by_the_four_dimensional_count_is_row_deficient_in_b_b() {
    let (names, sets) = row_sets();
    for set in &sets {
        let nd = NullDirections::of(&set.field, &set.rows, &names);
        assert_eq!(nd.len(), names.len() - set.rank);
        let mut both = nd.vectors.clone();
        both.extend(set.oracle_null.iter().cloned());
        assert_eq!(rank(&set.field, &both), nd.len());
        for v in &nd.vectors {
            for (j, x) in v.iter().enumerate() {
                assert!(*x == 0 || names[j].contains("[B B]"), "{}", names[j]);
            }
        }
    }
}

/// A fit whose rows leave a kernel is REFUSED (naming the free columns), never
/// solved by removing directions; on the oracle's own fit layout (elements
/// touching a class + 4, `[B B]` 24 rows) and on rows sized by the
/// d-dimensional count the three-family fit is unique and recovers synthetic
/// coefficients exactly, on two primes.
#[test]
fn a_fit_with_a_kernel_is_refused_and_the_oracle_layout_fits() {
    let (names, short) = row_sets();
    for set in &short {
        let (_, data) = synthetic(&set.field, &set.rows, names.len());
        match fit_unique(&set.field, &set.rows, &data, &names) {
            Err(BError::NotUnique { dimension, free }) => {
                assert_eq!(dimension, 4);
                assert!(free.iter().all(|n| n.contains("[B B]")), "{free:?}");
            }
            other => panic!("the layout by the four-dimensional count must be refused: {other:?}"),
        }
    }
    for fixture in ["counts_rows.json", "dsized.json"] {
        let sets = load_sets(&bases_json(fixture), names.len());
        assert_eq!(sets.len(), 2, "{fixture}");
        for set in &sets {
            assert_eq!(
                rank(&set.field, &columns_of(set, names.len())),
                names.len(),
                "{fixture}"
            );
            let (x, data) = synthetic(&set.field, &set.rows, names.len());
            assert_eq!(
                fit_unique(&set.field, &set.rows, &data, &names).unwrap(),
                x,
                "{fixture}"
            );
        }
    }
}

#[test]
fn nullspace_of_a_small_matrix() {
    let f = PrimeField::new(101).unwrap();
    // vectors (1,2,3) and (2,4,6): one relation 2 v0 - v1 = 0
    let ns = nullspace(&f, &[vec![1, 2, 3], vec![2, 4, 6], vec![0, 1, 0]]);
    assert_eq!(ns.len(), 1);
    assert_eq!(ns[0], vec![f.neg(2), 1, 0]);
}

/// A fast default case of the rational table: `b` of the `[B B]` elements of
/// the oracle's `Q` in its `[B gh_B]` elements of `N`, at unit couplings,
/// entry by entry against the exported table (the whole table is an ignored
/// test).
#[test]
fn rational_table_on_the_abelian_two_point_class() {
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let (q, n) = oracle_q_n(&model);
    let pick = |b: &Named, class: &str| {
        let keep: Vec<usize> = (0..b.names.len())
            .filter(|k| b.names[*k].ends_with(class))
            .collect();
        Named {
            names: keep.iter().map(|k| b.names[*k].clone()).collect(),
            functionals: keep.iter().map(|k| b.functionals[*k].clone()).collect(),
            layout: b
                .layout
                .iter()
                .filter(|(c, _)| c.join(" ") == class[1..class.len() - 1])
                .cloned()
                .collect(),
        }
    };
    let (q, n) = (pick(&q, "[B B]"), pick(&n, "[B gh_B]"));
    assert!(!q.names.is_empty() && !n.names.is_empty());
    let doc = json("btable/sm_one_family_unit.json.gz");
    let values: Vec<(String, Rational)> = doc["parameters"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (k.clone(), parse_rational(v.as_str().unwrap()).unwrap()))
        .collect();
    let vals: Vec<(&str, Rational)> = values
        .iter()
        .map(|(k, v)| (k.as_str(), v.clone()))
        .collect();
    let (re, im) = rational_table(&model, &brst, &q, &n, &vals, 8).unwrap();
    for (a, qa) in q.names.iter().enumerate() {
        for (b, nb) in n.names.iter().enumerate() {
            let want = &doc["rows"][qa][nb];
            let (wr, wi) = if want.is_null() {
                (Rational::from(0), Rational::from(0))
            } else {
                (
                    parse_rational(want[0].as_str().unwrap()).unwrap(),
                    parse_rational(want[1].as_str().unwrap()).unwrap(),
                )
            };
            assert_eq!((&re[a][b], &im[a][b]), (&wr, &wi), "B[{qa}, {nb}]");
        }
    }
}

// ------------------------------------------------------------------------------------------ rank without N, kernel analysis

fn check_b_rank(model_name: &str) {
    use feynkit_renorm::baction::b_rank;
    let model = Model::builtin(model_name).unwrap();
    let brst = Brst::new(&model);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let rank = b_rank(&model, &brst, &q.functionals(), 0, 1).unwrap();
    let doc = bases_json("brank.json");
    for set in doc[model_name]["sets"].as_array().unwrap() {
        assert_eq!(
            rank as u64,
            set["rank"].as_u64().unwrap(),
            "{model_name}: rank"
        );
        assert_eq!(
            (q.len() - rank) as u64,
            set["kernel"].as_u64().unwrap(),
            "{model_name}: kernel"
        );
    }
}

#[test]
#[ignore = "over 60 s when the crate's tests run in parallel"]
fn one_family_b_rank_from_the_closure_rows() {
    check_b_rank("sm_one_family");
}

/// The three-family numbers of the package text: rank 450 (and kernel 121 on
/// the 571 elements of `Q`), read from the oracle's export on two primes.
#[test]
#[ignore = "over 60 s: the three-family Q and its b images"]
fn three_family_b_rank_and_kernel() {
    check_b_rank("sm");
}

/// The kernel of `b` on the one-family `Q` (25) and its derived generators:
/// the cumulative ranks by kind equal the oracle's (`invariant_directions`),
/// the generators span the whole kernel, and none is evanescent.
#[test]
#[ignore = "over 60 s: Q, N, the table, Y and the deformed actions"]
fn one_family_kernel_analysis_equals_the_oracles() {
    use feynkit_renorm::baction::invariant_directions;
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let n = breaking_basis(&model, &fp, 1).unwrap();
    let named = |b: &feynkit_renorm::bases::OperatorBasis| Named {
        names: b.names(),
        functionals: b.functionals(),
        layout: b.layout.clone(),
    };
    let (qn, nn) = (named(&q), named(&n));
    let t = b_table(&model, &brst, &qn, &nn, &fp).unwrap();
    let ka = invariant_directions(&model, &brst, &qn, &t, &fp).unwrap();
    let doc = bases_json("kernel1.json.gz");
    assert_eq!(ka.dimension as u64, doc["dimension"].as_u64().unwrap());
    for (kind, r) in &ka.rank_by_kind {
        assert_eq!(
            *r as u64,
            doc["rank_by_kind"][kind].as_u64().unwrap(),
            "cumulative rank up to {kind}"
        );
    }
    assert_eq!(ka.remainder as u64, doc["remainder"].as_u64().unwrap());
    // the kernel is four-dimensional: Q has barred objects only
    for e in &q.elements {
        assert!(
            !feynkit_renorm::functional::is_evanescent(
                e.functional.density().expression().as_view()
            ),
            "{}",
            e.name
        );
    }
    for d in &ka.directions {
        eprintln!("{:9} {:6} {}", d.kind, d.closed, d.name);
    }
}

// ------------------------------------------------------------------------------------------ b_d in d dimensions

fn same_values(model: &Model, a: &LocalFunctional, b: &LocalFunctional, dims: &[usize]) -> bool {
    use feynkit_renorm::bases::external_classes;
    // the difference vanishes on every class it has, in every dimension, on two primes
    let diff = LocalFunctional::integrate(a.density() - b.density()).unwrap();
    let classes = external_classes(model, &diff).unwrap();
    [PrimeField::standard(), PrimeField::second()]
        .into_iter()
        .all(|p| {
            dims.iter().all(|d| {
                let fp = Fingerprinter::new(model, p.clone(), *d).unwrap();
                classes.iter().all(|c| {
                    let s = fp.samples(c, 3, 0x61).unwrap();
                    fp.functional(&diff, &s).unwrap().iter().all(|x| *x == 0)
                })
            })
        })
}

fn check_bd_split(limit: usize) {
    use feynkit_renorm::baction::{bd_split, certified_zero};
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let fields = model.fields();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let doc = bases_json("bd.json.gz");
    let mut checked = 0;
    for t in doc["splits"].as_array().unwrap().iter().take(limit) {
        let name = t["name"].as_str().unwrap();
        let e = q
            .elements
            .iter()
            .find(|e| e.name == name)
            .expect("a Q element");
        let s = bd_split(&model, &brst, &e.functional).unwrap();
        let parse = |k: &str| LocalFunctional::from_oracle(fields, t[k].as_str().unwrap()).unwrap();
        // by value in D = 6 and 8 after the explicit split, on two primes
        for (mine, k) in [
            (&s.image, "image"),
            (&s.physical, "physical"),
            (&s.evanescent, "evanescent"),
        ] {
            assert!(same_values(&model, mine, &parse(k), &[6, 8]), "{name}: {k}");
        }
        // the form: every monomial of the evanescent part carries a hatted object; P + Evan = b_d F
        for m in s.evanescent.density().monomials().unwrap() {
            let hatted = feynkit_renorm::functional::is_evanescent(m.coefficient.as_view());
            assert!(hatted, "{name}: evanescent part not hatted");
        }
        let back =
            LocalFunctional::integrate(s.physical.density() + s.evanescent.density()).unwrap();
        assert!(
            same_values(&model, &back, &s.image, &[4, 6, 8]),
            "{name}: P + Evan"
        );
        // the four-dimensional limit of the physical part is b F; the evanescent part vanishes in D = 4
        let b4 =
            feynkit_renorm::baction::b_images(&model, &brst, std::slice::from_ref(&e.functional))
                .unwrap();
        assert!(
            same_values(&model, &s.physical, &b4[0], &[4]),
            "{name}: (P b_d F)|d=4 = b F"
        );
        let zero = LocalFunctional::default();
        assert!(
            same_values(&model, &s.evanescent, &zero, &[4]),
            "{name}: Evan b_d F vanishes in D = 4"
        );
        let _ = certified_zero(&model, &s.image).unwrap();
        checked += 1;
    }
    assert!(checked > 0);
}

#[test]
fn bd_split_of_some_q_elements_equals_the_oracles() {
    check_bd_split(6);
}

#[test]
#[ignore = "over 60 s: b_d of every Q element"]
fn bd_split_of_every_q_element_equals_the_oracles() {
    check_bd_split(usize::MAX);
}

/// Which singular elements are `b_d`-closed (certified zero on two primes in
/// D = 4, 6, 8 (10)): the same as the oracle's, by name.
#[test]
#[ignore = "over 60 s: b_d of the singular basis"]
fn bd_singular_closedness_equals_the_oracles() {
    use feynkit_renorm::{baction::bd_singular, bases::singular_basis};
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let s = singular_basis(&model, &q).unwrap();
    let elements: Vec<(String, LocalFunctional)> = s
        .elements()
        .into_iter()
        .map(|e| (e.name.clone(), e.functional.clone()))
        .collect();
    let mine: BTreeMap<String, bool> = bd_singular(&model, &brst, &elements)
        .unwrap()
        .into_iter()
        .map(|(n, _, c)| (n, c.agreed().expect("decided exactly")))
        .collect();
    let doc = bases_json("bd.json.gz");
    let theirs: BTreeMap<String, bool> = doc["singular"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            (
                x["name"].as_str().unwrap().to_owned(),
                x["closed"].as_bool().unwrap(),
            )
        })
        .collect();
    assert_eq!(mine, theirs);
}

#[test]
fn bd_split_refuses_odd_functionals_and_the_loop_factor() {
    use feynkit_renorm::baction::bd_split;
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let fields = model.fields();
    let n = oracle_basis(&model, &json("bases/sm_one_family_breaking_N.json.gz"));
    assert!(
        bd_split(&model, &brst, &n.functionals[0]).is_err(),
        "ghost number 1 is odd"
    );
    let q = oracle_basis(&model, &json("bases/sm_one_family_counterterm_Q.json.gz"));
    let loop_factor =
        Atom::num(1) / (Atom::num(16) * Atom::var(symbolica::atom::Symbol::PI).pow(Atom::num(2)));
    let with_pi = LocalFunctional::integrate(
        q.functionals[0]
            .density()
            .scale(fields, &loop_factor)
            .unwrap(),
    )
    .unwrap();
    assert!(
        bd_split(&model, &brst, &with_pi).is_err(),
        "the loop factor is refused"
    );
}

// ------------------------------------------------------------------------------------------ spurion charges

/// The global (spurion) symmetries equal the oracle's as spans: per model and
/// order the same number, and the rank of the union of the two sets of charge
/// vectors (over the unknowns `(multiplet, structure)`, rationals mapped to
/// GF(p) on two primes) equals each count.
#[test]
fn spurion_charges_span_the_oracles() {
    use feynkit_renorm::flavour::spurion_charges;
    let doc = bases_json("spurion.json");
    for (key, theirs) in doc.as_object().unwrap() {
        let (m, order) = key.split_once('/').unwrap();
        let model = Model::builtin(m).unwrap();
        let mine = spurion_charges(&model, order.parse().unwrap()).unwrap();
        let theirs = theirs.as_array().unwrap();
        assert_eq!(mine.len(), theirs.len(), "{key}: number of symmetries");
        // unknown keys: (multiplet, printed structure)
        let mut keys: Vec<(String, String)> = Vec::new();
        let mut vecs: Vec<BTreeMap<(String, String), Rational>> = Vec::new();
        for q in &mine {
            let mut v = BTreeMap::new();
            for (n, entries) in q {
                for (w, c) in entries {
                    v.insert((n.clone(), w.to_string()), c.clone());
                }
            }
            vecs.push(v);
        }
        for q in theirs {
            let mut v = BTreeMap::new();
            for (n, entries) in q.as_object().unwrap() {
                for (w, c) in entries.as_object().unwrap() {
                    v.insert(
                        (n.clone(), w.clone()),
                        parse_rational(c.as_str().unwrap()).unwrap(),
                    );
                }
            }
            vecs.push(v);
        }
        for v in &vecs {
            for k in v.keys() {
                if !keys.contains(k) {
                    keys.push(k.clone());
                }
            }
        }
        for f in [PrimeField::standard(), PrimeField::second()] {
            let col = |v: &BTreeMap<(String, String), Rational>| -> Vec<u64> {
                keys.iter()
                    .map(|k| v.get(k).map_or(0, |c| f.rational(c).unwrap()))
                    .collect()
            };
            let all: Vec<Vec<u64>> = vecs.iter().map(col).collect();
            let r_mine = rank(&f, &all[..mine.len()]);
            let r_theirs = rank(&f, &all[mine.len()..]);
            let r_union = rank(&f, &all);
            assert_eq!(
                (r_mine, r_theirs, r_union),
                (mine.len(), mine.len(), mine.len()),
                "{key}"
            );
        }
    }
}

// ------------------------------------------------------------------------------------------ the engine's table

/// `st_btable_unit.json` is the stand-alone engine's `b` table at unit
/// couplings on the report's 109 named monomials (columns `L_G`, `M_G`, ...;
/// rows the engine's own `N` names per class; entries with `i`). It is not the
/// generated `Q`/`N` table of the `btable` exports: the two agree only up to a
/// change of basis, which the oracle checks through the report's monomials
/// (not exported). What can be checked from the file alone: its rank is 84 on
/// two primes, equal to the rank of the generated table (read from the export).
#[test]
fn the_engine_table_has_the_rank_of_the_generated_table() {
    let doc = json("golden/st_btable_unit.json");
    let unit = json("btable/sm_one_family_unit.json.gz");
    let mut sources: Vec<String> = Vec::new();
    for v in doc.as_object().unwrap().values() {
        for q in v["B"].as_object().unwrap().keys() {
            if !sources.contains(q) {
                sources.push(q.clone());
            }
        }
    }
    for f in [PrimeField::standard(), PrimeField::second()] {
        let value = |x: &str| -> u64 {
            match x.strip_suffix('i') {
                Some(re) => f.mul(
                    f.rational(&parse_rational(re).unwrap()).unwrap(),
                    f.i().unwrap(),
                ),
                None => f.rational(&parse_rational(x).unwrap()).unwrap(),
            }
        };
        // one vector per source monomial over all engine rows
        let mut columns: Vec<Vec<u64>> = vec![Vec::new(); sources.len()];
        for v in doc.as_object().unwrap().values() {
            for n in v["N"].as_array().unwrap() {
                let n = n.as_str().unwrap();
                for (k, q) in sources.iter().enumerate() {
                    let x = v["B"]
                        .get(q)
                        .and_then(|r| r.get(n))
                        .and_then(|x| x.as_str())
                        .unwrap_or("0");
                    columns[k].push(value(x));
                }
            }
        }
        assert_eq!(rank(&f, &columns) as u64, unit["rank"].as_u64().unwrap());
    }
}

/// The four three-family "null directions" are a ROW SHORTAGE, not relations:
/// the same 603 singular elements of the oracle have rank 599 on the rows of the
/// layout by the four-dimensional count (four-dimensional structure count x flavour multiplicity + 4
/// per class; `[B B]`: 16 rows for 20 elements) and full rank 603 on rows sized
/// by the d-dimensional count of each class (four-dimensional plus hatted split
/// counts on the one-generation form x flavour multiplicity + 4), both on two
/// primes with independent salts and points. The oracle's own order-1 fit sizes
/// a class by its singular elements + 4 (`[B B]`: 24 rows) and has full rank too
/// (read from its export): it never had undetermined coefficients.
#[test]
fn the_three_family_null_directions_are_a_row_shortage() {
    let (names, short) = row_sets();
    for set in &short {
        let columns: Vec<Vec<u64>> = (0..names.len())
            .map(|j| set.rows.iter().map(|r| r[j]).collect())
            .collect();
        assert_eq!(
            rank(&set.field, &columns),
            names.len() - 4,
            "the layout by the four-dimensional count: 599"
        );
    }
    let doc = bases_json("dsized.json");
    let sized = load_sets(&doc, names.len());
    assert_eq!(sized.len(), 2);
    for set in &sized {
        let columns: Vec<Vec<u64>> = (0..names.len())
            .map(|j| set.rows.iter().map(|r| r[j]).collect())
            .collect();
        assert_eq!(
            rank(&set.field, &columns),
            names.len(),
            "rows sized by the d-dimensional count: 603"
        );
        assert_eq!(set.rank, names.len());
    }
    // the d-dimensional row count of [B B] covers its 20 singular elements; the four-dimensional one does not
    let bb = doc["rows"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r[0] == serde_json::json!(["B", "B"]))
        .unwrap();
    let (nd, n4) = (bb[1].as_u64().unwrap(), bb[2].as_u64().unwrap());
    let in_bb = bases_json("null_rows.json")["names"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|n| n.as_str().unwrap().contains("[B B]"))
        .count() as u64;
    assert!(
        n4 < in_bb && in_bb <= nd,
        "[B B]: {n4} four-dimensional rows, {nd} d-dimensional, {in_bb} elements"
    );
    let oracle = bases_json("oracle_layout.json");
    for s in oracle["sets"].as_array().unwrap() {
        assert_eq!(
            s["rank"].as_u64().unwrap() as usize,
            names.len(),
            "the oracle's own fit layout"
        );
    }
    assert!(oracle["BB_rows"].as_u64().unwrap() >= in_bb);
}

/// A default test of the `b` table on a row with sources and ghost columns:
/// `b Q4[gh_G src_G]` in the `N` elements of the classes it reaches, at unit
/// couplings, entry by entry (entries `i`, `-i`, `1/2`) against the export.
#[test]
fn rational_table_on_the_ghost_source_row() {
    use feynkit_renorm::bases::external_classes;
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let (q, n) = oracle_q_n(&model);
    let k = q
        .names
        .iter()
        .position(|x| x.ends_with("[gh_G src_G]"))
        .unwrap();
    let source = Named {
        names: vec![q.names[k].clone()],
        functionals: vec![q.functionals[k].clone()],
        layout: Vec::new(),
    };
    let image = &b_images(&model, &brst, &source.functionals).unwrap()[0];
    let reached: Vec<Vec<String>> = external_classes(&model, image)
        .unwrap()
        .into_iter()
        .map(|c| feynkit_renorm::classes::canonical(&model, &c))
        .collect();
    let keep: Vec<usize> = (0..n.names.len())
        .filter(|j| {
            let c: &str = n.names[*j].split('[').nth(1).unwrap().trim_end_matches(']');
            reached.iter().any(|r| r.join(" ") == c)
        })
        .collect();
    let target = Named {
        names: keep.iter().map(|j| n.names[*j].clone()).collect(),
        functionals: keep.iter().map(|j| n.functionals[*j].clone()).collect(),
        layout: n
            .layout
            .iter()
            .filter(|(c, _)| reached.contains(c))
            .cloned()
            .collect(),
    };
    let doc = json("btable/sm_one_family_unit.json.gz");
    let values: Vec<(String, Rational)> = doc["parameters"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (k.clone(), parse_rational(v.as_str().unwrap()).unwrap()))
        .collect();
    let vals: Vec<(&str, Rational)> = values
        .iter()
        .map(|(k, v)| (k.as_str(), v.clone()))
        .collect();
    let (re, im) = rational_table(&model, &brst, &source, &target, &vals, 8).unwrap();
    let mut nonzero = 0;
    for (b, nb) in target.names.iter().enumerate() {
        let want = &doc["rows"][&source.names[0]][nb];
        let (wr, wi) = if want.is_null() {
            (Rational::from(0), Rational::from(0))
        } else {
            (
                parse_rational(want[0].as_str().unwrap()).unwrap(),
                parse_rational(want[1].as_str().unwrap()).unwrap(),
            )
        };
        nonzero += usize::from(!wr.is_zero() || !wi.is_zero());
        assert_eq!(
            (&re[0][b], &im[0][b]),
            (&wr, &wi),
            "B[{}, {nb}]",
            source.names[0]
        );
    }
    assert!(nonzero > 5, "the row has entries with sources and ghosts");
}

/// Rule 1 decides the dimensions of `certified_zero` (and of `brst::vanishes`): `(d - 6)(d - 8) Ebar gammahat^mu E B_mu`
/// counts `(h, t) = (1, 2)`, which `D = 4, 6, 8` do not decide; its value is zero there and not in `D = 10`. The
/// dimensions are `4, 6, 8, 10` and the decision is non-zero (a count of gamma matrices alone took `4, 6, 8`, where
/// the dimensions say zero against the exact reduction). One more power of `d` needs `D = 12` (decided, non-zero);
/// with five powers rule 1 needs `D = 16`, above the configured maximum 14: refused by name.
#[test]
fn certified_zero_takes_the_dimensions_of_rule_one() {
    use feynkit_renorm::{
        baction::certified_zero,
        brst::zero_test_dimensions,
        fields::Space,
        functional::{Density, Occurrence, fresh, heads},
    };
    use symbolica::atom::Atom;
    let model = Model::builtin("sm_one_family").unwrap();
    let f = model.fields();
    let h = heads();
    let (s0, s1, mu) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Lorentz),
    );
    let d = Atom::var(h.d);
    let chain = h.gammahat.call((&mu, &s0, &s1));
    let term = |c: Atom| {
        LocalFunctional::integrate(
            Density::monomial(
                f,
                c,
                vec![
                    Occurrence::new("Ebar", vec![s0.clone()]),
                    Occurrence::new("E", vec![s1.clone()]),
                    Occurrence::new("B", vec![mu.clone()]),
                ],
            )
            .unwrap(),
        )
        .unwrap()
    };
    let two = term((&d - Atom::num(6)) * (&d - Atom::num(8)) * &chain);
    assert_eq!(zero_test_dimensions(&two).unwrap(), vec![4, 6, 8, 10]);
    let decision = certified_zero(&model, &two).unwrap();
    assert_eq!(decision.agreed(), Some(false), "{}", decision.record());
    let three = term((&d - Atom::num(6)) * (&d - Atom::num(8)) * (&d - Atom::num(10)) * &chain);
    assert_eq!(zero_test_dimensions(&three).unwrap(), vec![4, 6, 8, 10, 12]);
    assert_eq!(
        certified_zero(&model, &three).unwrap().agreed(),
        Some(false)
    );
    // (1, 5): rule 1 needs D = 16, above the maximum 14, and the term is zero up to 14: refused by name
    let five = term(
        (&d - Atom::num(6))
            * (&d - Atom::num(8))
            * (&d - Atom::num(10))
            * (&d - Atom::num(12))
            * (&d - Atom::num(14))
            * &chain,
    );
    let e = zero_test_dimensions(&five).unwrap_err().to_string();
    assert!(e.contains("up to D = 16") && e.contains("D <= 14"), "{e}");
    let e = certified_zero(&model, &five).unwrap_err().to_string();
    assert!(e.contains("up to D = 16") && e.contains("D <= 14"), "{e}");
}
