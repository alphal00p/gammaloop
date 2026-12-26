//! The explicit group evaluator (`feynkit_renorm::groups::explicit`): its
//! tables against the frozen oracle's exported tables in both embeddings of
//! `i`, and identities of the group algebra decided by
//! `vanishes_modulo_group` (`[T^a, T^b] = i f^{abc} T^c`, the Fierz identity,
//! the Jacobi identity, `d^{abc}` from traces), each with a negative control.

mod engine_support;

use engine_support::json;
use feynkit_renorm::{
    exact::{FieldArray, PrimeField},
    fields::Space,
    fingerprint::ISign,
    functional::{fresh, heads},
    groups::explicit::GroupEvaluator,
    spec::Model,
};
use symbolica::atom::Atom;

fn exported(value: &serde_json::Value) -> FieldArray {
    let shape: Vec<usize> = value["shape"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize)
        .collect();
    let data: Vec<u64> = value["data"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap())
        .collect();
    FieldArray::from_data(&shape, data).unwrap()
}

#[test]
fn tables_equal_the_oracle_in_both_embeddings() {
    let m = Model::builtin("sm").unwrap();
    let samples = json("samples/sm.json.gz");
    let h = heads();
    for (dimension, data) in samples["dimensions"].as_object().unwrap() {
        let field = PrimeField::new(data["prime"].as_u64().unwrap()).unwrap();
        let plus = GroupEvaluator::new(m.group(), 3, field.clone(), ISign::Plus).unwrap();
        let minus = GroupEvaluator::new(m.group(), 3, field.clone(), ISign::Minus).unwrap();
        for (factor, tables) in data["groups"].as_object().unwrap() {
            let t = exported(&tables["generators"]);
            assert_eq!(
                *plus.table(h.t, factor).unwrap(),
                t,
                "D = {dimension} {factor}"
            );
            let shape = t.shape().to_vec();
            let transposed = FieldArray::from_fn(&shape, |x| t.get(&[x[0], x[2], x[1]]));
            assert_eq!(*minus.table(h.t, factor).unwrap(), transposed);
            assert_eq!(
                *plus.table(h.f, factor).unwrap(),
                exported(&tables["structure_constants"])
            );
            assert_eq!(
                *minus.table(h.f, factor).unwrap(),
                exported(&tables["structure_constants"])
            );
            assert_eq!(
                *plus.table(h.dsym, factor).unwrap(),
                exported(&tables["d_tensor"])
            );
        }
    }
}

fn labels(factor: &str, n: usize, dim_adjoint: usize) -> (Vec<Atom>, Vec<Atom>) {
    let adj = Space::Adjoint {
        factor: factor.into(),
        dim: dim_adjoint,
    };
    let fund = Space::Fundamental {
        factor: factor.into(),
        dim: n,
    };
    (
        (0..4).map(|_| fresh(&adj)).collect(),
        (0..4).map(|_| fresh(&fund)).collect(),
    )
}

#[test]
fn identities_of_the_group_algebra() {
    let m = Model::builtin("sm_one_family").unwrap();
    let field = PrimeField::standard();
    let h = heads();
    for sign in [ISign::Plus, ISign::Minus] {
        let ev = GroupEvaluator::new(m.group(), 1, field.clone(), sign).unwrap();
        // in the conjugate embedding the numbers carry -i as well: the identities hold in both
        for (factor, n, na) in [("G", 3usize, 8usize), ("W", 2, 3)] {
            let (a, i) = labels(factor, n, na);
            let t = |x: &Atom, r: &Atom, c: &Atom| h.t.call((x, r, c));
            // [T^a, T^b] = i f^{abc} T^c
            let commutator = t(&a[0], &i[0], &i[2]) * t(&a[1], &i[2], &i[1])
                - t(&a[1], &i[0], &i[2]) * t(&a[0], &i[2], &i[1]);
            let rhs = Atom::i() * h.f.call((&a[0], &a[1], &a[2])) * t(&a[2], &i[0], &i[1]);
            let open = [a[0].clone(), a[1].clone(), i[0].clone(), i[1].clone()];
            assert!(
                ev.vanishes_modulo_group(&(&commutator - &rhs), &open)
                    .unwrap(),
                "{factor} {sign:?}"
            );
            assert!(
                !ev.vanishes_modulo_group(&(&commutator + &rhs), &open)
                    .unwrap(),
                "{factor} {sign:?}"
            );
            // Fierz: T^a_ij T^a_kl = 1/2 (delta_il delta_kj - 1/N delta_ij delta_kl)
            let fierz = t(&a[0], &i[0], &i[1]) * t(&a[0], &i[2], &i[3])
                - (h.delta.call((&i[0], &i[3])) * h.delta.call((&i[2], &i[1]))
                    - h.delta.call((&i[0], &i[1])) * h.delta.call((&i[2], &i[3]))
                        / Atom::num(n as i64))
                    / Atom::num(2);
            let open: Vec<Atom> = i.to_vec();
            assert!(ev.vanishes_modulo_group(&fierz, &open).unwrap(), "{factor}");
            // Jacobi: f^{abe} f^{ecd} + f^{bce} f^{ead} + f^{cae} f^{ebd} = 0
            let e = fresh(&Space::Adjoint {
                factor: factor.into(),
                dim: na,
            });
            let f = |x: &Atom, y: &Atom, z: &Atom| h.f.call((x, y, z));
            let jacobi = f(&a[0], &a[1], &e) * f(&e, &a[2], &a[3])
                + f(&a[1], &a[2], &e) * f(&e, &a[0], &a[3])
                + f(&a[2], &a[0], &e) * f(&e, &a[1], &a[3]);
            assert!(ev.vanishes_modulo_group(&jacobi, &a).unwrap(), "{factor}");
            let wrong = f(&a[0], &a[1], &e) * f(&e, &a[2], &a[3])
                - f(&a[1], &a[2], &e) * f(&e, &a[0], &a[3]);
            assert!(!ev.vanishes_modulo_group(&wrong, &a).unwrap(), "{factor}");
            // d^{abc} = 2 Tr(T^a {T^b, T^c})
            let anti = t(&a[0], &i[0], &i[1])
                * (t(&a[1], &i[1], &i[2]) * t(&a[2], &i[2], &i[0])
                    + t(&a[2], &i[1], &i[2]) * t(&a[1], &i[2], &i[0]));
            let d = h.dsym.call((&a[0], &a[1], &a[2])) - Atom::num(2) * anti;
            assert!(ev.vanishes_modulo_group(&d, &a[..3]).unwrap(), "{factor}");
        }
        // the non-group part separates terms: g T^a and g' T^a do not cancel
        let (a, i) = labels("W", 2, 3);
        let g = Atom::var(feynkit_renorm::functional::parameter_symbol("g", true));
        let gp = Atom::var(feynkit_renorm::functional::parameter_symbol("gp", true));
        let e = &g * h.t.call((&a[0], &i[0], &i[1])) - &gp * h.t.call((&a[0], &i[0], &i[1]));
        assert!(
            !ev.vanishes_modulo_group(&e, &[a[0].clone(), i[0].clone(), i[1].clone()])
                .unwrap()
        );
    }
}

#[test]
fn a_summed_group_label_shared_with_a_field_is_refused() {
    // f^{abc} G^a G^b dG^c with no open label gave a false zero (the adjoint labels
    // of the fields were summed over the group part alone); now refused unless they are declared open
    let m = Model::builtin("sm_one_family").unwrap();
    let ev = GroupEvaluator::new(m.group(), 1, PrimeField::standard(), ISign::Plus).unwrap();
    let h = heads();
    let adj = || {
        fresh(&Space::Adjoint {
            factor: "G".into(),
            dim: 8,
        })
    };
    let (a, b, c) = (adj(), adj(), adj());
    let (mu, nu, rho) = (
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
    );
    // the fields as non-group factors carrying a Lorentz and an adjoint label
    let field = symbolica::symbol!("test_field_g");
    let cubic = h.f.call((&a, &b, &c))
        * field.call((&mu, &a))
        * field.call((&nu, &b))
        * field.call((&rho, &c));
    let refused = ev.vanishes_modulo_group(&cubic, &[]);
    assert!(
        matches!(
            &refused,
            Err(feynkit_renorm::fingerprint::FingerprintError::SharedGroupLabel { .. })
        ),
        "{refused:?}"
    );
    // a label left out of the open list is refused as well
    assert!(
        ev.vanishes_modulo_group(&cubic, &[a.clone(), b.clone()])
            .is_err()
    );
    // with the labels open: not zero (f is not zero)
    assert!(
        !ev.vanishes_modulo_group(&cubic, &[a.clone(), b.clone(), c.clone()])
            .unwrap()
    );
    // a dummy summed inside the group part alone is fine: f^{acd} f^{bcd} - 3 delta^{ab} = 0
    let (d, e) = (adj(), adj());
    let casimir = h.f.call((&a, &d, &e)) * h.f.call((&b, &d, &e)) * field.call((&mu, &a))
        - Atom::num(3) * h.delta.call((&a, &b)) * field.call((&mu, &a));
    assert!(
        ev.vanishes_modulo_group(&casimir, &[a.clone(), b.clone()])
            .unwrap()
    );
}

/// The split done once and the memo of group products change no decision. One memo is shared by every call below:
/// the same product with OTHER open labels is another array (`Tr(T^a T^b)` summed over the fundamental label is
/// `delta^{ab} / 2`; with that label open it is not), and each term's number scales its product (the commutator
/// with numbers 2/3 and 2i/3, and `p1 p2 T^a T^b`, zero in the standard prime only).
#[test]
fn the_split_and_the_memo_change_no_decision() {
    use feynkit_renorm::functional::label;
    use feynkit_renorm::groups::explicit::{GroupMemo, split_modulo_group};
    let model = Model::builtin("sm_one_family").unwrap();
    let field = PrimeField::standard();
    let ev = GroupEvaluator::new(model.group(), 1, field.clone(), ISign::Plus).unwrap();
    let adj = |n| {
        label(
            &Space::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let fund = |n| {
        label(
            &Space::Fundamental {
                factor: "G".into(),
                dim: 3,
            },
            n,
        )
    };
    let h = heads();
    let (a, b, c, i, j, k) = (adj(0), adj(1), adj(2), fund(0), fund(1), fund(2));
    let mut memo = GroupMemo::default();
    let mut decide = |e: &Atom, open: &[Atom]| {
        let split = split_modulo_group(e, open).unwrap();
        let memoised = ev.vanishes_split(&split, &mut memo).unwrap();
        // the one-call route (a fresh memo) agrees
        assert_eq!(memoised, ev.vanishes_modulo_group(e, open).unwrap(), "{e}");
        memoised
    };
    // Tr(T^a T^b) with the fundamental label open: not zero; then summed: delta^{ab}/2, so the difference is zero
    let trace = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &i));
    assert!(!decide(&trace, &[a.clone(), b.clone(), i.clone()]));
    let delta = h.delta.call((&a, &b));
    let half = Atom::num(1) / Atom::num(2);
    assert!(decide(
        &(trace.clone() - half * delta),
        &[a.clone(), b.clone()]
    ));
    // numbers scale their products: (2/3) [T^a, T^b] - (2/3) i f^{abc} T^c = 0, and (2/3) [T^a, T^b] alone is not
    let open = [a.clone(), b.clone(), i.clone(), j.clone()];
    let two_thirds = Atom::num(2) / Atom::num(3);
    let comm = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j))
        - h.t.call((&b, &i, &k)) * h.t.call((&a, &k, &j));
    let ft = Atom::i() * h.f.call((&a, &b, &c)) * h.t.call((&c, &i, &j));
    assert!(decide(&(two_thirds.clone() * (comm.clone() - ft)), &open));
    assert!(!decide(&(two_thirds * comm), &open));
    // p1 p2 T^a T^b: zero in the standard prime (the number is scaled, not dropped)
    let p = i64::try_from(i128::from(field.p()) * i128::from(PrimeField::second().p())).unwrap();
    let tt = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j));
    assert!(decide(&(Atom::num(p) * tt.clone()), &open));
    assert!(!decide(&tt, &open));
    assert!(!memo.is_empty());
}

/// A memo is bound to the first evaluator that uses it; another evaluator (another prime, or the other embedding of
/// `i`) is refused, so no caller can reuse one memo across fields.
#[test]
fn a_memo_is_bound_to_its_evaluator() {
    use feynkit_renorm::functional::label;
    use feynkit_renorm::groups::explicit::{GroupMemo, split_modulo_group};
    let model = Model::builtin("sm_one_family").unwrap();
    let ev = |f: PrimeField, s: ISign| GroupEvaluator::new(model.group(), 1, f, s).unwrap();
    let adj = |n| {
        label(
            &Space::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let fund = |n| {
        label(
            &Space::Fundamental {
                factor: "G".into(),
                dim: 3,
            },
            n,
        )
    };
    let h = heads();
    let (a, b, i, j, k) = (adj(0), adj(1), fund(0), fund(1), fund(2));
    let tt = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j));
    let split = split_modulo_group(&tt, &[a, b, i, j]).unwrap();
    let mut memo = GroupMemo::default();
    let first = ev(PrimeField::standard(), ISign::Plus);
    assert!(!first.vanishes_split(&split, &mut memo).unwrap());
    assert!(
        !first.vanishes_split(&split, &mut memo).unwrap(),
        "the same evaluator reuses it"
    );
    for other in [
        ev(PrimeField::second(), ISign::Plus),
        ev(PrimeField::standard(), ISign::Minus),
    ] {
        let e = other
            .vanishes_split(&split, &mut memo)
            .unwrap_err()
            .to_string();
        assert!(e.contains("a group memo bound to another evaluator"), "{e}");
    }
}
