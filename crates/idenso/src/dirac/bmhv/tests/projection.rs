//! The subspaces as slices of the full space, joined to it by the symmetric `Π`.

use super::*;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::representation::Representation;
use spenso::{broadcast_symbol, shadowing::sym, tensor_symbol};
use symbolica::function;

fn four() -> Representation<Minkowski> {
    Minkowski {}.new_rep(4)
}

fn component(name: &str, space: Representation<Minkowski>, index_name: &str) -> Atom {
    FunctionBuilder::new(vector_symbol(name))
        .add_arg(space.to_symbolic([index(index_name)]))
        .finish()
}

fn project(expression: &Atom) -> Atom {
    spaces()
        .physical_projection(&SymbolicTensor::infer(expression.clone()).unwrap())
        .unwrap()
        .into_expression()
}

fn projection(first: Atom, second: Atom) -> Atom {
    FunctionBuilder::new(ETS.proj)
        .add_arg(first)
        .add_arg(second)
        .finish()
}

#[test]
fn the_spaces_of_the_scheme_are_slices_of_the_full_space() {
    test_initialize();
    let spaces = spaces();
    for (space, representation) in [
        (Bar, spaces.bar_rep()),
        (Hat, spaces.hat_rep()),
        (Full, spaces.full_rep()),
    ] {
        let dimension = representation.dim.to_symbolic();
        assert_eq!(spaces.space(dimension.as_view()), Some(space));
        assert_eq!(spaces.dimension(space), dimension);
    }
    let other = BmhvSpaces::new(symbol!("bmhv_test::other_d"), spaces.hat()).unwrap();
    for unrelated in [
        // Bare sizes carry no provenance.
        Atom::num(4),
        Atom::var(spaces.hat()),
        // Other slices of `d`, and the same slices of another space.
        spaces.full_dim().slice(0, 3).unwrap().to_symbolic(),
        spaces.full_dim().slice(4, 4).unwrap().to_symbolic(),
        other.bar_dim().to_symbolic(),
        other.hat_dim().to_symbolic(),
    ] {
        assert_eq!(spaces.space(unrelated.as_view()), None, "{unrelated}");
    }
}

#[test]
fn native_and_barred_four_spaces_do_not_contract() {
    test_initialize();
    let bar = spaces().bar_rep();
    let mixed = component("p", four(), "mu") * component("q", bar, "mu");
    assert_eq!(simplify(&mixed), mixed);
    // Each space still contracts with itself, beside the other.
    let (p, q) = (vector("p", Bar), vector("q", Bar));
    let separate = component("p", four(), "mu")
        * component("q", four(), "mu")
        * component("p", bar, "nu")
        * component("q", bar, "nu");
    let product = ETS.metric_literal(p, q);
    assert_same(&simplify(&separate), &(native(&product) * &product));
    // A native matrix is not one of the barred matrices of the scheme, so a
    // word that mixes them is not ordered.
    let word = open(vec![
        gamma!(slot(Hat, "a")),
        gamma!(four().to_symbolic([index("mu")])),
        gamma!(slot(Bar, "nu")),
    ]);
    assert_eq!(simplify(&word), word);
}

#[test]
fn the_physical_projection_forgets_the_full_space() {
    test_initialize();
    let spaces = spaces();
    let slot_four = |name: &str| four().to_symbolic([index(name)]);
    let native_metric = ETS.metric_literal(slot_four("mu"), slot_four("nu"));
    for expression in [
        metric(Full, "mu", "nu"),
        metric(Bar, "mu", "nu"),
        embedding(Bar, "mu", "nu"),
    ] {
        assert_eq!(project(&expression), native_metric, "{expression}");
    }
    // The barred part of a full index pair closes in the native space.
    assert_eq!(
        project(&(embedding(Bar, "mu", "x") * embedding(Bar, "nu", "x"))),
        native_metric
    );
    assert_eq!(
        project(&(embedding(Hat, "mu", "y") * embedding(Hat, "nu", "y"))),
        Atom::Zero
    );
    // An embedding next to a barred component.
    assert_eq!(
        project(&(embedding(Bar, "mu", "x") * component("p", spaces.bar_rep(), "x"))),
        component("p", four(), "mu")
    );
    for space in [Full, Bar] {
        let tensor = open(vec![gamma!(vector("p", space)), gamma!(slot(space, "mu"))]);
        let projected = project(&tensor);
        assert!(!projected.contains_symbol(spaces.full()), "{projected}");
        assert_eq!(
            projected,
            open(vec![
                gamma!(native(&vector("p", Bar))),
                gamma!(slot_four("mu"))
            ])
        );
    }
    // A slice within the barred space keeps its coordinates.
    let spatial = spaces.full_rep().slice(1, 3).unwrap();
    assert_eq!(
        project(&projection(
            slot(Full, "mu"),
            spatial.to_symbolic([index("i")])
        )),
        projection(
            slot_four("mu"),
            four().slice(1, 3).unwrap().to_symbolic([index("i")])
        )
    );
}

/// An index whose name looks like a pattern wildcard leaves `Π` without its
/// intrinsic identities until the projection applies them literally.
#[test]
fn the_physical_projection_identifies_wildcard_spelled_indices() {
    test_initialize();
    let label = |name: &str| Atom::var(symbol!(&format!("bmhv_test::{name}_")));
    let expression = projection(
        spaces().full_rep().to_symbolic([label("mu")]),
        spaces().bar_rep().to_symbolic([label("x")]),
    );
    let projected = project(&expression);
    assert!(!projected.contains_symbol(ETS.proj), "{projected}");
    assert_eq!(
        projected,
        ETS.metric_literal(
            four().to_symbolic([label("mu")]),
            four().to_symbolic([label("x")])
        )
    );
}

/// `Π` is symmetric: Symbolica stores its ports in its own order, and the scheme
/// recognizes the full one by its space.
#[test]
fn the_order_of_the_projection_ports_is_irrelevant() {
    test_initialize();
    let spaces = spaces();
    for space in [Bar, Hat] {
        let full = slot(Full, "a");
        for sub in [
            slot(space, "a"),
            slot(space, "x"),
            vector("k", space),
            vector("q", space),
        ] {
            let forward = projection(full.clone(), sub.clone());
            let backward = projection(sub.clone(), full.clone());
            assert_eq!(forward, backward);
            assert_eq!(
                spaces.embedding_parts(backward.as_view()),
                Some((space, full.as_view(), sub.as_view()))
            );
            for (first, second) in [(&full, &sub), (&sub, &full)] {
                assert_eq!(
                    spaces.embedding_ports(first.as_view(), second.as_view()),
                    Some((space, full.as_view(), sub.as_view()))
                );
            }
            for other in [
                component("p", spaces.full_rep(), "a"),
                open(vec![gamma!(full.clone()), gamma5!()]),
                metric(Full, "a", "b"),
                embedding(space, "a", "z"),
            ] {
                let reduced = simplify(&(&backward * &other));
                assert_same(&reduced, &simplify(&(&forward * &other)));
                // The contracted full index is gone.
                assert!(!reduced.contains(&full), "{reduced}");
            }
            // Both orders are refused alike for equal labels on two spaces.
            let projected = |expression: &Atom| {
                spaces
                    .physical_projection(&SymbolicTensor::infer(expression.clone()).unwrap())
                    .map(SymbolicTensor::into_expression)
                    .map_err(|error| error.to_string())
            };
            assert_eq!(projected(&backward), projected(&forward));
            let selected = vector("k", Full);
            let embed = |expression: &Atom| {
                spaces
                    .embed_in_full_space(
                        &SymbolicTensor::infer(expression.clone()).unwrap(),
                        [selected.clone()],
                    )
                    .unwrap()
                    .into_expression()
            };
            let embedded = embed(&backward);
            assert_eq!(canonical(&embedded), canonical(&embed(&forward)));
            assert_same(
                &canonical(&simplify(&embedded)),
                &canonical(&simplify(&backward)),
            );
        }
    }
    // Two ports of one space, or of the two subspaces, are not an embedding.
    for (first, second) in [(Full, Full), (Bar, Bar), (Bar, Hat)] {
        let (first, second) = (slot(first, "a"), slot(second, "x"));
        assert_eq!(
            spaces.embedding_ports(first.as_view(), second.as_view()),
            None
        );
    }
}

/// The barred and hatted parts of the full metric have no shorter form.
#[test]
fn projections_joined_in_a_subspace_are_preserved() {
    test_initialize();
    for space in [Bar, Hat] {
        let part = embedding(space, "mu", "x") * embedding(space, "nu", "x");
        assert_eq!(canonical(&simplify(&part)), canonical(&part));
        // The part is idempotent, and its trace counts the coordinates.
        let next = embedding(space, "nu", "y") * embedding(space, "rho", "y");
        let renamed = embedding(space, "mu", "x") * embedding(space, "rho", "x");
        assert_eq!(canonical(&simplify(&(&part * next))), canonical(&renamed));
        let trace = simplify(&(part * metric(Full, "mu", "nu")));
        let size = match space {
            Bar => Atom::num(4),
            _ => Atom::var(spaces().hat()),
        };
        assert_eq!(trace, size);
    }
    // The two parts annihilate each other.
    let mixed = embedding(Bar, "mu", "x")
        * embedding(Bar, "nu", "x")
        * embedding(Hat, "nu", "y")
        * embedding(Hat, "rho", "y");
    assert_eq!(simplify(&mixed), Atom::Zero);
}

/// `gamma0` is the time component of the barred matrices.
#[test]
fn gamma0_is_a_barred_matrix() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    let q = |space| gamma!(vector("q", space));
    assert_same(
        &simplify(&open(vec![gamma0!(), gamma0!()])),
        &identity_matrix(),
    );
    // It anticommutes with gamma5 and with every hatted matrix.
    assert_same(
        &simplify(&open(vec![gamma0!(), gamma5!(), gamma0!()])),
        &-open(vec![gamma5!()]),
    );
    assert_same(
        &simplify(&(open(vec![gamma0!(), q(Hat)]) + open(vec![q(Hat), gamma0!()]))),
        &Atom::Zero,
    );
    // gamma^a gamma0 gamma_a = (2 - D) gamma0 with D = 4 barred, -dh hatted,
    // and their sum for a full pair.
    for (space, value) in [
        (Bar, Atom::num(-2)),
        (Hat, -&dh),
        (Full, -&dh - Atom::num(2)),
    ] {
        assert_same(
            &simplify(&open(vec![g(space, "a"), gamma0!(), g(space, "a")])),
            &(value * open(vec![gamma0!()])),
        );
    }
    // tr(gamma0 qslash) is four times the time component of the barred vector,
    // and the hatted part does not contribute.
    let barred = simplify(&closed(vec![gamma0!(), q(Bar)]));
    assert!(!barred.contains_symbol(SPENSO_TAG.trace), "{barred}");
    assert!(!barred.is_zero());
    assert_same(&simplify(&closed(vec![gamma0!(), q(Full)])), &barred);
    assert_same(&simplify(&closed(vec![gamma0!(), q(Hat)])), &Atom::Zero);
    let native_trace = simplify_with(
        &native(&closed(vec![gamma0!(), q(Bar)])),
        &default_settings(),
    );
    assert_same(&project(&barred), &native_trace);
}

/// The term that breaks the naive axial Ward identity sits in the hatted part
/// of the momentum, and closed full pairs count `4 + dh` coordinates.
#[test]
fn evanescent_parts_of_ward_identities_survive_as_hatted_objects() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    let k = |space| gamma!(vector("k", space));
    // kslash gamma5 + gamma5 kslash = 2 khat-slash gamma5.
    let anomalous = simplify(&(open(vec![k(Full), gamma5!()]) + open(vec![gamma5!(), k(Full)])));
    assert_same(&anomalous, &(Atom::num(2) * open(vec![k(Hat), gamma5!()])));
    // A barred current has no such term.
    assert_same(
        &simplify(&(open(vec![k(Bar), gamma5!()]) + open(vec![gamma5!(), k(Bar)]))),
        &Atom::Zero,
    );
    // Its square closes into khat^2, the source of the anomaly.
    let khat = vector("k", Hat);
    assert_same(
        &simplify(&closed(vec![k(Hat), gamma5!(), k(Hat), gamma5!()])),
        &(Atom::num(4) * ETS.metric_literal(&khat, &khat)),
    );
    // Three nested full pairs.
    let dirac = &dh + Atom::num(4);
    assert_same(
        &simplify(&closed(vec![
            g(Full, "a"),
            g(Full, "b"),
            g(Full, "c"),
            g(Full, "c"),
            g(Full, "b"),
            g(Full, "a"),
        ])),
        &(Atom::num(4) * dirac.pow(3)),
    );
    // Odd hatted blocks vanish.
    assert_same(
        &simplify(&closed(vec![
            g(Hat, "a"),
            g(Bar, "mu"),
            g(Bar, "nu"),
            g(Bar, "rho"),
            gamma5!(),
        ])),
        &Atom::Zero,
    );
}

/// Equal labels on the full and the barred space are two free indices, which
/// one native slot cannot hold.
#[test]
fn the_physical_projection_refuses_to_identify_free_indices() {
    test_initialize();
    let spaces = spaces();
    let bar = spaces.bar_rep();
    let refused = |expression: Atom| {
        assert!(
            matches!(
                spaces.physical_projection(&SymbolicTensor::infer(expression.clone()).unwrap()),
                Err(BmhvError::ProjectedIndexCollision(_))
            ),
            "{expression}"
        );
    };
    refused(embedding(Bar, "i", "i"));
    refused(component("p", spaces.full_rep(), "i") * component("q", bar, "i"));
    refused(component("p", spaces.full_rep(), "i") * component("q", four(), "i"));
    refused(component("p", bar, "i") * component("q", four(), "i"));
    refused(
        component("p", bar.slice(1, 3).unwrap(), "i")
            * component("q", four().slice(1, 3).unwrap(), "i"),
    );

    let native_slot = |name: &str| four().to_symbolic([index(name)]);
    assert_eq!(
        project(&embedding(Bar, "i", "j")),
        ETS.metric_literal(native_slot("i"), native_slot("j"))
    );
    // Different subspaces, and the hatted one, stay apart.
    assert_eq!(
        project(
            &(component("p", spaces.full_rep(), "i")
                * component("q", bar.slice(1, 3).unwrap(), "i"))
        ),
        component("p", four(), "i") * component("q", four().slice(1, 3).unwrap(), "i")
    );
    assert_eq!(project(&embedding(Hat, "i", "i")), Atom::Zero);
}

#[test]
fn the_physical_projection_drops_hatted_ports_without_an_index() {
    test_initialize();
    let spaces = spaces();
    let port = |space: Representation<Minkowski>| space.to_symbolic([]);
    let (full, bar, hat) = (spaces.full_rep(), spaces.bar_rep(), spaces.hat_rep());
    assert_eq!(project(&projection(port(full), port(hat))), Atom::Zero);
    assert_eq!(
        project(&projection(slot(Full, "mu"), port(hat))),
        Atom::Zero
    );
    let tensor = FunctionBuilder::new(tensor_symbol!("bmhv_test::unresolved"));
    assert_eq!(
        project(&tensor.clone().add_arg(port(hat)).finish()),
        Atom::Zero
    );
    assert_eq!(
        project(&tensor.clone().add_arg(port(bar)).finish()),
        tensor.add_arg(port(four())).finish()
    );
    assert_eq!(
        project(&projection(port(full), port(bar))),
        ETS.metric_literal(port(four()), port(four()))
    );
}

/// `(k.p)^2 - k^2 p^2 + 4`, where every sum closes its own pairs. Multiplied out as
/// a scalar with one index name for all of them, the first two terms are equal.
#[test]
fn the_physical_projection_tells_sums_with_one_index_name_apart() {
    test_initialize();
    let [k, p] = ["k", "p"].map(|name| native(&vector(name, Bar)));
    let dot = |left: &Atom, right: &Atom| ETS.metric_literal(left.clone(), right.clone());
    let expected = dot(&k, &p).pow(2) - dot(&k, &k) * dot(&p, &p) + 4;
    for space in [spaces().bar_rep(), four()] {
        for names in [["x", "x"], ["x", "y"]] {
            let pairs = |sum: usize| {
                [("k", "p"), ("k", "k"), ("p", "p")].map(|(left, right)| {
                    component(left, space, names[sum]) * component(right, space, names[sum])
                })
            };
            let ([a, b, c], [a2, _, c2]) = (pairs(0), pairs(1));
            for input in [
                (&a + 1) * (&a2 + 2) - (&b + 1) * &c2 - &a * 3 + &c + 2,
                (&a + 1).pow(2) - (&b + 1) * &c2 - &a * 2 + &c + 3,
            ] {
                assert_same(&project(&input), &expected);
            }
        }
    }
}

/// A term vanishes with a hatted factor. `1 / (1 + khat^2)` is 1 in four dimensions
/// and `1 / khat^2` has no limit, so neither may be dropped.
#[test]
fn the_physical_projection_drops_hatted_factors_and_refuses_them_in_scalar_arguments() {
    test_initialize();
    let square = |space| ETS.metric_literal(vector("k", space), vector("k", space));
    let hat = square(Hat);
    let other = ETS.metric_literal(vector("q", Hat), vector("q", Hat));
    let (one, n) = (Atom::one(), index("n"));
    let call = |argument: Atom| function!(symbol!("bmhv_test::form_factor"), argument);
    let places: [&dyn Fn(&Atom) -> Atom; 7] = [
        &|square| (&one + square).pow(-1),
        &|square| (&one + square).pow(&n),
        &|square| Atom::num(2).pow(square),
        &|square| square.pow(-1),
        &|square| square.pow(&n),
        &|square| call(square.clone()),
        &|square| call(&n + square),
    ];
    for place in places {
        for input in [
            place(&hat),
            place(&(&hat + square(Full))),
            &other * place(&hat),
            component("q", spaces().full_rep(), "mu") * place(&hat),
        ] {
            let result =
                spaces().physical_projection(&SymbolicTensor::infer(input.clone()).unwrap());
            assert!(
                matches!(result, Err(BmhvError::HattedScalarArgument(_))),
                "{input}"
            );
        }
        for space in [Full, Bar] {
            assert_same(
                &project(&place(&square(space))),
                &place(&native(&square(Bar))),
            );
            assert_eq!(project(&(&hat * place(&square(space)))), Atom::Zero);
        }
    }
    assert_eq!(project(&((&one + &hat).pow(2) * (&hat + &n))), n);
    // A chain is linear in its letters.
    let letter = |space| gamma!(vector("k", space));
    assert_eq!(project(&open(vec![letter(Hat), letter(Bar)])), Atom::Zero);
    let sum = letter(Hat) + letter(Bar);
    let other = gamma!(vector("q", Bar));
    assert_same(
        &project(&open(vec![sum.clone(), other.clone()])),
        &native(&open(vec![letter(Bar), other.clone()])),
    );
    // A trace keeps the sum in its word.
    let closed = SymbolicTensor::infer(closed(vec![sum, other])).unwrap();
    assert!(matches!(
        spaces().physical_projection(&closed),
        Err(BmhvError::HattedScalarArgument(_))
    ));
}

/// A term vanishes only with a free hatted object at a place in which it is linear.
#[test]
fn the_physical_projection_drops_hatted_objects_at_linear_places_only() {
    test_initialize();
    let spaces = spaces();
    let port = |space: Representation<Minkowski>| space.to_symbolic([]);
    let (full, hat) = (spaces.full_rep(), spaces.hat_rep());
    let square = |name| ETS.metric_literal(vector(name, Hat), vector(name, Hat));
    let (s, one) = (square("k"), Atom::one());
    let (khat, a) = (component("k", hat, "a"), slot(Hat, "a"));
    let fifth = compact_basis(4, Full);
    let tensor = tensor_symbol!("bmhv_test::unresolved");
    let call = symbol!("bmhv_test::form_factor");
    let letter = |argument: Atom| gamma!(argument);
    for input in [
        &khat * component("q", full, "mu"),
        (&s + square("q")) * index("n"),
        function!(tensor, port(hat)),
        function!(tensor, &a),
        function!(tensor, vector("k", Hat)),
        closed(vec![letter(vector("k", Hat)), letter(vector("q", Bar))]),
        ETS.metric_literal(&fifth, vector("k", Full)),
        open(vec![letter(fifth.clone()), letter(vector("q", Bar))]),
        // A bracket stays closed inside a letter.
        open(vec![
            function!(SPENSO_TAG.bracket, letter(vector("k", Hat))),
            letter(vector("q", Bar)),
        ]),
        // More hatted factors than a counter holds.
        ["k", "q", "p", "r", "l"]
            .map(|name| ETS.metric_literal(compact_basis(0, Hat), vector(name, Hat)))
            .into_iter()
            .fold(Atom::one(), |product, factor| {
                product * factor.pow(1_i64 << 62)
            }),
        // Zero beside a full index that is still summed.
        &khat * open(vec![letter(slot(Full, "b")), letter(slot(Full, "b"))]),
    ] {
        assert_eq!(project(&input), Atom::Zero, "{input}");
    }
    let refusal = |input: &Atom| {
        let tensor = SymbolicTensor::infer(input.clone()).unwrap();
        spaces.physical_projection(&tensor).unwrap_err()
    };
    let matrix = function!(tensor, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let [k, q] = ["k", "q"].map(|name| vector(name, Full));
    let bar = spaces.bar_rep();
    let other_slice = Minkowski {}.new_rep(spaces.full_dim().slice(4, 2).unwrap());
    for (factor, place) in [
        // The label of a tensor and the operand of a broadcast are scalar arguments.
        (&one, function!(tensor, &s)),
        (&one, function!(tensor, &s, slot(Bar, "mu"))),
        (&one, function!(vector_symbol("k"), &s, slot(Bar, "mu"))),
        (&one, function!(broadcast_symbol!("bmhv_test::shift"), &s)),
        (&one, function!(call, &khat)),
        (&one, function!(call, &one + &khat)),
        (&one, function!(call, &one + embedding(Hat, "mu", "y"))),
        (&one, (&one + &a).pow(-1)),
        (&one, Atom::num(2).pow(&a)),
        (&square("q"), s.pow(-1)),
        // The argument of a coordinate vector is a coordinate.
        (&one, function!(ETS.delta, s.pow(-1), slot(Bar, "mu"))),
        (&one, function!(ETS.delta, s.pow(-1), &a)),
    ] {
        match refusal(&(factor * &place)) {
            BmhvError::HattedScalarArgument(named) => {
                assert_eq!(named, place.to_canonical_string());
            }
            error => panic!("{factor} * {place}: {error}"),
        }
    }
    let other = function!(vector_symbol("q"), port(other_slice));
    let labelled = function!(vector_symbol("k"), s.pow(-1), port(hat));
    for (factor, place) in [
        (&one, khat.pow(-2)),
        (
            &one,
            (&one + projection(slot(Full, "mu"), vector("k", Hat)).pow(2)).pow(-1),
        ),
        // Summed slots do not vanish, also beside a factor which does.
        (&one, (&one + khat.pow(2)).pow(-1)),
        (&s, (khat.pow(2) + component("q", hat, "b").pow(2)).pow(-1)),
        (&s, function!(SPENSO_TAG.bracket, khat.pow(2)).pow(-1)),
        // A full index sums over the hatted directions, `g(mu, nu)^-2` is `1 / d`.
        (&one, metric(Full, "mu", "nu").pow(-2)),
        (&one, function!(tensor, slot(Full, "mu")).pow(-2)),
        (&s, (component("q", full, "b").pow(2) + 1).pow(-1)),
        (&s, (trace!(port(full); Vec::<Atom>::new()) - 4).pow(-1)),
        (
            &s,
            chain!(&k, &q; vec![matrix.clone(), matrix.clone()]).pow(-1),
        ),
        // Another slice of the full space.
        (
            &one,
            (&one + component("q", other_slice, "b").pow(2)).pow(-1),
        ),
        (&one, (&one + ETS.metric_literal(&other, &other)).pow(-1)),
        // The label of a vector without an index.
        (&one, projection(slot(Full, "mu"), labelled)),
        (
            &one,
            ETS.metric_literal(
                function!(vector_symbol("k"), &s, port(bar)),
                vector("q", Bar),
            ),
        ),
    ] {
        let error = refusal(&(factor * &place));
        assert!(
            matches!(error, BmhvError::HattedScalarArgument(_)),
            "{factor} * {place}: {error}"
        );
    }
    let [start, end] = ["mu", "nu"].map(|name| slot(Full, name));
    let placeholder = full.to_symbolic([Atom::var(SPENSO_TAG.chain_in)]);
    for [start, end] in [[&start, &end], [&k, &q], [&placeholder, &end]] {
        let word = chain!(start, end; vec![matrix.clone()]);
        let [full, four] = [Atom::var(spaces.full()), Atom::num(4)].map(|atom| atom.to_pattern());
        assert_same(&project(&word), &word.replace(full).with(four));
    }
    // The coordinate 0 of the hatted space is the coordinate 4 of the full one. Two
    // coordinate vectors can have a product which is not zero, here -1.
    let also_fifth = compact_basis(0, Hat);
    let many = ["k", "q", "p", "r"].map(|name| {
        ETS.metric_literal(&fifth, vector(name, Full))
            .pow(1_i64 << 62)
    });
    for input in [
        ETS.metric_literal(&fifth, &fifth),
        projection(fifth.clone(), also_fifth.clone()),
        open(vec![letter(fifth.clone()), letter(fifth.clone())]),
        open(vec![letter(fifth.clone()), letter(compact_basis(5, Full))]),
        closed(vec![letter(fifth.clone()), letter(also_fifth)]),
        many.into_iter()
            .fold(Atom::one(), |product, factor| product * factor),
    ] {
        let error = refusal(&input);
        assert!(
            matches!(error, BmhvError::CoordinateProduct),
            "{input}: {error}"
        );
    }
    // One index in two spellings.
    let head = symbol!("bmhv_test::h", tags = [SPENSO_TAG.index.clone()]);
    let [short, long] =
        [function!(head, 7), function!(head, 7, 0)].map(|index| hat.to_symbolic([index]));
    for input in [
        function!(vector_symbol("k"), &short) * function!(vector_symbol("q"), &long),
        open(vec![letter(short), letter(long)]),
        basis(4, slot(Full, "mu")).pow(2),
        projection(slot(Hat, "y"), fifth.clone()) * basis(0, slot(Hat, "y")),
        // A word over the full space sums over its indices.
        trace!(port(full); Vec::<Atom>::new()),
        trace!(port(hat); Vec::<Atom>::new()),
        chain!(&start, &end; vec![matrix.clone(), matrix.clone()]),
        chain!(&start, &end; vec![sym([matrix.clone(), matrix.clone()])]),
        chain!(&k, &q; vec![matrix.clone(), matrix]),
    ] {
        let error = refusal(&input);
        assert!(matches!(error, BmhvError::OpenDummy(_)), "{input}: {error}");
    }
}

/// A place that is not linear passes without a Lorentz object, with only scalar products
/// of two full vectors, or with only barred and native objects that have indices in at
/// most one of these two spaces. `q^2 - qbar^2` is `qhat^2`, so `qhat^2 / (q^2 - qbar^2)`
/// is 1 and `1 / (q^2 - qbar^2)` has no limit.
#[test]
fn the_physical_projection_admits_places_with_a_known_limit_only() {
    test_initialize();
    let spaces = spaces();
    let [full, bar] = [spaces.full_rep(), spaces.bar_rep()];
    let square = |name, space| ETS.metric_literal(vector(name, space), vector(name, space));
    let [q, barred, hatted] = [Full, Bar, Hat].map(|space| square("q", space));
    let native_square = native(&barred);
    let summed = |space, name| component("q", space, name).pow(2);
    let letter = |name, space| gamma!(vector(name, space));
    let trace = closed(vec![letter("q", Full), letter("q", Full)]);
    let pair = |left, right, space| component(left, space, "x") * component(right, space, "x");
    let named = |left, right, space: Representation<Minkowski>| {
        let port = space.to_symbolic([Atom::var(spaces.full())]);
        function!(vector_symbol(left), &port) * function!(vector_symbol(right), &port)
    };
    let (one, n, other) = (Atom::one(), index("n"), component("k", full, "nu"));
    let call = symbol!("bmhv_test::form_factor");
    let tensor = tensor_symbol!("bmhv_test::unresolved");
    let places = |argument: &Atom| {
        [
            argument.pow(-1),
            argument.pow(&n),
            Atom::num(2).pow(argument),
            argument.log(),
            function!(call, argument),
            function!(call, &n, argument),
            function!(tensor, argument, slot(Bar, "mu")),
        ]
    };
    for argument in [
        &q - &barred,
        &q - &native_square,
        &q - &barred + 1,
        &trace - &barred * 4,
        (&q + 1).pow(-1) - (&barred + 1).pow(-1),
        summed(full, "x") - summed(bar, "y"),
        // Two indices of one name, `(k.p)^2 - k^2 p^2`.
        pair("k", "p", four()) * pair("k", "p", bar) - pair("k", "k", four()) * pair("p", "p", bar),
        // This trace is `2 qhat^2`, and a tensor of full vectors is as unknown.
        closed(vec![
            letter("q", Full),
            projector(true),
            letter("q", Full),
            projector(true),
        ]),
        function!(tensor, vector("q", Full)),
        ETS.metric_literal(&trace * vector("k", Full), vector("p", Full)),
        // The same with the name of the full dimension.
        named("k", "p", four()) * named("k", "p", bar)
            - named("k", "k", four()) * named("p", "p", bar),
        // These two do not vanish. Their refusal is the price of the rule.
        &q + square("p", Bar),
        trace.clone(),
    ] {
        for place in places(&argument) {
            for factor in [&one, &hatted, &other] {
                let input = factor * &place;
                let result =
                    spaces.physical_projection(&SymbolicTensor::infer(input.clone()).unwrap());
                assert!(
                    matches!(result, Err(BmhvError::HattedScalarArgument(_))),
                    "{input}"
                );
            }
        }
    }
    // All arguments of one call that are not linear are one place.
    for place in [
        function!(call, &q, &barred),
        function!(tensor, &q, &barred, slot(Bar, "mu")),
        q.pow(&barred),
    ] {
        for factor in [&one, &hatted, &other] {
            let tensor = SymbolicTensor::infer(factor * &place).unwrap();
            assert!(
                matches!(
                    spaces.physical_projection(&tensor),
                    Err(BmhvError::HattedScalarArgument(named)) if named == place.to_canonical_string()
                ),
                "{factor} * {place}"
            );
        }
    }
    let squares = |space| function!(call, square("q", space), square("p", space));
    // A multiple of a vector is a vector, also with a scalar product in the factor.
    let multiple = |space| {
        let product = vector("k", space) * &n * square("q", space);
        function!(call, ETS.metric_literal(product, vector("p", space)))
    };
    for space in [Full, Bar] {
        assert_same(&project(&squares(space)), &native(&squares(Bar)));
        assert_same(&project(&multiple(space)), &native(&multiple(Bar)));
    }
    let dot = |left, right| native(&ETS.metric_literal(vector(left, Bar), vector(right, Bar)));
    // The projection writes some of the closed pairs as a metric.
    let closed_pair = |value: &Atom| {
        value
            .replace(pair("k", "p", four()).to_pattern())
            .with(dot("k", "p").to_pattern())
    };
    // The dimensions are numbers here, and only a representation is an object.
    let [d, dh] = [spaces.full(), spaces.hat()].map(Atom::var);
    let (mass, scale) = (index("m").pow(2), index("scale").pow(2));
    let momentum = |left, right| ETS.metric_literal(vector(left, Bar), vector(right, Bar));
    let spelled = |space| function!(SPENSO_TAG.dot, vector("q", space), vector("p", space));
    let numbers = [
        &n + 1,
        &d - 4,
        d,
        &dh / (&dh + 4),
        dh,
        (&mass / scale).log(),
    ];
    let numbers = numbers.map(|number| (number.clone(), number));
    let others = [
        (momentum("p", "p") - &mass, dot("p", "p") - &mass),
        (
            momentum("p", "p") + momentum("p", "k") * 2 + momentum("k", "k") - &mass,
            dot("p", "p") + dot("p", "k") * 2 + dot("k", "k") - &mass,
        ),
        (&q - square("p", Full), &native_square - dot("p", "p")),
        (spelled(Full) - &mass, native(&spelled(Bar)) - &mass),
        (&barred + &native_square * 2, &native_square * 3),
        (
            closed(vec![letter("q", Bar), letter("p", Bar)]),
            native(&closed(vec![letter("q", Bar), letter("p", Bar)])),
        ),
        (pair("k", "p", bar) + 1, pair("k", "p", four()) + 1),
        (
            pair("k", "p", four()) + &barred,
            pair("k", "p", four()) + &native_square,
        ),
    ];
    for (argument, value) in numbers.into_iter().chain(others) {
        for (place, value) in places(&argument).into_iter().zip(places(&value)) {
            assert_eq!(project(&(&hatted * &place)), Atom::Zero, "{place}");
            assert_eq!(
                project(&(metric(Hat, "mu", "rho") * &place)),
                Atom::Zero,
                "{place}"
            );
            let projected = value
                .replace(slot(Bar, "mu").to_pattern())
                .with(four().to_symbolic([index("mu")]).to_pattern());
            assert_same(&closed_pair(&project(&place)), &closed_pair(&projected));
        }
    }
}

/// The metric, `Π` or the scalar product of two tensors sums over a port of each. In the
/// full space it is no sum over four values, and in the hatted one it is not zero.
#[test]
fn the_physical_projection_refuses_sums_over_ports_without_a_name() {
    test_initialize();
    let port = |space| LibraryRep::from(Minkowski {}).to_symbolic([spaces().dimension(space)]);
    let first_head = tensor_symbol!("bmhv_test::unresolved");
    let second_head = tensor_symbol!("bmhv_test::second");
    let first = |space| function!(first_head, port(space));
    let second = |space| function!(second_head, port(space));
    let named = |head, space| function!(head, slot(space, "a"));
    let spin = |name: &str| bis!(4, index(name));
    let matrix = |left, right, space| gamma!(spin(left), spin(right), port(space));
    let slash = |argument: Atom| function!(AGS.gamma, spin("i"), spin("j"), argument);
    let square = |space| ETS.metric_literal(vector("q", space), vector("q", space));
    let hatted = square(Hat);
    let scalar = |left, right| function!(SPENSO_TAG.dot, left, right);
    for sum in [
        ETS.metric_literal(first(Hat), second(Hat)),
        ETS.metric_literal(first(Full), second(Full)),
        ETS.metric_literal(first(Full) * index("n"), second(Full)),
        scalar(first(Hat), second(Hat)),
        scalar(first(Full), second(Full)),
        ETS.metric_literal(named(first_head, Hat), second(Hat)),
        ETS.metric_literal(named(first_head, Full), second(Full)),
        ETS.metric_literal(matrix("i", "j", Hat), matrix("j", "k", Hat)),
        ETS.metric_literal(matrix("i", "j", Full), matrix("j", "k", Full)),
        projection(matrix("i", "j", Full), matrix("j", "i", Hat)),
        ETS.metric_literal(
            projection(slot(Full, "mu"), port(Hat)),
            projection(slot(Full, "mu"), port(Hat)),
        ),
        slash(first(Full)),
        slash(first(Hat)),
        // A coordinate vector at a hatted port can meet another one, here itself.
        ETS.metric_literal(
            projection(slot(Full, "mu"), port(Hat)),
            compact_basis(0, Hat),
        )
        .pow(2),
        ETS.metric_literal(basis(0, slot(Hat, "a")), compact_basis(0, Hat)),
        // A projector can close a hatted port with a full vector or a full index.
        projection(basis(0, slot(Hat, "a")), compact_basis(4, Full)),
        projection(
            projection(slot(Full, "mu"), port(Hat)),
            compact_basis(4, Full),
        )
        .pow(2),
        projection(matrix("i", "j", Hat), compact_basis(4, Full))
            * projection(matrix("j", "i", Hat), compact_basis(4, Full)),
        projection(first(Hat), slot(Full, "mu")) * function!(second_head, slot(Full, "mu")),
        // A hatted coordinate vector in the full space closes a hatted port too.
        ETS.metric_literal(
            projection(slot(Full, "mu"), compact_basis(0, Hat)),
            compact_basis(4, Full),
        ),
        ETS.metric_literal(first(Full), compact_basis(4, Full)),
    ] {
        let error = spaces()
            .physical_projection(&SymbolicTensor::infer(sum.clone()).unwrap())
            .unwrap_err();
        assert!(matches!(error, BmhvError::OpenDummy(_)), "{sum}: {error}");
        assert_eq!(project(&(&hatted * &sum)), Atom::Zero, "{sum}");
    }
    let squared = SymbolicTensor::infer(scalar(slot(Full, "mu"), port(Hat)).pow(2)).unwrap();
    let error = spaces().physical_projection(&squared).unwrap_err();
    assert!(matches!(error, BmhvError::OpenDummy(_)), "{error}");
    // A vector takes the port of a tensor, and two factors leave their ports open.
    for input in [
        ETS.metric_literal(first(Hat), vector("q", Hat)),
        projection(first(Full), vector("q", Hat)),
        first(Hat) * second(Hat),
    ] {
        assert_eq!(project(&input), Atom::Zero, "{input}");
    }
    for space in [Full, Bar] {
        for pair in [
            |left, right| ETS.metric_literal(left, right),
            |left, right| left * right,
        ] {
            assert_same(
                &project(&pair(first(space), vector("q", space))),
                &native(&pair(first(Bar), vector("q", Bar))),
            );
        }
        let product = |space| slash(square(space) * vector("p", space));
        assert_same(&project(&product(space)), &native(&product(Bar)));
        assert_same(
            &project(&(first(space) * second(space))),
            &native(&(first(Bar) * second(Bar))),
        );
    }
    assert_same(
        &project(&ETS.metric_literal(first(Bar), second(Bar))),
        &native(&ETS.metric_literal(first(Bar), second(Bar))),
    );
}

/// A slice of the full space is refused wherever it stands, unless it is the barred or the
/// hatted space or stands within the barred one. Then it has the same native coordinates.
#[test]
fn the_physical_projection_refuses_other_slices_of_the_full_space() {
    test_initialize();
    let spaces = spaces();
    let slice = |offset: usize, size: usize| spaces.full_dim().slice(offset, size).unwrap();
    let port = |space: Dimension| Minkowski {}.new_rep(space).to_symbolic([]);
    let on = |name, space| function!(vector_symbol(name), port(space));
    let square = |space| ETS.metric_literal(on("q", space), on("q", space));
    let free = |space| component("q", Minkowski {}.new_rep(space), "x");
    let hatted = ETS.metric_literal(vector("q", Hat), vector("q", Hat));
    let tensor = tensor_symbol!("bmhv_test::unresolved");
    let matrix = function!(tensor, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let word = trace!(port(slice(4, 2)); vec![matrix]);
    for (other, input) in [
        (slice(4, 2), free(slice(4, 2))),
        (slice(4, 2), &hatted * free(slice(4, 2))),
        (slice(0, 5), square(slice(0, 5))),
        (
            slice(0, 5),
            component("k", spaces.full_rep(), "mu") * free(slice(0, 5)),
        ),
        // The coordinate 0 of this slice is the coordinate 4 of the full space.
        (
            slice(4, 2),
            projection(compact_basis(4, Full), basis(0, port(slice(4, 2)))),
        ),
        (slice(4, 2), word.clone()),
        (slice(4, 2), &hatted / &word),
    ] {
        let projected = spaces.physical_projection(&SymbolicTensor::infer(input.clone()).unwrap());
        assert!(
            matches!(
                projected,
                Err(BmhvError::HattedScalarArgument(named)) if named == other.to_symbolic().to_canonical_string()
            ),
            "{input}"
        );
    }
    let native = |offset: usize, size: usize| Dimension::Concrete(4).slice(offset, size).unwrap();
    let (one, k) = (Atom::one(), vector_symbol("k"));
    let momentum = ETS.metric_literal(vector("p", Bar), vector("p", Bar));
    assert_same(&project(&free(slice(1, 3))), &free(native(1, 3)));
    assert_same(
        &project(&(&one + square(slice(0, 3)) + &momentum).pow(-1)),
        &(&one + square(native(0, 3)) + super::native(&momentum)).pow(-1),
    );
    // The full dimension as the label and as the index of a native vector.
    let labelled = function!(k, Atom::var(spaces.full()), port(Dimension::Concrete(4)));
    let inverse = (&one + ETS.metric_literal(&labelled, &labelled)).pow(-1);
    assert_same(&project(&inverse), &inverse);
    let named = function!(k, four().to_symbolic([Atom::var(spaces.full())]));
    let other = component("k", four(), "x");
    let momentum = function!(k, port(Dimension::Concrete(4)));
    assert_same(
        &project(&(&one + named.pow(2) + other.pow(2)).pow(-1)),
        &(&one + ETS.metric_literal(&momentum, &momentum) * 2).pow(-1),
    );
    // Indices of a slice of the barred space and of the same native slice could meet.
    let pair = |space| component("k", space, "x") * component("p", space, "x");
    let [barred, same] = [slice(1, 3), native(1, 3)].map(|space| pair(Minkowski {}.new_rep(space)));
    let sum = SymbolicTensor::infer((barred * same + 1).pow(-1)).unwrap();
    assert!(matches!(
        spaces.physical_projection(&sum),
        Err(BmhvError::HattedScalarArgument(_))
    ));
}

/// Full, barred and native indices of one name become one native index.
#[test]
fn the_physical_projection_keeps_equal_names_of_different_spaces_apart() {
    test_initialize();
    let (full, bar) = (spaces().full_rep(), spaces().bar_rep());
    let pair = |left, right, space| component(left, space, "x") * component(right, space, "x");
    let [k, p, q] = ["k", "p", "q"].map(|name| native(&vector(name, Bar)));
    let dot = |left: &Atom, right: &Atom| ETS.metric_literal(left.clone(), right.clone());
    let free = |name, space| component(name, space, "x");
    assert_same(
        &project(&(free("q", full) * pair("k", "p", bar) - free("k", full) * pair("q", "p", bar))),
        &(free("q", four()) * dot(&k, &p) - free("k", four()) * dot(&q, &p)),
    );
    let product = pair("k", "p", four()) * pair("k", "p", bar);
    assert_same(&project(&product), &dot(&k, &p).pow(2));
    assert_same(
        &project(&(product - pair("k", "k", four()) * pair("p", "p", bar) + 4)),
        &(dot(&k, &p).pow(2) - dot(&k, &k) * dot(&p, &p) + 4),
    );
}

/// The fixed coordinate vector of `port` with the given local component.
fn basis(component: i64, port: Atom) -> Atom {
    FunctionBuilder::new(ETS.delta)
        .add_arg(function!(AIND_SYMBOLS.cind, component))
        .add_arg(port)
        .finish()
}

fn compact_basis(component: i64, space: LorentzSpace) -> Atom {
    basis(
        component,
        LibraryRep::from(Minkowski {}).to_symbolic([spaces().dimension(space)]),
    )
}

/// A component counts from the first coordinate of its own space.
#[test]
fn projections_translate_fixed_coordinate_vectors() {
    test_initialize();
    for component in 0..4 {
        let full = basis(component, slot(Full, "mu"));
        assert_eq!(simplify(&(embedding(Hat, "mu", "y") * &full)), Atom::Zero);
        assert_eq!(
            simplify(&(embedding(Bar, "mu", "x") * &full)),
            basis(component, slot(Bar, "x"))
        );
    }
    // The fifth full coordinate is not barred, and the number of hatted
    // coordinates is unknown.
    let fifth = basis(4, slot(Full, "mu"));
    assert_eq!(simplify(&(embedding(Bar, "mu", "x") * &fifth)), Atom::Zero);
    let hatted = simplify(&(embedding(Hat, "mu", "y") * &fifth));
    assert_eq!(hatted, projection(slot(Hat, "y"), compact_basis(4, Full)));
    assert_eq!(project(&hatted), Atom::Zero);
    assert_eq!(project(&fifth), Atom::Zero);
    assert_eq!(
        project(&basis(3, slot(Full, "mu"))),
        basis(3, four().to_symbolic([index("mu")]))
    );

    // Scalar products with compact vectors, and the Levi-Civita tensor.
    let component = |space| ETS.metric_literal(vector("k", space), compact_basis(1, space));
    let product = |space, component| {
        let mixed = ETS.metric(vector("k", space), compact_basis(component, Full));
        spaces().compact_scalar_product(ETS.metric, mixed.as_view())
    };
    assert_eq!(product(Bar, 1), Some(component(Bar)));
    assert_eq!(product(Bar, 4), Some(Atom::Zero));
    assert_eq!(product(Hat, 1), Some(Atom::Zero));
    assert_eq!(product(Hat, 4), None);
    let epsilon = |component, space| {
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_arg(compact_basis(component, space))
            .add_args(["p", "q", "k"].map(|name| vector(name, space)))
            .finish()
    };
    assert_eq!(simplify(&epsilon(0, Full)), epsilon(0, Bar));
    assert_eq!(simplify(&epsilon(4, Full)), Atom::Zero);

    // Declaring and embedding vectors follow the same coordinates.
    let spaces = spaces();
    let infer = |expression: &Atom| SymbolicTensor::infer(expression.clone()).unwrap();
    let declared = |expression: &Atom| {
        spaces
            .declare_four_dimensional(&infer(expression), [ETS.delta])
            .unwrap()
            .into_expression()
    };
    assert_eq!(declared(&fifth), Atom::Zero);
    let slash = |space| open(vec![gamma!(compact_basis(2, space))]);
    assert_eq!(declared(&slash(Full)), slash(Bar));
    let mixed = ETS.metric(vector("k", Hat), compact_basis(1, Full));
    let one = infer(&Atom::one());
    let embedding = MomentumEmbedding::new(&spaces, [vector("k", Full)], &one);
    assert_eq!(embedding.rewrite(mixed.as_view()).unwrap(), Atom::Zero);
}

/// `gamma(δ(cind(0), mink(d)))` is the barred matrix `gamma0`.
#[test]
fn fixed_coordinate_matrices_split_at_their_coordinate() {
    test_initialize();
    let spaces = spaces();
    let dummies = ParseState::<AbstractIndex>::default();
    let labels = SplitLabels::private(&dummies);
    let gamma = |component, space| gamma!(compact_basis(component, space));
    let [start, end] = ["i", "j"].map(|name| bis!(4, symbol!(&format!("bmhv_test::{name}"))));
    let separate = |argument: Atom| {
        FunctionBuilder::new(AGS.gamma)
            .add_args(&[start.clone(), end.clone(), argument])
            .finish()
    };
    assert_eq!(
        spaces.split_full_gamma(separate(compact_basis(0, Full)).as_view(), &labels),
        Some(separate(compact_basis(0, Bar)))
    );
    let k = |space| gamma!(vector("k", space));
    for component in 0..4 {
        let (full, bar) = (gamma(component, Full), gamma(component, Bar));
        assert_same(
            &simplify(&open(vec![full.clone(), k(Hat)])),
            &simplify(&open(vec![bar.clone(), k(Hat)])),
        );
        // It anticommutes with every hatted matrix and with gamma5.
        for other in [k(Hat), gamma5!()] {
            assert_same(
                &simplify(
                    &(open(vec![full.clone(), other.clone()])
                        + open(vec![other.clone(), full.clone()])),
                ),
                &Atom::Zero,
            );
        }
        // Traces of full matrices alone, and with a chiral letter.
        for rest in [
            vec![k(Full)],
            vec![gamma!(slot(Full, "a")), k(Full), gamma!(slot(Full, "a"))],
            vec![
                k(Bar),
                gamma!(slot(Bar, "b")),
                gamma!(slot(Bar, "c")),
                gamma5!(),
            ],
        ] {
            let trace = |first: &Atom| {
                let mut word = vec![first.clone()];
                word.extend(rest.iter().cloned());
                canonical(&simplify(&closed(word)))
            };
            assert_same(&trace(&full), &trace(&bar));
        }
        assert_same(
            &simplify(&closed(vec![full.clone(), full.clone()])),
            &Atom::num(if component == 0 { 4 } else { -4 }),
        );
        assert_same(&simplify(&closed(vec![full, k(Hat)])), &Atom::Zero);
    }
    // An unproven hatted coordinate stays behind its projection.
    let fifth = simplify(&closed(vec![gamma(4, Full), k(Full)]));
    assert!(!fifth.contains_symbol(SPENSO_TAG.trace), "{fifth}");
    assert!(!fifth.is_zero());
    assert_same(
        &simplify(&closed(vec![gamma(4, Full), k(Bar)])),
        &Atom::Zero,
    );
    assert_eq!(project(&fifth), Atom::Zero);
}
