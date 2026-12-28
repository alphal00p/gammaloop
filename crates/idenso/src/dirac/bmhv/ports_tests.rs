//! The two ports of an embedding. `PiBar(a, b)` and `PiHat(a, b)` are the projectors onto the barred and the hatted
//! space, `g = gbar + ghat`. Both ports may be full; with a port in the other subspace the tensor is zero.
//!
//! The values are worked out by hand from `gbar gbar = gbar`, `ghat ghat = ghat`, `gbar ghat = 0`, the dimensions `4`
//! and `dh`, `tr(gamma^a gamma^c) = 4 g^{ac}` and `tr(gamma^a gamma^c P+) = 2 g^{ac}`. The open indices of a result are
//! contracted before it is compared, so that only scalar products are left and no name of a summed index.

use spenso::structure::abstract_index::AIND_SYMBOLS;
use symbolica::function;

use super::*;

/// The scalar product of the parts of two vectors in `space`.
fn product(space: LorentzSpace, left: &str, right: &str) -> Atom {
    ETS.metric_literal(vector(left, space), vector(right, space))
}

fn component(name: &str, space: LorentzSpace, index: &str) -> Atom {
    FunctionBuilder::new(vector_symbol(name))
        .add_arg(slot(space, index))
        .finish()
}

fn spin(name: &str) -> Atom {
    bis!(4, symbol!(&format!("bmhv_test::{name}")))
}

/// A gamma matrix with explicit spinor indices.
fn matrix(start: &str, end: &str, argument: &Atom) -> Atom {
    FunctionBuilder::new(AGS.gamma)
        .add_arg(spin(start))
        .add_arg(spin(end))
        .add_arg(argument)
        .finish()
}

/// What is wrong if `text` times `closing` is not `expected`: by the algebra on the text as it is, and with its closed
/// traces first.
fn fault(text: &Atom, closing: &Atom, expected: &Atom) -> Option<String> {
    let settings = bmhv_settings();
    let algebra = |value: &Atom| -> Result<Atom, String> {
        let result = SymbolicTensor::infer(value.clone())
            .and_then(|tensor| tensor.simplify_algebra(&settings))
            .map_err(|error| format!("{value}: {error}"))?;
        Ok(result.into_expression())
    };
    let traced = SymbolicTensor::infer(text.clone())
        .and_then(|tensor| spaces().evaluate_closed_traces(&tensor, &settings, None))
        .map(SymbolicTensor::into_expression);
    let traced = match traced {
        Ok(traced) => traced,
        Err(error) => return Some(format!("the closed traces of {text}: {error}")),
    };
    let dirac =
        |node: AtomView<'_>| matches!(node, AtomView::Fun(f) if f.get_symbol() == AGS.gamma);
    let mut left = traced.contains_symbol(AGS.projp);
    traced.visitor(&mut |node| {
        if let AtomView::Fun(word) = node
            && word.get_symbol() == SPENSO_TAG.trace
        {
            node.visitor(&mut |part| {
                left |= dirac(part);
                !left
            });
        }
        !left
    });
    if left {
        return Some(format!("{text} with its traces evaluated is {traced}"));
    }
    [text, &traced].into_iter().find_map(|start| {
        let value = algebra(start).and_then(|value| algebra(&(value * closing)));
        match value {
            Ok(value) if (&value - expected).expand().is_zero() => None,
            Ok(value) => Some(format!(
                "{start} closed by {closing} is {value} and not {expected}"
            )),
            Err(error) => Some(format!("{start} closed by {closing}: {error}")),
        }
    })
}

/// `text` times `closing` is `expected`.
#[track_caller]
fn assert_value(text: &Atom, closing: &Atom, expected: &Atom) {
    assert_eq!(fault(text, closing, expected), None);
}

/// Every entrance of the scheme refuses `text`, by the name of the embedding `head` in it.
#[track_caller]
fn assert_refused(text: &Atom, head: &str) {
    let tensor = SymbolicTensor::infer(text.clone()).unwrap();
    let settings = bmhv_settings();
    let projected = match spaces().physical_projection(&tensor) {
        Err(BmhvError::Tensor(error)) => Err(error),
        other => panic!("{text} gives {other:?}"),
    };
    for result in [
        tensor.simplify_algebra(&settings),
        spaces().evaluate_closed_traces(&tensor, &settings, None),
        projected,
    ] {
        assert!(
            matches!(&result, Err(TensorInferenceError::OppositeEmbedding { embedding, .. })
                if embedding.contains(head)),
            "{text} gives {result:?}"
        );
    }
}

/// `PiBar(m, x) p(m) PiHat(a, x)` with `x` in `dh` is zero and was read as `phat(a)`. Such a text is refused, alone and
/// beside a closed trace. The same text with every port in the space of its embedding has its value.
#[test]
fn a_port_in_the_other_subspace_is_refused_by_name() {
    test_initialize();
    let one = Atom::num(1);
    let q = full_vector_component("q", "a");
    let trace = closed(vec![gamma!(vector("r", Bar)), gamma!(vector("k", Bar))]);
    let value_of_trace = Atom::num(4) * product(Bar, "r", "k");
    for (space, other, head) in [(Bar, Hat, "PiBar"), (Hat, Bar, "PiHat")] {
        // the text with a port in `port`, what closes it, and its value if `port` is the space of the embedding
        let texts = |port: LorentzSpace| {
            let embed = |full: &str, sub: Atom| BmhvSpaces::embedding(space, slot(Full, full), sub);
            let x = slot(port, "x");
            let pq = product(space, "p", "q");
            [
                (
                    embed("b", x.clone())
                        * full_vector_component("p", "b")
                        * BmhvSpaces::embedding(port, slot(Full, "a"), x.clone()),
                    q.clone(),
                    pq.clone(),
                ),
                (
                    embed("a", x.clone()),
                    &q * component("p", port, "x"),
                    pq.clone(),
                ),
                (
                    embed("a", x.clone()) * component("p", port, "x"),
                    q.clone(),
                    pq.clone(),
                ),
                (embed("a", vector("p", port)), q.clone(), pq),
                (
                    BmhvSpaces::embedding(space, x, slot(space, "y")).pow(2),
                    one.clone(),
                    spaces().dimension(space),
                ),
            ]
        };
        for (refused, _, _) in texts(other) {
            assert_refused(&refused, head);
            assert_refused(&(&refused * &trace), head);
        }
        for (right, closing, value) in texts(space) {
            assert_value(&right, &closing, &value);
            assert_value(&(&right * &trace), &closing, &(&value * &value_of_trace));
        }
    }
}

/// A full index `b` or a full vector in the second place of an embedding keeps the projection: `PiHat(a, b) p(a)` is
/// `phat(b)`, not `p(b)`, and the square is `dh`, not `d`.
#[test]
fn a_full_second_port_keeps_the_projection() {
    test_initialize();
    let one = Atom::num(1);
    let zero = Atom::Zero;
    let [a, b, c, e] = ["a", "b", "c", "e"].map(|name| slot(Full, name));
    let [p, q] = ["p", "q"].map(|name| vector(name, Full));
    let at = full_vector_component;
    // tr(gamma^index gamma^c P+) as separate matrices, and an open matrix with what closes it to a trace with q
    let word = |index: &Atom| {
        let projector = FunctionBuilder::new(AGS.projp)
            .add_arg(spin("s2"))
            .add_arg(spin("s0"))
            .finish();
        matrix("s0", "s1", index) * matrix("s1", "s2", &c) * projector
    };
    let alone = matrix("i", "j", &a);
    let alone_at_b = matrix("i", "j", &b);
    let closing_alone = matrix("j", "i", &q);
    let in_a_chain = open(vec![gamma!(a.clone())]);
    let closing_chain = chain!(spin("j"), spin("i"); vec![gamma!(q.clone())]);
    let mut wrong = Vec::new();
    for (space, other) in [(Bar, Hat), (Hat, Bar)] {
        let pi = |full: &Atom, sub: &Atom| BmhvSpaces::embedding(space, full.clone(), sub.clone());
        let across =
            |full: &Atom, sub: &Atom| BmhvSpaces::embedding(other, full.clone(), sub.clone());
        let y = slot(space, "y");
        let pq = product(space, "p", "q");
        let twice = Atom::num(2) * &pq;
        let four_times = Atom::num(4) * &pq;
        let square = product(space, "p", "p");
        let dimension = spaces().dimension(space);
        let to_b = pi(&a, &b);
        let to_p = pi(&a, &p);
        let rows = [
            // a full index in the second place, on a vector, on a matrix, squared and joined
            (&to_b * at("p", "a"), at("q", "b"), &pq),
            (&to_b * &alone, at("p", "b") * &closing_alone, &four_times),
            (
                &to_b * &in_a_chain,
                at("p", "b") * &closing_chain,
                &four_times,
            ),
            (&to_b * word(&a), at("p", "b") * at("q", "c"), &twice),
            (to_b.pow(2), one.clone(), &dimension),
            (&to_b * pi(&a, &c), at("p", "b") * at("q", "c"), &pq),
            (&to_b * pi(&b, &c), at("p", "a") * at("q", "c"), &pq),
            (
                &to_b * pi(&a, &y),
                at("p", "b") * component("q", space, "y"),
                &pq,
            ),
            (
                &to_b * pi(&a, &y) * word(&y),
                at("p", "b") * at("q", "c"),
                &twice,
            ),
            // a full vector in the second place
            (&to_p * &alone, closing_alone.clone(), &four_times),
            (&to_p * &in_a_chain, closing_chain.clone(), &four_times),
            (&to_p * word(&a), at("q", "c"), &twice),
            (to_p.pow(2), one.clone(), &square),
            (&to_p * pi(&a, &q), one.clone(), &pq),
            (&to_p * &to_b, at("q", "b"), &pq),
            // a full vector in the first place
            (pi(&p, &b), at("q", "b"), &pq),
            (pi(&p, &q), one.clone(), &pq),
            // right before too: the vector is put on the first place, a metric renames it, both ports in their spaces
            (&to_p * at("q", "a"), one.clone(), &pq),
            (
                &to_b * metric(Full, "a", "c"),
                at("p", "b") * at("q", "c"),
                &pq,
            ),
            (pi(&a, &y) * pi(&b, &y), at("p", "a") * at("q", "b"), &pq),
            // joined over the second place of the first one, and closed: a cycle is the dimension at any length
            (
                &to_b * &alone_at_b,
                at("p", "a") * &closing_alone,
                &four_times,
            ),
            (
                &to_b * pi(&b, &y),
                at("p", "a") * component("q", space, "y"),
                &pq,
            ),
            (
                &to_b * pi(&b, &c) * pi(&c, &e),
                at("p", "a") * at("q", "e"),
                &pq,
            ),
            (pi(&a, &a), one.clone(), &dimension),
            (&to_b * pi(&b, &a), one.clone(), &dimension),
            (&to_b * pi(&b, &c) * pi(&c, &a), one.clone(), &dimension),
            (&to_b * pi(&b, &c) * pi(&a, &c), one.clone(), &dimension),
            // the two projectors against each other
            (&to_b * across(&b, &c), at("p", "a") * at("q", "c"), &zero),
            (&to_b * across(&a, &b), one.clone(), &zero),
            (&to_b * across(&b, &a), one.clone(), &zero),
            // one of the two in a sum
            (
                &to_b * (pi(&b, &c) + metric(Full, "b", "c")),
                at("p", "a") * at("q", "c"),
                &(Atom::num(2) * &pq),
            ),
            (
                &to_b * (across(&b, &c) + metric(Full, "b", "c")),
                at("p", "a") * at("q", "c"),
                &pq,
            ),
            // a vector of one subspace in the first place
            (pi(&vector("p", space), &b), at("q", "b"), &pq),
            (pi(&vector("p", other), &b), at("q", "b"), &zero),
            (pi(&vector("p", space), &b).pow(2), one.clone(), &square),
            (pi(&vector("p", other), &b).pow(2), one.clone(), &zero),
            (pi(&vector("p", space), &q), one.clone(), &pq),
            (pi(&vector("p", other), &q), one.clone(), &zero),
            (
                pi(&vector("p", other), &b) * &alone_at_b,
                closing_alone.clone(),
                &zero,
            ),
        ];
        wrong.extend(
            rows.iter()
                .filter_map(|(text, closing, value)| fault(text, closing, value)),
        );
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The contraction without a scheme writes embeddings with two full slots that are joined over one as a word over the
/// Lorentz space, `chain(a, b, PiHat(in, out), PiHat(in, out))` or `trace(mink(d), ..)`, in which the summed indices have no
/// name. The value of a word is the one of its letters, also in the physical projection.
#[test]
fn a_word_of_embeddings_has_its_value() {
    test_initialize();
    let one = Atom::num(1);
    let [a, b] = ["a", "b"].map(|name| slot(Full, name));
    let [p, q] = ["p", "q"].map(|name| vector(name, Full));
    let ends = full_vector_component("p", "a") * full_vector_component("q", "b");
    let full = LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(spaces().full())]);
    let [into, out_of] = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out].map(Atom::var);
    let chain_of = |start: &Atom, end: &Atom, letters: &[&Atom]| {
        letters
            .iter()
            .fold(
                FunctionBuilder::new(SPENSO_TAG.chain)
                    .add_arg(start)
                    .add_arg(end),
                |word, letter| word.add_arg(*letter),
            )
            .finish()
    };
    let trace_of = |letters: &[&Atom]| {
        letters
            .iter()
            .fold(
                FunctionBuilder::new(SPENSO_TAG.trace).add_arg(&full),
                |word, letter| word.add_arg(*letter),
            )
            .finish()
    };
    let mut wrong = Vec::new();
    for (space, other) in [(Bar, Hat), (Hat, Bar)] {
        let letter = BmhvSpaces::embedding(space, into.clone(), out_of.clone());
        let turned = BmhvSpaces::embedding(space, out_of.clone(), into.clone());
        let across = BmhvSpaces::embedding(other, into.clone(), out_of.clone());
        let pq = product(space, "p", "q");
        let dimension = spaces().dimension(space);
        let rows = [
            (chain_of(&a, &b, &[&letter]), &ends, &pq),
            (chain_of(&a, &b, &[&letter, &letter]), &ends, &pq),
            (chain_of(&a, &b, &[&turned, &letter]), &ends, &pq),
            (chain_of(&a, &b, &[&letter, &letter, &letter]), &ends, &pq),
            (chain_of(&p, &q, &[&letter, &letter]), &one, &pq),
            (chain_of(&a, &b, &[&letter, &across]), &ends, &Atom::Zero),
            (trace_of(&[&letter, &letter]), &one, &dimension),
            (trace_of(&[&letter, &turned, &letter]), &one, &dimension),
            (trace_of(&[&letter, &across]), &one, &Atom::Zero),
        ];
        wrong.extend(
            rows.iter()
                .filter_map(|(text, closing, value)| fault(text, closing, value)),
        );
        // P gbar = gbar, P ghat = 0, the number of dimensions stays
        let projected = [
            (
                chain_of(&a, &b, &[&letter, &letter]),
                if space == Bar {
                    metric(Bar, "a", "b")
                } else {
                    Atom::Zero
                },
            ),
            (trace_of(&[&letter, &letter]), dimension.clone()),
        ];
        for (text, value) in projected {
            let result = SymbolicTensor::infer(text.clone())
                .map_err(BmhvError::from)
                .and_then(|tensor| spaces().physical_projection(&tensor))
                .map(SymbolicTensor::into_expression);
            if !matches!(&result, Ok(result) if (result - &value).expand().is_zero()) {
                wrong.push(format!(
                    "the projection of {text}: {result:?}, expected {value}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `PiBar` and `PiHat` are symmetric: the projection onto four dimensions gives one value for both orders of their places,
/// and refuses both orders where the sum over a full index is left.
#[test]
fn the_physical_projection_reads_an_embedding_in_both_orders_alike() {
    test_initialize();
    let [a, b] = ["a", "b"].map(|name| slot(Full, name));
    let project = |text: &Atom| {
        SymbolicTensor::infer(text.clone())
            .map_err(BmhvError::from)
            .and_then(|tensor| spaces().physical_projection(&tensor))
            .map(SymbolicTensor::into_expression)
    };
    // summed over the full index a, with an open barred one: no rule of the scheme knows this tensor
    let unknown = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("bmhv_test::T"))
        .add_arg(&a)
        .add_arg(slot(Bar, "c"))
        .finish();
    let mut wrong = Vec::new();
    for (space, other) in [(Bar, Hat), (Hat, Bar)] {
        let kept = |value: Atom| if space == Bar { value } else { Atom::Zero };
        let pairs = [
            (&a, &b, metric(Full, "a", "c"), kept(metric(Bar, "b", "c"))),
            (
                &a,
                &b,
                full_vector_component("p", "a"),
                kept(component("p", Bar, "b")),
            ),
            (
                &vector("p", Full),
                &b,
                Atom::num(1),
                kept(component("p", Bar, "b")),
            ),
            (
                &vector("p", space),
                &b,
                Atom::num(1),
                kept(component("p", Bar, "b")),
            ),
        ];
        for (one, two, beside, value) in pairs {
            for (first, second) in [(one, two), (two, one)] {
                let text = BmhvSpaces::embedding(space, first.clone(), second.clone()) * &beside;
                let result = project(&text);
                if !matches!(&result, Ok(result) if (result - &value).expand().is_zero()) {
                    wrong.push(format!("{text}: {result:?}, expected {value}"));
                }
            }
        }
        // a vector of the other subspace: with it in the second place the text is refused
        let text = BmhvSpaces::embedding(space, vector("p", other), b.clone());
        let result = project(&text);
        if !matches!(&result, Ok(result) if result.is_zero()) {
            wrong.push(format!("{text}: {result:?}, expected 0"));
        }
        let p = vector("p", Full);
        for (first, second) in [(&a, &b), (&b, &a), (&a, &p), (&p, &a)] {
            let text = BmhvSpaces::embedding(space, first.clone(), second.clone()) * &unknown;
            let result = project(&text);
            let right = match &result {
                Ok(result) => space == Hat && result.is_zero(),
                Err(error) => space == Bar && matches!(error, BmhvError::OpenDummy(_)),
            };
            if !right {
                wrong.push(format!("{text}: {result:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A word over the full or the hatted space sums between its letters over indices without a name. With a letter that the
/// scheme does not know such a sum stays, and the physical projection refuses it as it refuses `T(a, b) T(b, c)`.
#[test]
fn the_physical_projection_refuses_a_sum_between_the_letters_of_a_word() {
    test_initialize();
    let [into, out_of] = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out].map(Atom::var);
    let unknown = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("bmhv_test::T"))
        .add_arg(&into)
        .add_arg(&out_of)
        .finish();
    let hatted = BmhvSpaces::embedding(Hat, into, out_of);
    let open = |space, letters: &[&Atom]| {
        letters
            .iter()
            .fold(
                FunctionBuilder::new(SPENSO_TAG.chain)
                    .add_arg(slot(space, "a"))
                    .add_arg(slot(space, "c")),
                |word, letter| word.add_arg(*letter),
            )
            .finish()
    };
    let closed = |space, letters: &[&Atom]| {
        let space = LibraryRep::from(Minkowski {}).to_symbolic([spaces().dimension(space)]);
        letters
            .iter()
            .fold(
                FunctionBuilder::new(SPENSO_TAG.trace).add_arg(space),
                |word, letter| word.add_arg(*letter),
            )
            .finish()
    };
    let project = |text: &Atom| {
        SymbolicTensor::infer(text.clone())
            .map_err(BmhvError::from)
            .and_then(|tensor| spaces().physical_projection(&tensor))
            .map(SymbolicTensor::into_expression)
    };
    let refused = [
        open(Full, &[&hatted, &unknown]),
        open(Full, &[&unknown, &unknown]),
        closed(Full, &[&unknown]),
        closed(Full, &[&unknown, &unknown]),
        closed(Hat, &[&unknown, &unknown]),
    ];
    // zero for an external hatted index, whatever is summed beside it
    let zero = [
        open(Hat, &[&unknown, &unknown]),
        open(Full, &[&unknown, &unknown]) * metric(Hat, "mu", "rho"),
    ];
    // one letter between two ends has no sum, and a sum over the barred space stays
    let kept = [
        open(Full, &[&unknown]),
        open(Bar, &[&unknown, &unknown]),
        closed(Bar, &[&unknown, &unknown]),
    ];
    let mut wrong = Vec::new();
    for text in &refused {
        let result = project(text);
        if !matches!(result, Err(BmhvError::OpenDummy(_))) {
            wrong.push(format!("not refused: {text}: {result:?}"));
        }
    }
    for text in &zero {
        let result = project(text);
        if !matches!(&result, Ok(value) if value.is_zero()) {
            wrong.push(format!("not zero: {text}: {result:?}"));
        }
    }
    for text in &kept {
        let result = project(text);
        if !matches!(&result, Ok(value) if !value.is_zero()) {
            wrong.push(format!("not kept: {text}: {result:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `g(a, b)^2` is the dimension of its space if both indices are summed. A component is no sum: `g(0, 1)^2` is 0 and
/// `g(0, b)^2` is 1. `infer` refuses a slot that holds one, so the step is asked alone.
#[test]
fn a_component_in_the_square_of_a_metric_is_no_dimension() {
    test_initialize();
    let square = |one: &Atom, two: &Atom| ETS.metric_literal(one, two).pow(2);
    let closed = |text: &Atom| spaces().with_metric_squares_closed(text);
    for space in [Full, Hat] {
        let [zero, one] = [0, 1].map(|n| spaces().slot(space, function!(AIND_SYMBOLS.cind, n)));
        let (a, b) = (slot(space, "a"), slot(space, "b"));
        assert_eq!(closed(&square(&a, &b)), spaces().dimension(space));
        for text in [square(&zero, &one), square(&zero, &b), square(&a, &one)] {
            assert_eq!(closed(&text), text);
        }
    }
}

/// Texts that no rule has to change, or changed rightly before, are written as before. The key writer splits a full
/// metric into two embeddings with two full ports: they stay, and their sum is the metric.
/// The rows down to the projection of `phat(b)` are a control: most of them pass without the rule for either slot. The rows
/// below came with later rules.
#[test]
fn embeddings_that_were_right_are_written_as_before() {
    test_initialize();
    let [a, b, c] = ["a", "b", "c"].map(|name| slot(Full, name));
    let p = full_vector_component("p", "a");
    let project = |text: &Atom| {
        spaces()
            .physical_projection(&SymbolicTensor::infer(text.clone()).unwrap())
            .unwrap()
            .into_expression()
    };
    let parts = [Bar, Hat].map(|space| BmhvSpaces::embedding(space, a.clone(), b.clone()));
    for (space, part) in [Bar, Hat].into_iter().zip(&parts) {
        assert_same(&simplify(part), part);
        assert_same(
            &simplify(&(part * metric(Full, "a", "c"))),
            &BmhvSpaces::embedding(space, c.clone(), b.clone()),
        );
        assert_same(
            &simplify(&(embedding(space, "a", "y") * &p)),
            &component("p", space, "y"),
        );
        // a vector stands in the second place and in the subspace, however it was written
        let of_p = BmhvSpaces::embedding(space, b.clone(), vector("p", space));
        for written in [vector("p", Full), vector("p", space)] {
            for (first, second) in [(&b, &written), (&written, &b)] {
                let text = BmhvSpaces::embedding(space, first.clone(), second.clone());
                assert_same(&simplify(&text), &of_p);
            }
        }
    }
    let [bar, hat] = parts;
    assert_same(
        &simplify(&(&bar * BmhvSpaces::embedding(Hat, a.clone(), c.clone()))),
        &Atom::Zero,
    );
    // the physical projection of pbar(b) and of phat(b)
    assert_same(&project(&(&bar * &p)), &component("p", Bar, "b"));
    assert_same(&project(&(&hat * &p)), &Atom::Zero);
    // a component is no summed index; `infer` refuses a slot that holds one, so the rules are asked alone
    let first = spaces().slot(Full, function!(AIND_SYMBOLS.cind, 0));
    let of_the_vector = FunctionBuilder::new(vector_symbol("p"))
        .add_arg(&first)
        .finish();
    let dummies = ParseState::<AbstractIndex>::default();
    let rules = |text: &Atom| spaces().tensor_rule_pass(text.as_view(), &dummies, None);
    for text in [
        BmhvSpaces::embedding(Hat, first.clone(), first.clone()),
        BmhvSpaces::embedding(Hat, first.clone(), b.clone()) * &of_the_vector,
        BmhvSpaces::embedding(Hat, b.clone(), first.clone()) * &of_the_vector,
        BmhvSpaces::embedding(Hat, first.clone(), slot(Hat, "y")).pow(2),
        BmhvSpaces::embedding(Hat, b.clone(), first.clone()).pow(2),
    ] {
        assert_eq!(rules(&text), text);
    }
    // nor the square of `PiHat(b, b)`, whose index stands four times: each copy is the dimension
    for space in [Bar, Hat] {
        let closed = BmhvSpaces::embedding(space, b.clone(), b.clone());
        assert_eq!(rules(&closed.pow(2)), spaces().dimension(space).pow(2));
    }
    // an open port without an index keeps the projection
    let port = LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(spaces().full())]);
    for (space, head) in [(Bar, BMHV.bar), (Hat, BMHV.hat)] {
        for written in [Full, space] {
            let turned = BmhvSpaces::embedding(space, vector("p", written), port.clone());
            let of_p = BmhvSpaces::embedding(space, port.clone(), vector("p", space));
            assert_eq!(rules(&turned), of_p);
        }
        let joined = BmhvSpaces::embedding(space, a.clone(), port.clone())
            * BmhvSpaces::embedding(space, port.clone(), a.clone());
        assert_eq!(
            rules(&joined),
            BmhvSpaces::embedding(space, port.clone(), port.clone())
        );
        let on_p = BmhvSpaces::embedding(space, a.clone(), port.clone()) * &p;
        let on_a_matrix =
            BmhvSpaces::embedding(space, a.clone(), port.clone()) * matrix("i", "j", &a);
        for text in [on_p, on_a_matrix] {
            let result = rules(&text);
            assert!(result.contains_symbol(head), "{text}: {result}");
        }
    }
    let hatted = BmhvSpaces::embedding(Hat, a.clone(), port) * &p;
    assert_same(&project(&hatted), &Atom::Zero);
    let split = bar + hat;
    assert_same(&simplify(&split), &split);
    assert_value(
        &split,
        &(&p * full_vector_component("q", "b")),
        &(product(Bar, "p", "q") + product(Hat, "p", "q")),
    );
    // g_ab g^ab = gbar_ab gbar^ab + 0 + ghat_ab ghat^ab
    assert_same(
        &simplify(&split.pow(2).expand()),
        &(Atom::num(4) + Atom::var(spaces().hat())),
    );
}
