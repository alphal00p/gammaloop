// The Levi-Civita vertex of format 2 in the split lowering. Every form `feynkit_renorm::index_model::admit_for_run`
// admits (one `Epsilon` per product term, four barred indices, each dummy contracted once with a barred slot) lowers in
// the split mode to the four-dimensional lowering seen through Idenso's `PiBar` embeddings of its leg slots, and that
// lowering is the hand-written tensor `sign * file_sign / idenso_factor * epsilon(...)` (`-i` for a
// structure without a leading minus) with no other sign. Plants: the sign, a slot exchange, a leg's orientation, another momentum, a deleted
// term move it; a hatted slot and another arity are refused. A gamma5 trace against the file's tensor simplifies to the
// number of the model-values reader (`-96 i`).

/// A slot of the tensor: an open index of a leg, or a dummy contracted with `P(Bar(dummy(n)), k)`.
#[derive(Clone, Copy)]
enum S {
    Open(usize),
    Dummy(usize),
}

/// A structure written by hand: its text, its rule's legs, its leading sign, its four slots in order and the
/// leg of the momentum of each dummy.
struct Shape {
    text: &'static str,
    legs: usize,
    sign: i64,
    slots: [S; 4],
    momenta: &'static [(usize, usize)],
}

use S::{Dummy as D, Open as O};

/// Eight structures with `Epsilon` made for this test from the format's convention: three and four vector legs, no, one or
/// two momenta, dummies in every slot but the first, both signs.
const STRUCTURES: [Shape; 8] = [
    Shape {
        text: "P(Bar(dummy(7)),3)*Epsilon(Bar(idx(1,2)),Bar(dummy(7)),Bar(idx(1,1)),Bar(idx(1,3)))",
        legs: 3,
        sign: 1,
        slots: [O(2), D(7), O(1), O(3)],
        momenta: &[(7, 3)],
    },
    Shape {
        text: "-P(Bar(dummy(3)),2)*Epsilon(Bar(idx(1,1)),Bar(idx(1,3)),Bar(dummy(3)),Bar(idx(1,2)))",
        legs: 3,
        sign: -1,
        slots: [O(1), O(3), D(3), O(2)],
        momenta: &[(3, 2)],
    },
    Shape {
        text: "Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))",
        legs: 4,
        sign: 1,
        slots: [O(2), O(4), O(1), O(3)],
        momenta: &[],
    },
    Shape {
        text: "P(Bar(dummy(5)),4)*Epsilon(Bar(idx(1,3)),Bar(idx(1,2)),Bar(dummy(5)),Bar(idx(1,1)))",
        legs: 4,
        sign: 1,
        slots: [O(3), O(2), D(5), O(1)],
        momenta: &[(5, 4)],
    },
    Shape {
        text: "P(Bar(dummy(2)),3)*P(Bar(dummy(4)),1)*Epsilon(Bar(idx(1,2)),Bar(dummy(4)),Bar(idx(1,3)),Bar(dummy(2)))",
        legs: 3,
        sign: 1,
        slots: [O(2), D(4), O(3), D(2)],
        momenta: &[(2, 3), (4, 1)],
    },
    Shape {
        text: "-P(Bar(dummy(6)),3)*P(Bar(dummy(1)),2)*Epsilon(Bar(idx(1,3)),Bar(dummy(6)),Bar(dummy(1)),Bar(idx(1,1)))",
        legs: 3,
        sign: -1,
        slots: [O(3), D(6), D(1), O(1)],
        momenta: &[(6, 3), (1, 2)],
    },
    Shape {
        text: "-P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(dummy(2)))",
        legs: 4,
        sign: -1,
        slots: [O(2), O(3), O(4), D(2)],
        momenta: &[(2, 1)],
    },
    Shape {
        text: "P(Bar(dummy(9)),1)*P(Bar(dummy(8)),2)*Epsilon(Bar(idx(1,1)),Bar(dummy(8)),Bar(dummy(9)),Bar(idx(1,2)))",
        legs: 3,
        sign: 1,
        slots: [O(1), D(8), D(9), O(2)],
        momenta: &[(9, 1), (8, 2)],
    },
];

/// The version-2 example model (it declares the dimensions `d` and `dh` of the split mode).
fn v2_model() -> Model {
    Model::from_json(include_str!(
        "../../feynkit-model/tests/fixtures/schema_v2_example.json"
    ))
    .unwrap()
}

/// Four vector legs (edges 10, 20, 30, 40; half-edges 20, 40, 60, 80), each a sink of the vertex unless `sources`
/// names it (one-based).
fn vector_legs(sources: &[usize]) -> [NumeratorHalfEdge; 4] {
    std::array::from_fn(|i| NumeratorHalfEdge {
        edge: 10 * (i + 1),
        flow: if sources.contains(&(i + 1)) {
            Flow::Source
        } else {
            Flow::Sink
        },
        hedge: 20 * (i + 1),
        spin: 3,
        color: 1,
    })
}

fn instantiation<'a>(
    model: &Model,
    spaces: LorentzSpaces,
    legs: &'a [NumeratorHalfEdge],
) -> NumeratorInstantiation<'a> {
    NumeratorInstantiation {
        lowering: LorentzLowering::new(spaces, model).unwrap(),
        owner: NumeratorOwner::Vertex(7),
        legs,
        reversed: false,
    }
}

fn lower(
    instantiation: &NumeratorInstantiation<'_>,
    structure: &str,
) -> Result<Atom, GenerationError> {
    instantiation.instantiate(&test_atom(structure), NumeratorSector::Spin)
}

/// A split lowering with its `PiBar(mink(d, leg), mink(4, x))` embeddings contracted (Idenso's identity map of the
/// barred subspace): the factor dropped and `mink(4, x)` renamed to the leg's four-dimensional slot `mink(4, leg)`.
fn contract_embeddings(split: &Atom, four: &NumeratorInstantiation<'_>) -> Atom {
    let factors: Vec<Atom> = match split.as_view() {
        AtomView::Mul(product) => product.iter().map(|factor| factor.to_owned()).collect(),
        other => vec![other.to_owned()],
    };
    let mut kept = Atom::num(1);
    let mut renames = Vec::new();
    for factor in factors {
        if let AtomView::Fun(function) = factor.as_view()
            && function.get_symbol() == idenso::dirac::BMHV.bar
        {
            let arguments: Vec<AtomView<'_>> = function.iter().collect();
            let [AtomView::Fun(full), subspace] = arguments.as_slice() else {
                panic!("an embedding of two slots: {factor}");
            };
            let leg = full.iter().nth(1).expect("mink(d, leg)").to_owned();
            renames.push((subspace.to_owned(), four.lowering.full_slot(leg)));
            continue;
        }
        kept *= factor;
    }
    for (from, to) in renames {
        kept = kept.replace(from.to_pattern()).with(to);
    }
    kept
}

/// The four-dimensional lowering of a structure, by hand: `-sign i epsilon(slots)` (the file's
/// `Epsilon = file_sign / idenso_factor * epsilon_Idenso`, `(-1) / (-i) = -i`) times the momentum `Q(edge, slot)` of each
/// dummy (every leg a sink: no orientation sign).
fn expected(four: &NumeratorInstantiation<'_>, shape: &Shape) -> Atom {
    let slot = |s: S| match s {
        S::Open(leg) => four.lowering.full_slot(
            four.localize_index_function(test_atom(&format!("idx(1,{leg})")).as_view())
                .unwrap(),
        ),
        S::Dummy(n) => four.lowering.full_slot(
            four.localize_dummy_function(test_atom(&format!("dummy({n})")).as_view())
                .unwrap(),
        ),
    };
    let mut epsilon = FunctionBuilder::new(*EPSILON_SYMBOL);
    for s in shape.slots {
        epsilon = epsilon.add_arg(slot(s));
    }
    let mut want = Atom::num(-shape.sign) * Atom::i() * epsilon.finish();
    for &(n, leg) in shape.momenta {
        want *= four
            .momentum(four.legs[leg - 1], Some(slot(S::Dummy(n))))
            .unwrap();
    }
    want
}

/// The text with the arguments of its `Epsilon` changed by `f`.
fn with_slots(text: &str, f: impl Fn(&mut Vec<String>)) -> String {
    let at = text.find("Epsilon(").expect("Epsilon") + "Epsilon(".len();
    let (mut depth, mut end, mut args, mut cur) = (0i32, at, Vec::new(), String::new());
    for (i, ch) in text[at..].char_indices() {
        match ch {
            '(' => depth += 1,
            ')' if depth == 0 => {
                end = at + i;
                break;
            }
            ')' => depth -= 1,
            ',' if depth == 0 => {
                args.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(ch);
    }
    args.push(cur);
    f(&mut args);
    format!("{}{}{}", &text[..at], args.join(","), &text[end..])
}

fn hat(slot: &mut String) {
    assert!(slot.starts_with("Bar("), "{slot}");
    slot.replace_range(0..3, "Hat");
}

#[test]
fn levi_civita_structures_lower_through_the_barred_embeddings() {
    // THE convention: the file's Epsilon^{0123} = -1, Idenso's epsilon^{0123} = -i
    assert_eq!(
        Atom::num(feynkit_model::levi_civita::file_sign())
            / feynkit_model::levi_civita::idenso_factor(),
        -Atom::i()
    );
    let model = v2_model();
    let sinks = vector_legs(&[]);
    for shape in &STRUCTURES {
        let t = shape.text;
        let legs = &sinks[..shape.legs];
        let split = instantiation(&model, LorentzSpaces::Split, legs);
        let four = instantiation(&model, LorentzSpaces::FourDimensional, legs);
        let lowered4 = lower(&four, t).unwrap();
        assert_eq!(lowered4, expected(&four, shape), "{t}");
        let lowered = lower(&split, t).unwrap();
        // every open slot enters through PiBar from the full leg slot; nothing hatted
        let open = shape
            .slots
            .iter()
            .filter(|s| matches!(s, S::Open(_)))
            .count();
        assert_eq!(
            function_count(&lowered, idenso::dirac::BMHV.bar),
            open,
            "{t}: {lowered}"
        );
        assert_eq!(
            function_count(&lowered, idenso::dirac::BMHV.hat),
            0,
            "{t}: {lowered}"
        );
        assert_eq!(
            function_count(&lowered, *EPSILON_SYMBOL),
            1,
            "{t}: {lowered}"
        );
        assert_eq!(
            contract_embeddings(&lowered, &four),
            lowered4,
            "{t}: {lowered}"
        );

        // the sign: a leading minus dropped, or written where there is none
        let flipped = t.strip_prefix('-').map_or_else(|| format!("-{t}"), str::to_owned);
        assert_eq!(lower(&four, &flipped).unwrap(), -&lowered4, "{flipped}");
        assert_eq!(
            contract_embeddings(&lower(&split, &flipped).unwrap(), &four),
            -&lowered4,
            "{flipped}"
        );
        // parity: two slots exchanged
        for (i, j) in [(0, 1), (1, 2), (0, 3)] {
            let swapped = with_slots(t, |a| a.swap(i, j));
            assert_eq!(lower(&four, &swapped).unwrap(), -&lowered4, "{swapped}");
            assert_eq!(
                contract_embeddings(&lower(&split, &swapped).unwrap(), &four),
                -&lowered4,
                "{swapped}"
            );
        }
        if let Some(&(n, leg)) = shape.momenta.first() {
            // orientation: the momentum's leg a source of the vertex (UFO all incoming: -Q), once per momentum on it
            let on_leg = shape.momenta.iter().filter(|(_, l)| *l == leg).count();
            let flows = vector_legs(&[leg]);
            let oriented =
                instantiation(&model, LorentzSpaces::FourDimensional, &flows[..shape.legs]);
            let sign = if on_leg % 2 == 1 { -1 } else { 1 };
            assert_eq!(
                lower(&oriented, t).unwrap(),
                lowered4.clone() * Atom::num(sign),
                "{t}"
            );
            // another momentum
            let other = leg % shape.legs + 1;
            let moved = t.replacen(
                &format!("P(Bar(dummy({n})),{leg})"),
                &format!("P(Bar(dummy({n})),{other})"),
                1,
            );
            assert_ne!(moved, t);
            assert_ne!(lower(&four, &moved).unwrap(), lowered4, "{moved}");
        }
        // a hatted slot (an open index, then the last slot): refused in both modes
        for k in [0, 3] {
            let hatted = with_slots(t, |a| hat(&mut a[k]));
            let error = lower(&split, &hatted).unwrap_err();
            assert!(
                matches!(&error, GenerationError::InvalidNumeratorTensor { .. }),
                "{hatted}: {error}"
            );
            assert!(
                error.to_string().contains("no hatted index"),
                "{hatted}: {error}"
            );
            assert!(lower(&four, &hatted).is_err(), "{hatted}");
        }
    }

    // a deleted term: two structures of three legs summed, then one of them alone
    let four = instantiation(&model, LorentzSpaces::FourDimensional, &sinks[..3]);
    let (a, b) = (STRUCTURES[0].text, STRUCTURES[4].text);
    let (la, lb) = (lower(&four, a).unwrap(), lower(&four, b).unwrap());
    let sum = lower(&four, &format!("{a}+2*({b})")).unwrap();
    assert!(
        (&sum - &la - Atom::num(2) * &lb).expand().is_zero(),
        "{sum}"
    );
    assert!(!(&sum - &la).expand().is_zero(), "{sum}");

    // another arity: refused in both modes
    for (structure, n) in [
        ("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)))", 3),
        (
            "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(idx(1,4)))",
            4,
        ),
    ] {
        for spaces in [LorentzSpaces::Split, LorentzSpaces::FourDimensional] {
            let instantiation = instantiation(&model, spaces, &sinks[..n]);
            assert!(
                matches!(
                    lower(&instantiation, structure),
                    Err(GenerationError::InvalidNumeratorTensor { .. })
                ),
                "{structure} {spaces:?}"
            );
        }
    }
}

/// A gamma5 trace contracted with the file's tensor, every index a barred dummy:
/// `Epsilon_{abcd} tr(gamma5 g^a g^b g^c g^d)` with `Epsilon = (-1) / (-i) epsilon_Idenso`, Idenso's
/// `tr(gamma5 g^a g^b g^c g^d) = 4 epsilon_Idenso^{abcd}` and `epsilon_Idenso = -i eps` (`eps_{abcd} eps^{abcd} = -24`):
/// `-i * 4 * (-i)^2 * (-24) = -96 i`, the number of feynkit-renorm's model-values reader in `D = 4`. Simplified by
/// Idenso in the four-dimensional and in the split (BMHV) lowering.
#[test]
fn a_gamma5_trace_against_the_file_tensor_is_minus_96_i() {
    use idenso::{
        CookMode, CookSettings,
        dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
        tensor::{AlgebraSettings, SymbolicTensor},
    };
    let model = v2_model();
    let legs = vector_legs(&[]);
    let trace = "Epsilon(Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)),Bar(dummy(4)))*Gamma5(dummy(5),dummy(6))*Gamma(Bar(dummy(1)),dummy(6),dummy(7))*Gamma(Bar(dummy(2)),dummy(7),dummy(8))*Gamma(Bar(dummy(3)),dummy(8),dummy(9))*Gamma(Bar(dummy(4)),dummy(9),dummy(5))";
    let regularization = model.regularization().unwrap();
    let spaces = BmhvSpaces::new(
        regularization.dimension.unwrap(),
        regularization.hat_dimension.unwrap(),
    )
    .unwrap();
    let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    for (mode, settings) in [
        (
            LorentzSpaces::FourDimensional,
            AlgebraSettings {
                epsilon: true,
                ..AlgebraSettings::hep()
            },
        ),
        (
            LorentzSpaces::Split,
            AlgebraSettings {
                gamma: Some(
                    GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces)),
                ),
                epsilon: true,
                ..Default::default()
            },
        ),
    ] {
        let instantiation = instantiation(&model, mode, &legs[..1]);
        let simplify = |structure: &str| {
            let lowered = lower(&instantiation, structure).unwrap();
            let tensor = SymbolicTensor::infer(cooking.cook(lowered.as_view())).unwrap();
            cooking.uncook(
                tensor
                    .simplify_algebra(&settings)
                    .unwrap()
                    .into_expression()
                    .as_view(),
            )
        };
        assert_eq!(simplify(trace), Atom::num(-96) * Atom::i(), "{mode:?}");
        // a slot exchange flips it
        let swapped = with_slots(trace, |a| a.swap(0, 2));
        assert_eq!(simplify(&swapped), Atom::num(96) * Atom::i(), "{mode:?}");
    }
}
