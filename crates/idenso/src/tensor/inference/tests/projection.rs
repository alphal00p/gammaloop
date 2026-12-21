//! Admission of the projection `Π` between subspaces of one space.

use super::*;
use crate::test_support::SlicedReps;
use spenso::{g, mink, p, q, s, slot, tensor_symbol};

/// The free ports of an admitted expression, as slot atoms.
fn ports(expression: &Atom) -> Vec<Atom> {
    let value = SymbolicTensor::<PartialStructure>::infer(expression.clone())
        .unwrap_or_else(|error| panic!("{expression}: {error}"));
    let mut ports = value
        .structure
        .logical_slots()
        .iter()
        .map(|slot| {
            let PartialIndex::Explicit(index) = slot.aind else {
                panic!("{expression} has an unresolved port")
            };
            slot.rep().slot::<AbstractIndex, _>(index).to_atom()
        })
        .collect::<Vec<_>>();
    ports.sort();
    ports
}

fn sorted<const N: usize>(mut ports: [Atom; N]) -> Vec<Atom> {
    ports.sort();
    ports.to_vec()
}

#[track_caller]
fn assert_rejected(expression: Atom) {
    let result = SymbolicTensor::<PartialStructure>::infer(expression.clone());
    assert!(
        matches!(
            result,
            Err(TensorInferenceError::InvalidBuiltinSignature { factory: "Π", .. })
        ),
        "{expression}: {result:?}"
    );
}

#[test]
fn explicit_projection_ports_share_a_root_not_a_dimension() {
    let r = SlicedReps::new();
    let mu = slot!(r.full, mu).to_atom();
    for space in [r.physical, r.extra, r.extra4] {
        let x = slot!(space, nu).to_atom();
        assert_eq!(ports(&ETS.proj(&mu, &x)), sorted([mu.clone(), x.clone()]));
        // A metric still requires one space.
        let metric = FunctionBuilder::new(ETS.metric)
            .add_arg(&mu)
            .add_arg(&x)
            .finish();
        assert!(matches!(
            SymbolicTensor::<PartialStructure>::infer(metric),
            Err(TensorInferenceError::InvalidBuiltinSignature { factory: "g", .. })
        ));
    }
    // The ports of two slices with an undecided relation.
    let n = s!(inference_projection_n);
    let hidden = slot!(r.full.slice(n, 2).unwrap(), rho).to_atom();
    let x = slot!(r.physical, nu).to_atom();
    assert_eq!(
        ports(&ETS.proj(&hidden, &x)),
        sorted([hidden.clone(), x.clone()])
    );
}

#[test]
fn projections_of_dualizable_and_inline_metric_spaces_need_opposite_variance() {
    test_support::test_initialize();
    let root = Dimension::from(s!(inference_projection_d));
    for (name, full) in [
        ("color", LibraryRep::from(ColorFundamental {}).new_rep(root)),
        (
            "inline metric",
            LibraryRep::from(Minkowski {}).new_rep(root),
        ),
        (
            "Lorentz",
            LibraryRep::from(spenso::structure::representation::Lorentz {}).new_rep(root),
        ),
    ] {
        let part = full.slice(1, 3).unwrap();
        let a = slot!(full, mu).to_atom();
        let dual = slot!(part.dual(), nu).to_atom();
        assert_eq!(
            ports(&ETS.proj(&a, &dual)),
            sorted([a.clone(), dual.clone()]),
            "{name}"
        );
        if !full.rep.is_self_dual() {
            assert_rejected(ETS.proj(&a, slot!(part, nu).to_atom()));
        }
    }
}

#[test]
fn a_compact_vector_leaves_the_other_port_free() {
    let r = SlicedReps::new();
    let mu = slot!(r.full, mu).to_atom();
    let vector = p!(r.physical.to_symbolic([]));
    let embedded = ETS.proj(&mu, &vector);
    assert!(
        matches!(embedded.as_view(), AtomView::Fun(function) if function.get_symbol() == ETS.proj)
    );
    assert_eq!(ports(&embedded), vec![mu.clone()]);
    assert_eq!(ports(&(embedded * q!(&mu))), Vec::<Atom>::new());
    // Two compact vectors with an undecided overlap are a scalar.
    let n = s!(inference_projection_n);
    let hidden = q!(r.full.slice(n, 2).unwrap().to_symbolic([]));
    assert_eq!(ports(&ETS.proj(&vector, &hidden)), Vec::<Atom>::new());
    // A spectator port of one compact operand stays free.
    let spectator = slot!(r.full, rho).to_atom();
    let tensor = FunctionBuilder::new(tensor_symbol!("inference_projection_T"))
        .add_arg(&spectator)
        .add_arg(r.physical.to_symbolic([]))
        .finish();
    assert_eq!(
        ports(&ETS.proj(q!(r.full.to_symbolic([])), &tensor)),
        vec![spectator]
    );
    // Beside an explicit slot its compact axis is not resolved, so the spaces
    // cannot be compared.
    assert_rejected(ETS.proj(&mu, tensor));
}

#[test]
fn projections_between_unrelated_spaces_are_rejected() {
    let r = SlicedReps::new();
    let euclidean = LibraryRep::from(spenso::structure::representation::Euclidean {});
    let mu = slot!(r.full, mu).to_atom();
    for (left, right) in [
        (mink!(4, mu), mink!(d, nu)),
        (mink!(d, mu), mink!(e, nu)),
        (
            mu.clone(),
            slot!(euclidean.new_rep(r.full.dim), nu).to_atom(),
        ),
        (mu.clone(), p!(mink!(4))),
    ] {
        assert_rejected(ETS.proj(&left, &right));
        assert_rejected(ETS.proj(&right, &left));
    }
    // Compact operands report the same conflict as an inner product.
    for head in [ETS.metric, ETS.proj] {
        let pairing = FunctionBuilder::new(head)
            .add_arg(p!(mink!(d)))
            .add_arg(q!(mink!(e)))
            .finish();
        assert!(matches!(
            SymbolicTensor::<PartialStructure>::infer(pairing),
            Err(TensorInferenceError::Invalid(_))
        ));
    }
    // Slices of different roots, and a wrong number of ports.
    let other = LibraryRep::from(Minkowski {})
        .new_rep(s!(e))
        .slice(0, 4)
        .unwrap();
    let x = slot!(r.physical, nu).to_atom();
    assert_rejected(ETS.proj(&x, slot!(other, mu).to_atom()));
    assert_rejected(
        FunctionBuilder::new(ETS.proj)
            .add_arg(&mu)
            .add_arg(&x)
            .add_arg(slot!(r.full, rho).to_atom())
            .finish(),
    );
    // A contracted projection keeps its spaces as well.
    assert_eq!(
        ports(&(ETS.proj(&mu, &x) * g!(&x, slot!(r.physical, rho).to_atom()))),
        sorted([mu, slot!(r.physical, rho).to_atom()])
    );
}

#[test]
fn representation_maps_keep_and_introduce_slices() {
    let r = SlicedReps::new();
    let mu = slot!(r.full, mu).to_atom();
    let x = slot!(r.physical, nu).to_atom();
    let projection = ETS.proj(&mu, &x);
    for expression in [projection.clone(), p!(&x), p!(r.extra.to_symbolic([]))] {
        let source = SymbolicTensor::<PartialStructure>::infer(expression).unwrap();
        let mapped = source
            .map_representation_dimensions(|_, dimension| dimension.to_owned())
            .unwrap();
        assert_eq!(mapped, source);
    }
    // The ports of a ranked zero are mapped without an expression.
    let source = SymbolicTensor::<PartialStructure>::infer(projection).unwrap();
    let zero = source.with_identity_result(Atom::Zero, None).unwrap();
    let mapped = zero
        .map_representation_dimensions(|_, dimension| dimension.to_owned())
        .unwrap();
    assert_eq!(mapped, zero);
    // A slice can be forgotten or introduced.
    let physical = r.physical.dim.to_symbolic();
    let native = SymbolicTensor::<PartialStructure>::infer(p!(&x))
        .unwrap()
        .map_representation_dimensions(|_, _| Atom::num(4))
        .unwrap();
    assert_eq!(native.expression(), &p!(mink!(4, nu)));
    let sliced = native
        .map_representation_dimensions(|_, _| physical.clone())
        .unwrap();
    assert_eq!(sliced.expression(), &p!(&x));
}
