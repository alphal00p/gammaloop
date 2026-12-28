use crate::network::library::DummyKey;
use crate::structure::slot::IsAbstractSlot;

use super::TensorNetworkError;

#[test]
fn display() {
    let a = TensorNetworkError::<i8, DummyKey>::Infallible;

    println!("{a}")
}

#[test]
fn display_labels_match_network_errors() {
    let invalid_dot = TensorNetworkError::<i8, DummyKey>::InvalidDotFunction("dot(p)".to_owned());
    let invalid_power =
        TensorNetworkError::<i8, DummyKey>::NonSelfDualTensorPower("T^2".to_owned());

    assert_eq!(invalid_dot.to_string(), "Invalid dot function: dot(p)");
    assert_eq!(invalid_power.to_string(), "Non self-dual tensor power: T^2");
}

#[cfg(feature = "symbolica")]
#[test]
fn scalar_alias_refs_resolve_to_original_atom() {
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, parse, symbol};

    use super::Network;
    use super::store::{NetworkStore, TensorScalarStore};
    use super::tags::scalar_store_alias;

    let original = Atom::var(symbol!("x"));
    let mut net: Network<NetworkStore<(), Atom>, i8, i8> = Network::from_scalar(original.clone());
    let aliases = net.alias_scalar_refs(|_, _| true);

    assert_eq!(
        net.resolve_scalar_aliases(&aliases, scalar_store_alias(0)),
        original
    );

    // Network results may mix opaque references with newly formed scalar bodies.
    // Definitions can share a value or refer to earlier aliases without requiring
    // a second common-subexpression extraction over that result.
    let original = parse!("x+y");
    let mut net: Network<NetworkStore<(), Atom>, i8, i8> = Network::from_scalar(original.clone());
    let nested = net.store.add_scalar(scalar_store_alias(0) + parse!("z"));
    let repeated = net.store.add_scalar(original.clone());
    net.store.add_scalar(parse!("unused"));
    let aliases = net.alias_scalar_refs(|_, _| true);

    let root = scalar_store_alias(nested).pow(2)
        + function!(symbol!("f"), scalar_store_alias(0))
        + scalar_store_alias(repeated).pow(-1)
        + original.pow(3)
        + scalar_store_alias(99);
    let expected = parse!("(x+y+z)^2+f(x+y)+1/(x+y)+(x+y)^3") + scalar_store_alias(99);
    let aliased = net.aliased_atom(&aliases, root.clone());
    assert_eq!(aliased.get_root(), &root);
    assert_eq!(aliased.clone().into_inner(), expected);
    assert_eq!(net.resolve_scalar_aliases(&aliases, root.clone()), expected);

    // The former recompression path could rewrite the constructed root.
    // Registration must preserve that factorization and resolve every alias;
    // alias-map layout is not part of the mathematical result.
    for root in [Atom::Zero, Atom::num(1), scalar_store_alias(99)] {
        assert_eq!(net.resolve_scalar_aliases(&aliases, root.clone()), root);
    }
    let aliases = net.alias_scalar_refs(|_, _| false);
    assert!(aliases.is_empty());
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, expected.clone()),
        expected
    );
}

#[cfg(feature = "symbolica")]
#[test]
fn scalar_alias_resolution_preserves_nested_and_unregistered_handles() {
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, parse, symbol};

    use super::Network;
    use super::store::{NetworkStore, TensorScalarStore};
    use super::tags::{SPENSO_TAG, scalar_store_alias};

    let mut net: Network<NetworkStore<(), Atom>, i8, i8> = Network::from_scalar(Atom::num(1));
    net.store.add_scalar(scalar_store_alias(3));
    net.store.add_scalar(parse!("unregistered"));
    net.store.add_scalar(parse!("(x+y)^7*(z+w)^5"));
    net.store.add_scalar(scalar_store_alias(4));
    let aliases = net.alias_scalar_refs(|index, _| index != 2);

    // Forward definitions and handles produced by normalization require the
    // same fixed point as the generic alias map. Spectator powers stay intact.
    let nested = function!(SPENSO_TAG.scalar, scalar_store_alias(0));
    let expected = parse!("(x+y)^7*(z+w)^5");
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, nested.clone()),
        expected
    );
    for root in [
        nested,
        scalar_store_alias(1).pow(3) * parse!("(a+b)^4"),
        function!(symbol!("f"), scalar_store_alias(1)),
        scalar_store_alias(2),
        scalar_store_alias(4),
        scalar_store_alias(99),
        Atom::var(SPENSO_TAG.scalar),
        function!(SPENSO_TAG.scalar, -1),
        function!(SPENSO_TAG.scalar, parse!("1/2")),
        function!(SPENSO_TAG.scalar, 0, 1),
        function!(SPENSO_TAG.scalar, scalar_store_alias(0), parse!("x")),
        function!(SPENSO_TAG.scalar, parse!("x")),
        expected,
    ] {
        let expected = net.aliased_atom(&aliases, root.clone()).into_inner();
        assert_eq!(net.resolve_scalar_aliases(&aliases, root), expected);
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn auto_serializes_unlicensed_symbolic_fast_tensor_sum() {
    use std::collections::HashMap;

    use symbolica::atom::Atom;
    use symbolica::parse;

    use crate::network::FastTensorSum;
    use crate::structure::OrderedStructure;
    use crate::structure::concrete_index::FlatIndex;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::symbolic_parallelism::{
        SymbolicParallelism, scoped_symbolica_rayon_setting_for_test, symbolica_rayon_enabled,
    };
    use crate::tensors::data::{DataTensor, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    // The repository's Symbolica build may itself be licensed. Injecting the
    // unlicensed result makes this failure mode deterministic while exercising
    // the exact same Auto resolution and cached global used in production.
    let _guard = scoped_symbolica_rayon_setting_for_test(SymbolicParallelism::Auto, || false);
    assert!(!symbolica_rayon_enabled());

    let structure: OrderedStructure<Euclidean> =
        OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
    let tensor = |first: Atom, second: Atom| {
        ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements: HashMap::from([(FlatIndex::from(0), first), (FlatIndex::from(1), second)]),
            zero: Atom::Zero,
            structure: structure.clone(),
        }))
    };
    let left = tensor(parse!("x"), parse!("y"));
    let right = tensor(parse!("a"), parse!("b"));

    // Each output entry contains two atoms, so this executes the guarded
    // Atom::sum path that previously always ran on a Rayon worker.
    let result = <ParamTensor<_> as FastTensorSum>::fast_tensor_sum(&[&left, &right], None)
        .expect("two compatible sparse tensors should use the fast symbolic sum");
    let DataTensor::Sparse(result) = result.tensor else {
        panic!("the fast sparse sum should remain sparse");
    };
    assert_eq!(result.elements[&FlatIndex::from(0)], parse!("a+x"));
    assert_eq!(result.elements[&FlatIndex::from(1)], parse!("b+y"));
}

#[cfg(feature = "symbolica")]
#[test]
fn fast_tensor_sum_parallel_candidate_rejects_light_or_unbalanced_work() {
    use super::{AtomSumShapeStats, FastTensorSumWorkload};

    let candidate =
        |logical_entries, entries, total_terms, total_bytes, max_group_terms, max_group_bytes| {
            FastTensorSumWorkload {
                shape: AtomSumShapeStats {
                    logical_entries,
                    entries,
                    total_terms,
                    total_bytes,
                    ..Default::default()
                },
                max_group_terms,
                max_group_bytes,
            }
        };

    // Many one-term atoms still lose to Rayon because each individual merge is
    // too cheap, even though their aggregate size is substantial.
    let trivial = candidate(256, 1_024, 1_024, 64 * 1024, 4, 256);
    assert!(!trivial.meets_parallel_shape_floor());

    // This balanced shape represents the first conservatively profitable
    // benchmark bucket: each merge combines expression-heavy atoms.
    let balanced = candidate(4, 16, 512, 32 * 1024, 128, 8 * 1024);
    assert!(balanced.meets_parallel_shape_floor());
    assert!(balanced.parallel_is_profitable_for(8));

    let too_few_groups = candidate(2, 8, 512, 32 * 1024, 256, 16 * 1024);
    assert!(!too_few_groups.meets_parallel_shape_floor());

    // Disjoint sparse supports only clone one Atom per output group; they do
    // not exercise the add-many work calibrated by the current benchmark.
    let disjoint = candidate(8, 8, 768, 32 * 1024, 96, 4 * 1024);
    assert!(!disjoint.meets_parallel_shape_floor());

    assert!(!balanced.parallel_is_profitable_for(1));
    assert!(!balanced.parallel_is_profitable_for(16));

    let unbalanced = candidate(4, 16, 512, 32 * 1024, 400, 20 * 1024);
    assert!(!unbalanced.meets_parallel_shape_floor());
}

#[test]
fn tensor_powers_preserve_the_requested_exponent() {
    use crate::network::graph::ScaledTensorRef;
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, Sequential, SmallestDegree,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let lib = DummyLibrary::<Tensor, DummyKey>::new();
    let functions = ErroringLibrary::<DummyKey>::new();

    for (slots, data) in [
        (vec![], vec![2.0]),
        (vec![Euclidean {}.new_slot(2, 1)], vec![1.0, 2.0]),
    ] {
        let is_scalar = slots.is_empty();
        let structure = OrderedStructure::new(slots).into_canonical();
        let mut tensor = Net::from_tensor(
            DenseTensor::from_storage_data(data.clone(), structure.clone()).unwrap(),
        );
        let doubled = tensor.store.add_tensor(
            DenseTensor::from_storage_data(data.iter().map(|x| 2.0 * x).collect(), structure)
                .unwrap(),
        );
        let two = tensor.store.add_scalar(2.0);

        for leaf in [
            NetworkLeaf::LocalTensor(doubled),
            NetworkLeaf::TensorSum(vec![0, 0]),
            NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, two)),
            NetworkLeaf::ScaledTensorSum(vec![
                ScaledTensorRef::tensor(0),
                ScaledTensorRef::tensor(0),
            ]),
        ] {
            for exponent in [-5_i8, -3, -2, -1, 1, 2, 3, 4, 5] {
                if exponent < 0 && !is_scalar {
                    continue;
                }
                let mut power = tensor.clone();
                let root = power.graph.result().unwrap().1;
                power.graph.graph[root] = NetworkNode::Leaf(leaf.clone());
                let mut power = power.pow(exponent);
                power
                    .execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    )
                    .unwrap();
                let ExecutionResult::Val(actual) = power
                    .result_tensor::<DummyLibraryTensor<Tensor>, _>(&lib)
                    .unwrap()
                else {
                    panic!("expected a value for {leaf:?} to power {exponent}");
                };
                let expected = if is_scalar {
                    vec![4.0_f64.powi(exponent.into())]
                } else if exponent % 2 == 0 {
                    vec![20.0_f64.powi(i32::from(exponent) / 2)]
                } else {
                    let pairs = 20.0_f64.powi(i32::from(exponent) / 2);
                    vec![2.0 * pairs, 4.0 * pairs]
                };
                assert_eq!(actual.data, expected, "{leaf:?} to power {exponent}");
            }
        }
    }
}

#[test]
fn executed_scaled_tensors_add_distinct_tensors() {
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, Sequential, SmallestDegree,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Store = NetworkStore<Tensor, f64>;
    type Net = Network<Store, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    fn execute(net: &mut Net, lib: &Lib, fn_lib: &FnLib) {
        net.execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(lib, fn_lib)
            .unwrap();
    }

    fn assert_scaled_tensor(net: &Net) {
        let (node, _, _) = net.graph.result().unwrap();
        assert!(
            matches!(node, NetworkNode::Leaf(NetworkLeaf::ScaledTensor(_))),
            "expected executed scalar-tensor product to stay a ScaledTensor, found {node:?}",
        );
    }

    let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
    let a = DenseTensor::from_storage_data(vec![1.0, 2.0], structure.clone()).unwrap();
    let b = DenseTensor::from_storage_data(vec![3.0, 4.0], structure).unwrap();
    let lib = Lib::new();
    let fn_lib = FnLib::new();

    let mut left = Net::from_scalar(2.0) * Net::from_tensor(a);
    execute(&mut left, &lib, &fn_lib);
    assert_scaled_tensor(&left);

    let mut right = Net::from_scalar(3.0) * Net::from_tensor(b);
    execute(&mut right, &lib, &fn_lib);
    assert_scaled_tensor(&right);

    let mut sum = left + right;
    execute(&mut sum, &lib, &fn_lib);

    let ExecutionResult::Val(result) = sum.result_tensor::<LibTensor, Lib>(&lib).unwrap() else {
        panic!("expected tensor result");
    };
    assert_eq!(result.data, vec![11.0, 16.0]);
}

#[test]
fn lazy_scalar_tensor_leaves_add_scalars_in_either_order() {
    use crate::network::graph::{ScalarRef, ScaledTensorRef};
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, Sequential, SmallestDegree,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::representation::Euclidean;
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let lib = DummyLibrary::<Tensor, DummyKey>::new();
    let functions = ErroringLibrary::<DummyKey>::new();
    let structure = OrderedStructure::new(vec![]).into_canonical();
    let mut tensor =
        Net::from_tensor(DenseTensor::from_storage_data(vec![3.0], structure.clone()).unwrap());
    let second = tensor
        .store
        .add_tensor(DenseTensor::from_storage_data(vec![7.0], structure).unwrap());
    let scale = tensor.store.add_scalar(2.0);
    let other_scale = tensor.store.add_scalar(-5.0);
    tensor.store.scalar_aliases = vec![Some(11.0), Some(-13.0)];

    // Distinct entries and coefficients detect reused references; aliases must
    // resolve through the store without broadcasting scales into tensors.
    for (leaf, expected) in [
        (NetworkLeaf::Scalar(scale.into()), 2.0),
        (NetworkLeaf::Scalar(ScalarRef::Alias(scale)), 11.0),
        (NetworkLeaf::LocalTensor(0), 3.0),
        (NetworkLeaf::TensorSum(vec![0, second]), 10.0),
        (
            NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, scale)),
            6.0,
        ),
        (
            NetworkLeaf::ScaledTensor(ScaledTensorRef::tensor(second)),
            7.0,
        ),
        (
            NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled_ref(0, ScalarRef::Alias(scale))),
            33.0,
        ),
        (
            NetworkLeaf::ScaledTensorSum(vec![
                ScaledTensorRef::scaled(0, scale),
                ScaledTensorRef::scaled(second, other_scale),
                ScaledTensorRef::tensor(0),
            ]),
            -26.0,
        ),
        (
            NetworkLeaf::ScaledTensorSum(vec![
                ScaledTensorRef::scaled_ref(0, ScalarRef::Alias(scale)),
                ScaledTensorRef::scaled_ref(second, ScalarRef::Alias(other_scale)),
                ScaledTensorRef::tensor(0),
            ]),
            -55.0,
        ),
    ] {
        let mut left = tensor.clone();
        let root = left.graph.result().unwrap().1;
        left.graph.graph[root] = NetworkNode::Leaf(leaf.clone());
        for mut sum in [
            left.clone() + Net::from_scalar(1.0),
            Net::from_scalar(1.0) + left,
        ] {
            sum.execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                &lib, &functions,
            )
            .unwrap();
            let ExecutionResult::Val(actual) = sum.result_scalar().unwrap() else {
                panic!("expected a scalar result for {leaf:?}");
            };
            assert_eq!(*actual, expected + 1.0, "{leaf:?}");
            assert!(matches!(
                sum.graph.result().unwrap().0,
                NetworkNode::Leaf(NetworkLeaf::Scalar(_))
            ));
            assert!(sum.store.tensors.is_empty());
        }
    }
}

#[test]
fn lazy_scalar_tensor_sum_rejects_free_indices() {
    use crate::network::graph::ScaledTensorRef;
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{Network, NetworkLeaf};
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
    let mut tensor =
        Net::from_tensor(DenseTensor::from_storage_data(vec![1.0, 2.0], structure).unwrap());
    let scale = tensor.store.add_scalar(2.0);
    let root = tensor.graph.result().unwrap().1;
    let scalar = NetworkLeaf::Scalar(scale.into());
    for leaf in [
        NetworkLeaf::LocalTensor(0),
        NetworkLeaf::TensorSum(vec![0, 0]),
        NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, scale)),
        NetworkLeaf::ScaledTensorSum(vec![
            ScaledTensorRef::scaled(0, scale),
            ScaledTensorRef::tensor(0),
        ]),
    ] {
        for targets in [
            [(root, &leaf), (root, &scalar)],
            [(root, &scalar), (root, &leaf)],
        ] {
            assert!(
                super::try_balanced_scalar_sum::<DummyKey, super::AbstractIndex, _>(
                    &mut tensor.store,
                    &targets,
                    None,
                )
                .is_none(),
                "a tensor with a free index must not be treated as a scalar: {leaf:?}"
            );
        }
    }

    // Even a malformed lazy sum whose first tensor is scalar must fail the
    // scalar eligibility check when a later tensor carries a free index.
    let scalar_tensor = tensor.store.add_tensor(
        DenseTensor::from_storage_data(vec![3.0], OrderedStructure::new(vec![]).into_canonical())
            .unwrap(),
    );
    for leaf in [
        NetworkLeaf::TensorSum(vec![scalar_tensor, 0]),
        NetworkLeaf::ScaledTensorSum(vec![
            ScaledTensorRef::scaled(scalar_tensor, scale),
            ScaledTensorRef::tensor(0),
        ]),
    ] {
        for targets in [
            [(root, &leaf), (root, &scalar)],
            [(root, &scalar), (root, &leaf)],
        ] {
            assert!(
                super::try_balanced_scalar_sum::<DummyKey, super::AbstractIndex, _>(
                    &mut tensor.store,
                    &targets,
                    None,
                )
                .is_none()
            );
        }
    }
}

#[test]
fn lazy_scalar_tensor_contraction_adds_scalar_in_either_order() {
    use crate::network::graph::{NAdd, NMul, ScaledTensorRef};
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, NetworkState, Sequential,
        SmallestDegree,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let lib = DummyLibrary::<Tensor, DummyKey>::new();
    let functions = ErroringLibrary::<DummyKey>::new();
    let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
    let mut sum = Net::from_tensor(
        DenseTensor::from_storage_data(vec![1.0, 2.0], structure.clone()).unwrap(),
    );
    let second = sum
        .store
        .add_tensor(DenseTensor::from_storage_data(vec![3.0, 4.0], structure.clone()).unwrap());
    let two = sum.store.add_scalar(2.0);
    let three = sum.store.add_scalar(3.0);
    let root = sum.graph.result().unwrap().1;
    // Construct the deferred 2A + 3B explicitly so the regression does not
    // depend on the eager-sum size threshold or process-global environment.
    sum.graph.graph[root] = NetworkNode::Leaf(NetworkLeaf::ScaledTensorSum(vec![
        ScaledTensorRef::scaled(0, two),
        ScaledTensorRef::scaled(second, three),
    ]));
    let c_tensor = DenseTensor::from_storage_data(vec![5.0, 6.0], structure).unwrap();
    let c = Net::from_tensor(c_tensor.clone());
    let mut assigned = sum.clone();
    assigned *= c.clone();
    let mut tensor_assigned = sum.clone();
    tensor_assigned *= c_tensor.clone();
    for contracted in [
        sum.clone() * c.clone(),
        assigned,
        sum.clone() * c_tensor,
        tensor_assigned,
        sum.n_mul([c]),
    ] {
        assert_eq!(contracted.state, NetworkState::Scalar);
        assert!(contracted.graph.dangling_indices().is_empty());
        for tensor_first in [false, true] {
            for operation in 0..5 {
                let (mut left, right, left_value, right_value) = if tensor_first {
                    (contracted.clone(), Net::from_scalar(1.0), 151.0, 1.0)
                } else {
                    (Net::from_scalar(1.0), contracted.clone(), 1.0, 151.0)
                };
                let (mut result, expected) = match operation {
                    0 => (left + right, 152.0),
                    1 => {
                        left += right;
                        (left, 152.0)
                    }
                    2 => (left - right, left_value - right_value),
                    3 => {
                        left -= right;
                        (left, left_value - right_value)
                    }
                    4 => (left.n_add([right]), 152.0),
                    _ => unreachable!(),
                };
                assert_eq!(result.state, NetworkState::Scalar);
                assert!(result.graph.dangling_indices().is_empty());
                result
                    .execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    )
                    .unwrap();
                let ExecutionResult::Val(actual) = result.result_scalar().unwrap() else {
                    panic!("expected a fully contracted scalar");
                };
                assert_eq!(
                    *actual, expected,
                    "operation {operation}, tensor first {tensor_first}"
                );
            }
        }
    }
}

#[test]
fn odd_tensor_powers_keep_the_base_square_fixed() {
    use super::library::panicing::ErroringLibrary;
    use super::library::{DummyLibrary, DummyLibraryTensor};
    use super::store::{NetworkStore, TensorScalarStore};
    use super::{
        ExecutionResult, Network, NetworkGraph, NetworkLeaf, ScaledTensorRef, Sequential,
        SmallestDegree,
    };
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, ScalarTensor};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;
    let lib = Lib::new();
    let fn_lib = FnLib::new();

    for open_index in [false, true] {
        let mut net = Net::from_tensor(if open_index {
            let structure =
                OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
            DenseTensor::from_storage_data(vec![1.0, 2.0], structure).unwrap()
        } else {
            Tensor::new_scalar(3.0)
        });
        net.store.add_tensor(net.store.tensors[0].clone());
        let twice = net.store.add_scalar(2.0);
        let thrice = net.store.add_scalar(3.0);
        for (leaf, scale) in [
            (NetworkLeaf::LocalTensor(0), 1.0_f64),
            (NetworkLeaf::TensorSum(vec![0, 1]), 2.0),
            (
                NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, twice)),
                2.0,
            ),
            (
                NetworkLeaf::ScaledTensorSum(vec![
                    ScaledTensorRef::scaled(0, twice),
                    ScaledTensorRef::scaled(1, thrice),
                ]),
                5.0,
            ),
        ] {
            net.graph = NetworkGraph::tensor(&net.store.tensors[0], leaf);
            for power in [1, 3, 5] {
                let mut powered = net.clone().pow(power);
                powered
                    .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                    .unwrap();
                let ExecutionResult::Val(actual) =
                    powered.result_tensor::<LibTensor, Lib>(&lib).unwrap()
                else {
                    panic!("expected tensor result");
                };
                let expected = if open_index {
                    // Each pair contracts to the squared norm; the last factor
                    // retains the original free index and tensor components.
                    let factor = scale * (5.0 * scale * scale).powi(i32::from(power / 2));
                    vec![factor, 2.0 * factor]
                } else {
                    vec![(3.0 * scale).powi(i32::from(power))]
                };
                assert_eq!(actual.data, expected, "open={open_index}, power={power}");
            }
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn odd_library_tensor_powers_keep_the_base_square_fixed() {
    use symbolica::atom::{Atom, Symbol};
    use symbolica::symbol;

    use super::library::panicing::ErroringLibrary;
    use super::library::symbolic::{ExplicitKey, TensorLibrary};
    use super::store::NetworkStore;
    use super::{ExecutionResult, Network, Sequential, SmallestDegree};
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibraryRep, RepName, Representation};
    use crate::structure::{NamedStructure, TensorStructure};
    use crate::tensors::data::DataTensor;

    type Tensor = DataTensor<f64, NamedStructure<Symbol, Vec<Atom>, LibraryRep>>;
    type LibTensor = DataTensor<f64, ExplicitKey<AbstractIndex>>;
    type Lib = TensorLibrary<LibTensor, AbstractIndex>;
    type FnLib = ErroringLibrary<DummyKey>;
    type Net = Network<NetworkStore<Tensor, f64>, ExplicitKey<AbstractIndex>, DummyKey>;
    let mut lib = Lib::new();
    let fn_lib = FnLib::new();
    let key = ExplicitKey::from_iter(
        [] as [Representation<LibraryRep>; 0],
        symbol!("odd_power_scalar_tensor"),
        None,
    );
    lib.insert_explicit_dense(key.clone(), vec![3.0]).unwrap();
    let structure = key
        .canonical()
        .clone()
        .reindex_storage(&([] as [AbstractIndex; 0]))
        .unwrap()
        .apply();

    for power in [1, 3, 5] {
        let mut net = Net::library_tensor(&structure, key.clone()).pow(power);
        net.execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
            .unwrap();
        let ExecutionResult::Val(actual) = net.result_tensor::<LibTensor, Lib>(&lib).unwrap()
        else {
            panic!("expected tensor result");
        };
        assert_eq!(
            actual.into_owned().to_bare_dense().data,
            vec![3.0_f64.powi(i32::from(power))]
        );
    }

    let key = ExplicitKey::from_iter(
        [Euclidean {}.new_rep(2).to_lib()],
        symbol!("sum_boundary_library_vector"),
        None,
    );
    lib.insert_explicit_dense(key.clone(), vec![1.0, 2.0])
        .unwrap();
    let structure = key
        .canonical()
        .clone()
        .reindex_storage(&[AbstractIndex::from(1)])
        .unwrap()
        .apply();
    let vector = Net::library_tensor(&structure, key);
    let original = vector.clone() * (vector.clone() + vector);
    let mut prepared = original.clone();
    prepared.graph.contract_ready_sum_boundaries();
    for mut network in [original, prepared] {
        network
            .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
            .unwrap();
        let ExecutionResult::Val(actual) = network.result_scalar().unwrap() else {
            panic!("expected the contracted library-vector sum")
        };
        assert_eq!(*actual, 10.0);
    }
}

#[test]
fn scalar_sums_accept_closed_lazy_tensors_in_either_order() {
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, ScaledTensorRef, Sequential,
        SmallestDegree,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;
    let lib = Lib::new();
    let fn_lib = FnLib::new();

    for closed in [true, false] {
        let slots = if closed {
            vec![]
        } else {
            vec![Euclidean {}.new_slot(1, 1)]
        };
        let structure = OrderedStructure::new(slots).into_canonical();
        let mut tensor_net =
            Net::from_tensor(Tensor::from_storage_data(vec![2.0], structure.clone()).unwrap());
        let second = tensor_net
            .store
            .add_tensor(Tensor::from_storage_data(vec![3.0], structure).unwrap());
        let scale = tensor_net.store.add_scalar(-5.0);
        let root = tensor_net.graph.result().unwrap().1;
        for (leaf, expected) in [
            (NetworkLeaf::LocalTensor(0), 9.0),
            (NetworkLeaf::TensorSum(vec![0, second]), 12.0),
            (
                NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, scale)),
                -3.0,
            ),
            (
                NetworkLeaf::ScaledTensorSum(vec![
                    ScaledTensorRef::scaled(0, scale),
                    ScaledTensorRef::tensor(second),
                ]),
                0.0,
            ),
        ] {
            if !closed {
                // A one-component open vector is still not a scalar. Graph
                // construction rejects mixed ranks before this scalarization boundary.
                let scalar = NetworkLeaf::Scalar(tensor_net.store.add_scalar(7.0).into());
                for leaves in [[&leaf, &scalar], [&scalar, &leaf]] {
                    let targets = leaves
                        .into_iter()
                        .enumerate()
                        .map(|(index, leaf)| (linnet::half_edge::NodeIndex(index), leaf))
                        .collect::<Vec<_>>();
                    assert!(
                        super::try_balanced_scalar_sum(&mut tensor_net.store, &targets, None)
                            .is_none()
                    );
                }
                continue;
            }
            tensor_net.graph.graph[root] = NetworkNode::Leaf(leaf);
            for mut sum in [
                tensor_net.clone() + Net::from_scalar(7.0),
                Net::from_scalar(7.0) + tensor_net.clone(),
            ] {
                let executed =
                    sum.execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib);
                executed.unwrap();
                let ExecutionResult::Val(actual) = sum.result_scalar().unwrap() else {
                    panic!("a closed tensor sum must return its scalar value");
                };
                assert_eq!(*actual, expected);
            }
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn tensor_powers_preserve_exponents_for_every_leaf_kind() {
    use symbolica::atom::{Atom, Symbol};
    use symbolica::symbol;

    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{
        ExecutionResult, Network, NetworkLeaf, NetworkNode, ScaledTensorRef, Sequential,
        SmallestDegree,
    };
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{NamedStructure, TensorStructure};
    use crate::tensors::data::{DataTensor, DenseTensor};

    type Tensor = DataTensor<f64, NamedStructure<Symbol, Vec<Atom>>>;
    type LibTensor = DataTensor<f64, ExplicitKey<AbstractIndex>>;
    type Net = Network<NetworkStore<Tensor, f64>, ExplicitKey<AbstractIndex>, DummyKey>;

    let fn_lib = ErroringLibrary::<DummyKey>::new();
    for closed in [true, false] {
        let reps = if closed {
            vec![]
        } else {
            vec![Euclidean {}.new_rep(2)]
        };
        let key = ExplicitKey::from_iter(reps, symbol!("tensor_power_fixture"), None);
        let indices = if closed {
            vec![]
        } else {
            vec![AbstractIndex::from(0)]
        };
        let structure = key
            .canonical()
            .clone()
            .reindex_storage(&indices)
            .unwrap()
            .apply();
        let data = if closed { vec![2.0] } else { vec![1.0, 2.0] };
        let other = if closed { vec![1.0] } else { vec![2.0, 1.0] };
        let mut lib = TensorLibrary::<LibTensor, AbstractIndex>::new();
        lib.insert_explicit_dense(key.clone(), data.clone())
            .unwrap();
        let mut net = Net::from_tensor(
            DenseTensor::from_storage_data(data.clone(), structure.clone())
                .unwrap()
                .into(),
        );
        let second = net.store.add_tensor(
            DenseTensor::from_storage_data(other, structure.clone())
                .unwrap()
                .into(),
        );
        let scale = net.store.add_scalar(2.0);
        let root = net.graph.result().unwrap().1;

        for (kind, leaf, base) in [
            ("library", NetworkLeaf::library_key(key), data.clone()),
            ("local", NetworkLeaf::LocalTensor(0), data),
            (
                "sum",
                NetworkLeaf::TensorSum(vec![0, second]),
                if closed { vec![3.0] } else { vec![3.0, 3.0] },
            ),
            (
                "scaled",
                NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, scale)),
                if closed { vec![4.0] } else { vec![2.0, 4.0] },
            ),
            (
                "scaled sum",
                NetworkLeaf::ScaledTensorSum(vec![
                    ScaledTensorRef::scaled(0, scale),
                    ScaledTensorRef::tensor(second),
                ]),
                if closed { vec![5.0] } else { vec![4.0, 5.0] },
            ),
        ] {
            net.graph.graph[root] = NetworkNode::Leaf(leaf);
            for pow in [-9, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 9] {
                let mut powered = net.clone().pow(pow);
                let executed =
                    powered.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fn_lib);
                if !closed && pow < 0 && pow % 2 != 0 {
                    assert!(
                        matches!(
                            executed,
                            Err(TensorNetworkError::NegativeExponentNonScalar(_))
                        ),
                        "{kind}, exponent {pow}: an open odd power must not be inverted"
                    );
                    continue;
                }
                executed.unwrap();

                // A self-dual vector's odd power retains one open vector;
                // the other copies contract in pairs, not repeated squarings.
                let expected = if closed {
                    vec![base[0].powi(i32::from(pow))]
                } else {
                    let norm_squared: f64 = base.iter().map(|x| x * x).sum();
                    if pow % 2 == 0 {
                        vec![norm_squared.powi(i32::from(pow) / 2)]
                    } else {
                        base.iter()
                            .map(|x| x * norm_squared.powi(i32::from(pow - 1) / 2))
                            .collect()
                    }
                };
                let ExecutionResult::Val(actual) = powered.result_tensor(&lib).unwrap() else {
                    panic!("{kind}, exponent {pow}: expected a value");
                };
                assert_eq!(actual.order(), usize::from(!closed && pow % 2 != 0));
                assert_eq!(
                    actual.into_owned().to_bare_dense().data,
                    expected,
                    "{kind}, closed {closed}, exponent {pow}"
                );
            }
        }
    }
}

#[test]
fn lazy_scalar_tensors_add_scalars_in_either_order() {
    use super::library::panicing::ErroringLibrary;
    use super::library::{DummyLibrary, DummyLibraryTensor};
    use super::store::{NetworkStore, TensorScalarStore};
    use super::{
        ExecutionResult, Network, NetworkGraph, NetworkLeaf, ScaledTensorRef, Sequential,
        SmallestDegree,
    };
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, ScalarTensor};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;
    let lib = Lib::new();
    let fn_lib = FnLib::new();

    for open_index in [false, true] {
        let mut lazy = Net::from_tensor(if open_index {
            let structure =
                OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
            DenseTensor::from_storage_data(vec![3.0, 5.0], structure).unwrap()
        } else {
            Tensor::new_scalar(3.0)
        });
        lazy.store.add_tensor(if open_index {
            lazy.store.tensors[0].clone()
        } else {
            Tensor::new_scalar(5.0)
        });
        let negative = lazy.store.add_scalar(-2.0);
        let positive = lazy.store.add_scalar(4.0);
        for (leaf, expected) in [
            (NetworkLeaf::TensorSum(vec![0, 1]), 8.0),
            (
                NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, negative)),
                -6.0,
            ),
            (
                NetworkLeaf::ScaledTensorSum(vec![
                    ScaledTensorRef::scaled(0, negative),
                    ScaledTensorRef::scaled(1, positive),
                ]),
                14.0,
            ),
        ] {
            // These are the lazy leaves produced by contraction. Keep them
            // lazy at the next sum boundary, where operand order used to
            // decide whether a valid scalar-valued tensor was accepted.
            lazy.graph = NetworkGraph::tensor(&lazy.store.tensors[0], leaf.clone());
            if !open_index {
                let ExecutionResult::Val(actual) = lazy.result_scalar().unwrap() else {
                    panic!("expected scalar-valued lazy tensor");
                };
                assert_eq!(*actual, expected);
            }
            for scalar_first in [false, true] {
                if open_index {
                    // A well-formed network rejects incompatible free indices
                    // before execution. The public scalar accessor must likewise
                    // reject an open lazy tensor without altering its value.
                    assert!(matches!(
                        lazy.result_scalar(),
                        Err(super::TensorNetworkError::NoScalar)
                    ));
                    let ExecutionResult::Val(actual) =
                        lazy.result_tensor::<LibTensor, Lib>(&lib).unwrap()
                    else {
                        panic!("expected an unchanged open tensor")
                    };
                    let factor = match &leaf {
                        NetworkLeaf::TensorSum(_) => 2.0,
                        NetworkLeaf::ScaledTensor(_) => -2.0,
                        NetworkLeaf::ScaledTensorSum(_) => 2.0,
                        _ => unreachable!(),
                    };
                    assert_eq!(actual.data, vec![3.0 * factor, 5.0 * factor]);
                    continue;
                }
                let scalar = Net::from_scalar(7.0);
                let mut sum = if scalar_first {
                    scalar + lazy.clone()
                } else {
                    lazy.clone() + scalar
                };
                sum.execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                    .unwrap();
                let ExecutionResult::Val(actual) = sum.result_scalar().unwrap() else {
                    panic!("expected scalar sum");
                };
                assert_eq!(*actual, expected + 7.0);
            }
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn bulk_atom_sum_accepts_closed_tensor_leaves_and_preserves_aliases() {
    use linnet::half_edge::builder::HedgeGraphBuilder;
    use linnet::half_edge::involution::Flow;
    use std::collections::HashMap;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::parse;

    use super::graph::{NetworkEdge, NetworkNode, NetworkOp, ScalarRef};
    use super::library::panicing::ErroringLibrary;
    use super::library::{DummyLibrary, DummyLibraryTensor};
    use super::store::{NetworkStore, TensorScalarStore};
    use super::tags::scalar_store_alias;
    use super::{
        ExecutionResult, Network, NetworkGraph, NetworkLeaf, ScaledTensorRef, Sequential,
        SmallestDegree,
    };
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, ScalarTensor};
    use crate::tensors::data::{DataTensor, DenseTensor, SparseTensor};

    type Tensor = DataTensor<Atom, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;
    let lib = Lib::new();
    let fn_lib = FnLib::new();
    let mut initial: NetworkStore<Tensor, Atom> = NetworkStore::default();
    let value = parse!("(x+y)^3*(z+w)^2");
    let positive = initial.add_scalar(value.clone());
    let negative = initial.add_scalar(-&value);
    let factor = initial.add_scalar(parse!("(a+b)^2"));
    let zero = initial.add_scalar(Atom::Zero);
    initial
        .scalar_aliases
        .resize_with(initial.scalar.len(), || None);
    initial.scalar_aliases[factor] = Some(scalar_store_alias(factor));
    let tensor = initial.add_tensor(Tensor::new_scalar(value.clone()));
    let opposite = initial.add_tensor(Tensor::new_scalar(-value.clone()));
    let sparse_zero = initial.add_tensor(DataTensor::Sparse(SparseTensor {
        elements: HashMap::new(),
        zero: Atom::Zero,
        structure: OrderedStructure::new(vec![]).into_canonical(),
    }));
    let aliased_scale = ScaledTensorRef {
        tensor,
        scale: Some(ScalarRef::Alias(factor)),
    };
    let leaves: Vec<NetworkLeaf<DummyKey>> = vec![
        NetworkLeaf::Scalar(positive.into()),
        NetworkLeaf::Scalar(negative.into()),
        NetworkLeaf::LocalTensor(tensor),
        NetworkLeaf::LocalTensor(sparse_zero),
        NetworkLeaf::TensorSum(vec![tensor, opposite]),
        NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(tensor, factor)),
        NetworkLeaf::ScaledTensor(aliased_scale.clone()),
        NetworkLeaf::ScaledTensorSum(vec![
            aliased_scale,
            ScaledTensorRef::scaled(opposite, factor),
        ]),
        NetworkLeaf::ScaledTensorSum(vec![]),
        NetworkLeaf::Scalar(ScalarRef::Alias(factor)),
    ];

    // Small and large complete sums cover scalar aliases, exact cancellation,
    // sparse zeros and factored scales through ordinary network execution.
    let scale = parse!("(a+b)^2");
    let alias = scalar_store_alias(factor);
    let expected_terms = [
        value.clone(),
        -&value,
        value.clone(),
        Atom::Zero,
        Atom::Zero,
        &value * &scale,
        &value * &alias,
        &value * (&alias - &scale),
        Atom::Zero,
        alias,
    ];
    for count in [3, 4, 31, 32] {
        for reversed in [false, true] {
            let mut terms = (0..count)
                .map(|index| index % leaves.len())
                .collect::<Vec<_>>();
            if reversed {
                terms.reverse();
            }
            let expected = Atom::sum(
                terms
                    .iter()
                    .map(|&index| expected_terms[index].clone())
                    .collect::<Vec<_>>(),
            );
            let mut builder = HedgeGraphBuilder::new();
            let root = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
            builder.add_external_edge(root, NetworkEdge::Head, true, Flow::Source);
            for index in terms {
                let child = builder.add_node(NetworkNode::Leaf(leaves[index].clone()));
                builder.add_edge(child, root, NetworkEdge::Head, true);
            }
            let mut network = Net::from_scalar(Atom::Zero);
            network.store = initial.clone();
            network.graph = builder.into();
            network
                .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let ExecutionResult::Val(actual) = network.result_scalar().unwrap() else {
                panic!("expected the complete scalar sum")
            };
            assert!((actual.into_owned() - expected).expand().is_zero());
        }
    }

    // Even a zero-scaled open tensor remains ineligible. The public scalar
    // result must reject the tensor rather than expose a partial conversion.
    let open = initial.add_tensor(DataTensor::Dense(
        DenseTensor::from_storage_data(
            vec![Atom::Zero; 2],
            OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical(),
        )
        .unwrap(),
    ));
    let open_index = open;
    let open = NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(open_index, zero));
    let mut network = Net::from_scalar(Atom::Zero);
    network.store = initial.clone();
    network.graph = NetworkGraph::tensor(&initial.tensors[open_index], open);
    assert!(matches!(
        network.result_scalar(),
        Err(super::TensorNetworkError::NoScalar)
    ));

    let empty = NetworkLeaf::<DummyKey>::TensorSum(vec![]);
    for count in [4, 32] {
        for zero_leaves in [[&empty, &empty], [&leaves[0], &leaves[1]]] {
            let mut builder = HedgeGraphBuilder::new();
            let root = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
            builder.add_external_edge(root, NetworkEdge::Head, true, Flow::Source);
            for index in 0..count {
                let child = builder.add_node(NetworkNode::Leaf(zero_leaves[index % 2].clone()));
                builder.add_edge(child, root, NetworkEdge::Head, true);
            }
            let mut network = Net::from_scalar(Atom::Zero);
            network.store = initial.clone();
            network.graph = builder.into();
            network
                .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            match network.result_scalar().unwrap() {
                ExecutionResult::Zero => {}
                ExecutionResult::Val(actual) => assert_eq!(*actual, Atom::Zero),
                ExecutionResult::One => panic!("expected zero"),
            }
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn fused_numeric_contraction_matches_dual_indices_in_storage_order() {
    use symbolica::atom::Atom;
    use symbolica::parse;

    use super::{FastTensorSumContract, fused_numeric_tensor_sum_contract};
    use crate::structure::representation::{LibraryRep, Lorentz, RepName};
    use crate::structure::slot::{DualSlotTo, IsAbstractSlot, Slot};
    use crate::structure::{HasStructure, OrderedStructure, TensorDataLayout};
    use crate::tensors::data::{SetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    let tensor = |slots: Vec<Slot<LibraryRep>>, coefficient: Atom| {
        let coordinates = (0..slots.len()).collect::<Vec<_>>();
        let structure = OrderedStructure::new(slots);
        let layout = TensorDataLayout::from_canonicalized(&structure).unwrap();
        let mut tensor = SparseTensor::empty(structure.into_canonical(), Atom::Zero);
        tensor
            .set(
                &layout
                    .logical_expanded_to_storage_expanded(&coordinates)
                    .unwrap(),
                coefficient,
            )
            .unwrap();
        ParamTensor::composite(tensor.into())
    };

    // Canonical storage groups base and dual slots separately. Closing these
    // indices requires a transposition or a three-cycle, not equal positions.
    for rank in [2, 3] {
        let slots = (0..rank)
            .map(|i| {
                if i + 1 == rank {
                    Lorentz {}.dual().new_slot(3, i).to_lib()
                } else {
                    Lorentz {}.new_slot(3, i).to_lib()
                }
            })
            .collect::<Vec<_>>();
        let numeric = tensor(slots.iter().map(|slot| slot.dual()).collect(), Atom::num(3));
        for factor in [Atom::num(1), parse!("x+y")] {
            let term = tensor(slots.clone(), Atom::num(2) * &factor);
            for count in [1, 2, 8] {
                let terms = vec![&term; count];
                for terms_on_left in [false, true] {
                    let result = fused_numeric_tensor_sum_contract(&terms, &numeric, terms_on_left)
                        .expect("sparse numeric contraction uses the fused path")
                        .unwrap();
                    let actual = match result {
                        FastTensorSumContract::Materialized(tensor) => tensor.scalar().unwrap(),
                        FastTensorSumContract::Terms(terms) => {
                            Atom::sum(terms.into_iter().map(|tensor| tensor.scalar().unwrap()))
                        }
                        FastTensorSumContract::ScaledTerms(terms) => {
                            Atom::sum(terms.into_iter().map(|term| {
                                term.tensor.scalar().unwrap() * term.scale.unwrap_or(Atom::num(1))
                            }))
                        }
                    };
                    assert_eq!(
                        actual,
                        Atom::num(6 * count as i64) * &factor,
                        "rank={rank}, count={count}, terms_on_left={terms_on_left}"
                    );
                }
            }
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn sparse_pair_estimate_counts_shared_output_coordinates() {
    use linnet::permutation::Permutation;
    use symbolica::atom::Atom;

    use super::FastTensorSumContractible;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::{DataTensor, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    let structure: OrderedStructure<Euclidean> = OrderedStructure::new(vec![
        Euclidean {}.new_slot(2, 1),
        Euclidean {}.new_slot(2, 2),
    ])
    .into_canonical();
    let tensor = |support: &[[usize; 2]]| {
        ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements: support
                .iter()
                .map(|coordinates| (structure.flat_index(*coordinates).unwrap(), Atom::num(1)))
                .collect(),
            zero: Atom::Zero,
            structure: structure.clone(),
        }))
    };
    let left = tensor(&[[0, 0], [0, 1], [1, 0]]);
    let right = tensor(&[[0, 0], [1, 0], [1, 1]]);

    // Contracting the first axis produces (0,0) twice, from distinct contracted
    // groups, and (1,0)/(0,1) once each. Full contraction joins two coordinates;
    // both products have the same pair of empty free-coordinate keys.
    for (matches, limit, products, entries, max_products) in [
        ([true, false], 4, 4, 3, 2),
        ([true, false], 3, 4, 4, 2),
        ([true, true], 2, 2, 1, 2),
    ] {
        let matched_axes = matches.iter().filter(|matched| **matched).count();
        let output_dense_size = if matched_axes == 2 { 1 } else { 4 };
        let actual = left.contraction_pair_estimate(
            &right,
            &Permutation::id(matched_axes),
            &matches,
            &matches,
            left.contraction_profile(),
            right.contraction_profile(),
            output_dense_size,
            limit,
        );
        assert_eq!(actual.estimated_products, products);
        assert_eq!(actual.estimated_output_entries, entries);
        assert_eq!(actual.output_dense_size, output_dense_size);
        assert_eq!(actual.max_output_entry_products, max_products);
    }

    // These supports overlap only after reordering the matched coordinates.
    let left = tensor(&[[0, 1]]);
    let right = tensor(&[[1, 0]]);
    for (permutation, products) in [
        (Permutation::id(2), 0),
        (Permutation::from_map(vec![1, 0]), 1),
    ] {
        let estimate = left.contraction_pair_estimate(
            &right,
            &permutation,
            &[true, true],
            &[true, true],
            left.contraction_profile(),
            right.contraction_profile(),
            1,
            1,
        );
        assert_eq!(estimate.estimated_products, products);
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn sparse_pair_estimate_aligns_three_cycle_matches_with_open_axes() {
    use symbolica::atom::Atom;

    use super::FastTensorSumContractible;
    use crate::structure::representation::{Euclidean, LibraryRep, Lorentz, RepName};
    use crate::structure::slot::{DualSlotTo, IsAbstractSlot, Slot};
    use crate::structure::{HasStructure, OrderedStructure, TensorDataLayout, TensorStructure};
    use crate::tensors::data::{SetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    let matched = [
        Lorentz {}.new_slot(3, 0).to_lib(),
        Lorentz {}.new_slot(3, 1).to_lib(),
        Lorentz {}.dual().new_slot(3, 2).to_lib(),
    ];
    let tensor = |slots: Vec<Slot<LibraryRep>>, support: &[[usize; 4]]| {
        let structure = OrderedStructure::new(slots);
        let layout = TensorDataLayout::from_canonicalized(&structure).unwrap();
        let mut tensor = SparseTensor::empty(structure.into_canonical(), Atom::Zero);
        for coordinates in support {
            tensor
                .set(
                    &layout
                        .logical_expanded_to_storage_expanded(coordinates)
                        .unwrap(),
                    Atom::num(1),
                )
                .unwrap();
        }
        ParamTensor::composite(tensor.into())
    };
    let left = tensor(
        std::iter::once(Euclidean {}.new_slot(2, 4).to_lib())
            .chain(matched)
            .collect(),
        &[[0, 0, 1, 2], [1, 0, 1, 2], [1, 2, 0, 1]],
    );
    let right = tensor(
        std::iter::once(Euclidean {}.new_slot(2, 5).to_lib())
            .chain(matched.map(|slot| slot.dual()))
            .collect(),
        &[[0, 0, 1, 2], [1, 0, 1, 2], [0, 2, 0, 1]],
    );

    // The shared coordinate (0,1,2) contributes to all four output coordinates;
    // (2,0,1) contributes once more at (1,0). Storage groups base/dual slots,
    // so matching the same logical coordinates requires a three-cycle.
    for (left, right) in [(&left, &right), (&right, &left)] {
        let (permutation, left_matches, right_matches) =
            left.structure().match_indices(right.structure()).unwrap();
        let estimate = left.contraction_pair_estimate(
            right,
            &permutation,
            &left_matches,
            &right_matches,
            left.contraction_profile(),
            right.contraction_profile(),
            4,
            5,
        );
        assert_eq!(estimate.estimated_products, 5);
        assert_eq!(estimate.estimated_output_entries, 4);
        assert_eq!(estimate.max_output_entry_products, 2);
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn large_scaled_tensor_sum_preserves_results_across_strategies() {
    use std::collections::HashMap;

    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, symbol};

    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{
        ExecutionResult, MinIntermediateCost, MinResultRank, Network, Sequential, SequentialRef,
        TensorOrScalarOrKey,
    };
    use crate::structure::concrete_index::FlatIndex;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::{DataTensor, GetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
    type Store = NetworkStore<Tensor, Atom>;
    type Net = Network<Store, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    macro_rules! check_method {
        ($method:ty) => {{
            let lib = Lib::new();
            let fn_lib = FnLib::new();
            let coefficient = Atom::sum(
                (0..2048)
                    .map(|i| function!(symbol!("coefficient"), Atom::num(i)))
                    .collect::<Vec<_>>(),
            );
            let other_coefficient = function!(symbol!("other_coefficient"), &coefficient);

            for width in [2usize, 4096] {
                let structure =
                    OrderedStructure::new(vec![Euclidean {}.new_slot(width, 1)]).into_canonical();
                let a = (0..width).map(|i| i as i64 % 3 - 1).collect::<Vec<_>>();
                let b = (0..width).map(|i| i as i64 % 5 - 2).collect::<Vec<_>>();
                let weights = (0..width).map(|i| i as i64 % 7 - 3).collect::<Vec<_>>();
                let tensor = |entries: &[i64]| {
                    ParamTensor::composite(DataTensor::Sparse(SparseTensor {
                        elements: entries
                            .iter()
                            .enumerate()
                            .filter(|(_, value)| **value != 0)
                            .map(|(i, &value)| (FlatIndex::from(i), Atom::num(value)))
                            .collect::<HashMap<_, _>>(),
                        zero: Atom::Zero,
                        structure: structure.clone(),
                    }))
                };
                let sum = Net::from_scalar(coefficient.clone()) * Net::from_tensor(tensor(&a))
                    + Net::from_scalar(other_coefficient.clone()) * Net::from_tensor(tensor(&b));
                // Tiny and large sums share the same outward contract even when their
                // intermediate execution chooses different materialization strategies.

                // The independent reference contracts integer vectors first and only
                // then multiplies their dot products by the symbolic coefficients.
                let dot_a: i64 = a.iter().zip(&weights).map(|(a, w)| a * w).sum();
                let dot_b: i64 = b.iter().zip(&weights).map(|(b, w)| b * w).sum();
                let expected =
                    &coefficient * Atom::num(dot_a) + &other_coefficient * Atom::num(dot_b);
                let mut contracted = sum.clone() * Net::from_tensor(tensor(&weights));
                contracted
                    .execute::<Sequential, $method, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                    .unwrap();
                let ExecutionResult::Val(actual) = contracted.result_scalar().unwrap() else {
                    panic!("expected a scalar contraction");
                };
                assert!((actual.as_ref() - &expected).expand().is_zero());
                drop(contracted);

                // A terminal sum must still expose its tensor through result(), even
                // when a negation wraps it. These are intentionally complete graphs;
                // callers do not have to request materialization with result_tensor().
                for (mut terminal, sign) in [(sum.clone(), 1), (-sum.clone(), -1)] {
                    terminal
                        .execute::<SequentialRef, $method, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                        .unwrap();
                    let ExecutionResult::Val(TensorOrScalarOrKey::Tensor { tensor, .. }) =
                        terminal.result().unwrap()
                    else {
                        panic!("expected a materialized terminal tensor");
                    };
                    for i in [0, width / 2, width - 1] {
                        let actual = tensor.tensor.get_ref_linear(FlatIndex::from(i)).unwrap();
                        let expected = &coefficient * Atom::num(sign * a[i])
                            + &other_coefficient * Atom::num(sign * b[i]);
                        assert!((actual - expected).expand().is_zero());
                    }
                }

                // Leave one index open after contraction to cover a terminal product,
                // including the parallel execution boundary.
                let matrix_structure = OrderedStructure::new(vec![
                    Euclidean {}.new_slot(width, 1),
                    Euclidean {}.new_slot(2, 2),
                ]);
                let matrix = ParamTensor::composite(DataTensor::Sparse(SparseTensor {
                    elements: weights
                        .iter()
                        .enumerate()
                        .filter(|(_, weight)| **weight != 0)
                        .flat_map(|(i, &weight)| {
                            let structure = &matrix_structure;
                            (0..2).map(move |j| {
                                // OrderedStructure can reorder unequal dimensions;
                                // apply the same permutations to the data coordinates.
                                let mut indices = [i, j];
                                let canonical_indices =
                                    structure.layout().logical_to_canonical(&indices);
                                indices.copy_from_slice(&canonical_indices);
                                (
                                    structure.canonical().flat_index(indices).unwrap(),
                                    Atom::num(weight * (j as i64 + 1)),
                                )
                            })
                        })
                        .collect::<HashMap<_, _>>(),
                    zero: Atom::Zero,
                    structure: matrix_structure.into_canonical(),
                }));
                let mut product = sum * Net::from_tensor(matrix);
                product
                    .execute_parallel::<$method, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                    .unwrap();
                let ExecutionResult::Val(TensorOrScalarOrKey::Tensor { tensor, .. }) =
                    product.result().unwrap()
                else {
                    panic!("expected a materialized nonscalar product");
                };
                for j in 0..2 {
                    let actual = tensor.tensor.get_ref_linear(FlatIndex::from(j)).unwrap();
                    assert!(
                        (actual - &expected * Atom::num(j as i64 + 1))
                            .expand()
                            .is_zero()
                    );
                }
            }
        }};
    }
    check_method!(MinResultRank);
    check_method!(MinIntermediateCost);
}

#[test]
fn contraction_strategies_match_independent_coordinate_sum() {
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{
        ExecutionResult, MinIntermediateCost, MinResultRank, Network, Sequential,
    };
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    // Supply values in the written index order, independently of the storage
    // permutations imposed by OrderedStructure for unequal dimensions.
    fn tensor(axes: &[(usize, usize)], value: impl Fn(&[usize]) -> i64) -> Tensor {
        let ordered = OrderedStructure::new(
            axes.iter()
                .map(|&(dim, id)| Euclidean {}.new_slot(dim, id))
                .collect(),
        );
        let size = axes.iter().map(|(dim, _)| dim).product();
        let mut data = vec![0.0; size];
        for linear in 0..size {
            let mut remainder = linear;
            let mut indices = vec![0; axes.len()];
            for (axis, &(dimension, _)) in axes.iter().enumerate().rev() {
                indices[axis] = remainder % dimension;
                remainder /= dimension;
            }
            let entry = value(&indices);
            let canonical_indices = ordered.layout().logical_to_canonical(&indices);
            indices.copy_from_slice(&canonical_indices);
            let flat: usize = ordered.canonical().flat_index(indices).unwrap().into();
            data[flat] = entry as f64;
        }
        DenseTensor::from_storage_data(data, ordered.into_canonical()).unwrap()
    }

    let a = |i: usize, j: usize, x: usize| (1 + i + 2 * j + x % 3) as i64;
    let b = |i: usize, j: usize, y: usize| (2 * i + j + y % 5) as i64 - 3;
    let c = |x: usize, z: usize| (x % 7 + z) as i64 - 2;
    let original = Net::from_tensor(tensor(&[(2, 1), (3, 2), (16, 3)], |v| a(v[0], v[1], v[2])))
        * Net::from_tensor(tensor(&[(2, 1), (3, 2), (16, 4)], |v| b(v[0], v[1], v[2])))
        * Net::from_tensor(tensor(&[(16, 3), (1, 5)], |v| c(v[0], v[1])));

    // Independent coordinate sum: R_yz = sum_ijx A_ijx B_ijy C_xz.
    // Build the oracle in integers; every input and intermediate is exactly
    // representable by this network's f64 backend. No floating tolerance or
    // contraction kernel is used to manufacture the expected result.
    let expected = tensor(&[(16, 4), (1, 5)], |v| {
        let mut sum = 0;
        for i in 0..2 {
            for j in 0..3 {
                for x in 0..16 {
                    sum += a(i, j, x) * b(i, j, v[0]) * c(x, v[1]);
                }
            }
        }
        sum
    });

    let lib = Lib::new();
    let fn_lib = FnLib::new();
    let mut rank_first = original.clone();
    rank_first
        .execute::<Sequential, MinResultRank, LibTensor, Lib, FnLib>(&lib, &fn_lib)
        .unwrap();
    let mut intermediate_cost = original;
    intermediate_cost
        .execute::<Sequential, MinIntermediateCost, LibTensor, Lib, FnLib>(&lib, &fn_lib)
        .unwrap();

    for net in [&rank_first, &intermediate_cost] {
        let ExecutionResult::Val(actual) = net.result_tensor::<LibTensor, Lib>(&lib).unwrap()
        else {
            panic!("expected the tensor with open y,z indices");
        };
        assert_eq!(actual.structure, expected.structure);
        assert_eq!(actual.data, expected.data);
    }

    // AB has rank two but 16*16 entries. AC has rank three with only
    // 2*3*1 entries; its final contraction has 16 entries. Both possible
    // contraction orders must produce the complete coordinate sum above.
}

#[test]
fn in_place_product_rewrites_follow_operands_across_node_compaction() {
    use crate::network::graph::NMul;
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{ExecutionResult, Incremental, Network, Sequential, SmallestDegree};
    use crate::structure::OrderedStructure;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    let tensor = |ids: &[usize], data: &[f64]| {
        let structure =
            OrderedStructure::new(ids.iter().map(|&id| Euclidean {}.new_slot(2, id)).collect())
                .into_canonical();
        Net::from_tensor(DenseTensor::from_storage_data(data.to_vec(), structure).unwrap())
    };
    // Each in-place pair or scalar merge compacts the graph nodes, which moves
    // nodes from the tail into the freed slots. Operands contracted later must
    // still name their own graph nodes.
    let original = Net::from_scalar(2.0).n_mul([
        tensor(&[1], &[1.0, 2.0]),
        tensor(&[1, 2], &[1.0, 2.0, 3.0, 4.0]),
        Net::from_scalar(3.0),
        tensor(&[2, 3], &[5.0, -1.0, 2.0, 7.0]),
        tensor(&[3, 4], &[-2.0, 3.0, 1.0, 1.0]),
        Net::from_scalar(5.0),
        tensor(&[4, 5], &[4.0, 0.0, -3.0, 2.0]),
    ]);

    let lib = Lib::new();
    let fn_lib = FnLib::new();
    let mut expected = original.clone();
    expected
        .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
        .unwrap();
    let ExecutionResult::Val(expected) = expected.result_tensor::<LibTensor, Lib>(&lib).unwrap()
    else {
        panic!("expected the tensor with the open chain end");
    };
    let mut actual = original;
    actual
        .execute::<Sequential, Incremental<SmallestDegree, 16>, LibTensor, Lib, FnLib>(
            &lib, &fn_lib,
        )
        .unwrap();
    let ExecutionResult::Val(actual) = actual.result_tensor::<LibTensor, Lib>(&lib).unwrap() else {
        panic!("expected the tensor with the open chain end");
    };
    assert_eq!(actual.structure, expected.structure);
    assert_eq!(actual.data, expected.data);
}

#[test]
fn ready_sum_boundary_closure_matches_coordinates_across_execution_strategies() {
    use crate::network::graph::{NAdd, NMul};
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{
        ExecutionResult, Network, Sequential, SequentialExtract, SequentialRef, SmallestDegree,
    };
    use crate::structure::representation::{Euclidean, Lorentz, RepName};
    use crate::structure::slot::IsAbstractSlot;
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    let tensor = |axes: &[usize], offset: usize| {
        let ordered = OrderedStructure::new(
            axes.iter()
                .map(|axis| Euclidean {}.new_slot(2, *axis).to_lib())
                .collect(),
        );
        let mut data = vec![0.0; 1 << axes.len()];
        for linear in 0..data.len() {
            let mut indices: Vec<_> = (0..axes.len())
                .map(|axis| (linear >> (axes.len() - axis - 1)) & 1)
                .collect();
            let value = (offset + linear) as f64;
            let canonical_indices = ordered.layout().logical_to_canonical(&indices);
            indices.copy_from_slice(&canonical_indices);
            let flat: usize = ordered.canonical().flat_index(indices).unwrap().into();
            data[flat] = value;
        }
        Net::from_tensor(DenseTensor::from_storage_data(data, ordered.into_canonical()).unwrap())
    };
    // Each native arm is a product with four exposed indices. Its matrix factors
    // stay intact while the four external vectors close it. Reversed written
    // matrix indices exercise slot permutations while closing tensor boundaries.
    let left = tensor(&[2, 1], 1).n_mul([tensor(&[3, 4], 2)]);
    let right = tensor(&[1, 2], 3).n_mul([tensor(&[4, 3], 4)]);
    let sum = left.n_add([right]);
    let original = sum.clone().n_mul([
        tensor(&[1], 1),
        tensor(&[2], 2),
        tensor(&[3], 3),
        tensor(&[4], 4),
        Net::from_scalar(7.0),
    ]);
    let reordered = tensor(&[1], 1).n_mul([
        tensor(&[2], 2),
        tensor(&[3], 3),
        tensor(&[4], 4),
        Net::from_scalar(7.0),
        sum,
    ]);
    let mut expected = 0usize;
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for l in 0..2 {
                    expected += 7
                        * (1 + i)
                        * (2 + j)
                        * (3 + k)
                        * (4 + l)
                        * ((1 + 2 * j + i) * (2 + 2 * k + l) + (3 + 2 * i + j) * (4 + 2 * l + k));
                }
            }
        }
    }
    let lib = Lib::new();
    let fn_lib = FnLib::new();
    let mut prepared = original.clone();
    prepared.graph.contract_ready_sum_boundaries();
    prepared.graph.contract_ready_sum_boundaries();
    // With closing factors first, the original Sum endpoints have opposite
    // graph flows. Their residual seam must survive every partial closure.
    let mut reordered_prepared = reordered.clone();
    reordered_prepared.graph.contract_ready_sum_boundaries();
    assert_eq!(reordered_prepared.graph.n_dangling(), 0);

    macro_rules! check {
        ($strategy:ty) => {{
            for mut net in [
                original.clone(),
                prepared.clone(),
                reordered.clone(),
                reordered_prepared.clone(),
            ] {
                net.execute::<$strategy, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                    .unwrap();
                let ExecutionResult::Val(actual) = net.result_scalar().unwrap() else {
                    panic!("expected a closed scalar");
                };
                assert_eq!(*actual, expected as f64);
            }
        }};
    }
    check!(Sequential);
    check!(SequentialRef);
    check!(SequentialExtract);
    prepared
        .execute_parallel::<SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
        .unwrap();
    let ExecutionResult::Val(actual) = prepared.result_scalar().unwrap() else {
        panic!("expected a closed scalar");
    };
    assert_eq!(*actual, expected as f64);

    // Equal slot labels in independent scopes must never identify their seams.
    let mut disjoint = (0..8).map(|offset| {
        tensor(&[1], offset + 1)
            .n_add([tensor(&[1], offset + 3)])
            .n_mul([tensor(&[1], 2)])
    });
    let disjoint = disjoint.next().unwrap().n_add(disjoint);
    let disjoint_expected: usize = (0..8)
        .flat_map(|offset| (0..2).map(move |i| (2 * offset + 4 + 2 * i) * (2 + i)))
        .sum();

    // Two independent closures keep two independent sums; neither additive
    // operand becomes a Cartesian product of the other sum's arms.
    // All four Sum targets share one Product and should be prepared together.
    let siblings = Net::from_scalar(1.0).n_mul((1..=4).flat_map(|axis| {
        [
            tensor(&[axis], 4).n_add([tensor(&[axis], 6)]),
            tensor(&[axis], 2),
        ]
    }));
    let sibling_expected: usize = (0..2).map(|i| (10 + 2 * i) * (2 + i)).sum();

    // The two ready vectors close together, while the remaining index
    // still connects the original two sums, without a Cartesian product.
    // The b seam couples two sums while a and c close independently. Neither
    // the shared residual edge nor its axis order may be reconstructed by name.
    let coupled = tensor(&[2, 1], 1).n_add([tensor(&[1, 2], 3)]).n_mul([
        tensor(&[2, 3], 4).n_add([tensor(&[3, 2], 6)]),
        tensor(&[1], 1),
        tensor(&[3], 2),
    ]);
    let coupled_reordered = tensor(&[2, 3], 4).n_add([tensor(&[3, 2], 6)]).n_mul([
        tensor(&[1], 1),
        tensor(&[3], 2),
        tensor(&[2, 1], 1).n_add([tensor(&[1, 2], 3)]),
    ]);
    let mut coupled_expected = 0usize;
    for a in 0..2 {
        for b in 0..2 {
            for c in 0..2 {
                coupled_expected += (1 + a) * (2 + c) * (4 + 3 * a + 3 * b) * (10 + 3 * b + 3 * c);
            }
        }
    }

    // Closing the outer b boundary exposes another ready Sum in the next wave.
    let nested = tensor(&[2, 1], 1)
        .n_add([tensor(&[1, 2], 3)])
        .n_mul([tensor(&[1], 1)])
        .n_add([tensor(&[2], 5)])
        .n_mul([tensor(&[2], 2)]);
    let nested_expected: usize = (0..2)
        .map(|b| (2 + b) * ((0..2).map(|a| (1 + a) * (4 + 3 * a + 3 * b)).sum::<usize>() + 5 + b))
        .sum();

    // A ready leaf can also carry an internal trace; clone its two half-edges
    // and their axis positions, not just its free boundary to the Sum.
    let traced = tensor(&[2], 4)
        .n_add([tensor(&[2], 6)])
        .n_mul([tensor(&[9, 9, 2], 3)]);
    let traced_expected: usize = (0..2).map(|i| (10 + 2 * i) * (12 + 2 * i)).sum();

    for (name, original, expected) in [
        ("disjoint", disjoint, disjoint_expected),
        ("siblings", siblings, sibling_expected.pow(4)),
        ("coupled", coupled, coupled_expected),
        ("coupled reordered", coupled_reordered, coupled_expected),
        ("nested", nested, nested_expected),
        ("traced", traced, traced_expected),
    ] {
        let mut prepared = original.clone();
        prepared.graph.contract_ready_sum_boundaries();
        prepared.graph.graph.check().unwrap();
        assert_eq!(prepared.graph.n_dangling(), 0, "{name}");
        prepared.graph.contract_ready_sum_boundaries();
        for mut net in [original, prepared] {
            net.execute::<SequentialRef, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let ExecutionResult::Val(actual) = net.result_scalar().unwrap() else {
                panic!("expected a closed scalar for {name}");
            };
            assert_eq!(*actual, expected as f64, "{name}");
        }
    }

    let lorentz = OrderedStructure::new(vec![Lorentz {}.new_slot(2, 9).to_lib()]).into_canonical();
    let dual =
        OrderedStructure::new(vec![Lorentz {}.dual().new_slot(2, 9).to_lib()]).into_canonical();
    let left_dual =
        Net::from_tensor(DenseTensor::from_storage_data(vec![2.0, 3.0], lorentz.clone()).unwrap());
    let right_dual =
        Net::from_tensor(DenseTensor::from_storage_data(vec![5.0, 7.0], dual.clone()).unwrap());
    let dual_spectators = left_dual.clone() * right_dual.clone();
    let open_sum = tensor(&[1, 2], 1).n_add([tensor(&[1, 2], 3)]);
    let partially_closed =
        open_sum.n_mul([tensor(&[1], 1), Net::from_scalar(7.0), dual_spectators]);
    let open_product = tensor(&[1, 2], 1).n_mul([tensor(&[1], 1).n_add([tensor(&[1], 3)])]);
    let scalar_spectator = Net::from_scalar(7.0).n_mul([tensor(&[2], 1).n_add([tensor(&[2], 3)])]);
    let expected_structure =
        OrderedStructure::new(vec![Euclidean {}.new_slot(2, 2).to_lib()]).into_canonical();
    for (name, original, expected) in [
        (
            "dual spectators and partial closure",
            partially_closed,
            vec![4340.0, 5642.0],
        ),
        ("partly open closing factor", open_product, vec![22.0, 32.0]),
        ("scalar spectator", scalar_spectator, vec![28.0, 42.0]),
    ] {
        let mut prepared = original.clone();
        prepared.graph.contract_ready_sum_boundaries();
        prepared.graph.contract_ready_sum_boundaries();
        for mut network in [original, prepared] {
            network
                .execute::<SequentialRef, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let ExecutionResult::Val(actual) =
                network.result_tensor::<LibTensor, Lib>(&lib).unwrap()
            else {
                panic!("expected the complete open tensor for {name}")
            };
            assert_eq!(actual.structure, expected_structure, "{name}");
            assert_eq!(actual.data, expected, "{name}");
        }
    }

    // A moved dualizable boundary needs endpoint metadata beyond the shared
    // edge descriptor; retain this valid contraction for ordinary execution.
    let dual_sum = left_dual.clone()
        * (right_dual
            + Net::from_tensor(
                DenseTensor::from_storage_data(vec![11.0, 13.0], dual.clone()).unwrap(),
            ));
    let additive =
        tensor(&[1], 1).n_add([tensor(&[1], 3)]) * tensor(&[1], 1).n_add([tensor(&[1], 3)]);
    for (name, original, expected) in [
        ("dual boundary", dual_sum, 92.0),
        ("additive closing factor", additive, 52.0),
    ] {
        let mut prepared = original.clone();
        prepared.graph.contract_ready_sum_boundaries();
        for mut network in [original, prepared] {
            network
                .execute::<SequentialRef, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let ExecutionResult::Val(actual) = network.result_scalar().unwrap() else {
                panic!("expected the complete scalar for {name}")
            };
            assert_eq!(*actual, expected, "{name}");
        }
    }

    // An unconsumed dualizable boundary also needs endpoint restoration.
    // Retain both original operand orders without cutting their shared edge.
    let right = Net::from_tensor(DenseTensor::from_storage_data(vec![5.0, 6.0], lorentz).unwrap());
    let mixed_sum = (tensor(&[1], 1) * left_dual).n_add([tensor(&[1], 3) * right]);
    let closing = tensor(&[1], 7);
    let outside = Net::from_tensor(DenseTensor::from_storage_data(vec![11.0, 13.0], dual).unwrap());
    for original in [
        outside.clone().n_mul([closing.clone(), mixed_sum.clone()]),
        mixed_sum.n_mul([closing, outside]),
    ] {
        let mut prepared = original.clone();
        prepared.graph.contract_ready_sum_boundaries();
        for mut network in [original, prepared] {
            network
                .execute::<SequentialRef, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let ExecutionResult::Val(actual) = network.result_scalar().unwrap() else {
                panic!("expected the mixed-boundary scalar")
            };
            assert_eq!(*actual, 8452.0);
        }
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn sparse_contraction_preserves_overlapping_and_disjoint_support() {
    use crate::contraction::Contract;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::structure::{HasStructure, OrderedStructure, TensorStructure};
    use crate::tensors::data::{DataTensor, GetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;
    use symbolica::atom::Atom;

    type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
    fn tensor(axes: [(usize, usize); 2], values: &[([usize; 2], i64)]) -> Tensor {
        let ordered = OrderedStructure::new(
            axes.into_iter()
                .map(|(dim, id)| Euclidean {}.new_slot(dim, id))
                .collect(),
        );
        let elements = values
            .iter()
            .map(|&(mut indices, value)| {
                let canonical_indices = ordered.layout().logical_to_canonical(&indices);
                indices.copy_from_slice(&canonical_indices);
                (
                    ordered.canonical().flat_index(indices).unwrap(),
                    Atom::num(value),
                )
            })
            .collect();
        ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements,
            zero: Atom::Zero,
            structure: ordered.into_canonical(),
        }))
    }

    // Three entries on either side would suggest nine Cartesian products.
    // Only k=0 overlaps: two left entries times two right entries gives four.
    let left = tensor([(2, 1), (3, 2)], &[([0, 0], 2), ([1, 0], 3), ([0, 1], 5)]);
    let right = tensor([(3, 2), (2, 3)], &[([0, 0], 7), ([0, 1], 11), ([2, 1], 13)]);
    let actual = left.contract(&right).unwrap();
    let expected = tensor(
        [(2, 1), (2, 3)],
        &[([0, 0], 14), ([0, 1], 22), ([1, 0], 21), ([1, 1], 33)],
    );
    assert_eq!(actual.structure(), expected.structure());
    for i in 0..2 {
        for j in 0..2 {
            assert_eq!(
                actual.tensor.get_ref([i, j]).unwrap(),
                expected.tensor.get_ref([i, j]).unwrap()
            );
        }
    }

    // Stored zero entries and disjoint nonzero supports both have an exactly
    // empty join. Neither an exact join nor a conservative planning estimate
    // changes the zero result or its correct open-index shape.
    for right in [
        tensor([(3, 2), (2, 3)], &[]),
        tensor([(3, 2), (2, 3)], &[([0, 0], 0)]),
        tensor([(3, 2), (2, 3)], &[([2, 0], 7), ([2, 1], 11)]),
    ] {
        let actual = left.contract(&right).unwrap();
        assert_eq!(actual.structure(), expected.structure());
        // Sparse zero entries are absent; materialize this four-entry result
        // with its stored zero before checking every coordinate.
        let actual = actual.tensor.to_bare_dense();
        for i in 0..2 {
            for j in 0..2 {
                assert_eq!(actual.get_ref([i, j]).unwrap(), &Atom::Zero);
            }
        }
    }
}

#[test]
fn batched_reindex_preserves_component_axes_and_logical_positions() {
    use crate::network::Network;
    use crate::network::graph::{NetworkLeaf, NetworkNode, ScaledTensorRef};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibraryRep, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;
    type Tensor = DenseTensor<f64, OrderedStructure<LibraryRep>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let slots = [
        Euclidean {}.new_slot::<AbstractIndex, _, _>(2, 1).to_lib(),
        Euclidean {}.new_slot(2, 2).to_lib(),
    ];
    let source = Tensor::from_storage_data(
        vec![0.0, 1.0, 2.0, 3.0],
        OrderedStructure::new(slots.to_vec()).into_canonical(),
    )
    .unwrap();
    for leaf in [
        NetworkLeaf::LocalTensor(0),
        NetworkLeaf::TensorSum(vec![0, 0]),
        NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(0, 0)),
        NetworkLeaf::ScaledTensorSum(vec![
            ScaledTensorRef::scaled(0, 0),
            ScaledTensorRef::tensor(0),
        ]),
    ] {
        let mut network = Net::from_tensor(source.clone());
        network.store.add_scalar(3.0);
        let node = network.graph.result().unwrap().1;
        network.graph.graph[node] = NetworkNode::Leaf(leaf);
        let mut mapped = network
            .reindex_ports(&[(slots[0], slots[1]), (slots[1], slots[0])])
            .unwrap();
        assert_eq!(mapped.graph.slots(node), slots);
        assert_eq!(
            mapped.graph.logical_slots(node).unwrap(),
            [slots[1], slots[0]]
        );
        let NetworkNode::Leaf(leaf) = &mut mapped.graph.graph[node] else {
            panic!("expected leaf")
        };
        let mut indices = Vec::new();
        leaf.map_tensor_refs(|index| {
            indices.push(index);
            index
        });
        assert!(!indices.is_empty());
        for index in indices {
            assert_eq!(mapped.store.tensors[index].external_structure(), slots);
            assert_eq!(mapped.store.tensors[index].data, [0.0, 2.0, 1.0, 3.0]);
        }
    }
}

#[test]
fn batched_reindex_follows_sum_incidence_without_capturing_internal_indices() {
    use crate::network::Network;
    use crate::network::graph::{NetworkLeaf, NetworkNode};
    use crate::network::store::NetworkStore;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibraryRep, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;
    type Tensor = DenseTensor<f64, OrderedStructure<LibraryRep>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let first = Euclidean {}.new_slot::<AbstractIndex, _, _>(2, 1).to_lib();
    let second = Euclidean {}.new_slot(2, 2).to_lib();
    let target = Euclidean {}.new_slot(2, 3).to_lib();
    let matrix = Net::from_tensor(
        Tensor::from_storage_data(
            vec![0.0, 1.0, 2.0, 3.0],
            OrderedStructure::new(vec![first, second]).into_canonical(),
        )
        .unwrap(),
    );
    let vector = Net::from_tensor(
        Tensor::from_storage_data(
            vec![4.0, 5.0],
            OrderedStructure::new(vec![first]).into_canonical(),
        )
        .unwrap(),
    );
    let network = (matrix.clone() + (matrix.clone() + matrix)) * (vector.clone() * vector);
    let mapped = network.reindex_ports(&[(first, target)]).unwrap();
    let mut matrices = 0;
    let mut vectors = 0;
    for (node, _, data) in mapped.graph.graph.iter_nodes() {
        let NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) = data else {
            continue;
        };
        let tensor = &mapped.store.tensors[*index];
        let slots = mapped.graph.slots(node);
        assert_eq!(slots, tensor.external_structure());
        match slots.len() {
            2 => {
                matrices += 1;
                assert!(slots.contains(&target));
                assert!(!slots.contains(&first));
            }
            1 => {
                vectors += 1;
                assert_eq!(slots, [first]);
            }
            _ => panic!("unexpected stored rank"),
        }
    }
    assert_eq!((matrices, vectors), (3, 2));
    let mut dangling = mapped.graph.dangling_indices();
    dangling.sort();
    assert_eq!(dangling, [second, target]);
}

#[test]
fn occurrence_materialization_keeps_shared_payload_bindings_separate() {
    use super::graph::{NetworkGraph, NetworkLeaf, NetworkNode, ScalarRef};
    use super::store::NetworkStore;
    use super::{Network, NetworkState};
    use crate::structure::representation::{Minkowski, RepName};
    use crate::structure::slot::IsAbstractSlot;
    use crate::structure::{Canonicalized, OrderedStructure, TensorShell};

    let rep = Minkowski {};
    let slots = [11, 22, 33, 44].map(|index| rep.new_slot(4, index).to_lib());
    let structure = Canonicalized::<OrderedStructure>::from_iter([slots[0]]).into_canonical();
    let leaf = |slot| {
        let structure = Canonicalized::<OrderedStructure>::from_iter([slot]).into_canonical();
        NetworkGraph::<i8>::tensor(&structure, NetworkLeaf::LocalTensor(0))
    };
    // The last two occurrences share both payload and unchanged port labels.
    // The others share only the payload: two will be bound and one relabeled.
    let graph = leaf(slots[1]) * leaf(slots[2]) * leaf(slots[3]) * leaf(slots[0]) * leaf(slots[0]);
    let mut network = Network {
        state: graph.state(),
        graph,
        store: NetworkStore {
            tensors: vec![TensorShell { structure }],
            scalar: vec![101_i64, 202],
            scalar_aliases: vec![None, None],
        },
    };
    let nodes = network
        .graph
        .graph
        .iter_nodes()
        .filter_map(|(node, _, data)| {
            matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(0))).then_some(node)
        })
        .collect::<Vec<_>>();
    for node in &nodes {
        match network.graph.slots(*node).as_slice() {
            [slot] if *slot == slots[1] => assert!(network.graph.bind_dangling_port(
                *node,
                0,
                ScalarRef::Store(0)
            )),
            [slot] if *slot == slots[2] => assert!(network.graph.bind_dangling_port(
                *node,
                0,
                ScalarRef::Store(1)
            )),
            _ => {}
        }
    }
    let original = network.clone();
    let mut calls = Vec::new();
    let mapped = network
        .map_occurrences(
            |scalar| Ok(*scalar),
            |_, ports, _logical| {
                let ports = ports
                    .iter()
                    .map(|(position, slot, value)| (*position, *slot, value.copied()))
                    .collect::<Vec<_>>();
                calls.push(ports.clone());
                Ok(TensorShell {
                    structure: Canonicalized::<OrderedStructure>::from_iter(
                        ports
                            .iter()
                            .filter_map(|(_, slot, bound)| bound.is_none().then_some(*slot)),
                    )
                    .into_canonical(),
                })
            },
        )
        .unwrap();
    assert_eq!(calls.len(), 4);
    assert_eq!(mapped.store.tensors.len(), 4);
    assert!(calls.contains(&vec![(0, slots[1], Some(101))]));
    assert!(calls.contains(&vec![(0, slots[2], Some(202))]));
    assert!(calls.contains(&vec![(0, slots[3], None)]));
    assert_eq!(
        calls
            .iter()
            .filter(|ports| **ports == vec![(0, slots[0], None)])
            .count(),
        1
    );
    // Removing consumed edges may compact node IDs. Match surviving occurrences
    // by their ports rather than carrying source NodeIndex values across deletion.
    let unchanged_refs = mapped
        .graph
        .graph
        .iter_nodes()
        .filter_map(|(node, _, data)| {
            if mapped.graph.slots(node) == vec![slots[0]] {
                let NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) = data else {
                    panic!("tensor occurrence changed kind")
                };
                Some(*index)
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    assert_eq!(unchanged_refs.len(), 2);
    assert_eq!(unchanged_refs[0], unchanged_refs[1]);
    assert!(!mapped.graph.has_bound_ports());
    assert_eq!(mapped.state, NetworkState::SelfDualTensor);
    assert_eq!(network, original);
    mapped.graph.graph.check().unwrap();

    // Public graph mutation must not silently discard a binding that no mapper
    // can consume. Reject it before either tensor or scalar callbacks run.
    let mut invalid = network.clone();
    let bound_node = nodes
        .iter()
        .copied()
        .find(|node| !invalid.graph.bound_ports(*node).is_empty())
        .unwrap();
    invalid.graph.graph[bound_node] = NetworkNode::Leaf(NetworkLeaf::library_key(
        Canonicalized::identity(invalid.store.tensors[0].structure.clone()).map_canonical(|_| 17),
    ));
    assert!(
        !invalid
            .graph
            .bind_dangling_port(bound_node, 0, ScalarRef::Store(0))
    );
    let before = invalid.clone();
    let calls = std::cell::Cell::new(0);
    let error = invalid
        .map_occurrences(
            |value| {
                calls.set(calls.get() + 1);
                Ok(*value)
            },
            |tensor, _, _logical| {
                calls.set(calls.get() + 1);
                Ok(tensor.clone())
            },
        )
        .unwrap_err();
    assert!(error.to_string().contains("local tensor occurrence"));
    assert_eq!(calls.get(), 0);
    assert_eq!(invalid, before);
}

#[test]
fn batched_reindex_keeps_dual_endpoints_on_sewn_edges() {
    use crate::network::Network;
    use crate::network::graph::{NetworkLeaf, NetworkNode};
    use crate::network::store::NetworkStore;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibraryRep, Lorentz, RepName};
    use crate::structure::{OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;
    type Tensor = DenseTensor<f64, OrderedStructure<LibraryRep>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    let free = Euclidean {}.new_slot::<AbstractIndex, _, _>(2, 31).to_lib();
    let target = Euclidean {}.new_slot(2, 7).to_lib();
    let upper = Lorentz {}.new_slot(2, 9).to_lib();
    let lower = Lorentz {}.dual().new_slot(2, 9).to_lib();
    let leaf = |slots: Vec<_>| {
        let size = 1 << slots.len();
        Net::from_tensor(
            Tensor::from_storage_data(
                (0..size).map(|i| i as f64).collect(),
                OrderedStructure::new(slots).into_canonical(),
            )
            .unwrap(),
        )
    };
    for original in [
        leaf(vec![free, upper, lower]),
        leaf(vec![free, upper]) * leaf(vec![lower]),
    ] {
        let mapped = original.clone().reindex_ports(&[(free, target)]).unwrap();
        for (node, _, data) in original.graph.graph.iter_nodes() {
            let NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) = data else {
                continue;
            };
            let NetworkNode::Leaf(NetworkLeaf::LocalTensor(mapped_index)) =
                mapped.graph.graph[node]
            else {
                panic!("mapped tensor changed kind")
            };
            let source = &original.store.tensors[*index];
            let result = &mapped.store.tensors[mapped_index];
            let expected = source
                .external_structure()
                .into_iter()
                .map(|slot| if slot == free { target } else { slot })
                .collect::<Vec<_>>();
            assert_eq!(result.external_structure(), expected);
            assert_eq!(result.data, source.data);
        }
        assert_eq!(mapped.graph.dangling_indices(), [target]);
        mapped.graph.graph.check().unwrap();
    }
}

#[test]
fn scalar_network_state_addition_is_symmetric() {
    use super::NetworkState::{PureScalar, Scalar};

    for (left, right, expected) in [
        (PureScalar, PureScalar, PureScalar),
        (PureScalar, Scalar, Scalar),
        (Scalar, PureScalar, Scalar),
        (Scalar, Scalar, Scalar),
    ] {
        assert!(left.is_compatible(&right));
        let mut result = left;
        result += right;
        assert_eq!(result, expected);
    }
}

#[cfg(feature = "symbolica")]
#[test]
fn parsed_scalar_tensor_and_pure_scalar_add_in_both_orders() {
    use crate::network::NetworkState;
    use crate::network::graph::NAdd;
    use crate::network::parsing::{NetworkParse, ParseSettings, ShorthandParsing};
    use crate::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
    use crate::{mink, p, q};
    use symbolica::atom::Atom;
    use symbolica::function;

    let tensor = p!(q!(mink!(4)));
    let scalar = Atom::num(2);
    let input = &tensor + &scalar;
    // ParamNet realizes the compact dot in its existing component tensor owner.
    // Check the independent (+---) sum, rather than its input shorthand spelling.
    let expected = Atom::sum((0..4).map(|component| {
        let index = function!(AIND_SYMBOLS.cind, component);
        Atom::num(if component == 0 { 1 } else { -1 }) * p!(&index) * q!(&index)
    })) + &scalar;
    for precontract_scalars in [false, true] {
        let settings = ParseSettings {
            precontract_scalars,
            shorthand_parsing: ShorthandParsing::Opaque,
            ..Default::default()
        };
        for tensor_first in [false, true] {
            for operation in 0..5 {
                let tensor = tensor
                    .parse_to_atom_net::<AbstractIndex>(&settings)
                    .unwrap();
                let scalar = scalar
                    .parse_to_atom_net::<AbstractIndex>(&settings)
                    .unwrap();
                assert_eq!(tensor.state, NetworkState::Scalar);
                assert_eq!(scalar.state, NetworkState::PureScalar);
                let tensor_value = &expected - Atom::num(2);
                let (mut left, right, left_value, right_value) = if tensor_first {
                    (tensor, scalar, tensor_value, Atom::num(2))
                } else {
                    (scalar, tensor, Atom::num(2), tensor_value)
                };
                let (mut sum, expected) = match operation {
                    0 => (left + right, &left_value + &right_value),
                    1 => {
                        left += right;
                        (left, &left_value + &right_value)
                    }
                    2 => (left - right, &left_value - &right_value),
                    3 => {
                        left -= right;
                        (left, &left_value - &right_value)
                    }
                    4 => (left.n_add([right]), &left_value + &right_value),
                    _ => unreachable!(),
                };
                assert_eq!(sum.state, NetworkState::Scalar);
                assert!(sum.graph.dangling_indices().is_empty());
                sum.simple_execute();
                let actual: Atom = sum.result_scalar().unwrap().into();
                assert_eq!(
                    actual, expected,
                    "operation {operation}, tensor first {tensor_first}"
                );
            }
        }

        // Also enter through the parser's sum construction, rather than only
        // composing already parsed operands. Atom normalization owns term order.
        let mut sum = input.parse_to_atom_net::<AbstractIndex>(&settings).unwrap();
        assert_eq!(sum.state, NetworkState::Scalar);
        assert!(sum.graph.dangling_indices().is_empty());
        sum.simple_execute();
        let actual: Atom = sum.result_scalar().unwrap().into();
        assert_eq!(actual, expected);
    }
}

#[test]
fn incompatible_network_state_additions_still_panic() {
    use super::NetworkState::{PureScalar, Scalar, SelfDualTensor, Tensor};

    for left in [PureScalar, Scalar, SelfDualTensor, Tensor] {
        for right in [PureScalar, Scalar, SelfDualTensor, Tensor] {
            let result = std::panic::catch_unwind(move || {
                let mut state = left;
                state += right;
                state
            });
            assert_eq!(result.is_ok(), left.is_compatible(&right));
        }
    }
}

/// Executed products must expose the stored axis order of their result leaf:
/// a later port reindexing labels stored axes by those graph positions.
mod reindex_after_contraction {
    use std::collections::BTreeMap;

    use crate::network::ExecutionResult;
    use crate::{
        network::{
            ContractionStrategy, Incremental, MinDagWork, MinIntermediateCost, MinResultRank,
            Network, NetworkLeaf, NetworkNode, OperandId, ProductContraction, ProductPairs,
            Sequential, SequentialExtract, SequentialRef, SmallestDegree, Steps,
            TensorNetworkError,
            contract::structures_violate_merge_slot_invariants,
            graph::{NMul, NetworkGraph, NetworkGraphError, NetworkOperation},
            library::{
                DummyKey, DummyLibrary, DummyLibraryTensor, FunctionLibrary, FunctionLibraryError,
                panicing::ErroringLibrary,
            },
            store::NetworkStore,
        },
        structure::{
            OrderedStructure, StructureContract, StructureError, TensorStructure,
            abstract_index::AbstractIndex,
            representation::{Euclidean, LibraryRep, LibrarySlot, Lorentz, RepName},
            slot::IsAbstractSlot,
        },
        tensors::data::{DenseTensor, GetTensorData, SetTensorData},
    };

    type Tensor = DenseTensor<f64, OrderedStructure<LibraryRep>>;
    type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    type Components = BTreeMap<Vec<(AbstractIndex, usize)>, f64>;

    fn slot(index: usize) -> LibrarySlot<AbstractIndex> {
        Euclidean {}
            .new_slot::<AbstractIndex, _, _>(2, index)
            .to_lib()
    }

    /// All index assignments of a rank-`rank` tensor of `euc(2)` axes.
    fn assignments(rank: usize) -> impl Iterator<Item = Vec<usize>> {
        (0..1_usize << rank).map(move |bits| (0..rank).map(|axis| (bits >> axis) & 1).collect())
    }

    fn labelled(
        slots: &[LibrarySlot<AbstractIndex>],
        values: &[usize],
    ) -> Vec<(AbstractIndex, usize)> {
        let mut labels = slots
            .iter()
            .map(IsAbstractSlot::aind)
            .zip(values.iter().copied())
            .collect::<Vec<_>>();
        labels.sort();
        labels
    }

    fn dense(
        slots: &[LibrarySlot<AbstractIndex>],
        value: impl Fn(&BTreeMap<usize, usize>) -> f64,
    ) -> Net {
        let mut tensor = Tensor::zero(OrderedStructure::new(slots.to_vec()).into_canonical());
        let stored = tensor.external_structure();
        for values in assignments(stored.len()) {
            let labels = labelled(&stored, &values)
                .into_iter()
                .map(|(aind, value)| (usize::from(aind), value))
                .collect();
            tensor.set(&values, value(&labels)).unwrap();
        }
        Net::from_tensor(tensor)
    }

    fn execute(network: &mut Net) {
        network
            .execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                &DummyLibrary::<Tensor, DummyKey>::new(),
                &ErroringLibrary::<DummyKey>::new(),
            )
            .unwrap();
    }

    /// Compare the executed result by abstract index labels, then check that
    /// the graph ports name the stored axes in order.
    fn assert_components(network: &Net, expected: &Components) {
        let (NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)), node, _) =
            network.graph.result().unwrap()
        else {
            panic!("expected one stored result tensor")
        };
        let tensor = &network.store.tensors[*index];
        let stored = tensor.external_structure();
        let actual: Components = assignments(stored.len())
            .map(|values| {
                (
                    labelled(&stored, &values),
                    *tensor.get_ref(&values).unwrap(),
                )
            })
            .collect();
        assert_eq!(&actual, expected);
        assert_eq!(network.graph.slots(node), stored);
    }

    fn t1(i: &BTreeMap<usize, usize>) -> f64 {
        1.0 + 2.0 * i[&3] as f64 + 5.0 * i[&4] as f64
    }

    fn t2(i: &BTreeMap<usize, usize>) -> f64 {
        1.0 + i[&1] as f64 + 3.0 * i[&2] as f64 + 7.0 * i[&4] as f64
    }

    /// `R[a,b,c] = sum_x T1[c,x] T2[a,b,x]`, with `a` relabelled to `target`.
    fn expected_product(target: usize) -> Components {
        let mut components = Components::new();
        for [a, b, c] in [0, 1].into_iter().flat_map(|a| {
            [0, 1]
                .into_iter()
                .flat_map(move |b| [0, 1].into_iter().map(move |c| [a, b, c]))
        }) {
            let value: f64 = (0..2)
                .map(|x| {
                    let i = BTreeMap::from([(1, a), (2, b), (3, c), (4, x)]);
                    t1(&i) * t2(&i)
                })
                .sum();
            let mut key = vec![
                (AbstractIndex::from(target), a),
                (AbstractIndex::from(2), b),
                (AbstractIndex::from(3), c),
            ];
            key.sort();
            components.insert(key, value);
        }
        components
    }

    #[test]
    fn invalid_stored_leaf_ports_leave_ordinals_unchanged() {
        let [a, b, c] = [1, 2, 3].map(slot);
        for stored in [vec![a, c], vec![a]] {
            let mut network = dense(&[a, b], |_| 1.0);
            let (index, node) = match network.graph.result().unwrap() {
                (NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)), node, _) => (*index, node),
                _ => panic!("expected a stored tensor leaf"),
            };
            // A replacement can have consumed the old ordinals before its
            // new payload is checked against the surviving graph ports.
            network.graph.slot_order.fill(7);
            let previous = network.graph.slot_order.clone();
            network.store.tensors[index] =
                Tensor::zero(OrderedStructure::new(stored).into_canonical());
            assert!(matches!(
                network
                    .graph
                    .set_stored_leaf_order(node, &network.store, None),
                Err(StructureError::InvalidIndexPermutation(_))
            ));
            assert_eq!(network.graph.slot_order, previous);
        }
    }

    struct DefaultPartialContraction;

    impl
        ContractionStrategy<
            NetworkStore<Tensor, f64>,
            DummyLibrary<Tensor, DummyKey>,
            DummyKey,
            DummyKey,
            AbstractIndex,
        > for DefaultPartialContraction
    {
        const SUPPORTS_PARTIAL_GRAPH_REWRITE: bool = true;

        fn contract(
            store: &mut NetworkStore<Tensor, f64>,
            graph: &NetworkGraph<DummyKey, DummyKey>,
            operation: &NetworkOperation<DummyKey>,
            library: &DummyLibrary<Tensor, DummyKey>,
            replay: Option<&ProductPairs>,
            record: Option<&mut ProductPairs>,
        ) -> Result<NetworkLeaf<DummyKey>, TensorNetworkError<DummyKey, DummyKey>> {
            <SmallestDegree as ContractionStrategy<
                NetworkStore<Tensor, f64>,
                DummyLibrary<Tensor, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >>::contract(store, graph, operation, library, replay, record)
        }
    }

    #[test]
    fn default_partial_contraction_preserves_reindexed_components() {
        let [a, b, c, x, target] = [1, 2, 3, 4, 5].map(slot);
        let mut network = dense(&[c, x], t1) * dense(&[a, b, x], t2);
        network
            .execute::<Sequential, DefaultPartialContraction, DummyLibraryTensor<Tensor>, _, _>(
                &DummyLibrary::<Tensor, DummyKey>::new(),
                &ErroringLibrary::<DummyKey>::new(),
            )
            .unwrap();
        let reindexed = network.reindex_ports(&[(a, target)]).unwrap();
        assert_components(&reindexed, &expected_product(5));
    }

    #[test]
    fn reindex_after_executed_product_keeps_components() {
        let [a, b, c, x, target] = [1, 2, 3, 4, 5].map(slot);
        let mut network = dense(&[c, x], t1) * dense(&[a, b, x], t2);
        execute(&mut network);

        let reindexed = network.reindex_ports(&[(a, target)]).unwrap();
        assert_components(&reindexed, &expected_product(5));
    }

    #[test]
    fn reindex_after_rank_reducing_product_keeps_components() {
        // T1[x,a] stores `a` second; the contracted vector leaves `a` alone.
        let [x, a, target] = [4, 5, 6].map(slot);
        let matrix = |i: &BTreeMap<usize, usize>| 1.0 + 2.0 * i[&4] as f64 + 5.0 * i[&5] as f64;
        let vector = |i: &BTreeMap<usize, usize>| 3.0 + 7.0 * i[&4] as f64;
        let mut network = dense(&[x, a], matrix) * dense(&[x], vector);
        execute(&mut network);

        let reindexed = network.reindex_ports(&[(a, target)]).unwrap();
        let expected: Components = (0..2)
            .map(|value| {
                let component: f64 = (0..2)
                    .map(|x| {
                        let i = BTreeMap::from([(4, x), (5, value)]);
                        matrix(&i) * vector(&i)
                    })
                    .sum();
                (vec![(AbstractIndex::from(6), value)], component)
            })
            .collect();
        assert_components(&reindexed, &expected);
    }

    #[test]
    fn reindex_after_chained_products_keeps_components() {
        let [a, b, c, x, y, target] = [1, 2, 3, 4, 6, 7].map(slot);
        let t3 = |i: &BTreeMap<usize, usize>| 2.0 + 11.0 * i[&2] as f64 + 13.0 * i[&6] as f64;
        let mut network = dense(&[c, x], t1) * dense(&[a, b, x], t2);
        execute(&mut network);
        let mut network = network * dense(&[b, y], t3);
        execute(&mut network);

        let reindexed = network.reindex_ports(&[(a, target)]).unwrap();
        let product = expected_product(7);
        let mut expected = Components::new();
        for (key, value) in &product {
            let labels = key.iter().copied().collect::<BTreeMap<_, _>>();
            let b = labels[&AbstractIndex::from(2)];
            for y in 0..2 {
                let mut key = key
                    .iter()
                    .copied()
                    .filter(|(aind, _)| *aind != AbstractIndex::from(2))
                    .chain([(AbstractIndex::from(6), y)])
                    .collect::<Vec<_>>();
                key.sort();
                let i = BTreeMap::from([(2, b), (6, y)]);
                *expected.entry(key).or_insert(0.0) += value * t3(&i);
            }
        }
        assert_components(&reindexed, &expected);
    }

    fn execute_parallel(network: &mut Net) {
        network
            .execute_parallel::<SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                &DummyLibrary::<Tensor, DummyKey>::new(),
                &ErroringLibrary::<DummyKey>::new(),
            )
            .unwrap();
    }

    /// Relabel two external ports alike and sew them, as
    /// `TensorNetwork.trace` does.
    fn traced(network: Net, pair: [usize; 2], label: usize) -> Net {
        let mut network = relabelled(network, pair, label);
        network.graph.sew_dangling_slots().unwrap();
        network.state = network.graph.state();
        network
    }

    fn relabelled(network: Net, pair: [usize; 2], label: usize) -> Net {
        let [first, second] = pair.map(slot);
        network
            .reindex_ports(&[(first, slot(label)), (second, slot(label))])
            .unwrap()
    }

    /// Sewing the relabelled pair is refused and leaves the graph unchanged.
    fn assert_sewing_refused(network: Net, pair: [usize; 2], label: usize) {
        let mut network = relabelled(network, pair, label);
        let unchanged = format!("{:?}", network.graph);
        assert!(matches!(
            network.graph.sew_dangling_slots(),
            Err(NetworkGraphError::PortsBelowNonlinearOp)
        ));
        assert_eq!(format!("{:?}", network.graph), unchanged);
    }

    /// `R[b,c] = sum_d (T1[c,d] T4[b,d] + T5[c,d,b,d])`, the trace over
    /// `a = x = d` of a sum whose first term is a product.
    fn expected_traced_sum(
        t4: impl Fn(&BTreeMap<usize, usize>) -> f64,
        t5: impl Fn(&BTreeMap<usize, usize>) -> f64,
    ) -> Components {
        let mut components = Components::new();
        for (b, c) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            let value: f64 = (0..2)
                .map(|d| {
                    let i = BTreeMap::from([(1, d), (2, b), (3, c), (4, d)]);
                    t1(&BTreeMap::from([(3, c), (4, d)])) * t4(&i) + t5(&i)
                })
                .sum();
            components.insert(
                vec![(AbstractIndex::from(2), b), (AbstractIndex::from(3), c)],
                value,
            );
        }
        components
    }

    /// Tracing two ports of a sum contracts that pair inside every summand.
    /// A product summand contracts the pair between its factors, so its
    /// ports must not stay routed through the sum.
    #[test]
    fn traced_sum_contracts_the_pair_inside_every_summand() {
        let [a, b, c, x] = [1, 2, 3, 4].map(slot);
        let t4 = |i: &BTreeMap<usize, usize>| 2.0 + 5.0 * i[&2] as f64 + 7.0 * i[&1] as f64;
        let t5 = |i: &BTreeMap<usize, usize>| {
            3.0 + i[&3] as f64 + 4.0 * i[&1] as f64 + 6.0 * i[&2] as f64 + 11.0 * i[&4] as f64
        };
        let build = || {
            let product = dense(&[c, x], t1) * dense(&[b, a], t4);
            traced(product + dense(&[c, a, b, x], t5), [1, 4], 5)
        };
        let expected = expected_traced_sum(t4, t5);

        let mut network = build();
        execute(&mut network);
        assert_components(&network, &expected);

        let mut network = build();
        execute_parallel(&mut network);
        assert_components(&network, &expected);
    }

    /// An odd power `(T.T)^k T` and a function keep the ports of their
    /// argument, so contracting two of those ports with each other would act
    /// on the argument. Sewing refuses such a pair, directly, through a sum,
    /// below one, and between factors or nested operations inside one.
    #[test]
    fn sewing_two_ports_below_one_power_or_function_is_refused() {
        let [a, c, x, y] = [1, 3, 4, 6].map(slot);
        let t8 = |i: &BTreeMap<usize, usize>| 1.0 + 2.0 * i[&1] as f64 + 3.0 * i[&4] as f64;
        let ay = |i: &BTreeMap<usize, usize>| 1.0 + i[&1] as f64 + 2.0 * i[&6] as f64;
        let yx = |i: &BTreeMap<usize, usize>| 3.0 + i[&6] as f64 + 5.0 * i[&4] as f64;
        // trace_{a=x} (T[a,x,c])^3
        assert_sewing_refused(dense(&[a, x, c], t8).pow(3), [1, 4], 5);
        // trace_{a=x} (T[a,x]^3 + U[x,a])
        assert_sewing_refused(dense(&[a, x], t8).pow(3) + dense(&[x, a], t8), [1, 4], 5);
        // trace_{a=x} (T[a,x] + U[x,a])^3
        assert_sewing_refused((dense(&[a, x], t8) + dense(&[x, a], t8)).pow(3), [1, 4], 5);
        // trace_{a=x} f(T[a,x,c])
        assert_sewing_refused(dense(&[a, x, c], t8).fun(DummyKey {}), [1, 4], 5);
        // trace_{a=x} (A[a,y] B[y,x])^3 and f(A[a,y] B[y,x]): different factors
        let product = || dense(&[a, y], ay) * dense(&[y, x], yx);
        assert_sewing_refused(product().pow(3), [1, 4], 5);
        assert_sewing_refused(product().fun(DummyKey {}), [1, 4], 5);
        // trace_{a=x} ((T[a,x,c])^3)^3
        assert_sewing_refused(dense(&[a, x, c], t8).pow(3).pow(3), [1, 4], 5);
        // trace_{a=x} (T[a,x]^3 + U[x,a])^3
        assert_sewing_refused(
            (dense(&[a, x], t8).pow(3) + dense(&[x, a], t8)).pow(3),
            [1, 4],
            5,
        );
    }

    /// Componentwise square, a function that does not commute with a trace.
    struct Square;

    impl FunctionLibrary<Tensor, f64> for Square {
        type Key = DummyKey;

        fn apply(
            &self,
            _: &DummyKey,
            mut tensor: Tensor,
        ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
            for component in &mut tensor.data {
                *component *= *component;
            }
            Ok(tensor)
        }

        fn apply_scalar(
            &self,
            _: &DummyKey,
            scalar: f64,
        ) -> Result<f64, FunctionLibraryError<DummyKey>> {
            Ok(scalar * scalar)
        }
    }

    /// Execute `build()` with every executor and contraction strategy and
    /// compare each result with `expected`.
    fn assert_components_on_every_executor(build: impl Fn() -> Net, expected: &Components) {
        type Lt = DummyLibraryTensor<Tensor>;
        type Run = fn(&mut Net) -> Result<(), TensorNetworkError<DummyKey, DummyKey>>;
        let runs: [(&str, Run); 7] = [
            ("Sequential/SmallestDegree", |network| {
                network
                    .execute::<Sequential, SmallestDegree, Lt, _, _>(&DummyLibrary::new(), &Square)
            }),
            ("Sequential/MinResultRank", |network| {
                network
                    .execute::<Sequential, MinResultRank, Lt, _, _>(&DummyLibrary::new(), &Square)
            }),
            ("SequentialRef/SmallestDegree", |network| {
                network.execute::<SequentialRef, SmallestDegree, Lt, _, _>(
                    &DummyLibrary::new(),
                    &Square,
                )
            }),
            ("SequentialExtract/SmallestDegree", |network| {
                network.execute::<SequentialExtract, SmallestDegree, Lt, _, _>(
                    &DummyLibrary::new(),
                    &Square,
                )
            }),
            ("Steps/SmallestDegree", |network| {
                network
                    .execute::<Steps<1000>, SmallestDegree, Lt, _, _>(&DummyLibrary::new(), &Square)
            }),
            ("Parallel/SmallestDegree", |network| {
                network.execute_parallel::<SmallestDegree, Lt, _, _>(&DummyLibrary::new(), &Square)
            }),
            ("Parallel/MinResultRank", |network| {
                network.execute_parallel::<MinResultRank, Lt, _, _>(&DummyLibrary::new(), &Square)
            }),
        ];
        for (name, run) in runs {
            let mut network = build();
            run(&mut network).unwrap_or_else(|error| panic!("{name}: {error}"));
            let (NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)), _, _) =
                network.graph.result().unwrap()
            else {
                panic!("{name}: expected one stored result tensor")
            };
            let tensor = &network.store.tensors[*index];
            let stored = tensor.external_structure();
            let actual: Components = assignments(stored.len())
                .map(|values| {
                    (
                        labelled(&stored, &values),
                        *tensor.get_ref(&values).unwrap(),
                    )
                })
                .collect();
            assert_eq!(actual.len(), expected.len(), "{name}");
            for (key, value) in expected {
                assert!(
                    (actual[key] - value).abs() <= 1e-9 * value.abs().max(1.0),
                    "{name}: {key:?} is {} instead of {value}",
                    actual[key]
                );
            }
        }
    }

    /// A port below a power or function whose partner lies outside it
    /// contracts the operation's result, after the operation is applied to
    /// distinct labels. Relabelling and building the product directly agree,
    /// on every executor.
    #[test]
    fn contracting_a_power_or_function_result_through_its_ports_is_sewn() {
        let [a, b, c, x] = [1, 2, 3, 4].map(slot);
        let tv = |a: usize, c: usize| 1.0 + 2.0 * a as f64 + 0.5 * c as f64 + 3.0 * (a * c) as f64;
        let uv = |p: usize, q: usize| 0.5 + p as f64 + 4.0 * q as f64 + 2.0 * (p * q) as f64;
        let vv = |x: usize| 1.0 + 4.0 * x as f64;
        let t = move |i: &BTreeMap<usize, usize>| tv(i[&1], i[&3]);
        let pairs = || (0..2).flat_map(|p| (0..2).map(move |q| (p, q)));
        // (T.T) and the odd power (T.T) T of a two-index tensor `f`.
        let norm =
            |f: &dyn Fn(usize, usize) -> f64| pairs().map(|(p, q)| f(p, q).powi(2)).sum::<f64>();
        let by_c = |value: &dyn Fn(usize) -> f64| -> Components {
            (0..2)
                .map(|c| (vec![(AbstractIndex::from(3), c)], value(c)))
                .collect()
        };
        let contract_v =
            |f: &dyn Fn(usize, usize) -> f64| by_c(&|c| (0..2).map(|d| f(d, c) * vv(d)).sum());
        let cube = |f: &dyn Fn(usize, usize) -> f64, a: usize, c: usize| norm(f) * f(a, c);
        let v_on = |label: usize| move |i: &BTreeMap<usize, usize>| vv(i[&label]);

        // T[a,c]^3 V[x] with x = a, and T[a,c]^3 V[a] built directly.
        let expected = contract_v(&|a, c| cube(&tv, a, c));
        assert_components_on_every_executor(
            || traced(dense(&[a, c], t).pow(3) * dense(&[x], v_on(4)), [1, 4], 5),
            &expected,
        );
        assert_components_on_every_executor(
            || dense(&[a, c], t).pow(3) * dense(&[a], v_on(1)),
            &expected,
        );

        // T[a,c]^3 U[x,b]^3 with x = a: a partner below another power.
        let u = move |i: &BTreeMap<usize, usize>| uv(i[&4], i[&2]);
        let expected: Components = pairs()
            .map(|(c, e)| {
                let value = (0..2)
                    .map(|d| cube(&tv, d, c) * cube(&uv, d, e))
                    .sum::<f64>();
                let mut key = vec![(AbstractIndex::from(2), e), (AbstractIndex::from(3), c)];
                key.sort();
                (key, value)
            })
            .collect();
        assert_components_on_every_executor(
            || {
                traced(
                    dense(&[a, c], t).pow(3) * dense(&[x, b], u).pow(3),
                    [1, 4],
                    5,
                )
            },
            &expected,
        );

        // ((T[a,c])^3)^3 V[x] with x = a: nested powers.
        let cubed = move |a: usize, c: usize| cube(&tv, a, c);
        assert_components_on_every_executor(
            || {
                traced(
                    dense(&[a, c], t).pow(3).pow(3) * dense(&[x], v_on(4)),
                    [1, 4],
                    5,
                )
            },
            &contract_v(&|a, c| cube(&cubed, a, c)),
        );

        // f(T[a,c]) V[x] with x = a, f the componentwise square.
        assert_components_on_every_executor(
            || {
                traced(
                    dense(&[a, c], t).fun(DummyKey {}) * dense(&[x], v_on(4)),
                    [1, 4],
                    5,
                )
            },
            &contract_v(&|a, c| tv(a, c).powi(2)),
        );

        // (T[a,c]^3 + U[a,c]) V[x] and (T[a,c]^3 + U[a,c])^3 V[x] with x = a:
        // a power below a sum, and a power below a sum below a power.
        let s = move |a: usize, c: usize| cube(&tv, a, c) + uv(a, c);
        let summand = move |i: &BTreeMap<usize, usize>| uv(i[&1], i[&3]);
        assert_components_on_every_executor(
            || {
                let sum = dense(&[a, c], t).pow(3) + dense(&[a, c], summand);
                traced(sum * dense(&[x], v_on(4)), [1, 4], 5)
            },
            &contract_v(&s),
        );
        assert_components_on_every_executor(
            || {
                let sum = dense(&[a, c], t).pow(3) + dense(&[a, c], summand);
                traced(sum.pow(3) * dense(&[x], v_on(4)), [1, 4], 5)
            },
            &contract_v(&|a, c| cube(&s, a, c)),
        );

        // trace_{a=x} (T[a,c]^3 W[x] + U[a,c,x]): in the first summand the
        // traced pair joins the power's result with W.
        let w = |x: usize| 3.0 - 2.0 * x as f64;
        let u3 =
            |a: usize, c: usize, x: usize| 1.0 + a as f64 + 2.0 * c as f64 + 5.0 * (a * x) as f64;
        assert_components_on_every_executor(
            || {
                let first = dense(&[a, c], t).pow(3) * dense(&[x], move |i| w(i[&4]));
                let second = dense(&[a, c, x], move |i| u3(i[&1], i[&3], i[&4]));
                traced(first + second, [1, 4], 5)
            },
            &by_c(&|c| (0..2).map(|d| cube(&tv, d, c) * w(d) + u3(d, c, d)).sum()),
        );
    }

    /// A sum nested in a summand receives the trace in turn, and the check for
    /// ports below a power or function follows sums downwards only.
    #[test]
    fn traced_nested_sum_contracts_the_pair_in_every_summand() {
        let [a, c, x] = [1, 3, 4].map(slot);
        let ta = |i: &BTreeMap<usize, usize>| {
            1.0 + 2.0 * i[&1] as f64 + 3.0 * i[&4] as f64 + 5.0 * i[&3] as f64
        };
        let tb = |i: &BTreeMap<usize, usize>| {
            2.0 + 7.0 * i[&1] as f64 + i[&4] as f64 + 11.0 * (i[&3] * i[&1]) as f64
        };
        let tc = |i: &BTreeMap<usize, usize>| {
            3.0 + 4.0 * i[&1] as f64 + 6.0 * (i[&4] * i[&3]) as f64 + 13.0 * i[&3] as f64
        };
        let build = || {
            let inner = -(dense(&[a, x, c], ta) + dense(&[x, c, a], tb));
            traced(inner + dense(&[c, a, x], tc), [1, 4], 5)
        };
        let expected: Components = (0..2)
            .map(|c| {
                let value: f64 = (0..2)
                    .map(|d| {
                        let i = BTreeMap::from([(1, d), (3, c), (4, d)]);
                        tc(&i) - ta(&i) - tb(&i)
                    })
                    .sum();
                (vec![(AbstractIndex::from(3), c)], value)
            })
            .collect();

        let mut network = build();
        execute(&mut network);
        assert_components(&network, &expected);

        let mut network = build();
        execute_parallel(&mut network);
        assert_components(&network, &expected);
    }

    /// The check for ports below a power or function explores each summand
    /// port once, so deeply nested and wide traced sums sew without walking
    /// every path through the nesting (exponential in the depth).
    #[test]
    fn deep_and_wide_traced_sums_are_sewn_once_per_port() {
        let [a, c, x] = [1, 3, 4].map(slot);
        let t = |k: usize| {
            move |i: &BTreeMap<usize, usize>| {
                1.0 + k as f64 * (1 + i[&1]) as f64 * (2 + i[&4] * i[&3]) as f64
                    + 3.0 * i[&3] as f64
            }
        };
        let trace = |k: usize, c: usize| -> f64 {
            (0..2)
                .map(|d| t(k)(&BTreeMap::from([(1, d), (3, c), (4, d)])))
                .sum()
        };
        let ports = |k: usize| {
            if k.is_multiple_of(2) {
                [a, x, c]
            } else {
                [x, c, a]
            }
        };
        let components = |value: &dyn Fn(usize) -> f64| -> Components {
            (0..2)
                .map(|c| (vec![(AbstractIndex::from(3), c)], value(c)))
                .collect()
        };

        // S_0 = T_0, S_k = -(S_{k-1} + T_k); S_40 + T_41 traced over a = x.
        let depth = 40;
        let mut nested = dense(&ports(0), t(0));
        for k in 1..=depth {
            nested = -(nested + dense(&ports(k), t(k)));
        }
        let top = depth + 1;
        let mut network = traced(nested + dense(&ports(top), t(top)), [1, 4], 5);
        execute(&mut network);
        let sign = |exponent: usize| {
            if exponent.is_multiple_of(2) {
                1.0
            } else {
                -1.0
            }
        };
        assert_components(
            &network,
            &components(&|c| {
                trace(top, c)
                    + sign(depth) * trace(0, c)
                    + (1..=depth)
                        .map(|k| sign(depth - k + 1) * trace(k, c))
                        .sum::<f64>()
            }),
        );

        // T_0 + T_1 + ... + T_63, built one summand at a time.
        let width = 64;
        let mut wide = dense(&ports(0), t(0));
        for k in 1..width {
            wide += dense(&ports(k), t(k));
        }
        let mut network = traced(wide, [1, 4], 5);
        execute(&mut network);
        assert_components(
            &network,
            &components(&|c| (0..width).map(|k| trace(k, c)).sum()),
        );

        // The same nesting with an odd power at the bottom is refused.
        let mut refused = dense(&ports(0), t(0)).pow(3);
        for k in 1..=depth {
            refused = -(refused + dense(&ports(k), t(k)));
        }
        assert_sewing_refused(refused, [1, 4], 5);
    }

    /// Renaming the free ports of an odd power sews nothing and keeps its
    /// value `(T.T) T` on the renamed ports.
    #[test]
    fn renaming_ports_of_an_odd_power_keeps_its_value() {
        let [a, c] = [1, 3].map(slot);
        let t9 = |i: &BTreeMap<usize, usize>| 2.0 + i[&1] as f64 + 5.0 * i[&3] as f64;
        let mut network = dense(&[a, c], t9)
            .pow(3)
            .reindex_ports(&[(a, slot(2))])
            .unwrap();
        network.graph.sew_dangling_slots().unwrap();
        execute(&mut network);
        let norm: f64 = (0..2)
            .flat_map(|a| (0..2).map(move |c| BTreeMap::from([(1, a), (3, c)])))
            .map(|i| t9(&i).powi(2))
            .sum();
        let expected = (0..2)
            .flat_map(|b| (0..2).map(move |c| (b, c)))
            .map(|(b, c)| {
                (
                    vec![(AbstractIndex::from(2), b), (AbstractIndex::from(3), c)],
                    norm * t9(&BTreeMap::from([(1, b), (3, c)])),
                )
            })
            .collect::<Components>();
        assert_components(&network, &expected);
    }

    #[test]
    fn single_smallest_degree_finishes_traced_products_one_pair_at_a_time() {
        let [a, b, c, d] = [1, 2, 3, 4].map(slot);
        let pair = || dense(&[a, a, b], |_| 2.) * dense(&[b, c], |_| 3.);
        let step = |network: &mut Net| {
            network
                .execute::<Steps<1>, Incremental, DummyLibraryTensor<Tensor>, _, _>(
                    &DummyLibrary::<Tensor, DummyKey>::new(),
                    &ErroringLibrary::<DummyKey>::new(),
                )
                .unwrap();
        };

        let mut two = pair();
        step(&mut two);
        let components = |axis: usize, value| {
            (0..2)
                .map(|i| (vec![(AbstractIndex::from(axis), i)], value))
                .collect()
        };
        assert_components(&two, &components(3, 24.));

        let mut three = pair() * dense(&[c, d], |_| 5.);
        step(&mut three);
        assert!(three.graph.result().is_err());
        step(&mut three);
        assert_components(&three, &components(4, 240.));

        // `Incremental<SmallestDegree, 1>` folds scalars before and after its
        // single pair rewrite, so `2 * A(i) * B(i)` completes in one step.
        let mut scaled_pair = Net::from_scalar(2.0) * dense(&[a], |_| 3.0) * dense(&[a], |_| 5.0);
        step(&mut scaled_pair);
        let ExecutionResult::Val(value) = scaled_pair.result_scalar().unwrap() else {
            panic!("expected scalar result after one Incremental<SmallestDegree, 1> step");
        };
        assert_eq!(*value, 60.0);
    }

    /// Parallel execution traces summand self-loops before merging the sum,
    /// as sequential execution does.
    #[test]
    fn parallel_execution_traces_summand_self_loops() {
        let [a, c] = [1, 3].map(slot);
        let t6 = |i: &BTreeMap<usize, usize>| 1.0 + 2.0 * i[&1] as f64 + 3.0 * i[&3] as f64;
        let t7 = |i: &BTreeMap<usize, usize>| 5.0 + 7.0 * i[&1] as f64 + 11.0 * i[&3] as f64;
        let build = || dense(&[c, a, a], t6) + dense(&[a, c, a], t7);
        let expected: Components = (0..2)
            .map(|c| {
                let value: f64 = (0..2)
                    .map(|a| {
                        let i = BTreeMap::from([(1, a), (3, c)]);
                        t6(&i) + t7(&i)
                    })
                    .sum();
                (vec![(AbstractIndex::from(3), c)], value)
            })
            .collect();

        let mut network = build();
        execute(&mut network);
        assert_components(&network, &expected);

        let mut network = build();
        execute_parallel(&mut network);
        assert_components(&network, &expected);
    }

    /// A plan recorded on the flat product `A[i,x,y] B[i,j] C[k,j]` contracts
    /// the lowest-rank pair `B C` first. Relabelling the free port `k` to `i`
    /// keeps the graph signature but makes `B C` match `i` and `j` while the
    /// graph joins them only through `j`, so replay must reject that pair as
    /// fresh selection does and still return `A`, not `2 A`.
    #[test]
    fn replay_rejects_pairs_that_sum_a_relabelled_free_port() {
        let [i, x, y, j, k] = [1, 2, 3, 4, 5].map(slot);
        let a = |l: &BTreeMap<usize, usize>| {
            1.0 + 2.0 * l[&1] as f64 + 3.0 * l[&2] as f64 + 5.0 * l[&3] as f64
        };
        let identity = |first: usize, second: usize| {
            move |l: &BTreeMap<usize, usize>| f64::from(u8::from(l[&first] == l[&second]))
        };
        let flat = || {
            let mut network = dense(&[i, x, y], a)
                * dense(&[i, j], identity(1, 4))
                * dense(&[k, j], identity(5, 4));
            network.merge_ops();
            network
        };
        let lib = DummyLibrary::<Tensor, DummyKey>::new();
        let functions = ErroringLibrary::<DummyKey>::new();
        let plan = flat()
            .execute_recorded::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(&lib, &functions)
            .unwrap();
        let template = flat();
        let product = plan
            .batches
            .iter()
            .flatten()
            .find(|planned| !planned.pairs.as_slice().is_empty())
            .unwrap();
        let first_ranks = product.pairs.as_slice()[0].map(|id| {
            let child = product.operation.children()[id.as_index()];
            template.graph.slots(child).len()
        });
        assert_eq!(first_ranks, [2, 2], "the plan contracts `B C` first");

        let relabelled = || flat().reindex_ports(&[(k, i)]).unwrap();
        let expected: Components = assignments(3)
            .map(|values| {
                let labels = BTreeMap::from([(1, values[0]), (2, values[1]), (3, values[2])]);
                (labelled(&[i, x, y], &values), a(&labels))
            })
            .collect();
        let mut fresh = relabelled();
        fresh
            .execute::<Sequential, MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                &lib, &functions,
            )
            .unwrap();
        assert_components(&fresh, &expected);
        let mut replayed = relabelled();
        replayed
            .execute_with_plan::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                &plan, &lib, &functions,
            )
            .unwrap();
        assert_components(&replayed, &expected);
    }

    /// `D[x,j] E[i,j,y] C[i,j] A[i,x] B[i,j]` with `y` relabelled to `x`
    /// reuses dummy labels, and contracting `A D` first leaves no completion.
    /// Fresh selection rejects that pair; a plan replaying it must fall back
    /// to the strategy and return the fresh result instead of stalling.
    #[test]
    fn replay_rejects_pairs_that_deadlock_reused_dummies() {
        let [i, j, x, y] = [1, 2, 3, 4].map(slot);
        let value = |weight: f64| {
            move |l: &BTreeMap<usize, usize>| {
                weight + l.iter().map(|(label, v)| (label * v) as f64).sum::<f64>()
            }
        };
        let network = || {
            let mut network = dense(&[x, j], value(1.0)).n_mul([
                dense(&[i, j, y], value(2.0)),
                dense(&[i, j], value(3.0)),
                dense(&[i, x], value(4.0)),
                dense(&[i, j], value(5.0)),
            ]);
            network.merge_ops();
            network.reindex_ports(&[(y, x)]).unwrap()
        };
        let lib = DummyLibrary::<Tensor, DummyKey>::new();
        let functions = ErroringLibrary::<DummyKey>::new();
        let mut fresh = network();
        let mut plan = fresh
            .execute_recorded::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(&lib, &functions)
            .unwrap();
        let template = network();
        let product = plan
            .batches
            .iter_mut()
            .flatten()
            .find(|planned| !planned.pairs.as_slice().is_empty())
            .unwrap();
        let operand = |mut slots: [LibrarySlot<AbstractIndex>; 2]| {
            slots.sort();
            let position = product
                .operation
                .children()
                .iter()
                .position(|child| {
                    let mut child_slots = template.graph.slots(*child);
                    child_slots.sort();
                    child_slots == slots
                })
                .unwrap();
            OperandId(u32::try_from(position).unwrap())
        };
        product.pairs = ProductPairs(vec![[operand([i, x]), operand([x, j])]]);

        let mut replayed = network();
        replayed
            .execute_with_plan::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                &plan, &lib, &functions,
            )
            .unwrap();
        let (ExecutionResult::Val(fresh_result), ExecutionResult::Val(replayed_result)) = (
            fresh.result_tensor(&lib).unwrap(),
            replayed.result_tensor(&lib).unwrap(),
        ) else {
            panic!("both executions produce a tensor");
        };
        assert_eq!(replayed_result.structure, fresh_result.structure);
        assert_eq!(replayed_result.data, fresh_result.data);
    }

    /// `A[i] B[k,i]` with `A = [1,0]` and `B = [[1,2],[3,4]]` and the free
    /// port `k` relabelled to the dummy `i` leaves `B` with two `i` axes, of
    /// which only one is joined to `A`. Contraction by slot label cannot tell
    /// them apart, so fresh execution and replay of a plan recorded before the
    /// relabelling must both refuse the pair instead of summing whichever axis
    /// sorts first: `[1,2]` when it is the free port, `[1,3]` by luck when it
    /// is the dummy.
    #[test]
    fn ambiguous_matched_axis_after_relabelling_is_refused() {
        for (dummy, free) in [(2, 1), (1, 2)] {
            let [i, k] = [dummy, free].map(slot);
            let flat = || {
                let mut network = dense(&[i], move |l| f64::from(u8::from(l[&dummy] == 0)))
                    * dense(&[k, i], move |l| {
                        1.0 + l[&dummy] as f64 + 2.0 * l[&free] as f64
                    });
                network.merge_ops();
                network
            };
            let relabelled = || flat().reindex_ports(&[(k, i)]).unwrap();
            let lib = DummyLibrary::<Tensor, DummyKey>::new();
            let functions = ErroringLibrary::<DummyKey>::new();
            let plan = flat()
                .execute_recorded::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                )
                .unwrap();
            assert!(
                plan.batches
                    .iter()
                    .flatten()
                    .any(|planned| !planned.pairs.as_slice().is_empty()),
                "the plan records the pair `A B`"
            );

            let fresh_rank = relabelled()
                .execute::<Sequential, MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                );
            let fresh_degree = relabelled()
                .execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                );
            let replayed = relabelled()
                .execute_with_plan::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                    &plan, &lib, &functions,
                );
            for (name, outcome) in [
                ("fresh MinResultRank", fresh_rank),
                ("fresh SmallestDegree", fresh_degree),
                ("replay", replayed),
            ] {
                let Err(error) = outcome else {
                    panic!("{name} contracted an ambiguous axis (dummy {dummy}, free {free})");
                };
                assert!(
                    error.to_string().contains("did not collapse to one leaf"),
                    "{name}: unexpected error {error}"
                );
            }
        }
    }

    /// Contracts the pair of largest matching degree that
    /// [`ProductContraction::best_tensor_pair_by`] selects until none is left,
    /// as a custom strategy built on the public pair selector would.
    struct MaxDegreeByTensor;

    impl
        ContractionStrategy<
            NetworkStore<Tensor, f64>,
            DummyLibrary<Tensor, DummyKey>,
            DummyKey,
            DummyKey,
            AbstractIndex,
        > for MaxDegreeByTensor
    {
        fn contract(
            store: &mut NetworkStore<Tensor, f64>,
            graph: &NetworkGraph<DummyKey, DummyKey>,
            operation: &NetworkOperation<DummyKey>,
            library: &DummyLibrary<Tensor, DummyKey>,
            _replay: Option<&ProductPairs>,
            _record: Option<&mut ProductPairs>,
        ) -> Result<NetworkLeaf<DummyKey>, TensorNetworkError<DummyKey, DummyKey>> {
            let mut product = ProductContraction::from_operation(graph, operation)?;
            while let Some((left, right, _, _)) =
                product.best_tensor_pair_by::<_, u32, true>(store, |_, _, degree, _, _| degree)
            {
                product.contract_pair::<DummyLibraryTensor<Tensor>, Tensor, _, f64, (), _, _>(
                    left, right, store, graph, library,
                )?;
            }
            product
                .finish::<DummyLibraryTensor<Tensor>, Tensor, _, f64, _, _>(store, graph, library)
        }
    }

    /// `A[i] B[k,i]` with `A = [1,0]` and `B = [[1,2],[3,4]]` contracts to
    /// `[1,3]`. After the free port `k` is relabelled to the dummy `i`, the
    /// public [`ProductContraction::best_tensor_pair_by`] must not offer the
    /// ambiguous pair to a custom strategy, which would otherwise contract the
    /// free axis and return `[1,2]`.
    #[test]
    fn best_tensor_pair_by_refuses_ambiguous_matched_axis() {
        for (dummy, free) in [(2, 1), (1, 2)] {
            let [i, k] = [dummy, free].map(slot);
            let flat = || {
                let mut network = dense(&[i], move |l| f64::from(u8::from(l[&dummy] == 0)))
                    * dense(&[k, i], move |l| {
                        1.0 + l[&dummy] as f64 + 2.0 * l[&free] as f64
                    });
                network.merge_ops();
                network
            };
            let lib = DummyLibrary::<Tensor, DummyKey>::new();
            let functions = ErroringLibrary::<DummyKey>::new();

            let mut unambiguous = flat();
            unambiguous
                .execute::<Sequential, MaxDegreeByTensor, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                )
                .unwrap();
            let expected: Components = (0..2)
                .map(|value| {
                    (
                        vec![(AbstractIndex::from(free), value)],
                        1.0 + 2.0 * value as f64,
                    )
                })
                .collect();
            assert_components(&unambiguous, &expected);

            let outcome = flat()
                .reindex_ports(&[(k, i)])
                .unwrap()
                .execute::<Sequential, MaxDegreeByTensor, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                );
            let Err(error) = outcome else {
                panic!(
                    "best_tensor_pair_by offered an ambiguous axis (dummy {dummy}, free {free})"
                );
            };
            assert!(
                error.to_string().contains("did not collapse to one leaf"),
                "unexpected error {error}"
            );
        }
    }

    fn lorentz(index: usize) -> LibrarySlot<AbstractIndex> {
        Lorentz {}
            .new_slot::<AbstractIndex, _, _>(2, index)
            .to_lib()
    }

    fn lorentz_dual(index: usize) -> LibrarySlot<AbstractIndex> {
        Lorentz {}
            .dual()
            .new_slot::<AbstractIndex, _, _>(2, index)
            .to_lib()
    }

    fn dummy(index: usize) -> LibrarySlot<AbstractIndex> {
        LibraryRep::Dummy.new_slot::<AbstractIndex, _, _>(2, index)
    }

    /// The merge preconditions of [`OrderedStructure`] forbid an operand that
    /// repeats a non-self-dual slot or carries a self-matching self-dual slot
    /// three times, and operands that share a slot that does not match itself.
    /// They accept a self-traceable pair of opposite variance, a repeated
    /// self-dual slot, and any number of equal `Dummy` slots, which are
    /// self-dual but match no slot, on one operand.
    #[test]
    fn merge_slot_invariants_follow_ordered_structure_merge() {
        let structure =
            |slots: Vec<LibrarySlot<AbstractIndex>>| OrderedStructure::new(slots).into_canonical();
        let other = structure(vec![slot(3)]);
        for slots in [
            vec![lorentz(2), lorentz_dual(2)],
            vec![slot(2), slot(2)],
            vec![lorentz(1), lorentz(2)],
            vec![dummy(2), dummy(2)],
            vec![dummy(2), dummy(2), dummy(2)],
        ] {
            let operand = structure(slots);
            assert!(!structures_violate_merge_slot_invariants(&operand, &other));
            assert!(!structures_violate_merge_slot_invariants(&other, &operand));
            operand.merge(&other).unwrap();
            other.merge(&operand).unwrap();
        }
        for slots in [
            vec![lorentz(2), lorentz(2)],
            vec![lorentz_dual(2), lorentz_dual(2)],
            vec![slot(2), slot(2), slot(2)],
        ] {
            let operand = structure(slots);
            assert!(structures_violate_merge_slot_invariants(&operand, &other));
            assert!(structures_violate_merge_slot_invariants(&other, &operand));
        }
        for (left, right) in [
            (vec![lorentz(2)], vec![lorentz(2), slot(3)]),
            (vec![dummy(2)], vec![dummy(2)]),
            (vec![dummy(2), dummy(2)], vec![dummy(2), slot(3)]),
        ] {
            let (left, right) = (structure(left), structure(right));
            assert!(structures_violate_merge_slot_invariants(&left, &right));
            assert!(structures_violate_merge_slot_invariants(&right, &left));
        }
    }

    /// `A[i-] B[k+,i+] C[j]` with the free Lorentz port `k+` relabelled to
    /// the dummy `i+` leaves `B` with the slot `i+` twice. Every strategy must
    /// refuse each pair with `B`, including the disjoint exterior pair `B C`
    /// whose merge would break the strictly increasing base slots that
    /// [`OrderedStructure`] merging asserts, and return an error instead of
    /// panicking.
    #[test]
    fn repeated_non_self_dual_slot_after_relabelling_is_refused() {
        let [i, k, j] = [2, 1, 3];
        let flat = || {
            let mut network = dense(&[lorentz_dual(i)], |l| 1.0 + l[&2] as f64)
                * dense(&[lorentz(k), lorentz(i)], |l| {
                    1.0 + l[&2] as f64 + 2.0 * l[&1] as f64
                })
                * dense(&[slot(j)], |l| 3.0 + l[&3] as f64);
            network.merge_ops();
            network
        };
        let relabelled = || flat().reindex_ports(&[(lorentz(k), lorentz(i))]).unwrap();
        let lib = DummyLibrary::<Tensor, DummyKey>::new();
        let functions = ErroringLibrary::<DummyKey>::new();

        let mut unambiguous = flat();
        unambiguous
            .execute::<Sequential, MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                &lib, &functions,
            )
            .unwrap();

        let outcomes = [
            (
                "MinResultRank",
                relabelled()
                    .execute::<Sequential, MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    ),
            ),
            (
                "MinIntermediateCost",
                relabelled()
                    .execute::<Sequential, MinIntermediateCost, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    ),
            ),
            (
                "MinDagWork",
                relabelled().execute::<Sequential, MinDagWork, DummyLibraryTensor<Tensor>, _, _>(
                    &lib, &functions,
                ),
            ),
            (
                "SmallestDegree",
                relabelled()
                    .execute::<Sequential, SmallestDegree, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    ),
            ),
            (
                "MaxDegreeByTensor",
                relabelled()
                    .execute::<Sequential, MaxDegreeByTensor, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    ),
            ),
        ];
        for (name, outcome) in outcomes {
            let Err(error) = outcome else {
                panic!("{name} contracted an operand that repeats `i+`");
            };
            assert!(
                error.to_string().contains("did not collapse to one leaf"),
                "{name}: unexpected error {error}"
            );
        }

        for (name, outcome) in [
            (
                "factorized MinResultRank",
                relabelled()
                    .execute_factorized::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    )
                    .map(|_| ()),
            ),
            (
                "factorized MinIntermediateCost",
                relabelled()
                    .execute_factorized::<MinIntermediateCost, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    )
                    .map(|_| ()),
            ),
            (
                "factorized MinDagWork",
                relabelled()
                    .execute_factorized::<MinDagWork, DummyLibraryTensor<Tensor>, _, _>(
                        &lib, &functions,
                    )
                    .map(|_| ()),
            ),
        ] {
            assert!(
                outcome.is_err(),
                "{name} contracted an operand that repeats `i+`"
            );
        }
    }
}

/// Recording and replaying [`ExecutionPlan`]s.
///
/// [`ExecutionPlan`]: crate::network::ExecutionPlan
mod execution_plan {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use crate::network::graph::{NetworkGraph, NetworkOperation};
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor};
    use crate::network::store::NetworkStore;
    use crate::network::{
        ContractionStrategy, ExecutionPlan, ExecutionResult, Incremental, MinIntermediateCost,
        MinResultRank, Network, NetworkLeaf, NetworkNode, NetworkOp, OperandId, ProductContraction,
        ProductPairs, Sequential, SmallestDegree, TensorNetworkError,
    };
    use crate::structure::OrderedStructure;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;

    type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    type Store = NetworkStore<Tensor, f64>;
    type Net = Network<Store, DummyKey, DummyKey>;
    type LibTensor = DummyLibraryTensor<Tensor>;
    type Lib = DummyLibrary<Tensor, DummyKey>;
    type FnLib = ErroringLibrary<DummyKey>;

    /// A dense tensor over two-dimensional Euclidean slots labelled `slots`.
    fn tensor(slots: &[usize], data: &[f64]) -> Net {
        let slots = slots
            .iter()
            .map(|&id| Euclidean {}.new_slot(2, id))
            .collect();
        let structure = OrderedStructure::new(slots).into_canonical();
        Net::from_tensor(DenseTensor::from_storage_data(data.to_vec(), structure).unwrap())
    }

    fn scalar_result(network: &Net) -> f64 {
        match network.result_scalar().unwrap() {
            ExecutionResult::One => 1.0,
            ExecutionResult::Zero => 0.0,
            ExecutionResult::Val(value) => *value,
        }
    }

    /// Products with scalars, a lazy sum of closed products, a negation, a
    /// power and nested sums, with the same graph whatever `data`.
    fn operations_network(data: &[[f64; 4]; 3]) -> Net {
        let [a, b, c] = data;
        let matrix = tensor(&[1, 2], a);
        let v = tensor(&[2], &b[..2]);
        let u = tensor(&[1], &b[2..]);
        let w = tensor(&[1], &c[..2]);
        let x = tensor(&[3], &c[2..]);
        let open = (-(matrix * v.clone()) + u.clone()) * w.clone() * x.clone().pow(2);
        let closed = (u * w + v.clone() * v) * Net::from_scalar(3.0) * x.clone() * x;
        open + closed + Net::from_scalar(0.5)
    }

    fn execute_fresh<C>(mut network: Net) -> f64
    where
        C: ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex>,
    {
        network
            .execute::<Sequential, C, LibTensor, Lib, FnLib>(&Lib::new(), &FnLib::new())
            .unwrap();
        scalar_result(&network)
    }

    fn record<C>(mut network: Net) -> (ExecutionPlan<DummyKey>, f64)
    where
        C: ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex>,
    {
        let plan = network
            .execute_recorded::<C, LibTensor, Lib, FnLib>(&Lib::new(), &FnLib::new())
            .unwrap();
        (plan, scalar_result(&network))
    }

    fn replay<C>(plan: &ExecutionPlan<DummyKey>, mut network: Net) -> f64
    where
        C: ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex>,
    {
        network
            .execute_with_plan::<C, LibTensor, Lib, FnLib>(plan, &Lib::new(), &FnLib::new())
            .unwrap();
        scalar_result(&network)
    }

    fn replays_like_fresh_execution<C>()
    where
        C: ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex>,
    {
        let recorded_data = [
            [1.0, 2.0, 3.0, 4.0],
            [1.0, -1.0, 2.0, 1.0],
            [1.0, 3.0, 1.0, 2.0],
        ];
        // Zero entries change which pairs a sparsity-aware strategy prefers.
        let other_data = [
            [0.0, 5.0, 0.0, 0.0],
            [0.0, 2.0, -1.0, 0.0],
            [2.0, -1.0, 0.0, 3.0],
        ];
        let (plan, recorded) = record::<C>(operations_network(&recorded_data));
        assert_eq!(
            recorded,
            execute_fresh::<C>(operations_network(&recorded_data))
        );
        assert!(
            plan.batches
                .iter()
                .flatten()
                .any(|planned| !planned.pairs.as_slice().is_empty())
        );
        assert_eq!(
            replay::<C>(&plan, operations_network(&recorded_data)),
            recorded
        );
        assert_eq!(
            replay::<C>(&plan, operations_network(&other_data)),
            execute_fresh::<C>(operations_network(&other_data))
        );
    }

    #[test]
    fn replay_matches_fresh_execution_of_every_operation() {
        replays_like_fresh_execution::<MinResultRank>();
        replays_like_fresh_execution::<MinIntermediateCost>();
        replays_like_fresh_execution::<SmallestDegree>();
    }

    #[test]
    fn replayed_absorption_skips_combined_pairs_and_falls_back_to_the_strategy() {
        let network = |scale: f64| {
            Net::from_scalar(2.0)
                * tensor(&[1], &[1.0, scale])
                * Net::from_scalar(scale)
                * tensor(&[1, 2], &[1.0, 2.0, 3.0, 4.0])
                * tensor(&[2, 3], &[0.0, 1.0, scale, 2.0])
                * tensor(&[3], &[3.0, -1.0])
        };
        let (mut plan, _) = record::<MinResultRank>(network(2.0));
        let mut template = network(2.0);
        template.merge_ops();
        let product = plan
            .batches
            .iter_mut()
            .flatten()
            .find(|planned| matches!(planned.operation.op(), NetworkOp::Product))
            .unwrap();
        let (scalars, tensors): (Vec<_>, Vec<_>) = product
            .operation
            .children()
            .iter()
            .zip(0..)
            .map(|(child, id)| (*child, OperandId(id)))
            .partition(|(child, _)| {
                matches!(
                    template.graph.graph[*child],
                    NetworkNode::Leaf(NetworkLeaf::Scalar(_))
                )
            });
        assert_eq!((scalars.len(), tensors.len()), (2, 4));
        // Absorbing scalars combines both scalar operands before the first
        // pair, which is then skipped. A scalar never pairs, so replay stops
        // at the second pair and the strategy contracts the tensors.
        product.pairs.0 = vec![[scalars[0].1, scalars[1].1], [scalars[0].1, tensors[0].1]];
        let product_op = product.operation.clone();
        let product_pairs = product.pairs.clone();
        for scale in [2.0, 0.0, -3.0] {
            assert_eq!(
                replay::<MinResultRank>(&plan, network(scale)),
                execute_fresh::<MinResultRank>(network(scale))
            );
        }

        // Recording while replaying a diverged pair log produces a dense,
        // directly replayable pair log for the product.
        let mut diverged_net = network(2.0);
        diverged_net.merge_ops();
        let mut dense_log = ProductPairs::default();
        let first_leaf = <MinResultRank as ContractionStrategy<
            Store,
            Lib,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >>::contract(
            &mut diverged_net.store,
            &diverged_net.graph,
            &product_op,
            &Lib::new(),
            Some(&product_pairs),
            Some(&mut dense_log),
        )
        .unwrap();
        assert!(!dense_log.as_slice().is_empty());
        let mut replayed_net = network(2.0);
        replayed_net.merge_ops();
        let mut second_log = ProductPairs::default();
        let second_leaf = <MinResultRank as ContractionStrategy<
            Store,
            Lib,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >>::contract(
            &mut replayed_net.store,
            &replayed_net.graph,
            &product_op,
            &Lib::new(),
            Some(&dense_log),
            Some(&mut second_log),
        )
        .unwrap();
        assert_eq!(second_log, dense_log);
        assert_eq!(
            matches!(first_leaf, NetworkLeaf::Scalar(_)),
            matches!(second_leaf, NetworkLeaf::Scalar(_))
        );
    }

    static FALLBACK_SCORES: AtomicUsize = AtomicUsize::new(0);

    struct CountingMinResultRank;

    impl ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex> for CountingMinResultRank {
        fn contract(
            executor: &mut Store,
            graph: &NetworkGraph<DummyKey, DummyKey, AbstractIndex>,
            operation: &NetworkOperation<DummyKey>,
            lib: &Lib,
            replay: Option<&ProductPairs>,
            record: Option<&mut ProductPairs>,
        ) -> Result<NetworkLeaf<DummyKey, AbstractIndex>, TensorNetworkError<DummyKey, DummyKey>>
        {
            let mut product = ProductContraction::from_operation(graph, operation)?
                .with_pair_logging(record.is_some());
            if let Some(replay) = replay {
                product.replay::<LibTensor, Tensor, Lib, f64, (), DummyKey, Store>(
                    replay, executor, graph, lib,
                )?;
            }
            product.contract_scalars::<LibTensor, Tensor, Lib, f64, DummyKey, Store>(
                executor, graph, lib,
            )?;
            while product.contract_one_by_result_rank::<
                LibTensor,
                Tensor,
                Lib,
                f64,
                (),
                DummyKey,
                Store,
                MinResultRank,
            >(executor, graph, lib)?
            {
                FALLBACK_SCORES.fetch_add(1, Ordering::Relaxed);
                product.contract_scalars::<LibTensor, Tensor, Lib, f64, DummyKey, Store>(
                    executor, graph, lib,
                )?;
            }
            while product.contract_one_exterior_by_result_rank::<
                LibTensor,
                Tensor,
                Lib,
                f64,
                (),
                DummyKey,
                Store,
                MinResultRank,
            >(executor, graph, lib)?
            {
                FALLBACK_SCORES.fetch_add(1, Ordering::Relaxed);
                product.contract_scalars::<LibTensor, Tensor, Lib, f64, DummyKey, Store>(
                    executor, graph, lib,
                )?;
            }
            if let Some(record) = record {
                *record = product.pairs().cloned().unwrap_or_default();
            }
            product.finish::<LibTensor, Tensor, Lib, f64, DummyKey, Store>(executor, graph, lib)
        }
    }

    #[test]
    fn replay_bypasses_pair_selection_and_handles_self_loops_and_scaled_sums() {
        let network = |a: f64, b: f64| {
            let trace = tensor(&[1, 1], &[a, 2.0, 3.0, b]);
            let scaled_rank0_sum =
                Net::from_scalar(2.0) * tensor(&[5], &[1.0, a]) * tensor(&[5], &[b, 1.0])
                    + Net::from_scalar(3.0) * tensor(&[6], &[a, 1.0]) * tensor(&[6], &[1.0, b]);
            trace
                * scaled_rank0_sum
                * tensor(&[2], &[1.0, a])
                * tensor(&[2, 3], &[1.0, b, 2.0, 1.0])
                * tensor(&[3, 4], &[a, 1.0, 1.0, b])
                * tensor(&[4], &[2.0, -1.0])
        };
        FALLBACK_SCORES.store(0, Ordering::Relaxed);
        let (plan, recorded) = record::<CountingMinResultRank>(network(2.0, 3.0));
        assert!(FALLBACK_SCORES.load(Ordering::Relaxed) > 0);
        assert_eq!(recorded, execute_fresh::<MinResultRank>(network(2.0, 3.0)));

        FALLBACK_SCORES.store(0, Ordering::Relaxed);
        let replayed = replay::<CountingMinResultRank>(&plan, network(5.0, -2.0));
        assert_eq!(
            FALLBACK_SCORES.load(Ordering::Relaxed),
            0,
            "replay must bypass pair selection when recorded pairs remain available"
        );
        assert_eq!(replayed, execute_fresh::<MinResultRank>(network(5.0, -2.0)));
    }

    #[test]
    fn replay_rejects_plans_of_other_networks_and_partial_strategies() {
        let network = || tensor(&[1], &[1.0, 2.0]) * tensor(&[1], &[3.0, 4.0]);
        let (plan, _) = record::<MinResultRank>(network());
        for mut other in [
            // Structurally different slot connectivity: A[i] B[i] vs A[i] B[j].
            tensor(&[1], &[1.0, 2.0]) * tensor(&[2], &[3.0, 4.0]),
            -tensor(&[1], &[1.0, 2.0]) * tensor(&[1], &[3.0, 4.0]),
            network() * tensor(&[2], &[1.0, 1.0]) * tensor(&[2], &[1.0, 1.0]),
            (network() + Net::from_scalar(1.0)) * Net::from_scalar(2.0),
        ] {
            let error = other
                .execute_with_plan::<MinResultRank, LibTensor, Lib, FnLib>(
                    &plan,
                    &Lib::new(),
                    &FnLib::new(),
                )
                .unwrap_err();
            assert!(
                matches!(error, TensorNetworkError::ExecutionPlanMismatch),
                "{error}"
            );
        }
        // Empty plan (0 operations) must still reject a structurally different leaf.
        let mut single_vec = tensor(&[1], &[1.0, 2.0]);
        let empty_plan = single_vec
            .execute_recorded::<MinResultRank, LibTensor, Lib, FnLib>(&Lib::new(), &FnLib::new())
            .unwrap();
        assert_eq!(empty_plan.operation_count(), 0);
        let mut single_mat = tensor(&[1, 2], &[1.0, 2.0, 3.0, 4.0]);
        assert!(matches!(
            single_mat.execute_with_plan::<MinResultRank, LibTensor, Lib, FnLib>(
                &empty_plan,
                &Lib::new(),
                &FnLib::new(),
            ),
            Err(TensorNetworkError::ExecutionPlanMismatch)
        ));
        assert!(matches!(
            network().execute_recorded::<Incremental<SmallestDegree, 1>, LibTensor, Lib, FnLib>(
                &Lib::new(),
                &FnLib::new()
            ),
            Err(TensorNetworkError::UnsupportedPlanStrategy)
        ));
        assert!(matches!(
            network().execute_with_plan::<Incremental<SmallestDegree, 1>, LibTensor, Lib, FnLib>(
                &plan,
                &Lib::new(),
                &FnLib::new()
            ),
            Err(TensorNetworkError::UnsupportedPlanStrategy)
        ));
    }

    /// Library leaves, a function and symbolic entries whose common factors
    /// make a contraction return a scaled tensor for some values only.
    #[cfg(feature = "symbolica")]
    mod symbolic {
        use symbolica::atom::{Atom, AtomCore, Symbol};
        use symbolica::{parse, symbol};

        use crate::network::library::function_lib::{INBUILTS, Panic, SymbolLib};
        use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
        use crate::network::parsing::ShadowedStructure;
        use crate::network::store::NetworkStore;
        use crate::network::{
            ContractionStrategy, ExecutionPlan, ExecutionResult, MinIntermediateCost,
            MinResultRank, Network, Sequential,
        };
        use crate::structure::abstract_index::AbstractIndex;
        use crate::structure::representation::{Euclidean, RepName};
        use crate::structure::{Canonicalized, TensorStructure};
        use crate::tensors::data::StorageTensor;
        use crate::tensors::parametric::ParamTensor;

        type Tensor = ParamTensor<ShadowedStructure<AbstractIndex>>;
        type Store = NetworkStore<Tensor, Atom>;
        type Key = ExplicitKey<AbstractIndex>;
        type Net = Network<Store, Key, Symbol>;
        type LibTensor = ParamTensor<Key>;
        type Lib = TensorLibrary<LibTensor, AbstractIndex>;
        type FnLib = SymbolLib<Tensor, Panic>;

        const NAMES: [(&str, usize); 5] = [
            ("execution_plan_matrix", 2),
            ("execution_plan_v", 1),
            ("execution_plan_u", 1),
            ("execution_plan_w", 1),
            ("execution_plan_x", 1),
        ];

        fn key(name: &str, rank: usize) -> Canonicalized<Key> {
            ExplicitKey::from_iter(
                vec![Euclidean {}.new_rep(2).to_lib(); rank],
                symbol!(name),
                None,
            )
        }

        fn functions() -> FnLib {
            let mut functions = Panic::new_lib();
            functions.insert(INBUILTS.conj, |tensor: Tensor| {
                tensor.map_data_self(|value| value.conj())
            });
            functions
        }

        /// The tensors of [`NAMES`] with `entries`, listed in row-major order.
        /// Zero entries are left out of their sparse storage.
        fn library(entries: [&[&str]; 5]) -> Lib {
            let mut library = Lib::new();
            for ((name, rank), entries) in NAMES.into_iter().zip(entries) {
                let data = entries
                    .iter()
                    .enumerate()
                    .filter(|(_, entry)| **entry != "0")
                    .map(|(position, entry)| {
                        let indices = if rank == 2 {
                            vec![position / 2, position % 2]
                        } else {
                            vec![position]
                        };
                        (indices, parse!(entry))
                    });
                library
                    .insert_explicit_sparse(key(name, rank), data, Atom::Zero)
                    .unwrap();
            }
            library
        }

        fn leaf(index: usize, slots: &[usize]) -> Net {
            let (name, rank) = NAMES[index];
            let key = key(name, rank);
            let slots = slots
                .iter()
                .map(|slot| AbstractIndex::from(*slot))
                .collect::<Vec<_>>();
            let structure = key
                .canonical()
                .clone()
                .reindex_storage(&slots)
                .unwrap()
                .apply();
            Net::library_tensor(&structure, key)
        }

        fn network() -> Net {
            let [matrix, v, u, w, x] = [
                leaf(0, &[1, 2]),
                leaf(1, &[2]),
                leaf(2, &[1]),
                leaf(3, &[1]),
                leaf(4, &[3]),
            ];
            let open = (-(matrix * v.clone()) + u.clone().fun(INBUILTS.conj))
                * w.clone()
                * x.clone().pow(2);
            let closed = (u * w + v.clone() * v) * Net::from_scalar(parse!("c")) * x.clone() * x;
            open + closed + Net::from_scalar(parse!("d"))
        }

        fn scalar_result(network: &Net) -> Atom {
            match network.result_scalar().unwrap() {
                ExecutionResult::One => Atom::num(1),
                ExecutionResult::Zero => Atom::Zero,
                ExecutionResult::Val(value) => value.into_owned(),
            }
        }

        fn execute_fresh<C>(library: &Lib) -> Atom
        where
            C: ContractionStrategy<Store, Lib, Key, Symbol, AbstractIndex>,
        {
            let mut network = network();
            network
                .execute::<Sequential, C, LibTensor, Lib, FnLib>(library, &functions())
                .unwrap();
            scalar_result(&network)
        }

        fn replay<C>(plan: &ExecutionPlan<Symbol>, library: &Lib) -> Atom
        where
            C: ContractionStrategy<Store, Lib, Key, Symbol, AbstractIndex>,
        {
            let mut network = network();
            network
                .execute_with_plan::<C, LibTensor, Lib, FnLib>(plan, library, &functions())
                .unwrap();
            scalar_result(&network)
        }

        fn replays_like_fresh_execution<C>()
        where
            C: ContractionStrategy<Store, Lib, Key, Symbol, AbstractIndex>,
        {
            // Common factors of the entries split from a contraction scale its
            // result, which depends on the values and not on the graph.
            let factored = library([
                &["2*a", "4*a", "6*a", "2*a"],
                &["b", "-b"],
                &["1+e", "3"],
                &["a", "2*a"],
                &["1", "2"],
            ]);
            let numeric = library([
                &["1", "0", "3", "-2"],
                &["0", "5"],
                &["2", "0"],
                &["7", "1"],
                &["0", "3"],
            ]);
            let mut recorded = network();
            let plan = recorded
                .execute_recorded::<C, LibTensor, Lib, FnLib>(&factored, &functions())
                .unwrap();
            let recorded = scalar_result(&recorded);
            assert_eq!(recorded, execute_fresh::<C>(&factored));
            assert_eq!(replay::<C>(&plan, &factored), recorded);
            for library in [&factored, &numeric] {
                let difference = replay::<C>(&plan, library) - execute_fresh::<C>(library);
                assert!(difference.expand().is_zero(), "{difference}");
            }
        }

        #[test]
        fn replay_matches_fresh_execution_with_library_leaves_and_functions() {
            replays_like_fresh_execution::<MinResultRank>();
            replays_like_fresh_execution::<MinIntermediateCost>();
        }
    }
}

/// Contractions of residues modulo a prime agree with those of the expressions they come from.
#[cfg(feature = "symbolica")]
mod modular_network {
    use std::sync::OnceLock;

    use num_traits::One;
    use symbolica::atom::{Atom, AtomCore, Symbol};
    use symbolica::{parse, symbol};

    use crate::algebra::complex::Complex;
    use crate::algebra::prime_field::Mersenne61;
    use crate::network::library::function_lib::{INBUILTS, Panic, SymbolLib};
    use crate::network::library::symbolic::{ExplicitKey, MapExplicitError, TensorLibrary};
    use crate::network::parsing::{ParseSettings, ShadowedStructure, StrictTensorFilter};
    use crate::network::store::{NetworkStore, TensorScalarStoreMapping};
    use crate::network::tags::SPENSO_TAG;
    use crate::network::{MinIntermediateCost, MinResultRank, Network, Sequential};
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{
        Euclidean, LibraryRep, Minkowski, RepName, Representation,
    };
    use crate::tensors::data::{DataTensor, DenseTensor, StorageTensor};
    use crate::tensors::parametric::ParamTensor;

    type Residue = Complex<Mersenne61>;
    type Key = ExplicitKey<AbstractIndex>;
    type Structure = ShadowedStructure<AbstractIndex>;
    type AtomTensor = ParamTensor<Structure>;
    type AtomLibrary = TensorLibrary<ParamTensor<Key>, AbstractIndex>;
    type AtomNetwork = Network<NetworkStore<AtomTensor, Atom>, Key, Symbol>;
    type ResidueTensor = DataTensor<Residue, Structure>;
    type ResidueLibrary = TensorLibrary<DataTensor<Residue, Key>, AbstractIndex>;
    type ResidueNetwork = Network<NetworkStore<ResidueTensor, Residue>, Key, Symbol>;
    type Contraction = MinResultRank;

    fn complex(re: i64, im: i64) -> Atom {
        Atom::num(re) + Atom::i() * im
    }

    /// The Weyl representation of the Dirac matrices and some vectors, of which `e` is complex.
    fn library() -> AtomLibrary {
        let mut library = AtomLibrary::new();
        library.update_ids();
        let spinor: Representation<LibraryRep> = Euclidean {}.new_rep(4).cast();
        let vector: Representation<LibraryRep> = Minkowski {}.new_rep(4).cast();
        let gamma = [
            (0, 2, 0, 1, 0),
            (1, 3, 0, 1, 0),
            (2, 0, 0, 1, 0),
            (3, 1, 0, 1, 0),
            (0, 3, 1, 1, 0),
            (1, 2, 1, 1, 0),
            (2, 1, 1, -1, 0),
            (3, 0, 1, -1, 0),
            (0, 3, 2, 0, -1),
            (1, 2, 2, 0, 1),
            (2, 1, 2, 0, 1),
            (3, 0, 2, 0, -1),
            (0, 2, 3, 1, 0),
            (1, 3, 3, -1, 0),
            (2, 0, 3, -1, 0),
            (3, 1, 3, 1, 0),
        ]
        .map(|(row, column, index, re, im)| (vec![row, column, index], complex(re, im)));
        let gamma5 = [-1, -1, 1, 1]
            .into_iter()
            .enumerate()
            .map(|(index, sign)| (vec![index, index], Atom::num(sign)));
        library
            .insert_explicit_sparse(
                Key::from_iter(
                    [spinor, spinor, vector],
                    symbol!("modular_network_gamma"),
                    None,
                ),
                gamma,
                Atom::Zero,
            )
            .unwrap();
        library
            .insert_explicit_sparse(
                Key::from_iter([spinor, spinor], symbol!("modular_network_gamma5"), None),
                gamma5,
                Atom::Zero,
            )
            .unwrap();
        for (name, components) in [
            ("p", [(3, 0), (0, 0), (0, 0), (0, 0)]),
            ("q", [(2, 0), (5, 0), (-1, 0), (7, 0)]),
            ("r", [(1, 0), (-4, 0), (6, 0), (2, 0)]),
            ("e", [(2, 1), (-3, 5), (1, -2), (4, 3)]),
        ] {
            library
                .insert_explicit_dense(
                    Key::from_iter([vector], symbol!(format!("modular_network_{name}")), None),
                    components.map(|(re, im)| complex(re, im)).to_vec(),
                )
                .unwrap();
        }
        library
    }

    fn parsed(expression: &Atom, library: &AtomLibrary) -> AtomNetwork {
        let settings = ParseSettings {
            strict_tensor_filter: StrictTensorFilter::ContainsReps,
            ..Default::default()
        };
        AtomNetwork::try_from_view(expression.as_view(), library, &settings).unwrap()
    }

    /// A chiral trace of four slashed vectors with a conjugated polarization, a mass term and a
    /// propagator, whose denominator only vanishes after its momentum is contracted.
    fn network(library: &AtomLibrary) -> AtomNetwork {
        let expression = parse!(
            "(2^(1/2)*modular_network_gamma5(euc(4,0),euc(4,1)) + x*g(euc(4,0),euc(4,1)))
            *modular_network_gamma(euc(4,1),euc(4,2),mink(4,1))*modular_network_p(mink(4,1))
            *modular_network_gamma(euc(4,2),euc(4,3),mink(4,2))*modular_network_q(mink(4,2))
            *modular_network_gamma(euc(4,3),euc(4,4),mink(4,3))*modular_network_r(mink(4,3))
            *modular_network_gamma(euc(4,4),euc(4,0),mink(4,4))
            *spenso::conj(modular_network_e(mink(4,4)))
            *(modular_network_p(mink(4,5))*modular_network_p(mink(4,5)) - x^2)^(-1)"
        );
        parsed(&expression, library)
    }

    fn at(network: &AtomNetwork, x: u64) -> ResidueNetwork {
        network
            .map_ref_result(
                |scalar| reduce(scalar, x),
                |tensor| tensor.map_data_ref_result(|entry| reduce(entry, x)),
            )
            .unwrap()
    }

    fn residues(library: &AtomLibrary) -> ResidueLibrary {
        let mut residues = library
            .try_map_explicit(|tensor| tensor.map_data_ref_result(|entry| reduce(entry, 0)))
            .unwrap();
        residues.update_ids();
        residues
    }

    fn reduce(value: &Atom, x: u64) -> Result<Residue, &'static str> {
        Residue::reduce_atom(value.as_view(), &|symbol| {
            (symbol == symbol!("x")).then(|| Mersenne61::new(x))
        })
        .ok_or("no residue")
    }

    #[test]
    fn residues_contract_as_expressions_do() {
        let library = library();
        let network = network(&library);

        let mut functions = Panic::new_lib();
        functions.insert(INBUILTS.conj, |tensor: AtomTensor| {
            tensor.map_data_self(|value| value.conj())
        });
        let mut exact = network.clone();
        exact
            .execute::<Sequential, MinIntermediateCost, _, _, _>(&library, &functions)
            .unwrap();
        let exact: Atom = exact.result_scalar().unwrap().into();
        assert!(exact.contains_symbol(symbol!("x")));

        let mut functions = SymbolLib::<ResidueTensor, Panic, Residue>::new(Panic);
        functions.insert(INBUILTS.conj, |tensor| {
            tensor.map_data_self(|value| value.conj())
        });
        functions.insert_scalar(INBUILTS.conj, |value| value.conj());
        let residues = residues(&library);

        let plan = OnceLock::new();
        for x in [5, 7, 1 << 60] {
            let expected = reduce(&exact, x).unwrap();
            assert_ne!(expected, Residue::default());
            assert_ne!(expected, expected.conj());

            let mut fresh = at(&network, x);
            fresh
                .execute::<Sequential, Contraction, _, _, _>(&residues, &functions)
                .unwrap();
            assert_eq!(Residue::from(fresh.result_scalar().unwrap()), expected);

            // The first value records the plan that the others replay.
            let mut recorded = at(&network, x);
            let own_plan = recorded
                .execute_recorded::<Contraction, _, _, _>(&residues, &functions)
                .unwrap();
            assert_eq!(Residue::from(recorded.result_scalar().unwrap()), expected);
            let plan = plan.get_or_init(|| own_plan);
            let mut replayed = at(&network, x);
            replayed
                .execute_with_plan::<Contraction, _, _, _>(plan, &residues, &functions)
                .unwrap();
            assert_eq!(Residue::from(replayed.result_scalar().unwrap()), expected);
            assert!(replayed.iter_scalars().all(Residue::is_defined));
        }

        let shared = OnceLock::new();
        for x in [5, 7] {
            let mut planned = at(&network, x);
            planned
                .execute_planned::<Contraction, _, _, _>(&shared, &residues, &functions)
                .unwrap();
            assert!(shared.get().is_some_and(|plan| plan.operation_count() > 0));
            assert_eq!(
                Residue::from(planned.result_scalar().unwrap()),
                reduce(&exact, x).unwrap()
            );
        }

        // At `x^2 = p^2` the propagator divides by zero, which its scalar records.
        let mut pole = at(&network, 3);
        pole.execute::<Sequential, Contraction, _, _, _>(&residues, &functions)
            .unwrap();
        assert!(!pole.iter_scalars().all(Residue::is_defined));
        assert!(!Residue::from(pole.result_scalar().unwrap()).is_defined());
    }

    #[test]
    fn scalars_record_divisions_by_zero_that_sparse_tensors_drop() {
        // This is -4/(3 + x), but at 3 the entries of the difference cancel and its contraction
        // drops them before they meet the undefined propagator. The result is then a defined but
        // wrong zero, and only the scalars show the division.
        let library = library();
        let network = parsed(
            &parse!(
                "((x*modular_network_gamma5(euc(4,0),euc(4,1))
                - 3*modular_network_gamma5(euc(4,0),euc(4,1)))
                *modular_network_gamma5(euc(4,1),euc(4,2))
                *(modular_network_p(mink(4,5))*modular_network_p(mink(4,5)) - x^2)^(-1)
                + modular_network_gamma5(euc(4,0),euc(4,2)))
                *modular_network_gamma5(euc(4,2),euc(4,3))
                *modular_network_gamma5(euc(4,3),euc(4,0))"
            ),
            &library,
        );
        let functions = SymbolLib::<ResidueTensor, Panic, Residue>::new(Panic);
        let residues = residues(&library);
        let expected = reduce(&parse!("-4/(3 + x)"), 5).unwrap();
        for (x, defined, expected) in [(5, true, expected), (3, false, Residue::default())] {
            let mut network = at(&network, x);
            network
                .execute::<Sequential, Contraction, _, _, _>(&residues, &functions)
                .unwrap();
            assert_eq!(network.iter_scalars().all(Residue::is_defined), defined);
            assert_eq!(Residue::from(network.result_scalar().unwrap()), expected);
        }
    }

    #[test]
    fn numeric_broadcast_changing_zero_densifies_sparse_tensors() {
        let mut library = AtomLibrary::new();
        library.update_ids();
        let vec2: Representation<LibraryRep> = Euclidean {}.new_rep(2).cast();
        library
            .insert_explicit_sparse(
                Key::from_iter([vec2], symbol!("sparse_vec_a"), None),
                [(vec![0], Atom::num(2))],
                Atom::Zero,
            )
            .unwrap();
        library
            .insert_explicit_dense(
                Key::from_iter([vec2], symbol!("dense_vec_b"), None),
                vec![Atom::num(1), Atom::num(1)],
            )
            .unwrap();
        let residues = residues(&library);

        let shift_one = symbol!("shift_one_broadcast", tag = SPENSO_TAG.broadcast);
        let expression =
            parse!("shift_one_broadcast(sparse_vec_a(euc(2,0)))*dense_vec_b(euc(2,0))");
        let mut network = at(&parsed(&expression, &library), 0);

        let mut functions = SymbolLib::<ResidueTensor, Panic, Residue>::new(Panic);
        functions.insert(shift_one, |tensor| {
            tensor.map_data_self(|value| value + Residue::one())
        });
        network
            .execute::<Sequential, Contraction, _, _, _>(&residues, &functions)
            .unwrap();
        assert_eq!(
            Residue::from(network.result_scalar().unwrap()),
            Residue::new_re(Mersenne61::new(4))
        );
    }

    #[test]
    fn try_map_explicit_rejects_structure_mismatch() {
        let mut library = AtomLibrary::new();
        let vec2: Representation<LibraryRep> = Euclidean {}.new_rep(2).cast();
        let vec3: Representation<LibraryRep> = Euclidean {}.new_rep(3).cast();
        let expected_key = Key::from_iter([vec2], symbol!("expected_vec"), None);
        let wrong_key = Key::from_iter([vec3], symbol!("wrong_vec"), None);
        library
            .insert_explicit_dense(expected_key.clone(), vec![Atom::num(1), Atom::num(2)])
            .unwrap();
        let wrong_tensor = DataTensor::Dense(DenseTensor::fill(
            wrong_key.canonical().clone(),
            Residue::one(),
        ));
        let error = library
            .try_map_explicit(|_| Ok::<_, ()>(wrong_tensor.clone()))
            .err()
            .unwrap();
        assert_eq!(
            error,
            MapExplicitError::StructureMismatch {
                expected: Box::new(expected_key.canonical().clone()),
                actual: Box::new(wrong_key.canonical().clone()),
            }
        );
    }

    #[test]
    fn missing_functions_of_residues_are_errors() {
        let functions = SymbolLib::<ResidueTensor, Panic, Residue>::new(Panic);
        let library = library();
        assert!(
            at(&network(&library), 5)
                .execute::<Sequential, Contraction, _, _, _>(&residues(&library), &functions)
                .is_err()
        );
    }
}
