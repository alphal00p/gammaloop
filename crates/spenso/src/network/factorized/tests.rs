use super::*;

use std::borrow::Cow;
use std::fs;
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::{Coefficient, CoefficientView};
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::{function, parse, symbol};

use crate::network::graph::{NMul, ScalarRef};
use crate::network::library::panicing::ErroringLibrary;
use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
use crate::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor, FunctionLibraryError};
use crate::network::parsing::ShadowedStructure;
use crate::network::store::NetworkStore;
use crate::network::{
    Incremental, MinDagWork, MinIntermediateCost, MinResultRank, SmallestDegree, TensorNetworkError,
};
use crate::structure::abstract_index::AbstractIndex;
use crate::structure::concrete_index::FlatIndex;
use crate::structure::representation::{Euclidean, LibraryRep, Lorentz, Minkowski, RepName};
use crate::structure::{MergeInfo, OrderedStructure};
use crate::tensors::complex::RealOrComplexTensor;
use crate::tensors::data::{DataTensor, DenseTensor, SparseTensor};
use crate::tensors::parametric::{ParamOrConcrete, ParamTensor};

type Tensor = ParamTensor<OrderedStructure<LibraryRep>>;
type Store = NetworkStore<Tensor, Atom>;
type Net = Network<Store, DummyKey, DummyKey>;
type Lib = DummyLibrary<Tensor, DummyKey>;
type Factorized = FactorizedResult<Tensor, Atom, AbstractIndex>;
type LibraryValue = ParamTensor<ExplicitKey<AbstractIndex>>;
type LibraryTensorType = ParamTensor<ShadowedStructure<AbstractIndex>>;
type LibraryNet =
    Network<NetworkStore<LibraryTensorType, Atom>, ExplicitKey<AbstractIndex>, DummyKey>;
type Numeric = DenseTensor<f64, OrderedStructure<LibraryRep>>;
type NumericNet = Network<NetworkStore<Numeric, f64>, DummyKey, DummyKey>;
type NumericFactorized = FactorizedResult<Numeric, f64, AbstractIndex>;

fn euc(dim: usize, index: usize) -> LibrarySlot<AbstractIndex> {
    Euclidean {}
        .new_slot::<AbstractIndex, _, _>(dim, index)
        .to_lib()
}

fn mink(dim: usize, index: usize) -> LibrarySlot<AbstractIndex> {
    Minkowski {}
        .new_slot::<AbstractIndex, _, _>(dim, index)
        .to_lib()
}

/// A symbolic entry `name(i) + x * name(i + 1)`, distinct for every tensor.
fn entry(name: &str) -> impl Fn(usize) -> Atom + '_ {
    move |index| {
        let tensor = symbol!(name);
        function!(tensor, index as i64) + parse!("x") * function!(tensor, index as i64 + 1)
    }
}

fn dense_tensor(slots: &[LibrarySlot<AbstractIndex>], entry: impl Fn(usize) -> Atom) -> Tensor {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    let size = structure.size().unwrap();
    ParamTensor::composite(DataTensor::Dense(DenseTensor {
        data: (0..size).map(entry).collect(),
        structure,
    }))
}

/// A sparse tensor storing `entry(i)` at every third flat position.
fn sparse_tensor(slots: &[LibrarySlot<AbstractIndex>], entry: impl Fn(usize) -> Atom) -> Tensor {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    let size = structure.size().unwrap();
    let mut sparse = SparseTensor::empty(structure, Atom::Zero);
    for index in (0..size).step_by(3) {
        sparse.elements.insert(FlatIndex::from(index), entry(index));
    }
    ParamTensor::composite(DataTensor::Sparse(sparse))
}

fn dense(slots: &[LibrarySlot<AbstractIndex>], name: &str) -> Net {
    Net::from_tensor(dense_tensor(slots, entry(name)))
}

fn sparse(slots: &[LibrarySlot<AbstractIndex>], name: &str) -> Net {
    Net::from_tensor(sparse_tensor(slots, entry(name)))
}

fn scalar(value: &str) -> Net {
    Net::from_scalar(parse!(value))
}

/// A single lazy-sum leaf whose dense terms have the given entries.
fn lazy_sum(slots: &[LibrarySlot<AbstractIndex>], terms: &[&[Atom]]) -> Net {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    let mut store = Store::default();
    let indices = terms
        .iter()
        .map(|data| {
            store.add_tensor(ParamTensor::composite(DataTensor::Dense(DenseTensor {
                data: data.to_vec(),
                structure: structure.clone(),
            })))
        })
        .collect::<Vec<_>>();
    let graph = NetworkGraph::tensor(
        store.get_tensor(indices[0]),
        NetworkLeaf::TensorSum(indices),
    );
    let state = graph.state();
    Net {
        graph,
        store,
        state,
    }
}

fn numeric_tensor(slots: &[LibrarySlot<AbstractIndex>], data: &[f64]) -> Numeric {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    DenseTensor::from_storage_data(data.to_vec(), structure).unwrap()
}

fn numeric(slots: &[LibrarySlot<AbstractIndex>], data: &[f64]) -> NumericNet {
    NumericNet::from_tensor(numeric_tensor(slots, data))
}

fn factorize_numeric<C>(network: &mut NumericNet) -> NumericFactorized
where
    C: ContractionStrategy<
            NetworkStore<Numeric, f64>,
            DummyLibrary<Numeric, DummyKey>,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >,
{
    network
        .execute_factorized::<C, _, _, _>(&DummyLibrary::new(), &ErroringLibrary::new())
        .unwrap()
}

fn eager_numeric<C>(mut network: NumericNet) -> Numeric
where
    C: ContractionStrategy<
            NetworkStore<Numeric, f64>,
            DummyLibrary<Numeric, DummyKey>,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >,
{
    let lib = DummyLibrary::new();
    network
        .execute::<Sequential, C, _, _, _>(&lib, &ErroringLibrary::new())
        .unwrap();
    let ExecutionResult::Val(result) = network.result_tensor(&lib).unwrap() else {
        panic!("a tensor result");
    };
    result.into_owned()
}

fn materialize_numeric(result: &NumericFactorized) -> Numeric {
    product(result).clone().materialize().unwrap()
}

fn product<T, Sc>(
    result: &FactorizedResult<T, Sc, AbstractIndex>,
) -> &FactorizedProduct<T, Sc, AbstractIndex> {
    result.product().expect("a factorized product")
}

/// The finite-field element `value` of `Z/17Z`.
fn finite(value: u64) -> Atom {
    let field = Zp64::new(17);
    Atom::num(Coefficient::from_finite_field(
        field.clone(),
        field.to_element(value),
    ))
}

fn has_indeterminate(atom: &Atom) -> bool {
    let mut found = false;
    atom.visitor(&mut |node| {
        if let AtomView::Num(number) = node {
            found |= matches!(number.get_coeff_view(), CoefficientView::Indeterminate);
        }
        !found
    });
    found
}

/// Returns tensors and scalars unchanged.
struct Identity;

impl<T> FunctionLibrary<T, Atom> for Identity {
    type Key = DummyKey;

    fn apply(&self, _: &DummyKey, tensor: T) -> Result<T, FunctionLibraryError<DummyKey>> {
        Ok(tensor)
    }

    fn apply_scalar(
        &self,
        _: &DummyKey,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        Ok(scalar)
    }
}

fn component<S: TensorStructure>(tensor: &ParamTensor<S>, index: usize) -> Atom {
    match &tensor.tensor {
        DataTensor::Dense(dense) => dense.data[index].clone(),
        DataTensor::Sparse(sparse) => sparse
            .elements
            .get(&FlatIndex::from(index))
            .cloned()
            .unwrap_or_else(|| sparse.zero.clone()),
    }
}

fn assert_same_atom(actual: &Atom, expected: &Atom, context: &str) {
    // Finite-field values cannot be subtracted through a rational -1.
    if actual == expected {
        return;
    }
    if has_indeterminate(expected) || has_indeterminate(actual) {
        assert!(
            has_indeterminate(expected) && has_indeterminate(actual),
            "{context}: {actual} != {expected}"
        );
        return;
    }
    assert_eq!(
        (actual - expected).expand(),
        Atom::Zero,
        "{context}: {actual} != {expected}"
    );
}

/// Same slots, storage kind and component values.
fn assert_same_tensor<S>(actual: &ParamTensor<S>, expected: &ParamTensor<S>)
where
    S: TensorStructure,
    S::Slot: Debug + PartialEq,
{
    assert_eq!(actual.external_structure(), expected.external_structure());
    assert_eq!(
        matches!(actual.tensor, DataTensor::Dense(_)),
        matches!(expected.tensor, DataTensor::Dense(_)),
        "storage kind differs"
    );
    let size = expected.size().unwrap();
    for index in 0..size {
        assert_same_atom(
            &component(actual, index),
            &component(expected, index),
            &format!("component {index}"),
        );
    }
}

/// The layout names the slots of the materialized tensor in order, and each
/// canonical position comes from the stated factor axis.
fn assert_layout_predicts_slots<S>(result: &FactorizedResult<ParamTensor<S>, Atom, AbstractIndex>)
where
    S: TensorStructure + Clone,
    S::Slot: IsAbstractSlot<Aind = AbstractIndex>,
    ParamTensor<S>: Clone
        + Contract<LCM = ParamTensor<S>>
        + ScalarMul<Atom, Output = ParamTensor<S>>
        + ScalarTensor<Scalar = Atom>,
{
    let Some(product) = result.product() else {
        return;
    };
    let layout = product.layout();
    let materialized = product.clone().materialize().unwrap();
    let slots = materialized
        .external_structure_iter()
        .map(|slot| slot.to_lib())
        .collect::<Vec<_>>();
    assert_eq!(layout.canonical_slots(), slots.as_slice());
    assert_eq!(layout.order(), slots.len());
    for (canonical, slot) in slots.iter().enumerate() {
        let factor_axis = layout.factor_axis(canonical);
        let factor_slot = product.factors()[factor_axis.factor]
            .external_structure_iter()
            .nth(factor_axis.axis)
            .unwrap()
            .to_lib();
        assert_eq!(&factor_slot, slot);
        assert_eq!(layout.canonical_axis(factor_axis), canonical);
    }
}

/// Executes `build()` ordinarily and factorized with `C`, and asserts that the
/// materialized factorization is the ordinary result.
fn assert_matches_eager_with<C>(build: &impl Fn() -> Net) -> Factorized
where
    C: ContractionStrategy<Store, Lib, DummyKey, DummyKey, AbstractIndex>,
{
    let lib = Lib::new();
    let mut eager = build();
    eager
        .execute::<Sequential, C, _, _, _>(&lib, &Identity)
        .unwrap();
    let expected = eager.result_tensor(&lib).unwrap();

    let mut net = build();
    let factorized = net
        .execute_factorized::<C, _, _, _>(&lib, &Identity)
        .unwrap();
    assert_layout_predicts_slots(&factorized);
    match (factorized.clone().materialize().unwrap(), expected) {
        (ExecutionResult::One, ExecutionResult::One)
        | (ExecutionResult::Zero, ExecutionResult::Zero) => {}
        (ExecutionResult::Val(actual), ExecutionResult::Val(expected)) => {
            assert_same_tensor(&actual, &expected);
        }
        (actual, expected) => panic!(
            "identity mismatch: {} vs {}",
            execution_kind(&actual),
            execution_kind(&expected)
        ),
    }
    factorized
}

fn execution_kind<T>(result: &ExecutionResult<T>) -> &'static str {
    match result {
        ExecutionResult::One => "One",
        ExecutionResult::Zero => "Zero",
        ExecutionResult::Val(_) => "Val",
    }
}

/// [`assert_matches_eager_with`] for every factorizing strategy; returns the
/// [`MinResultRank`] result, after checking that all strategies agree on the
/// number of factors.
fn assert_matches_eager(build: impl Fn() -> Net) -> Factorized {
    let rank = assert_matches_eager_with::<MinResultRank>(&build);
    let cost = assert_matches_eager_with::<MinIntermediateCost>(&build);
    let degree = assert_matches_eager_with::<SmallestDegree>(&build);
    let dag = assert_matches_eager_with::<MinDagWork>(&build);
    let factors = |result: &Factorized| result.product().map(|product| product.factors().len());
    assert_eq!(factors(&rank), factors(&cost));
    assert_eq!(factors(&rank), factors(&degree));
    assert_eq!(factors(&rank), factors(&dag));
    rank
}

fn factor_orders(result: &Factorized) -> Vec<usize> {
    product(result)
        .factors()
        .iter()
        .map(|factor| factor.order())
        .collect()
}

#[test]
fn two_components_match_eager_in_every_merge_order() {
    let cases = [
        ([0, 1], [2, 3], "first-before-second"),
        ([2, 3], [0, 1], "second-before-first"),
        ([0, 2], [1, 3], "interleaved"),
    ];
    for (first, second, order) in cases {
        let first_slots = first.map(|index| euc(2, index));
        let second_slots = second.map(|index| euc(2, index));
        let merge = OrderedStructure::new(first_slots.to_vec())
            .into_canonical()
            .merge(&OrderedStructure::new(second_slots.to_vec()).into_canonical())
            .unwrap()
            .3;
        match order {
            "first-before-second" => assert!(matches!(merge, MergeInfo::FirstBeforeSecond)),
            "second-before-first" => assert!(matches!(merge, MergeInfo::SecondBeforeFirst)),
            _ => assert!(matches!(merge, MergeInfo::Interleaved(_))),
        }

        let result =
            assert_matches_eager(|| dense(&first_slots, "fa") * sparse(&second_slots, "fb"));
        assert_eq!(factor_orders(&result), [2, 2], "{order}");
        assert!(product(&result).scale().is_none(), "{order}");
    }
}

#[test]
fn three_and_four_interleaved_components_stay_separate() {
    let three = assert_matches_eager(|| {
        dense(&[euc(2, 0), euc(3, 3)], "ta")
            * dense(&[euc(3, 1), euc(2, 4)], "tb")
            * sparse(&[euc(2, 2), euc(2, 5)], "tc")
    });
    assert_eq!(factor_orders(&three), [2, 2, 2]);

    let four = assert_matches_eager(|| {
        dense(&[euc(2, 0), euc(2, 4)], "qa")
            * sparse(&[euc(2, 1), euc(2, 5)], "qb")
            * dense(&[euc(2, 2), euc(2, 6)], "qc")
            * dense(&[euc(2, 3), euc(2, 7)], "qd")
    });
    assert_eq!(factor_orders(&four), [2, 2, 2, 2]);
    // The rank-8 exterior product has 256 entries; the factors hold 16.
    let stored = product(&four)
        .factors()
        .iter()
        .map(|factor| factor.size().unwrap())
        .sum::<usize>();
    assert_eq!(stored, 16);
}

#[test]
fn connected_chains_and_scalars_keep_the_scale_apart() {
    let build = || {
        (dense(&[euc(2, 0), euc(3, 1)], "ca") * dense(&[euc(3, 1), euc(2, 2)], "cb"))
            * scalar("s1")
            * (sparse(&[euc(2, 10), euc(2, 11)], "cc") * dense(&[euc(2, 11), euc(3, 12)], "cd"))
            * scalar("s2")
    };
    let result = assert_matches_eager(build);
    assert_eq!(factor_orders(&result), [2, 2]);
    let scale = product(&result).scale().expect("a scale");
    assert_same_atom(scale, &parse!("s1 * s2"), "scale");
}

#[test]
fn minkowski_sparse_and_dense_components_match_eager() {
    let result = assert_matches_eager(|| {
        sparse(&[mink(4, 0), mink(4, 1)], "ma")
            * dense(&[mink(4, 1), euc(2, 2)], "mb")
            * sparse(&[euc(3, 5), mink(4, 6)], "mc")
            * dense(&[mink(4, 6), mink(4, 7)], "md")
            * scalar("y")
    });
    assert_eq!(factor_orders(&result), [2, 2]);
}

#[test]
fn library_keys_in_separate_components_match_eager() {
    let rep = Minkowski {}.new_rep(2).to_lib();
    // Selector contraction reads the Minkowski signature from the inline
    // metric registry, which this process fills on its first lookup by name.
    let _ = rep.to_string();
    let key = ExplicitKey::from_iter([rep, rep], symbol!("factorized_metric"), None);
    let mut library = TensorLibrary::<LibraryValue, AbstractIndex>::new();
    library
        .insert_explicit_dense(
            key.clone(),
            vec![Atom::num(1), Atom::Zero, Atom::Zero, Atom::num(-1)],
        )
        .unwrap();
    let structure = |key: &ExplicitKey<AbstractIndex>, indices: &[usize]| {
        key.clone()
            .reindex_storage(
                &indices
                    .iter()
                    .map(|index| AbstractIndex::from(*index))
                    .collect::<Vec<_>>(),
            )
            .unwrap()
            .apply()
    };
    let local_key = ExplicitKey::from_iter([rep, rep], symbol!("factorized_local"), None);
    let local = |indices: &[usize], name: &str| {
        let structure = structure(local_key.canonical(), indices);
        let size = structure.size().unwrap();
        LibraryNet::from_tensor(ParamTensor::composite(DataTensor::Dense(DenseTensor {
            data: (0..size).map(entry(name)).collect(),
            structure,
        })))
    };
    let metric = |indices: &[usize]| {
        LibraryNet::library_tensor(&structure(key.canonical(), indices), key.clone())
    };
    let build = || metric(&[0, 1]) * local(&[1, 2], "la") * metric(&[5, 6]) * local(&[4, 5], "lb");
    let functions = ErroringLibrary::<DummyKey>::new();

    let mut eager = build();
    eager
        .execute::<Sequential, MinResultRank, LibraryValue, _, _>(&library, &functions)
        .unwrap();
    let ExecutionResult::Val(expected) = eager.result_tensor(&library).unwrap() else {
        panic!("a rank-four tensor");
    };

    let mut net = build();
    let factorized = net
        .execute_factorized::<MinResultRank, LibraryValue, _, _>(&library, &functions)
        .unwrap();
    assert_layout_predicts_slots(&factorized);
    let factors = factorized.product().expect("a product").factors();
    assert_eq!(factors.len(), 2);
    let ExecutionResult::Val(actual) = factorized.materialize().unwrap() else {
        panic!("a rank-four tensor");
    };
    assert_same_tensor(&actual, &expected);

    // A lone library leaf keeps the logical layout of its key.
    let mut single = metric(&[3, 1]);
    let logical_slots = single
        .graph
        .logical_slots(single.graph.graph.node_id(single.graph.head()))
        .unwrap();
    let single_result = single
        .execute_factorized::<MinResultRank, LibraryValue, _, _>(&library, &functions)
        .unwrap();
    let layout = single_result.product().expect("a single factor").layout();
    let logical = layout.logical().expect("an established logical layout");
    assert_eq!(
        logical.canonical_to_logical(layout.canonical_slots()),
        logical_slots
    );
}

#[test]
fn non_product_roots_execute_ordinarily() {
    let sum = assert_matches_eager(|| {
        dense(&[euc(2, 0), euc(3, 1)], "sa") + sparse(&[euc(2, 0), euc(3, 1)], "sb")
    });
    assert_eq!(factor_orders(&sum), [2]);

    let function = assert_matches_eager(|| dense(&[euc(2, 0)], "fa").fun(DummyKey {}));
    assert_eq!(factor_orders(&function), [1]);

    // A negated product is evaluated as a whole.
    let negated = assert_matches_eager(|| -(dense(&[euc(2, 0)], "na") * dense(&[euc(2, 1)], "nb")));
    assert_eq!(factor_orders(&negated), [2]);

    let leaf = assert_matches_eager(|| dense(&[euc(3, 1), euc(2, 0)], "la"));
    assert_eq!(factor_orders(&leaf), [2]);
    // A lone local tensor leaf keeps the logical layout of its graph ports.
    let net = dense(&[euc(3, 1), euc(2, 0)], "la");
    let logical_slots = net
        .graph
        .logical_slots(net.graph.graph.node_id(net.graph.head()))
        .unwrap();
    let layout = product(&leaf).layout();
    let logical = layout.logical().expect("an established logical layout");
    assert_eq!(
        logical.canonical_to_logical(layout.canonical_slots()),
        logical_slots
    );
    // A computed result has no logical witness.
    assert!(product(&sum).layout().logical().is_none());

    let pure_scalar = assert_matches_eager(|| scalar("x + y") * scalar("z"));
    assert!(product(&pure_scalar).factors().is_empty());
    assert_same_atom(
        product(&pure_scalar).scale().unwrap(),
        &parse!("(x + y) * z"),
        "pure scalar",
    );

    let closed = assert_matches_eager(|| dense(&[euc(2, 0)], "ca") * dense(&[euc(2, 0)], "cb"));
    assert!(product(&closed).factors().is_empty());

    assert!(matches!(
        assert_matches_eager(Net::zero),
        FactorizedResult::Zero
    ));
    assert!(matches!(
        assert_matches_eager(Net::one),
        FactorizedResult::One
    ));
}

#[test]
fn nested_sums_inside_a_root_product_are_evaluated_first() {
    let build = || {
        (dense(&[euc(2, 0), euc(2, 1)], "na") + sparse(&[euc(2, 0), euc(2, 1)], "nb"))
            * (dense(&[euc(2, 2), euc(2, 3)], "nc") + dense(&[euc(2, 2), euc(2, 3)], "nd"))
            * scalar("w")
    };
    let result = assert_matches_eager(build);
    assert_eq!(factor_orders(&result), [2, 2]);

    // An incremental strategy keeps ordinary product semantics, after
    // evaluating the sums below the root in place.
    let incremental = assert_matches_eager_with::<Incremental<SmallestDegree, 1>>(&build);
    assert_eq!(factor_orders(&incremental), [4]);
}

#[test]
fn self_loop_traces_are_contracted_before_factorizing() {
    let build = || {
        let network = dense(&[euc(2, 0), euc(2, 1), euc(3, 2)], "ta") * dense(&[euc(2, 5)], "tb");
        let mut network = network
            .reindex_ports(&[(euc(2, 0), euc(2, 9)), (euc(2, 1), euc(2, 9))])
            .unwrap();
        network.graph.sew_dangling_slots().unwrap();
        network.state = network.graph.state();
        network
    };
    let result = assert_matches_eager(build);
    assert_eq!(factor_orders(&result), [1, 1]);
}

#[test]
fn bound_ports_are_rejected() {
    let mut net = dense(&[euc(2, 0)], "ba") * dense(&[euc(2, 1)], "bb");
    let scalar = net.store.add_scalar(parse!("s"));
    let node = net
        .graph
        .graph
        .iter_nodes()
        .find_map(|(node, _, data)| {
            matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(_))).then_some(node)
        })
        .expect("a tensor leaf");
    assert!(
        net.graph
            .bind_dangling_port(node, 0, ScalarRef::Store(scalar))
    );
    let before = net.store.clone();
    let result = net.execute_factorized::<MinResultRank, _, _, _>(&Lib::new(), &Identity);
    assert!(matches!(result, Err(TensorNetworkError::Other(_))));
    assert_eq!(net.store, before);
}

#[test]
fn zero_dimension_factors_materialize_to_empty_tensors() {
    let result =
        assert_matches_eager(|| dense(&[euc(0, 0), euc(2, 1)], "za") * dense(&[euc(2, 2)], "zb"));
    assert_eq!(factor_orders(&result), [2, 1]);
    assert_eq!(product(&result).factors()[0].size().unwrap(), 0);
    let layout = product(&result).layout();
    assert_eq!(layout.canonical_slots(), [euc(0, 0), euc(2, 1), euc(2, 2)]);
    let ExecutionResult::Val(materialized) = result.materialize().unwrap() else {
        panic!("a rank-three tensor");
    };
    assert_eq!(materialized.size().unwrap(), 0);
    assert_eq!(
        materialized
            .external_structure_iter()
            .map(|slot| slot.to_lib())
            .collect::<Vec<_>>(),
        [euc(0, 0), euc(2, 1), euc(2, 2)]
    );

    // A zero-size dimension on the right, and in a numeric dense product.
    let numeric_build =
        || numeric(&[euc(2, 0)], &[1.0, 2.0]) * numeric(&[euc(0, 1), euc(2, 2)], &[]);
    let factorized = factorize_numeric::<MinResultRank>(&mut numeric_build());
    let materialized = materialize_numeric(&factorized);
    let expected = eager_numeric::<MinResultRank>(numeric_build());
    assert!(materialized.data.is_empty());
    assert_eq!(materialized.structure, expected.structure);
    assert_eq!(materialized.data, expected.data);
}

#[test]
fn indeterminate_and_finite_field_coefficients_match_eager() {
    let infinity = || Atom::num(Coefficient::positive_infinity());
    // An explicit zero scalar times infinity is indeterminate in both paths.
    let zero_times_infinity = assert_matches_eager(|| {
        Net::from_scalar(Atom::Zero)
            * Net::from_scalar(infinity())
            * dense(&[euc(2, 0)], "ia")
            * dense(&[euc(2, 1)], "ib")
    });
    assert!(has_indeterminate(
        product(&zero_times_infinity).scale().unwrap()
    ));

    // An infinite component meets the zero scale only on materialization.
    let infinite_entry = assert_matches_eager(|| {
        Net::from_scalar(Atom::Zero)
            * Net::from_tensor(dense_tensor(&[euc(2, 0)], |index| {
                if index == 0 { infinity() } else { parse!("u") }
            }))
            * dense(&[euc(2, 1)], "ic")
    });
    let ExecutionResult::Val(materialized) = infinite_entry.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert!(has_indeterminate(&component(&materialized, 0)));

    // A finite-field scale stays outside the symbolic factors.
    let finite_field = assert_matches_eager(|| {
        Net::from_scalar(finite(3))
            * dense(&[euc(2, 0), euc(2, 1)], "fa")
            * dense(&[euc(2, 1)], "fb")
            * dense(&[euc(2, 4)], "fc")
    });
    assert_eq!(product(&finite_field).scale(), Some(&finite(3)));
    assert_eq!(factor_orders(&finite_field), [1, 1]);
    let ExecutionResult::Val(materialized) = finite_field.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    for index in 0..materialized.size().unwrap() {
        assert!(!has_indeterminate(&component(&materialized, index)));
    }
}

#[test]
fn numeric_factors_materialize_exactly() {
    let ramp = |slots: &[LibrarySlot<AbstractIndex>], offset: f64| {
        let size = OrderedStructure::new(slots.to_vec())
            .into_canonical()
            .size()
            .unwrap();
        numeric(
            slots,
            &(0..size)
                .map(|index| index as f64 + offset)
                .collect::<Vec<_>>(),
        )
    };
    let build = || {
        ramp(&[euc(2, 0), euc(3, 1)], 1.0)
            * ramp(&[euc(3, 1), euc(2, 5)], -2.0)
            * NumericNet::from_scalar(3.0)
            * ramp(&[euc(2, 2), euc(2, 3)], 0.5)
    };
    let expected = eager_numeric::<MinResultRank>(build());
    let factorized = factorize_numeric::<MinResultRank>(&mut build());
    assert_eq!(product(&factorized).factors().len(), 2);
    assert_eq!(product(&factorized).scale(), Some(&3.0));
    let actual = materialize_numeric(&factorized);
    assert_eq!(actual.structure, expected.structure);
    assert_eq!(actual.data, expected.data);
}

/// `(A[i,a] B[i]) (C[i,b] D[i])`, with both subproducts sewn before they are
/// multiplied, so that they reuse the dummy `i` without sharing an edge.
fn separately_sewn_products() -> NumericNet {
    let identity = [1.0, 0.0, 0.0, 1.0];
    let left = numeric(&[euc(2, 0), euc(2, 1)], &identity) * numeric(&[euc(2, 0)], &[1.0, 0.0]);
    let right = numeric(&[euc(2, 0), euc(2, 2)], &identity) * numeric(&[euc(2, 0)], &[0.0, 1.0]);
    left * right
}

fn assert_separately_sewn_products_stay_apart<C>()
where
    C: ContractionStrategy<
            NetworkStore<Numeric, f64>,
            DummyLibrary<Numeric, DummyKey>,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >,
{
    let result = factorize_numeric::<C>(&mut separately_sewn_products());
    assert_eq!(product(&result).factors().len(), 2);
    // `A B = e0` on `a` and `C D = e1` on `b`; contracting `B` with `D` would
    // give zero.
    let exterior = materialize_numeric(&result);
    assert_eq!(
        exterior
            .external_structure_iter()
            .map(|slot| slot.to_lib())
            .collect::<Vec<_>>(),
        [euc(2, 1), euc(2, 2)]
    );
    assert_eq!(exterior.data, [0.0, 1.0, 0.0, 0.0]);
}

#[test]
fn separately_sewn_products_reusing_a_dummy_stay_apart() {
    assert_separately_sewn_products_stay_apart::<MinResultRank>();
    assert_separately_sewn_products_stay_apart::<MinIntermediateCost>();
    assert_separately_sewn_products_stay_apart::<MinDagWork>();
    assert_separately_sewn_products_stay_apart::<SmallestDegree>();
}

/// A factor that repeats the Lorentz slot `i+` cannot be merged into the
/// canonical layout, which is refused instead of breaking the strictly
/// increasing base slots that `OrderedStructure` merging asserts.
#[test]
fn layout_refuses_factors_that_repeat_a_slot() {
    let up = Lorentz {}.new_slot::<AbstractIndex, _, _>(2, 1).to_lib();
    let repeated = numeric_tensor(&[up, up], &[1.0, 2.0, 3.0, 4.0]);
    let vector = numeric_tensor(&[euc(2, 2)], &[1.0, 2.0]);
    for factors in [
        [repeated.clone(), vector.clone()],
        [vector.clone(), repeated.clone()],
    ] {
        assert!(matches!(
            FactorizedLayout::from_factors(&factors, None),
            Err(StructureError::InvalidIndexPermutation(_))
        ));
    }
}

fn dummy(dim: usize, index: usize) -> LibrarySlot<AbstractIndex> {
    LibraryRep::Dummy.new_slot::<AbstractIndex, _, _>(dim, index)
}

/// A `Dummy` slot is self-dual but matches no slot, so `OrderedStructure`
/// merging accepts a factor that repeats it, and execution and the
/// factorized layout must accept `A[d, d] B[j]` as well.
#[test]
fn repeated_dummy_slot_executes_and_factorizes() {
    let repeated = || numeric_tensor(&[dummy(2, 1), dummy(2, 1)], &[1.0, 2.0, 3.0, 4.0]);
    let vector = || numeric_tensor(&[euc(2, 2)], &[5.0, 7.0]);
    let expected = repeated().contract(&vector()).unwrap();
    let build = || NumericNet::from_tensor(repeated()) * NumericNet::from_tensor(vector());

    fn check<C>(build: impl Fn() -> NumericNet, expected: &Numeric)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let eager = eager_numeric::<C>(build());
        assert_eq!(eager.structure, expected.structure);
        assert_eq!(eager.data, expected.data);
        let factorized = factorize_numeric::<C>(&mut build());
        assert_eq!(product(&factorized).factors().len(), 2);
        let materialized = materialize_numeric(&factorized);
        assert_eq!(materialized.structure, expected.structure);
        assert_eq!(materialized.data, expected.data);
    }
    check::<MinResultRank>(build, &expected);
    check::<MinIntermediateCost>(build, &expected);
    check::<MinDagWork>(build, &expected);
    check::<SmallestDegree>(build, &expected);

    for factors in [[repeated(), vector()], [vector(), repeated()]] {
        FactorizedLayout::from_factors(&factors, None).unwrap();
    }
}

/// Equal `Dummy` slots on two factors match neither each other nor any other
/// slot, so the layout refuses them as it refuses any shared slot that does
/// not match itself.
#[test]
fn layout_refuses_factors_that_share_a_dummy_slot() {
    let vector = numeric_tensor(&[dummy(2, 1)], &[1.0, 2.0]);
    assert!(matches!(
        FactorizedLayout::from_factors(&[vector.clone(), vector], None),
        Err(StructureError::InvalidIndexPermutation(_))
    ));
}

#[test]
fn interleaved_scalar_operands_fold_in_operand_order() {
    // Folding the two scalar leaves first would overflow to infinity before
    // the scalar tensor between them brings the product back to 1e300.
    let build = || {
        NumericNet::from_scalar(1e300)
            * numeric(&[], &[1e-300])
            * NumericNet::from_scalar(1e300)
            * numeric(&[euc(2, 0)], &[1.0, 2.0])
            * numeric(&[euc(2, 1)], &[3.0, 4.0])
    };
    let expected = eager_numeric::<MinResultRank>(build());
    let factorized = factorize_numeric::<MinResultRank>(&mut build());
    let scale = *product(&factorized).scale().expect("a scale");
    assert!(scale.is_finite(), "scale {scale}");
    assert_eq!(product(&factorized).factors().len(), 2);
    let actual = materialize_numeric(&factorized);
    assert_eq!(actual.structure, expected.structure);
    assert_eq!(actual.data, expected.data);
    assert_eq!(actual.data, [3.0, 4.0, 6.0, 8.0].map(|value| value * scale));

    // The same holds for symbolic scalar leaves and scalar tensors.
    assert_matches_eager(|| {
        scalar("s1")
            * Net::from_tensor(dense_tensor(&[], |_| parse!("t")))
            * scalar("s2")
            * dense(&[euc(2, 0)], "oa")
            * dense(&[euc(2, 1)], "ob")
    });
}

#[test]
fn materialize_folds_factors_left_to_right() {
    let factorized = factorize_numeric::<MinResultRank>(
        &mut (numeric(&[euc(2, 0), euc(2, 1)], &[0.1, -0.7, 1.3, 2.9])
            * numeric(&[euc(2, 2)], &[0.3, 1.1])
            * NumericNet::from_scalar(0.7)
            * numeric(&[euc(2, 3)], &[-1.7, 0.9])),
    );
    let product = product(&factorized);
    let factors = product.factors();
    assert_eq!(factors.len(), 3);
    // The documented evaluation order: `((f0 ⊗ f1) ⊗ f2) · scale`.
    let left_fold = factors[1..]
        .iter()
        .fold(factors[0].clone(), |exterior, factor| {
            exterior.contract(factor).unwrap()
        })
        .scalar_mul(product.scale().expect("a scale"))
        .unwrap();
    let materialized = materialize_numeric(&factorized);
    assert_eq!(materialized.structure, left_fold.structure);
    assert_eq!(materialized.data, left_fold.data);
}

#[test]
fn scales_distribute_over_lazy_sum_terms() {
    let infinity = || Atom::num(Coefficient::positive_infinity());
    let terms: [&[Atom]; 2] = [&[Atom::Zero], &[Atom::num(1)]];
    // Ordinary execution scales each term before adding them:
    // ∞ · 0 + ∞ · 1 is indeterminate, while ∞ · (0 + 1) would be ∞.
    let single =
        assert_matches_eager(|| Net::from_scalar(infinity()) * lazy_sum(&[euc(1, 0)], &terms));
    let ExecutionResult::Val(single) = single.materialize().unwrap() else {
        panic!("a vector");
    };
    assert!(has_indeterminate(&component(&single, 0)));

    let several = assert_matches_eager(|| {
        Net::from_scalar(infinity())
            * lazy_sum(&[euc(1, 0)], &terms)
            * Net::from_tensor(dense_tensor(&[euc(1, 1)], |_| Atom::num(1)))
    });
    assert_eq!(factor_orders(&several), [1, 1]);
    assert!(product(&several).scale().is_none());
    let ExecutionResult::Val(several) = several.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert!(has_indeterminate(&component(&several, 0)));
}

#[test]
fn reindexed_library_leaf_reports_its_logical_layout() {
    let rep = Minkowski {}.new_rep(2).to_lib();
    let _ = rep.to_string();
    let key = ExplicitKey::from_iter([rep, rep], symbol!("factorized_reindexed"), None);
    let mut library = TensorLibrary::<LibraryValue, AbstractIndex>::new();
    library
        .insert_explicit_dense(
            key.clone(),
            vec![Atom::num(1), Atom::num(2), Atom::num(3), Atom::num(4)],
        )
        .unwrap();
    let structure = key
        .canonical()
        .clone()
        .reindex_storage(&[AbstractIndex::from(0), AbstractIndex::from(1)])
        .unwrap()
        .apply();
    let mut net = LibraryNet::library_tensor(&structure, key.clone());
    net.graph
        .relabel_dangling_slots(&[(mink(2, 0), mink(2, 2))])
        .unwrap();
    let leaf = net.graph.graph.node_id(net.graph.head());
    let logical_slots = net.graph.logical_slots(leaf).unwrap();
    assert_eq!(logical_slots, [mink(2, 2), mink(2, 1)]);

    let result = net
        .execute_factorized::<MinResultRank, LibraryValue, _, _>(
            &library,
            &ErroringLibrary::<DummyKey>::new(),
        )
        .unwrap();
    let layout = product(&result).layout();
    // Materializing the key recanonicalizes its axes to `[1, 2]`.
    assert_eq!(layout.canonical_slots(), [mink(2, 1), mink(2, 2)]);
    let logical = layout.logical().expect("an established logical layout");
    assert_eq!(
        logical.canonical_to_logical(layout.canonical_slots()),
        logical_slots
    );
}

#[test]
fn repeated_factorized_execution_keeps_the_store_bounded() {
    let mut pure = scalar("2") * scalar("3");
    let scalars = pure.store.scalar.len();
    for _ in 0..5 {
        let result = pure
            .execute_factorized::<MinResultRank, _, _, _>(&Lib::new(), &Identity)
            .unwrap();
        assert_eq!(product(&result).scale(), Some(&Atom::num(6)));
        assert_eq!(pure.store.scalar.len(), scalars);
    }

    let mut mixed =
        scalar("s1") * dense(&[euc(2, 0)], "ra") * scalar("s2") * dense(&[euc(2, 1)], "rb");
    let scalars = mixed.store.scalar.len();
    let first = mixed
        .execute_factorized::<MinResultRank, _, _, _>(&Lib::new(), &Identity)
        .unwrap();
    let tensors = mixed.store.tensors.len();
    assert_eq!(mixed.store.scalar.len(), scalars);
    for _ in 0..4 {
        let again = mixed
            .execute_factorized::<MinResultRank, _, _, _>(&Lib::new(), &Identity)
            .unwrap();
        assert_eq!(mixed.store.scalar.len(), scalars);
        assert_eq!(mixed.store.tensors.len(), tensors);
        assert_eq!(product(&again).scale(), product(&first).scale());
        assert_eq!(product(&again).factors(), product(&first).factors());
    }
}

#[test]
fn sparse_factors_materialize_to_independent_values() {
    // u = (5, 0, 7) and w = (0, 4) are sparse; v = (2, 3) is dense.
    let sparse_vector = |slot: LibrarySlot<AbstractIndex>, stored: &[(usize, i64)]| {
        let structure = OrderedStructure::new(vec![slot]).into_canonical();
        let mut tensor = SparseTensor::empty(structure, Atom::Zero);
        for (index, value) in stored {
            tensor
                .elements
                .insert(FlatIndex::from(*index), Atom::num(*value));
        }
        Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(tensor)))
    };
    let result = assert_matches_eager(|| {
        sparse_vector(euc(3, 0), &[(0, 5), (2, 7)])
            * Net::from_tensor(dense_tensor(&[euc(2, 1)], |index| {
                Atom::num(index as i64 + 2)
            }))
            * sparse_vector(euc(2, 2), &[(1, 4)])
    });
    assert_eq!(factor_orders(&result), [1, 1, 1]);
    let layout = product(&result).layout();
    assert_eq!(layout.canonical_slots(), [euc(2, 1), euc(2, 2), euc(3, 0)]);
    let ExecutionResult::Val(materialized) = result.materialize().unwrap() else {
        panic!("a rank-three tensor");
    };
    // Row-major `v[j] w[k] u[i]` in canonical slot order, with zero wherever
    // u or w stores nothing.
    let expected = [0, 0, 0, 40, 0, 56, 0, 0, 0, 60, 0, 84];
    assert_eq!(materialized.size().unwrap(), expected.len());
    for (index, value) in expected.into_iter().enumerate() {
        assert_same_atom(
            &component(&materialized, index),
            &Atom::num(value),
            &format!("component {index}"),
        );
    }
}

#[test]
fn reused_dummy_indices_within_a_connected_component_respect_graph_edges() {
    // `(A[i, a] B[i]) * (C[i, a] D[i])` sewn as two independent subproducts
    // sharing dummy index `i = 0`, then joined along `a = 1`.
    // With `A = I`, `C = swap`, `B = e0`, `D = e1`, the true scalar is `1.0`.
    let build = || {
        let left = numeric(&[euc(2, 0), euc(2, 1)], &[1.0, 0.0, 0.0, 1.0])
            * numeric(&[euc(2, 0)], &[1.0, 0.0]);
        let right = numeric(&[euc(2, 0), euc(2, 1)], &[0.0, 1.0, 1.0, 0.0])
            * numeric(&[euc(2, 0)], &[0.0, 1.0]);
        left * right
    };

    fn check<C>(build: impl Fn() -> NumericNet)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let factorized = factorize_numeric::<C>(&mut build());
        assert!(product(&factorized).factors().is_empty());
        assert_eq!(product(&factorized).scale(), Some(&1.0));
        let materialized = materialize_numeric(&factorized);
        assert_eq!(materialized.data, [1.0]);

        let eager = eager_numeric::<C>(build());
        assert_eq!(eager.data, [1.0]);
    }

    check::<MinResultRank>(build);
    check::<MinIntermediateCost>(build);
    check::<MinDagWork>(build);
    check::<SmallestDegree>(build);

    // `(A[i, a] B[i, j, b]) * (C[j, a] D[j, i, b]) * E[i, j]` with all dim-2
    // Euclidean tensors of ones. Merging `A*B` and `C*D` into the outer product
    // would collide their internal dummies `i` and `j` with `E[i, j]`; keeping
    // colliding subproducts separate contracts cleanly to `2^6 = 64.0`.
    let build_nested = || {
        let ab = numeric(&[euc(2, 0), euc(2, 2)], &[1.0; 4])
            * numeric(&[euc(2, 0), euc(2, 1), euc(2, 3)], &[1.0; 8]);
        let cd = numeric(&[euc(2, 1), euc(2, 2)], &[1.0; 4])
            * numeric(&[euc(2, 1), euc(2, 0), euc(2, 3)], &[1.0; 8]);
        let e = numeric(&[euc(2, 0), euc(2, 1)], &[1.0; 4]);
        ab * cd * e
    };

    fn check_64<C>(build: impl Fn() -> NumericNet)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let factorized = factorize_numeric::<C>(&mut build());
        assert!(product(&factorized).factors().is_empty());
        assert_eq!(product(&factorized).scale(), Some(&64.0));
        assert_eq!(materialize_numeric(&factorized).data, [64.0]);
        assert_eq!(eager_numeric::<C>(build()).data, [64.0]);
    }

    check_64::<MinResultRank>(build_nested);
    check_64::<MinIntermediateCost>(build_nested);
    check_64::<MinDagWork>(build_nested);
    check_64::<SmallestDegree>(build_nested);

    // Flat `n_mul` reusing dummy labels `i = 0` and `j = 1`:
    // `A[i, x].n_mul([B[i, j, b], C[i, j], D[x, j], E[i, j]])` -> `[32.0, 32.0]` on `b`.
    let build_nmul = || {
        numeric(&[euc(2, 0), euc(2, 2)], &[1.0; 4]).n_mul([
            numeric(&[euc(2, 0), euc(2, 1), euc(2, 3)], &[1.0; 8]),
            numeric(&[euc(2, 0), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 2), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 0), euc(2, 1)], &[1.0; 4]),
        ])
    };

    fn check_nmul<C>(build: impl Fn() -> NumericNet)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let factorized = factorize_numeric::<C>(&mut build());
        let materialized = materialize_numeric(&factorized);
        assert_eq!(
            materialized
                .external_structure_iter()
                .map(|slot| slot.to_lib())
                .collect::<Vec<_>>(),
            [euc(2, 3)]
        );
        assert_eq!(materialized.data, [32.0, 32.0]);
        let eager = eager_numeric::<C>(build());
        assert_eq!(eager.structure, materialized.structure);
        assert_eq!(eager.data, [32.0, 32.0]);
    }

    check_nmul::<MinResultRank>(build_nmul);
    check_nmul::<MinIntermediateCost>(build_nmul);
    check_nmul::<MinDagWork>(build_nmul);
    check_nmul::<SmallestDegree>(build_nmul);

    // Flat `n_mul` where an external port (`x` on `E`) also duplicates `x`:
    // `A[i, x].n_mul([B[i, j, b], C[i, j], D[x, j], E[i, j, x]])` -> four `32.0` on `[x, b]`.
    let build_nmul_ext_dup = || {
        numeric(&[euc(2, 0), euc(2, 2)], &[1.0; 4]).n_mul([
            numeric(&[euc(2, 0), euc(2, 1), euc(2, 3)], &[1.0; 8]),
            numeric(&[euc(2, 0), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 2), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 0), euc(2, 1), euc(2, 2)], &[1.0; 8]),
        ])
    };

    fn check_nmul_ext_dup<C>(build: impl Fn() -> NumericNet)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let factorized = factorize_numeric::<C>(&mut build());
        let materialized = materialize_numeric(&factorized);
        assert_eq!(
            materialized
                .external_structure_iter()
                .map(|slot| slot.to_lib())
                .collect::<Vec<_>>(),
            [euc(2, 2), euc(2, 3)]
        );
        assert_eq!(materialized.data, [32.0; 4]);
        let eager = eager_numeric::<C>(build());
        assert_eq!(eager.structure, materialized.structure);
        assert_eq!(eager.data, [32.0; 4]);
    }

    check_nmul_ext_dup::<MinResultRank>(build_nmul_ext_dup);
    check_nmul_ext_dup::<MinIntermediateCost>(build_nmul_ext_dup);
    check_nmul_ext_dup::<MinDagWork>(build_nmul_ext_dup);
    check_nmul_ext_dup::<SmallestDegree>(build_nmul_ext_dup);

    // Non-self-dual (Lorentz) dual-slot chain reusing `i` and `j`:
    // `A[i+].n_mul([B[i-, j+], C[j-, i+], D[i-, j+], E[j-]]) == 16.0`.
    let lor_up = |index: usize| {
        Lorentz {}
            .new_slot::<AbstractIndex, _, _>(2, index)
            .to_lib()
    };
    let lor_dn = |index: usize| {
        Lorentz {}
            .dual()
            .new_slot::<AbstractIndex, _, _>(2, index)
            .to_lib()
    };
    let build_lorentz_chain = || {
        numeric(&[lor_up(0)], &[1.0; 2]).n_mul([
            numeric(&[lor_dn(0), lor_up(1)], &[1.0; 4]),
            numeric(&[lor_dn(1), lor_up(0)], &[1.0; 4]),
            numeric(&[lor_dn(0), lor_up(1)], &[1.0; 4]),
            numeric(&[lor_dn(1)], &[1.0; 2]),
        ])
    };
    fn check_scalar<C>(build: impl Fn() -> NumericNet, expected: f64)
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let factorized = factorize_numeric::<C>(&mut build());
        assert!(product(&factorized).factors().is_empty());
        assert_eq!(product(&factorized).scale(), Some(&expected));
        assert_eq!(materialize_numeric(&factorized).data, [expected]);
        assert_eq!(eager_numeric::<C>(build()).data, [expected]);
    }
    check_scalar::<MinResultRank>(build_lorentz_chain, 16.0);
    check_scalar::<MinIntermediateCost>(build_lorentz_chain, 16.0);
    check_scalar::<MinDagWork>(build_lorentz_chain, 16.0);
    check_scalar::<SmallestDegree>(build_lorentz_chain, 16.0);

    // Long 261-tensor flat `n_mul` chain (`A[i]`, 259 copies of `[i, j]`, `Z[j]`):
    // must not falsely deadlock when lookahead exceeds the 256-state base budget.
    // Use 1-dimensional Euclidean slots so the scalar value stays `1.0` without
    // overflowing `f64`.
    let build_long_chain = || {
        let mut tail = Vec::with_capacity(260);
        for _ in 0..259 {
            tail.push(numeric(&[euc(1, 0), euc(1, 1)], &[1.0]));
        }
        tail.push(numeric(&[euc(1, 1)], &[1.0]));
        numeric(&[euc(1, 0)], &[1.0]).n_mul(tail)
    };
    check_scalar::<MinResultRank>(build_long_chain, 1.0);
    check_scalar::<SmallestDegree>(build_long_chain, 1.0);

    // Dead-end candidate `A · D` whose nine pendant vectors exhaust the
    // lookahead budget (`Unknown`) must yield to proven `Valid` `A · B`:
    // `A[i, x].n_mul([B[i, j, b1..b9], C[i, j], D[x, j], E[i, j, x], V1..V9])`
    // -> `[16384.0, 16384.0]` on `[x]`.
    let build_pendant_trap = || {
        let mut b_slots = vec![euc(2, 0), euc(2, 1)];
        for k in 0..9 {
            b_slots.push(euc(2, 10 + k));
        }
        let mut tail = vec![
            numeric(&b_slots, &[1.0; 2048]),
            numeric(&[euc(2, 0), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 2), euc(2, 1)], &[1.0; 4]),
            numeric(&[euc(2, 0), euc(2, 1), euc(2, 2)], &[1.0; 8]),
        ];
        for k in 0..9 {
            tail.push(numeric(&[euc(2, 10 + k)], &[1.0; 2]));
        }
        numeric(&[euc(2, 0), euc(2, 2)], &[1.0; 4]).n_mul(tail)
    };
    let factorized = factorize_numeric::<MinResultRank>(&mut build_pendant_trap());
    let materialized = materialize_numeric(&factorized);
    assert_eq!(
        materialized
            .external_structure_iter()
            .map(|slot| slot.to_lib())
            .collect::<Vec<_>>(),
        [euc(2, 2)]
    );
    assert_eq!(materialized.data, [16384.0, 16384.0]);
    let eager = eager_numeric::<MinResultRank>(build_pendant_trap());
    assert_eq!(eager.structure, materialized.structure);
    assert_eq!(eager.data, [16384.0, 16384.0]);

    // Two bridged copies of the pendant trap in one flat `n_mul`:
    // each copy has `D[x, j], E[i, j, y], C[i, j], A[i, x], B[i, j, z, b1..b9], V1..V9`
    // sharing only bridge `z`, with external `y1 -> x1` and `y2 -> x2`.
    // Block decomposition isolates each copy's duplicated-key block from the
    // other copy and from all 18 pendant vectors so `A · D` proves `Deadlock`
    // and `A · B` proves `Valid` on `[x1, x2]`.
    let build_bridged_copies = || {
        let z = euc(1, 0);
        let push_copy = |operands: &mut Vec<NumericNet>, base: usize| {
            let i = euc(1, base);
            let j = euc(1, base + 1);
            let x = euc(1, base + 2);
            let y = euc(1, base + 3);
            let mut b_slots = vec![i, j, z];
            for k in 0..9 {
                b_slots.push(euc(1, base + 10 + k));
            }
            operands.push(numeric(&[x, j], &[1.0]));
            operands.push(numeric(&[i, j, y], &[1.0]));
            operands.push(numeric(&[i, j], &[1.0]));
            operands.push(numeric(&[i, x], &[1.0]));
            operands.push(numeric(&b_slots, &[1.0]));
            for k in 0..9 {
                operands.push(numeric(&[euc(1, base + 10 + k)], &[1.0]));
            }
        };
        let mut operands = Vec::with_capacity(28);
        push_copy(&mut operands, 100);
        push_copy(&mut operands, 200);
        let first = operands.remove(0);
        first
            .n_mul(operands)
            .reindex_ports(&[(euc(1, 103), euc(1, 102)), (euc(1, 203), euc(1, 202))])
            .unwrap()
    };
    let check_bridged = |factorized: FactorizedResult<Numeric, f64, AbstractIndex>,
                         eager: Numeric| {
        let materialized = materialize_numeric(&factorized);
        assert_eq!(
            materialized
                .external_structure_iter()
                .map(|slot| slot.to_lib())
                .collect::<Vec<_>>(),
            [euc(1, 102), euc(1, 202)]
        );
        assert_eq!(materialized.data, [1.0]);
        assert_eq!(eager.structure, materialized.structure);
        assert_eq!(eager.data, [1.0]);
    };
    check_bridged(
        factorize_numeric::<MinResultRank>(&mut build_bridged_copies()),
        eager_numeric::<MinResultRank>(build_bridged_copies()),
    );
    check_bridged(
        factorize_numeric::<MinIntermediateCost>(&mut build_bridged_copies()),
        eager_numeric::<MinIntermediateCost>(build_bridged_copies()),
    );
    check_bridged(
        factorize_numeric::<SmallestDegree>(&mut build_bridged_copies()),
        eager_numeric::<SmallestDegree>(build_bridged_copies()),
    );

    // Six copies sharing a single articulation hub `B[i1, j1, ..., i6, j6]`:
    // block decomposition checks each copy's biconnected block independently.
    let build_shared_hub = || {
        let mut hub_slots = Vec::with_capacity(12);
        let mut operands = Vec::with_capacity(25);
        let mut replacements = Vec::with_capacity(6);
        for copy in 0..6 {
            let base = 300 + copy * 10;
            let i = euc(1, base);
            let j = euc(1, base + 1);
            let x = euc(1, base + 2);
            let y = euc(1, base + 3);
            hub_slots.push(i);
            hub_slots.push(j);
            operands.push(numeric(&[x, j], &[1.0]));
            operands.push(numeric(&[i, j, y], &[1.0]));
            operands.push(numeric(&[i, j], &[1.0]));
            operands.push(numeric(&[i, x], &[1.0]));
            replacements.push((y, x));
        }
        operands.push(numeric(&hub_slots, &[1.0]));
        let first = operands.remove(0);
        first.n_mul(operands).reindex_ports(&replacements).unwrap()
    };
    let factorized_hub = factorize_numeric::<MinResultRank>(&mut build_shared_hub());
    let materialized_hub = materialize_numeric(&factorized_hub);
    assert_eq!(materialized_hub.data, [1.0]);
    let eager_hub = eager_numeric::<MinResultRank>(build_shared_hub());
    assert_eq!(eager_hub.structure, materialized_hub.structure);
    assert_eq!(eager_hub.data, [1.0]);

    // Lorentz same-variance guard:
    // `B[i+, x, b], C[i-, b, y, z, w, u], A[i+, x, a], D[x, u, d1..d4], E[y, z, w]`.
    // Contracting `A · B` would leave two identical `i+` slots and panic in
    // `OrderedStructure::merge`; both factorized and eager selection reject it.
    let lor1_up = |index: usize| {
        Lorentz {}
            .new_slot::<AbstractIndex, _, _>(1, index)
            .to_lib()
    };
    let lor1_dn = |index: usize| {
        Lorentz {}
            .dual()
            .new_slot::<AbstractIndex, _, _>(1, index)
            .to_lib()
    };
    let build_lorentz_same_var = || {
        let i_up = lor1_up(0);
        let i_dn = lor1_dn(0);
        let x = euc(1, 1);
        let b = euc(1, 2);
        let y = euc(1, 3);
        let z = euc(1, 4);
        let w = euc(1, 5);
        let u = euc(1, 6);
        let a = euc(1, 7);
        let d1 = euc(1, 8);
        let d2 = euc(1, 9);
        let d3 = euc(1, 10);
        let d4 = euc(1, 11);
        numeric(&[i_up, x, b], &[1.0]).n_mul([
            numeric(&[i_dn, b, y, z, w, u], &[1.0]),
            numeric(&[i_up, x, a], &[1.0]),
            numeric(&[x, u, d1, d2, d3, d4], &[1.0]),
            numeric(&[y, z, w], &[1.0]),
        ])
    };
    let check_lorentz_same_var = |factorized: FactorizedResult<Numeric, f64, AbstractIndex>,
                                  eager: Numeric| {
        let materialized = materialize_numeric(&factorized);
        assert_eq!(materialized.data, [1.0]);
        assert_eq!(eager.structure, materialized.structure);
        assert_eq!(eager.data, [1.0]);
    };
    check_lorentz_same_var(
        factorize_numeric::<MinResultRank>(&mut build_lorentz_same_var()),
        eager_numeric::<MinResultRank>(build_lorentz_same_var()),
    );
    check_lorentz_same_var(
        factorize_numeric::<MinIntermediateCost>(&mut build_lorentz_same_var()),
        eager_numeric::<MinIntermediateCost>(build_lorentz_same_var()),
    );
    check_lorentz_same_var(
        factorize_numeric::<SmallestDegree>(&mut build_lorentz_same_var()),
        eager_numeric::<SmallestDegree>(build_lorentz_same_var()),
    );

    // Two trap copies linked in one biconnected block by bridge `C1-C2` (`z`)
    // and seven parallel `B1 - Vr[pr, qr] - Wr[pr, qr] - B2` paths:
    // confluent reduction + optimistic key-elimination fixpoint prove `A · D`
    // deadlocks immediately and `A · B` completes on `[x1, x2]`.
    let build_parallel_paths_trap = || {
        let z = euc(1, 0);
        let i1 = euc(1, 100);
        let j1 = euc(1, 101);
        let x1 = euc(1, 102);
        let y1 = euc(1, 103);
        let i2 = euc(1, 200);
        let j2 = euc(1, 201);
        let x2 = euc(1, 202);
        let y2 = euc(1, 203);
        let p: Vec<_> = (0..7).map(|r| euc(1, 400 + r)).collect();
        let q: Vec<_> = (0..7).map(|r| euc(1, 500 + r)).collect();

        let mut b1_slots = vec![i1, j1];
        b1_slots.extend_from_slice(&p);
        let mut b2_slots = vec![i2, j2];
        b2_slots.extend_from_slice(&p);

        let mut operands = vec![
            numeric(&[x1, j1], &[1.0]),
            numeric(&[x2, j2], &[1.0]),
            numeric(&[i1, j1, y1], &[1.0]),
            numeric(&[i2, j2, y2], &[1.0]),
            numeric(&[i1, j1, z], &[1.0]),
            numeric(&[i2, j2, z], &[1.0]),
            numeric(&[i1, x1], &[1.0]),
            numeric(&[i2, x2], &[1.0]),
            numeric(&b1_slots, &[1.0]),
        ];
        for r in 0..7 {
            operands.push(numeric(&[p[r], q[r]], &[1.0]));
        }
        operands.push(numeric(&b2_slots, &[1.0]));
        for r in 0..7 {
            operands.push(numeric(&[p[r], q[r]], &[1.0]));
        }
        let first = operands.remove(0);
        first
            .n_mul(operands)
            .reindex_ports(&[(y1, x1), (y2, x2)])
            .unwrap()
    };
    check_bridged(
        factorize_numeric::<MinResultRank>(&mut build_parallel_paths_trap()),
        eager_numeric::<MinResultRank>(build_parallel_paths_trap()),
    );
    check_bridged(
        factorize_numeric::<MinIntermediateCost>(&mut build_parallel_paths_trap()),
        eager_numeric::<MinIntermediateCost>(build_parallel_paths_trap()),
    );
    check_bridged(
        factorize_numeric::<SmallestDegree>(&mut build_parallel_paths_trap()),
        eager_numeric::<SmallestDegree>(build_parallel_paths_trap()),
    );

    // Two disconnected Lorentz vectors sharing an identical same-variance slot
    // `A[i+] * B[i+]` must return a structured error instead of panicking in
    // `OrderedStructure::merge`.
    let mut dup_lorentz = numeric(&[lor1_up(0)], &[1.0]) * numeric(&[lor1_up(0)], &[1.0]);
    let err = dup_lorentz
        .execute_factorized::<MinResultRank, _, _, _>(&DummyLibrary::new(), &ErroringLibrary::new())
        .unwrap_err();
    assert!(
        matches!(err, TensorNetworkError::StructErr(_)),
        "expected StructErr for disconnected duplicate same-variance slots, got {err:?}"
    );

    // Eight copies linked into one biconnected cycle via unique `t_r` edges,
    // each with a mandatory unique `h_r` edge between `B_r` and `C_r`:
    // `D[x, j], E[i, j, y], C[i, j, h, t_r], A[i, x], B[i, j, h, t_(r-1)]`
    // with `y_r -> x_r`. Accounting for mandatory unique matches (`h_r`) in the
    // optimistic fixpoint immediately rejects dead-end `A · D`.
    let build_cyclic_eight_copies = || {
        const COPIES: usize = 8;
        let t: Vec<_> = (0..COPIES).map(|r| euc(1, 900 + r)).collect();
        let mut operands = Vec::with_capacity(COPIES * 5);
        let mut replacements = Vec::with_capacity(COPIES);
        let mut expected_x = Vec::with_capacity(COPIES);
        for r in 0..COPIES {
            let base = 1000 + r * 10;
            let i = euc(1, base);
            let j = euc(1, base + 1);
            let x = euc(1, base + 2);
            let y = euc(1, base + 3);
            let h = euc(1, base + 4);
            let t_prev = t[(r + COPIES - 1) % COPIES];
            let t_curr = t[r];
            operands.push(numeric(&[x, j], &[1.0]));
            operands.push(numeric(&[i, j, y], &[1.0]));
            operands.push(numeric(&[i, j, h, t_curr], &[1.0]));
            operands.push(numeric(&[i, x], &[1.0]));
            operands.push(numeric(&[i, j, h, t_prev], &[1.0]));
            replacements.push((y, x));
            expected_x.push(x);
        }
        let first = operands.remove(0);
        let net = first.n_mul(operands).reindex_ports(&replacements).unwrap();
        (net, expected_x)
    };
    let check_cyclic = |factorized: FactorizedResult<Numeric, f64, AbstractIndex>,
                        eager: Numeric,
                        expected_x: &[LibrarySlot<AbstractIndex>]| {
        let materialized = materialize_numeric(&factorized);
        assert_eq!(
            materialized
                .external_structure_iter()
                .map(|slot| slot.to_lib())
                .collect::<Vec<_>>(),
            expected_x
        );
        assert_eq!(materialized.data, [1.0]);
        assert_eq!(eager.structure, materialized.structure);
        assert_eq!(eager.data, [1.0]);
    };
    let (mut net, expected_x) = build_cyclic_eight_copies();
    check_cyclic(
        factorize_numeric::<MinResultRank>(&mut net),
        eager_numeric::<MinResultRank>(build_cyclic_eight_copies().0),
        &expected_x,
    );
    let (mut net, expected_x) = build_cyclic_eight_copies();
    check_cyclic(
        factorize_numeric::<MinIntermediateCost>(&mut net),
        eager_numeric::<MinIntermediateCost>(build_cyclic_eight_copies().0),
        &expected_x,
    );
    let (mut net, expected_x) = build_cyclic_eight_copies();
    check_cyclic(
        factorize_numeric::<SmallestDegree>(&mut net),
        eager_numeric::<SmallestDegree>(build_cyclic_eight_copies().0),
        &expected_x,
    );
}

#[test]
fn lazy_sum_exterior_product_with_non_ordinary_factor_matches_eager() {
    let infinity = || Atom::num(Coefficient::positive_infinity());
    let zero_one: [&[Atom]; 2] = [&[Atom::Zero], &[Atom::num(1)]];
    let one_one: [&[Atom]; 2] = [&[Atom::num(1)], &[Atom::num(1)]];

    // `lazy_sum([0], [1]) ⊗ [∞]` distributes `0 * ∞ + 1 * ∞ = Indeterminate`.
    let cross = assert_matches_eager(|| {
        lazy_sum(&[euc(1, 0)], &zero_one)
            * Net::from_tensor(dense_tensor(&[euc(1, 1)], |_| infinity()))
    });
    let ExecutionResult::Val(cross) = cross.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert!(has_indeterminate(&component(&cross, 0)));

    // Two lazy sums with an infinite scalar also preserve distributed Indeterminate.
    let multi_sum = assert_matches_eager(|| {
        Net::from_scalar(infinity())
            * lazy_sum(&[euc(1, 0)], &one_one)
            * lazy_sum(&[euc(1, 1)], &zero_one)
    });
    let ExecutionResult::Val(multi_sum) = multi_sum.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert!(has_indeterminate(&component(&multi_sum, 0)));

    // Ordinary exact rational lazy sums stay factorized across disconnected factors.
    let ordinary_terms: [&[Atom]; 2] = [&[parse!("x")], &[parse!("y")]];
    let ordinary =
        assert_matches_eager(|| lazy_sum(&[euc(1, 0)], &ordinary_terms) * dense(&[euc(1, 1)], "z"));
    assert_eq!(factor_orders(&ordinary), [1, 1]);

    // A 97-term lazy sum exceeds the default 96-term lazy distribution limit
    // during multi-factor exterior contraction: eager execution materializes
    // the sum to `[1]` before applying `∞`, producing `[∞]` rather than
    // `Indeterminate`.
    let zero_atom = [Atom::Zero];
    let one_atom = [Atom::num(1)];
    let mut over_limit_terms: Vec<&[Atom]> = vec![&zero_atom; 96];
    over_limit_terms.push(&one_atom);
    let over_limit_multi = assert_matches_eager(|| {
        Net::from_scalar(infinity())
            * lazy_sum(&[euc(1, 0)], &over_limit_terms)
            * Net::from_tensor(dense_tensor(&[euc(1, 1)], |_| Atom::num(1)))
    });
    assert_eq!(factor_orders(&over_limit_multi), [1, 1]);
    let ExecutionResult::Val(over_limit_multi) = over_limit_multi.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert!(!has_indeterminate(&component(&over_limit_multi, 0)));
    assert_same_atom(
        &component(&over_limit_multi, 0),
        &infinity(),
        "over-limit multi-factor lazy sum",
    );

    // Without a second factor, `contract_pair` never runs and `contract_scalars`
    // distributes `∞` over all 97 terms, yielding `Indeterminate`.
    let over_limit_single = assert_matches_eager(|| {
        Net::from_scalar(infinity()) * lazy_sum(&[euc(1, 0)], &over_limit_terms)
    });
    let ExecutionResult::Val(over_limit_single) = over_limit_single.materialize().unwrap() else {
        panic!("a rank-one tensor");
    };
    assert!(has_indeterminate(&component(&over_limit_single, 0)));

    // `∞ × lazy_sum([1], [1]) ⊗ sparse([1, 0])`: implicit sparse zero meets `∞`
    // after exterior contraction with the dense sum in eager execution, yielding
    // `[∞, Indeterminate]`. Factorized execution defers to eager instead of
    // skipping the implicit zero.
    let sparse_one_zero = || {
        let structure = OrderedStructure::new(vec![euc(2, 1)]).into_canonical();
        let mut s = SparseTensor::empty(structure, Atom::Zero);
        s.elements.insert(FlatIndex::from(0usize), Atom::num(1));
        Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(s)))
    };
    let inf_sum_sparse = assert_matches_eager(|| {
        Net::from_scalar(infinity()) * lazy_sum(&[euc(1, 0)], &one_one) * sparse_one_zero()
    });
    let ExecutionResult::Val(inf_sum_sparse) = inf_sum_sparse.materialize().unwrap() else {
        panic!("a rank-two tensor");
    };
    assert_same_atom(
        &component(&inf_sum_sparse, 0),
        &infinity(),
        "inf sum sparse entry 0",
    );
    assert!(has_indeterminate(&component(&inf_sum_sparse, 1)));

    // `dense(rank-2 ones) ⊗ sparse([1, 0]) ⊗ dense([∞])`: without lazy sums,
    // eager `MinResultRank` combines the two vectors first (keeping the implicit
    // zero as `0`) whereas left-folding would materialize an explicit `0 * ∞`.
    // Deferring sparse+non-ordinary multi-factor products preserves eager parity
    // across all three strategies.
    let build_sparse_reassoc = || {
        Net::from_tensor(dense_tensor(&[euc(2, 0), euc(2, 3)], |_| Atom::num(1)))
            * sparse_one_zero()
            * Net::from_tensor(dense_tensor(&[euc(1, 2)], |_| infinity()))
    };
    let reassoc = assert_matches_eager(build_sparse_reassoc);
    let ExecutionResult::Val(reassoc) = reassoc.materialize().unwrap() else {
        panic!("a rank-four tensor");
    };
    assert_eq!(reassoc.size().unwrap(), 8);
}

#[test]
fn data_and_mixed_sparse_reassociation_matches_eager() {
    let infinity = || Atom::num(Coefficient::positive_infinity());

    // Same three-factor fixture using `DataTensor<Atom, _>` directly:
    // `dense(rank-2 ones) ⊗ sparse([1, 0]) ⊗ dense([∞])` matches eager
    // `MinResultRank` without introducing `Indeterminate`.
    type DataAtomTensor = DataTensor<Atom, OrderedStructure<LibraryRep>>;
    type DataAtomNet = Network<NetworkStore<DataAtomTensor, Atom>, DummyKey, DummyKey>;
    let build_data_reassoc = || {
        let ones = DenseTensor::from_storage_data(
            vec![Atom::num(1); 4],
            OrderedStructure::new(vec![euc(2, 0), euc(2, 3)]).into_canonical(),
        )
        .unwrap();
        let mut s = SparseTensor::empty(
            OrderedStructure::new(vec![euc(2, 1)]).into_canonical(),
            Atom::Zero,
        );
        s.elements.insert(FlatIndex::from(0usize), Atom::num(1));
        let inf = DenseTensor::from_storage_data(
            vec![infinity()],
            OrderedStructure::new(vec![euc(1, 2)]).into_canonical(),
        )
        .unwrap();
        DataAtomNet::from_tensor(DataTensor::Dense(ones))
            * DataAtomNet::from_tensor(DataTensor::Sparse(s))
            * DataAtomNet::from_tensor(DataTensor::Dense(inf))
    };
    type DataAtomLibTensor = DummyLibraryTensor<DataAtomTensor>;
    type DataAtomLib = DummyLibrary<DataAtomTensor, DummyKey>;
    let data_lib = DataAtomLib::new();
    let mut data_fact_net = build_data_reassoc();
    let data_fact = data_fact_net
        .execute_factorized::<MinResultRank, DataAtomLibTensor, DataAtomLib, Identity>(
            &data_lib, &Identity,
        )
        .unwrap();
    let ExecutionResult::Val(data_mat) = data_fact.materialize().unwrap() else {
        panic!("a rank-four DataTensor");
    };
    let mut data_eager_net = build_data_reassoc();
    data_eager_net
        .execute::<Sequential, MinResultRank, DataAtomLibTensor, DataAtomLib, Identity>(
            &data_lib, &Identity,
        )
        .unwrap();
    let ExecutionResult::Val(data_eager) = data_eager_net.result_tensor(&data_lib).unwrap() else {
        panic!("a rank-four eager DataTensor");
    };
    assert_eq!(data_mat.structure(), data_eager.structure());
    for index in 0..data_mat.size().unwrap() {
        let actual = match &data_mat {
            DataTensor::Dense(dense) => dense.data[index].clone(),
            DataTensor::Sparse(sparse) => sparse
                .elements
                .get(&FlatIndex::from(index))
                .cloned()
                .unwrap_or_else(|| sparse.zero.clone()),
        };
        let expected = match &*data_eager {
            DataTensor::Dense(dense) => dense.data[index].clone(),
            DataTensor::Sparse(sparse) => sparse
                .elements
                .get(&FlatIndex::from(index))
                .cloned()
                .unwrap_or_else(|| sparse.zero.clone()),
        };
        assert_same_atom(&actual, &expected, &format!("DataTensor entry {index}"));
        assert!(!has_indeterminate(&actual));
    }

    // Same three-factor fixture using `ParamOrConcrete<RealOrComplexTensor<f64, _>, _>`
    // with a concrete sparse vector `[1.0, 0.0]` between two parametric dense
    // factors: matches eager `MinResultRank` without introducing `Indeterminate`.
    type MixedRealTensor = ParamOrConcrete<
        RealOrComplexTensor<f64, OrderedStructure<LibraryRep>>,
        OrderedStructure<LibraryRep>,
    >;
    type MixedRealNet = Network<NetworkStore<MixedRealTensor, Atom>, DummyKey, DummyKey>;
    let build_mixed_reassoc = || {
        let ones = ParamOrConcrete::Param(dense_tensor(&[euc(2, 0), euc(2, 3)], |_| Atom::num(1)));
        let mut s = SparseTensor::empty(
            OrderedStructure::new(vec![euc(2, 1)]).into_canonical(),
            0.0f64,
        );
        s.elements.insert(FlatIndex::from(0usize), 1.0f64);
        let concrete_sparse =
            ParamOrConcrete::Concrete(RealOrComplexTensor::Real(DataTensor::Sparse(s)));
        let inf = ParamOrConcrete::Param(dense_tensor(&[euc(1, 2)], |_| infinity()));
        MixedRealNet::from_tensor(ones)
            * MixedRealNet::from_tensor(concrete_sparse)
            * MixedRealNet::from_tensor(inf)
    };
    let mixed_lib = DummyLibrary::<MixedRealTensor, DummyKey>::new();
    let mut mixed_fact_net = build_mixed_reassoc();
    let mixed_fact = mixed_fact_net
        .execute_factorized::<MinResultRank, _, _, _>(&mixed_lib, &Identity)
        .unwrap();
    let ExecutionResult::Val(mixed_mat) = mixed_fact.materialize().unwrap() else {
        panic!("a rank-four MixedRealTensor");
    };
    let mut mixed_eager_net = build_mixed_reassoc();
    mixed_eager_net
        .execute::<Sequential, MinResultRank, _, _, _>(&mixed_lib, &Identity)
        .unwrap();
    let ExecutionResult::Val(mixed_eager) = mixed_eager_net.result_tensor(&mixed_lib).unwrap()
    else {
        panic!("a rank-four eager MixedRealTensor");
    };
    let (ParamOrConcrete::Param(mixed_mat), ParamOrConcrete::Param(mixed_eager)) =
        (mixed_mat, mixed_eager.into_owned())
    else {
        panic!("expected parametric result after contracting with Atom infinity");
    };
    assert_eq!(mixed_mat.structure(), mixed_eager.structure());
    for index in 0..mixed_mat.size().unwrap() {
        let actual = component(&mixed_mat, index);
        let expected = component(&mixed_eager, index);
        assert_same_atom(&actual, &expected, &format!("MixedTensor entry {index}"));
    }
}

#[test]
fn zero_dimension_interleaved_sparse_factors_materialize_without_panicking() {
    let left_structure = OrderedStructure::new(vec![euc(2, 0), euc(2, 2)]).into_canonical();
    let mut left_sparse = SparseTensor::empty(left_structure, Atom::Zero);
    left_sparse
        .elements
        .insert(FlatIndex::from(0usize), parse!("a"));
    let right_structure = OrderedStructure::new(vec![euc(0, 3), euc(2, 1)]).into_canonical();
    let right_sparse = SparseTensor::empty(right_structure, Atom::Zero);

    let build = || {
        Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(
            left_sparse.clone(),
        ))) * Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(
            right_sparse.clone(),
        )))
    };

    let factorized = assert_matches_eager(build);
    assert_eq!(factor_orders(&factorized), [2, 2]);
    let ExecutionResult::Val(materialized) = factorized.materialize().unwrap() else {
        panic!("an empty sparse tensor");
    };
    let DataTensor::Sparse(sparse) = materialized.tensor else {
        panic!("sparse-sparse exterior product should stay sparse");
    };
    assert!(sparse.elements.is_empty());
    assert_eq!(sparse.size().unwrap(), 0);
}

#[test]
fn standalone_rank_zero_tensor_leaf_preserves_storage_kind() {
    let sparse_result = assert_matches_eager(|| sparse(&[], "s"));
    assert_eq!(product(&sparse_result).factors().len(), 1);
    assert!(product(&sparse_result).scale().is_none());
    assert_eq!(product(&sparse_result).layout().order(), 0);
    let ExecutionResult::Val(materialized) = sparse_result.materialize().unwrap() else {
        panic!("a sparse scalar tensor");
    };
    assert!(matches!(materialized.tensor, DataTensor::Sparse(_)));

    let dense_result =
        assert_matches_eager(|| Net::from_tensor(dense_tensor(&[], |_| parse!("c0"))));
    assert_eq!(product(&dense_result).factors().len(), 1);
    assert!(product(&dense_result).scale().is_none());
    let ExecutionResult::Val(materialized) = dense_result.materialize().unwrap() else {
        panic!("a dense scalar tensor");
    };
    assert!(matches!(materialized.tensor, DataTensor::Dense(_)));
    assert_same_atom(
        &component(&materialized, 0),
        &parse!("c0"),
        "rank-zero leaf",
    );
}

/// Current and peak resident set sizes in KiB, after resetting the peak.
struct ResidentMemory {
    baseline_kib: u64,
}

impl ResidentMemory {
    fn reset() -> Option<Self> {
        fs::write("/proc/self/clear_refs", "5").ok()?;
        Some(Self {
            baseline_kib: status_kib("VmRSS:")?,
        })
    }

    fn peak_growth_kib(&self) -> Option<u64> {
        Some(status_kib("VmHWM:")?.saturating_sub(self.baseline_kib))
    }
}

fn status_kib(field: &str) -> Option<u64> {
    fs::read_to_string("/proc/self/status")
        .ok()?
        .lines()
        .find_map(|line| line.strip_prefix(field))?
        .trim()
        .strip_suffix("kB")?
        .trim()
        .parse()
        .ok()
}

fn format_kib(value: Option<u64>) -> String {
    value.map_or_else(|| "unavailable".to_string(), |value| format!("{value} KiB"))
}

#[test]
#[ignore = "micro-benchmark; run with --run-ignored only --no-capture"]
fn factorized_execution_benchmark() {
    let names = ["bench_a", "bench_b", "bench_c", "bench_d"];
    let lib = Lib::new();
    // The first round registers symbols and warms allocator arenas; it is not
    // reported.
    for (components, report) in [(3, false), (3, true), (4, true)] {
        let build = || {
            let mut network = dense(&[euc(4, 0), euc(4, 1)], names[0]);
            for (component, name) in names.iter().enumerate().take(components).skip(1) {
                network *= dense(&[euc(4, 2 * component), euc(4, 2 * component + 1)], name);
            }
            network
        };

        let memory = ResidentMemory::reset();
        let start = Instant::now();
        let mut net = build();
        let factorized = net
            .execute_factorized::<MinResultRank, _, _, _>(&lib, &Identity)
            .unwrap();
        let factorized_time = start.elapsed();
        let factorized_memory = memory.as_ref().and_then(ResidentMemory::peak_growth_kib);
        assert_eq!(product(&factorized).factors().len(), components);

        let start = Instant::now();
        let ExecutionResult::Val(materialized) = factorized.materialize().unwrap() else {
            panic!("an exterior product");
        };
        let materialize_time = start.elapsed();
        drop(net);

        let memory = ResidentMemory::reset();
        let start = Instant::now();
        let mut eager = build();
        eager
            .execute::<Sequential, MinResultRank, _, _, _>(&lib, &Identity)
            .unwrap();
        let ExecutionResult::Val(expected) = eager.result_tensor(&lib).unwrap() else {
            panic!("an exterior product");
        };
        let expected = Cow::into_owned(expected);
        let eager_time = start.elapsed();
        let eager_memory = memory.as_ref().and_then(ResidentMemory::peak_growth_kib);

        assert_same_tensor(&materialized, &expected);
        if !report {
            continue;
        }
        eprintln!(
            "factorized_benchmark components={components} entries={} \
             factorized_ms={:.3} factorized_peak_rss_growth={} \
             materialize_ms={:.3} eager_ms={:.3} eager_peak_rss_growth={}",
            expected.size().unwrap(),
            factorized_time.as_secs_f64() * 1000.0,
            format_kib(factorized_memory),
            materialize_time.as_secs_f64() * 1000.0,
            eager_time.as_secs_f64() * 1000.0,
            format_kib(eager_memory),
        );
    }
}
