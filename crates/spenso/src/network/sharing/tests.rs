use super::*;

use std::cell::{Cell, RefCell};
use std::fs;
use std::time::{Duration, Instant};

use symbolica::atom::FunctionBuilder;
use symbolica::coefficient::Coefficient;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::id::AliasedAtom;
use symbolica::{function, parse, symbol};

use crate::network::graph::{NetworkLeaf, NetworkNode};
use crate::network::library::panicing::ErroringLibrary;
use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
use crate::network::library::{DummyKey, DummyLibrary, FunctionLibrary, FunctionLibraryError};
use crate::network::parsing::ShadowedStructure;
use crate::network::store::TensorScalarStore;
use crate::network::tags::SPENSO_TAG;
use crate::network::{ExecutionResult, MinResultRank, SmallestDegree};
use crate::structure::abstract_index::AbstractIndex;
use crate::structure::concrete_index::FlatIndex;
use crate::structure::representation::{Euclidean, LibraryRep, LibrarySlot, Minkowski, RepName};
use crate::structure::slot::IsAbstractSlot;
use crate::structure::{OrderedStructure, TensorStructure};
use crate::tensors::data::{DenseTensor, SparseTensor};

type Tensor = ParamTensor<OrderedStructure<LibraryRep>>;
type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
type Lib = DummyLibrary<Tensor, DummyKey>;
type LibraryTensor = ParamTensor<ExplicitKey<AbstractIndex>>;
type LibraryNet = Network<
    NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
    ExplicitKey<AbstractIndex>,
    DummyKey,
>;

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

/// A dense tensor whose component at flat position `i` is `entry(i)`.
fn dense_tensor(slots: &[LibrarySlot<AbstractIndex>], entry: impl Fn(usize) -> Atom) -> Tensor {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    let size = structure.size().unwrap();
    ParamTensor::composite(DataTensor::Dense(DenseTensor {
        data: (0..size).map(entry).collect(),
        structure,
    }))
}

/// A sparse tensor storing `entry(i)` at the flat positions in `stored`.
fn sparse_tensor(
    slots: &[LibrarySlot<AbstractIndex>],
    stored: impl IntoIterator<Item = usize>,
    entry: impl Fn(usize) -> Atom,
) -> Tensor {
    let structure = OrderedStructure::new(slots.to_vec()).into_canonical();
    let mut sparse = SparseTensor::empty(structure, Atom::Zero);
    for index in stored {
        sparse.elements.insert(FlatIndex::from(index), entry(index));
    }
    ParamTensor::composite(DataTensor::Sparse(sparse))
}

/// A symbolic entry `name(i) + x * name(i + 1)` with distinct parameters per
/// tensor, so contractions form sums of products of sums.
fn entry(name: &str) -> impl Fn(usize) -> Atom + '_ {
    move |index| {
        let tensor = symbol!(name);
        function!(tensor, index as i64) + parse!("x") * function!(tensor, index as i64 + 1)
    }
}

fn dense(slots: &[LibrarySlot<AbstractIndex>], name: &str) -> Net {
    Net::from_tensor(dense_tensor(slots, entry(name)))
}

fn lib() -> Lib {
    Lib::new()
}

/// The result of an executed network as its flat list of components.
struct Output {
    slots: Vec<LibrarySlot<AbstractIndex>>,
    components: Vec<Atom>,
}

fn output(net: &Net) -> Output {
    if net.state.is_scalar() {
        let scalar: Atom = net.result_scalar().unwrap().into();
        return Output {
            slots: Vec::new(),
            components: vec![scalar],
        };
    }
    let tensor = match net.result_tensor(&lib()).unwrap() {
        ExecutionResult::Val(tensor) => tensor.into_owned(),
        ExecutionResult::One => {
            return Output {
                slots: Vec::new(),
                components: vec![Atom::num(1)],
            };
        }
        ExecutionResult::Zero => {
            return Output {
                slots: Vec::new(),
                components: vec![Atom::Zero],
            };
        }
    };
    let size = tensor.size().unwrap();
    let components = (0..size)
        .map(|index| match &tensor.tensor {
            DataTensor::Dense(dense) => dense.data[index].clone(),
            DataTensor::Sparse(sparse) => sparse
                .elements
                .get(&FlatIndex::from(index))
                .cloned()
                .unwrap_or_else(|| sparse.zero.clone()),
        })
        .collect();
    Output {
        slots: tensor.external_structure(),
        components,
    }
}

fn assert_equal_values(actual: &Atom, expected: &Atom, context: &str) {
    assert_eq!(
        (actual - expected).expand(),
        Atom::Zero,
        "{context}: {actual} differs from {expected}"
    );
}

fn encoded_bytes(atoms: impl IntoIterator<Item = Atom>) -> usize {
    atoms
        .into_iter()
        .map(|atom| atom.as_view().get_byte_size())
        .sum()
}

/// Shared output components and the definitions their aliases register.
struct SharedRun {
    net: Net,
    aliases: ScalarAliases,
    stats: ComponentSharingStats,
    output: Output,
}

impl SharedRun {
    fn definitions(&self) -> Vec<Atom> {
        let (_, definitions) = self
            .net
            .aliased_atom(&self.aliases, Atom::Zero)
            .into_inner_with_aliases();
        definitions.into_values().collect()
    }

    fn shared_bytes(&self) -> usize {
        encoded_bytes(self.output.components.iter().cloned()) + encoded_bytes(self.definitions())
    }
}

fn run_eager<C>(build: &impl Fn() -> Net) -> Output
where
    C: ContractionStrategy<NetworkStore<Tensor, Atom>, Lib, DummyKey, DummyKey, AbstractIndex>,
{
    let mut net = build();
    net.execute::<Sequential, C, _, _, _>(&lib(), &ErroringLibrary::<DummyKey>::new())
        .unwrap();
    output(&net)
}

fn run_shared<C>(build: &impl Fn() -> Net, policy: &ComponentSharingPolicy) -> SharedRun
where
    C: for<'a> ContractionStrategy<
            SharingStore<'a, Tensor>,
            Lib,
            DummyKey,
            DummyKey,
            AbstractIndex,
        >,
{
    let mut net = build();
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<C, _, _>(
            &lib(),
            &ErroringLibrary::<DummyKey>::new(),
            policy,
            &mut aliases,
        )
        .unwrap();
    let output = output(&net);
    SharedRun {
        net,
        aliases,
        stats,
        output,
    }
}

/// Every resolved shared component equals its eager counterpart, both
/// through `resolve_scalar_aliases` and through the `Atom::Zero`-rooted alias
/// registration that GammaLoop uses.
fn assert_parity(name: &str, eager: &Output, shared: &SharedRun) {
    assert_eq!(eager.slots, shared.output.slots, "{name}: result slots");
    assert_eq!(
        eager.components.len(),
        shared.output.components.len(),
        "{name}: component count"
    );
    let (_, definitions) = shared
        .net
        .aliased_atom(&shared.aliases, Atom::Zero)
        .into_inner_with_aliases();
    for (index, (expected, actual)) in eager
        .components
        .iter()
        .zip(&shared.output.components)
        .enumerate()
    {
        let context = format!("{name}[{index}]");
        let resolved = shared
            .net
            .resolve_scalar_aliases(&shared.aliases, actual.clone());
        assert!(!resolved.contains_symbol(SPENSO_TAG.scalar), "{context}");
        assert_equal_values(&resolved, expected, &context);

        let mut registered = AliasedAtom::from(actual.clone());
        for (handle, definition) in &definitions {
            registered.register_alias(handle.clone(), definition.clone());
        }
        assert_equal_values(&registered.into_inner(), expected, &context);
    }
}

/// A named network shape for differential execution tests.
struct Case {
    name: &'static str,
    build: Box<dyn Fn() -> Net>,
}

impl Case {
    fn new(name: &'static str, build: impl Fn() -> Net + 'static) -> Self {
        Self {
            name,
            build: Box::new(build),
        }
    }
}

fn cases() -> Vec<Case> {
    let [a, b, c, d, e] = [1, 2, 3, 4, 5].map(|index| euc(3, index));
    let [m, n, o] = [11, 12, 13].map(|index| mink(4, index));
    vec![
        Case::new("dense matrix chain", move || {
            dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c, d], "C") * dense(&[d, e], "D")
        }),
        Case::new("matrix vector chain", || matrix_chain(3, 5)),
        Case::new("scalar output", move || {
            dense(&[a], "v") * dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c], "w")
        }),
        Case::new("closed trace", move || {
            dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c, a], "C")
        }),
        Case::new("self loop", move || {
            Net::from_tensor(dense_tensor(&[a, a, b], entry("T"))) * dense(&[b, c], "B")
        }),
        Case::new("tensor sum", move || {
            (dense(&[a, b], "A") * dense(&[b, c], "B") + dense(&[a, c], "S"))
                * dense(&[c, d], "C")
                * dense(&[d, e], "D")
        }),
        Case::new("scaled tensor", move || {
            Net::from_scalar(parse!("s1 + s2 * y + s3 * y^2"))
                * dense(&[a, b], "A")
                * dense(&[b, c], "B")
                * dense(&[c, d], "C")
        }),
        Case::new("negated difference", move || {
            dense(&[a, b], "A") * dense(&[b, c], "B") - dense(&[a, d], "C") * dense(&[d, c], "D")
        }),
        Case::new("minkowski metric", move || {
            dense(&[m, n], "P") * dense(&[n, o], "Q") * dense(&[o], "r") * dense(&[m], "q")
        }),
        Case::new("sparse and dense", move || {
            Net::from_tensor(sparse_tensor(&[a, b], [0, 4, 5, 7], entry("S")))
                * dense(&[b, c], "B")
                * Net::from_tensor(sparse_tensor(&[c, d], [1, 3, 8], entry("R")))
                * dense(&[d, e], "D")
        }),
    ]
}

#[test]
fn shared_execution_resolves_to_eager_execution() {
    for policy in [
        ComponentSharingPolicy::new(0),
        ComponentSharingPolicy::new(48),
        ComponentSharingPolicy::default(),
    ] {
        for Case { name, build } in cases() {
            let context = format!("{name} (min_bytes {})", policy.min_bytes);
            let eager = run_eager::<SmallestDegree>(&build);
            assert_parity(
                &context,
                &eager,
                &run_shared::<SmallestDegree>(&build, &policy),
            );
            let eager = run_eager::<MinResultRank>(&build);
            assert_parity(
                &format!("{context} by result rank"),
                &eager,
                &run_shared::<MinResultRank>(&build, &policy),
            );
        }
    }
}

#[test]
fn multi_step_contractions_share_intermediate_components() {
    let [a, b, c, d, e, f] = [1, 2, 3, 4, 5, 6].map(|index| euc(3, index));
    let build = move || {
        dense(&[a, b], "A")
            * dense(&[b, c], "B")
            * dense(&[c, d], "C")
            * dense(&[d, e], "D")
            * dense(&[e, f], "E")
    };
    let policy = ComponentSharingPolicy::new(32);
    let eager = run_eager::<SmallestDegree>(&build);
    let shared = run_shared::<SmallestDegree>(&build, &policy);
    assert_parity("matrix chain", &eager, &shared);

    let eager_bytes = encoded_bytes(eager.components.iter().cloned());
    let shared_bytes = shared.shared_bytes();
    assert!(shared.stats.retained > 0, "{:?}", shared.stats);
    assert_eq!(shared.aliases.shared_aliases(), shared.stats.retained);
    assert_eq!(shared.definitions().len(), shared.stats.retained);
    assert!(
        2 * shared_bytes < eager_bytes,
        "shared {shared_bytes} bytes against eager {eager_bytes} bytes"
    );
}

fn fresh_interner(policy: &ComponentSharingPolicy) -> ComponentInterner<'_> {
    ComponentInterner::new(policy, &ScalarAliases::default(), &[], &AHashSet::new())
}

/// The body of the introduced definition behind the internal handle `handle`.
fn definition_body<'a>(interner: &'a ComponentInterner<'_>, handle: &Atom) -> &'a Atom {
    let (run, index) =
        tags::shared_definition_index(handle.as_view()).expect("an internal definition handle");
    assert_eq!(run, interner.run);
    &interner.definitions[index].body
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

#[test]
fn signs_and_rational_factors_reuse_one_definition() {
    let policy = ComponentSharingPolicy::new(16);
    let mut interner = fresh_interner(&policy);
    let run = interner.run;
    let body = parse!("a1 + a2 * x + a3 * x^2 + a4 * y");

    // Top-level sums split off their sign and rational content, including a
    // content of one.
    let plain = interner.share(&[], body.clone());
    let split = tags::shared_definition(run, 0);
    assert_eq!(plain, split);
    for factor in [parse!("-1"), parse!("-2"), parse!("3"), parse!("1/2")] {
        let shared = interner.share(&[], (&factor * &body).expand());
        assert_eq!(shared, &factor * &split, "{factor}");
    }
    assert_eq!(interner.stats.definitions, 1);
    assert_eq!(interner.stats.reused, 4);

    // Opposite contributions cancel without resolving their definitions.
    let negated = interner.share(&[], (-&body).expand());
    assert_eq!(&plain + &negated, Atom::Zero);

    // Sums below a coefficient keep their structure as verbatim definitions.
    let verbatim = tags::shared_definition(run, 1);
    assert_eq!(interner.share(&[], -body.clone()), -verbatim.clone());
    assert_eq!(
        interner.share(&[], Atom::num(2) * &body),
        Atom::num(2) * &verbatim
    );
    assert_eq!(interner.stats.definitions, 2);

    // Small atoms, numbers, variables and handles stay unchanged.
    for atom in [
        parse!("a1 + a2"),
        Atom::num(7),
        parse!("x"),
        tags::scalar_store_alias(5),
        split.clone(),
    ] {
        assert_eq!(interner.share(&[], atom.clone()), atom);
    }
    assert_eq!(interner.stats.definitions, 2);
    for (handle, kind) in [
        (&split, DefinitionKind::SplitSum),
        (&verbatim, DefinitionKind::Verbatim),
    ] {
        assert_eq!(definition_body(&interner, handle), &body);
        let (definition, actual) = interner.definition(handle.as_view()).unwrap();
        assert_eq!(actual, kind);
        assert!(matches!(definition, DefinitionRef::Current(_)));
    }
}

#[test]
fn opposite_distributed_sums_share_one_definition() {
    let policy = ComponentSharingPolicy::new(0);
    let mut interner = fresh_interner(&policy);
    let sum = interner.share(&[], parse!("x + y"));
    let opposite = interner.share(&[], parse!("-x - y"));
    assert_eq!(interner.stats.definitions, 1);
    assert_eq!(opposite, -sum.clone());
    assert_eq!(&sum + &opposite, Atom::Zero);

    // Through execution, the opposite sums cancel before resolution.
    let build = || {
        vector(&[parse!("x + y"), parse!("x + z")]) + vector(&[parse!("-x - y"), parse!("-x - z")])
    };
    let eager = run_eager::<SmallestDegree>(&build);
    let shared = run_shared::<SmallestDegree>(&build, &policy);
    assert_parity("opposite sums", &eager, &shared);
    assert_eq!(shared.output.components, vec![Atom::Zero, Atom::Zero]);
    assert_eq!(shared.stats.retained, 0, "{:?}", shared.stats);
}

#[test]
fn sum_content_extracts_only_exact_rational_content() {
    let content = |sum: &Atom| {
        let AtomView::Add(add) = sum.as_view() else {
            panic!("{sum} is not a sum")
        };
        sum_content(add).map(|content| (Atom::num(content.factor), content.body))
    };

    let large = parse!("2^70");
    for (sum, factor, body) in [
        (parse!("x + y"), Atom::num(1), parse!("x + y")),
        (parse!("2 + x"), Atom::num(1), parse!("2 + x")),
        (parse!("2*x + 3*y"), Atom::num(1), parse!("2*x + 3*y")),
        (parse!("-x - y"), Atom::num(-1), parse!("x + y")),
        (parse!("2*x + 4*y"), Atom::num(2), parse!("x + 2*y")),
        (parse!("-2*x - 4*y"), Atom::num(-2), parse!("x + 2*y")),
        (parse!("3*x + 6*y"), Atom::num(3), parse!("x + 2*y")),
        (parse!("x/2 + y/3"), parse!("1/6"), parse!("3*x + 2*y")),
        (
            &large * parse!("x") + &large * parse!("2*y"),
            large.clone(),
            parse!("x + 2*y"),
        ),
    ] {
        assert_eq!(content(&sum), Some((factor, body)), "{sum}");
    }

    // Inexact or incompatible coefficient domains are never divided.
    for sum in [
        Atom::num(2) + finite(3) * parse!("x"),
        Atom::num(2.5) + parse!("x"),
        Atom::num(2.5) * parse!("x") + Atom::num(5.0) * parse!("y"),
    ] {
        assert!(content(&sum).is_none(), "{sum}");
    }

    let policy = ComponentSharingPolicy::new(0);
    let mut interner = fresh_interner(&policy);
    for (sum, kind) in [
        (
            Atom::num(2) + finite(3) * parse!("x"),
            DefinitionKind::Verbatim,
        ),
        (Atom::num(2.5) + parse!("x"), DefinitionKind::Verbatim),
        (parse!("2 + x"), DefinitionKind::SplitSum),
    ] {
        let shared = interner.share(&[], sum.clone());
        assert_eq!(definition_body(&interner, &shared), &sum);
        assert_eq!(interner.definition(shared.as_view()).unwrap().1, kind);
    }

    // A content whose body falls below the threshold keeps the sum whole.
    let sum = &large * parse!("x") + &large * parse!("y");
    let policy = ComponentSharingPolicy::new(sum.as_view().get_byte_size());
    let mut interner = fresh_interner(&policy);
    let shared = interner.share(&[], sum.clone());
    assert_eq!(definition_body(&interner, &shared), &sum);
    assert_eq!(
        interner.definition(shared.as_view()).unwrap().1,
        DefinitionKind::Verbatim
    );
}

#[test]
fn cancelling_contractions_vanish_before_resolution() {
    let [a, b, c] = [1, 2, 3].map(|index| euc(3, index));
    let build = move || {
        dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c], "v")
            - dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c], "v")
    };
    let policy = ComponentSharingPolicy::new(16);
    let eager = run_eager::<SmallestDegree>(&build);
    let shared = run_shared::<SmallestDegree>(&build, &policy);
    assert_parity("cancellation", &eager, &shared);
    for component in &shared.output.components {
        assert_eq!(component, &Atom::Zero);
    }
}

#[test]
fn protected_symbols_stay_visible() {
    let theta = symbol!("theta");
    let [a, b, c] = [1, 2, 3].map(|index| euc(3, index));
    let guarded = |name: &'static str| {
        move |index: usize| {
            let tensor = symbol!(name);
            function!(theta, function!(tensor, index as i64)) * function!(tensor, index as i64 + 1)
                + parse!("x") * function!(tensor, index as i64 + 2)
        }
    };
    let build = move || {
        Net::from_tensor(dense_tensor(&[a, b], guarded("G")))
            * dense(&[b, c], "B")
            * dense(&[c], "v")
    };
    let policy = ComponentSharingPolicy::new(16).with_protected([theta]);
    let eager = run_eager::<SmallestDegree>(&build);
    let shared = run_shared::<SmallestDegree>(&build, &policy);
    assert_parity("protected", &eager, &shared);
    assert!(shared.stats.definitions > 0, "{:?}", shared.stats);
    for definition in shared.definitions() {
        assert!(!definition.contains_symbol(theta), "{definition}");
    }
    for component in &shared.output.components {
        assert!(component.contains_symbol(theta), "{component}");
    }
}

/// Differentiates every component and nonzero sparse default with respect to
/// `x`, recording whether an argument still contained a scalar-store handle.
struct Derivative {
    saw_handle: Cell<bool>,
}

impl Derivative {
    fn new() -> Self {
        Self {
            saw_handle: Cell::new(false),
        }
    }

    fn derive(&self, atom: Atom) -> Atom {
        if atom.contains_symbol(SPENSO_TAG.scalar) {
            self.saw_handle.set(true);
        }
        atom.derivative(symbol!("x"))
    }
}

impl FunctionLibrary<Tensor, Atom> for Derivative {
    type Key = DummyKey;

    fn apply(
        &self,
        _: &DummyKey,
        mut tensor: Tensor,
    ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
        tensor.for_each_symbolic_atom_mut(|atom| {
            *atom = self.derive(mem::take(atom));
        });
        Ok(tensor)
    }

    fn apply_scalar(
        &self,
        _: &DummyKey,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        Ok(self.derive(scalar))
    }
}

#[test]
fn function_callbacks_observe_resolved_arguments() {
    let [a, b, c, d, e] = [1, 2, 3, 4, 5].map(|index| euc(3, index));
    // A tensor and a scalar callback argument, both multi-step contractions.
    let build = move || {
        (dense(&[a, b], "A") * dense(&[b, c], "B") * dense(&[c, d], "C")).fun(DummyKey {})
            * dense(&[d], "v")
            + (dense(&[e], "u") * dense(&[e, b], "A") * dense(&[b], "w")).fun(DummyKey {})
                * dense(&[a, d], "C")
                * dense(&[d], "v")
    };
    let policy = ComponentSharingPolicy::new(16);

    let unshared = Derivative::new();
    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &unshared)
        .unwrap();

    let sharing = Derivative::new();
    let mut net = build();
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(&lib(), &sharing, &policy, &mut aliases)
        .unwrap();
    assert!(stats.definitions > 0, "{stats:?}");
    assert!(!sharing.saw_handle.get());
    assert!(!unshared.saw_handle.get());
    assert_parity(
        "derivative",
        &output(&eager),
        &SharedRun {
            output: output(&net),
            net,
            aliases,
            stats,
        },
    );
}

#[test]
fn finalization_counts_uses_across_every_component() {
    let a = euc(2, 1);
    let mut net = Net::from_tensor(dense_tensor(&[a], |_| Atom::Zero));
    let caller_body = parse!("k1 + k2");
    let caller = net.store.add_scalar(caller_body.clone());
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    assert!(aliases.is_aliased(caller));

    let policy = ComponentSharingPolicy::new(0);
    let mut executor = SharingStore::new(&mut net.store, &policy, &aliases);
    let mut define = |body: Atom| {
        executor
            .interner
            .define(&executor.store.scalar, body, DefinitionKind::Verbatim)
    };
    let h4 = define(parse!("p4 + q4"));
    let h1 = define(parse!("p1 + q1") * &h4);
    let h5 = define(parse!("p5 + q5"));
    let h2 = define(&h5 * parse!("p2") + &h5 * parse!("q2"));
    let h6 = define(parse!("p6 + q6"));
    // `p3 h6` is unreachable from the result.
    let _ = define(parse!("p3") * &h6);
    let component0 = parse!("x") * &h1 + parse!("y") * &h2;
    let component1 = parse!("z") * &h1 + tags::scalar_store_alias(caller);
    let DataTensor::Dense(dense) = &mut executor.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    dense.data = vec![component0, component1];
    // Introduced definitions stay outside the scalar store until finished.
    assert_eq!(executor.store.scalar, vec![caller_body.clone()]);

    let stats = executor.finish(&mut net.graph, &mut aliases);
    assert_eq!(
        stats,
        ComponentSharingStats {
            definitions: 6,
            reused: 0,
            inlined: 2,
            pruned: 2,
            retained: 2,
        }
    );
    assert_eq!(aliases.shared_aliases(), 2);
    // Retained definitions take the next free indices in definition order.
    let (i1, i5) = (caller + 1, caller + 2);
    let (h1, h5) = (tags::scalar_store_alias(i1), tags::scalar_store_alias(i5));
    assert_eq!(net.store.scalar.len(), 3);
    for index in [caller, i1, i5] {
        assert!(aliases.is_aliased(index), "alias {index}");
    }
    assert_eq!(net.store.scalar[caller], caller_body);
    // The single use of `h4` moves into the retained definition of `h1`.
    assert_eq!(net.store.scalar[i1], parse!("(p1 + q1) * (p4 + q4)"));
    assert_eq!(net.store.scalar[i5], parse!("p5 + q5"));

    let DataTensor::Dense(dense) = &net.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    let [component0, component1] = [&dense.data[0], &dense.data[1]];
    // `h2` is used once, so its body, which uses `h5` twice, replaces it.
    assert_eq!(
        component0,
        &(parse!("x") * &h1 + parse!("y") * (&h5 * parse!("p2") + &h5 * parse!("q2")))
    );
    assert_eq!(
        component1,
        &(parse!("z") * &h1 + tags::scalar_store_alias(caller))
    );

    let (_, definitions) = net
        .aliased_atom(&aliases, Atom::Zero)
        .into_inner_with_aliases();
    assert_eq!(definitions.len(), 3);
    for handle in [&h1, &h5, &tags::scalar_store_alias(caller)] {
        assert!(definitions.contains_key(handle), "{handle}");
    }
    let p1 = parse!("(p1 + q1) * (p4 + q4)");
    let expected0 = parse!("x") * &p1 + parse!("y") * parse!("(p5 + q5) * (p2 + q2)");
    let expected1 = parse!("z") * &p1 + &caller_body;
    for (component, expected) in [(component0, expected0), (component1, expected1)] {
        let resolved = net.resolve_scalar_aliases(&aliases, component.clone());
        assert_equal_values(&resolved, &expected, "resolved");
        let registered = net.aliased_atom(&aliases, component.clone()).into_inner();
        assert_equal_values(&registered, &expected, "registered");
    }
}

#[test]
fn caller_aliases_survive_shared_execution() {
    let [a, b, c] = [1, 2, 3].map(|index| euc(3, index));
    let build = move || {
        Net::from_scalar(parse!("s1 + s2 * y + s3 * y^2 + s4 * y^3"))
            * dense(&[a, b], "A")
            * dense(&[b, c], "B")
            * dense(&[c], "v")
    };
    let eager = run_eager::<SmallestDegree>(&build);

    let mut net = build();
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    let callers = aliases.aliased_indices().collect::<Vec<_>>();
    let caller_bodies = callers
        .iter()
        .map(|&index| net.store.scalar[index].clone())
        .collect::<Vec<_>>();
    assert!(!callers.is_empty());
    let policy = ComponentSharingPolicy::new(16);
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &ErroringLibrary::<DummyKey>::new(),
            &policy,
            &mut aliases,
        )
        .unwrap();
    for (&index, body) in callers.iter().zip(&caller_bodies) {
        assert!(aliases.is_aliased(index));
        assert_eq!(&net.store.scalar[index], body);
    }
    let (_, definitions) = net
        .aliased_atom(&aliases, Atom::Zero)
        .into_inner_with_aliases();
    assert_eq!(definitions.len(), callers.len() + stats.retained);
    for (&index, body) in callers.iter().zip(&caller_bodies) {
        assert_eq!(
            definitions.get(&tags::scalar_store_alias(index)),
            Some(body)
        );
    }
    let output = output(&net);
    assert_parity(
        "caller aliases",
        &eager,
        &SharedRun {
            net,
            aliases,
            stats,
            output,
        },
    );
}

/// A vector whose components are `entries`.
fn vector(entries: &[Atom]) -> Net {
    Net::from_tensor(dense_tensor(&[euc(entries.len(), 1)], |index| {
        entries[index].clone()
    }))
}

/// Returns every argument unchanged and records each atom it receives,
/// including nonzero sparse defaults.
struct Recorder {
    seen: RefCell<Vec<Atom>>,
}

impl Recorder {
    fn new() -> Self {
        Self {
            seen: RefCell::new(Vec::new()),
        }
    }
}

impl<T: SymbolicComponents> FunctionLibrary<T, Atom> for Recorder {
    type Key = DummyKey;

    fn apply(&self, _: &DummyKey, mut tensor: T) -> Result<T, FunctionLibraryError<DummyKey>> {
        tensor.for_each_symbolic_atom_mut(|atom| self.seen.borrow_mut().push(atom.clone()));
        Ok(tensor)
    }

    fn apply_scalar(
        &self,
        _: &DummyKey,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        self.seen.borrow_mut().push(scalar.clone());
        Ok(scalar)
    }
}

#[test]
fn literal_handles_never_acquire_definitions() {
    let policy = ComponentSharingPolicy::new(0);
    let literal = tags::scalar_store_alias(0);
    let cyclic = parse!("x") + &literal;
    let entries = [
        cyclic.clone(),
        cyclic,
        parse!("x + y"),
        parse!("x + y"),
        literal,
    ];
    let recorder = Recorder::new();
    let mut net = vector(&entries).fun(DummyKey {});
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(&lib(), &recorder, &policy, &mut aliases)
        .unwrap();

    // The callback observes the literal handle, never a definition cycle.
    assert_eq!(recorder.seen.borrow().as_slice(), entries.as_slice());
    assert_eq!(stats.retained, 2, "{stats:?}");
    assert!(!aliases.is_aliased(0));
    assert_eq!(net.store.scalar[0], Atom::Zero);
    let output = output(&net);
    for (component, expected) in output.components.iter().zip(&entries) {
        let resolved = net.resolve_scalar_aliases(&aliases, component.clone());
        assert_eq!(&resolved, expected);
        let registered = net.aliased_atom(&aliases, component.clone()).into_inner();
        assert_eq!(&registered, expected);
    }
}

#[test]
fn handles_in_caller_definitions_and_huge_handles_stay_reserved() {
    let huge = tags::scalar_store_alias(1_000_000_000);
    let entries = [
        parse!("x + y"),
        parse!("x + y"),
        parse!("z") + &huge,
        parse!("z") + &huge,
    ];
    let mut net = vector(&entries);
    let caller_body = parse!("w") + tags::scalar_store_alias(2);
    let caller = net.store.add_scalar(caller_body.clone());
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &ErroringLibrary::<DummyKey>::new(),
            &ComponentSharingPolicy::new(0),
            &mut aliases,
        )
        .unwrap();

    assert_eq!(stats.retained, 2, "{stats:?}");
    assert_eq!(net.store.scalar[caller], caller_body);
    // Index 2 belongs to the literal handle in the caller definition, so one
    // tombstone fills it; the huge handle reserves no range.
    assert!(!aliases.is_aliased(2));
    assert_eq!(net.store.scalar[2], Atom::Zero);
    assert_eq!(net.store.scalar.len(), 4);
    for (component, expected) in output(&net).components.iter().zip(&entries) {
        let resolved = net.resolve_scalar_aliases(&aliases, component.clone());
        assert_eq!(&resolved, expected);
    }
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, tags::scalar_store_alias(caller)),
        caller_body
    );
}

#[test]
fn repeated_execution_resolves_earlier_definitions_for_callbacks() {
    let policy = ComponentSharingPolicy::new(0);
    let sum = parse!("x + y");
    let mut net = vector(&[sum.clone(), sum.clone()]);
    let mut aliases = ScalarAliases::default();
    let first = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &ErroringLibrary::<DummyKey>::new(),
            &policy,
            &mut aliases,
        )
        .unwrap();
    assert_eq!(first.retained, 1, "{first:?}");
    let index = aliases
        .aliased_indices()
        .next()
        .expect("a retained definition");
    let handle = tags::scalar_store_alias(index);
    assert_eq!(
        output(&net).components,
        vec![handle.clone(), handle.clone()]
    );

    // A later sharing interner reuses the earlier definition.
    let mut interner =
        ComponentInterner::new(&policy, &aliases, &net.store.scalar, &AHashSet::new());
    assert_eq!(interner.share(&net.store.scalar, sum.clone()), handle);
    assert_eq!(interner.stats.reused, 1);

    let mut net = net.fun(DummyKey {});
    let derivative = Derivative::new();
    let second = net
        .execute_with_sharing::<SmallestDegree, _, _>(&lib(), &derivative, &policy, &mut aliases)
        .unwrap();
    assert!(!derivative.saw_handle.get());
    assert_eq!(output(&net).components, vec![Atom::num(1), Atom::num(1)]);
    assert_eq!(second.definitions, 0, "{second:?}");
    // The earlier definition survives for atoms kept from the first call.
    assert_eq!(aliases.shared_aliases(), 1);
    assert!(aliases.is_aliased(index));
    assert_eq!(net.resolve_scalar_aliases(&aliases, handle), sum);
}

fn sparse_default(tensor: &Tensor) -> &Atom {
    let DataTensor::Sparse(sparse) = &tensor.tensor else {
        panic!("sparse test tensor")
    };
    &sparse.zero
}

#[test]
fn sparse_defaults_are_resolved_counted_and_inlined() {
    let policy = ComponentSharingPolicy::new(0);
    let big = parse!("p1 + p2 * x + p3 * x^2");
    let mut tensor = sparse_tensor(&[euc(3, 1)], [0], |_| parse!("q"));
    let DataTensor::Sparse(sparse) = &mut tensor.tensor else {
        panic!("sparse test tensor")
    };
    sparse.zero = Atom::num(1);
    let mut net = Net::from_tensor(tensor);
    let mut aliases = ScalarAliases::default();
    let mut executor = SharingStore::new(&mut net.store, &policy, &aliases);
    assert_eq!(sparse_default(&executor.store.tensors[0]), &Atom::num(1));

    // Scaling by an interned scalar moves its handle into the default.
    let handle = executor.interner.define(
        &executor.store.scalar,
        big.clone(),
        DefinitionKind::Verbatim,
    );
    let scaled = executor.store.tensors[0]
        .scalar_mul(&handle)
        .expect("symbolic scaling");
    assert_eq!(sparse_default(&scaled), &handle);
    let resolved = executor.function_argument(scaled.clone());
    assert_eq!(sparse_default(&resolved), &big);
    executor.store.tensors[0] = scaled;

    let stats = executor.finish(&mut net.graph, &mut aliases);
    assert_eq!(stats.inlined, 0, "{stats:?}");
    assert_eq!(stats.retained, 1, "{stats:?}");
    let DataTensor::Sparse(sparse) = &net.store.tensors[0].tensor else {
        panic!("sparse test tensor")
    };
    // The retained definition takes the first free store index.
    assert_eq!(sparse.zero, tags::scalar_store_alias(0));
    assert_eq!(net.store.scalar, vec![big.clone()]);
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, sparse.zero.clone()),
        big
    );
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, sparse.elements[&FlatIndex::from(0)].clone()),
        parse!("q") * &big
    );

    // A definition used only by a default is inlined there.
    let mut net = Net::from_tensor(sparse_tensor(&[euc(3, 1)], [0], |_| parse!("q")));
    let mut aliases = ScalarAliases::default();
    let mut executor = SharingStore::new(&mut net.store, &policy, &aliases);
    let handle = executor.interner.define(
        &executor.store.scalar,
        big.clone(),
        DefinitionKind::Verbatim,
    );
    let DataTensor::Sparse(sparse) = &mut executor.store.tensors[0].tensor else {
        panic!("sparse test tensor")
    };
    sparse.zero = handle;
    let stats = executor.finish(&mut net.graph, &mut aliases);
    assert_eq!(stats.inlined, 1, "{stats:?}");
    let DataTensor::Sparse(sparse) = &net.store.tensors[0].tensor else {
        panic!("sparse test tensor")
    };
    assert_eq!(sparse.zero, big);
}

#[test]
fn sparse_defaults_survive_shared_execution() {
    let [a, b] = [1, 2].map(|index| euc(3, index));
    let build = move || {
        let mut tensor = sparse_tensor(&[b], [0], entry("S"));
        let DataTensor::Sparse(sparse) = &mut tensor.tensor else {
            panic!("sparse test tensor")
        };
        sparse.zero = Atom::num(1);
        dense(&[a], "u") * dense(&[a], "w") * Net::from_tensor(tensor)
    };
    let policy = ComponentSharingPolicy::new(0);
    for wrap in [false, true] {
        let build = || {
            if wrap {
                build().fun(DummyKey {})
            } else {
                build()
            }
        };
        let unshared = Derivative::new();
        let mut eager = build();
        eager
            .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &unshared)
            .unwrap();

        let sharing = Derivative::new();
        let mut net = build();
        let mut aliases = ScalarAliases::default();
        let stats = net
            .execute_with_sharing::<SmallestDegree, _, _>(&lib(), &sharing, &policy, &mut aliases)
            .unwrap();
        assert!(!sharing.saw_handle.get());
        assert_parity(
            &format!("sparse default (wrapped {wrap})"),
            &output(&eager),
            &SharedRun {
                output: output(&net),
                net,
                aliases,
                stats,
            },
        );
    }
}

#[test]
fn callbacks_observe_the_structure_of_unshared_arguments() {
    let guard = symbol!(
        "sharing_guard",
        norm = |view, out| {
            let AtomView::Fun(fun) = view else {
                unreachable!("normalization functions receive calls")
            };
            // Misfires visibly if sharing ever hands the call a handle.
            if fun.iter().any(|arg| {
                tags::scalar_store_alias_index(arg).is_some()
                    || tags::shared_definition_index(arg).is_some()
            }) {
                **out = Atom::Zero;
            }
        }
    );
    let entries = [
        parse!("-2*x - 4*y"),
        parse!("3*x + 6*y"),
        parse!("x + y"),
        parse!("-x - y"),
        parse!("2*(x + y)"),
        parse!("-(x + y)"),
        parse!("z*(2*x + 2*y)"),
        parse!("(2*x + 2*y)^2"),
        parse!("2 + x"),
        function!(guard, parse!("x + y")),
        function!(guard, parse!("x + y")) * parse!("x + y"),
    ];
    let policy = ComponentSharingPolicy::new(0);

    let unshared = Recorder::new();
    let mut eager = vector(&entries).fun(DummyKey {});
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &unshared)
        .unwrap();
    assert_eq!(unshared.seen.borrow().as_slice(), entries.as_slice());

    let sharing = Recorder::new();
    let mut net = vector(&entries).fun(DummyKey {});
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(&lib(), &sharing, &policy, &mut aliases)
        .unwrap();
    assert!(stats.definitions > 0, "{stats:?}");
    assert_eq!(sharing.seen.borrow().as_slice(), entries.as_slice());
    for (component, expected) in output(&net).components.iter().zip(&entries) {
        let resolved = net.resolve_scalar_aliases(&aliases, component.clone());
        // Retained split sums resolve to equal values in factored form.
        if resolved != *expected {
            assert_equal_values(&resolved, expected, "callback result");
        }
    }
}

#[test]
fn finalization_repeats_until_no_definition_is_used_once() {
    let mut net = Net::from_tensor(dense_tensor(&[euc(2, 1)], |_| Atom::Zero));
    let mut aliases = ScalarAliases::default();
    let policy = ComponentSharingPolicy::new(0);
    let mut executor = SharingStore::new(&mut net.store, &policy, &aliases);
    let mut define = |body: Atom| {
        executor
            .interner
            .define(&executor.store.scalar, body, DefinitionKind::Verbatim)
    };
    let a = define(parse!("p1 + q1"));
    let b = define(&a / parse!("x"));
    let DataTensor::Dense(dense) = &mut executor.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    // `a` is used twice, but inlining `b` cancels both uses.
    dense.data = vec![parse!("x") * &b - &a, Atom::Zero];

    let stats = executor.finish(&mut net.graph, &mut aliases);
    assert_eq!(
        stats,
        ComponentSharingStats {
            definitions: 2,
            reused: 0,
            inlined: 1,
            pruned: 1,
            retained: 0,
        }
    );
    assert_eq!(aliases.shared_aliases(), 0);
    assert!(aliases.is_empty());
    let DataTensor::Dense(dense) = &net.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    assert_eq!(dense.data, vec![Atom::Zero, Atom::Zero]);
    assert!(net.store.scalar.is_empty());
}

#[test]
fn inlining_accepts_definitions_that_simplify_to_zero() {
    let mut net = Net::from_tensor(dense_tensor(&[euc(2, 1)], |_| Atom::Zero));
    let mut aliases = ScalarAliases::default();
    let policy = ComponentSharingPolicy::new(0);
    let mut executor = SharingStore::new(&mut net.store, &policy, &aliases);
    let mut define = |body: Atom| {
        executor
            .interner
            .define(&executor.store.scalar, body, DefinitionKind::Verbatim)
    };
    let a = define(parse!("p + q"));
    let b = define(&a / parse!("x"));
    let c = define(parse!("x") * &b - &a);
    let d = define(&c / parse!("y"));
    let DataTensor::Dense(dense) = &mut executor.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    // Inlining `b` simplifies the body of `c` to zero before `c` is inlined.
    dense.data = vec![c.clone(), parse!("y") * &d - &c];

    let stats = executor.finish(&mut net.graph, &mut aliases);
    assert_eq!(
        stats,
        ComponentSharingStats {
            definitions: 4,
            reused: 0,
            inlined: 3,
            pruned: 1,
            retained: 0,
        }
    );
    assert!(aliases.is_empty());
    let DataTensor::Dense(dense) = &net.store.tensors[0].tensor else {
        panic!("dense test tensor")
    };
    assert_eq!(dense.data, vec![Atom::Zero, Atom::Zero]);
    assert!(net.store.scalar.is_empty());
}

#[test]
fn protection_propagates_through_alias_definitions() {
    let theta = symbol!("theta");
    let mut store = NetworkStore::<Tensor, Atom>::default();
    let caller = store.add_scalar(parse!("theta + k"));
    let earlier = store.add_scalar(parse!("theta * k + m"));
    let open = store.add_scalar(parse!("k + m"));
    let mut aliases = ScalarAliases::new(store.scalar.len());
    aliases.observe_alias(caller, &store.scalar[caller]);
    aliases.observe_alias(open, &store.scalar[open]);
    aliases.observe_shared_alias(earlier, DefinitionKind::Verbatim);

    let protected = ComponentSharingPolicy::new(0).with_protected([theta]);
    let mut interner =
        ComponentInterner::new(&protected, &aliases, &store.scalar, &AHashSet::new());
    let sum = parse!("x + y");
    let shared_sum = tags::shared_definition(interner.run, 0);
    for index in [caller, earlier] {
        let handle = tags::scalar_store_alias(index);
        let product = &sum * &handle * parse!("z");
        // Only the protected-free factor is shared; the product stays visible.
        let shared = interner.share(&store.scalar, product);
        assert_eq!(shared, &shared_sum * &handle * parse!("z"));
    }
    let product = &sum * tags::scalar_store_alias(open) * parse!("z");
    let shared = interner.share(&store.scalar, product.clone());
    assert_eq!(
        definition_body(&interner, &shared),
        &(&shared_sum * tags::scalar_store_alias(open) * parse!("z"))
    );
}

#[test]
fn bound_ports_are_rejected_before_sharing() {
    let entries = [parse!("x + y"), parse!("x + y")];
    let mut net = vector(&entries);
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
    let mut aliases = ScalarAliases::default();
    let result = net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &ErroringLibrary::<DummyKey>::new(),
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    );
    assert!(result.is_err());
    assert_eq!(net.store, before);
    assert!(aliases.is_empty());
}

/// Replaces every argument by the literal handle `spenso::scalar(0)`.
struct LiteralHandle;

impl FunctionLibrary<Tensor, Atom> for LiteralHandle {
    type Key = DummyKey;

    fn apply(
        &self,
        _: &DummyKey,
        mut tensor: Tensor,
    ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
        tensor.for_each_symbolic_atom_mut(|atom| *atom = tags::scalar_store_alias(0));
        Ok(tensor)
    }

    fn apply_scalar(&self, _: &DummyKey, _: Atom) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        Ok(tags::scalar_store_alias(0))
    }
}

/// Every resolved and registered component equals `expected` exactly, and no
/// retained definition took index 0, which a literal handle mentions.
fn assert_literal_handle_kept<T, K: Debug, FK: Debug>(
    net: &Network<NetworkStore<T, Atom>, K, FK>,
    aliases: &ScalarAliases,
    components: &[Atom],
    expected: &[Atom],
) {
    assert!(!aliases.is_aliased(0));
    assert!(aliases.shared_aliases() > 0);
    assert_eq!(components.len(), expected.len());
    for (component, expected) in components.iter().zip(expected) {
        assert!(component.contains_symbol(SPENSO_TAG.scalar), "{component}");
        assert_eq!(
            &net.resolve_scalar_aliases(aliases, component.clone()),
            expected
        );
        assert_eq!(
            &net.aliased_atom(aliases, component.clone()).into_inner(),
            expected
        );
    }
}

#[test]
fn late_literal_handles_from_callbacks_never_capture_definitions() {
    // Sharing defines `x + y` before the callback returns `spenso::scalar(0)`.
    let build = || {
        Net::from_tensor(dense_tensor(&[euc(2, 1)], |_| parse!("x + y")))
            * Net::from_tensor(dense_tensor(&[euc(2, 2)], |_| parse!("u"))).fun(DummyKey {})
    };
    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &LiteralHandle)
        .unwrap();
    let expected = output(&eager).components;
    for component in &expected {
        assert_eq!(component, &(tags::scalar_store_alias(0) * parse!("x + y")));
    }

    let mut net = build();
    let mut aliases = ScalarAliases::default();
    net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &LiteralHandle,
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    )
    .unwrap();
    let components = output(&net).components;
    assert_literal_handle_kept(&net, &aliases, &components, &expected);
}

#[test]
fn late_literal_handles_from_library_tensors_never_capture_definitions() {
    let rep = Euclidean {}.new_rep(2).to_lib();
    let library_key = ExplicitKey::from_iter([rep], symbol!("sharing_literal_vector"), None);
    let mut library = TensorLibrary::<LibraryTensor, AbstractIndex>::new();
    library
        .insert_explicit_dense(
            library_key.clone(),
            vec![tags::scalar_store_alias(0), parse!("u")],
        )
        .unwrap();
    let structure = |key: &ExplicitKey<AbstractIndex>, index: usize| {
        key.clone()
            .reindex_storage(&[AbstractIndex::from(index)])
            .unwrap()
            .apply()
    };
    let library_structure = structure(library_key.canonical(), 2);
    let local_key = ExplicitKey::from_iter([rep], symbol!("sharing_local_vector"), None);
    let local = ParamTensor::composite(DataTensor::Dense(DenseTensor {
        data: vec![parse!("x + y"); 2],
        structure: structure(local_key.canonical(), 1),
    }));
    // The local tensor is shared before execution fetches the library tensor.
    let build = || {
        LibraryNet::library_tensor(&library_structure, library_key.clone())
            * LibraryNet::from_tensor(local.clone())
    };
    let functions = ErroringLibrary::<DummyKey>::new();
    let components = |net: &LibraryNet| {
        let ExecutionResult::Val(tensor) = net.result_tensor(&library).unwrap() else {
            panic!("an outer product of vectors")
        };
        tensor.into_owned().tensor.to_bare_dense().data
    };

    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, LibraryTensor, _, _>(&library, &functions)
        .unwrap();
    let expected = components(&eager);
    assert!(
        expected.contains(&(tags::scalar_store_alias(0) * parse!("x + y"))),
        "{expected:?}"
    );

    let mut net = build();
    let mut aliases = ScalarAliases::default();
    net.execute_with_sharing::<SmallestDegree, _, _>(
        &library,
        &functions,
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    )
    .unwrap();
    let shared = components(&net);
    let literal = shared
        .iter()
        .zip(&expected)
        .filter(|(_, expected)| expected.contains_symbol(SPENSO_TAG.scalar))
        .map(|(component, expected)| (component.clone(), expected.clone()))
        .collect::<Vec<_>>();
    let (literal, expected_literal): (Vec<_>, Vec<_>) = literal.into_iter().unzip();
    assert_literal_handle_kept(&net, &aliases, &literal, &expected_literal);
    for (component, expected) in shared.iter().zip(&expected) {
        assert_eq!(
            &net.resolve_scalar_aliases(&aliases, component.clone()),
            expected
        );
    }
}

/// Maps every scalar argument to the finite-field element 3 and records
/// every argument, including nonzero sparse defaults.
struct FiniteFieldScalar {
    seen: RefCell<Vec<Atom>>,
}

impl FiniteFieldScalar {
    fn new() -> Self {
        Self {
            seen: RefCell::new(Vec::new()),
        }
    }
}

impl FunctionLibrary<Tensor, Atom> for FiniteFieldScalar {
    type Key = DummyKey;

    fn apply(
        &self,
        _: &DummyKey,
        mut tensor: Tensor,
    ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
        tensor.for_each_symbolic_atom_mut(|atom| self.seen.borrow_mut().push(atom.clone()));
        Ok(tensor)
    }

    fn apply_scalar(
        &self,
        _: &DummyKey,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        self.seen.borrow_mut().push(scalar);
        Ok(finite(3))
    }
}

/// Shared execution of `build` hands its callbacks exactly the arguments of
/// eager execution and resolves to exactly its components, none of them
/// indeterminate.
fn assert_exact_parity_with_callbacks(build: impl Fn() -> Net) -> ComponentSharingStats {
    let unshared = FiniteFieldScalar::new();
    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &unshared)
        .unwrap();
    let expected = output(&eager).components;

    let sharing = FiniteFieldScalar::new();
    let mut net = build();
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &sharing,
            &ComponentSharingPolicy::new(0),
            &mut aliases,
        )
        .unwrap();
    assert_eq!(sharing.seen, unshared.seen);
    for atom in sharing.seen.borrow().iter().chain(&expected) {
        assert!(!has_indeterminate(atom), "{atom}");
    }
    for (component, expected) in output(&net).components.iter().zip(&expected) {
        let resolved = net.resolve_scalar_aliases(&aliases, component.clone());
        assert_eq!(&resolved, expected);
    }
    stats
}

#[test]
fn finite_field_scaling_keeps_sums_whole() {
    // A rational factor split off the sum would make this product
    // indeterminate, while the unsplit sum stays a valid product.
    assert!(has_indeterminate(
        &(finite(3) * Atom::num(2) * parse!("x + 2*y"))
    ));
    assert!(!has_indeterminate(&(finite(3) * parse!("2*x + 4*y"))));

    let sum = parse!("2*x + 4*y");
    let stats = assert_exact_parity_with_callbacks(|| {
        (Net::from_scalar(finite(3)) * vector(&[sum.clone(), sum.clone()])).fun(DummyKey {})
    });
    assert_eq!(stats.definitions, 0, "{stats:?}");

    // Callbacks receive sums with coefficients outside the rationals as
    // written.
    let entries = [
        parse!("2*x + 4*y"),
        parse!("-2*x - 4*y"),
        Atom::num(2) + finite(3) * parse!("x"),
        Atom::num(2.5) * parse!("x") + Atom::num(5.0) * parse!("y"),
        Atom::num(2.5) + parse!("x"),
    ];
    let recorder = Recorder::new();
    let mut net = vector(&entries).fun(DummyKey {});
    let mut aliases = ScalarAliases::default();
    net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &recorder,
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    )
    .unwrap();
    assert_eq!(recorder.seen.borrow().as_slice(), entries.as_slice());
    for (component, expected) in output(&net).components.iter().zip(&entries) {
        assert_eq!(
            &net.resolve_scalar_aliases(&aliases, component.clone()),
            expected
        );
    }
}

#[test]
fn finite_field_from_a_callback_moves_split_factors_back() {
    // The sums split off their content before the callback introduces the
    // finite-field element that later scales them.
    let sum = parse!("2*x + 4*y");
    let stats = assert_exact_parity_with_callbacks(|| {
        (Net::from_scalar(parse!("s")).fun(DummyKey {}) * vector(&[sum.clone(), sum.clone()]))
            .fun(DummyKey {})
    });
    assert!(stats.definitions >= 1, "{stats:?}");
    assert_eq!(stats.retained, 0, "{stats:?}");
}

#[test]
fn summed_identical_scalar_callbacks_with_finite_field_scale_match_eager() {
    // Four identity scalar callbacks returning `x + y`, summed and multiplied
    // by `FF_17(3)`. Eager produces `FF_17(3)*(4*x + 4*y)`; interning `x + y`
    // into `H` would collect `4*H` and produce `Indeterminate` on `* FF_17(3)`.
    let sum = parse!("x + y");
    let build = || {
        let term = || Net::from_scalar(sum.clone()).fun(DummyKey {});
        let total = term() + term() + term() + term();
        total * Net::from_scalar(finite(3))
    };
    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &Recorder::new())
        .unwrap();
    let expected = output(&eager).components;
    assert_eq!(expected, vec![finite(3) * parse!("4*x + 4*y")]);
    assert!(!has_indeterminate(&expected[0]));

    let mut net = build();
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &Recorder::new(),
            &ComponentSharingPolicy::new(0),
            &mut aliases,
        )
        .unwrap();
    assert_eq!(stats.definitions, 0, "{stats:?}");
    let actual = output(&net).components;
    assert_eq!(actual, expected);
    assert!(!has_indeterminate(&actual[0]));
}

#[test]
fn literal_internal_handles_in_payloads_are_not_captured_or_panicking() {
    // Literal `spenso::shared_definition(0, 0)` and out-of-range indices must
    // neither capture definitions nor panic during finalization.
    let literal_zero = tags::shared_definition(0, 0);
    let literal_oob = tags::shared_definition(0, 999);
    let build = || {
        vector(&[
            parse!("x + y"),
            parse!("x + y"),
            literal_zero.clone(),
            literal_oob.clone(),
        ])
    };
    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &ErroringLibrary::<DummyKey>::new())
        .unwrap();
    let expected = output(&eager).components;

    let mut net = build();
    let mut aliases = ScalarAliases::default();
    net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &ErroringLibrary::<DummyKey>::new(),
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    )
    .unwrap();
    let actual = output(&net).components;
    assert_eq!(actual[2], literal_zero);
    assert_eq!(actual[3], literal_oob);
    for (component, expected) in actual.iter().zip(&expected) {
        assert_eq!(
            &net.resolve_scalar_aliases(&aliases, component.clone()),
            expected
        );
    }
}

#[test]
fn nested_scalar_alias_handles_are_rejected_before_mutation() {
    // Register `scalar(0) = 1` and `scalar(1) = x + scalar(scalar(0))`:
    // resolving `scalar(0)` inside `scalar(scalar(0))` would expose a cycle.
    let mut net = vector(&[parse!("x + y"), parse!("x + y")]);
    let zero = net.store.add_scalar(Atom::num(1));
    assert_eq!(zero, 0);
    let nested_handle = FunctionBuilder::new(SPENSO_TAG.scalar)
        .add_arg(tags::scalar_store_alias(0))
        .finish();
    let one = net.store.add_scalar(parse!("x") + nested_handle);
    assert_eq!(one, 1);
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    let store = net.store.clone();
    let result = net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &ErroringLibrary::<DummyKey>::new(),
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    );
    assert!(result.is_err());
    assert_eq!(net.store, store);
    assert_eq!(aliases.shared_aliases(), 0);
}

#[test]
fn discarded_scalar_intermediates_leave_no_private_handles_in_store() {
    // Two nested identity scalar callbacks push intermediate scalar entries
    // whose handles get inlined at finalization. No store entry may retain
    // any internal `spenso::shared_definition(...)` handle afterwards.
    let mut net = Net::from_scalar(parse!("x + y"))
        .fun(DummyKey {})
        .fun(DummyKey {});
    let mut aliases = ScalarAliases::default();
    net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &Recorder::new(),
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    )
    .unwrap();
    for scalar in &net.store.scalar {
        assert!(
            !scalar.contains_symbol(SPENSO_TAG.shared_definition),
            "store scalar leaked internal handle: {scalar}"
        );
    }
    for tensor in &mut net.store.tensors {
        tensor.for_each_symbolic_atom_mut(|atom| {
            assert!(
                !atom.contains_symbol(SPENSO_TAG.shared_definition),
                "store tensor leaked internal handle: {atom}"
            );
        });
    }
    let ExecutionResult::Val(result) = net.result_scalar().unwrap() else {
        panic!("expected scalar result");
    };
    assert_eq!(
        net.resolve_scalar_aliases(&aliases, result.into_owned()),
        parse!("x + y")
    );
}

/// Returns two identical `spenso::scalar(spenso::scalar(0))` components.
struct NestedAliasCallback;

impl FunctionLibrary<Tensor, Atom> for NestedAliasCallback {
    type Key = DummyKey;

    fn apply(
        &self,
        _: &DummyKey,
        mut tensor: Tensor,
    ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
        let nested = FunctionBuilder::new(SPENSO_TAG.scalar)
            .add_arg(tags::scalar_store_alias(0))
            .finish();
        tensor.for_each_symbolic_atom_mut(|atom| *atom = nested.clone());
        Ok(tensor)
    }

    fn apply_scalar(&self, _: &DummyKey, _: Atom) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        Ok(FunctionBuilder::new(SPENSO_TAG.scalar)
            .add_arg(tags::scalar_store_alias(0))
            .finish())
    }
}

#[test]
fn late_nested_scalar_alias_from_callback_is_rejected() {
    // Caller alias `scalar(0) = 1`; callback returns two identical
    // `scalar(scalar(0))` components. Sharing must reject it rather than
    // registering `scalar(1) = scalar(scalar(0))`.
    let mut net = vector(&[parse!("u"), parse!("v")]).fun(DummyKey {});
    let zero = net.store.add_scalar(Atom::num(1));
    assert_eq!(zero, 0);
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    let result = net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &NestedAliasCallback,
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    );
    assert!(result.is_err());
    assert_eq!(aliases.shared_aliases(), 0);
    assert!(!aliases.is_aliased(1));
}

#[test]
fn finite_field_library_tensor_disables_interning_before_arithmetic() {
    // Four identity scalar callbacks returning `x + y`, summed and multiplied
    // by a library vector containing `FF_17(3)`. Inspecting library tensors
    // upfront disables interning so `4 * H * FF_17(3)` never arises.
    let rep = Euclidean {}.new_rep(2).to_lib();
    let library_key = ExplicitKey::from_iter([rep], symbol!("sharing_ff_vector"), None);
    let mut library = TensorLibrary::<LibraryTensor, AbstractIndex>::new();
    library
        .insert_explicit_dense(library_key.clone(), vec![finite(3), finite(5)])
        .unwrap();
    let library_structure = library_key
        .canonical()
        .clone()
        .reindex_storage(&[AbstractIndex::from(1)])
        .unwrap()
        .apply();
    let build = || {
        let term = || LibraryNet::from_scalar(parse!("x + y")).fun(DummyKey {});
        let sum = term() + term() + term() + term();
        sum * LibraryNet::library_tensor(&library_structure, library_key.clone())
    };
    let components = |net: &LibraryNet| {
        let ExecutionResult::Val(tensor) = net.result_tensor(&library).unwrap() else {
            panic!("expected vector result");
        };
        tensor.into_owned().tensor.to_bare_dense().data
    };

    let mut eager = build();
    eager
        .execute::<Sequential, SmallestDegree, LibraryTensor, _, _>(&library, &Recorder::new())
        .unwrap();
    let expected = components(&eager);
    for component in &expected {
        assert!(!has_indeterminate(component), "{component}");
    }

    let mut net = build();
    let mut aliases = ScalarAliases::default();
    let stats = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &library,
            &Recorder::new(),
            &ComponentSharingPolicy::new(0),
            &mut aliases,
        )
        .unwrap();
    assert_eq!(stats.definitions, 0, "{stats:?}");
    let actual = components(&net);
    assert_eq!(actual, expected);
    for component in &actual {
        assert!(!has_indeterminate(component), "{component}");
    }
}

/// Identity on tensors and returns `FF_17(3)` on a scalar tagged `ff`, while
/// passing other scalars through unchanged (so callbacks can run in stages).
struct StagedFiniteField;

impl FunctionLibrary<Tensor, Atom> for StagedFiniteField {
    type Key = DummyKey;

    fn apply(
        &self,
        _: &DummyKey,
        tensor: Tensor,
    ) -> Result<Tensor, FunctionLibraryError<DummyKey>> {
        Ok(tensor)
    }

    fn apply_scalar(
        &self,
        _: &DummyKey,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<DummyKey>> {
        if scalar == parse!("ff_trigger") {
            Ok(finite(3))
        } else {
            Ok(scalar)
        }
    }
}

#[test]
fn late_finite_field_bailout_reconstructs_powered_split_sums() {
    // Squaring `2*x + 4*y` produces `4*H^2`, and multiplying `2*x + 4*y` by
    // `3*x + 6*y` produces `6*H^2`. A later callback introduces `FF_17(3)`.
    // Bailout must absorb the exposed rational coefficient into the sum base
    // so the subsequent finite-field product never becomes `Indeterminate`.
    let a = parse!("2*x + 4*y");
    let b = parse!("3*x + 6*y");
    let vec_slot = |slot: usize, atom: Atom| {
        Net::from_tensor(dense_tensor(&[euc(2, slot)], move |_| atom.clone()))
    };
    let cases = [
        // `(2*x + 4*y)^2` -> `4*H^2`, then scaled by late `FF_17(3)`
        {
            let a = a.clone();
            Box::new(move || {
                let left = vec_slot(1, a.clone());
                let right = vec_slot(2, a.clone());
                let squared = (left * right).fun(DummyKey {});
                let ff = Net::from_scalar(parse!("ff_trigger"))
                    .fun(DummyKey {})
                    .fun(DummyKey {});
                (squared * ff).fun(DummyKey {})
            }) as Box<dyn Fn() -> Net>
        },
        // `(2*x + 4*y) * (3*x + 6*y)` -> `6*H^2` (non-square coeff), scaled by late `FF_17(3)`
        {
            let a = a.clone();
            let b = b.clone();
            Box::new(move || {
                let left = vec_slot(1, a.clone());
                let right = vec_slot(2, b.clone());
                let prod = (left * right).fun(DummyKey {});
                let ff = Net::from_scalar(parse!("ff_trigger"))
                    .fun(DummyKey {})
                    .fun(DummyKey {});
                (prod * ff).fun(DummyKey {})
            }) as Box<dyn Fn() -> Net>
        },
        // Distinct split sums `(2*x + 4*y) * (3*z + 6*w)` -> `6*H1*H2` (and wrapped product),
        // scaled by late `FF_17(3)`.
        {
            let a = a.clone();
            let distinct = parse!("3*z + 6*w");
            Box::new(move || {
                let left = vec_slot(1, a.clone());
                let right = vec_slot(2, distinct.clone());
                let prod = (left * right).fun(DummyKey {});
                let ff = Net::from_scalar(parse!("ff_trigger"))
                    .fun(DummyKey {})
                    .fun(DummyKey {});
                (prod * ff).fun(DummyKey {})
            }) as Box<dyn Fn() -> Net>
        },
        // Distinct split sums without an intermediate callback (so `6*H1*H2` stays
        // wrapped directly in the store until the late `FF_17(3)` callback arrives).
        {
            let a = a.clone();
            let distinct = parse!("3*z + 6*w");
            Box::new(move || {
                let left = vec_slot(1, a.clone());
                let right = vec_slot(2, distinct.clone());
                let prod = left * right;
                let ff = Net::from_scalar(parse!("ff_trigger")).fun(DummyKey {});
                (prod * ff).fun(DummyKey {})
            }) as Box<dyn Fn() -> Net>
        },
    ];

    for build in cases {
        let mut eager = build();
        eager
            .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &StagedFiniteField)
            .unwrap();
        let expected = output(&eager).components;
        assert!(!has_indeterminate(&expected[0]), "{}", expected[0]);

        let mut net = build();
        let mut aliases = ScalarAliases::default();
        net.execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &StagedFiniteField,
            &ComponentSharingPolicy::new(0),
            &mut aliases,
        )
        .unwrap();
        let actual = output(&net).components;
        assert!(!has_indeterminate(&actual[0]), "{}", actual[0]);
        let resolved = net.resolve_scalar_aliases(&aliases, actual[0].clone());
        assert!(!has_indeterminate(&resolved), "{resolved}");
        let strip_ff = |atom: &Atom| atom.replace(finite(3)).with(parse!("ff3"));
        assert_eq!(
            (strip_ff(&resolved) - strip_ff(&expected[0])).expand(),
            Atom::Zero
        );
    }

    // An opaque function call `f(2*(x+y))` shared verbatim must keep its exact
    // unexpanded argument `2*(x+y)` after a late finite-field bailout.
    let opaque_arg = Atom::num(2) * parse!("x + y");
    assert!(matches!(opaque_arg.as_view(), AtomView::Mul(_)));
    let opaque_call = function!(symbol!("sharing_bailout_opaque"), opaque_arg);
    let build_opaque = || {
        let vec = vec_slot(1, opaque_call.clone());
        let ff = Net::from_scalar(parse!("ff_trigger")).fun(DummyKey {});
        (vec * ff).fun(DummyKey {})
    };
    let mut eager_opaque = build_opaque();
    eager_opaque
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib(), &StagedFiniteField)
        .unwrap();
    let expected_opaque = output(&eager_opaque).components;

    let mut net_opaque = build_opaque();
    let mut aliases_opaque = ScalarAliases::default();
    net_opaque
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &StagedFiniteField,
            &ComponentSharingPolicy::new(0),
            &mut aliases_opaque,
        )
        .unwrap();
    let actual_opaque = output(&net_opaque).components;
    assert_eq!(actual_opaque, expected_opaque);
}

#[test]
fn composed_networks_reject_stale_aliases_before_mutation() {
    let policy = ComponentSharingPolicy::new(0);
    let sum = parse!("x + y");
    let mut net = vector(&[sum.clone(), sum]);
    let mut aliases = ScalarAliases::default();
    let first = net
        .execute_with_sharing::<SmallestDegree, _, _>(
            &lib(),
            &ErroringLibrary::<DummyKey>::new(),
            &policy,
            &mut aliases,
        )
        .unwrap();
    assert_eq!(first.retained, 1, "{first:?}");

    // Composition shifts scalar-store indices without rebasing the aliases.
    let mut composed = (Net::from_scalar(Atom::num(2)) * net).fun(DummyKey {});
    let store = composed.store.clone();
    let graph = format!("{:?}", composed.graph);
    let result = composed.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &Derivative::new(),
        &policy,
        &mut aliases,
    );
    assert!(result.is_err());
    assert_eq!(composed.store, store);
    assert_eq!(format!("{:?}", composed.graph), graph);
    assert_eq!(aliases.shared_aliases(), 1);
}

#[test]
fn cyclic_caller_aliases_are_rejected_before_mutation() {
    let mut net = vector(&[parse!("x + y"), parse!("x + y")]);
    let caller = net
        .store
        .add_scalar(parse!("x") + tags::scalar_store_alias(0));
    assert_eq!(caller, 0);
    let mut aliases = net.alias_scalar_refs(|_, _| true);
    let store = net.store.clone();
    let result = net.execute_with_sharing::<SmallestDegree, _, _>(
        &lib(),
        &ErroringLibrary::<DummyKey>::new(),
        &ComponentSharingPolicy::new(0),
        &mut aliases,
    );
    let Err(error) = result else {
        panic!("a cyclic caller alias is rejected")
    };
    assert!(error.to_string().contains("refers to itself"), "{error}");
    assert_eq!(net.store, store);
    assert_eq!(aliases.shared_aliases(), 0);
}

/// Peak resident set size of this process in KiB since the last reset.
fn peak_rss_kib() -> Option<usize> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    line.split_whitespace().nth(1)?.parse().ok()
}

fn reset_peak_rss() {
    // Writing 5 resets the peak RSS on Linux; elsewhere the reading is absent.
    let _ = fs::write("/proc/self/clear_refs", "5");
}

/// A matrix chain `M0 M1 ... v` whose eager components repeat every
/// intermediate component once per row of the next matrix.
fn matrix_chain(dim: usize, steps: usize) -> Net {
    let mut net = dense(&[euc(dim, 0), euc(dim, 1)], "M0");
    for step in 1..steps {
        net *= dense(&[euc(dim, step), euc(dim, step + 1)], &format!("M{step}"));
    }
    net * dense(&[euc(dim, steps)], "v")
}

/// Parity of this workload is asserted on smaller chains by
/// `shared_execution_resolves_to_eager_execution`; expanding the
/// eager result here would dominate the measurement.
#[test]
#[ignore = "measurement; run with --run-ignored only --no-capture"]
fn measure_shared_execution_against_eager_execution() {
    let dim = 4;
    let policy = ComponentSharingPolicy::default();
    let repetitions = 3;
    // Register the chain symbols and warm the allocator before timing.
    run_eager::<SmallestDegree>(&|| matrix_chain(dim, 3));
    run_shared::<SmallestDegree>(&|| matrix_chain(dim, 3), &policy);
    // The largest chain runs first, before any eager result has grown the
    // heap; the allocator keeps those pages and raises later peak readings.
    for steps in [9, 7, 5] {
        let build = move || matrix_chain(dim, steps);

        reset_peak_rss();
        let mut shared = run_shared::<SmallestDegree>(&build, &policy);
        let shared_rss = peak_rss_kib();
        let mut shared_time = Duration::MAX;
        for _ in 0..repetitions {
            let started = Instant::now();
            shared = run_shared::<SmallestDegree>(&build, &policy);
            shared_time = shared_time.min(started.elapsed());
        }
        let shared_bytes = shared.shared_bytes();

        let started = Instant::now();
        for component in &shared.output.components {
            let resolved = shared
                .net
                .resolve_scalar_aliases(&shared.aliases, component.clone());
            assert!(!resolved.contains_symbol(SPENSO_TAG.scalar));
        }
        let resolve_time = started.elapsed();

        reset_peak_rss();
        let mut eager = run_eager::<SmallestDegree>(&build);
        let eager_rss = peak_rss_kib();
        let mut eager_time = Duration::MAX;
        for _ in 0..repetitions {
            let started = Instant::now();
            eager = run_eager::<SmallestDegree>(&build);
            eager_time = eager_time.min(started.elapsed());
        }
        let eager_bytes = encoded_bytes(eager.components);

        println!(
            "component sharing: dim={dim} steps={steps} min_bytes={} \
             eager_ms={:.3} shared_ms={:.3} speedup={:.2} resolve_ms={:.3} \
             eager_bytes={eager_bytes} shared_bytes={shared_bytes} reduction={:.2} \
             eager_peak_rss_kib={eager_rss:?} shared_peak_rss_kib={shared_rss:?} stats={:?}",
            policy.min_bytes,
            eager_time.as_secs_f64() * 1e3,
            shared_time.as_secs_f64() * 1e3,
            eager_time.as_secs_f64() / shared_time.as_secs_f64(),
            resolve_time.as_secs_f64() * 1e3,
            eager_bytes as f64 / shared_bytes as f64,
            shared.stats,
        );
    }
}
