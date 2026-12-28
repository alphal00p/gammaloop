//! Compare scalar values, and every spinor component of open chains, after
//! contracting actual HEP gamma matrices. Four-dimensional metric/epsilon
//! expressions need not have a unique normal form.

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::Once;

use idenso::dirac::{AGS, GammaSimplifySettings};
use idenso::epsilon::{EPSILON_SYMBOL, EpsilonConvention};
use idenso::representations::{self, Bispinor};
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{gamma, gamma0, gamma5};
use spenso::algebra::upgrading_arithmetic::FallibleSub;
use spenso::iterators::IteratableTensor;
use spenso::network::library::symbolic::{ETS, ExplicitKey, TensorLibrary};
use spenso::network::parsing::{AtomStructureExt, ParseSettings, StrictTensorFilter};
use spenso::network::tags::SPENSO_TAG;
use spenso::network::{ExecutionResult, MinIntermediateCost, Sequential};
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::{Minkowski, RepName};
use spenso::structure::slot::IsAbstractSlot;
use spenso::symbolic_parallelism::{self, SymbolicParallelism};
use spenso::tensors::data::{DenseTensor, SparseOrDense};
use spenso::tensors::parametric::{MixedTensor, ParamTensor};
use spenso::{chain, trace};
use spenso_hep_lib::{FUN_LIB, HepNet, HepTensor};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};
use symbolica::coefficient::CoefficientView;
use symbolica::{function, symbol};

type Library = TensorLibrary<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>;

struct TraceEvaluation {
    library: Library,
    momenta: Vec<Atom>,
    scalar_tensors: RefCell<HashMap<Atom, Atom>>,
}

impl TraceEvaluation {
    fn new(sample: usize) -> Self {
        // Independent directions and signed integer components, including
        // timelike and spacelike vectors. Every sample spans all four axes.
        Self::with_components(|index, axis| {
            if index < 4 {
                if index == axis {
                    1 + sample as i64
                } else {
                    sample as i64
                }
            } else {
                ((index * index * 3 + index * (axis + 1) + axis * 2 + sample * (axis + 1)) % 7)
                    as i64
                    - 3
            }
        })
    }

    fn generic(sample: usize) -> Self {
        // Generic signed integer vectors keep the ordering regressions nonzero;
        // the orthogonal first four vectors above can annihilate these traces.
        Self::with_components(|index, axis| {
            ((index * 19
                + axis * 23
                + index * axis * 11
                + sample * (index + axis * 7 + 3)
                + index * index * (axis + 5))
                % 19) as i64
                - 9
        })
    }

    fn with_components(component: impl Fn(usize, usize) -> i64) -> Self {
        static INITIALIZE: Once = Once::new();
        INITIALIZE.call_once(|| {
            representations::initialize();
            // Tiny component contractions do not benefit from waking the
            // machine-wide Rayon pool for each metric or epsilon tensor.
            symbolic_parallelism::set_symbolica_rayon_enabled(SymbolicParallelism::Serial);
        });
        let mut library = spenso_hep_lib::hep_lib_atom::<
            AbstractIndex,
            MixedTensor<f64, ExplicitKey<AbstractIndex>>,
        >();
        let mink = Minkowski {}.new_rep(4);
        let mut momenta = Vec::new();
        for index in 0..14 {
            let name = spenso::network::tags::register_tensor_symbol(
                symbolica::wrap_symbol!(format!("trace_validation_p{index}")),
                Vec::new(),
                true,
            )
            .unwrap();
            let key = ExplicitKey::from_iter([mink.to_lib()], name, None);
            let components = (0..4)
                .map(|axis| Atom::num(component(index, axis)))
                .collect();
            library.insert_explicit(key.map_canonical(|structure| {
                MixedTensor::Param(ParamTensor::param(
                    DenseTensor::from_storage_data(components, structure)
                        .unwrap()
                        .into(),
                ))
            }));
            momenta.push(function!(name, mink.to_symbolic([])));
        }
        // Explicit metrics in the input must also stay exact: the mixed
        // library's generic metric factory otherwise supplies f64 constants.
        // Simplified open chains can carry the spinor identity as a metric.
        for (representation, lorentzian) in [
            (mink.to_lib(), true),
            (Bispinor {}.new_rep(4).to_lib(), false),
        ] {
            let key = ExplicitKey::from_iter([representation; 2], ETS.metric, None);
            let components = (0..16)
                .map(|flat| {
                    Atom::num(if flat / 4 != flat % 4 {
                        0
                    } else if lorentzian && flat > 0 {
                        -1
                    } else {
                        1
                    })
                })
                .collect();
            library.insert_explicit(key.map_canonical(|structure| {
                MixedTensor::Param(ParamTensor::param(
                    DenseTensor::from_storage_data(components, structure)
                        .unwrap()
                        .into(),
                ))
            }));
        }
        // Idenso's epsilon includes -i: epsilon(0,1,2,3) = -i for the
        // (+---) metric and HEP library's gamma5 = i gamma0 gamma1 gamma2 gamma3.
        let key = ExplicitKey::from_iter([mink.to_lib(); 4], *EPSILON_SYMBOL, None);
        let components = (0..256)
            .map(|flat| {
                let indices = [flat / 64, flat / 16 % 4, flat / 4 % 4, flat % 4];
                if (0..4).any(|i| indices[i + 1..].contains(&indices[i])) {
                    Atom::Zero
                } else {
                    let inversions = (0..4)
                        .map(|i| indices[i + 1..].iter().filter(|&&j| indices[i] > j).count())
                        .sum::<usize>();
                    if inversions % 2 == 0 {
                        -Atom::i()
                    } else {
                        Atom::i()
                    }
                }
            })
            .collect();
        library.insert_explicit(key.map_canonical(|structure| {
            MixedTensor::Param(ParamTensor::param(
                DenseTensor::from_storage_data(components, structure)
                    .unwrap()
                    .into(),
            ))
        }));
        Self {
            library,
            momenta,
            scalar_tensors: RefCell::default(),
        }
    }

    fn trace(&self, length: usize, axial: bool) -> Atom {
        let mut factors: Vec<_> = self.momenta[..length]
            .iter()
            .map(|p| idenso::gamma!(p))
            .collect();
        if axial {
            factors.insert(0, idenso::gamma5!());
        }
        spenso::trace!(&Bispinor {}.new_rep(4); factors)
    }

    fn ordering_slots() -> [Atom; 4] {
        ["order_a", "order_b", "order_c", "order_d"].map(|name| {
            Minkowski {}
                .new_rep(4)
                .slot::<AbstractIndex, _>(symbolica::symbol!(name))
                .to_atom()
        })
    }

    fn ordering_factors(&self) -> Vec<Atom> {
        let [a, b, _, _] = Self::ordering_slots();
        // The a pair has four interior gammas; the b pair has five. Choosing
        // the odd interior first avoids a two-word Chisholm expansion.
        vec![
            idenso::gamma!(&a),
            idenso::gamma!(&self.momenta[0]),
            idenso::gamma!(&b),
            idenso::gamma!(&self.momenta[1]),
            idenso::gamma!(&self.momenta[2]),
            idenso::gamma!(&a),
            idenso::gamma!(&self.momenta[3]),
            idenso::gamma!(&self.momenta[4]),
            idenso::gamma!(&b),
            idenso::gamma!(&self.momenta[5]),
            idenso::gamma!(&self.momenta[6]),
            idenso::gamma!(&self.momenta[7]),
        ]
    }

    fn evaluate(&self, expression: &Atom) -> Atom {
        let settings =
            ParseSettings::default().with_strict_tensor_filter(StrictTensorFilter::ContainsReps);
        let mut network =
            HepNet::<AbstractIndex>::try_from_view(expression.as_view(), &self.library, &settings)
                .unwrap();
        // Exact components make the value independent of contraction order;
        // cost-aware ordering keeps shared-index trace products fast.
        network
            .execute::<Sequential, MinIntermediateCost, _, _, _>(&self.library, &*FUN_LIB)
            .unwrap();
        let value = match network.result_scalar().unwrap() {
            ExecutionResult::One => Atom::one(),
            ExecutionResult::Zero => Atom::Zero,
            ExecutionResult::Val(value) => value.into_owned(),
        };
        assert!(
            matches!(value.as_view(), AtomView::Num(number)
            if matches!(number.get_coeff_view(), CoefficientView::Natural(_, 1, _, 1))),
            "component contraction must produce an exact Gaussian integer, got {value}"
        );
        value
    }

    /// Evaluate an open spinor expression to its dense 4x4 HEP components.
    fn evaluate_components(&self, expression: &Atom) -> HepTensor<AbstractIndex> {
        let settings =
            ParseSettings::default().with_strict_tensor_filter(StrictTensorFilter::ContainsReps);
        let mut network =
            HepNet::<AbstractIndex>::try_from_view(expression.as_view(), &self.library, &settings)
                .unwrap();
        network
            .execute::<Sequential, MinIntermediateCost, _, _, _>(&self.library, &*FUN_LIB)
            .unwrap();
        let ExecutionResult::Val(tensor) = network.result_tensor(&self.library).unwrap() else {
            panic!("an open spinor expression must evaluate to a component tensor");
        };
        tensor.into_owned().to_dense()
    }

    /// Replace each closed metric/epsilon subnetwork, whose arguments are all
    /// sample momenta, by its exact HEP value. Each such subnetwork is
    /// independent: contracting it once and reusing its value across the
    /// polynomial avoids thousands of duplicate network constructions.
    fn close_scalar_subnetworks(&self, simplified: &Atom) -> Atom {
        simplified.replace_map(|atom, _, output| {
            let AtomView::Fun(function) = atom else {
                return;
            };
            if ![ETS.metric, *EPSILON_SYMBOL].contains(&function.get_symbol()) {
                return;
            }
            let closed = function.iter().all(|argument| {
                matches!(argument, AtomView::Fun(vector) if self.momenta.iter().any(
                    |momentum| momentum.get_symbol() == Some(vector.get_symbol())
                ))
            });
            if !closed {
                return;
            }
            let mut tensors = self.scalar_tensors.borrow_mut();
            let value = tensors
                .entry(atom.to_owned())
                .or_insert_with(|| self.evaluate(&atom.to_owned()));
            **output = value.clone();
        })
    }

    #[track_caller]
    fn assert_simplification(&self, expression: &Atom, simplified: &Atom, label: &str) -> Atom {
        let original = self.evaluate(expression);
        let simplified = self.evaluate(&self.close_scalar_subnetworks(simplified));
        assert_eq!(original, simplified, "HEP component mismatch for {label}");
        original
    }

    /// Compare all 16 spinor components of an open chain expression with
    /// those of its simplification. Returns whether any component is nonzero.
    #[track_caller]
    fn assert_open_simplification(
        &self,
        expression: &Atom,
        simplified: &Atom,
        label: &str,
    ) -> bool {
        let original = self.evaluate_components(expression);
        let simplified = self.evaluate_components(&self.close_scalar_subnetworks(simplified));
        // Subtraction aligns the two results' spinor slot orders.
        let mut difference = original
            .sub_fallible(&simplified)
            .expect("HEP components subtract");
        difference.to_param();
        let difference = difference.try_into_parametric().unwrap();
        for (index, component) in difference.iter_flat() {
            assert!(
                component.is_zero(),
                "HEP component {index} mismatch for {label}: {component}"
            );
        }
        let mut original = original;
        original.to_param();
        let original = original.try_into_parametric().unwrap();
        let mut components = 0;
        let mut nonzero = false;
        for (_, component) in original.iter_flat() {
            assert!(
                matches!(component, AtomView::Num(number)
                if matches!(number.get_coeff_view(), CoefficientView::Natural(_, 1, _, 1))),
                "component contraction must produce an exact Gaussian integer, got {component}"
            );
            components += 1;
            nonzero |= !component.is_zero();
        }
        assert_eq!(components, 16, "{label} must have 4x4 spinor components");
        nonzero
    }

    fn evaluate_free_trace_result(
        &self,
        simplified: &Atom,
        slots: &[Atom],
        closing_vectors: &[Atom],
    ) -> Atom {
        // Each output slot occurs in one metric or epsilon per term. Close
        // those subnetworks independently to avoid a rank-length intermediate
        // tensor, preserving the polynomial's factorization.
        let closed = simplified.replace_map(|atom, _, output| {
            let AtomView::Fun(tensor) = atom else {
                return;
            };
            if ![ETS.metric, *EPSILON_SYMBOL].contains(&tensor.get_symbol()) {
                return;
            }
            let mut tensors = self.scalar_tensors.borrow_mut();
            let value = tensors.entry(atom.to_owned()).or_insert_with(|| {
                let vectors = tensor.iter().map(|slot| {
                    &closing_vectors[slots
                        .iter()
                        .position(|expected| expected.as_view() == slot)
                        .expect("kernel tensor arguments retain the explicit slots")]
                });
                self.evaluate(&(atom * Atom::product(vectors).as_view()))
            });
            **output = value.clone();
        });
        self.evaluate(&closed)
    }
}

impl TraceEvaluation {
    fn assert_trace_length(length: usize) {
        let evaluations = [0, 1, 2].map(Self::new);
        for axial in [false, true] {
            let expression = evaluations[0].trace(length, axial);
            let simplified = idenso::tensor::SymbolicTensor::infer(expression.clone())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            let mut nonzero_samples = 0;
            for (sample, evaluation) in evaluations.iter().enumerate() {
                let label = format!("sample {sample}, length {length}, gamma5 {axial}");
                let value = evaluation.assert_simplification(&expression, &simplified, &label);
                nonzero_samples += usize::from(!value.is_zero());
                if sample == 0 && axial && length == 4 {
                    assert_eq!(
                        value,
                        Atom::num(4) * Atom::i(),
                        "gamma5 orientation in the (+---) basis"
                    );
                }
            }
            if length.is_multiple_of(2) && (!axial || length >= 4) {
                assert!(
                    nonzero_samples > 0,
                    "all samples were trivial at length {length}, gamma5 {axial}"
                );
            }
        }
    }

    fn assert_repeated_indices([left, right]: [usize; 2]) {
        let evaluations = [0, 1, 2].map(Self::new);
        let repeated = Minkowski {}
            .new_rep(4)
            .slot::<AbstractIndex, _>(symbolica::symbol!("trace_repeated_mu"));
        for gamma5_position in [None, Some(0), Some(3), Some(14)] {
            let mut factors: Vec<_> = evaluations[0]
                .momenta
                .iter()
                .map(|p| idenso::gamma!(p))
                .collect();
            factors[left] = idenso::gamma!(repeated);
            factors[right] = idenso::gamma!(repeated);
            if let Some(position) = gamma5_position {
                factors.insert(position, idenso::gamma5!());
            }
            let expression = spenso::trace!(&Bispinor {}.new_rep(4); factors);
            let simplified = idenso::tensor::SymbolicTensor::infer(expression.clone())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            for (sample, evaluation) in evaluations.iter().enumerate() {
                let label = format!(
                    "sample {sample}, repeated indices {left}/{right}, gamma5 at {gamma5_position:?}"
                );
                let _ = evaluation.assert_simplification(&expression, &simplified, &label);
            }
        }
    }

    fn assert_free_axial_trace(length: usize) {
        let evaluations = [0, 1, 2].map(Self::new);
        let slots: Vec<_> = (0..length)
            .map(|index| {
                Minkowski {}
                    .new_rep(4)
                    .slot::<AbstractIndex, _>(symbolica::symbol!(format!("free_axial_mu{index}")))
                    .to_atom()
            })
            .collect();
        let closing_vectors: Vec<_> = evaluations[0]
            .momenta
            .iter()
            .zip(&slots)
            .map(|(momentum, slot)| {
                let AtomView::Fun(momentum) = momentum.as_view() else {
                    unreachable!("test momenta are vector functions")
                };
                function!(momentum.get_symbol(), slot)
            })
            .collect();
        let mut reference = Vec::new();
        let mut nonzero_samples = 0;
        for position in [0, 1, length / 2, length] {
            let mut factors: Vec<_> = slots.iter().map(|slot| idenso::gamma!(slot)).collect();
            factors.insert(position, idenso::gamma5!());
            let trace = spenso::trace!(&Bispinor {}.new_rep(4); factors);
            // Simplify before attaching spectators: distinct explicit slots
            // select the standalone axial shortcut rather than its full pass.
            let simplified =
                idenso::tensor::SymbolicTensor::infer((trace).as_atom_view().to_owned())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression();
            assert_ne!(trace, simplified);
            assert_eq!(
                idenso::tensor::SymbolicTensor::infer(simplified.clone())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression(),
                simplified
            );
            // Contract each closing vector at its original gamma before taking
            // the matrix trace. HEP's nested trace boundary would otherwise
            // materialize a tensor with 4^length free Lorentz components before
            // seeing outside vectors. Compact slash arguments use the same
            // registered vector/gamma components and no gamma simplification.
            let mut original_factors: Vec<_> = evaluations[0].momenta[..length]
                .iter()
                .map(|momentum| idenso::gamma!(momentum))
                .collect();
            original_factors.insert(position, idenso::gamma5!());
            let original = spenso::trace!(&Bispinor {}.new_rep(4); original_factors);
            for (sample, evaluation) in evaluations.iter().enumerate() {
                let expected = evaluation.evaluate(&original);
                assert_eq!(
                    expected,
                    evaluation.evaluate_free_trace_result(&simplified, &slots, &closing_vectors),
                    "free axial length {length}, gamma5 position {position}, sample {sample}"
                );
                if position == 0 {
                    nonzero_samples += usize::from(!expected.is_zero());
                    reference.push(expected);
                } else {
                    let sign = if position.is_multiple_of(2) { 1 } else { -1 };
                    assert_eq!(expected, Atom::num(sign) * &reference[sample]);
                }
            }
        }
        assert!(
            nonzero_samples > 0,
            "free axial length {length} is nontrivial"
        );
        if length == 4 {
            assert_eq!(reference[0], Atom::num(4) * Atom::i());
        }
    }

    fn assert_symbolic_dimension_free_trace(length: usize) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let dimension = Atom::var(symbolica::symbol!("spenso::trace_validation_dimension"));
        let slots: Vec<_> = (0..length)
            .map(|index| {
                function!(
                    symbolica::symbol!("spenso::mink"),
                    &dimension,
                    Atom::var(symbolica::symbol!(format!("generic_free_mu{index}")))
                )
            })
            .collect();
        let trace =
            spenso::trace!(&Bispinor {}.new_rep(4); slots.iter().map(|slot| idenso::gamma!(slot)));
        // Keep D symbolic until after simplification, so the generic trace
        // recurrence is exercised independently of the four-dimensional kernel.
        let simplified = idenso::tensor::SymbolicTensor::infer((trace).as_atom_view().to_owned())
            .unwrap()
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap()
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression();
        assert_ne!(trace, simplified);
        assert_eq!(
            idenso::tensor::SymbolicTensor::infer(simplified.clone())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression(),
            simplified
        );
        let specialize = |expression: &Atom| {
            expression.replace_map(|atom, _, output| {
                if atom == dimension.as_view() {
                    **output = Atom::num(4);
                }
            })
        };
        let simplified = specialize(&simplified);
        let slots: Vec<_> = slots.iter().map(specialize).collect();
        let closing_vectors: Vec<_> = evaluations[0]
            .momenta
            .iter()
            .zip(&slots)
            .map(|(momentum, slot)| {
                let AtomView::Fun(momentum) = momentum.as_view() else {
                    unreachable!("test momenta are vector functions")
                };
                function!(momentum.get_symbol(), slot)
            })
            .collect();
        // HEP evaluates raw 4x4 gamma matrices with the same vectors contracted
        // at their original gammas; it does not simplify the gamma expression.
        let original = evaluations[0].trace(length, false);
        let mut nonzero_samples = 0;
        for (sample, evaluation) in evaluations.iter().enumerate() {
            let expected = evaluation.evaluate(&original);
            assert_eq!(
                expected,
                evaluation.evaluate_free_trace_result(&simplified, &slots, &closing_vectors),
                "symbolic dimension specialized to 4, length {length}, sample {sample}"
            );
            nonzero_samples += usize::from(!expected.is_zero());
        }
        assert!(
            nonzero_samples > 0,
            "the component comparison must be nontrivial"
        );
    }

    fn assert_late_metric(length: usize, axial: bool, generic_dimension: bool) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let dimension = symbolica::symbol!("spenso::late_metric_dimension");
        let representation = if generic_dimension {
            Minkowski {}.new_rep(dimension)
        } else {
            Minkowski {}.new_rep(4)
        };
        let slots: Vec<_> = (0..length)
            .map(|i| representation.pattern(symbolica::symbol!(format!("late_metric_mu{i}"))))
            .collect();
        let factors = axial
            .then(|| idenso::gamma5!())
            .into_iter()
            .chain(slots.iter().map(|slot| idenso::gamma!(slot)));
        let trace = spenso::trace!(&Bispinor {}.new_rep(4); factors);
        // Evaluate first: this must exercise substitution into the factored
        // metric/epsilon polynomial, not index contraction inside the trace.
        let evaluated = idenso::tensor::SymbolicTensor::infer((trace).as_atom_view().to_owned())
            .unwrap()
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap()
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression();
        let specialize = |expression: &Atom| {
            expression.replace_map(|atom, _, out| {
                if atom == Atom::var(dimension).as_view() {
                    **out = Atom::num(4);
                }
            })
        };
        for right in [1, length / 2] {
            let metric = spenso::g!(&slots[0], &slots[right]);
            let late = &metric * &evaluated;
            let result = idenso::tensor::SymbolicTensor::infer((late).as_atom_view().to_owned())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            assert_ne!(late, result);
            assert!(
                !result.has_repeated_explicit_indices(),
                "remaining contraction at length {length}, axial {axial}, metric endpoints 0/{right}"
            );
            assert_eq!(
                idenso::tensor::SymbolicTensor::infer((result).as_atom_view().to_owned())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression(),
                result
            );
            let result = specialize(&result);
            let remaining: Vec<_> = slots
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != 0 && *i != right)
                .map(|(i, slot)| (i, specialize(slot)))
                .collect();
            let closing: Vec<_> = remaining
                .iter()
                .map(|(i, slot)| function!(evaluations[0].momenta[*i].get_symbol().unwrap(), slot))
                .collect();
            let slots: Vec<_> = remaining.into_iter().map(|(_, slot)| slot).collect();
            let repeated =
                specialize(&representation.pattern(symbolica::symbol!("late_metric_internal")));
            let factors = axial
                .then(|| idenso::gamma5!())
                .into_iter()
                .chain((0..length).map(|i| {
                    idenso::gamma!(if i == 0 || i == right {
                        &repeated
                    } else {
                        &evaluations[0].momenta[i]
                    })
                }));
            // The oracle contracts the original gamma matrices, with the
            // external metric sewn as a repeated Lorentz index. It uses no
            // simplified trace or symbolic gamma identity.
            let original = spenso::trace!(&Bispinor {}.new_rep(4); factors);
            let mut nonzero = false;
            for evaluation in &evaluations {
                let expected = evaluation.evaluate(&original);
                assert_eq!(
                    expected,
                    evaluation.evaluate_free_trace_result(&result, &slots, &closing)
                );
                nonzero |= !expected.is_zero();
            }
            assert!(nonzero, "late metric oracle must be nontrivial");
        }
    }
}

/// Whether a sharing trace starts with `gamma5`.
#[derive(Clone, Copy, Debug)]
enum Chirality {
    Vector,
    Axial,
}

/// The Lorentz dimension of the sharing words' indices and slashes.
#[derive(Clone, Copy, Debug)]
enum Dimension {
    Four,
    /// Simplified with a symbolic dimension `D`, then specialized to four
    /// for the HEP oracle so the generic recurrence is checked too.
    Symbolic,
}

/// Order in which a word carries its shared dummy indices.
#[derive(Clone, Copy, Debug)]
enum IndexOrder {
    Forward,
    /// The second word of a product carries the indices in reverse order.
    Reversed,
}

/// A gamma of a test word.
#[derive(Clone, Copy, Debug)]
enum ChainLetter {
    /// A Lorentz dummy occurring twice in the chain or product.
    Summed(usize),
    /// A gamma slashed by the validation momentum with this position.
    Slash(usize),
}

use ChainLetter::{Slash, Summed};

/// `gamma^mu S gamma_mu` with five slashed gammas in `S`.
const LONG_SANDWICH: &[ChainLetter] = &[
    Summed(0),
    Slash(0),
    Slash(1),
    Slash(2),
    Slash(3),
    Slash(4),
    Summed(0),
];
const NESTED_PAIRS: &[ChainLetter] = &[Summed(0), Summed(1), Slash(0), Summed(1), Summed(0)];
const CROSSING_PAIRS: &[ChainLetter] = &[
    Summed(0),
    Summed(1),
    Slash(0),
    Summed(0),
    Slash(1),
    Summed(1),
];
const THREE_CROSSING_PAIRS: &[ChainLetter] = &[
    Summed(0),
    Summed(1),
    Summed(2),
    Slash(0),
    Summed(0),
    Summed(1),
    Slash(1),
    Summed(2),
];
/// The open chain of the `chain/*/contracted_8` benchmark.
const INTERLEAVED_PAIRS: &[ChainLetter] = &[
    Summed(0),
    Slash(1),
    Summed(1),
    Slash(3),
    Summed(0),
    Slash(5),
    Summed(1),
    Slash(7),
];
const REPEATED_SLASHES: &[ChainLetter] =
    &[Slash(0), Slash(1), Slash(2), Slash(0), Slash(3), Slash(1)];
const SLASHES_AROUND_A_PAIR: &[ChainLetter] =
    &[Slash(0), Summed(0), Slash(1), Slash(0), Summed(0), Slash(2)];
/// Traces sharing two dummies, each also sharing two with the chain below.
const TWO_TRACES: [&[ChainLetter]; 2] = [
    &[Summed(0), Slash(0), Summed(1), Slash(1)],
    &[
        Summed(1),
        Slash(2),
        Summed(0),
        Summed(2),
        Slash(3),
        Summed(3),
    ],
];
const CHAIN_OF_TWO_TRACES: &[ChainLetter] = &[Summed(3), Slash(4), Summed(2)];
/// A two-gamma trace between two traces it links.
const THREE_TRACES: [&[ChainLetter]; 3] = [
    &[Summed(0), Summed(1)],
    &[Summed(1), Slash(0), Summed(2), Slash(1)],
    &[Summed(2), Slash(2), Summed(0), Slash(3)],
];
/// Traces whose merged word keeps ten slashes, the shortest word whose
/// polynomial is not unique in four dimensions.
const TEN_SLASHES: [&[ChainLetter]; 2] = [
    &[Summed(0), Slash(0)],
    &[
        Summed(0),
        Slash(1),
        Slash(2),
        Slash(3),
        Slash(4),
        Slash(5),
        Slash(6),
        Slash(7),
        Slash(8),
        Slash(9),
    ],
];

/// A spinor matrix around the shared gammas of an open chain.
#[derive(Clone, Copy, Debug)]
enum ChainMatrix {
    Gamma0,
    Gamma5,
    ProjectorPlus,
    ProjectorMinus,
}

use ChainMatrix::{Gamma0, Gamma5, ProjectorMinus, ProjectorPlus};

impl ChainMatrix {
    fn atom(self) -> Atom {
        let projector = |symbol| {
            FunctionBuilder::new(symbol)
                .add_arg(Atom::var(SPENSO_TAG.chain_in))
                .add_arg(Atom::var(SPENSO_TAG.chain_out))
                .finish()
        };
        match self {
            Self::Gamma0 => gamma0!(),
            Self::Gamma5 => gamma5!(),
            Self::ProjectorPlus => projector(AGS.projp),
            Self::ProjectorMinus => projector(AGS.projm),
        }
    }
}

impl Dimension {
    fn symbol() -> Atom {
        Atom::var(symbol!("spenso::sharing_validation_dimension"))
    }

    fn atom(self) -> Atom {
        match self {
            Self::Four => Atom::num(4),
            Self::Symbolic => Self::symbol(),
        }
    }

    fn specialize(self, expression: &Atom) -> Atom {
        match self {
            Self::Four => expression.clone(),
            Self::Symbolic => {
                let dimension = Self::symbol();
                expression.replace_map(|atom, _, output| {
                    if atom == dimension.as_view() {
                        **output = Atom::num(4);
                    }
                })
            }
        }
    }
}

/// Words sharing contracted Lorentz dummies across a trace product or a
/// trace and an open chain, built on `bis(4)` so `Tr 1 = 4` in every
/// dimension.
impl TraceEvaluation {
    const SECOND_WORD_MOMENTA: usize = 7;

    fn simplify(expression: &Atom) -> Atom {
        Self::simplify_with(expression, GammaSimplifySettings::default())
    }

    fn simplify_with(expression: &Atom, settings: GammaSimplifySettings) -> Atom {
        Self::simplify_in(expression, settings, EpsilonConvention::default())
    }

    fn simplify_in(
        expression: &Atom,
        settings: GammaSimplifySettings,
        convention: EpsilonConvention,
    ) -> Atom {
        SymbolicTensor::infer(expression.clone())
            .unwrap()
            .simplify_algebra(
                &AlgebraSettings {
                    gamma: Some(settings),
                    epsilon: true,
                    ..Default::default()
                }
                .with_epsilon_convention(convention),
            )
            .unwrap()
            .contract(ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression()
    }

    /// Spread `shared` dummies evenly over `length` gammas; the remaining
    /// gammas are slashed by consecutive momenta from `first_momentum`.
    fn sharing_word(
        &self,
        dimension: Dimension,
        [length, shared]: [usize; 2],
        first_momentum: usize,
        order: IndexOrder,
    ) -> Vec<Atom> {
        let dimension = dimension.atom();
        let mink = symbol!("spenso::mink");
        let shared_positions: Vec<_> = (0..shared).map(|k| k * length / shared).collect();
        let mut momenta = self.momenta[first_momentum..].iter();
        (0..length)
            .map(
                |position| match shared_positions.iter().position(|&p| p == position) {
                    Some(k) => {
                        let label = match order {
                            IndexOrder::Forward => k,
                            IndexOrder::Reversed => shared - 1 - k,
                        };
                        let index = symbol!(format!("sharing_validation_mu{label}"));
                        gamma!(function!(mink, &dimension, Atom::var(index)))
                    }
                    None => {
                        let momentum = momenta.next().expect("enough validation momenta");
                        gamma!(function!(
                            momentum.get_symbol().unwrap(),
                            function!(mink, &dimension)
                        ))
                    }
                },
            )
            .collect()
    }

    /// `Tr(A) Tr(B)`, where `B` carries the shared dummies of `A` reversed.
    fn coupled_traces(
        &self,
        shape: [usize; 2],
        chirality: Chirality,
        dimension: Dimension,
    ) -> Atom {
        let spin = Bispinor {}.new_rep(4);
        let [first, second] = [
            (0, IndexOrder::Forward),
            (Self::SECOND_WORD_MOMENTA, IndexOrder::Reversed),
        ]
        .map(|(first_momentum, order)| {
            let mut word = self.sharing_word(dimension, shape, first_momentum, order);
            if let Chirality::Axial = chirality {
                word.insert(0, gamma5!());
            }
            trace!(&spin; word)
        });
        first * second
    }

    fn spinor_endpoints() -> [Atom; 2] {
        ["sharing_validation_i", "sharing_validation_j"].map(|name| {
            Bispinor {}
                .new_rep(4)
                .slot::<AbstractIndex, _>(symbol!(name))
                .to_atom()
        })
    }

    /// `Tr(A) chain(L B R)`, where the open chain carries the shared dummies
    /// of `A` reversed in `B`, between the spinor matrices `L` and `R`.
    fn trace_chain(
        &self,
        [trace_length, chain_length, shared]: [usize; 3],
        dimension: Dimension,
        [before, after]: [&[ChainMatrix]; 2],
    ) -> Atom {
        let [start, end] = Self::spinor_endpoints();
        let closed = trace!(&Bispinor {}.new_rep(4); self.sharing_word(
            dimension,
            [trace_length, shared],
            0,
            IndexOrder::Forward,
        ));
        let word = self.sharing_word(
            dimension,
            [chain_length, shared],
            Self::SECOND_WORD_MOMENTA,
            IndexOrder::Reversed,
        );
        let open = chain!(start, end; before
            .iter()
            .map(|matrix| matrix.atom())
            .chain(word)
            .chain(after.iter().map(|matrix| matrix.atom())));
        closed * open
    }

    /// The gammas of `letters`, with slashes by the validation momenta.
    fn word(&self, dimension: Dimension, letters: &[ChainLetter]) -> Vec<Atom> {
        let dimension = dimension.atom();
        let mink = symbol!("spenso::mink");
        letters
            .iter()
            .map(|&letter| match letter {
                Summed(label) => gamma!(function!(
                    mink,
                    &dimension,
                    Atom::var(symbol!(format!("open_chain_validation_mu{label}")))
                )),
                Slash(position) => gamma!(function!(
                    self.momenta[position].get_symbol().unwrap(),
                    function!(mink, &dimension)
                )),
            })
            .collect()
    }

    /// The four-dimensional traces of `traces` times the open chain of
    /// `chain`, sharing their summed letters.
    fn words(&self, traces: &[&[ChainLetter]], chain: Option<&[ChainLetter]>) -> Atom {
        let spin = Bispinor {}.new_rep(4);
        let [start, end] = Self::spinor_endpoints();
        Atom::product(
            traces
                .iter()
                .map(|letters| trace!(&spin; self.word(Dimension::Four, letters)))
                .chain(
                    chain.map(|letters| chain!(start, end; self.word(Dimension::Four, letters))),
                ),
        )
    }

    #[track_caller]
    fn assert_rewritten(expression: &Atom, simplified: &Atom, label: &str) {
        assert_ne!(expression, simplified, "{label} must be rewritten");
        assert!(
            !simplified.contains_symbol(SPENSO_TAG.trace),
            "traces must be evaluated for {label}: {simplified}"
        );
        assert!(
            !simplified.has_repeated_explicit_indices(),
            "contraction must complete for {label}: {simplified}"
        );
    }

    fn assert_coupled_traces((shape, chirality, dimension): ([usize; 2], Chirality, Dimension)) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let expression = evaluations[0].coupled_traces(shape, chirality, dimension);
        let simplified = Self::simplify(&expression);
        let [length, shared] = shape;
        let label =
            format!("traces {length}x{length}, shared {shared}, {chirality:?}, {dimension:?}");
        Self::assert_rewritten(&expression, &simplified, &label);
        let expression = dimension.specialize(&expression);
        let simplified = dimension.specialize(&simplified);
        let mut nonzero = false;
        for (sample, evaluation) in evaluations.iter().enumerate() {
            let value = evaluation.assert_simplification(
                &expression,
                &simplified,
                &format!("{label}, sample {sample}"),
            );
            nonzero |= !value.is_zero();
        }
        assert!(nonzero, "{label} must be nontrivial");
    }

    /// Compare every spinor component of the open chain, not scalar
    /// closures of it, so no matrix error can hide orthogonally to a probe.
    fn assert_trace_chain((shape, dimension): ([usize; 3], Dimension)) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let expression = evaluations[0].trace_chain(shape, dimension, [&[], &[]]);
        let simplified = Self::simplify(&expression);
        let [trace_length, chain_length, shared] = shape;
        let label =
            format!("trace {trace_length} x chain {chain_length}, shared {shared}, {dimension:?}");
        Self::assert_rewritten(&expression, &simplified, &label);
        let expression = dimension.specialize(&expression);
        let simplified = dimension.specialize(&simplified);
        let mut nonzero = false;
        for (sample, evaluation) in evaluations.iter().enumerate() {
            nonzero |= evaluation.assert_open_simplification(
                &expression,
                &simplified,
                &format!("{label}, sample {sample}"),
            );
        }
        assert!(nonzero, "{label} must be nontrivial");
    }

    /// Compare every spinor component of a four-dimensional trace-chain
    /// product whose chain has spinor matrices around its shared gammas, in
    /// both chain orderings.
    fn assert_trace_chain_between((shape, around): ([usize; 3], [&[ChainMatrix]; 2])) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let expression = evaluations[0].trace_chain(shape, Dimension::Four, around);
        let [trace_length, chain_length, shared] = shape;
        for settings in [
            GammaSimplifySettings::repeated_pairs(),
            GammaSimplifySettings::canonical(),
        ] {
            let simplified = Self::simplify_with(&expression, settings);
            let label = format!(
                "trace {trace_length} x chain {chain_length} around {around:?}, shared {shared}, {:?}",
                settings.chain_ordering
            );
            Self::assert_rewritten(&expression, &simplified, &label);
            let mut nonzero = false;
            for (sample, evaluation) in evaluations.iter().enumerate() {
                nonzero |= evaluation.assert_open_simplification(
                    &expression,
                    &simplified,
                    &format!("{label}, sample {sample}"),
                );
            }
            assert!(nonzero, "{label} must be nontrivial");
        }
    }

    /// Two axial traces sharing several indices merge into ordinary traces,
    /// so every epsilon convention gives the same epsilon-free value.
    fn assert_coupled_axial_conventions(shape: [usize; 2]) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let expression = evaluations[0].coupled_traces(shape, Chirality::Axial, Dimension::Four);
        for convention in [
            EpsilonConvention::ImaginaryMinus,
            EpsilonConvention::ImaginaryPlus,
            EpsilonConvention::RealPlus,
            EpsilonConvention::RealMinus,
        ] {
            let simplified =
                Self::simplify_in(&expression, GammaSimplifySettings::default(), convention);
            let [length, shared] = shape;
            let label = format!("axial traces {length}x{length}, shared {shared}, {convention:?}");
            Self::assert_rewritten(&expression, &simplified, &label);
            assert!(
                !simplified.contains_symbol(*EPSILON_SYMBOL),
                "{label} must merge without epsilon: {simplified}"
            );
            let mut nonzero = false;
            for (sample, evaluation) in evaluations.iter().enumerate() {
                let value = evaluation.assert_simplification(
                    &expression,
                    &simplified,
                    &format!("{label}, sample {sample}"),
                );
                nonzero |= !value.is_zero();
            }
            assert!(nonzero, "{label} must be nontrivial");
        }
    }

    /// Compare a four-dimensional product of several coupled words: scalar
    /// values of closed products, every spinor component with a chain.
    fn assert_coupled_words(
        (traces, chain, settings): (
            &[&[ChainLetter]],
            Option<&[ChainLetter]>,
            GammaSimplifySettings,
        ),
    ) {
        let evaluations = [0, 1, 2].map(Self::generic);
        let expression = evaluations[0].words(traces, chain);
        let simplified = Self::simplify_with(&expression, settings);
        let label = format!(
            "traces {traces:?} and chain {chain:?}, {:?}",
            settings.chain_ordering
        );
        Self::assert_rewritten(&expression, &simplified, &label);
        let mut nonzero = false;
        for (sample, evaluation) in evaluations.iter().enumerate() {
            let label = format!("{label}, sample {sample}");
            nonzero |= if chain.is_some() {
                evaluation.assert_open_simplification(&expression, &simplified, &label)
            } else {
                !evaluation
                    .assert_simplification(&expression, &simplified, &label)
                    .is_zero()
            };
        }
        assert!(nonzero, "{label} must be nontrivial");
    }

    /// The open chain of `letters`, with slashes by the validation momenta.
    fn open_chain(&self, dimension: Dimension, letters: &[ChainLetter]) -> Atom {
        let [start, end] = Self::spinor_endpoints();
        chain!(start, end; self.word(dimension, letters))
    }

    /// Compare every spinor component of an open chain whose repeated
    /// letters all contract inside it, in both dimensions and orderings.
    fn assert_open_chain(letters: &[ChainLetter]) {
        let evaluations = [0, 1, 2].map(Self::generic);
        for dimension in [Dimension::Four, Dimension::Symbolic] {
            for settings in [
                GammaSimplifySettings::repeated_pairs(),
                GammaSimplifySettings::canonical(),
            ] {
                let expression = evaluations[0].open_chain(dimension, letters);
                let simplified = Self::simplify_with(&expression, settings);
                let label = format!(
                    "open chain {letters:?}, {dimension:?}, {:?}",
                    settings.chain_ordering
                );
                Self::assert_rewritten(&expression, &simplified, &label);
                let expression = dimension.specialize(&expression);
                let simplified = dimension.specialize(&simplified);
                let mut nonzero = false;
                for (sample, evaluation) in evaluations.iter().enumerate() {
                    nonzero |= evaluation.assert_open_simplification(
                        &expression,
                        &simplified,
                        &format!("{label}, sample {sample}"),
                    );
                }
                assert!(nonzero, "{label} must be nontrivial");
            }
        }
    }
}

/// Fully contracted coupled products are pure polynomials in `D`. Each
/// reference sums `16 sign(P) sign(Q) D^loops` over the Wick pairings `P` and
/// `Q` of the two traces, where `loops` counts the index cycles that the
/// pairings close; at `D = 4` the references match explicit gamma matrices
/// (640 and 8704). The 4x4 case is also the textbook
/// `Tr(γ^μγ^νγ^ργ^σ) Tr(γ_σγ_ργ_νγ_μ) = 16 (3D^2 - 2D)`.
#[test]
fn coupled_symbolic_dimension_traces_match_exact_polynomials() {
    let evaluation = TraceEvaluation::generic(0);
    let d = Dimension::symbol();
    for (length, expected) in [
        (
            4,
            Atom::num(16) * (Atom::num(3) * d.pow(2) - Atom::num(2) * &d),
        ),
        (
            6,
            Atom::num(16)
                * (Atom::num(15) * d.pow(3) - Atom::num(30) * d.pow(2) + Atom::num(16) * &d),
        ),
    ] {
        let expression =
            evaluation.coupled_traces([length, length], Chirality::Vector, Dimension::Symbolic);
        let simplified = TraceEvaluation::simplify(&expression);
        assert_eq!(
            (&simplified - &expected).expand(),
            Atom::Zero,
            "fully contracted {length}x{length} traces: {simplified}"
        );
    }
}

/// A mixed symbolic-D coupled trace retains explicit `(D - 4)` dependence:
/// `Tr(γ^μ p̸ γ^ν q̸) Tr(γ_ν r̸ γ_μ s̸) = 16 [2 (p·r)(q·s) + 2 (p·s)(q·r) + (D - 4)(p·q)(r·s)]`.
#[test]
fn coupled_symbolic_dimension_mixed_trace_matches_exact_polynomial() {
    let evaluation = TraceEvaluation::generic(0);
    let d = Dimension::symbol();
    let mink = symbol!("spenso::mink");
    let momentum = |index: usize| {
        function!(
            evaluation.momenta[index].get_symbol().unwrap(),
            function!(mink, &d)
        )
    };
    let dot = |left: &Atom, right: &Atom| function!(ETS.metric, left, right);
    let p = momentum(0);
    let q = momentum(1);
    let r = momentum(TraceEvaluation::SECOND_WORD_MOMENTA);
    let s = momentum(TraceEvaluation::SECOND_WORD_MOMENTA + 1);
    let expected = Atom::num(16)
        * (Atom::num(2) * dot(&p, &r) * dot(&q, &s)
            + Atom::num(2) * dot(&p, &s) * dot(&q, &r)
            + (&d - Atom::num(4)) * dot(&p, &q) * dot(&r, &s));

    let expression = evaluation.coupled_traces([4, 2], Chirality::Vector, Dimension::Symbolic);
    let simplified = TraceEvaluation::simplify(&expression);
    assert_eq!(
        (&simplified - &expected).expand(),
        Atom::Zero,
        "mixed 4x4 shared-2 traces: {simplified}"
    );
}

/// A fully contracted trace times chain is a multiple of the spinor
/// identity: by hand, `Tr(γ^μγ^νγ^ργ^σ) γ_σγ_ργ_νγ_μ = 4 (D^2 - (2 - D) D +
/// D^2) = 4 (3D^2 - 2D)`, using `γ_ρ γ^σ γ^ρ = (2 - D) γ^σ`. Closing the
/// chain gives the coupled trace polynomial above, which also fixes the 6x6
/// coefficient `4 (15D^3 - 30D^2 + 16D)`.
#[test]
fn trace_chain_symbolic_dimension_matches_exact_polynomials() {
    let evaluation = TraceEvaluation::generic(0);
    let d = Dimension::symbol();
    let [start, end] = TraceEvaluation::spinor_endpoints();
    let identity = TraceEvaluation::simplify(&chain!(start, end));
    for (length, coefficient) in [
        (
            4,
            Atom::num(4) * (Atom::num(3) * d.pow(2) - Atom::num(2) * &d),
        ),
        (
            6,
            Atom::num(4)
                * (Atom::num(15) * d.pow(3) - Atom::num(30) * d.pow(2) + Atom::num(16) * &d),
        ),
    ] {
        let expression =
            evaluation.trace_chain([length, length, length], Dimension::Symbolic, [&[], &[]]);
        let simplified = TraceEvaluation::simplify(&expression);
        assert_eq!(
            (&simplified - coefficient * &identity).expand(),
            Atom::Zero,
            "fully contracted trace {length} x chain {length}: {simplified}"
        );
    }
}

#[test]
fn late_metrics_contract_four_dimensional_trace_polynomials() {
    TraceEvaluation::assert_late_metric(4, false, false);
    TraceEvaluation::assert_late_metric(10, false, false);
}

#[test]
fn late_metrics_contract_axial_trace_polynomials() {
    TraceEvaluation::assert_late_metric(10, true, false);
    TraceEvaluation::assert_late_metric(12, true, false);
}

#[test]
fn late_metrics_contract_generic_dimensional_trace_polynomials() {
    TraceEvaluation::assert_late_metric(10, false, true);
}

// Keep each arity/pattern below the integration runner's timeout, without
// changing the sample count or repeating algebra generation for every sample.
macro_rules! trace_cases {
    ($method:ident; $( $name:ident: $case:expr ),* $(,)?) => {
        $( #[test] fn $name() { TraceEvaluation::$method($case); } )*
    };
}

trace_cases!(assert_trace_length;
    gamma_trace_1: 1, gamma_trace_2: 2, gamma_trace_3: 3, gamma_trace_4: 4,
    gamma_trace_5: 5, gamma_trace_6: 6, gamma_trace_7: 7, gamma_trace_8: 8,
    gamma_trace_9: 9, gamma_trace_10: 10, gamma_trace_11: 11, gamma_trace_12: 12,
    gamma_trace_13: 13, gamma_trace_14: 14,
);
trace_cases!(assert_repeated_indices;
    cyclic_contraction: [0, 13], short_chisholm: [2, 5],
    odd_long_chisholm: [0, 6], even_long_chisholm: [0, 7],
);
trace_cases!(assert_free_axial_trace;
    explicit_free_axial_trace_4: 4,
    explicit_free_axial_trace_6: 6,
    explicit_free_axial_trace_8: 8,
    explicit_free_axial_trace_10: 10,
    explicit_free_axial_trace_12: 12,
);
trace_cases!(assert_symbolic_dimension_free_trace;
    symbolic_dimension_free_trace_4: 4,
    symbolic_dimension_free_trace_8: 8,
    symbolic_dimension_free_trace_12: 12,
);
trace_cases!(assert_coupled_traces;
    coupled_traces_4x4_shared_2: ([4, 2], Chirality::Vector, Dimension::Four),
    coupled_traces_4x4_shared_4: ([4, 4], Chirality::Vector, Dimension::Four),
    coupled_traces_6x6_shared_2: ([6, 2], Chirality::Vector, Dimension::Four),
    coupled_traces_6x6_shared_4: ([6, 4], Chirality::Vector, Dimension::Four),
    coupled_traces_6x6_shared_6: ([6, 6], Chirality::Vector, Dimension::Four),
    coupled_traces_8x8_shared_4: ([8, 4], Chirality::Vector, Dimension::Four),
    coupled_traces_8x8_shared_6: ([8, 6], Chirality::Vector, Dimension::Four),
    coupled_traces_8x8_shared_3: ([8, 3], Chirality::Vector, Dimension::Four),
    // Merged traces would keep twelve gammas, so these stay apart.
    coupled_traces_8x8_shared_2: ([8, 2], Chirality::Vector, Dimension::Four),
    disjoint_traces_6x6: ([6, 0], Chirality::Vector, Dimension::Four),
    coupled_axial_traces_4x4_shared_2: ([4, 2], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_6x6_shared_2: ([6, 2], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_6x6_shared_4: ([6, 4], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_6x6_shared_6: ([6, 6], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_8x8_shared_3: ([8, 3], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_8x8_shared_4: ([8, 4], Chirality::Axial, Dimension::Four),
    coupled_axial_traces_8x8_shared_6: ([8, 6], Chirality::Axial, Dimension::Four),
    disjoint_axial_traces_6x6: ([6, 0], Chirality::Axial, Dimension::Four),
    symbolic_dimension_coupled_traces_4x4_shared_2: ([4, 2], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_4x4_shared_4: ([4, 4], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_6x6_shared_2: ([6, 2], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_6x6_shared_4: ([6, 4], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_6x6_shared_6: ([6, 6], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_8x8_shared_4: ([8, 4], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_coupled_traces_8x8_shared_6: ([8, 6], Chirality::Vector, Dimension::Symbolic),
    symbolic_dimension_disjoint_traces_6x6: ([6, 0], Chirality::Vector, Dimension::Symbolic),
);
trace_cases!(assert_trace_chain;
    trace_chain_4_3_shared_2: ([4, 3, 2], Dimension::Four),
    trace_chain_6_4_shared_2: ([6, 4, 2], Dimension::Four),
    trace_chain_6_5_shared_4: ([6, 5, 4], Dimension::Four),
    trace_chain_8_6_shared_4: ([8, 6, 4], Dimension::Four),
    trace_chain_2_4_shared_1: ([2, 4, 1], Dimension::Four),
    trace_chain_6_5_shared_3: ([6, 5, 3], Dimension::Four),
    trace_chain_8_6_shared_2: ([8, 6, 2], Dimension::Four),
    trace_chain_10_7_shared_3: ([10, 7, 3], Dimension::Four),
    symbolic_dimension_trace_chain_4_3_shared_2: ([4, 3, 2], Dimension::Symbolic),
    symbolic_dimension_trace_chain_6_4_shared_2: ([6, 4, 2], Dimension::Symbolic),
    symbolic_dimension_trace_chain_6_5_shared_4: ([6, 5, 4], Dimension::Symbolic),
    symbolic_dimension_trace_chain_8_6_shared_4: ([8, 6, 4], Dimension::Symbolic),
);
trace_cases!(assert_trace_chain_between;
    trace_chain_between_gamma5_and_projector: ([4, 3, 2], [&[Gamma5], &[ProjectorPlus]]),
    trace_chain_between_projector_and_gamma0_gamma5: (
        [6, 4, 2],
        [&[ProjectorMinus], &[Gamma0, Gamma5]],
    ),
    two_gamma_trace_chain_between_gamma0_and_gamma5: ([2, 3, 1], [&[Gamma0], &[Gamma5]]),
    trace_chain_after_projector_and_gamma0: ([6, 5, 3], [&[ProjectorPlus, Gamma0], &[]]),
);
trace_cases!(assert_coupled_axial_conventions;
    axial_traces_4x4_shared_2_in_every_convention: [4, 2],
    axial_traces_6x6_shared_2_in_every_convention: [6, 2],
);
trace_cases!(assert_coupled_words;
    two_traces_and_a_chain: (
        &TWO_TRACES[..],
        Some(CHAIN_OF_TWO_TRACES),
        GammaSimplifySettings::repeated_pairs(),
    ),
    two_traces_and_a_canonical_chain: (
        &TWO_TRACES[..],
        Some(CHAIN_OF_TWO_TRACES),
        GammaSimplifySettings::canonical(),
    ),
    three_traces: (&THREE_TRACES[..], None, GammaSimplifySettings::default()),
    two_traces_keeping_ten_slashes: (
        &TEN_SLASHES[..],
        None,
        GammaSimplifySettings::default(),
    ),
);
trace_cases!(assert_open_chain;
    open_chain_long_sandwich: LONG_SANDWICH,
    open_chain_nested_pairs: NESTED_PAIRS,
    open_chain_crossing_pairs: CROSSING_PAIRS,
    open_chain_three_crossing_pairs: THREE_CROSSING_PAIRS,
    open_chain_interleaved_pairs: INTERLEAVED_PAIRS,
    open_chain_repeated_slashes: REPEATED_SLASHES,
    open_chain_slashes_around_a_pair: SLASHES_AROUND_A_PAIR,
);

#[test]
fn repeated_slashes_match_exact_hep_tensor_contractions() {
    for sample in 0..3 {
        let evaluation = TraceEvaluation::new(sample);
        for order in [
            [0, 0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6, 0],
            [0, 1, 0, 2, 3, 4, 5, 6],
        ] {
            for axial in [false, true] {
                let mut factors: Vec<_> = order
                    .iter()
                    .map(|&index| idenso::gamma!(&evaluation.momenta[index]))
                    .collect();
                if axial {
                    factors.insert(3, idenso::gamma5!());
                }
                let expression = spenso::trace!(&Bispinor {}.new_rep(4); factors);
                let label = format!("sample {sample}, repeated slashes {order:?}, gamma5 {axial}");
                let simplified = idenso::tensor::SymbolicTensor::infer(expression.clone())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression();
                let _ = evaluation.assert_simplification(&expression, &simplified, &label);
            }
        }
    }
}

#[test]
fn repeated_pair_order_and_cyclic_cuts_match_exact_hep_contractions() {
    let evaluations = [0, 1, 2].map(TraceEvaluation::generic);
    let bis = Bispinor {}.new_rep(4);
    let factors = evaluations[0].ordering_factors();
    let original = spenso::trace!(&bis; factors.clone());
    let mut cases = [0, 5, 8]
        .map(|cut| {
            let mut rotated = factors.clone();
            rotated.rotate_left(cut);
            spenso::trace!(&bis; rotated)
        })
        .to_vec();
    // Contract b through its odd interior, then a through its odd interior.
    // Each identity contributes -2, leaving four times this eight-gamma word.
    let odd_first_factors =
        [3, 4, 0, 2, 1, 5, 6, 7].map(|index| idenso::gamma!(&evaluations[0].momenta[index]));
    cases.push(Atom::num(4) * spenso::trace!(&bis; odd_first_factors));
    let simplified: Vec<_> = cases
        .iter()
        .map(|expression| {
            idenso::tensor::SymbolicTensor::infer(expression.clone())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression()
        })
        .collect();
    for (sample, evaluation) in evaluations.iter().enumerate() {
        let expected = evaluation.evaluate(&original);
        assert!(
            !expected.is_zero(),
            "ordering sample {sample} must be nonzero"
        );
        for (case, (expression, simplified)) in cases.iter().zip(&simplified).enumerate() {
            let label = format!("pair order/cyclic cut {case}, sample {sample}");
            assert_eq!(
                evaluation.assert_simplification(expression, simplified, &label),
                expected
            );
        }
    }
}

#[test]
fn external_metric_trace_matches_exact_hep_contractions() {
    let evaluations = [0, 1, 2].map(TraceEvaluation::generic);
    let bis = Bispinor {}.new_rep(4);
    let [a, b, c, d] = TraceEvaluation::ordering_slots();
    let repeated = spenso::trace!(&bis; evaluations[0].ordering_factors());
    let mut factors = evaluations[0].ordering_factors();
    factors[5] = idenso::gamma!(&c);
    factors[8] = idenso::gamma!(&d);
    let original = spenso::g!(&a, &c) * spenso::g!(&b, &d) * spenso::trace!(&bis; factors);
    let precontracted = SymbolicTensor::infer(original.clone())
        .unwrap()
        .contract(ContractSettings::default().without_rank_one_tensors())
        .unwrap()
        .into_expression();
    assert_ne!(
        original, precontracted,
        "external metrics must reach the trace body"
    );
    let cases = [original, precontracted];
    let simplified = cases.each_ref().map(|expression| {
        idenso::tensor::SymbolicTensor::infer(expression.clone())
            .unwrap()
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap()
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression()
    });
    for (sample, evaluation) in evaluations.iter().enumerate() {
        let expected = evaluation.evaluate(&repeated);
        assert!(
            !expected.is_zero(),
            "metric sample {sample} must be nonzero"
        );
        for (case, (expression, simplified)) in cases.iter().zip(&simplified).enumerate() {
            let label = format!("external metric route {case}, sample {sample}");
            assert_eq!(
                evaluation.assert_simplification(expression, simplified, &label),
                expected
            );
        }
    }
}

#[test]
fn axial_pair_order_and_gamma5_positions_match_exact_hep_contractions() {
    let evaluations = [0, 1, 2].map(TraceEvaluation::generic);
    let bis = Bispinor {}.new_rep(4);
    let positions = [0, 3, 6, 12];
    let cases = positions.map(|position| {
        let mut factors = evaluations[0].ordering_factors();
        factors.insert(position, idenso::gamma5!());
        spenso::trace!(&bis; factors)
    });
    let simplified = cases.each_ref().map(|expression| {
        idenso::tensor::SymbolicTensor::infer(expression.clone())
            .unwrap()
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap()
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression()
    });
    for (sample, evaluation) in evaluations.iter().enumerate() {
        let expected = evaluation.evaluate(&cases[0]);
        assert!(
            !expected.is_zero(),
            "axial ordering sample {sample} must be nonzero"
        );
        for ((position, expression), simplified) in positions.iter().zip(&cases).zip(&simplified) {
            let label = format!("gamma5 position {position}, sample {sample}");
            let value = evaluation.assert_simplification(expression, simplified, &label);
            // Moving gamma5 past each ordinary gamma changes the sign; this
            // also covers cuts with gamma5 inside a candidate contracted pair.
            let sign = if position % 2 == 0 { 1 } else { -1 };
            assert_eq!(value, Atom::num(sign) * &expected, "{label}");
        }
    }
}

#[test]
fn reversed_axial_words_match_exact_hep_components() {
    use idenso::dirac::{AGS, GammaSimplifySettings};
    use spenso::network::tags::SPENSO_TAG as T;
    use symbolica::atom::FunctionBuilder;

    let evaluation = TraceEvaluation::new(0);
    let spin = Bispinor {}.new_rep(4);
    for length in [2, 3, 4, 6] {
        for position in [0, length / 2, length] {
            for paired in [false, true] {
                let mut word = evaluation.momenta[..length]
                    .iter()
                    .map(|p| idenso::gamma!(p))
                    .collect::<Vec<_>>();
                word.insert(position, idenso::gamma5!());
                if paired {
                    word.push(idenso::gamma5!());
                }
                let reversed = word
                    .iter()
                    .map(|factor| {
                        let AtomView::Fun(factor) = factor.as_view() else {
                            unreachable!()
                        };
                        assert!([AGS.gamma, AGS.gamma5].contains(&factor.get_symbol()));
                        let mut result = FunctionBuilder::new(factor.get_symbol())
                            .add_arg(Atom::var(T.chain_out))
                            .add_arg(Atom::var(T.chain_in));
                        for argument in factor.iter().skip(2) {
                            result = result.add_arg(argument);
                        }
                        result.finish()
                    })
                    .collect::<Vec<_>>();
                let input = spenso::trace!(&spin; &reversed);
                let forward = spenso::trace!(&spin; word.iter().rev());
                assert_eq!(
                    evaluation.evaluate(&input),
                    evaluation.evaluate(&forward),
                    "transpose identity"
                );
                let simplified = SymbolicTensor::infer(input.clone())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression();
                let value =
                    evaluation.assert_simplification(&input, &simplified, "reversed axial word");
                if length == 4 && !paired {
                    assert_eq!(
                        value,
                        Atom::num(if position % 2 == 0 { 4 } else { -4 }) * Atom::i(),
                        "epsilon orientation in (+---) basis"
                    );
                }
            }
        }
    }
}
