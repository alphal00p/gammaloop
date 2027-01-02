//! Amplitude and cross-section requests: immutable generation criteria with Python hooks.
//!
//! Both Python request classes wrap one [`RequestCore`], which owns the native request, its
//! model and the Python execution preferences. The classes share every method through
//! [`request_class!`] and differ only in their kind-specific methods.

use super::{
    Arc, Bound, BridgesInput, DiagramPredicate, DressingPredicate, GenerationType, Hook, HookMask,
    IntoPyObjectExt, LoopMomentumBases, Model, NamingInput, NonNegativeInt, NumeratorFields,
    OnePiInput, OrdersInput, Predicate, Py, PyAny, PyAnyMethods, PyCounts, PyCuts, PyDict,
    PyDictMethods, PyErrExt, PyLoops, PyOrders, PyPlanReport, PyProcess, PyRestrict, PyResult,
    PyRun, PySymmetrize, PyTopologyRules, PyTraverseError, PyTypeError, PyValueError, PyVisit,
    Python, PythonExpression, QgrafOptionsInput, RangeInput, Request, RestrictFields,
    SelectorInput, SkeletonPredicate, TopologyFields, TopologyRules, VertexInput, VetoInput, error,
    execution, json, pyclass, pymethods,
};
use crate::amplitude::PyAmplitude;
use feynkit_amplitude::AmplitudeOptions;
use pyo3::{IntoPyObject, PyRefMut};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;

use super::results;
use super::results::{PyDiagramSet, PyFeynmanDiagramSet};

#[cfg(feature = "python-stubs")]
use super::hooks::{DiagramView, DressingView, PredicateDecorator, SkeletonView};
#[cfg(feature = "python-stubs")]
use super::overloads::{Literal, NoneArgument};
use super::{InlineTopology, PyAmplitudeOptions};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass;
use symbolica::api::python::ConvertibleToExpression;

/// Keywords shared by the request-creating `Process` methods, before validation.
pub(super) struct RequestKeywords<'a> {
    pub(super) orders: Option<OrdersInput>,
    pub(super) restrict: Option<&'a PyRestrict>,
    pub(super) restrict_fields: RestrictFields,
    pub(super) topology: Option<&'a PyTopologyRules>,
    pub(super) inline_topology: InlineTopology,
    pub(super) cuts: Option<&'a PyCuts>,
    pub(super) symmetrize: Option<&'a PySymmetrize>,
    pub(super) prune_skeletons: Option<SkeletonPredicate>,
    pub(super) prune_dressings: Option<DressingPredicate>,
    pub(super) select: Option<DiagramPredicate>,
}

/// The state shared by [`PyAmplitudeRequest`] and [`PyCrossSectionRequest`]: the validated
/// native request, its model, the Python hooks and the Python-only execution preferences.
pub(super) struct RequestCore {
    pub(super) inner: Request,
    pub(super) model: Arc<Model>,
    pub(super) prune_skeletons: Option<Py<PyAny>>,
    pub(super) prune_dressings: Option<Py<PyAny>>,
    pub(super) select: Option<Py<PyAny>>,
    pub(super) worker_hooks: HookMask,
    pub(super) check_heredity: bool,
}

impl RequestCore {
    /// Apply the creation keywords to `inner` and validate the result against `model`.
    ///
    /// # Errors
    ///
    /// Raises TypeError for conflicting keyword groups and GenerationError when the request
    /// does not validate in `model`.
    pub(super) fn new(
        model: Arc<Model>,
        mut inner: Request,
        keywords: RequestKeywords<'_>,
    ) -> PyResult<Self> {
        let restrict = PyRestrict::resolve(keywords.restrict, keywords.restrict_fields)?;
        let topology = PyTopologyRules::resolve(keywords.topology, keywords.inline_topology)?;
        if let Some(orders) = keywords.orders {
            inner = inner.with_orders(orders.into());
        }
        if let Some(restrict) = restrict {
            inner = inner.with_restrict(restrict);
        }
        if let Some(topology) = topology {
            inner = inner.with_topology(topology);
        }
        if let Some(cuts) = keywords.cuts {
            inner = inner.with_cuts(cuts.inner.clone());
        }
        if let Some(symmetrize) = keywords.symmetrize {
            inner = inner.with_symmetrize(symmetrize.inner);
        }
        inner.validate_in(&model).map_err(error::generation)?;
        Ok(Self {
            inner,
            model,
            prune_skeletons: keywords.prune_skeletons.map(Predicate::into_callback),
            prune_dressings: keywords.prune_dressings.map(Predicate::into_callback),
            select: keywords.select.map(Predicate::into_callback),
            worker_hooks: HookMask::default(),
            check_heredity: false,
        })
    }

    /// A refined copy: `refine` updates the native request, which is validated again, while
    /// the hooks, their worker permissions and the execution preferences carry over.
    fn refined(
        &self,
        py: Python<'_>,
        refine: impl FnOnce(Request) -> PyResult<Request>,
    ) -> PyResult<Self> {
        let inner = refine(self.inner.clone())?;
        inner.validate_in(&self.model).map_err(error::generation)?;
        let hook = |hook: &Option<Py<PyAny>>| hook.as_ref().map(|hook| hook.clone_ref(py));
        Ok(Self {
            inner,
            model: Arc::clone(&self.model),
            prune_skeletons: hook(&self.prune_skeletons),
            prune_dressings: hook(&self.prune_dressings),
            select: hook(&self.select),
            worker_hooks: self.worker_hooks,
            check_heredity: self.check_heredity,
        })
    }

    /// A refined copy whose topology rules `refine` updates.
    fn refined_topology(
        &self,
        py: Python<'_>,
        refine: impl FnOnce(TopologyRules) -> PyResult<TopologyRules>,
    ) -> PyResult<Self> {
        self.refined(py, |request| {
            let topology = refine(request.topology().clone())?;
            Ok(request.with_topology(topology))
        })
    }

    /// A refined copy with the set `fields` overriding its topology rules.
    fn with_topology_fields(&self, py: Python<'_>, fields: TopologyFields) -> PyResult<Self> {
        self.refined_topology(py, |rules| fields.apply(rules))
    }

    /// A refined copy whose restrictions also include the set `fields` clauses.
    fn with_restrict_fields(&self, py: Python<'_>, fields: RestrictFields) -> PyResult<Self> {
        let restrict = PyRestrict::resolve(None, fields)?;
        self.refined(py, |request| {
            Ok(match restrict {
                Some(restrict) => request.with_restrict(restrict),
                None => request,
            })
        })
    }

    /// Store `callback` as the `hook` predicate and return it, as a decorator does.
    fn set_hook(
        &mut self,
        py: Python<'_>,
        hook: Hook,
        callback: Py<PyAny>,
        thread_safe: bool,
    ) -> Py<PyAny> {
        let slot = match hook {
            Hook::Skeleton => {
                self.worker_hooks.skeletons = thread_safe;
                &mut self.prune_skeletons
            }
            Hook::Dressing => {
                self.worker_hooks.dressings = thread_safe;
                &mut self.prune_dressings
            }
            Hook::Select => {
                self.worker_hooks.select = thread_safe;
                &mut self.select
            }
        };
        *slot = Some(callback.clone_ref(py));
        callback
    }

    /// The parameterized decorator ``functools.partial(request.<hook>, thread_safe=...)``.
    fn hook_decorator(
        request: &Bound<'_, PyAny>,
        hook: Hook,
        thread_safe: bool,
    ) -> PyResult<Py<PyAny>> {
        // functools owns parameterized decorator binding and participates in Python GC.
        let py = request.py();
        let name = match hook {
            Hook::Skeleton => "prune_skeletons",
            Hook::Dressing => "prune_dressings",
            Hook::Select => "select",
        };
        let kwargs = PyDict::new(py);
        kwargs.set_item("thread_safe", thread_safe)?;
        py.import("functools")?
            .getattr("partial")?
            .call((request.getattr(name)?,), Some(&kwargs))
            .map(Bound::unbind)
    }

    fn count(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyCounts> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let model = Arc::clone(&self.model);
        execution::execute(
            py,
            Arc::clone(&model),
            Some(self),
            inline_run.as_ref().or(run),
            Some("Counting diagrams"),
            move |request, run| request.expect("request execution").count(model, &run),
        )
        .map(PyCounts)
    }

    fn explain(&self, py: Python<'_>) -> PyResult<PyPlanReport> {
        let model = Arc::clone(&self.model);
        execution::execute(
            py,
            Arc::clone(&model),
            Some(self),
            None,
            None,
            move |request, _| request.expect("request execution").explain(&model),
        )
        .map(Into::into)
    }

    /// Compact diagrams without numerators.
    pub(super) fn compact(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyDiagramSet> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let model = Arc::clone(&self.model);
        let inner = execution::execute(
            py,
            Arc::clone(&model),
            Some(self),
            inline_run.as_ref().or(run),
            Some("Generating diagrams"),
            move |request, run| request.expect("request execution").generate(model, &run),
        )?;
        Ok(PyDiagramSet {
            inner: Arc::new(inner),
            model: Arc::clone(&self.model),
        })
    }

    /// Feynman diagrams with numerators, generated and constructed under one Run.
    pub(super) fn feynman_diagrams(
        &self,
        py: Python<'_>,
        fields: NumeratorFields,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyFeynmanDiagramSet> {
        let options = fields.into_options()?;
        let inline_run = PyRun::inline(py, run, threads)?;
        let model = Arc::clone(&self.model);
        let inner = execution::execute(
            py,
            Arc::clone(&model),
            Some(self),
            inline_run.as_ref().or(run),
            Some("Generating diagrams"),
            move |request, run| {
                request
                    .expect("request execution")
                    .build(model, &options, &run)
            },
        )?;
        Ok(PyFeynmanDiagramSet {
            inner: Arc::new(inner),
            model: Arc::clone(&self.model),
        })
    }

    /// A ``FeynmanDiagramSet`` when `numerators` is set, else a compact ``DiagramSet``.
    ///
    /// # Errors
    ///
    /// Raises TypeError when numerator settings accompany `numerators=False`.
    pub(super) fn generate(
        &self,
        py: Python<'_>,
        numerators: bool,
        fields: NumeratorFields,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Py<PyAny>> {
        if numerators {
            return self
                .feynman_diagrams(py, fields, run, threads)?
                .into_py_any(py);
        }
        if !fields.is_empty() {
            return Err(PyTypeError::new_err(
                "numerator settings require numerators=True; numerators=False generates \
                 compact diagrams without numerators",
            ));
        }
        self.compact(py, run, threads)?.into_py_any(py)
    }

    /// The coherent sum of the generated Feynman diagrams.
    pub(super) fn amplitude(
        &self,
        py: Python<'_>,
        amplitude_options: AmplitudeOptions,
        fields: NumeratorFields,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyAmplitude> {
        let diagrams = self.feynman_diagrams(py, fields, run, threads)?;
        results::amplitude_of(py, diagrams.inner, amplitude_options)
    }

    fn card(&self) -> String {
        let hooks = [
            ("prune_skeletons", self.prune_skeletons.is_some()),
            ("prune_dressings", self.prune_dressings.is_some()),
            ("select", self.select.is_some()),
        ]
        .into_iter()
        .filter_map(|(name, active)| active.then_some(name))
        .collect::<Vec<_>>();
        super::request_card_html(&self.inner, &self.model, &hooks)
    }

    fn repr(&self, class: &str) -> PyResult<String> {
        // The native serialization owns all physical defaults and omits callable handles.
        // Add the actual Python execution preferences, without reporting dormant native hooks.
        let mut effective = serde_json::to_value(&self.inner)
            .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))?;
        if self.inner.kind() == GenerationType::Amplitude
            && let Some(fields) = effective.as_object_mut()
        {
            // Cuts only select forward-scattering graphs.
            fields.remove("cuts");
        }
        effective["prune_skeletons"] = self.prune_skeletons.is_some().into();
        effective["prune_dressings"] = self.prune_dressings.is_some().into();
        effective["class_dressings"] = self.inner.class_dressings().into();
        effective["select"] = self.select.is_some().into();
        effective["thread_safe_hooks"] = json!({
            "prune_skeletons": self.worker_hooks.skeletons,
            "prune_dressings": self.worker_hooks.dressings,
            "select": self.worker_hooks.select,
        });
        effective["check_heredity"] = self.check_heredity.into();
        Ok(format!("{class}({effective})"))
    }

    fn traverse(&self, visit: &PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.prune_skeletons)?;
        visit.call(&self.prune_dressings)?;
        visit.call(&self.select)
    }

    fn clear(&mut self) {
        self.prune_skeletons = None;
        self.prune_dressings = None;
        self.select = None;
        self.worker_hooks = HookMask::default();
    }
}

// Docstrings of the methods whose stubs are overloaded below: the runtime method and every
// stub overload share one text.

macro_rules! prune_skeletons_doc {
    () => {
        "Register a hereditary topology predicate and return the original callable.

Use ``@request.prune_skeletons`` or ``@request.prune_skeletons(thread_safe=True)``.
The predicate receives a scoped ``symbolica.community.graph.SkeletonView`` of each
partial topology and returns ``False`` to prune it and every extension. Registration
replaces the previous topology hook of this request; requests refined from it afterwards
keep the hook. Worker permission applies only to this hook; unmarked hooks and progress
stay on the invoking thread.

Examples
--------
Using the setup in this class example:

>>> @request.prune_skeletons
... def no_self_edges(view):
...     return all(view.self_loops(v) == 0 for v in range(view.n_vertices))
>>> assert request.count().complete

Parameters
----------
callback : Callable[[SkeletonView], bool] or None
    Topology predicate. None returns a parameterized decorator.
thread_safe : bool
    Permit the existing predicate worker; mutable graph snapshots require False."
    };
}

macro_rules! prune_dressings_doc {
    () => {
        "Register a hereditary field-assignment predicate and return the original callable.

Use ``@request.prune_dressings`` or ``@request.prune_dressings(thread_safe=True)``.
The predicate receives a scoped ``symbolica.community.graph.DressingView`` of each
partial particle assignment and returns ``False`` to prune it and every refinement.
Registration replaces the previous dressing hook of this request. States with unresolved
flavour classes are skipped unless ``request.class_dressings = True`` opts in. An
opted-in rejection must hold for every refinement. The scoped view expires after each
call; retain an explicit graph snapshot only on the invoking thread.

Examples
--------
Using the setup in this class example:

>>> @request.prune_dressings(thread_safe=True)
... def no_gluon_ghosts(view):
...     return all(abs(getattr(stub.data, \"pdg_code\", 0)) != 9000005
...                for _, _, stub in view.edges() if stub is not None)
>>> assert request.count(threads=1).complete

Parameters
----------
callback : Callable[[DressingView], bool] or None
    Field-assignment predicate. None returns a parameterized decorator.
thread_safe : bool
    Permit this hook to run on the existing predicate worker."
    };
}

macro_rules! select_doc {
    () => {
        "Register a complete-diagram predicate and return the original callable.

Use ``@request.select`` or ``@request.select(thread_safe=True)``. The predicate
receives a scoped ``symbolica.community.graph.GenerationDiagramView`` of each complete
diagram and returns ``False`` to drop it. Registration replaces the previous selection
hook of this request. This terminal predicate need not be hereditary.

Examples
--------
Using the setup in this class example:

>>> @request.select
... def two_vertices(view):
...     return view.n_vertices == 2
>>> selected = request.generate()
>>> assert all(len(diagram.rules) == 2 for diagram in selected)

Parameters
----------
callback : Callable[[GenerationDiagramView], bool] or None
    Complete-diagram predicate. None returns a parameterized decorator.
thread_safe : bool
    Permit this hook to run on the existing predicate worker."
    };
}

macro_rules! orders_doc {
    () => {
        "Return the coupling-order constraints, or a new request that also imposes ``orders``.

Refining intersects the constraints: plain and squared ranges intersect and perturbative
powers keep the smaller value, so a refinement never widens the search. The refined
request keeps the hooks and execution preferences; this request is unchanged.

Examples
--------
Using the setup in this class example:

>>> current = request.orders()
>>> refined = request.orders({\"QED\": 2})
>>> assert refined is not request and repr(request.orders()) == repr(current)

Parameters
----------
orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    Further coupling-order constraints; a mapping constrains plain orders, exactly as
    ``Orders(plain=...)``. None returns the current constraints."
    };
}

macro_rules! restrict_doc {
    () => {
        "Return the particle and vertex restrictions, or a new request that also applies
``restrict``.

Refining merges the restrictions: allowed sets intersect and excluded sets accumulate,
exactly like the chained ``only_particles``, ``exclude_particles``, ``only_vertices`` and
``exclude_vertices`` methods. The refined request keeps the hooks and execution
preferences; this request is unchanged.

Examples
--------
Using the setup in this class example:

>>> current = request.restrict()
>>> refined = request.restrict(hep.diagram.Restrict(exclude_particles=[\"Z\"]))
>>> assert repr(refined.restrict()) == repr(request.exclude_particles([\"Z\"]).restrict())

Parameters
----------
restrict : Restrict or None, optional
    Further restrictions, merged into the current ones. None returns the current
    restrictions."
    };
}

macro_rules! topology_doc {
    () => {
        "Return the topology rules, or a new request whose topology rules are ``topology``.

Unlike individual rule updates such as ``snails()`` or ``bridges()``, passing rules
replaces them entirely. The refined request keeps the hooks and execution preferences; this
request is unchanged.

Examples
--------
Using the setup in this class example:

>>> current = request.topology()
>>> replaced = request.topology(hep.diagram.TopologyRules.amputated())
>>> assert replaced.topology().snails.enabled() and repr(request.topology()) == repr(current)

Parameters
----------
topology : TopologyRules or None, optional
    Replacement topology rules. None returns the current rules."
    };
}

macro_rules! symmetrize_doc {
    () => {
        "Return the external-leg symmetrization, or a new request that uses ``symmetrize``.

Passing a value replaces the symmetrization. The refined request keeps the hooks and
execution preferences; this request is unchanged.

Examples
--------
Using the setup in this class example:

>>> current = request.symmetrize()
>>> same = request.symmetrize(current)
>>> assert repr(same.symmetrize()) == repr(current)

Parameters
----------
symmetrize : Symmetrize or None, optional
    Replacement symmetrization. None returns the current choice."
    };
}

macro_rules! cuts_doc {
    () => {
        "Return the physical-cut criteria, or a new request that keeps only ``cuts``.

Passing criteria replaces them. The refined request keeps the hooks and execution
preferences; this request is unchanged.

Examples
--------
Using the setup in this class example:

>>> current = request.cuts()
>>> one_blob = request.cuts(hep.diagram.Cuts(blobs=1, spectators=0))
>>> assert current.blobs.maximum is None

Parameters
----------
cuts : Cuts or None, optional
    Replacement cut criteria. None returns the current criteria."
    };
}

macro_rules! generate_doc {
    () => {
        concat!(
            r#"Generate the diagrams: compact by default, or with numerators for ``numerators=True``.

``numerators=False`` returns a compact ``DiagramSet``: cheap to count, iterate, render
and select before ``DiagramSet.apply_feynman_rules()``. ``numerators=True`` also applies
the Feynman rules with the same execution settings and returns a ``FeynmanDiagramSet``,
exactly like ``generate_diagrams()``.

Hooks, ``check_heredity``, ``class_dressings``, cancellation and the execution settings
apply to generation. When this call returns normally (including an incomplete result after
cancellation), progress receives one terminal ``Stage.Done``; errors raise before
emitting it.

Examples
--------
Using the setup in this class example:

>>> compact = request.generate(threads=1)
>>> assert len(compact) == request.count().diagrams
>>> built = request.generate(numerators=True, name_prefix="D")
>>> assert len(built) == len(compact)

Parameters
----------
numerators : bool
    False, the default, returns the compact ``DiagramSet`` of topologies with their
    particle assignments; True also applies the Feynman rules and returns a
    ``FeynmanDiagramSet`` with numerators. The numerator keywords below require True.
"#,
            numerator_option_parameters_doc!(" Requires numerators=True."),
            "\n",
            execution_parameters_doc!(),
            r#"

Raises
------
TypeError
    If a numerator setting (including filter_zero_color=True) is given with
    numerators=False, or run is combined with threads."#
        )
    };
}

macro_rules! generate_diagrams_doc {
    () => {
        concat!(
            r#"Generate the diagrams and apply the Feynman rules: the usual way to obtain
diagrams with numerators.

Equal to ``generate(numerators=True, ...)``, or to ``generate()`` followed by
``DiagramSet.apply_feynman_rules(...)`` with the same execution settings. Pass
``name_prefix="D"`` to name the diagrams ``D0``, ``D1``, ... To pass a ready-made
``NumeratorOptions`` object instead, use ``generate().apply_feynman_rules(options)``.

Examples
--------
Using the setup in this class example:

>>> built = request.generate_diagrams(name_prefix="D", threads=1)
>>> assert built.report.completed and all(d.name.startswith("D") for d in built)
>>> assert len(request.generate_diagrams(run=hep.diagram.Run(threads=1))) == len(built)

Parameters
----------
"#,
            numerator_option_parameters_doc!(""),
            "\n",
            execution_parameters_doc!(),
            r#"

Raises
------
TypeError
    If run is combined with threads."#
        )
    };
}

macro_rules! amplitude_doc {
    () => {
        concat!(
            r#"Generate the diagrams, apply the Feynman rules and sum them coherently into an
``Amplitude``.

Equal to ``generate_diagrams(...).to_amplitude(...)``: ``dimension=`` and ``real=``
control how the amplitude is assembled, and the numerator keywords work as in
``generate_diagrams``. To pass ready-made ``AmplitudeOptions`` or ``NumeratorOptions``
objects instead, use
``generate().apply_feynman_rules(options).to_amplitude(amplitude_options)``.

A ``UserWarning`` shows up to five of the counterterm rules that the request leaves out,
and the number of the others; ``GenerationReport.omitted_counterterms`` lists them all.

Examples
--------
Using the setup in this class example:

>>> amplitude = request.amplitude(name_prefix="D", threads=1)
>>> in_four = request.amplitude(dimension=4)
>>> squared = amplitude.squared()

Parameters
----------
"#,
            amplitude_option_parameters_doc!(""),
            "\n",
            numerator_option_parameters_doc!(""),
            "\n",
            execution_parameters_doc!(),
            r#"

Raises
------
TypeError
    If run is combined with threads."#
        )
    };
}

/// One request class: the pyclass with the Python methods shared by every request kind.
macro_rules! request_class {
    ($(#[$doc:meta])* $class:ident, $name:tt) => {
        $(#[$doc])*
        #[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
        #[pyclass(name = $name, module = "symbolica.community.hepkit.diagram")]
        pub struct $class {
            pub(super) core: RequestCore,
        }

        impl From<RequestCore> for $class {
            fn from(core: RequestCore) -> Self {
                Self { core }
            }
        }

        impl $class {
            fn refined(
                &self,
                py: Python<'_>,
                refine: impl FnOnce(Request) -> PyResult<Request>,
            ) -> PyResult<Self> {
                self.core.refined(py, refine).map(Self::from)
            }

            fn with_topology_fields(&self, py: Python<'_>, fields: TopologyFields) -> PyResult<Self> {
                self.core.with_topology_fields(py, fields).map(Self::from)
            }

            fn with_restrict_fields(&self, py: Python<'_>, fields: RestrictFields) -> PyResult<Self> {
                self.core.with_restrict_fields(py, fields).map(Self::from)
            }

            /// The current value without an argument, else the request `refine` produces.
            fn current_or_refined<A, V: for<'py> IntoPyObject<'py>>(
                &self,
                py: Python<'_>,
                argument: Option<A>,
                current: impl FnOnce(&Request) -> V,
                refine: impl FnOnce(Request, A) -> Request,
            ) -> PyResult<Py<PyAny>> {
                match argument {
                    None => current(&self.core.inner).into_py_any(py),
                    Some(argument) => self
                        .refined(py, |request| Ok(refine(request, argument)))?
                        .into_py_any(py),
                }
            }

            fn register_hook(
                slf: &Bound<'_, Self>,
                hook: Hook,
                callback: Option<Py<PyAny>>,
                thread_safe: bool,
            ) -> PyResult<Py<PyAny>> {
                match callback {
                    Some(callback) => {
                        let mut request: PyRefMut<'_, Self> = slf.try_borrow_mut()?;
                        Ok(request.core.set_hook(slf.py(), hook, callback, thread_safe))
                    }
                    None => RequestCore::hook_decorator(slf.as_any(), hook, thread_safe),
                }
            }
        }

        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
        #[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
        #[pymethods]
        impl $class {
            #[doc = prune_skeletons_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(callback=None, *, thread_safe=false))]
            fn prune_skeletons(
                slf: &Bound<'_, Self>,
                callback: Option<SkeletonPredicate>,
                thread_safe: bool,
            ) -> PyResult<Py<PyAny>> {
                let callback = callback.map(Predicate::into_callback);
                Self::register_hook(slf, Hook::Skeleton, callback, thread_safe)
            }

            #[doc = prune_dressings_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(callback=None, *, thread_safe=false))]
            fn prune_dressings(
                slf: &Bound<'_, Self>,
                callback: Option<DressingPredicate>,
                thread_safe: bool,
            ) -> PyResult<Py<PyAny>> {
                let callback = callback.map(Predicate::into_callback);
                Self::register_hook(slf, Hook::Dressing, callback, thread_safe)
            }

            #[doc = select_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(callback=None, *, thread_safe=false))]
            fn select(
                slf: &Bound<'_, Self>,
                callback: Option<DiagramPredicate>,
                thread_safe: bool,
            ) -> PyResult<Py<PyAny>> {
                let callback = callback.map(Predicate::into_callback);
                Self::register_hook(slf, Hook::Select, callback, thread_safe)
            }

            /// Whether generation checks that the pruning hooks of this request are
            /// hereditary: the search then runs without pruning, marks the partial states a
            /// hook rejects, and raises an error if a completed diagram grown from a rejected
            /// state is accepted. Slower; a debugging aid. Either this preference or ``Run(check_heredity=True)`` enables checking; False
            /// never disables an explicitly enabled Run. Refined requests keep the preference,
            /// which is not persisted.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> request.check_heredity = True
            /// >>> assert request.check_heredity and request.count().complete
            #[getter]
            fn check_heredity(&self) -> bool {
                self.core.check_heredity
            }

            /// Turn the hereditary check of this request's pruning hooks on or off.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> request.check_heredity = True
            /// >>> assert request.count(threads=1).complete
            ///
            /// Parameters
            /// ----------
            /// value : bool
            ///     Enable checking for this request; False does not override an enabled Run.
            #[setter]
            fn set_check_heredity(&mut self, value: bool) {
                self.core.check_heredity = value;
            }

            /// Permit dressing hooks to inspect unresolved flavour classes (default False).
            /// Rejection must hold for every refinement. By default these states are skipped
            /// for both calling-thread and worker hooks, delaying particle-only pruning safely.
            /// Refined requests keep the preference, which is not persisted.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> request.class_dressings = True
            /// >>> assert request.class_dressings
            #[getter]
            fn class_dressings(&self) -> bool {
                self.core.inner.class_dressings()
            }

            /// Opt dressing hooks into class states.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> request.class_dressings = True
            /// >>> assert request.class_dressings
            ///
            /// Parameters
            /// ----------
            /// value : bool
            ///     Whether the hook understands all refinements of a class.
            #[setter]
            fn set_class_dressings(&mut self, value: bool) {
                self.core.inner.set_class_dressings(value);
            }

            /// Validated external-state definition.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.process.incoming == process.incoming
            #[getter]
            fn process(&self) -> PyProcess {
                PyProcess {
                    inner: self.core.inner.process().clone(),
                    model: Arc::clone(&self.core.model),
                }
            }

            /// Required loop domain and inclusive limits.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> bounds = request.loops
            #[getter]
            fn loops(&self) -> PyLoops {
                PyLoops {
                    inner: self.core.inner.loops().clone(),
                }
            }

            #[doc = orders_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(orders=None))]
            fn orders(&self, py: Python<'_>, orders: Option<OrdersInput>) -> PyResult<Py<PyAny>> {
                self.current_or_refined(
                    py,
                    orders,
                    |request| PyOrders {
                        inner: request.orders().clone(),
                    },
                    |request, orders| request.with_orders(orders.into()),
                )
            }

            #[doc = restrict_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(restrict=None))]
            fn restrict(
                &self,
                py: Python<'_>,
                restrict: Option<&PyRestrict>,
            ) -> PyResult<Py<PyAny>> {
                self.current_or_refined(
                    py,
                    restrict,
                    |request| PyRestrict {
                        inner: request.restrictions().clone(),
                    },
                    |request, restrict| request.with_restrict(restrict.inner.clone()),
                )
            }

            #[doc = topology_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(topology=None))]
            fn topology(
                &self,
                py: Python<'_>,
                topology: Option<&PyTopologyRules>,
            ) -> PyResult<Py<PyAny>> {
                self.current_or_refined(
                    py,
                    topology,
                    |request| PyTopologyRules {
                        inner: request.topology().clone(),
                    },
                    |request, topology| request.with_topology(topology.inner.clone()),
                )
            }

            #[doc = symmetrize_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(symmetrize=None))]
            fn symmetrize(
                &self,
                py: Python<'_>,
                symmetrize: Option<&PySymmetrize>,
            ) -> PyResult<Py<PyAny>> {
                self.current_or_refined(
                    py,
                    symmetrize,
                    |request| PySymmetrize {
                        inner: request.symmetrization(),
                    },
                    |request, symmetrize| request.with_symmetrize(symmetrize.inner),
                )
            }

            /// Return a new request that allows only ``particles`` inside the diagrams.
            ///
            /// Each call adds an allowed set; several sets intersect. The refined request keeps
            /// the hooks and execution preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> photons = request.only_particles(["e-", "a"])
            /// >>> assert repr(photons.restrict()) != repr(request.restrict())
            ///
            /// Parameters
            /// ----------
            /// particles : sequence[Particle | ParticleSelector | str | int]
            ///     Particle species, with their antiparticles, that the diagrams may
            ///     contain. Only vertex rules whose particles all belong to the set are
            ///     used, so the external particles must be listed too. Repeated calls
            ///     intersect.
            fn only_particles(&self, py: Python<'_>, particles: Vec<SelectorInput>) -> PyResult<Self> {
                self.with_restrict_fields(
                    py,
                    RestrictFields {
                        only_particles: Some(particles),
                        ..RestrictFields::default()
                    },
                )
            }

            /// Return a new request that also excludes ``particles`` from inside the diagrams.
            ///
            /// Exclusions accumulate, so ``exclude_particles(["Z"]).exclude_particles(["H"])``
            /// excludes both. The refined request keeps the hooks and execution preferences;
            /// this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> no_bosons = request.exclude_particles(["Z"]).exclude_particles(["H"])
            /// >>> assert repr(no_bosons.restrict()) == repr(request.exclude_particles(["Z", "H"]).restrict())
            ///
            /// Parameters
            /// ----------
            /// particles : sequence[Particle | ParticleSelector | str | int]
            ///     Particle species, with their antiparticles, that no diagram may contain:
            ///     every vertex rule involving one is dropped, and excluding an external
            ///     particle leaves no diagram. Repeated calls accumulate.
            fn exclude_particles(
                &self,
                py: Python<'_>,
                particles: Vec<SelectorInput>,
            ) -> PyResult<Self> {
                self.with_restrict_fields(
                    py,
                    RestrictFields {
                        exclude_particles: Some(particles),
                        ..RestrictFields::default()
                    },
                )
            }

            /// Return a new request that allows only ``vertices`` in the diagrams.
            ///
            /// Each call adds an allowed set; several sets intersect. The refined request keeps
            /// the hooks and execution preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> nothing = request.only_vertices([])
            /// >>> assert nothing.count().diagrams == 0
            ///
            /// Parameters
            /// ----------
            /// vertices : sequence[VertexRule | str]
            ///     Vertex rules, given as records or model rule names, that the diagrams
            ///     may use. Repeated calls intersect.
            fn only_vertices(&self, py: Python<'_>, vertices: Vec<VertexInput>) -> PyResult<Self> {
                self.with_restrict_fields(
                    py,
                    RestrictFields {
                        only_vertices: Some(vertices),
                        ..RestrictFields::default()
                    },
                )
            }

            /// Return a new request that also excludes ``vertices`` from the diagrams.
            ///
            /// Exclusions accumulate. The refined request keeps the hooks and execution
            /// preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> vertex = model.vertex_rules[0]
            /// >>> fewer = request.exclude_vertices([vertex])
            /// >>> assert fewer.count().diagrams <= request.count().diagrams
            ///
            /// Parameters
            /// ----------
            /// vertices : sequence[VertexRule | str]
            ///     Vertex rules, given as records or model rule names, that no diagram may
            ///     use. Repeated calls accumulate.
            fn exclude_vertices(
                &self,
                py: Python<'_>,
                vertices: Vec<VertexInput>,
            ) -> PyResult<Self> {
                self.with_restrict_fields(
                    py,
                    RestrictFields {
                        exclude_vertices: Some(vertices),
                        ..RestrictFields::default()
                    },
                )
            }

            /// Return a new request that vetoes self-energy insertions on external legs,
            /// tadpoles and snails, keeping the other topology rules.
            ///
            /// This applies the vetoes of ``TopologyRules.amputated()`` to the current rules,
            /// so bridges, vertex bounds and loop counts stay as they are. The refined request
            /// keeps the hooks and execution preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> amputated = request.max_vertices(4).amputated()
            /// >>> rules = amputated.topology()
            /// >>> assert rules.snails.enabled() and rules.max_vertices == 4
            fn amputated(&self, py: Python<'_>) -> PyResult<Self> {
                self.core
                    .refined_topology(py, |rules| Ok(rules.with_amputated_vetoes()))
                    .map(Self::from)
            }

            /// Return a new request with QGRAF options applied to the current topology rules.
            ///
            /// The supported options are ``"onepi"``, ``"onshell"``, ``"notadpole"`` and
            /// ``"nosnail"``, exactly as in ``TopologyRules.qgraf``; other QGRAF options raise
            /// ValueError naming the equivalent topology rule, if any. The refined request keeps
            /// the hooks and execution preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> no_snails = request.qgraf(["nosnail"]).topology()
            /// >>> assert no_snails.snails.enabled() and no_snails.tadpoles.enabled()
            /// >>> assert request.qgraf("onshell").topology().leg_insertions.enabled()
            ///
            /// Parameters
            /// ----------
            /// options : str | sequence[str]
            ///     QGRAF ``options`` keywords, one string or a sequence: ``"onepi"`` requires
            ///     one-particle-irreducible diagrams, ``"onshell"`` removes every loop insertion on an
            ///     external leg, ``"notadpole"`` removes tadpoles, and ``"nosnail"`` removes both
            ///     snails and tadpoles. Unmentioned rules keep their current values.
            ///
            /// Raises
            /// ------
            /// ValueError
            ///     If an option has no faithful topology-rule equivalent.
            fn qgraf(&self, py: Python<'_>, options: QgrafOptionsInput) -> PyResult<Self> {
                self.core
                    .refined_topology(py, |rules| options.apply(rules))
                    .map(Self::from)
            }

            /// Return a new request with the bridge policy ``bridges``.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> bridgeless = request.bridges(0)
            /// >>> assert bridgeless.count().diagrams <= request.count().diagrams
            ///
            /// Parameters
            /// ----------
            /// bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int
            ///     How many bridges, internal propagators whose removal disconnects the diagram, a
            ///     diagram may contain: ``"any"`` any number, ``"one_pi"`` none (1PI diagrams),
            ///     ``"one_pi_in_loops"`` none from one loop on while trees stay unrestricted, and an
            ///     int ``n`` at most ``n``, as ``Bridges.at_most(n)``.
            fn bridges(&self, py: Python<'_>, bridges: BridgesInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        bridges: Some(bridges),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that vetoes tadpoles, by default all of them.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.tadpoles().topology().tadpoles.enabled()
            /// >>> massless = request.tadpoles("massless")
            ///
            /// Parameters
            /// ----------
            /// veto : Veto | 'all' | 'massless' | 'massive' | 'none'
            ///     Which tadpoles to veto, by the mass of the lines they hang from (massive if any
            ///     of them is massive): ``"massless"`` those on massless lines, ``"massive"`` those
            ///     on massive lines, ``"all"``, the default, both, and ``"none"`` neither, which
            ///     allows them again.
            #[pyo3(signature=(veto=VetoInput::all()))]
            fn tadpoles(&self, py: Python<'_>, veto: VetoInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        tadpoles: Some(veto),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that vetoes snails, by default all of them.
            ///
            /// A snail is a loop without external momentum attached directly at a vertex, such
            /// as a self-loop. The refined request keeps the hooks and execution preferences;
            /// this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.snails().topology().snails.enabled()
            /// >>> massless = request.snails("massless")
            ///
            /// Parameters
            /// ----------
            /// veto : Veto | 'all' | 'massless' | 'massive' | 'none'
            ///     Which snails to veto, by the mass of the lines at their vertex (massive if any of
            ///     them is massive): ``"massless"`` those on massless lines, ``"massive"`` those on
            ///     massive lines, ``"all"``, the default, both, and ``"none"`` neither, which allows
            ///     them again.
            #[pyo3(signature=(veto=VetoInput::all()))]
            fn snails(&self, py: Python<'_>, veto: VetoInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        snails: Some(veto),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that vetoes self-energy insertions on external legs, by
            /// default all of them.
            ///
            /// These are GammaLoop's insertions, whose loop carries the leg momentum; use
            /// ``leg_insertions()`` for QGRAF's ``onshell``, which also vetoes the snails and
            /// tadpoles cut off with a leg. The refined request keeps the hooks and execution
            /// preferences; this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.self_energies().topology().self_energies.enabled()
            /// >>> massive = request.self_energies("massive")
            ///
            /// Parameters
            /// ----------
            /// veto : Veto | 'all' | 'massless' | 'massive' | 'none'
            ///     Which self-energy insertions to veto, by the mass of their leg: ``"massless"``
            ///     those on massless legs, ``"massive"`` those on massive legs, ``"all"``, the
            ///     default, both, and ``"none"`` neither, which allows them again. In a two-point
            ///     function both legs need the vetoed mass.
            #[pyo3(signature=(veto=VetoInput::all()))]
            fn self_energies(&self, py: Python<'_>, veto: VetoInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        self_energies: Some(veto),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that vetoes every loop insertion on an external leg, by
            /// default all of them, as QGRAF's ``onshell`` does.
            ///
            /// An insertion is an internal propagator that cuts off one external leg together
            /// with a loop of any kind: self-energy insertions, and the snails and tadpoles cut
            /// off with the leg. The refined request keeps the hooks and execution preferences;
            /// this request is unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.leg_insertions().topology().leg_insertions.enabled()
            /// >>> massless = request.leg_insertions("massless")
            ///
            /// Parameters
            /// ----------
            /// veto : Veto | 'all' | 'massless' | 'massive' | 'none'
            ///     Which leg insertions to veto, by the mass of their leg: ``"massless"`` those on
            ///     massless legs, ``"massive"`` those on massive legs, ``"all"``, the default,
            ///     both, and ``"none"`` neither, which allows them again. In a two-point function
            ///     both legs need the vetoed mass.
            #[pyo3(signature=(veto=VetoInput::all()))]
            fn leg_insertions(&self, py: Python<'_>, veto: VetoInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        leg_insertions: Some(veto),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that allows or forbids edges joining a vertex to itself.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert not request.self_loops(False).topology().self_loops
            ///
            /// Parameters
            /// ----------
            /// allowed : bool
            ///     True allows propagators that start and end at the same vertex, one-edge loops
            ///     such as the snail of a quartic vertex; False forbids them.
            fn self_loops(&self, py: Python<'_>, allowed: bool) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        self_loops: Some(allowed),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request that allows or forbids edges carrying identically zero
            /// momentum.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.zero_flow_edges(True).topology().zero_flow_edges
            ///
            /// Parameters
            /// ----------
            /// allowed : bool
            ///     True allows bridges with no external leg beyond them, which carry identically
            ///     zero momentum, such as tadpole stems and the bridges of vacuum diagrams; False
            ///     forbids them, and with them the tadpoles hanging from such a bridge.
            fn zero_flow_edges(&self, py: Python<'_>, allowed: bool) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        zero_flow_edges: Some(allowed),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request with at most ``n`` internal vertices.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> assert request.max_vertices(4).topology().max_vertices == 4
            ///
            /// Parameters
            /// ----------
            /// n : int
            ///     The largest number of internal interaction vertices a diagram may have. Models
            ///     with one- or two-point vertex rules need such a bound to keep the search finite,
            ///     unless the maximum of a coupling order limits how often each of them occurs.
            fn max_vertices(&self, py: Python<'_>, n: NonNegativeInt) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        max_vertices: Some(n),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request with the allowed number of closed fermion loops.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> no_fermion_loops = request.fermion_loops(0)
            ///
            /// Parameters
            /// ----------
            /// bounds : Range | int | tuple[int, int | None]
            ///     Allowed number of closed fermion loops, fermion lines that close on themselves and
            ///     each contribute a factor of -1 and a spinor trace; ghost loops do not count. An int
            ///     is an exact count and a pair an inclusive ``(minimum, maximum)`` range, with None
            ///     for no maximum.
            fn fermion_loops(&self, py: Python<'_>, bounds: RangeInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        fermion_loops: Some(bounds),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Return a new request with the allowed number of factorized loops.
            ///
            /// The refined request keeps the hooks and execution preferences; this request is
            /// unchanged.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> unfactorized = request.factorized_loops(0)
            ///
            /// Parameters
            /// ----------
            /// bounds : Range | int | tuple[int, int | None]
            ///     Allowed number of factorized loops, the loop blocks (biconnected components
            ///     containing a cycle) through which the momentum of at most one external leg flows:
            ///     vacuum bubbles, snails, tadpoles and self-energy insertions on external legs. An
            ///     int is an exact count and a pair an inclusive ``(minimum, maximum)`` range, with
            ///     None for no maximum.
            fn factorized_loops(&self, py: Python<'_>, bounds: RangeInput) -> PyResult<Self> {
                self.with_topology_fields(
                    py,
                    TopologyFields {
                        factorized_loops: Some(bounds),
                        ..TopologyFields::default()
                    },
                )
            }

            /// Count physical assignments and exact weights without constructing diagrams.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> counts = request.count(threads=1)
            /// >>> exact_weight = counts.sum_inv_aut
            /// >>> assert request.count(run=hep.diagram.Run(threads=1)).diagrams == counts.diagrams
            ///
            /// Parameters
            /// ----------
            /// run : Run or None, optional
            ///     Execution settings (worker threads, flavour-class search, cancellation, and
            ///     progress reporting). Defaults to ``None``. Cannot be combined with ``threads``.
            /// threads : int or None, optional
            ///     Maximum number of worker threads to use; pass ``1`` to count serially.
            ///     Defaults to ``None`` (uses the default thread pool size, honoring
            ///     ``RAYON_NUM_THREADS``). Cannot be combined with ``run``.
            ///
            /// Raises
            /// ------
            /// TypeError
            ///     If run and threads are both given.
            #[pyo3(signature=(*, run=None, threads=None))]
            fn count(
                &self,
                py: Python<'_>,
                run: Option<&PyRun>,
                threads: Option<NonNegativeInt>,
            ) -> PyResult<PyCounts> {
                self.core.count(py, run, threads)
            }

            /// Explain the active criteria without searching.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> report = request.explain()
            /// >>> criteria = report.criteria
            fn explain(&self, py: Python<'_>) -> PyResult<PyPlanReport> {
                self.core.explain(py)
            }

            #[doc = generate_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(*, numerators=false, prefactor=None, projector=None, name_prefix=None, filter_zero_color=false, loop_momentum_bases=None, run=None, threads=None))]
            #[allow(
                clippy::too_many_arguments,
                reason = "Python accepts the NumeratorOptions fields as keyword-only arguments"
            )]
            fn generate(
                &self,
                py: Python<'_>,
                numerators: bool,
                prefactor: Option<PythonExpression>,
                projector: Option<PythonExpression>,
                name_prefix: Option<NamingInput>,
                filter_zero_color: bool,
                loop_momentum_bases: Option<LoopMomentumBases>,
                run: Option<&PyRun>,
                threads: Option<NonNegativeInt>,
            ) -> PyResult<Py<PyAny>> {
                let fields = NumeratorFields::shorthand(
                    prefactor,
                    projector,
                    name_prefix,
                    filter_zero_color,
                    loop_momentum_bases,
                );
                self.core.generate(py, numerators, fields, run, threads)
            }

            #[doc = generate_diagrams_doc!()]
            #[gen_stub(skip)]
            #[pyo3(signature=(*, prefactor=None, projector=None, name_prefix=None, filter_zero_color=false, loop_momentum_bases=None, run=None, threads=None))]
            #[allow(
                clippy::too_many_arguments,
                reason = "Python accepts the NumeratorOptions fields as keyword-only arguments"
            )]
            fn generate_diagrams(
                &self,
                py: Python<'_>,
                prefactor: Option<PythonExpression>,
                projector: Option<PythonExpression>,
                name_prefix: Option<NamingInput>,
                filter_zero_color: bool,
                loop_momentum_bases: Option<LoopMomentumBases>,
                run: Option<&PyRun>,
                threads: Option<NonNegativeInt>,
            ) -> PyResult<PyFeynmanDiagramSet> {
                let fields = NumeratorFields::shorthand(
                    prefactor,
                    projector,
                    name_prefix,
                    filter_zero_color,
                    loop_momentum_bases,
                );
                self.core.feynman_diagrams(py, fields, run, threads)
            }

            /// Render this request's physics criteria and active hooks as an HTML summary card.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> html = request._repr_html_()
            /// >>> assert " request</span>" in html
            fn _repr_html_(&self) -> String {
                self.core.card()
            }

            /// Describe the request, including its hooks and execution preferences.
            ///
            /// Examples
            /// --------
            /// Using the setup in this class example:
            ///
            /// >>> print(request)
            fn __repr__(&self) -> PyResult<String> {
                self.core.repr($name)
            }

            #[gen_stub(skip)]
            fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
                self.core.traverse(&visit)
            }

            #[gen_stub(skip)]
            fn __clear__(&mut self) {
                self.core.clear();
            }
        }
    };
}

request_class! {
    /// An immutable description of which amplitude diagrams to generate: loop order, coupling
    /// orders, restrictions and topology rules.
    ///
    /// Create one with ``Process.amplitude_request``; creating or refining it does no work.
    /// Each refinement, such as ``snails()``, ``one_pi()`` or ``exclude_particles([...])``,
    /// returns a new request and leaves this one unchanged. Then call
    ///
    /// - ``generate_diagrams()`` for a ``FeynmanDiagramSet`` of diagrams with numerators;
    /// - ``amplitude()`` for their coherent sum, an ``Amplitude``;
    /// - ``count()`` for exact diagram counts without constructing anything;
    /// - ``generate()`` for compact diagrams without numerators, to inspect or select before
    ///   ``DiagramSet.apply_feynman_rules()``.
    ///
    /// Python predicates prune or select diagrams while they are generated: pass them to
    /// ``Process.amplitude_request`` or register them with the ``prune_skeletons``,
    /// ``prune_dressings`` and ``select`` decorators. Registering a hook again replaces the
    /// previous one; refinements keep the hooks registered so far.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> process = model.process(["e-", "e+"], ["a", "a"])
    /// >>> request = process.amplitude_request(loops=0)
    /// >>> generated = request.generate(threads=1)
    /// >>> assert generated.report.completed and len(generated) > 0
    /// >>> loop = request.one_pi().snails()
    PyAmplitudeRequest,
    "AmplitudeRequest"
}

request_class! {
    /// An immutable description of which forward-scattering graphs to generate for a cross
    /// section: loop order, coupling orders, restrictions, topology rules and physical cuts.
    ///
    /// Create one with ``Process.cross_section_request``; creating or refining it does no
    /// work. Each refinement, such as ``cuts(...)``, ``snails()`` or
    /// ``exclude_particles([...])``, returns a new request and leaves this one unchanged.
    /// Then call ``generate_diagrams()`` for a ``FeynmanDiagramSet``, ``count()`` for exact
    /// counts, or ``generate()`` for compact graphs without numerators.
    ///
    /// There is no ``one_pi()`` refinement: the forward graph of a two-particle final state
    /// already contains a loop at tree level, and a 1PI requirement removes its physical
    /// s-channel bridges. Use ``bridges()`` or ``topology()`` to bound bridges deliberately.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> process = model.process(["e-", "e+"], ["a", "a"])
    /// >>> request = process.cross_section_request(loops=1)
    /// >>> one_cut = request.cuts(hep.diagram.Cuts(blobs=1, spectators=0)).snails()
    /// >>> assert one_cut.count().complete
    PyCrossSectionRequest,
    "CrossSectionRequest"
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyAmplitudeRequest {
    /// Return a new request for one-particle irreducible (1PI) diagrams.
    ///
    /// ``True`` requires 1PI diagrams at every loop order; ``"loops"`` keeps trees and
    /// requires 1PI from one loop on. ``False`` leaves the bridge policy unchanged. The
    /// refined request keeps the hooks and execution preferences; this request is unchanged.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> one_pi = request.one_pi()
    /// >>> assert repr(one_pi.topology()) == repr(hep.diagram.TopologyRules.one_pi())
    /// >>> in_loops = request.one_pi("loops")
    ///
    /// Parameters
    /// ----------
    /// mode : bool | 'loops'
    ///     True for 1PI at every loop order, ``"loops"`` for 1PI from one loop on.
    #[pyo3(signature=(mode=OnePiInput::one_pi()))]
    fn one_pi(&self, py: Python<'_>, mode: OnePiInput) -> PyResult<Self> {
        self.with_topology_fields(
            py,
            TopologyFields {
                one_pi: Some(mode),
                ..TopologyFields::default()
            },
        )
    }

    #[doc = amplitude_doc!()]
    #[gen_stub(skip)]
    #[pyo3(signature=(*, dimension=None, real=None, prefactor=None, projector=None, name_prefix=None, filter_zero_color=false, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the AmplitudeOptions and NumeratorOptions fields as keyword-only arguments"
    )]
    fn amplitude(
        &self,
        py: Python<'_>,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: bool,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyAmplitude> {
        let amplitude_options = PyAmplitudeOptions::resolve(None, dimension, real)?;
        let fields = NumeratorFields::shorthand(
            prefactor,
            projector,
            name_prefix,
            filter_zero_color,
            loop_momentum_bases,
        );
        self.core
            .amplitude(py, amplitude_options, fields, run, threads)
    }
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyCrossSectionRequest {
    #[doc = cuts_doc!()]
    #[gen_stub(skip)]
    #[pyo3(signature=(cuts=None))]
    fn cuts(&self, py: Python<'_>, cuts: Option<&PyCuts>) -> PyResult<Py<PyAny>> {
        self.current_or_refined(
            py,
            cuts,
            |request| PyCuts {
                inner: request.cuts().clone(),
            },
            |request, cuts| request.with_cuts(cuts.inner.clone()),
        )
    }
}

// Typed overloads of the methods whose result type depends on their arguments: hooks return
// the callback or a decorator, the accessors return the current value or a refined request,
// and ``generate`` returns compact or Feynman diagrams.
#[cfg(feature = "python-stubs")]
macro_rules! request_overloads {
    ($class:ty, [$($extra:expr),* $(,)?]) => {
        submit_overloads!($class, [
            stub_overload!("prune_skeletons", prune_skeletons_doc!(), SkeletonPredicate, &[
                stub_param!(PositionalOrKeyword callback: SkeletonPredicate),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("prune_skeletons", prune_skeletons_doc!(), PredicateDecorator<SkeletonView>, &[
                stub_param!(PositionalOrKeyword callback: NoneArgument = "None"),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("prune_dressings", prune_dressings_doc!(), DressingPredicate, &[
                stub_param!(PositionalOrKeyword callback: DressingPredicate),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("prune_dressings", prune_dressings_doc!(), PredicateDecorator<DressingView>, &[
                stub_param!(PositionalOrKeyword callback: NoneArgument = "None"),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("select", select_doc!(), DiagramPredicate, &[
                stub_param!(PositionalOrKeyword callback: DiagramPredicate),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("select", select_doc!(), PredicateDecorator<DiagramView>, &[
                stub_param!(PositionalOrKeyword callback: NoneArgument = "None"),
                stub_param!(KeywordOnly thread_safe: bool = "False"),
            ]),
            stub_overload!("orders", orders_doc!(), PyOrders, &[
                stub_param!(PositionalOrKeyword orders: NoneArgument = "None"),
            ]),
            stub_overload!("orders", orders_doc!(), $class, &[
                stub_param!(PositionalOrKeyword orders: OrdersInput),
            ]),
            stub_overload!("restrict", restrict_doc!(), PyRestrict, &[
                stub_param!(PositionalOrKeyword restrict: NoneArgument = "None"),
            ]),
            stub_overload!("restrict", restrict_doc!(), $class, &[
                stub_param!(PositionalOrKeyword restrict: PyRestrict),
            ]),
            stub_overload!("topology", topology_doc!(), PyTopologyRules, &[
                stub_param!(PositionalOrKeyword topology: NoneArgument = "None"),
            ]),
            stub_overload!("topology", topology_doc!(), $class, &[
                stub_param!(PositionalOrKeyword topology: PyTopologyRules),
            ]),
            stub_overload!("symmetrize", symmetrize_doc!(), PySymmetrize, &[
                stub_param!(PositionalOrKeyword symmetrize: NoneArgument = "None"),
            ]),
            stub_overload!("symmetrize", symmetrize_doc!(), $class, &[
                stub_param!(PositionalOrKeyword symmetrize: PySymmetrize),
            ]),
            stub_overload!("generate", generate_doc!(), PyDiagramSet, &[
                stub_param!(KeywordOnly numerators: Literal<false> = "False"),
                stub_param!(KeywordOnly prefactor: NoneArgument = "None"),
                stub_param!(KeywordOnly projector: NoneArgument = "None"),
                stub_param!(KeywordOnly name_prefix: NoneArgument = "None"),
                stub_param!(KeywordOnly filter_zero_color: Literal<false> = "False"),
                stub_param!(KeywordOnly loop_momentum_bases: NoneArgument = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ]),
            stub_overload!("generate", generate_doc!(), PyFeynmanDiagramSet, &[
                stub_param!(KeywordOnly numerators: Literal<true>),
                stub_param!(KeywordOnly prefactor: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly projector: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly name_prefix: Option<NamingInput> = "None"),
                stub_param!(KeywordOnly filter_zero_color: bool = "False"),
                stub_param!(KeywordOnly loop_momentum_bases: Option<LoopMomentumBases> = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ]),
            stub_method!("generate_diagrams", generate_diagrams_doc!(), PyFeynmanDiagramSet, &[
                stub_param!(KeywordOnly prefactor: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly projector: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly name_prefix: Option<NamingInput> = "None"),
                stub_param!(KeywordOnly filter_zero_color: bool = "False"),
                stub_param!(KeywordOnly loop_momentum_bases: Option<LoopMomentumBases> = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ]),
            $($extra),*
        ]);
    };
}

#[cfg(feature = "python-stubs")]
request_overloads!(
    PyAmplitudeRequest,
    [stub_method!(
        "amplitude",
        amplitude_doc!(),
        PyAmplitude,
        &[
            stub_param!(KeywordOnly dimension: Option<ConvertibleToExpression> = "None"),
            stub_param!(KeywordOnly real: Option<Vec<PythonExpression>> = "None"),
            stub_param!(KeywordOnly prefactor: Option<PythonExpression> = "None"),
            stub_param!(KeywordOnly projector: Option<PythonExpression> = "None"),
            stub_param!(KeywordOnly name_prefix: Option<NamingInput> = "None"),
            stub_param!(KeywordOnly filter_zero_color: bool = "False"),
            stub_param!(KeywordOnly loop_momentum_bases: Option<LoopMomentumBases> = "None"),
            stub_param!(KeywordOnly run: Option<PyRun> = "None"),
            stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
        ]
    ),]
);

#[cfg(feature = "python-stubs")]
request_overloads!(
    PyCrossSectionRequest,
    [
        stub_overload!(
            "cuts",
            cuts_doc!(),
            PyCuts,
            &[stub_param!(PositionalOrKeyword cuts: NoneArgument = "None"),]
        ),
        stub_overload!(
            "cuts",
            cuts_doc!(),
            PyCrossSectionRequest,
            &[stub_param!(PositionalOrKeyword cuts: PyCuts),]
        ),
    ]
);
