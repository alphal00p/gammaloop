//! Typed Python predicates for the in-flight generation hooks of a `Request`.
//!
//! Each hook receives one scoped view from `symbolica.community.graph` and returns whether
//! generation keeps the candidate. Callables are validated when Python passes them in; the
//! view type only refines the generated stubs.

use std::marker::PhantomData;

use pyo3::exceptions::PyTypeError;
use pyo3::types::{PyAny, PyAnyMethods};
use pyo3::{Borrowed, FromPyObject, Py, PyErr};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};

/// Scoped `symbolica.community.graph` view that one generation hook receives.
#[cfg(feature = "python-stubs")]
pub(crate) trait HookView {
    /// Class name of the view in `symbolica.community.graph`.
    const NAME: &'static str;
}

/// Topology-only view received by `prune_skeletons`.
pub(crate) enum SkeletonView {}

/// Partial field-assignment view received by `prune_dressings`.
pub(crate) enum DressingView {}

/// Complete-assignment view received by `select`.
pub(crate) enum DiagramView {}

#[cfg(feature = "python-stubs")]
impl HookView for SkeletonView {
    const NAME: &'static str = "SkeletonView";
}

#[cfg(feature = "python-stubs")]
impl HookView for DressingView {
    const NAME: &'static str = "DressingView";
}

#[cfg(feature = "python-stubs")]
impl HookView for DiagramView {
    const NAME: &'static str = "GenerationDiagramView";
}

/// A Python callable receiving the scoped view `V` and returning a `bool`.
pub(crate) struct Predicate<V> {
    callback: Py<PyAny>,
    view: PhantomData<V>,
}

pub(crate) type SkeletonPredicate = Predicate<SkeletonView>;
pub(crate) type DressingPredicate = Predicate<DressingView>;
pub(crate) type DiagramPredicate = Predicate<DiagramView>;

impl<V> Predicate<V> {
    /// Release the validated callable.
    pub(crate) fn into_callback(self) -> Py<PyAny> {
        self.callback
    }
}

impl<'a, 'py, V> FromPyObject<'a, 'py> for Predicate<V> {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if value.is_callable() {
            Ok(Self {
                callback: value.to_owned().unbind(),
                view: PhantomData,
            })
        } else {
            Err(PyTypeError::new_err(
                "generation predicates must be callable",
            ))
        }
    }
}

#[cfg(feature = "python-stubs")]
impl<V: HookView> PyStubType for Predicate<V> {
    fn type_output() -> TypeInfo {
        let view = TypeInfo::locally_defined(V::NAME, "symbolica.community.graph".into());
        callable(view, bool::type_output())
    }
}

/// Stub type of a parameterized hook decorator, such as `@request.select(thread_safe=True)`.
#[cfg(feature = "python-stubs")]
pub(crate) struct PredicateDecorator<V>(PhantomData<V>);

#[cfg(feature = "python-stubs")]
impl<V: HookView> PyStubType for PredicateDecorator<V> {
    fn type_output() -> TypeInfo {
        callable(Predicate::<V>::type_output(), Predicate::<V>::type_output())
    }
}

/// `collections.abc.Callable[[argument], output]` with the imports of both types.
#[cfg(feature = "python-stubs")]
fn callable(argument: TypeInfo, output: TypeInfo) -> TypeInfo {
    let mut import = argument.import;
    import.extend(output.import);
    import.insert("collections.abc".into());
    TypeInfo {
        name: format!(
            "collections.abc.Callable[[{}], {}]",
            argument.name, output.name
        ),
        import,
    }
}
