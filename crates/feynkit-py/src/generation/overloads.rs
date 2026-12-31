//! Typed stub methods and overloads that share one docstring with their runtime method.
//!
//! `gen_methods_from_python!` needs the overload signatures and docstrings as one literal per
//! class. The request classes share their methods, and several methods return a different
//! class depending on a literal argument, so these macros build the overload metadata from
//! the same docstring macros the runtime methods use. The derived stubs read only literal
//! docstrings, so a method whose docstring is composed from the shared parameter entries of
//! `parameter_docs.rs` registers its single stub signature here too.

use pyo3_stub_gen::{PyStubType, TypeInfo};

/// Stub type of ``typing.Literal[True]`` or ``typing.Literal[False]``.
pub(crate) struct Literal<const VALUE: bool>;

impl<const VALUE: bool> PyStubType for Literal<VALUE> {
    fn type_output() -> TypeInfo {
        let name = if VALUE {
            "typing.Literal[True]"
        } else {
            "typing.Literal[False]"
        };
        TypeInfo::with_module(name, "typing".into())
    }
}

/// Stub type of an argument that must be ``None``.
pub(crate) struct NoneArgument;

impl PyStubType for NoneArgument {
    fn type_output() -> TypeInfo {
        TypeInfo::none()
    }
}

/// One overload parameter: `KeywordOnly name: Type` or `KeywordOnly name: Type = "default"`,
/// with any [`pyo3_stub_gen::type_info::ParameterKind`] and the default as Python source.
macro_rules! stub_param {
    ($kind:ident $name:ident: $ty:ty) => {
        ::pyo3_stub_gen::type_info::ParameterInfo {
            name: stringify!($name),
            kind: ::pyo3_stub_gen::type_info::ParameterKind::$kind,
            type_info: <$ty as ::pyo3_stub_gen::PyStubType>::type_input,
            default: ::pyo3_stub_gen::type_info::ParameterDefault::None,
        }
    };
    ($kind:ident $name:ident: $ty:ty = $default:literal) => {
        ::pyo3_stub_gen::type_info::ParameterInfo {
            name: stringify!($name),
            kind: ::pyo3_stub_gen::type_info::ParameterKind::$kind,
            type_info: <$ty as ::pyo3_stub_gen::PyStubType>::type_input,
            default: ::pyo3_stub_gen::type_info::ParameterDefault::Expr({
                fn default() -> String {
                    String::from($default)
                }
                default
            }),
        }
    };
}

/// One instance method returning `$ret`, the only stub signature of its name.
macro_rules! stub_method {
    ($name:literal, $doc:expr, $ret:ty, $parameters:expr $(,)?) => {
        stub_method!(@overload false, $name, $doc, $ret, $parameters)
    };
    (@overload $overload:literal, $name:literal, $doc:expr, $ret:ty, $parameters:expr) => {
        ::pyo3_stub_gen::type_info::MethodInfo {
            name: $name,
            parameters: $parameters,
            r#return: <$ret as ::pyo3_stub_gen::PyStubType>::type_output,
            doc: $doc,
            r#type: ::pyo3_stub_gen::type_info::MethodType::Instance,
            is_async: false,
            deprecated: None,
            type_ignored: None,
            is_overload: $overload,
        }
    };
}

/// One instance-method overload returning `$ret`.
macro_rules! stub_overload {
    ($name:literal, $doc:expr, $ret:ty, $parameters:expr $(,)?) => {
        stub_method!(@overload true, $name, $doc, $ret, $parameters)
    };
}

/// Register `methods` as additional stub methods of the pyclass `$class`.
macro_rules! submit_overloads {
    ($class:ty, [$($method:expr),* $(,)?]) => {
        ::pyo3_stub_gen::inventory::submit! {
            ::pyo3_stub_gen::type_info::PyMethodsInfo {
                struct_id: ::std::any::TypeId::of::<$class>,
                attrs: &[],
                getters: &[],
                setters: &[],
                methods: &[$($method),*],
                file: file!(),
                line: line!(),
                column: column!(),
            }
        }
    };
}

/// The keyword-only stub parameters of the amplitude request keywords, followed by `$tail`.
macro_rules! amplitude_request_stub_params {
    ($($tail:expr),* $(,)?) => {
        &[
            stub_param!(KeywordOnly loops: LoopsInput),
            stub_param!(KeywordOnly orders: Option<OrdersInput> = "None"),
            stub_param!(KeywordOnly restrict: Option<PyRestrict> = "None"),
            stub_param!(KeywordOnly only_particles: Option<Vec<SelectorInput>> = "None"),
            stub_param!(KeywordOnly exclude_particles: Option<Vec<SelectorInput>> = "None"),
            stub_param!(KeywordOnly only_vertices: Option<Vec<VertexInput>> = "None"),
            stub_param!(KeywordOnly exclude_vertices: Option<Vec<VertexInput>> = "None"),
            stub_param!(KeywordOnly topology: Option<PyTopologyRules> = "None"),
            stub_param!(KeywordOnly one_pi: Option<OnePiInput> = "None"),
            stub_param!(KeywordOnly amputated: Option<bool> = "None"),
            stub_param!(KeywordOnly qgraf: Option<QgrafOptionsInput> = "None"),
            stub_param!(KeywordOnly bridges: Option<BridgesInput> = "None"),
            stub_param!(KeywordOnly self_loops: Option<bool> = "None"),
            stub_param!(KeywordOnly zero_flow_edges: Option<bool> = "None"),
            stub_param!(KeywordOnly max_vertices: Option<NonNegativeInt> = "None"),
            stub_param!(KeywordOnly self_energies: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly leg_insertions: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly tadpoles: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly snails: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly fermion_loops: Option<RangeInput> = "None"),
            stub_param!(KeywordOnly factorized_loops: Option<RangeInput> = "None"),
            stub_param!(KeywordOnly symmetrize: Option<PySymmetrize> = "None"),
            stub_param!(KeywordOnly prune_skeletons: Option<SkeletonPredicate> = "None"),
            stub_param!(KeywordOnly prune_dressings: Option<DressingPredicate> = "None"),
            stub_param!(KeywordOnly select: Option<DiagramPredicate> = "None"),
            $($tail),*
        ]
    };
}

/// The keyword-only stub parameters of the cross-section request keywords, followed by
/// `$tail`.
macro_rules! cross_section_request_stub_params {
    ($($tail:expr),* $(,)?) => {
        &[
            stub_param!(KeywordOnly loops: LoopsInput),
            stub_param!(KeywordOnly orders: Option<OrdersInput> = "None"),
            stub_param!(KeywordOnly restrict: Option<PyRestrict> = "None"),
            stub_param!(KeywordOnly only_particles: Option<Vec<SelectorInput>> = "None"),
            stub_param!(KeywordOnly exclude_particles: Option<Vec<SelectorInput>> = "None"),
            stub_param!(KeywordOnly only_vertices: Option<Vec<VertexInput>> = "None"),
            stub_param!(KeywordOnly exclude_vertices: Option<Vec<VertexInput>> = "None"),
            stub_param!(KeywordOnly topology: Option<PyTopologyRules> = "None"),
            stub_param!(KeywordOnly amputated: Option<bool> = "None"),
            stub_param!(KeywordOnly qgraf: Option<QgrafOptionsInput> = "None"),
            stub_param!(KeywordOnly bridges: Option<BridgesInput> = "None"),
            stub_param!(KeywordOnly self_loops: Option<bool> = "None"),
            stub_param!(KeywordOnly zero_flow_edges: Option<bool> = "None"),
            stub_param!(KeywordOnly max_vertices: Option<NonNegativeInt> = "None"),
            stub_param!(KeywordOnly self_energies: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly leg_insertions: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly tadpoles: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly snails: Option<VetoInput> = "None"),
            stub_param!(KeywordOnly fermion_loops: Option<RangeInput> = "None"),
            stub_param!(KeywordOnly factorized_loops: Option<RangeInput> = "None"),
            stub_param!(KeywordOnly cuts: Option<PyCuts> = "None"),
            stub_param!(KeywordOnly symmetrize: Option<PySymmetrize> = "None"),
            stub_param!(KeywordOnly prune_skeletons: Option<SkeletonPredicate> = "None"),
            stub_param!(KeywordOnly prune_dressings: Option<DressingPredicate> = "None"),
            stub_param!(KeywordOnly select: Option<DiagramPredicate> = "None"),
            $($tail),*
        ]
    };
}
