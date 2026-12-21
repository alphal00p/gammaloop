//! Tensor notation in Symbolica's responsive MathML viewer and complete HTML export.
use crate::display;
use crate::display::notation::TensorNotation;
use crate::display::{DisplaySettings, IndexAliases, TensorDisplayMode};
use idenso::tensor::SymbolicTensor;
use linnet_render_py::PyErrExt;
use pyo3::exceptions::PyValueError;
use pyo3::{Py, PyAny, PyErr, PyResult, Python};
use spenso::network::tags::mathml::ExportError;
use spenso::network::tags::structured;
use spenso::structure::partial::PartialStructure;
use std::sync::Arc;
use symbolica::api::python::{MathMLViewer, PythonExpression};
use symbolica::atom::{AtomCore, AtomView};
use symbolica::printer::{PrintUserData, RenderOptions};

/// Expressions with a larger part open in the paged viewer.
const MAX_LEAF_BYTES: usize = 4096;

fn fits(
    atom: AtomView<'_>,
    budget: &mut usize,
    depth: usize,
    max_bytes: usize,
    max_terms: usize,
) -> bool {
    if *budget == 0
        || depth > 32
        || matches!(atom, AtomView::Add(sum) if sum.get_nargs() > max_terms)
        || atom.get_byte_size() > max_bytes
        || atom
            .get_symbol()
            .is_some_and(|symbol| symbol.get_name().len() > max_bytes)
    {
        return false;
    }
    *budget -= 1;
    atom.children()
        .all(|child| fits(child, budget, depth + 1, max_bytes, max_terms))
}

pub(crate) fn is_large(value: &SymbolicTensor<PartialStructure>) -> bool {
    // Text keeps the base limits, independently of notebook layout budgets.
    !fits(value.expression().as_view(), &mut 2000, 0, 64 * 1024, 100)
}

/// Notebook previews retain their smaller rendering threshold.
pub(crate) fn needs_paging(value: &SymbolicTensor<PartialStructure>) -> bool {
    !fits(
        value.expression().as_view(),
        &mut 1000,
        0,
        MAX_LEAF_BYTES,
        usize::MAX,
    )
}

impl DisplaySettings {
    /// Tensor presentation options shared by complete exports and notebook pages.
    pub(crate) fn mathml_options(&self) -> RenderOptions {
        let mut presentation =
            display::display_options_with_settings(TensorDisplayMode::Typst, self)
                .custom_print_mode;
        for (key, value) in [
            ("spenso.tensor_layout", &self.tensor_layout),
            ("spenso.index_gap", &self.index_gap),
            ("spenso.factor_gap", &self.factor_gap),
        ] {
            presentation.insert(key.into(), PrintUserData::String(value.clone()));
        }
        RenderOptions::mathml()
            .max_line_length(None)
            .custom_print_mode(presentation)
    }
}

/// Export without a bounded preview, so each printer runs once per displayed atom.
pub(super) fn html(
    py: Python<'_>,
    notation: &TensorNotation<'_>,
    settings: &DisplaySettings,
) -> PyResult<String> {
    let body = notation
        .export(&settings.mathml_options())
        .map_err(|error| export_error(py, error))?;
    Ok(display::notebook_html_fragment(&format!(
        "<math xmlns=\"http://www.w3.org/1998/Math/MathML\"><mrow>{body}</mrow></math>"
    )))
}

fn export_error(py: Python<'_>, error: ExportError) -> PyErr {
    let exception = PyValueError::new_err(format!(
        "complete MathML export failed: {error}; use paged() for bounded inspection"
    ));
    if let ExportError::InvalidSettings {
        source: Some(source),
        ..
    } = error
    {
        exception.set_cause(
            py,
            Some(PyValueError::new_err(source.to_string()).with_rust_cause(&source)),
        );
    }
    exception
}

pub(crate) fn viewer(
    py: Python<'_>,
    expression: Py<PythonExpression>,
    value: Arc<SymbolicTensor<PartialStructure>>,
    settings: DisplaySettings,
    notation: Option<String>,
    page_size: Option<usize>,
) -> PyResult<Py<PyAny>> {
    if notation.is_some() {
        return Err(PyValueError::new_err(
            "The direct MathML pager does not accept Typst notation_source; use to_typst_project() or to_svg() for custom Typst exports",
        ));
    }
    let options = structured::scoped_options(&settings.mathml_options());
    let owner = expression.clone_ref(py);
    // Read the whole expression once, when its first page is shown. Labels and ports
    // then do not depend on the order in which pages are visited.
    let mut prepared = None;
    let viewer =
        MathMLViewer::expression_with_render(expression, options, move |_, atom, context| {
            // The viewer pages this expression, so its views locate the planned ports.
            let root = owner.get().as_view();
            let (aliases, ports) = prepared.get_or_insert_with(|| {
                debug_assert_eq!(root, value.expression().as_view());
                (
                    IndexAliases::for_descriptor(&value, &settings.index_style),
                    value.presentation_port_plan(),
                )
            });
            Ok(TensorNotation::new(root, aliases)
                .with_ports(ports)
                .on_page()
                .print(atom, context.options()))
        });
    match page_size {
        Some(size) => viewer.page_size(size),
        None => viewer.automatic_product_preview(),
    }
    .into_python(py)
}

pub(crate) fn static_html(
    py: Python<'_>,
    expression: Py<PythonExpression>,
    value: Arc<SymbolicTensor<PartialStructure>>,
    settings: DisplaySettings,
    notation: Option<String>,
) -> PyResult<String> {
    viewer(py, expression, value, settings, notation, None)?
        .call_method0(py, "_repr_html_")?
        .extract(py)
}

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
    use symbolica::atom::{Atom, FunctionBuilder};
    use symbolica::{parse, symbol};

    fn export(py: Python<'_>, atom: &Atom, aliases: &IndexAliases) -> PyResult<String> {
        html(
            py,
            &TensorNotation::new(atom.as_view(), aliases),
            &DisplaySettings::default(),
        )
    }

    #[test]
    fn paging_threshold_bounds_nodes_and_depth() {
        let small = parse!("f(x,y)");
        assert!(fits(
            small.as_view(),
            &mut 256,
            0,
            MAX_LEAF_BYTES,
            usize::MAX
        ));
        assert!(!fits(
            small.as_view(),
            &mut 1,
            0,
            MAX_LEAF_BYTES,
            usize::MAX
        ));
        assert!(!fits(
            small.as_view(),
            &mut 256,
            33,
            MAX_LEAF_BYTES,
            usize::MAX
        ));
    }

    #[test]
    fn text_limits_are_independent_of_notebook_leaf_limits() {
        let head = symbol!("paging_text_tests::f");
        let wide = FunctionBuilder::new(head)
            .add_args((0..1024).map(Atom::num))
            .finish();
        assert!(fits(wide.as_view(), &mut 2000, 0, 64 * 1024, 100));
        assert!(!fits(
            wide.as_view(),
            &mut 1000,
            0,
            MAX_LEAF_BYTES,
            usize::MAX
        ));
        let sum =
            Atom::sum((0..101).map(|i| FunctionBuilder::new(head).add_arg(Atom::num(i)).finish()));
        assert!(!fits(sum.as_view(), &mut 2000, 0, 64 * 1024, 100));
        assert!(fits(sum.as_view(), &mut 2000, 0, 64 * 1024, usize::MAX));
        let too_wide = FunctionBuilder::new(head)
            .add_args((0..2000).map(Atom::num))
            .finish();
        assert!(!fits(too_wide.as_view(), &mut 2000, 0, 64 * 1024, 100));
    }

    #[test]
    fn complete_arithmetic_uses_native_signs_and_fractions() {
        Python::initialize();
        Python::attach(|py| {
            let mut cases = [
                ("a-b", vec!["a", "−", "b"]),
                ("x-3", vec!["−", "3", "+", "x"]),
                ("-x", vec!["−", "x"]),
                ("a-2*b", vec!["a", "−", "2", "b"]),
                ("x/y", vec!["x", "y"]),
            ]
            .into_iter()
            .map(|(input, tokens)| (parse!(input), tokens))
            .collect::<Vec<_>>();
            let representation = LibraryRep::from(Minkowski {});
            let port = representation
                .to_symbolic([Atom::num(4), Atom::var(symbol!("arithmetic_tests::i"))]);
            let left = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("arithmetic_tests::A"))
                .add_arg(&port)
                .finish();
            let right = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("arithmetic_tests::B"))
                .add_arg(port)
                .finish();
            cases.push((left - right, vec!["A", "i", "−", "B", "i"]));
            for (atom, tokens) in cases {
                let rendered = export(py, &atom, &IndexAliases::default()).unwrap();
                let math = rendered
                    .split_once("<math ")
                    .unwrap()
                    .1
                    .split_once("</math>")
                    .unwrap()
                    .0;
                let visible = math
                    .split('<')
                    .filter_map(|part| {
                        let (tag, text) = part.split_once('>')?;
                        (matches!(tag.split_whitespace().next(), Some("mi" | "mn" | "mo"))
                            && text != "&#x2062;")
                            .then_some(text)
                    })
                    .collect::<Vec<_>>();
                assert_eq!(visible, tokens, "{atom}: {rendered}");
                if tokens == ["x", "y"] {
                    assert!(rendered.contains("<mfrac>"));
                }
            }
        });
    }

    #[test]
    fn complete_export_preserves_every_term_beyond_one_page() {
        Python::initialize();
        Python::attach(|py| {
            let atom = Atom::sum((0..600).map(|i| {
                FunctionBuilder::new(symbol!("fallback_tests::f"))
                    .add_arg(Atom::num(i))
                    .finish()
            }));
            let rendered = export(py, &atom, &IndexAliases::default()).unwrap();
            assert!(!fits(atom.as_view(), &mut 1000, 0, 64 * 1024, 500));
            for i in 0..600 {
                assert!(rendered.contains(&format!("<mn>{i}</mn>")));
            }
            assert!(!rendered.contains("⋯"));
            assert!(!rendered.contains("data-symbolica-marker"));
        });
    }

    #[test]
    fn complete_export_preserves_decoded_label_errors() {
        let representation = LibraryRep::from(Minkowski {});
        let index = Atom::var(symbol!("paging_mathml_tests::i"));
        let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("paging_mathml_tests::T"))
            .add_arg(representation.to_symbolic([Atom::num(4), index.clone()]))
            .finish();
        let call = symbol!("paging_mathml_tests::f");
        let source = (0..100).fold(index.clone(), |argument, _| {
            FunctionBuilder::new(call).add_arg(argument).finish()
        });
        let mut aliases = IndexAliases::default();
        aliases
            .source_indices
            .insert((representation.symbol(), index), source);
        Python::initialize();
        Python::attach(|py| {
            let error = export(py, &tensor, &aliases).unwrap_err();
            assert!(error.is_instance_of::<PyValueError>(py));
            assert!(error.to_string().contains("source exceeds"), "{error}");
        });
    }
}
