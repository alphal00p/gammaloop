//! Scoped tensor notation shared by text, complete MathML and notebook pages.
//!
//! Index labels and the order of tensor ports belong to one display. They are offered
//! to Symbolica while it prints the original expression, so no substitute expression
//! is built and every argument keeps its own viewer path.
use crate::display::{IndexAliases, labels};
use idenso::tensor::composition::PresentationPortPlan;
use spenso::network::tags;
use spenso::network::tags::mathml;
use spenso::network::tags::mathml::ExportError;
use spenso::network::tags::structured;
use spenso::network::tags::structured::StructuredPrintContext;
use std::cell::RefCell;
use symbolica::atom::{AtomView, Symbol};
use symbolica::printer::mathml::MathMlLimits;
use symbolica::printer::{
    Precedence, PrintError, PrintFragment, PrintOutput, Render, RenderOptions,
};
use symbolica_notation::MathMl;

/// Longest complete MathML export, as for Symbolica's own limit.
const MAX_EXPORT_BYTES: usize = 16 * 1024 * 1024;

/// The notation of one displayed expression.
pub(super) struct TensorNotation<'a> {
    /// Every printed view borrows from this expression, which locates its ports.
    root: AtomView<'a>,
    aliases: &'a IndexAliases,
    ports: Option<&'a PresentationPortPlan>,
    /// Whether the layouts are for a page of the viewer, see [`StructuredPrintContext`].
    page: bool,
    /// The first index label that a complete export cannot show.
    error: RefCell<Option<ExportError>>,
}

impl<'a> TensorNotation<'a> {
    pub(super) fn new(root: AtomView<'a>, aliases: &'a IndexAliases) -> Self {
        Self {
            root,
            aliases,
            ports: None,
            page: false,
            error: RefCell::new(None),
        }
    }

    /// Show tensor ports in their logical order, planned for this expression.
    pub(super) fn with_ports(self, ports: &'a PresentationPortPlan) -> Self {
        Self {
            ports: Some(ports),
            ..self
        }
    }

    /// Describe layouts for one page of the interactive viewer.
    pub(super) fn on_page(self) -> Self {
        Self { page: true, ..self }
    }

    /// Describe one variable or call. `None` keeps its native notation. The options come
    /// from [`structured::scoped_options`], so a symbol's own printer had its turn.
    pub(super) fn print(&self, atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintOutput> {
        let label = if options.mode.is_mathml() {
            mathml::scalar_label_fragment(atom)
        } else {
            labels::fragment(atom, options)
        };
        if let Some(label) = label {
            return Some(label.into());
        }
        let resolver = |representation: Symbol, index: AtomView<'_>| {
            self.index_label(representation, index, options)
        };
        let context = StructuredPrintContext {
            // Without a resolver, Spenso may list the arguments of a huge tensor.
            index_resolver: if self.aliases.is_empty() {
                None
            } else {
                Some(&resolver)
            },
            argument_order: self
                .ports
                .and_then(|ports| ports.argument_order(self.root, atom)),
            page: self.page,
        };
        structured::structured_print(atom, options, &context)
    }

    fn index_label(
        &self,
        representation: Symbol,
        index: AtomView<'_>,
        options: &RenderOptions,
    ) -> Option<PrintFragment> {
        let key = (representation, index.to_owned());
        if let Some((_, display)) = self.aliases.entries.get(&key) {
            let label = tags::index_display_fragment(display, options);
            if label.is_none() {
                self.error
                    .borrow_mut()
                    .get_or_insert(ExportError::IncompleteOutput);
            }
            return label;
        }
        // An encoded index is shown as the index it stands for. That is not part of
        // the printed expression, so it enters the template as complete source.
        let source = self.aliases.source_indices.get(&key)?.as_view();
        let aliases = IndexAliases::default();
        let notation = TensorNotation::new(source, &aliases);
        let label = if options.mode.is_mathml() {
            notation
                .export(options)
                .map_err(|error| self.error.borrow_mut().get_or_insert(error).clone())
                .ok()?
        } else {
            notation.format(&options.clone().max_line_length(None))
        };
        let precedence = match source {
            AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_) => Precedence::Lowest,
            _ => Precedence::Atom,
        };
        Some(PrintFragment::raw(label).with_precedence(precedence))
    }

    /// Plain text, LaTeX or Typst source of the complete expression.
    pub(super) fn format(&self, options: &RenderOptions) -> String {
        Render::new(structured::scoped_options(options))
            .with_print(|atom, context| self.print(atom, context.options()))
            .format(&self.root)
            .expect("text output has no limits and its callbacks cannot fail")
    }

    /// Complete MathML without a `math` root. Unlike a notebook page, it has no
    /// omissions, and every callback runs once for each displayed atom.
    pub(super) fn export(&self, options: &RenderOptions) -> Result<String, ExportError> {
        // Report invalid settings also for an expression without tensors.
        mathml::validate_options(options)?;
        let html = Render::new(structured::scoped_options(options))
            .with_try_print(|atom, context| {
                let output = self.print(atom, context.options());
                // Symbolica would show the ordinary call instead of a rejected layout,
                // so a tensor would lose labels.
                match &output {
                    Some(PrintOutput::Owned(layout)) if layout.validate_for(atom).is_err() => {
                        Err(ExportError::IncompleteOutput)
                    }
                    _ => Ok(output),
                }
            })
            .mathml(&self.root, &MathMlLimits::new().max_bytes(MAX_EXPORT_BYTES))
            .map_err(|error| match error {
                PrintError::NodeLimit | PrintError::DepthLimit => ExportError::SourceLimit,
                PrintError::Callback(error) => error,
                _ => ExportError::IncompleteOutput,
            })?;
        if let Some(error) = self.error.take() {
            return Err(error);
        }
        html.split_once('>')
            .and_then(|(_, body)| body.strip_suffix("</math>"))
            .and_then(|body| MathMl::fragment(body.to_owned(), MAX_EXPORT_BYTES))
            .ok_or(ExportError::IncompleteOutput)
    }
}
