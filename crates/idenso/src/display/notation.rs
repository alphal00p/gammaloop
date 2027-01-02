//! Scoped tensor notation shared by text, complete MathML and notebook pages.
//!
//! Index labels and the order of tensor ports belong to one display. They are offered
//! to Symbolica while it prints the original expression, so no substitute expression
//! is built and every argument keeps its own viewer path.
use std::cell::RefCell;

use spenso::network::tags;
use spenso::network::tags::SPENSO_TAG;
use spenso::network::tags::mathml;
use spenso::network::tags::mathml::ExportError;
use spenso::network::tags::structured;
use spenso::network::tags::structured::StructuredPrintContext;
use spenso::structure::representation::RepresentationMetadata;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::printer::mathml::MathMlLimits;
use symbolica::printer::{
    Precedence, PrintError, PrintFragment, PrintOutput, PrinterOrder, Render, RenderOptions,
};
use symbolica_notation::{IndexDisplay, MathMl};

use super::{IndexAliases, labels};
use crate::tensor::composition::PresentationPortPlan;

/// Longest complete MathML export, as for Symbolica's own limit.
const MAX_EXPORT_BYTES: usize = 16 * 1024 * 1024;

/// The notation of one displayed expression.
///
/// The expression is printed as it is, while its indices take the labels of
/// the display's [`IndexAliases`]. Plain, LaTeX and Typst source comes from
/// [`Self::format`] and complete MathML from [`Self::export`].
///
/// # Examples
///
/// ```
/// use idenso::display::{IndexAliases, TensorDisplayMode, TensorDisplaySettings, TensorNotation};
/// use spenso::structure::representation::{Minkowski, RepName};
/// use symbolica::atom::Atom;
///
/// let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(2)]);
/// let aliases = IndexAliases::for_atom(&slot, "alphabet");
/// let notation = TensorNotation::new(slot.as_view(), &aliases);
/// let settings = TensorDisplaySettings::default();
/// let typst = notation.format(&settings.render_options(TensorDisplayMode::Typst));
/// assert!(typst.contains("ν"), "{typst}");
/// let mathml = notation.export(&settings.mathml_options())?;
/// assert!(mathml.contains("𝜈"), "{mathml}");
/// # Ok::<(), spenso::network::tags::mathml::ExportError>(())
/// ```
pub struct TensorNotation<'a> {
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
    /// The notation of `root`, with the index labels of `aliases`.
    ///
    /// See [`TensorNotation`] for an example.
    #[must_use]
    pub fn new(root: AtomView<'a>, aliases: &'a IndexAliases) -> Self {
        Self {
            root,
            aliases,
            ports: None,
            page: false,
            error: RefCell::new(None),
        }
    }

    /// Show tensor ports in their logical order, planned for this expression.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{IndexAliases, TensorDisplayMode, TensorDisplaySettings, TensorNotation};
    /// use idenso::tensor::SymbolicTensor;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::Atom;
    ///
    /// let value = SymbolicTensor::infer(Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]))?;
    /// let aliases = IndexAliases::for_descriptor(&value, "alphabet");
    /// let ports = value.presentation_port_plan();
    /// let notation = TensorNotation::new(value.expression().as_view(), &aliases).with_ports(&ports);
    /// let options = TensorDisplaySettings::default().render_options(TensorDisplayMode::Plain);
    /// assert!(notation.format(&options).contains('𝜇'));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn with_ports(self, ports: &'a PresentationPortPlan) -> Self {
        Self {
            ports: Some(ports),
            ..self
        }
    }

    /// Describe layouts for one page of the interactive viewer.
    ///
    /// Pages keep a requested port order where a complete export may not; see
    /// [`StructuredPrintContext::page`]. Use [`Self::print`] as the viewer's callback.
    #[must_use]
    pub fn on_page(self) -> Self {
        Self { page: true, ..self }
    }

    /// Describe one variable or call. `None` keeps its native notation. The options come
    /// from [`structured::scoped_options`], so a symbol's own printer had its turn.
    ///
    /// [`Self::format`] and [`Self::export`] call this for every displayed atom.
    pub fn print(&self, atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintOutput> {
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

    /// The label that tensor notation gives the root, as the index of a slot of
    /// `representation`: the display's alias, then Spenso's own palette label of an
    /// explicit number or registered label of an index symbol. `None` leaves the
    /// index to its native notation.
    fn slot_index_label(
        &self,
        representation: Symbol,
        options: &RenderOptions,
    ) -> Option<PrintFragment> {
        if let Some(label) = self.index_label(representation, self.root, options) {
            return Some(label);
        }
        let display = usize::try_from(self.root)
            .ok()
            .and_then(|position| {
                RepresentationMetadata::from_symbol(representation)?
                    .index_palette
                    .resolve(position)
            })
            .or_else(|| match self.root {
                AtomView::Var(variable) if variable.get_symbol().has_tag(&SPENSO_TAG.index) => {
                    IndexDisplay::from_symbol(variable.get_symbol())
                }
                _ => None,
            })?;
        let label = tags::index_display_fragment(&display, options)
            .unwrap_or_else(|| PrintFragment::text(display.to_native_string()));
        // Plain text raises a numeric label outside a sequence, as Spenso avoids.
        Some(match label {
            label @ PrintFragment::Text(_)
                if options.mode.is_symbolica() && options.style.num_exp_as_superscript =>
            {
                PrintFragment::sequence([label])
            }
            label => label,
        })
    }

    /// Render `label` in place of an atom. Symbolica only offers variables and
    /// calls to a scoped printer, so a variable carries it, and the printer is
    /// asked before the carrier's own.
    fn carried(
        label: PrintFragment,
        representation: Symbol,
        options: &RenderOptions,
    ) -> (Atom, Render<'static>) {
        let carrier = Atom::var(representation);
        let render = Render::new(options.clone().printer_order(PrinterOrder::ScopedFirst))
            .with_print(move |_, _| Some(label.clone()));
        (carrier, render)
    }

    /// Plain text, LaTeX or Typst source of the root as the index of a slot of
    /// `representation`, exactly as tensor notation labels that index.
    ///
    /// [`IndexAliases::slot_typst`] shows this for the index of a slot atom.
    #[must_use]
    pub fn format_index(&self, representation: Symbol, options: &RenderOptions) -> String {
        let Some(label) = self.slot_index_label(representation, options) else {
            return self.format(options);
        };
        let (carrier, mut render) = Self::carried(label, representation, options);
        render
            .format(&carrier)
            .expect("text output has no limits and its callbacks cannot fail")
    }

    /// Complete MathML without a `math` root of the root as the index of a slot of
    /// `representation`, exactly as tensor notation labels that index.
    ///
    /// [`IndexAliases::slot_mathml`] shows this for the index of a slot atom.
    ///
    /// # Errors
    ///
    /// Returns the [`ExportError`] of [`Self::export`] when the label cannot be shown
    /// completely.
    pub fn export_index(
        &self,
        representation: Symbol,
        options: &RenderOptions,
    ) -> Result<String, ExportError> {
        mathml::validate_options(options)?;
        let Some(label) = self.slot_index_label(representation, options) else {
            return self.export(options);
        };
        if let Some(error) = self.error.take() {
            return Err(error);
        }
        let (carrier, mut render) = Self::carried(label, representation, options);
        let html = render
            .mathml(&carrier, &MathMlLimits::new().max_bytes(MAX_EXPORT_BYTES))
            .map_err(|_| ExportError::IncompleteOutput)?;
        Self::math_body(&html)
    }

    /// Plain text, LaTeX or Typst source of the complete expression.
    ///
    /// See [`TensorNotation`] for an example.
    #[must_use]
    pub fn format(&self, options: &RenderOptions) -> String {
        Render::new(structured::scoped_options(options))
            .with_print(|atom, context| self.print(atom, context.options()))
            .format(&self.root)
            .expect("text output has no limits and its callbacks cannot fail")
    }

    /// Complete MathML without a `math` root. Unlike a notebook page, it has no
    /// omissions, and every callback runs once for each displayed atom.
    ///
    /// See [`TensorNotation`] for an example.
    ///
    /// # Errors
    ///
    /// Returns an [`ExportError`] for invalid MathML settings, an expression beyond
    /// the export limits, or a label that MathML cannot show completely.
    pub fn export(&self, options: &RenderOptions) -> Result<String, ExportError> {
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
        Self::math_body(&html)
    }

    /// The validated body of a complete `math` element.
    fn math_body(html: &str) -> Result<String, ExportError> {
        html.split_once('>')
            .and_then(|(_, body)| body.strip_suffix("</math>"))
            .and_then(|body| MathMl::fragment(body.to_owned(), MAX_EXPORT_BYTES))
            .ok_or(ExportError::IncompleteOutput)
    }
}
