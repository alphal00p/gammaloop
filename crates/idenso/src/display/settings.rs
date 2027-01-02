//! Presentation settings of tensor notation, independent of any output syntax.
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use symbolica::atom::Atom;
use symbolica::printer::{ColorMode, PrintUserData, RenderOptions};
use thiserror::Error;

use super::{IndexAliases, TensorNotation};

/// The syntax of formatted tensor notation. MathML has its own options, see
/// [`TensorDisplaySettings::mathml_options`].
///
/// # Examples
///
/// ```
/// use idenso::display::{TensorDisplayMode, TensorDisplaySettings};
/// use symbolica::atom::Atom;
///
/// let settings = TensorDisplaySettings::default();
/// assert_eq!(settings.format_atom(&Atom::num(2), TensorDisplayMode::Typst), "2");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TensorDisplayMode {
    /// Plain text with Unicode scripts.
    Plain,
    /// LaTeX math source.
    Latex,
    /// Typst math source.
    Typst,
}

/// A presentation setting outside its documented values.
///
/// # Examples
///
/// ```
/// use idenso::display::{DisplaySettingsError, TensorDisplaySettings};
///
/// let error = TensorDisplaySettings::validate_index_style("greek").unwrap_err();
/// assert_eq!(error, DisplaySettingsError::IndexStyle);
/// assert_eq!(error.to_string(), "index_style must be 'alphabet', 'graph', or 'raw'");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Error)]
pub enum DisplaySettingsError {
    /// See [`TensorDisplaySettings::tensor_layout`].
    #[error("tensor_layout must be 'ports', 'schoonschip', or 'call'")]
    TensorLayout,
    /// See [`TensorDisplaySettings::index_style`].
    #[error("index_style must be 'alphabet', 'graph', or 'raw'")]
    IndexStyle,
    /// See [`TensorDisplaySettings::component_style`].
    #[error("component_style must be 'superscript' or 'array'")]
    ComponentStyle,
    /// See [`TensorDisplaySettings::tensor_view`].
    #[error("tensor_view must be 'interactive' or 'matrix'")]
    TensorView,
    /// See [`TensorDisplaySettings::invariant_style`].
    #[error("invariant_style must be 'compact' or 'explicit'")]
    InvariantStyle,
    /// A spacing that is no finite length in a supported Typst unit.
    #[error("{field} must be a simple Typst length such as 0.08em")]
    Length {
        /// The rejected setting, `index_gap` or `factor_gap`.
        field: &'static str,
    },
}

/// Tensor notation, index labels and component presentation of one display.
///
/// Every display of a tensor expression, from Spenso's Python bindings to the
/// half-edge labels of Feynman diagrams, formats with these settings, the
/// [`IndexAliases`] of the displayed indices and [`TensorNotation`]. Formatting
/// never changes indices, tensor algebra or component order. The fields hold
/// the documented values of [`Self::validate`]; other values format like the
/// defaults.
///
/// # Examples
///
/// ```
/// use idenso::display::{TensorDisplayMode, TensorDisplaySettings};
/// use spenso::structure::representation::{Minkowski, RepName};
/// use symbolica::atom::Atom;
///
/// let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]);
/// let settings = TensorDisplaySettings::default();
/// settings.validate()?;
/// assert_eq!(settings.format_atom(&slot, TensorDisplayMode::Plain), "(mink_(4))^(𝜇)");
/// # Ok::<(), idenso::display::DisplaySettingsError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct TensorDisplaySettings {
    /// Rich layout: `"ports"` places indices by tensor axes; `"schoonschip"`
    /// uses compact contracted-vector notation; `"call"` uses function-call notation.
    pub tensor_layout: String,
    /// `"alphabet"` assigns representation-specific letters to generated indices;
    /// `"graph"` shows graph identities; `"raw"` retains the original labels.
    pub index_style: String,
    /// Concrete component labels: `"superscript"` for `A(x,7)^{0,1}`, or
    /// `"array"` for `A(x,7)[0,1]`. Scalar arguments stay in parentheses.
    pub component_style: String,
    /// Concrete-tensor HTML: `"interactive"` provides a component explorer;
    /// `"matrix"` selects static mathematical output.
    pub tensor_view: String,
    /// `"compact"` uses `C_F`, `C_A` and `T_R` for the quadratic color invariants;
    /// `"explicit"` uses `C_2(F)`, `C_2(A)` and `I_2(F)`.
    pub invariant_style: String,
    /// Include representation dimensions in index notation and scalar invariants.
    pub show_dimensions: bool,
    /// Include the optional grouping parentheses used by tensor notation.
    pub parentheses: bool,
    /// Show comma separators. `None` follows the layout: enabled for `"call"`,
    /// disabled otherwise.
    pub commas: Option<bool>,
    /// Render index and component information using symbol scripts where supported.
    pub symbol_scripts: bool,
    /// Spacing between rendered indices, a finite length in pt, mm, cm, in, em or %.
    pub index_gap: String,
    /// Spacing between rendered factors, in the same units as [`Self::index_gap`].
    pub factor_gap: String,
}

impl Default for TensorDisplaySettings {
    fn default() -> Self {
        Self {
            tensor_layout: "ports".to_owned(),
            index_style: "alphabet".to_owned(),
            component_style: "superscript".to_owned(),
            tensor_view: "interactive".to_owned(),
            invariant_style: "compact".to_owned(),
            show_dimensions: false,
            parentheses: true,
            commas: None,
            symbol_scripts: true,
            index_gap: "0.08em".to_owned(),
            factor_gap: "0.12em".to_owned(),
        }
    }
}

impl TensorDisplaySettings {
    /// Check that every setting holds one of its documented values.
    ///
    /// See [`TensorDisplaySettings`] for an example.
    ///
    /// # Errors
    ///
    /// Returns the first setting outside its documented values.
    pub fn validate(&self) -> Result<(), DisplaySettingsError> {
        if !matches!(
            self.tensor_layout.as_str(),
            "ports" | "schoonschip" | "call"
        ) {
            return Err(DisplaySettingsError::TensorLayout);
        }
        Self::validate_index_style(&self.index_style)?;
        if !matches!(self.component_style.as_str(), "superscript" | "array") {
            return Err(DisplaySettingsError::ComponentStyle);
        }
        Self::validate_length(&self.index_gap, "index_gap")?;
        if !matches!(self.tensor_view.as_str(), "interactive" | "matrix") {
            return Err(DisplaySettingsError::TensorView);
        }
        if !matches!(self.invariant_style.as_str(), "compact" | "explicit") {
            return Err(DisplaySettingsError::InvariantStyle);
        }
        Self::validate_length(&self.factor_gap, "factor_gap")
    }

    /// Check an [`Self::index_style`] on its own, for interfaces that select only
    /// the index labels.
    ///
    /// See [`DisplaySettingsError`] for an example.
    ///
    /// # Errors
    ///
    /// Returns [`DisplaySettingsError::IndexStyle`] unless `style` is
    /// `"alphabet"`, `"graph"` or `"raw"`.
    pub fn validate_index_style(style: &str) -> Result<(), DisplaySettingsError> {
        if matches!(style, "alphabet" | "graph" | "raw") {
            Ok(())
        } else {
            Err(DisplaySettingsError::IndexStyle)
        }
    }

    fn validate_length(value: &str, field: &'static str) -> Result<(), DisplaySettingsError> {
        let number = ["pt", "mm", "cm", "in", "em", "%"]
            .into_iter()
            .find_map(|unit| value.strip_suffix(unit));
        let valid_number = number
            .filter(|number| !number.is_empty())
            .and_then(|number| number.parse::<f64>().ok())
            .is_some_and(f64::is_finite);
        if valid_number {
            Ok(())
        } else {
            Err(DisplaySettingsError::Length { field })
        }
    }

    /// Default tensor notation in `mode`, with or without representation dimensions.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{TensorDisplayMode, TensorDisplaySettings};
    ///
    /// let options = TensorDisplaySettings::display_options(TensorDisplayMode::Typst, true);
    /// assert!(options.mode.is_typst());
    /// ```
    pub fn display_options(mode: TensorDisplayMode, show_dimensions: bool) -> RenderOptions {
        let mut presentation = match mode {
            TensorDisplayMode::Plain => SpensoPrintSettings::compact(),
            TensorDisplayMode::Latex | TensorDisplayMode::Typst => SpensoPrintSettings::typst(),
        };
        presentation.with_dim = show_dimensions;
        Self::presentation_options(mode, presentation)
    }

    /// Tensor notation in `mode` with these settings.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{TensorDisplayMode, TensorDisplaySettings};
    ///
    /// let options = TensorDisplaySettings::default().render_options(TensorDisplayMode::Latex);
    /// assert!(options.mode.is_latex());
    /// ```
    pub fn render_options(&self, mode: TensorDisplayMode) -> RenderOptions {
        let mut presentation = match mode {
            TensorDisplayMode::Plain => SpensoPrintSettings::compact(),
            TensorDisplayMode::Latex | TensorDisplayMode::Typst => SpensoPrintSettings::typst(),
        };
        presentation.with_dim = self.show_dimensions;
        presentation.parens = self.parentheses;
        presentation.commas = self.commas.unwrap_or(self.tensor_layout == "call");
        presentation.symbol_scripts = self.symbol_scripts;
        presentation.array_components = self.component_style == "array";
        presentation.explicit_invariants = self.invariant_style == "explicit";
        Self::presentation_options(mode, presentation)
    }

    /// Tensor presentation options shared by complete MathML exports and notebook pages.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::TensorDisplaySettings;
    ///
    /// assert!(TensorDisplaySettings::default().mathml_options().mode.is_mathml());
    /// ```
    pub fn mathml_options(&self) -> RenderOptions {
        let mut presentation = self
            .render_options(TensorDisplayMode::Typst)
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

    /// Format a borrowed expression in `mode`, with index labels allocated for
    /// this expression alone.
    ///
    /// See [`TensorDisplaySettings`] for an example.
    #[must_use]
    pub fn format_atom(&self, atom: &Atom, mode: TensorDisplayMode) -> String {
        let aliases = IndexAliases::for_atom(atom, &self.index_style);
        TensorNotation::new(atom.as_view(), &aliases).format(&self.render_options(mode))
    }

    /// Format a borrowed expression with the default notation of
    /// [`Self::display_options`] and alphabet labels for this expression alone.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{TensorDisplayMode, TensorDisplaySettings};
    /// use symbolica::atom::Atom;
    ///
    /// let text = TensorDisplaySettings::format_default(&Atom::num(2), TensorDisplayMode::Plain, true);
    /// assert_eq!(text, "2");
    /// ```
    #[must_use]
    pub fn format_default(atom: &Atom, mode: TensorDisplayMode, show_dimensions: bool) -> String {
        let aliases = IndexAliases::for_atom(atom, "alphabet");
        TensorNotation::new(atom.as_view(), &aliases)
            .format(&Self::display_options(mode, show_dimensions))
    }

    fn presentation_options(
        mode: TensorDisplayMode,
        presentation: SpensoPrintSettings,
    ) -> RenderOptions {
        match mode {
            TensorDisplayMode::Plain => presentation.nice_symbolica(),
            TensorDisplayMode::Latex => {
                RenderOptions::latex().custom_print_mode(presentation.print_mode())
            }
            TensorDisplayMode::Typst => {
                RenderOptions::typst().custom_print_mode(presentation.print_mode())
            }
        }
        // The other color settings do not affect brackets, and returned text
        // must not depend on the terminal of the process.
        .color_mode(ColorMode::Never)
        .color_builtin_symbols(false)
        .color_top_level_sum(false)
        .terms_on_new_line(false)
        .max_line_length(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn settings_validate_in_the_order_of_their_python_arguments() {
        let invalid = |change: fn(&mut TensorDisplaySettings)| {
            let mut settings = TensorDisplaySettings::default();
            change(&mut settings);
            settings.validate().unwrap_err()
        };
        assert_eq!(TensorDisplaySettings::default().validate(), Ok(()));
        assert_eq!(
            invalid(|s| s.tensor_layout = "grid".into()),
            DisplaySettingsError::TensorLayout
        );
        assert_eq!(
            invalid(|s| s.index_style = "greek".into()),
            DisplaySettingsError::IndexStyle
        );
        assert_eq!(
            invalid(|s| s.component_style = "list".into()),
            DisplaySettingsError::ComponentStyle
        );
        assert_eq!(
            invalid(|s| s.tensor_view = "grid".into()),
            DisplaySettingsError::TensorView
        );
        assert_eq!(
            invalid(|s| s.invariant_style = "short".into()),
            DisplaySettingsError::InvariantStyle
        );
        for (field, change) in [
            (
                "index_gap",
                (|s: &mut TensorDisplaySettings| s.index_gap = "1px".into()) as fn(&mut _),
            ),
            ("factor_gap", |s| s.factor_gap = "infem".into()),
        ] {
            assert_eq!(invalid(change), DisplaySettingsError::Length { field });
            assert_eq!(
                invalid(change).to_string(),
                format!("{field} must be a simple Typst length such as 0.08em")
            );
        }
        // Each length is checked where Python validates it.
        assert_eq!(
            invalid(|s| {
                s.index_gap = "1px".into();
                s.tensor_view = "grid".into();
            }),
            DisplaySettingsError::Length { field: "index_gap" }
        );
        for style in ["alphabet", "graph", "raw"] {
            assert_eq!(TensorDisplaySettings::validate_index_style(style), Ok(()));
        }
    }
}
