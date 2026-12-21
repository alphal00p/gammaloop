//! Imported names of scalar symbols, used only while an expression is displayed.
use super::DisplaySettings;
use std::collections::BTreeMap;
use std::sync::{Arc, LazyLock, RwLock};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::printer::{Precedence, PrintFragment, RenderOptions};
use symbolica_notation::DisplayText;

struct SourceLabel {
    latex: String,
    typst: String,
}

static LABELS: LazyLock<RwLock<BTreeMap<Symbol, Arc<SourceLabel>>>> =
    LazyLock::new(|| RwLock::new(BTreeMap::new()));

impl DisplaySettings {
    /// Register presentation-only LaTeX and native Typst names for an existing scalar symbol.
    ///
    /// Model importers can supply their labels even when the algebraic symbols
    /// already exist. Reloading a label updates display only; plain text and
    /// exact Atom payloads retain the original symbol identities.
    /// An empty label removes a previous registration.
    ///
    /// # Panics
    ///
    /// Panics if a label is too long or contains control characters.
    pub fn register_names(symbol: Symbol, latex: &str, typst: &str) {
        if latex.trim().is_empty() && typst.trim().is_empty() {
            LABELS.write().unwrap().remove(&symbol);
            return;
        }
        let ordinary = symbol.get_name();
        let ordinary = ordinary.rsplit("::").next().unwrap();
        let latex = if latex.trim().is_empty() {
            ordinary
        } else {
            latex
        };
        let typst = if typst.trim().is_empty() {
            format!("{ordinary:?}")
        } else {
            typst.to_owned()
        };
        for label in [latex, &typst] {
            DisplayText::new(label).expect("model labels are bounded display text");
        }
        LABELS.write().unwrap().insert(
            symbol,
            Arc::new(SourceLabel {
                latex: latex.to_owned(),
                typst,
            }),
        );
    }
}

/// The registered name of a scalar in LaTeX or Typst, as one symbol.
pub(super) fn fragment(atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintFragment> {
    let AtomView::Var(variable) = atom else {
        return None;
    };
    if !options.mode.is_latex() && !options.mode.is_typst() {
        return None;
    }
    let label = LABELS
        .read()
        .unwrap()
        .get(&variable.get_symbol())
        .map(Arc::clone)?;
    let source = if options.mode.is_latex() {
        &label.latex
    } else {
        &label.typst
    };
    // A second superscript is invalid, so a raised name needs a fence below a power.
    let precedence = if source.contains('^') {
        Precedence::Power
    } else {
        Precedence::Atom
    };
    Some(PrintFragment::raw(source).with_precedence(precedence))
}

pub(super) fn typst_heads(atom: &Atom) -> BTreeMap<String, String> {
    let labels = LABELS.read().unwrap();
    atom.get_all_symbols(true)
        .into_iter()
        .filter_map(|symbol| {
            labels
                .get(&symbol)
                .map(|label| (symbol.get_name().to_owned(), label.typst.clone()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::display::{TensorDisplayMode, atom_to_latex, format_atom_with_mode};
    use symbolica::symbol;

    #[test]
    fn latex_labels_preserve_distinct_symbols_and_plain_output() {
        let first = symbol!("latex_labels::first");
        let second = symbol!("latex_labels::second");
        let atom = Atom::var(first) + Atom::var(second);
        let original = atom.clone();
        let format = |atom: &Atom, mode| format_atom_with_mode(atom, mode, false);
        let unlabelled = [
            TensorDisplayMode::Plain,
            TensorDisplayMode::Latex,
            TensorDisplayMode::Typst,
        ]
        .map(|mode| format(&atom, mode));
        for symbol in [first, second] {
            DisplaySettings::register_names(symbol, r"\alpha_s", "alpha_s");
            DisplaySettings::register_names(symbol, r"\alpha_s", "alpha_s");
        }
        // Equal names stay two terms, because the expression itself is printed.
        let source = format(&atom, TensorDisplayMode::Typst);
        assert_eq!(source.matches("alpha_s").count(), 2);
        assert!(!source.contains("mitex"));
        assert_eq!(format(&atom, TensorDisplayMode::Plain), unlabelled[0]);
        assert_eq!(atom, original);
        assert_eq!(typst_heads(&atom).len(), 2);
        assert!(
            atom_to_latex(&atom, &Default::default(), Some(1)).starts_with(r"$$\begin{gathered}")
        );
        assert_eq!(
            format(&Atom::var(first).pow(2), TensorDisplayMode::Latex),
            r"\alpha_s^{2}"
        );
        DisplaySettings::register_names(first, r"\beta^+", "beta^+");
        assert!(format(&atom, TensorDisplayMode::Latex).contains(r"\beta^+"));
        assert_eq!(
            format(&Atom::var(first).pow(2), TensorDisplayMode::Latex),
            r"(\beta^+)^{2}"
        );
        for symbol in [first, second] {
            DisplaySettings::register_names(symbol, "", "");
        }
        assert_eq!(format(&atom, TensorDisplayMode::Latex), unlabelled[1]);
        assert_eq!(format(&atom, TensorDisplayMode::Typst), unlabelled[2]);
    }
}
