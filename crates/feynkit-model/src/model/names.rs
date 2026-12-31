//! The names in the structures of a model file.

use symbolica::atom::{AtomCore, AtomView, NamespacedSymbol, Symbol};

use super::Model;
use crate::{EntityKind, ModelError, ModelValidationError};

/// The names of the tensors in the Lorentz and color structures of a model.
pub const TENSOR_HEADS: [&str; 18] = [
    "Identity",
    "IdentityL",
    "Gamma",
    "Gamma5",
    "ProjM",
    "ProjP",
    "Sigma",
    "C",
    "Metric",
    "PSlash",
    "Epsilon",
    "T",
    "f",
    "d",
    "EpsilonBar",
    "T6",
    "K6",
    "K6Bar",
];

impl Model {
    /// Refuse `Bar(...)` and `Hat(...)` in structures and propagators. Other programs write the
    /// four-dimensional and the remaining part of an index in this way. This is not the notation for
    /// a part of an index here, so the call would be read as the name of an index, and contracted
    /// without a split.
    pub(super) fn validate_split_indices(&self) -> Result<(), ModelError> {
        let declared = (self.functions.iter().map(|function| &function.name))
            .chain(self.form_factors.iter().map(|factor| &factor.name))
            .map(|name| name.strip_prefix("UFO::").unwrap_or(name))
            .collect::<Vec<_>>();
        // A symbol that does not exist yet is in no expression.
        let heads = ["Bar", "Hat"]
            .into_iter()
            .filter(|head| !declared.contains(head))
            .filter_map(|head| {
                let name = format!("UFO::{head}");
                Some((head, Symbol::get_symbol(NamespacedSymbol::parse(&name))?))
            })
            .collect::<Vec<_>>();
        if heads.is_empty() {
            return Ok(());
        }
        let expressions = (self.propagators.iter())
            .flat_map(|propagator| {
                let parts = [&propagator.numerator, &propagator.denominator];
                parts.map(|part| (EntityKind::Propagator, &propagator.name, part))
            })
            .chain(self.lorentz_structures.iter().map(|lorentz| {
                let structure = &lorentz.structure;
                (EntityKind::LorentzStructure, &lorentz.name, structure)
            }))
            .chain(self.vertex_rules.iter().flat_map(|rule| {
                let colors = rule.color_structures.iter();
                colors.map(|color| (EntityKind::VertexRule, &rule.name, color))
            }));
        for (kind, name, expression) in expressions {
            let mut found = None;
            expression.visitor(&mut |atom| {
                if let AtomView::Fun(function) = atom {
                    let symbol = function.get_symbol();
                    found = found.or(heads.iter().find(|(_, head)| *head == symbol));
                }
                found.is_none()
            });
            if let Some((function, _)) = found {
                return Err(ModelValidationError::SplitIndex {
                    kind,
                    name: name.clone(),
                    function,
                }
                .into());
            }
        }
        Ok(())
    }
}
