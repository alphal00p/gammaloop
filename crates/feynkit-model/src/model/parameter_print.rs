use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::{Arc, LazyLock, RwLock};

use symbolica::atom::{AtomView, NamespacedSymbol, Symbol, SymbolBuilder};
use symbolica::printer::{Precedence, PrintFragment, PrintOutput};
use symbolica_notation::{MathMlSubset, MathMlSubsetError};

use super::tex_label::TexLabel;
use crate::{EntityKind, Model, ModelError};

/// A model parameter's serialized spelling and validated presentation MathML.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParameterMathMl {
    source: String,
    presentation: MathMlSubset,
}

impl ParameterMathMl {
    /// Validate a presentation fragment suitable for a native math label.
    ///
    /// # Errors
    /// Returns an error for unsupported markup or resource bounds.
    pub fn parse(source: &str) -> Result<Self, MathMlSubsetError> {
        Ok(Self {
            presentation: MathMlSubset::parse(source)?,
            source: source.to_owned(),
        })
    }

    /// Validate an optional model label before installing any symbol printers.
    ///
    /// # Errors
    /// Identifies the parameter containing invalid presentation MathML.
    pub fn for_parameter(name: &str, source: Option<&str>) -> Result<Option<Self>, ModelError> {
        source
            .filter(|label| !label.trim().is_empty())
            .map(Self::parse)
            .transpose()
            .map_err(|source| ModelError::InvalidParameterMathMl {
                name: name.to_owned(),
                source,
            })
    }

    /// Original spelling retained by the serialized model.
    pub fn as_str(&self) -> &str {
        &self.source
    }

    /// Validated nodes for rendering. Text and attributes are escaped on output.
    pub fn presentation(&self) -> &MathMlSubset {
        &self.presentation
    }
}

// Fragments are built once per registration and shared with every print call,
// so the label lock is held only long enough to clone an `Arc`.
struct ParameterLabel {
    latex: Option<Arc<PrintFragment>>,
    typst: Option<Arc<PrintFragment>>,
    mathml: Option<Arc<PrintFragment>>,
}

impl ParameterLabel {
    // Text labels are identifiers chosen by the model author, so they bind as
    // atoms and never receive automatic parentheses inside operands or scripts.
    fn text(source: String) -> Arc<PrintFragment> {
        Arc::new(PrintFragment::raw(source).with_precedence(Precedence::Atom))
    }

    fn mathml(label: &MathMlSubset) -> Arc<PrintFragment> {
        Arc::new(PrintFragment::raw(label.to_mathml()).with_precedence(Self::precedence(label)))
    }

    // Operators joining parts of a MathML head, as in `A+B`, may bind more loosely
    // than any product, so such a label is fenced in every operand. A scripted head
    // binds like a power, so Symbolica fences it as a power base or script nucleus
    // while leaving products unchanged.
    fn precedence(label: &MathMlSubset) -> Precedence {
        if label.is_compound() {
            Precedence::Lowest
        } else if label.needs_power_fence() {
            Precedence::Power
        } else {
            Precedence::Atom
        }
    }
}

// Symbols have process-wide identities. Read labels at print time so importing
// a model again updates its presentation without redefining its symbols.
static LABELS: LazyLock<RwLock<HashMap<Symbol, ParameterLabel>>> =
    LazyLock::new(|| RwLock::new(HashMap::new()));

// Each synchronous import stages only its own writes. Nested successful imports
// feed their parent; a failed outer operation drops all of its pending changes.
thread_local! {
    static LABEL_UPDATES: RefCell<Vec<HashMap<Symbol, Option<ParameterLabel>>>> =
        const { RefCell::new(Vec::new()) };
}

struct ParameterDisplayTransaction {
    active: bool,
}

impl ParameterDisplayTransaction {
    fn begin() -> Self {
        LABEL_UPDATES.with(|updates| updates.borrow_mut().push(HashMap::new()));
        Self { active: true }
    }

    fn record(symbol: Symbol, label: Option<ParameterLabel>) {
        let immediate = LABEL_UPDATES.with(|updates| {
            let mut updates = updates.borrow_mut();
            if let Some(current) = updates.last_mut() {
                current.insert(symbol, label);
                None
            } else {
                Some((symbol, label))
            }
        });
        if let Some(update) = immediate {
            Self::publish([update]);
        }
    }

    fn publish(updates: impl IntoIterator<Item = (Symbol, Option<ParameterLabel>)>) {
        let mut labels = LABELS.write().unwrap();
        for (symbol, label) in updates {
            if let Some(label) = label {
                labels.insert(symbol, label);
            } else {
                labels.remove(&symbol);
            }
        }
    }

    fn commit(mut self) {
        let ready = LABEL_UPDATES.with(|updates| {
            let mut updates = updates.borrow_mut();
            let completed = updates
                .pop()
                .expect("parameter display transaction is active");
            self.active = false;
            if let Some(parent) = updates.last_mut() {
                parent.extend(completed);
                None
            } else {
                Some(completed)
            }
        });
        if let Some(ready) = ready {
            Self::publish(ready);
        }
    }
}

impl Drop for ParameterDisplayTransaction {
    fn drop(&mut self) {
        if self.active {
            LABEL_UPDATES.with(|updates| {
                updates
                    .borrow_mut()
                    .pop()
                    .expect("parameter display transaction is active");
            });
        }
    }
}

impl Model {
    /// Publish model-owned parameter labels only if a synchronous operation succeeds.
    ///
    /// Use this around model construction and application-level validation when
    /// the application can reject an otherwise valid model. Existing expressions
    /// keep their committed labels until the operation returns successfully.
    /// Nested successful operations join their parent's transaction. A failure
    /// or panic discards pending updates without reverting other threads' work.
    ///
    /// Use this around a complete decode when the format or enclosing object
    /// can fail after deserializing a valid model value, for example when Serde
    /// checks for trailing input. For a standalone JSON document, prefer
    /// [`Self::from_json`], which parses the complete definition before
    /// constructing the model.
    ///
    /// Parsing still interns immutable symbols and their printing callbacks.
    /// This transaction stages label values on the calling thread; worker-thread
    /// model imports have their own independent registration scope.
    pub fn with_parameter_display_transaction<T, E>(
        operation: impl FnOnce() -> Result<T, E>,
    ) -> Result<T, E> {
        let transaction = ParameterDisplayTransaction::begin();
        let result = operation()?;
        transaction.commit();
        Ok(result)
    }

    /// Declare a parameter's printer before parsing model expressions.
    ///
    /// Import adapters which parse expressions before constructing a `Model`
    /// must call this for every parameter first, including forward references.
    /// Repeated declarations update labels; missing/empty labels restore the
    /// ordinary spelling. Existing user-declared symbol printers are preserved.
    pub fn register_parameter_symbol(
        name: &str,
        texname: Option<&str>,
        typstname: Option<&str>,
    ) -> Result<(), ModelError> {
        Self::register_parameter_display(name, texname, typstname, None)
    }

    /// Register model-owned symbolic labels for LaTeX, Typst, and native MathML.
    ///
    /// The MathML label is a presentation fragment, without a wrapping `<math>`.
    /// A missing MathML or Typst label is derived from the LaTeX name, if that uses only
    /// letters, text, accents and scripts as UFO names ordinarily do. Other missing
    /// labels retain the ordinary symbol spelling in that format. Importers
    /// validate every label in a model before calling this function.
    ///
    /// # Errors
    /// Returns an error for a malformed symbol name.
    pub fn register_parameter_display(
        name: &str,
        texname: Option<&str>,
        typstname: Option<&str>,
        mathml: Option<&ParameterMathMl>,
    ) -> Result<(), ModelError> {
        let symbol_name = NamespacedSymbol::parse(&format!("UFO::{name}"));
        let symbol = if let Some(symbol) = Symbol::get_symbol(symbol_name.clone()) {
            // Existing user declarations (including their printers) are immutable.
            symbol
        } else {
            SymbolBuilder::new(symbol_name.clone())
                .with_print_output(|view, context| {
                    let AtomView::Var(variable) = view else {
                        return None;
                    };
                    let labels = LABELS.read().unwrap();
                    let label = labels.get(&variable.get_symbol())?;
                    let mode = context.mode();
                    let fragment = if mode.is_latex() {
                        label.latex.as_ref()
                    } else if mode.is_typst() {
                        label.typst.as_ref()
                    } else if mode.is_mathml() {
                        label.mathml.as_ref()
                    } else {
                        // Plain and file output keep the reparsable symbol name.
                        None
                    };
                    fragment.cloned().map(PrintOutput::Shared)
                })
                .build()
                // Another import can create this same immutable symbol after
                // the first lookup. Reuse that declaration exactly as in the
                // fast path, preserving an existing user printer as well.
                .or_else(|message| Symbol::get_symbol(symbol_name).ok_or(message))
                .map_err(|message| ModelError::SymbolicParse {
                    kind: EntityKind::Parameter,
                    name: name.to_owned(),
                    field: "name",
                    expression: name.to_owned(),
                    message: message.to_string(),
                })?
        };
        let texname = texname.filter(|name| !name.trim().is_empty());
        let typstname = typstname.filter(|name| !name.trim().is_empty());
        if texname.is_some() || typstname.is_some() || mathml.is_some() {
            let has_text_name = texname.is_some() || typstname.is_some();
            let derived = TexLabel::for_parameter(name, texname);
            ParameterDisplayTransaction::record(
                symbol,
                Some(ParameterLabel {
                    latex: has_text_name
                        .then(|| ParameterLabel::text(texname.unwrap_or(name).to_owned())),
                    mathml: mathml
                        .map(ParameterMathMl::presentation)
                        .or(derived.as_ref().map(|label| &label.mathml))
                        .map(ParameterLabel::mathml),
                    typst: has_text_name.then(|| match (typstname, &derived) {
                        (Some(typstname), _) => ParameterLabel::text(typstname.to_owned()),
                        (None, Some(label)) => Arc::new(
                            PrintFragment::raw(label.typst.clone())
                                .with_precedence(ParameterLabel::precedence(&label.mathml)),
                        ),
                        (None, None) => ParameterLabel::text(format!("{name:?}")),
                    }),
                }),
            );
        } else {
            ParameterDisplayTransaction::record(symbol, None);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::panic;
    use std::sync::{Arc, Barrier};
    use std::thread;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::printer::{RenderExt, RenderOptions};

    #[test]
    fn failed_parameter_display_transaction_keeps_committed_labels() {
        let name = "failed_display_transaction";
        Model::register_parameter_symbol(name, Some("before"), Some("before-typst")).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let outcome = Model::with_parameter_display_transaction(|| {
            Model::register_parameter_symbol(name, Some("pending"), Some("pending-typst")).unwrap();
            assert_eq!(atom.render().latex().to_string(), "before");
            assert_eq!(atom.render().typst().to_string(), "before-typst");
            Err::<(), _>("model replacement rejected")
        });
        assert!(outcome.is_err());
        assert_eq!(atom.render().latex().to_string(), "before");
        assert_eq!(atom.render().typst().to_string(), "before-typst");
    }

    #[test]
    fn nested_parameter_display_transactions_publish_only_their_successful_writes() {
        let name = "nested_display_transaction";
        Model::register_parameter_symbol(name, Some("before"), None).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        Model::with_parameter_display_transaction(|| {
            Model::register_parameter_symbol(name, Some("outer"), None)?;
            let rejected: Result<(), ModelError> =
                Model::with_parameter_display_transaction(|| {
                    Model::register_parameter_symbol(name, Some("rejected inner"), None)?;
                    Err(ModelError::SymbolicParse {
                        kind: EntityKind::Parameter,
                        name: name.into(),
                        field: "test",
                        expression: name.into(),
                        message: "reject inner transaction".into(),
                    })
                });
            assert!(rejected.is_err());
            Model::with_parameter_display_transaction(|| {
                Model::register_parameter_symbol(name, Some("accepted inner"), None)
            })?;
            assert_eq!(atom.render().latex().to_string(), "before");
            Ok::<_, ModelError>(())
        })
        .unwrap();
        assert_eq!(atom.render().latex().to_string(), "accepted inner");
        Model::with_parameter_display_transaction(|| {
            Model::register_parameter_symbol(name, None, None)
        })
        .unwrap();
        assert!(!atom.render().latex().to_string().contains("accepted inner"));
    }

    #[test]
    fn successful_inner_display_transaction_is_discarded_with_its_outer_import() {
        let name = "outer_rejected_display_transaction";
        Model::register_parameter_symbol(name, Some("before"), None).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let outcome = Model::with_parameter_display_transaction(|| {
            Model::with_parameter_display_transaction(|| {
                Model::register_parameter_symbol(name, Some("inner"), None)
            })
            .unwrap();
            Err::<(), _>("outer import rejected")
        });
        assert!(outcome.is_err());
        assert_eq!(atom.render().latex().to_string(), "before");
    }

    #[test]
    fn rejected_parameter_display_transaction_preserves_concurrent_commits() {
        let name = "concurrent_display_transaction";
        Model::register_parameter_symbol(name, Some("before"), None).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let outcome = Model::with_parameter_display_transaction(|| {
            Model::register_parameter_symbol(name, Some("rejected"), None).unwrap();
            thread::spawn(move || {
                Model::register_parameter_symbol(name, Some("concurrent committed"), None).unwrap();
            })
            .join()
            .unwrap();
            assert_eq!(atom.render().latex().to_string(), "concurrent committed");
            Err::<(), _>("local validation failed")
        });
        assert!(outcome.is_err());
        assert_eq!(atom.render().latex().to_string(), "concurrent committed");
    }

    #[test]
    fn panicking_parameter_display_transaction_releases_its_staged_writes() {
        let name = "panicked_display_transaction";
        Model::register_parameter_symbol(name, Some("before"), None).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let caught = panic::catch_unwind(|| {
            let _ = Model::with_parameter_display_transaction(|| -> Result<(), ModelError> {
                Model::register_parameter_symbol(name, Some("pending"), None)?;
                panic!("reject the model while unwinding");
            });
        });
        assert!(caught.is_err());
        assert_eq!(atom.render().latex().to_string(), "before");
        Model::register_parameter_symbol(name, Some("after"), None).unwrap();
        assert_eq!(atom.render().latex().to_string(), "after");
    }

    #[test]
    fn staged_model_construction_keeps_existing_mathml_until_commit() {
        let name = "staged_model_mathml_parameter";
        let mut definition = serde_json::to_value(Model::empty("staged-labels")).unwrap();
        definition["parameters"] = serde_json::json!([{
            "name": name, "nature": "external", "parameter_type": "real",
            "value": [1.0, 0.0], "mathmlname": "<mi>committed</mi>"
        }]);
        Model::from_json(&definition.to_string()).unwrap();
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let expression = &atom * &atom;
        let before = expression.render().mathml().to_string();
        definition["parameters"][0]["mathmlname"] =
            "<msup><mi>pending</mi><mn>2</mn></msup>".into();
        let rejected: Result<(), &str> = Model::with_parameter_display_transaction(|| {
            let model = Model::from_json(&definition.to_string()).unwrap();
            assert_eq!(
                model
                    .parameter(name)
                    .unwrap()
                    .mathmlname
                    .as_ref()
                    .unwrap()
                    .as_str(),
                "<msup><mi>pending</mi><mn>2</mn></msup>"
            );
            assert_eq!(expression.render().mathml().to_string(), before);
            Err("model is incompatible with held graphs")
        });
        assert!(rejected.is_err());
        assert_eq!(expression.render().mathml().to_string(), before);

        let invalid = {
            let mut broken = definition.clone();
            // Parameter expressions are parsed after the label registrations.
            broken["parameters"][0]["expression"] = ")".into();
            broken
        };
        let error = Model::from_json(&invalid.to_string()).unwrap_err();
        assert!(matches!(
            error,
            ModelError::SymbolicParse {
                kind: EntityKind::Parameter,
                field: "expression",
                ..
            }
        ));
        assert_eq!(expression.render().mathml().to_string(), before);
        serde_json::from_value::<Model>(invalid).unwrap_err();
        assert_eq!(expression.render().mathml().to_string(), before);

        let trailing = format!("{definition} trailing");
        assert!(Model::from_json(&trailing).is_err());
        assert!(
            Model::with_parameter_display_transaction(|| serde_json::from_str::<Model>(&trailing))
                .unwrap_err()
                .is_syntax()
        );
        assert_eq!(expression.render().mathml().to_string(), before);

        Model::with_parameter_display_transaction(|| Model::from_json(&definition.to_string()))
            .unwrap();
        let committed = expression.render().mathml().to_string();
        assert!(committed.contains("<mi>pending</mi>"));
        assert!(committed.contains("<mo>(</mo>"));
    }

    #[test]
    fn concurrent_parameter_registration_preserves_process_wide_symbols() {
        let barrier = Arc::new(Barrier::new(16));
        let workers = (0..16)
            .map(|_| {
                let barrier = Arc::clone(&barrier);
                std::thread::spawn(move || {
                    let mut errors = Vec::new();
                    for round in 0..64 {
                        barrier.wait();
                        if let Err(error) = Model::register_parameter_symbol(
                            &format!("concurrent_model_parameter_{round}"),
                            None,
                            None,
                        ) {
                            errors.push(error.to_string());
                        }
                    }
                    errors
                })
            })
            .collect::<Vec<_>>();
        let errors = workers
            .into_iter()
            .flat_map(|thread| thread.join().unwrap())
            .collect::<Vec<_>>();
        assert!(errors.is_empty(), "{errors:?}");
    }

    #[test]
    fn parameter_registration_keeps_existing_user_printer_and_invalid_name_errors() {
        let name = NamespacedSymbol::parse("UFO::preserved_parameter_printer_test");
        let symbol = SymbolBuilder::new(name)
            .with_print_output(|_, _| Some(PrintFragment::raw("user-printer")))
            .build()
            .unwrap();
        Model::register_parameter_symbol(
            "preserved_parameter_printer_test",
            Some("model label"),
            None,
        )
        .unwrap();
        assert_eq!(
            Atom::var(symbol).render().latex().to_string(),
            "user-printer"
        );
        assert!(Model::register_parameter_symbol("invalid parameter name", None, None).is_err());
    }

    #[test]
    fn model_mathml_round_trips_and_updates_existing_expressions() {
        let name = "mathml_model_roundtrip_mass";
        let mut definition = serde_json::to_value(Model::empty("mathml-test")).unwrap();
        definition["parameters"] = serde_json::json!([{
            "name": name, "nature": "external", "parameter_type": "real",
            "value": [1.0, 0.0], "texname": "texLabel", "typstname": "typstLabel"
        }]);
        let model = Model::from_json(&definition.to_string()).unwrap();
        assert!(model.parameter(name).unwrap().mathmlname.is_none());
        let fingerprint = model.fingerprint();
        let symbol = Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap();
        let atom = Atom::var(symbol);
        let fallback = atom.render().mathml().to_string();

        let subscript = "<msub><mi>m</mi><mi>e</mi></msub>";
        definition["parameters"][0]["mathmlname"] = subscript.into();
        let model = Model::from_json(&definition.to_string()).unwrap();
        let model = Model::from_json(&model.to_json().unwrap()).unwrap();
        assert_eq!(model.fingerprint(), fingerprint);
        assert_eq!(
            model
                .parameter(name)
                .unwrap()
                .mathmlname
                .as_ref()
                .unwrap()
                .as_str(),
            subscript
        );
        assert!(atom.render().mathml().to_string().contains(subscript));
        assert_eq!(atom.render().latex().to_string(), "texLabel");
        assert_eq!(atom.render().typst().to_string(), "typstLabel");

        let power = &atom * &atom;
        assert!(!power.render().mathml().to_string().contains("<mo>(</mo>"));
        definition["parameters"][0]["mathmlname"] = "<msup><mi>v</mi><mn>2</mn></msup>".into();
        Model::from_json(&definition.to_string()).unwrap();
        assert!(power.render().mathml().to_string().contains("<mo>(</mo>"));

        let mut rejected = definition.clone();
        rejected["parameters"][0]["mathmlname"] = "<mi>changed</mi>".into();
        let mut invalid = rejected["parameters"][0].clone();
        invalid["name"] = "invalid_second_parameter".into();
        invalid["mathmlname"] = "<mi onclick='x'>m</mi>".into();
        rejected["parameters"].as_array_mut().unwrap().push(invalid);
        assert!(matches!(
            Model::from_json(&rejected.to_string()),
            Err(ModelError::InvalidParameterMathMl { .. })
        ));
        assert!(
            atom.render()
                .mathml()
                .to_string()
                .contains("<msup><mi>v</mi><mn>2</mn></msup>")
        );
        definition["parameters"][0]
            .as_object_mut()
            .unwrap()
            .remove("mathmlname");
        Model::from_json(&definition.to_string()).unwrap();
        assert_eq!(atom.render().mathml().to_string(), fallback);
    }

    #[test]
    fn parameter_reregistration_retains_independent_latex_and_typst_labels() {
        let name = "reregistered_dual_label_parameter";
        Model::register_parameter_symbol(name, Some("old latex"), Some("old typst")).unwrap();
        let symbol = Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap();
        Model::register_parameter_symbol(name, Some("new latex"), Some("new typst")).unwrap();
        let expression = Atom::var(symbol);
        assert_eq!(expression.render().latex().to_string(), "new latex");
        assert_eq!(expression.render().typst().to_string(), "new typst");
    }

    #[test]
    fn parameter_labels_compose_with_native_arithmetic() {
        let simple = "composition_simple_parameter";
        let scripted = "composition_scripted_parameter";
        Model::register_parameter_display(
            simple,
            Some(r"\alpha_s"),
            Some("alpha_s"),
            Some(&ParameterMathMl::parse("<msub><mi>α</mi><mi>s</mi></msub>").unwrap()),
        )
        .unwrap();
        Model::register_parameter_display(
            scripted,
            Some(r"\bar{m}"),
            Some("macron(m)"),
            Some(&ParameterMathMl::parse("<msup><mi>m</mi><mn>2</mn></msup>").unwrap()),
        )
        .unwrap();
        let parameter = |name: &str| {
            Atom::var(Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap())
        };
        let x = parameter(simple);
        let y = parameter(scripted);
        let a = Atom::var(symbolica::symbol!("composition_factor"));
        let print = |expression: &Atom, options: RenderOptions| {
            expression.render().with(&options).to_string()
        };

        // Raw text labels bind as atoms: no automatic parentheses anywhere.
        assert_eq!(
            print(&x.pow(Atom::num(2)), RenderOptions::latex()),
            r"\alpha_s^{2}"
        );
        assert_eq!(
            print(&x.pow(Atom::num(2)), RenderOptions::typst()),
            "alpha_s^2"
        );
        assert_eq!(
            print(&x.pow(Atom::num(-1)), RenderOptions::latex()),
            r"\frac{1}{\alpha_s}"
        );
        assert_eq!(
            print(&x.pow(Atom::num(-1)), RenderOptions::typst()),
            "frac(1,alpha_s)"
        );
        assert_eq!(
            print(&(&a * &x), RenderOptions::latex()),
            r"\alpha_s composition_factor"
        );
        assert_eq!(
            print(&(&a * &x), RenderOptions::typst()),
            r#"alpha_s "composition_factor""#
        );
        assert_eq!(
            print(&y.pow(Atom::num(2)), RenderOptions::typst()),
            "macron(m)^2"
        );

        // MathML: a scripted label is fenced only where it binds as a power base.
        let fence = "<mo>(</mo>";
        let simple_square = print(&x.pow(Atom::num(2)), RenderOptions::mathml());
        assert!(simple_square.starts_with("<msup>"));
        assert!(simple_square.contains("<msub><mi>α</mi><mi>s</mi></msub>"));
        assert!(!simple_square.contains(fence));
        let scripted_square = print(&y.pow(Atom::num(2)), RenderOptions::mathml());
        assert!(scripted_square.starts_with("<msup>"));
        assert!(scripted_square.contains(fence));
        assert_eq!(scripted_square.matches(fence).count(), 1);
        assert!(!print(&(&a * &y), RenderOptions::mathml()).contains(fence));
        assert!(!print(&y, RenderOptions::mathml()).contains(fence));

        // Plain and file output keep reparsable native symbol names.
        for expression in [x.pow(Atom::num(2)), x.pow(Atom::num(-1)), &a * &x] {
            let plain = print(&expression, RenderOptions::new());
            assert!(plain.contains(simple) && !plain.contains("alpha"));
            let file = print(&expression, RenderOptions::file());
            assert!(file.contains(&format!("UFO::{simple}")));
            assert_eq!(symbolica::parse!(&file), expression);
        }
    }

    #[test]
    fn ufo_latex_names_supply_missing_mathml_and_typst_labels() {
        let print = |expression: &Atom, options: RenderOptions| {
            expression.render().with(&options).to_string()
        };
        // Names of assets/models/ufo/scalars and of standard UFO models.
        for (name, texname, mathml, typst) in [
            ("derived_lam", r"\lambda", "<mi>λ</mi>", "λ"),
            (
                "derived_mass_scalar_1",
                "m_1",
                "<msub><mi>m</mi><mn>1</mn></msub>",
                "m_(1)",
            ),
            (
                "derived_width_scalar_2",
                "w_2",
                "<msub><mi>w</mi><mn>2</mn></msub>",
                "w_(2)",
            ),
            (
                "derived_aS",
                r"\alpha _s",
                "<msub><mi>α</mi><mi>s</mi></msub>",
                "α_(s)",
            ),
            (
                "derived_Gf",
                "G_f",
                "<msub><mi>G</mi><mi>f</mi></msub>",
                "G_(f)",
            ),
            (
                "derived_aEW",
                r"\alpha _{\text{EW}}",
                "<msub><mi>α</mi><mi>EW</mi></msub>",
                "α_(\"EW\")",
            ),
            (
                "derived_gs",
                "g_s",
                "<msub><mi>g</mi><mi>s</mi></msub>",
                "g_(s)",
            ),
        ] {
            Model::register_parameter_symbol(name, Some(texname), None).unwrap();
            let atom = Atom::var(
                Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
            );
            let rendered = print(&atom, RenderOptions::mathml());
            assert!(rendered.contains(mathml), "{rendered}");
            assert_eq!(print(&atom, RenderOptions::latex()), texname);
            assert_eq!(print(&atom, RenderOptions::typst()), typst);
            let squared = atom.pow(Atom::num(2));
            assert_eq!(
                print(&squared, RenderOptions::typst()),
                format!("{typst}^2")
            );
            assert!(!print(&squared, RenderOptions::mathml()).contains("<mo>(</mo>"));
            // Plain and file output keep reparsable native symbol names.
            assert_eq!(print(&atom, RenderOptions::new()), name);
            let file = print(&squared, RenderOptions::file());
            assert_eq!(file, format!("UFO::{name}^2"));
            assert_eq!(symbolica::parse!(&file), squared);
        }
    }

    #[test]
    fn derived_labels_yield_to_explicit_ones_and_to_unsupported_latex() {
        let name = "derived_label_precedence";
        let symbol = NamespacedSymbol::parse(&format!("UFO::{name}"));
        Model::register_parameter_symbol(name, Some(r"\frac{a}{b}"), None).unwrap();
        let atom = Atom::var(Symbol::get_symbol(symbol).unwrap());
        assert!(atom.render().mathml().to_string().contains(name));
        assert_eq!(atom.render().typst().to_string(), format!("{name:?}"));

        // A LaTeX name that only repeats the identifier adds no notation.
        Model::register_parameter_symbol("G", Some("G"), None).unwrap();
        let coupling = Atom::var(Symbol::get_symbol(NamespacedSymbol::parse("UFO::G")).unwrap());
        assert_eq!(coupling.render().typst().to_string(), "\"G\"");

        let explicit = ParameterMathMl::parse("<mi>explicit</mi>").unwrap();
        Model::register_parameter_display(name, Some("s_w^2"), Some("typst"), Some(&explicit))
            .unwrap();
        assert!(
            atom.render()
                .mathml()
                .to_string()
                .contains("<mi>explicit</mi>")
        );
        assert_eq!(atom.render().typst().to_string(), "typst");

        // A raised label is fenced as the base of a power in both formats.
        Model::register_parameter_symbol(name, Some("s_w^2"), None).unwrap();
        let squared = atom.pow(Atom::num(2));
        assert_eq!(squared.render().typst().to_string(), "(s_(w)^(2))^2");
        assert!(squared.render().mathml().to_string().contains("<mo>(</mo>"));
    }

    #[test]
    fn compound_mathml_labels_are_fenced_in_products() {
        let name = "compound_mathml_product_parameter";
        Model::register_parameter_display(
            name,
            None,
            None,
            Some(&ParameterMathMl::parse("<mi>A</mi><mo>+</mo><mi>B</mi>").unwrap()),
        )
        .unwrap();
        let x = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let c = Atom::var(symbolica::symbol!("compound_label_factor"));
        let product = (&c * &x).render().mathml().to_string();
        let fence = product.find("<mo>(</mo>").expect(&product);
        let label = product
            .find("<mi>A</mi><mo>+</mo><mi>B</mi>")
            .expect(&product);
        let close = product.find("<mo>)</mo>").expect(&product);
        assert!(fence < label && label < close, "{product}");
        // Alone, the label needs no fence.
        let alone = x.render().mathml().to_string();
        assert!(!alone.contains("<mo>(</mo>"), "{alone}");
    }
}
