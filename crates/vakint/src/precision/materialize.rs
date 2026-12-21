//! Checked numerical coefficients with symbolic spectators retained.

use crate::symbols::S;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
    domains::float::{Complex, Float},
    id::Replacement,
};

use crate::{
    Vakint, VakintError, VakintSettings, get_integer_from_atom, hpl,
    inspection::{PreparedExpression, constants},
    rustred_evaluation::masters::{MasterCatalog, combine_exact},
    utils::vakint_macros::vk_symbol,
};

use super::{attach_origins, evaluate_named_coefficient, legacy, restore_caller_keys};

fn failure(message: impl Into<String>) -> VakintError {
    VakintError::NumericalPrecision(message.into())
}

pub(crate) fn snapshot_reference(part: AtomView) -> bool {
    static HEADS: std::sync::LazyLock<[symbolica::atom::Symbol; 4]> =
        std::sync::LazyLock::new(|| {
            [
                vk_symbol!("RustRedMaster"),
                vk_symbol!("RustRedCoefficient"),
                vk_symbol!("RustRedFiniteLiteral"),
                vk_symbol!("RustRedConstant"),
            ]
        });
    matches!(part, AtomView::Fun(function) if HEADS.contains(&function.get_symbol()))
}

fn private_reference(part: AtomView) -> bool {
    snapshot_reference(part) || legacy::is_source(part)
}

/// Classification is structural: no trial numerical evaluations or retries.
struct NumericalParts<'a> {
    parameters: &'a HashMap<Atom, Complex<Float>>,
    catalog: Option<&'a MasterCatalog>,
    numeric: BTreeMap<Atom, bool>,
}

impl NumericalParts<'_> {
    fn is_numeric(&mut self, part: AtomView) -> Result<bool, VakintError> {
        let owned = part.to_owned();
        if legacy::is_source(part) {
            return Ok(true);
        }
        if self.parameters.contains_key(&owned) {
            return Ok(true);
        }
        if let Some(value) = self.numeric.get(&owned) {
            return Ok(*value);
        }
        let value = match part {
            AtomView::Num(_) => true,
            AtomView::Var(variable) => {
                if constants::builtin_definition(part)?.is_some()
                    || variable.get_symbol().get_evaluation_info().is_some()
                {
                    true
                } else if let Some(catalog) = self.catalog {
                    // This resolves snapshot-bound named periods without
                    // evaluating their numerical payloads. Unknown variables
                    // remain unchanged and are therefore spectators.
                    catalog.prepare_evaluation(owned.clone())?.expression != owned
                } else {
                    false
                }
            }
            AtomView::Fun(function) => {
                if function.get_symbol() == S.rustred_coefficient
                    || function.get_symbol() == S.rustred_constant
                {
                    // resolve_numerical validated its snapshot and epsilon
                    // order before classification. Arguments are identity tags.
                    true
                } else if self
                    .catalog
                    .is_some_and(|catalog| catalog.constants.contains_key(&owned))
                    || hpl::projection_kernel(part)?.is_some()
                {
                    true
                } else {
                    let symbol = function.get_symbol();
                    let info = symbol.get_evaluation_info();
                    let tags = info.map_or(0, |info| info.get_tag_count());
                    let mut constant_arguments = true;
                    for argument in function.iter().skip(tags) {
                        constant_arguments &= self.is_numeric(argument)?;
                    }
                    constant_arguments
                        && (symbol.is_builtin()
                            || info.is_some()
                            || constants::builtin_definition(part)?.is_some())
                }
            }
            AtomView::Pow(power) => {
                self.is_numeric(power.get_base())? && self.is_numeric(power.get_exp())?
            }
            AtomView::Add(sum) => {
                let mut numeric = true;
                for term in sum.iter() {
                    numeric &= self.is_numeric(term)?;
                }
                numeric
            }
            AtomView::Mul(product) => {
                let mut numeric = true;
                for factor in product.iter() {
                    numeric &= self.is_numeric(factor)?;
                }
                numeric
            }
        };
        self.numeric.insert(owned, value);
        Ok(value)
    }

    fn spectators(
        &mut self,
        part: AtomView,
        spectators: &mut BTreeSet<Atom>,
    ) -> Result<(), VakintError> {
        if self.is_numeric(part)? {
            return Ok(());
        }
        match part {
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    self.spectators(term, spectators)?;
                }
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    self.spectators(factor, spectators)?;
                }
            }
            AtomView::Pow(power)
                if get_integer_from_atom(power.get_exp())
                    .is_some_and(|exponent| i32::try_from(exponent).is_ok())
                    && matches!(power.get_base(), AtomView::Var(_) | AtomView::Fun(_)) =>
            {
                self.spectators(power.get_base(), spectators)?;
            }
            _ => {
                let mut references = BTreeSet::new();
                part.visitor(&mut |child| {
                    if private_reference(child) {
                        references.insert(child.to_owned());
                        false
                    } else {
                        true
                    }
                });
                if !references.is_empty() {
                    return Err(failure(format!(
                        "cannot numerically materialize master coefficients inside the unevaluated spectator {part}; unresolved references: {references:?}"
                    )));
                }
                spectators.insert(part.to_owned());
            }
        }
        Ok(())
    }
}

fn prepare_coefficient(
    expression: Atom,
    catalog: Option<&MasterCatalog>,
    parameters: &HashMap<Atom, Complex<Float>>,
) -> Result<PreparedExpression, VakintError> {
    if let Some(catalog) = catalog {
        return catalog.prepare_evaluation(expression);
    }
    // FORM callers without a RustRed snapshot still use the shared exact
    // definitions. Finite declared parameters remain numerical evaluator inputs.
    let mut expression = combine_exact(Vakint::normalize_gamma_functions(expression.as_view()));
    for _ in 0..128 {
        let mut replacements = BTreeMap::new();
        let mut error = None;
        expression.visitor(&mut |part| {
            if error.is_some()
                || parameters.contains_key(&part.to_owned())
                || legacy::is_source(part)
            {
                return false;
            }
            match constants::builtin_definition(part) {
                Ok(Some(definition)) => {
                    if definition.as_view() != part {
                        replacements.insert(part.to_owned(), definition);
                    }
                    false
                }
                Ok(None) => true,
                Err(value) => {
                    error = Some(value);
                    false
                }
            }
        });
        if let Some(error) = error {
            return Err(error);
        }
        if replacements.is_empty() {
            return Ok(PreparedExpression {
                expression,
                sources: BTreeMap::new(),
                origins: Vec::new(),
            });
        }
        expression = combine_exact(
            expression.replace_multiple(
                replacements
                    .into_iter()
                    .map(|(source, target)| Replacement::new(source, target))
                    .collect::<Vec<_>>(),
            ),
        );
    }
    Err(failure("constant definitions did not reach a fixed point"))
}

/// One prepared coefficient of [`materialize_coefficients`]: retained exactly, or its
/// tracked value with the warnings and origins of its evaluation.
enum Evaluated {
    Exact(Atom),
    Numerical {
        value: super::NumericalCoefficient,
        warnings: Vec<super::PrecisionWarning>,
        origins: Vec<super::PrecisionSource>,
    },
}

fn epsilon_power(monomial: AtomView, epsilon: Symbol) -> Option<i64> {
    match monomial {
        AtomView::Var(variable) if variable.get_symbol() == epsilon => Some(1),
        AtomView::Pow(power) if power.get_base() == Atom::var(epsilon).as_view() => {
            get_integer_from_atom(power.get_exp())
        }
        AtomView::Mul(product) => product.iter().try_fold(0_i64, |sum, factor| {
            sum.checked_add(epsilon_power(factor, epsilon)?)
        }),
        _ if !monomial.contains_symbol(epsilon) => Some(0),
        _ => None,
    }
}

/// An exact rational or Gaussian rational number.
fn is_exact_number(part: AtomView) -> bool {
    matches!(part, AtomView::Num(number) if matches!(
        number.get_coeff_view(),
        CoefficientView::Natural(..) | CoefficientView::Large(..)
    ))
}

/// An exact combination of numbers, 𝜋 and logarithms of such combinations. It
/// involves no finite source or master value, and every evaluator supports it.
fn is_elementary_constant(part: AtomView) -> bool {
    match part {
        AtomView::Num(_) => is_exact_number(part),
        AtomView::Var(variable) => variable.get_symbol() == Symbol::PI,
        AtomView::Fun(function) => {
            function.get_symbol() == Symbol::LOG
                && function
                    .iter()
                    .all(|argument| is_elementary_constant(argument))
        }
        AtomView::Pow(power) => {
            get_integer_from_atom(power.get_exp()).is_some()
                && is_elementary_constant(power.get_base())
        }
        AtomView::Mul(product) => product.iter().all(|factor| is_elementary_constant(factor)),
        AtomView::Add(sum) => sum.iter().all(|term| is_elementary_constant(term)),
    }
}

/// Materialize the master and period values of a completed backend result,
/// retaining unbound symbolic factors.
///
/// Elementary coefficients ([`is_elementary_constant`]) stay exact: they are
/// the input of enclosing forest integrations, whose poles and finite parts
/// must cancel algebraically rather than to a finite number of digits.
pub(crate) fn materialize(
    expression: AtomView,
    settings: &VakintSettings,
    parameters: &HashMap<Atom, Complex<Float>>,
    catalog: Option<&MasterCatalog>,
) -> Result<Atom, VakintError> {
    materialize_coefficients(
        expression,
        settings,
        parameters,
        &HashMap::new(),
        catalog,
        is_elementary_constant,
    )
}

/// Evaluate every complete constant coefficient of a protected request
/// expression to a number, retaining unbound symbolic factors. A private
/// identity of a bound subtree that such a factor contains is restored to the
/// caller's key, as a bound symbol there stays itself, and warnings name the
/// caller's key (`caller_keys`, see [`super::ProtectedExpression`]).
pub(crate) fn materialize_named(
    expression: AtomView,
    settings: &VakintSettings,
    parameters: &HashMap<Atom, Complex<Float>>,
    caller_keys: &HashMap<Atom, Atom>,
    catalog: Option<&MasterCatalog>,
) -> Result<Atom, VakintError> {
    materialize_coefficients(
        expression,
        settings,
        parameters,
        caller_keys,
        catalog,
        is_exact_number,
    )
}

/// Evaluate the complete constant coefficients that `retain` does not accept
/// as an exact result.
fn materialize_coefficients(
    expression: AtomView,
    settings: &VakintSettings,
    parameters: &HashMap<Atom, Complex<Float>>,
    caller_keys: &HashMap<Atom, Atom>,
    catalog: Option<&MasterCatalog>,
    retain: fn(AtomView) -> bool,
) -> Result<Atom, VakintError> {
    for identity in parameters.keys() {
        crate::inspection::validate_parameter(identity.as_view(), catalog)?;
    }
    if settings.run_time_decimal_precision == 0 {
        return Err(failure("requested decimal precision must be positive"));
    }
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let spectator_head = S.materialize_spectator;
    // Raw approximate literals must keep independent source identities before
    // expansion can accidentally cancel their equal midpoints.
    let expression = legacy::stage_table(
        Atom::var(S.partial_numerical_input).as_view(),
        expression,
        epsilon,
        "Input",
    )?;
    let started = crate::rustred_evaluation::phase_start();
    let expression = combine_exact(Vakint::normalize_gamma_functions(expression.as_view()));
    crate::rustred_evaluation::log_phase("materialize_combination", started);
    let started = crate::rustred_evaluation::phase_start();
    let expression = if let Some(catalog) = catalog {
        catalog.resolve_numerical(expression, settings)?
    } else {
        let mut references = BTreeSet::new();
        expression.visitor(&mut |part| {
            if snapshot_reference(part) {
                references.insert(part.to_owned());
                false
            } else {
                !legacy::is_source(part)
            }
        });
        if !references.is_empty() {
            return Err(failure(format!(
                "cannot materialize master references without their data snapshot: {references:?}"
            )));
        }
        expression
    };
    crate::rustred_evaluation::log_phase("materialize_resolution", started);
    if expression.is_zero() {
        return Ok(Atom::Zero);
    }
    let started = crate::rustred_evaluation::phase_start();
    let mut classification = NumericalParts {
        parameters,
        catalog,
        numeric: BTreeMap::new(),
    };
    let mut spectators = BTreeSet::new();
    classification.spectators(expression.as_view(), &mut spectators)?;

    // Function indeterminates also represent composite negative/fractional
    // powers safely. Every temporary call is absent from the input, and all
    // maps are request-local; only one global function symbol is registered.
    let mut occupied = BTreeSet::new();
    expression.visitor(&mut |part| {
        occupied.insert(part.to_owned());
        !private_reference(part)
    });
    let mut replacements = Vec::new();
    let mut restore = Vec::new();
    let mut variables = Vec::new();
    let mut index = 0_i64;
    for spectator in spectators {
        let temporary = loop {
            let candidate = spectator_head.call(index);
            index = index
                .checked_add(1)
                .ok_or_else(|| failure("too many symbolic spectators"))?;
            if !occupied.contains(&candidate) {
                break candidate;
            }
        };
        replacements.push(Replacement::new(spectator.clone(), temporary.clone()));
        restore.push(Replacement::new(
            temporary.clone(),
            restore_caller_keys(spectator.as_view(), caller_keys),
        ));
        variables.push(temporary);
    }
    let grouped = expression.replace_multiple(&replacements);
    crate::rustred_evaluation::log_phase("materialize_classification", started);
    let started = crate::rustred_evaluation::phase_start();
    let terms = grouped.coefficient_list::<i32>(&variables);
    // Every coefficient is prepared and evaluated independently, on up to
    // `n_cores` workers; the loop below consumes them in collection order, so
    // warnings, errors and the result are those of a sequential pass.
    let evaluated = crate::rustred_evaluation::map_ordered(
        crate::rustred_evaluation::postprocessing_threads(settings),
        &terms,
        |_, (_, coefficient)| -> Result<Evaluated, VakintError> {
            let prepared = prepare_coefficient(coefficient.clone(), catalog, parameters)?;
            // Retain accepted exact coefficients across partial evaluation
            // boundaries (for example nested forest integrations). Staged Float
            // literals and finite sources cannot enter this branch.
            if retain(prepared.expression.as_view()) {
                return Ok(Evaluated::Exact(prepared.expression));
            }
            let (value, warnings) = evaluate_named_coefficient(
                prepared.expression.as_view(),
                &prepared.sources,
                parameters,
                caller_keys,
                settings,
                settings.run_time_decimal_precision,
            )?;
            Ok(Evaluated::Numerical {
                value,
                warnings,
                origins: prepared.origins,
            })
        },
    );
    let mut result = Atom::Zero;
    for ((monomial, _), evaluated) in terms.into_iter().zip(evaluated) {
        let monomial = monomial.replace_multiple(&restore);
        let (value, mut warnings, origins) = match evaluated? {
            Evaluated::Exact(value) => {
                result += value * monomial;
                continue;
            }
            Evaluated::Numerical {
                value,
                warnings,
                origins,
            } => (value, warnings, origins),
        };
        attach_origins(
            &mut warnings,
            &origins,
            epsilon_power(monomial.as_view(), epsilon),
            catalog.map_or("built-in definitions and declared parameters", |catalog| {
                catalog.version.as_str()
            }),
        );
        for warning in warnings {
            super::log_once(&format!("{warning}; symbolic factor {monomial}"));
        }
        let coefficient = value
            .to_atom()
            .map_err(|error| failure(format!("coefficient multiplying {monomial}: {error}")))?;
        result += coefficient * monomial;
    }
    crate::rustred_evaluation::log_phase("materialize_evaluation", started);
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::vakint_macros::vk_parse;

    fn settings() -> VakintSettings {
        Vakint::initialize_vakint_symbols();
        VakintSettings {
            run_time_decimal_precision: 40,
            ..Default::default()
        }
    }

    #[test]
    fn snapshot_reference_cache_preserves_parser_identity() {
        use symbolica::atom::{NamespacedSymbol, SymbolBuilder, UserData};

        const CHILD: &str = "VAKINT_SNAPSHOT_SYMBOL_CACHE_TEST";
        if std::env::var_os(CHILD).is_none() {
            let output = std::process::Command::new(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "precision::materialize::tests::snapshot_reference_cache_preserves_parser_identity",
                    "--nocapture",
                ])
                .env(CHILD, "1")
                .output()
                .unwrap();
            assert!(
                output.status.success()
                    && String::from_utf8_lossy(&output.stdout).contains("1 passed"),
                "{}\n{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr),
            );
            return;
        }

        let names = [
            "RustRedMaster",
            "RustRedCoefficient",
            "RustRedFiniteLiteral",
            "RustRedConstant",
        ];
        assert!(!snapshot_reference(Atom::num(1).as_view()));
        for name in names {
            assert!(
                Symbol::get_symbol(NamespacedSymbol::parse(&format!("vakint::{name}"))).is_none(),
                "non-function input must not register {name}",
            );
        }
        let metadata = UserData::Atom(Atom::num(23));
        let master = SymbolBuilder::new(NamespacedSymbol::parse("vakint::SnapshotCacheMaster"))
            .with_aliases(["RustRedMaster"])
            .with_tags(["snapshot_cache_test::tag"])
            .with_user_data(metadata.clone())
            .build()
            .unwrap();
        assert!(!snapshot_reference(Atom::var(master).as_view()));
        let reference = master.call((7, 9));
        assert!(snapshot_reference(reference.as_view()));
        assert!(snapshot_reference(reference.as_view()));
        assert_eq!(vk_symbol!("vakint::RustRedMaster"), master);
        assert_eq!(master.get_data(), &metadata);
        assert!(master.has_tag("snapshot_cache_test::tag"));
        for name in &names[1..] {
            assert!(
                Symbol::get_symbol(NamespacedSymbol::parse(&format!("vakint::{name}"))).is_some(),
                "global Vakint initialization must register {name}",
            );
        }
        let foreign = vk_symbol!("snapshot_cache_foreign::RustRedMaster").call(1);
        assert!(!snapshot_reference(foreign.as_view()));
        for name in names {
            assert!(snapshot_reference(vk_symbol!(name).call(1).as_view()));
            assert!(snapshot_reference(
                vk_symbol!(format!("vakint::{name}")).call(1).as_view()
            ));
            assert!(!snapshot_reference(Atom::var(vk_symbol!(name)).as_view()));
        }
    }

    #[test]
    fn tensor_spectators_and_laurent_orders_survive_materialization() {
        let settings = settings();
        let source = vk_parse!("(z3+Zeta(3))*ep^-2*p(1,mu)").unwrap();
        let result = materialize(source.as_view(), &settings, &HashMap::new(), None).unwrap();
        let terms = result
            .coefficient_list::<i32>(&[vk_parse!("ep").unwrap(), vk_parse!("p(1,mu)").unwrap()]);
        assert_eq!(terms.len(), 1);
        assert_eq!(terms[0].0, vk_parse!("ep^-2*p(1,mu)").unwrap());
        assert!(matches!(terms[0].1.as_view(), AtomView::Num(_)));
        assert!(!result.contains_symbol(vk_symbol!("z3")));
        assert!(!result.contains_symbol(vk_symbol!("Zeta")));
    }

    #[test]
    fn elementary_coefficients_stay_exact_only_in_backend_results() {
        let settings = settings();
        // A one-loop coefficient that an enclosing integration must cancel.
        let source = vk_parse!("(𝑖/(16*𝜋^2)*log(2)-1/3)*x+z3*y").unwrap();
        let result = materialize(source.as_view(), &settings, &HashMap::new(), None).unwrap();
        let coefficients = result
            .coefficient_list::<i32>(&[vk_parse!("x").unwrap(), vk_parse!("y").unwrap()])
            .into_iter()
            .collect::<HashMap<_, _>>();
        assert!(
            (&coefficients[&vk_parse!("x").unwrap()] - vk_parse!("𝑖/(16*𝜋^2)*log(2)-1/3").unwrap())
                .expand()
                .is_zero()
        );
        let is_float = |value: &Atom| {
            matches!(value.as_view(), AtomView::Num(number)
                if matches!(number.get_coeff_view(), CoefficientView::Float(..)))
        };
        assert!(is_float(&coefficients[&vk_parse!("y").unwrap()]));
        // A numerical evaluation request still evaluates every constant.
        let evaluated = Vakint::partial_numerical_evaluation(
            &settings,
            source.as_view(),
            &Default::default(),
            &Default::default(),
            None,
        )
        .unwrap();
        assert!(!evaluated.contains_symbol(Symbol::PI));
    }

    #[test]
    fn complete_coefficients_cancel_before_approximation() {
        let settings = settings();
        let source = vk_parse!("(10^80*Zeta(3)-10^80*z3+2)*x").unwrap();
        let result = materialize(source.as_view(), &settings, &HashMap::new(), None).unwrap();
        let terms = result.coefficient_list::<i32>(&[vk_parse!("x").unwrap()]);
        assert_eq!(terms.len(), 1);
        let value = terms[0]
            .1
            .evaluate_with_prec(&ahash::HashMap::<Atom, Complex<Float>>::default(), 128)
            .unwrap();
        assert_eq!(value.re, Float::with_val(128, 2));
        assert!(value.im.as_raw().is_zero());
    }

    #[test]
    fn public_partial_evaluation_distinguishes_exact_and_approximate_polynomial_zero() {
        let settings = settings();
        let evaluate = |expression: &str| {
            Vakint::partial_numerical_evaluation(
                &settings,
                vk_parse!(expression).unwrap().as_view(),
                &Default::default(),
                &Default::default(),
                None,
            )
        };
        assert!(
            evaluate("((z3+1)^2-Zeta(3)^2-2*Zeta(3)-1)*x")
                .unwrap()
                .is_zero()
        );
        // Equal central values do not assert an exact relation among these
        // three independently supplied finite estimates.
        let error = evaluate("((1.25`30+z3)^2-z3^2-1.5625`30-2.5`30*z3)*x").unwrap_err();
        assert!(matches!(error, VakintError::NumericalPrecision(_)));
        assert!(error.to_string().contains("uncertain"), "{error}");
    }

    #[test]
    fn composite_denominators_fractional_powers_and_temporary_name_collisions_are_preserved() {
        let settings = settings();
        let source = vk_parse!("z3/(1+x)+z3*y^(1/2)+z3*RustRedMaterializeSpectator(0)").unwrap();
        let result = materialize(source.as_view(), &settings, &HashMap::new(), None).unwrap();
        assert!(!result.contains_symbol(vk_symbol!("z3")));
        for factor in ["(1+x)^-1", "y^(1/2)", "RustRedMaterializeSpectator(0)"] {
            assert!(
                result
                    .pattern_match(&vk_parse!(factor).unwrap().to_pattern(), None, None)
                    .next()
                    .is_some(),
                "{factor}: {result}"
            );
        }
    }

    #[test]
    fn uncertain_zero_is_not_silently_exported() {
        let settings = settings();
        let source = vk_parse!("(a-b)*x").unwrap();
        let parameters = ["a", "b"]
            .map(|name| {
                (
                    Atom::var(vk_symbol!(name)),
                    Complex::new(Float::with_val(128, 1), Float::new(128)),
                )
            })
            .into_iter()
            .collect();
        assert!(matches!(
            materialize(source.as_view(), &settings, &parameters, None),
            Err(VakintError::NumericalPrecision(_))
        ));
        let cancelled = vk_parse!("(a-a)*x").unwrap();
        assert!(
            materialize(cancelled.as_view(), &settings, &parameters, None)
                .unwrap()
                .is_zero()
        );
    }

    #[test]
    fn uncertain_imaginary_zero_is_exported_as_zero_and_real_loss_still_fails() {
        let settings = settings();
        let parameters = |bits: u32| -> HashMap<Atom, Complex<Float>> {
            ["a", "b"]
                .map(|name| {
                    (
                        Atom::var(vk_symbol!(name)),
                        Complex::new(Float::with_val(bits, 1), Float::new(bits)),
                    )
                })
                .into_iter()
                .collect()
        };
        // The full-call boundary: an imaginary part consistent with zero and
        // negligible at the 40 requested digits (77-digit inputs) no longer
        // fails the export; the other factor keeps its exact value.
        let precise = parameters(256);
        let source = vk_parse!("𝑖*(a-b)*x+2*y").unwrap();
        let result = materialize(source.as_view(), &settings, &precise, None).unwrap();
        assert!(!result.contains_symbol(vk_symbol!("x")), "{result}");
        assert_eq!(result, vk_parse!("2*y").unwrap());
        // 38-digit inputs only resolve the same zero below the request: it is
        // not negligible and the export still fails.
        let error = materialize(source.as_view(), &settings, &parameters(128), None).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("imaginary component has no reliable")
                && error.to_string().contains("not negligible"),
            "{error}"
        );
        // An uncertain real zero in the same coefficient is still rejected.
        let source = vk_parse!("(1+𝑖)*(a-b)*x").unwrap();
        let error = materialize(source.as_view(), &settings, &precise, None).unwrap_err();
        assert!(
            error.to_string().contains("real component has no reliable"),
            "{error}"
        );
    }

    #[test]
    fn coefficients_materialize_identically_for_every_worker_count() {
        let source =
            vk_parse!("(z3+Zeta(3))*ep^-2*x+Zeta(5)*ep^-1*x+(1/3+z3)*y+7*x*y+𝑖*Zeta(3)^2*ep*x^2")
                .unwrap();
        let outcome = |n_cores| {
            let request = VakintSettings {
                n_cores,
                ..settings()
            };
            materialize(source.as_view(), &request, &HashMap::new(), None)
                .map(|value| value.to_canonical_string())
                .map_err(|error| error.to_string())
        };
        let sequential = outcome(1);
        assert!(sequential.is_ok(), "{sequential:?}");
        for n_cores in [2, 4, 8] {
            assert_eq!(outcome(n_cores), sequential);
        }
        // The first failing coefficient in collection order decides the
        // error, whatever the worker count.
        let parameters: HashMap<Atom, Complex<Float>> = ["a", "b"]
            .map(|name| {
                (
                    Atom::var(vk_symbol!(name)),
                    Complex::new(Float::with_val(128, 1), Float::new(128)),
                )
            })
            .into_iter()
            .collect();
        let failing = vk_parse!("(a-b)*x+(a-b)*y+z3*w").unwrap();
        let errors: Vec<_> = [1, 4]
            .into_iter()
            .map(|n_cores| {
                let request = VakintSettings {
                    n_cores,
                    ..settings()
                };
                materialize(failing.as_view(), &request, &parameters, None)
                    .unwrap_err()
                    .to_string()
            })
            .collect();
        assert_eq!(errors[0], errors[1]);
    }

    #[test]
    fn unbound_master_references_are_not_treated_as_spectators() {
        let settings = settings();
        let source = vk_parse!("x*RustRedMaster(family,1)").unwrap();
        assert!(materialize(source.as_view(), &settings, &HashMap::new(), None).is_err());
    }
}
