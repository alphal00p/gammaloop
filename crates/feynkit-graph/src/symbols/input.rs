use crate::symbols;
use feynkit_kinematics::symbols as kinematics_symbols;
use feynkit_model::Model;
use idenso::color::CS;
use idenso::dirac::AGS;
use idenso::epsilon::EPSILON_SYMBOL;
use idenso::representations::{Bispinor, ColorAdjoint, ColorFundamental, SpinFundamental};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::dimension::DIMENSION_SYMBOLS;
use spenso::structure::representation::{Euclidean, LibraryRep, Lorentz, Minkowski};
use std::collections::HashMap;
use std::sync::LazyLock;
use symbolica::atom::{Atom, Symbol};
use symbolica::parser::{ParseSettings, Token};
use symbolica::state::{State, Workspace};
use symbolica::with_default_namespace;
use thiserror::Error;

/// Parse failure returned by [`parse_expression`] and [`parse_expression_in_scope`].
///
/// ```
/// use feynkit_graph::symbols;
/// let error = symbols::parse_expression("Q(", "example", None).unwrap_err();
/// assert!(!error.to_string().is_empty());
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{0}")]
pub struct ExpressionParseError(String);

static HEADS: LazyLock<HashMap<String, Symbol>> = LazyLock::new(|| {
    [
        kinematics_symbols::momentum(),
        symbols::spatial_momentum(),
        kinematics_symbols::external_momentum(),
        kinematics_symbols::loop_momentum(),
        symbols::denominator(),
        symbols::edge_index(),
        symbols::vertex_index(),
        symbols::hedge_index(),
        symbols::u(),
        symbols::ubar(),
        symbols::v(),
        symbols::vbar(),
        symbols::epsilon(),
        symbols::epsilonbar(),
        ETS.metric,
        SPENSO_TAG.dot,
        SPENSO_TAG.chain,
        SPENSO_TAG.trace,
        ETS.flat,
        ETS.delta,
        AIND_SYMBOLS.aind,
        AIND_SYMBOLS.uind,
        AIND_SYMBOLS.dind,
        AIND_SYMBOLS.selfdualind,
        AIND_SYMBOLS.openind,
        AIND_SYMBOLS.scope,
        AIND_SYMBOLS.cind,
        AIND_SYMBOLS.find,
        DIMENSION_SYMBOLS.slice,
        LibraryRep::from(Minkowski {}).symbol(),
        LibraryRep::from(Lorentz {}).symbol(),
        LibraryRep::from(Euclidean {}).symbol(),
        LibraryRep::from(Bispinor {}).symbol(),
        LibraryRep::from(SpinFundamental {}).symbol(),
        LibraryRep::from(ColorFundamental {}).symbol(),
        LibraryRep::from(ColorAdjoint {}).symbol(),
        AGS.gamma,
        AGS.gammaconj,
        AGS.gammaadj,
        AGS.gamma0,
        AGS.gamma5,
        AGS.projp,
        AGS.projm,
        AGS.charge_conjugation,
        AGS.sigma,
        *EPSILON_SYMBOL,
        CS.t,
        CS.f,
        CS.d,
        CS.gram,
        CS.cas,
        CS.idx,
    ]
    .into_iter()
    .map(|head| (head.get_stripped_name().to_owned(), head))
    .collect()
});

/// Whether a call's arguments cannot contain bare Spenso `in`/`out` chain markers.
fn leaves_chain_body(head: &str) -> bool {
    [
        kinematics_symbols::momentum(),
        symbols::spatial_momentum(),
        kinematics_symbols::external_momentum(),
        kinematics_symbols::loop_momentum(),
        symbols::edge_index(),
        symbols::vertex_index(),
        symbols::hedge_index(),
        AIND_SYMBOLS.cind,
        AIND_SYMBOLS.find,
        AIND_SYMBOLS.openind,
        AIND_SYMBOLS.scope,
        LibraryRep::from(Minkowski {}).symbol(),
        LibraryRep::from(Lorentz {}).symbol(),
        LibraryRep::from(Euclidean {}).symbol(),
        LibraryRep::from(Bispinor {}).symbol(),
        LibraryRep::from(SpinFundamental {}).symbol(),
        LibraryRep::from(ColorFundamental {}).symbol(),
        LibraryRep::from(ColorAdjoint {}).symbol(),
    ]
    .iter()
    .any(|symbol| symbol.get_name() == head)
}

/// Parse graph input using canonical graph and tensor heads in function position.
/// Bare scalars can name parameters, couplings and the regulator of the supplied model,
/// or the standard constants `dim`, `dim_hat` and `Nc`. Inside `chain` and `trace` bodies, bare `in`
/// and `out` resolve to Spenso's chain placeholders unless shadowed by `local_scalars`.
/// Qualified names, Symbolica built-ins (including one-argument Euler `gamma(z)`), and
/// the caller's namespace for unknown symbols retain their ordinary Symbolica
/// meanings. GammaLoop DOT retains its native spatial `dot` head in the
/// `gammalooprs` namespace.
///
/// ```
/// use feynkit_graph::symbols;
/// use feynkit_model::Model;
/// use symbolica::parse;
/// let weight = symbols::parse_expression("lam*Q(0,cind(0))", "example", Some(&Model::phi4()))?;
/// assert_eq!(weight, parse!("UFO::lam*gammalooprs::Q(0,spenso::cind(0))"));
/// # Ok::<(), symbols::ExpressionParseError>(())
/// ```
///
/// # Errors
/// Returns the Symbolica parse error for invalid input.
pub fn parse_expression(
    expression: &str,
    default_namespace: &str,
    model: Option<&Model>,
) -> Result<Atom, ExpressionParseError> {
    parse_expression_in_scope(expression, default_namespace, model, &[])
}

/// Parse graph input like [`parse_expression`], keeping bare scalar names listed
/// in `local_scalars` in `default_namespace` instead of resolving them as names of
/// the model (parameters, couplings and the regulator), built-in scalar constants,
/// or chain placeholders.
///
/// ```
/// use feynkit_graph::symbols;
/// use feynkit_model::Model;
/// use symbolica::parse;
/// let expr = symbols::parse_expression_in_scope(
///     "lam + UFO::lam",
///     "gammalooprs",
///     Some(&Model::phi4()),
///     &["lam"],
/// )?;
/// assert_eq!(expr, parse!("gammalooprs::lam + UFO::lam"));
/// # Ok::<(), symbols::ExpressionParseError>(())
/// ```
///
/// # Errors
/// Returns the Symbolica parse error for invalid input.
pub fn parse_expression_in_scope(
    expression: &str,
    default_namespace: &str,
    model: Option<&Model>,
    local_scalars: &[&str],
) -> Result<Atom, ExpressionParseError> {
    // Resolve tokens before normalization. The same spelling may denote a
    // scalar and a tensor head in one expression, for example g*g(i,j).
    let mut token =
        Token::parse(expression, ParseSettings::default()).map_err(ExpressionParseError)?;
    let mut pending = vec![(&mut token, false)];
    while let Some((node, in_chain)) = pending.pop() {
        match node {
            Token::Fn(_, _, call) => {
                if let Some((head, args)) = call.split_first_mut() {
                    let mut chain_body_start = None;
                    let mut child_in_chain = in_chain;
                    if let Token::ID(name) = head {
                        if let Some(&qualified) = HEADS.get(name.as_str())
                            && (!State::is_builtin(name.as_str())
                                || (qualified == AGS.gamma && args.len() != 1))
                            && !(qualified == SPENSO_TAG.dot && default_namespace == "gammalooprs")
                        {
                            *name = qualified.get_name().into();
                        }
                        if name.as_str() == SPENSO_TAG.chain.get_name() {
                            chain_body_start = Some(2);
                        } else if name.as_str() == SPENSO_TAG.trace.get_name() {
                            chain_body_start = Some(1);
                        } else if in_chain && leaves_chain_body(name.as_str()) {
                            child_in_chain = false;
                        }
                    }
                    for (position, arg) in args.iter_mut().enumerate() {
                        let arg_in_chain = match chain_body_start {
                            Some(start) => position >= start,
                            None => child_in_chain,
                        };
                        pending.push((arg, arg_in_chain));
                    }
                }
            }
            Token::Op(_, _, _, operands) => {
                for operand in operands {
                    pending.push((operand, in_chain));
                }
            }
            Token::ID(name)
                if !name.contains("::")
                    && !State::is_builtin(name.as_str())
                    && !local_scalars.contains(&name.as_str()) =>
            {
                if in_chain && name.as_str() == SPENSO_TAG.chain_in.get_stripped_name() {
                    *name = SPENSO_TAG.chain_in.get_name().into();
                } else if in_chain && name.as_str() == SPENSO_TAG.chain_out.get_stripped_name() {
                    *name = SPENSO_TAG.chain_out.get_name().into();
                } else if let Some(parameter) = model.and_then(|model| model.scalar_symbol(name)) {
                    *name = parameter.get_name().into();
                } else if name.as_str() == symbols::dimension().get_stripped_name() {
                    *name = symbols::dimension().get_name().into();
                } else if name.as_str() == symbols::hat_dimension().get_stripped_name() {
                    *name = symbols::hat_dimension().get_name().into();
                } else if name.as_str() == CS.nc.get_stripped_name() {
                    *name = CS.nc.get_name().into();
                }
            }
            Token::ParsedMul(_) => {
                unreachable!("Token::parse without atom info never emits ParsedMul")
            }
            Token::ID(_)
            | Token::Number(..)
            | Token::SpecialNumber(_)
            | Token::RationalPolynomial(_)
            | Token::Start
            | Token::OpenParenthesis
            | Token::CloseParenthesis
            | Token::CloseBracket
            | Token::EOF => {}
        }
    }
    let namespace = with_default_namespace!(expression, default_namespace.to_owned());
    Workspace::get_local()
        .with(|ws| token.to_atom(&namespace, &mut Default::default(), ws))
        .map_err(ExpressionParseError)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::NumeratorInterface;
    use symbolica::atom::AtomCore;

    #[test]
    fn resolves_names_by_role_and_preserves_qualified_symbols() {
        let source = "g*g(mink(dim,1),mink(dim,2))+custom::g(dim)+cos(g)+dot(K(0),P(0))";
        let reference = "g*spenso::g(spenso::mink(gammalooprs::dim,1),spenso::mink(gammalooprs::dim,2))+custom::g(gammalooprs::dim)+cos(g)+spenso::dot(gammalooprs::K(0),gammalooprs::P(0))";
        let expected = Atom::parse(reference, "local", ParseSettings::default()).unwrap();
        let parsed = parse_expression(source, "local", None).unwrap();
        assert_eq!(parsed, expected);
        let hatted = symbols::lorentz_spaces()
            .hat_rep()
            .to_symbolic([Atom::num(1)]);
        assert_eq!(
            parse_expression("mink(slice(dim,4,dim_hat),1)", "local", None).unwrap(),
            hatted
        );
        assert_eq!(
            parse_expression("Q3(0,cind(1))", "local", None).unwrap(),
            kinematics_symbols::momentum().call((0, AIND_SYMBOLS.cind.call(1)))
        );
        assert_eq!(
            parse_expression("dot(Q(0),Q(1))", "gammalooprs", None).unwrap(),
            Atom::parse(
                "gammalooprs::dot(Q(0),Q(1))",
                "gammalooprs",
                ParseSettings::default()
            )
            .unwrap()
        );
        assert_eq!(
            parse_expression(&parsed.to_canonical_string(), "other", None).unwrap(),
            expected
        );
        let shadowed = parse_expression_in_scope(
            "lam + dim + Nc + UFO::lam",
            "gammalooprs",
            Some(&Model::phi4()),
            &["lam", "dim", "Nc"],
        )
        .unwrap();
        assert_eq!(
            shadowed,
            Atom::parse(
                "gammalooprs::lam + gammalooprs::dim + gammalooprs::Nc + UFO::lam",
                "gammalooprs",
                ParseSettings::default()
            )
            .unwrap()
        );
    }

    #[test]
    fn resolves_three_arg_dirac_gamma_and_keeps_one_arg_euler_gamma() {
        let dirac = parse_expression(
            "gamma(bis(4,sink(1)),bis(4,source(1)),Q(eid,mink(4)))",
            "gammalooprs",
            None,
        )
        .unwrap();
        assert_eq!(
            dirac,
            Atom::parse(
                "spenso::gamma(spenso::bis(4,sink(1)),spenso::bis(4,source(1)),Q(eid,spenso::mink(4)))",
                "gammalooprs",
                ParseSettings::default(),
            )
            .unwrap()
        );
        let euler = parse_expression("gamma(1/2)", "gammalooprs", None).unwrap();
        assert_eq!(
            euler,
            Atom::parse("gamma(1/2)", "gammalooprs", ParseSettings::default()).unwrap()
        );
    }

    #[test]
    fn resolves_chain_and_trace_placeholders_and_admits_native_idenso_shorthands() {
        let chain = parse_expression(
            "chain(bis(4,i),bis(4,j),gamma(in,out,Q(0,mink(4))),gamma(in,out,P(1,mink(4))))",
            "gammalooprs",
            None,
        )
        .unwrap();
        assert_eq!(
            chain,
            Atom::parse(
                "spenso::chain(spenso::bis(4,i),spenso::bis(4,j),spenso::gamma(spenso::in,spenso::out,Q(0,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,P(1,spenso::mink(4))))",
                "gammalooprs",
                ParseSettings::default(),
            )
            .unwrap()
        );
        let trace = parse_expression(
            "trace(bis(4),gamma(in,out,Q(0,mink(4))),gamma(in,out,P(1,mink(4))))",
            "gammalooprs",
            None,
        )
        .unwrap();
        assert_eq!(
            trace,
            Atom::parse(
                "spenso::trace(spenso::bis(4),spenso::gamma(spenso::in,spenso::out,Q(0,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,P(1,spenso::mink(4))))",
                "gammalooprs",
                ParseSettings::default(),
            )
            .unwrap()
        );
        // Outside chain/trace bodies (and inside chain endpoints or shadowed locals), `in`/`out` stay local.
        assert_eq!(
            parse_expression("in + out", "gammalooprs", None).unwrap(),
            Atom::parse("in + out", "gammalooprs", ParseSettings::default()).unwrap()
        );
        assert_eq!(
            parse_expression(
                "chain(bis(4,in),bis(4,out),gamma(in,out,Q(in,mink(4))))",
                "gammalooprs",
                None,
            )
            .unwrap(),
            Atom::parse(
                "spenso::chain(spenso::bis(4,in),spenso::bis(4,out),spenso::gamma(spenso::in,spenso::out,Q(in,spenso::mink(4))))",
                "gammalooprs",
                ParseSettings::default(),
            )
            .unwrap()
        );
        assert_eq!(
            parse_expression_in_scope(
                "trace(bis(4),in*gamma(spenso::in,out,Q(0,mink(4))))",
                "gammalooprs",
                None,
                &["in"],
            )
            .unwrap(),
            Atom::parse(
                "spenso::trace(spenso::bis(4),in*spenso::gamma(spenso::in,spenso::out,Q(0,spenso::mink(4))))",
                "gammalooprs",
                ParseSettings::default(),
            )
            .unwrap()
        );

        // Idenso natively admits slashed vectors, linear combinations, scalar dots, chains, and traces.
        for expr in [
            "𝑖*gamma(bis(4,i),bis(4,j),Q(0,mink(4)))",
            "gamma(bis(4,i),bis(4,j),2*Q(0,mink(4))-P(1,mink(4)))",
            "g(Q(0,mink(4)),P(1,mink(4)))",
            "spenso::dot(Q(0,mink(4)),P(1,mink(4)))",
            "chain(bis(4,i),bis(4,j),gamma(in,out,Q(0,mink(4))),gamma(in,out,P(1,mink(4))))",
            "trace(bis(4),gamma(in,out,Q(0,mink(4))),gamma(in,out,P(1,mink(4))))",
        ] {
            let parsed = parse_expression(expr, "gammalooprs", None).unwrap();
            NumeratorInterface::admit(parsed, None)
                .unwrap_or_else(|error| panic!("Idenso must admit `{expr}`: {error}"));
        }
    }

    #[test]
    fn reserved_head_inventory_matches_documented_names() {
        let mut actual = HEADS.keys().map(String::as_str).collect::<Vec<_>>();
        actual.sort_unstable();
        let mut expected = vec![
            "K",
            "P",
            "Q",
            "Q3",
            "aind",
            "bis",
            "cas",
            "chain",
            "charge_conjugation",
            "cind",
            "coad",
            "cof",
            "d",
            "denom",
            "dind",
            "dot",
            "edge",
            "epsilon",
            "euc",
            "f",
            "find",
            "g",
            "gamma",
            "gamma0",
            "gamma5",
            "gammaadj",
            "gammaconj",
            "gram",
            "hedge",
            "idx",
            "index_scope",
            "lor",
            "mink",
            "open_index",
            "projm",
            "projp",
            "sigma",
            "sind",
            "slice",
            "spf",
            "t",
            "trace",
            "u",
            "ubar",
            "uind",
            "v",
            "vbar",
            "vertex",
            "δ",
            "ϵ",
            "ϵbar",
            "♭",
        ];
        expected.sort_unstable();
        assert_eq!(actual, expected);
    }
}
