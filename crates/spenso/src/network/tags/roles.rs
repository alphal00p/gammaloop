//! Names of the surroundings that tensor notation gives to the expressions it contains.
//!
//! [`structured_print`](super::structured::structured_print) and
//! [`tensor_print`](super::tensor_print) tag the operands of each notation with one of
//! these names, as a [`PrintRole::Custom`](symbolica::printer::PrintRole::Custom). The
//! print callback of any symbol below it can then ask where it is shown, with
//! [`PrintContext::has_role`](symbolica::printer::PrintContext::has_role) for any
//! enclosing notation, or
//! [`PrintContext::custom_role`](symbolica::printer::PrintContext::custom_role) for the
//! nearest one. Names nest: a factor of a chain inside a trace has both. They describe
//! notation, so they are absent where the ordinary call is printed instead, for example
//! in plain text without Spenso presentation settings.
//!
//! # Examples
//!
//! ```
//! use spenso::euc;
//! use spenso::network::tags::{SPENSO_TAG, roles};
//! use spenso::shadowing::CYCLIC;
//! use symbolica::prelude::*;
//!
//! // Drop the hat of an operator where the trace already marks it as one.
//! let operator = symbol!("roles_doc::M", print = |_, ctx| {
//!     let name = PrintFragment::text("M");
//!     Some(if ctx.has_role(roles::TRACE) { name } else { name.hat() })
//! });
//! let operator = Atom::var(operator);
//! let trace = function!(SPENSO_TAG.trace, euc!(4), function!(*CYCLIC, &operator));
//! assert_eq!(operator.render().typst().to_string(), "hat(M)");
//! assert!(trace.render().typst().to_string().ends_with("(M)"));
//! ```

/// The factors in the parentheses of a trace.
pub const TRACE: &str = "spenso::trace";
/// The factors between the endpoints of a chain.
pub const CHAIN: &str = "spenso::chain";
/// The vectors of a dot product. A vector that owns its display also has this role, in
/// the ordinary call that replaces the compact notation.
pub const DOT: &str = "spenso::dot";
/// The vector under the slash of a gamma matrix.
pub const SLASH: &str = "spenso::slash";
/// The vectors or other endpoints that a bra or ket encloses.
pub const BRAKET: &str = "spenso::braket";
