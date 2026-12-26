//! Symbolic ultraviolet counterterm extraction with the BMHV evanescent tag.
//!
//! This crate is the dedicated counterterm-extraction path of the BMHV /
//! Slavnov–Taylor renormalisation recipe (the report's 02_method,
//! sec:m-K and sec:m-algorithm; 03_setup, eq:uv-expansion to eq:extraction).
//! From a diagram (generated with split Lorentz spaces from a version-2 model,
//! or with a supplied numerator) and a forest element, a
//! [`CountertermExtractor`] computes the Taylor operator with an auxiliary
//! mass, the BMHV Dirac algebra of Idenso, the `d`-dimensional tensor
//! reduction through the embedding tensors, the vacuum integrals in closed form
//! exact in `eps`, and the Laurent series in `eps` with the tag `eta` kept. The
//! result is a [`CountertermLaurent`] with open ports and the pole operators
//! `K`, `K_f`, `K_eta`.
//!
//! The interfaces are those of an order-`l` calculation
//! ([`CountertermRequest`]: total loop order, forest element, inserted
//! counterterm vertices with Laurent couplings, depth in `eps`); loop order one
//! is implemented and everything else returns
//! [`ExtractionError::NotImplemented`].
//!
//! # Conventions
//!
//! - `d = 4 - 2 eps`, `dh = d - 4 = -2 eta` for closed hatted cycles only
//!   (report sec:m-K); the key index `r` is the total power of `eta` in a term
//!   (closed hatted cycles plus the power of `eta` of a coupling that holds it);
//!   representation dimensions are never rewritten.
//! - Results are in units of `(i/(16 pi^2))^L`, MS-bar measure
//!   `mu^(2 eps) int d^d k / (2 pi)^d` with `mu^2 -> mu^2 e^gamma_E / (4 pi)`.
//! - The value of a graph is FeynKit's: overall factor (symmetry factor and
//!   Grassmann sign) times the numerator (vertex and propagator numerators as
//!   generated) over the denominators `q^2 - m^2`.
//! - Idenso's Levi-Civita tensor is `-i` times the report's; nothing is
//!   converted here.
//!
//! # Examples
//!
//! ```
//! use feynkit_counterterm::{CountertermExtractor, CountertermRequest, LaurentKey};
//! use idenso::dirac::BmhvSpaces;
//! use symbolica::symbol;
//!
//! let spaces = BmhvSpaces::new(symbol!("crate_doc::d"), symbol!("crate_doc::dh"))?;
//! let extractor = CountertermExtractor::new(spaces, symbol!("crate_doc::eps"), symbol!("crate_doc::eta"));
//! let request = CountertermRequest::one_loop();
//! assert_eq!(request.max_eps_power(1), 0);
//! # let _ = (extractor, LaurentKey { tag: 0, eps: -1 });
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! A complete calculation on a generated diagram is the integration test
//! `tests/toy_subgraph.rs`.

#![forbid(unsafe_code)]

mod error;
mod extraction;
mod laurent;
mod request;
mod symbols;
mod vacuum;

pub use error::{ExtractionError, Unimplemented};
pub use extraction::CountertermExtractor;
pub use laurent::{CountertermLaurent, LaurentKey};
pub use request::{CountertermInsertion, CountertermRequest, OverallFactor};
pub use symbols::{CountertermSymbols, SYMBOLS};
pub use vacuum::VacuumIntegral;
