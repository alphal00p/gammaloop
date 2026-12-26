//! The native run control of the runner.
//!
//! The primitives: [`dir`], the run directory (one handle, files created once, line files, reads with
//! four outcomes, the run lock), and [`record`], the envelope of every control record.

pub mod dir;
pub mod record;

#[cfg(test)]
pub(crate) mod fault;
#[cfg(test)]
mod tests;
