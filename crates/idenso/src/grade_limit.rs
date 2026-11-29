//! A scoped tag-degree ceiling for the slot-contraction frontier.
//!
//! A caller whose input carries scalar tags with non-negative powers only, and
//! which afterwards drops every monomial with a tag power above that tag's
//! ceiling (vakint `closure/expanded.rs`), may install the ceilings here. The
//! frontier then removes, as soon as they appear, the coefficient monomials of
//! a state whose power of a tag is already above its ceiling: no later factor
//! lowers a tag power, so every output term such a monomial feeds is dropped
//! by the caller anyway. A tag hidden inside an opaque variable is not seen
//! (less is dropped, never more), and a contraction on another thread sees no
//! ceiling at all.

use std::cell::RefCell;

use symbolica::atom::{Atom, Symbol};

thread_local! {
    static LIMITS: RefCell<Option<Vec<(Atom, u32)>>> = const { RefCell::new(None) };
}

/// Restores the previous ceilings on drop.
pub struct Guard(Option<Vec<(Atom, u32)>>);

impl Drop for Guard {
    fn drop(&mut self) {
        let previous = self.0.take();
        LIMITS.with(|l| *l.borrow_mut() = previous);
    }
}

/// Install `limits` (tag, ceiling) for the contractions of this thread until
/// the guard drops. An empty list installs no ceiling.
#[must_use = "the ceilings hold only while the guard lives"]
pub fn install(limits: &[(Symbol, u32)]) -> Guard {
    let new =
        (!limits.is_empty()).then(|| limits.iter().map(|(s, c)| (Atom::var(*s), *c)).collect());
    Guard(LIMITS.with(|l| std::mem::replace(&mut *l.borrow_mut(), new)))
}

pub(crate) fn current() -> Option<Vec<(Atom, u32)>> {
    LIMITS.with(|l| l.borrow().clone())
}
