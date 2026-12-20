//! Caller progress reports of the reduction code. This crate ships no
//! progress display, so no receiver can exist: every `Option<&CallerProgress>`
//! is `None`, and every report below is statically unreachable.

/// The progress receiver of one evaluation call (uninhabited: no display).
#[derive(Debug)]
pub(crate) enum CallerProgress {}

impl CallerProgress {
    pub(crate) fn configure(&self, _settings: &crate::VakintSettings) {
        match *self {}
    }

    pub(crate) fn cohorts(&self, _done: usize, _total: usize) {
        match *self {}
    }

    pub(crate) fn ordered_batch(&self, _done: usize, _total: usize, _label: &str) {
        match *self {}
    }
}
