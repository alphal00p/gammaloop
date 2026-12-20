//! Caller progress reports of the reduction code. This crate ships no
//! progress display, so no receiver can exist: every `Option<&CallerProgress>`
//! is `None`, and every report below is statically unreachable.

use rustred::solver::CandidateRoutedApplicationObserver;
use symbolica::atom::AtomView;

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

    pub(crate) fn phase(&self, _name: &str, _total: usize, _unit: &str) -> PhaseProgress {
        match *self {}
    }
}

/// One counted phase of a [`CallerProgress`] (uninhabited like it).
#[derive(Debug)]
pub(crate) enum PhaseProgress {}

impl PhaseProgress {
    pub(crate) fn completed(&mut self, _done: usize) {
        match *self {}
    }

    pub(crate) fn completed_expression(
        &mut self,
        _done: usize,
        _expression: AtomView<'_>,
        _observation: Option<&mut CandidateRoutedApplicationObserver<'_>>,
    ) {
        match *self {}
    }
}
