//! The fault plan of the unit tests (this module exists only under `cfg(test)`).
//!
//! `run::dir` calls [`hook`] before each system call that reads or changes the disk (mkdirat, openat, write,
//! fsync, fdatasync, renameat2, read, flock, syncfs) with the call's name and the file name; so does
//! `fsutil::append_line` before its write. The plan of the calling thread says: at the n-th matching call, this
//! errno, or SIGKILL, or (for a write) only half of it or nothing; or run a closure first (another writer).

use std::cell::RefCell;
use std::io;

/// What a step does to its call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Do {
    /// The call fails with this errno and is not made.
    Errno(i32),
    /// The process is killed before the call.
    Kill,
    /// A write writes only the first half of its bytes.
    Half,
    /// A write writes only the first half of its bytes, then the process is killed.
    HalfKill,
    /// A write writes nothing (the call is made with no bytes).
    Nothing,
    /// A write writes all its bytes but the last.
    AllButLast,
}

/// What the hook asks of a write.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Cut {
    Whole,
    Half,
    HalfKill,
    Nothing,
    AllButLast,
}

/// The part of `buf` a write makes under `cut`.
pub(crate) fn cut(cut: Cut, buf: &[u8]) -> &[u8] {
    match cut {
        Cut::Whole => buf,
        Cut::Half | Cut::HalfKill => &buf[..buf.len() / 2],
        Cut::Nothing => &buf[..0],
        Cut::AllButLast => &buf[..buf.len().saturating_sub(1)],
    }
}

/// At the `nth` call of `call` (on the file `name`, or on any), `act`, or `run` and then the call as it is.
pub(crate) struct Step {
    call: &'static str,
    name: Option<&'static str>,
    nth: u32,
    act: Option<Do>,
    run: Option<Box<dyn FnOnce()>>,
    seen: u32,
}

/// A step on any file.
pub(crate) fn at(call: &'static str, nth: u32, act: Do) -> Step {
    Step {
        call,
        name: None,
        nth,
        act: Some(act),
        run: None,
        seen: 0,
    }
}

/// A step on the file `name` only.
pub(crate) fn at_name(call: &'static str, name: &'static str, nth: u32, act: Do) -> Step {
    Step {
        call,
        name: Some(name),
        nth,
        act: Some(act),
        run: None,
        seen: 0,
    }
}

/// A step that runs `run` before the `nth` call of `call`, which then goes on as it is (the closure's own calls
/// pass the hook and count too).
pub(crate) fn at_run(call: &'static str, nth: u32, run: Box<dyn FnOnce()>) -> Step {
    Step {
        call,
        name: None,
        nth,
        act: None,
        run: Some(run),
        seen: 0,
    }
}

thread_local! {
    static PLAN: RefCell<Vec<Step>> = const { RefCell::new(Vec::new()) };
}

/// Arms the plan of this thread (its counts start now); an empty plan disarms it.
pub(crate) fn plan(steps: Vec<Step>) {
    PLAN.with(|p| *p.borrow_mut() = steps);
}

/// The hook of `run::dir`.
pub(crate) fn hook(call: &'static str, name: &str) -> io::Result<Cut> {
    let (act, run) = PLAN.with(|p| {
        let mut fired = None;
        for s in p.borrow_mut().iter_mut() {
            if s.call == call && s.name.is_none_or(|n| n == name) {
                s.seen += 1;
                if s.seen == s.nth && fired.is_none() {
                    fired = Some((s.act, s.run.take()));
                }
            }
        }
        fired.unwrap_or((None, None))
    });
    // outside the plan's borrow: the closure's own calls pass this hook too
    if let Some(run) = run {
        run();
    }
    match act {
        None => Ok(Cut::Whole),
        Some(Do::Errno(e)) => Err(io::Error::from_raw_os_error(e)),
        Some(Do::Kill) => {
            // SAFETY: kills this process.
            unsafe { libc::kill(libc::getpid(), libc::SIGKILL) };
            unreachable!("killed")
        }
        Some(Do::Half) => Ok(Cut::Half),
        Some(Do::HalfKill) => Ok(Cut::HalfKill),
        Some(Do::Nothing) => Ok(Cut::Nothing),
        Some(Do::AllButLast) => Ok(Cut::AllButLast),
    }
}
