//! The ONE option parser of the subcommands of `feynkit-group-graphs` (every option a subcommand
//! accepts is HONOURED or REFUSED; an accepted and ignored option is a defect).
//!
//! A subcommand DECLARES its flags (no value) and its keys (`--key value`, a key may repeat when the
//! subcommand reads it with [`Args::many`]). Then:
//!
//! 1. any other `--name` is refused BY NAME before any work ([`Args::parse`]), so that `--max-vertices
//!    2` or `--coupling-orders TAD=0` given to a subcommand that has no such option exits non-zero and
//!    names the option;
//! 2. a read of a key or flag the subcommand did not declare is an error (the declaration and the
//!    reads cannot drift apart unnoticed);
//! 3. after the subcommand has run, a key or flag that was GIVEN and never READ is refused by name
//!    ([`unread_options`], called by the binary's `run` on success): a declared option that a code path
//!    leaves unread is still an ignored option.
//!
//! The read record is process-global (a `Mutex`), written by the one [`Args`] of the process.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;

/// What was given and what was read, for [`unread_options`].
#[derive(Default)]
struct Tracker {
    given: BTreeSet<String>,
    read: BTreeSet<String>,
}

static TRACKER: Mutex<Option<Tracker>> = Mutex::new(None);

fn mark_read(name: &str) {
    if let Ok(mut t) = TRACKER.lock()
        && let Some(t) = t.as_mut()
    {
        t.read.insert(name.to_owned());
    }
}

/// The options given to the last [`Args::parse`] of this process and never read, as `--name`
/// (sorted). Empty when no parse happened.
pub fn unread_options() -> Vec<String> {
    let Ok(t) = TRACKER.lock() else {
        return vec!["(the option record is poisoned)".to_owned()];
    };
    match t.as_ref() {
        None => Vec::new(),
        Some(t) => t
            .given
            .difference(&t.read)
            .map(|n| format!("--{n}"))
            .collect(),
    }
}

/// The parsed options of one subcommand (see the module documentation).
#[derive(Debug)]
pub struct Args {
    values: BTreeMap<String, Vec<String>>,
    flags: BTreeSet<String>,
    declared_flags: BTreeSet<String>,
    declared_keys: BTreeSet<String>,
}

impl Args {
    /// Parses `args` against the declared `flags` and `keys`.
    ///
    /// # Errors
    ///
    /// An argument that is not `--name`, a key without its value, a name declared both ways, and
    /// every `--name` that is neither a declared flag nor a declared key (refused by name, with the
    /// subcommand's options listed).
    pub fn parse(args: &[String], flags: &[&str], keys: &[&str]) -> Result<Self, String> {
        let declared_flags: BTreeSet<String> = flags.iter().map(|s| (*s).to_owned()).collect();
        let declared_keys: BTreeSet<String> = keys.iter().map(|s| (*s).to_owned()).collect();
        if let Some(both) = declared_flags.intersection(&declared_keys).next() {
            return Err(format!(
                "--{both} is declared both as a flag and as a key (a defect of the subcommand)"
            ));
        }
        let listing = || {
            let mut all: Vec<String> = declared_keys
                .iter()
                .map(|k| format!("--{k} VALUE"))
                .chain(declared_flags.iter().map(|f| format!("--{f}")))
                .collect();
            all.sort();
            if all.is_empty() {
                "none".to_owned()
            } else {
                all.join(", ")
            }
        };
        let mut values: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut set = BTreeSet::new();
        let mut i = 0;
        while i < args.len() {
            let k = args[i]
                .strip_prefix("--")
                .ok_or_else(|| format!("unexpected argument {:?}", args[i]))?;
            if declared_flags.contains(k) {
                set.insert(k.to_owned());
                i += 1;
                continue;
            }
            if !declared_keys.contains(k) {
                return Err(format!(
                    "option --{k} is not an option of this subcommand: REFUSED (it would be accepted and ignored); its options: {}",
                    listing()
                ));
            }
            let v = args
                .get(i + 1)
                .ok_or_else(|| format!("--{k} needs a value"))?;
            values.entry(k.to_owned()).or_default().push(v.clone());
            i += 2;
        }
        let given: BTreeSet<String> = values.keys().cloned().chain(set.iter().cloned()).collect();
        if let Ok(mut t) = TRACKER.lock() {
            *t = Some(Tracker {
                given,
                read: BTreeSet::new(),
            });
        }
        Ok(Self {
            values,
            flags: set,
            declared_flags,
            declared_keys,
        })
    }

    fn check_key(&self, k: &str) -> Result<(), String> {
        if self.declared_keys.contains(k) {
            mark_read(k);
            Ok(())
        } else {
            Err(format!(
                "the subcommand reads --{k}, which it does not declare (a defect of the subcommand)"
            ))
        }
    }

    /// The one value of the required key `k`.
    ///
    /// # Errors
    ///
    /// Missing, given more than once, or not declared.
    pub fn one(&self, k: &str) -> Result<&str, String> {
        self.check_key(k)?;
        match self.values.get(k).map(Vec::as_slice) {
            Some([v]) => Ok(v),
            Some(_) => Err(format!("--{k} given more than once")),
            None => Err(format!("--{k} is required")),
        }
    }

    /// The value of the optional key `k` (`None` when absent).
    ///
    /// # Errors
    ///
    /// Given more than once, or not declared.
    pub fn opt(&self, k: &str) -> Result<Option<&str>, String> {
        self.check_key(k)?;
        match self.values.get(k).map(Vec::as_slice) {
            None => Ok(None),
            Some([v]) => Ok(Some(v)),
            Some(_) => Err(format!("--{k} given more than once")),
        }
    }

    /// Every value of the repeatable key `k`.
    ///
    /// # Errors
    ///
    /// Not declared.
    pub fn many(&self, k: &str) -> Result<Vec<String>, String> {
        self.check_key(k)?;
        Ok(self.values.get(k).cloned().unwrap_or_default())
    }

    /// Whether the flag `f` was given.
    ///
    /// # Errors
    ///
    /// Not declared.
    pub fn flag(&self, f: &str) -> Result<bool, String> {
        if !self.declared_flags.contains(f) {
            return Err(format!(
                "the subcommand reads the flag --{f}, which it does not declare (a defect of the subcommand)"
            ));
        }
        mark_read(f);
        Ok(self.flags.contains(f))
    }

    /// Whether the key or flag `name` was given (no read is recorded: a subcommand asks this only to DECIDE which
    /// options it reads, [`Args::reads`]).
    #[must_use]
    pub fn given(&self, name: &str) -> bool {
        self.values.contains_key(name) || self.flags.contains(name)
    }

    /// RULE 1 of the order of a command, in ONE place: before any file is opened or written, the subcommand states the
    /// options THIS invocation reads (`reads`, decided from the options' presence and plain values only); every option
    /// GIVEN and not among them is refused here, by name, so that nothing is opened and nothing written.
    /// [`unread_options`] stays as the assertion after the run.
    ///
    /// # Errors
    ///
    /// A given option outside `reads` (refused by name); a name in `reads` the subcommand does not declare (a defect).
    pub fn reads(&self, reads: &[&str]) -> Result<(), String> {
        let set: BTreeSet<&str> = reads.iter().copied().collect();
        if let Some(n) = set
            .iter()
            .find(|n| !self.declared_keys.contains(**n) && !self.declared_flags.contains(**n))
        {
            return Err(format!(
                "the subcommand decides to read --{n}, which it does not declare (a defect of the subcommand)"
            ));
        }
        let refused: Vec<String> = self
            .values
            .keys()
            .chain(self.flags.iter())
            .filter(|n| !set.contains(n.as_str()))
            .map(|n| format!("--{n}"))
            .collect();
        if refused.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "option(s) {} given and not read by this invocation (this command, this order, these options): REFUSED before any file is opened or written",
                refused.join(", ")
            ))
        }
    }

    /// The REQUIRED options of THIS invocation: checked before any file is opened, together with [`Args::reads`];
    /// every one missing is refused here, by name, with the subcommand's options listed (a pin is refused missing
    /// before the file it pins is opened).
    ///
    /// # Errors
    ///
    /// A required option not given (refused by name); a name the subcommand does not declare (a defect).
    pub fn requires(&self, required: &[&str]) -> Result<(), String> {
        if let Some(n) = required.iter().find(|n| !self.declared_keys.contains(**n)) {
            return Err(format!(
                "the subcommand requires --{n}, which it does not declare as a key (a defect of the subcommand)"
            ));
        }
        let missing: Vec<String> = required
            .iter()
            .filter(|n| !self.values.contains_key(**n))
            .map(|n| format!("--{n}"))
            .collect();
        if missing.is_empty() {
            return Ok(());
        }
        let mut all: Vec<String> = self
            .declared_keys
            .iter()
            .map(|k| format!("--{k} VALUE"))
            .chain(self.declared_flags.iter().map(|f| format!("--{f}")))
            .collect();
        all.sort();
        Err(format!(
            "required option(s) {} missing: REFUSED before any file is opened; required here: {}; the options of this command: {}",
            missing.join(", "),
            required.iter().map(|n| format!("--{n}")).collect::<Vec<_>>().join(", "),
            all.join(", ")
        ))
    }

    /// [`Args::reads`] with every declared option: the subcommand reads each of its options on every path.
    ///
    /// # Errors
    ///
    /// None in practice (every given option is declared, [`Args::parse`]); as [`Args::reads`].
    pub fn reads_all(&self) -> Result<(), String> {
        let all: Vec<&str> = self
            .declared_keys
            .iter()
            .chain(self.declared_flags.iter())
            .map(String::as_str)
            .collect();
        self.reads(&all)
    }
}
