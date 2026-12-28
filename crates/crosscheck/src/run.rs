//! The run of the entries of a list.

use std::{
    collections::{BTreeMap, BTreeSet},
    env,
    fs::{self, File, TryLockError},
    io::{self, Write},
    os::unix::{
        fs::symlink,
        process::{CommandExt, ExitStatusExt},
    },
    path::{Path, PathBuf},
    process::{self, Child, Command, ExitStatus, Stdio},
    thread,
    time::{Duration, Instant},
};

use chrono::{SecondsFormat, Utc};
use rustix::process::{Pid, Signal, kill_process_group};
use serde::{Deserialize, Serialize};

use crate::{
    LIMIT, Refusal, Verdict,
    compare::{self, Compared, LeftOut, shown_to},
    digest::{self, Search},
    list::{Argument, Call, Entry, Expected, List, PROGRAMS, Piece, has_word, is_output_of_a_call},
};

/// What a run is asked to do.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// The folder of the programs.
    pub programs: PathBuf,
    /// The full commit of the programs.
    pub commit: String,
    /// The folders in which the inputs are looked for.
    pub inputs: Vec<PathBuf>,
    /// The folder of the results. A run that was stopped goes on from it.
    pub out: PathBuf,
    /// The names of the entries; without any, all of them.
    pub entries: Vec<String>,
    /// The most core-hours that the entries of this run may cost together, by the list.
    pub core_hours: Option<f64>,
    /// The most memory that an entry may need, by the list.
    pub memory_gib: Option<f64>,
    /// The most seconds that a call may take. With it every call has a process group of its own,
    /// which is ended as a whole.
    pub call_seconds: Option<u64>,
    /// The words before a program that needs a licence.
    pub licence_wrapper: Vec<String>,
    /// Files that stop the run: while one of them exists, nothing is started.
    pub flags: Vec<PathBuf>,
}

/// The result of one entry, as it is written into the folder of the results.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EntryResult {
    pub entry: String,
    pub list_sha256: String,
    pub commit: String,
    /// The digests of the programs of the entry.
    pub programs: BTreeMap<String, String>,
    /// The digest of the program that made the comparison.
    pub crosscheck: String,
    /// When the entry began, in UTC.
    pub began: String,
    /// Whether the run took the result over from an earlier one; the file of the result says no.
    pub taken_over: bool,
    pub outcome: Verdict,
    /// Every field that was left out of a comparison, with its reason and its values in full.
    pub left_out: Vec<LeftOut>,
    /// The files that the calls left and the list does not name. Those with the text that a call
    /// printed are among them if they are not empty.
    pub not_named: Vec<String>,
    pub seconds: f64,
    /// The processor time of the calls; `None` where it is not known, as after a call that was
    /// stopped. What a call starts outside its own processes, such as a service of the system, is
    /// not in it.
    pub core_hours: Option<f64>,
}

/// The results of all entries that were asked for.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    pub list_sha256: String,
    pub commit: String,
    pub results: Vec<EntryResult>,
    /// The entries of the list that the call did not ask for.
    pub not_asked: Vec<String>,
    /// [`LIMIT`].
    pub limit: String,
}

impl Report {
    /// How often each of [`Verdict::WORDS`] was given.
    pub fn counts(&self) -> [usize; 5] {
        let mut counts = [0; 5];
        for result in &self.results {
            counts[result.outcome.index()] += 1;
        }
        counts
    }

    /// 0 if every entry is equal or refused as expected, 1 if one is different or refused,
    /// and 3 if none is, but one was not run. (2 is a refusal of the list or the call.)
    pub fn code(&self) -> u8 {
        match self.counts() {
            [_, 0, _, 0, 0] => 0,
            [_, 0, _, 0, _] => 3,
            _ => 1,
        }
    }

    /// The end of the output: the five counts, what is from an earlier run, what was not run,
    /// and what a crosscheck does not show.
    pub fn last_lines(&self) -> Vec<String> {
        let counts = Verdict::WORDS.iter().zip(self.counts());
        let counts = counts
            .map(|(word, count)| format!("{count} {word}"))
            .collect::<Vec<_>>();
        let asked = self.results.len();
        let mut lines = vec![format!(
            "{asked} of {} entries asked for: {}",
            asked + self.not_asked.len(),
            counts.join(", ")
        )];
        let earlier = self.results.iter().filter(|result| result.taken_over);
        let earlier = earlier
            .map(|result| format!("{} of {}", result.entry, result.began))
            .collect::<Vec<_>>();
        if !earlier.is_empty() {
            lines.push(format!(
                "{} of these taken over from an earlier run: {}",
                earlier.len(),
                earlier.join(", ")
            ));
        }
        let before = lines.len();
        for result in &self.results {
            if let Verdict::NotRun(reason) = &result.outcome {
                lines.push(format!("Not run: {}, because {reason}", result.entry));
            }
        }
        for entry in &self.not_asked {
            lines.push(format!(
                "Not run: {entry}, because the call did not ask for it"
            ));
        }
        if lines.len() == before {
            lines.push("Not run: no entry of the list".to_owned());
        }
        lines.push(self.limit.clone());
        lines
    }
}

/// Runs the entries of `list` that `options` asks for, and gives each result to `each`.
pub fn run(
    list: &List,
    options: &Options,
    mut each: impl FnMut(&EntryResult),
) -> Result<Report, Refusal> {
    let is_set = |name: &&String| env::var_os(name).is_some();
    if let Some(name) = list.forbidden_variables.iter().find(is_set) {
        return Err(Refusal::Call(format!(
            "the variable {name} is set, and the list forbids it"
        )));
    }
    let entries = asked(list, options)?;
    let programs = programs(&entries, options)?;
    let crosscheck = digest::file(&env::current_exe()?)?.0;
    fs::create_dir_all(options.out.join("results"))?;
    fs::create_dir_all(options.out.join("runs"))?;
    let lock = File::create(options.out.join("lock"))?;
    match lock.try_lock() {
        Ok(()) => {}
        Err(TryLockError::WouldBlock) => {
            return Err(Refusal::Call(format!(
                "another run writes into {}",
                options.out.display()
            )));
        }
        Err(TryLockError::Error(error)) => return Err(error.into()),
    }
    let mut run = Run {
        options,
        search: None,
        core_hours: 0.0,
        stopped: false,
    };
    let mut results = Vec::new();
    // The results of an earlier run are read first: a foreign one refuses the call.
    for entry in &entries {
        let blank = EntryResult {
            entry: entry.name.clone(),
            list_sha256: list.sha256.clone(),
            commit: options.commit.clone(),
            programs: entry
                .all_programs()
                .map(|name| (name.clone(), programs[name].clone()))
                .collect(),
            crosscheck: crosscheck.clone(),
            began: String::new(),
            taken_over: false,
            outcome: Verdict::NotRun(String::new()),
            left_out: Vec::new(),
            not_named: Vec::new(),
            seconds: 0.0,
            core_hours: None,
        };
        results.push(run.earlier(&blank)?.unwrap_or(blank));
    }
    for (entry, result) in entries.iter().zip(&mut results) {
        if !result.taken_over {
            run.entry(entry, result)?;
        }
        each(result);
    }
    let report = Report {
        list_sha256: list.sha256.clone(),
        commit: options.commit.clone(),
        not_asked: list
            .entries
            .iter()
            .filter(|entry| results.iter().all(|result| result.entry != entry.name))
            .map(|entry| entry.name.clone())
            .collect(),
        results,
        limit: LIMIT.to_owned(),
    };
    write_whole(&options.out.join("report.json"), &report)?;
    Ok(report)
}

fn asked<'l>(list: &'l List, options: &Options) -> Result<Vec<&'l Entry>, Refusal> {
    for name in &options.entries {
        if !list.entries.iter().any(|entry| entry.name == *name) {
            return Err(Refusal::Call(format!("the list has no entry {name:?}")));
        }
    }
    let all = options.entries.is_empty();
    Ok(list
        .entries
        .iter()
        .filter(|entry| all || options.entries.contains(&entry.name))
        .collect())
}

/// The digests of all programs of `entries`. Every program must hold the commit: its 40
/// digits stand in the file of a program that was built with its commit. This does not show
/// that the program was built from it: a file can hold other commits too, and the commit of a
/// build does not say whether the sources were changed.
fn programs(entries: &[&Entry], options: &Options) -> Result<BTreeMap<String, String>, Refusal> {
    let hex = |c: char| c.is_ascii_digit() || ('a'..='f').contains(&c);
    if options.commit.len() != 40 || !options.commit.chars().all(hex) {
        return Err(Refusal::Call(format!(
            "{:?} is no full commit",
            options.commit
        )));
    }
    let mut programs = BTreeMap::new();
    for name in entries.iter().flat_map(|entry| entry.all_programs()) {
        if programs.contains_key(name) {
            continue;
        }
        let refused = |reason: String| Refusal::Program {
            program: name.clone(),
            reason,
        };
        let bytes =
            fs::read(options.programs.join(name)).map_err(|error| refused(error.to_string()))?;
        if !holds(&bytes, options.commit.as_bytes()) {
            return Err(refused(format!(
                "it does not hold the commit {}; it was built from another one, or without it",
                options.commit
            )));
        }
        programs.insert(name.clone(), digest::sha256_of(&bytes));
    }
    Ok(programs)
}

fn holds(bytes: &[u8], commit: &[u8]) -> bool {
    bytes.windows(commit.len()).any(|window| window == commit)
}

struct Run<'o> {
    options: &'o Options,
    search: Option<Search>,
    /// The cost, by the list, of the entries that were started.
    core_hours: f64,
    /// Whether a call of the entry was stopped. The time of a program is known only if its parent
    /// waited for it, and the parent was stopped too.
    stopped: bool,
}

/// Why an entry stopped before its outputs were compared.
enum Stop {
    Verdict(Verdict),
    Io(io::Error),
}

impl From<io::Error> for Stop {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

fn not_run(reason: String) -> Stop {
    Stop::Verdict(Verdict::NotRun(reason))
}

impl Run<'_> {
    fn result_path(&self, entry: &str) -> PathBuf {
        self.options
            .out
            .join("results")
            .join(format!("{entry}.json"))
    }

    /// The result of an earlier run of the same entry with the same list and programs, if the
    /// entry was run.
    fn earlier(&self, blank: &EntryResult) -> Result<Option<EntryResult>, Refusal> {
        let path = self.result_path(&blank.entry);
        let text = match fs::read_to_string(&path) {
            Ok(text) => text,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error.into()),
        };
        let foreign = |reason: &str| Refusal::Call(format!("{}: {reason}", path.display()));
        let earlier: EntryResult = json_strict::parse(&text)
            .ok()
            .and_then(|value| serde_json::from_value(value).ok())
            .ok_or_else(|| foreign("this is no result of an entry"))?;
        let same = earlier.entry == blank.entry
            && earlier.list_sha256 == blank.list_sha256
            && earlier.commit == blank.commit
            && earlier.programs == blank.programs
            && earlier.crosscheck == blank.crosscheck;
        if !same {
            return Err(foreign(
                "this result has another list, commit, program or crosscheck",
            ));
        }
        // An entry that was not run is run now.
        let done = !matches!(earlier.outcome, Verdict::NotRun(_));
        Ok(done.then_some(EntryResult {
            taken_over: true,
            ..earlier
        }))
    }

    /// Runs one entry and writes its result. An entry that was stopped has no result and
    /// begins again in an empty folder with a new name: a call that outlived the run that was
    /// stopped still knows the old one. A program that is another one after the entry ends the
    /// run: nobody knows which of the two made the outputs.
    fn entry(&mut self, entry: &Entry, result: &mut EntryResult) -> Result<(), Refusal> {
        let folders = self.options.out.join("runs").join(&entry.name);
        if folders.exists() {
            fs::remove_dir_all(&folders)?;
        }
        let (start, before) = (Instant::now(), core_hours_of_calls());
        let began = Utc::now();
        let folder = folders.join(format!(
            "{}-{}",
            began.format("%Y%m%dT%H%M%SZ"),
            process::id()
        ));
        result.began = began.to_rfc3339_opts(SecondsFormat::Secs, true);
        self.stopped = false;
        let outcome = self.outcome(entry, &folder, &result.programs, &mut result.left_out);
        result.outcome = match outcome {
            Ok(verdict) | Err(Stop::Verdict(verdict)) => verdict,
            Err(Stop::Io(error)) => Verdict::NotRun(error.to_string()),
        };
        result.seconds = start.elapsed().as_secs_f64();
        result.core_hours = core_hours_of_calls()
            .zip(before)
            .filter(|_| !self.stopped)
            .map(|(after, before)| after - before);
        for (program, sha256) in &result.programs {
            let now = digest::file(&self.options.programs.join(program));
            if now.ok().is_none_or(|(now, _)| now != *sha256) {
                return Err(Refusal::Program {
                    program: program.clone(),
                    reason: format!("it changed while {} ran", entry.name),
                });
            }
        }
        if folder.exists() {
            result.not_named = not_named(entry, &folder)?;
        }
        write_whole(&self.result_path(&entry.name), result)?;
        // What is not as it should be stays for a look.
        let good = matches!(
            result.outcome,
            Verdict::Equal | Verdict::RefusedAsExpected(_)
        );
        if good && folders.exists() {
            fs::remove_dir_all(&folders)?;
        }
        Ok(())
    }

    fn outcome(
        &mut self,
        entry: &Entry,
        folder: &Path,
        programs: &BTreeMap<String, String>,
        left_out: &mut Vec<LeftOut>,
    ) -> Result<Verdict, Stop> {
        self.flags()?;
        self.limits(entry)?;
        self.place_inputs(entry, folder)?;
        self.core_hours += entry.cost.core_hours;
        let mut refusals = Vec::new();
        for (n, call) in entry.calls.iter().enumerate() {
            self.flags()?;
            if let Some(verdict) = self.call(entry, call, n + 1, folder)? {
                return Ok(verdict);
            }
            refusals.extend(call.refused.as_ref().map(|refused| refused.line.as_str()));
        }
        // The inputs lie where the calls ran. One that a call changed is the reference of an
        // output, or a later call may have read it.
        for input in &entry.inputs {
            let now = digest_of(&folder.join(&input.name));
            if now.ok().as_ref() != Some(&input.sha256) {
                return Ok(Verdict::Different(format!(
                    "a call changed the input {:?}",
                    input.name
                )));
            }
        }
        // The same for the programs that lie beside them: a later call may have started one.
        for program in &entry.programs {
            let now = digest_of(&folder.join(PROGRAMS).join(program));
            if now.ok().as_ref() != programs.get(program) {
                return Ok(Verdict::Different(format!(
                    "a call changed the program {program:?}"
                )));
            }
        }
        // All outputs are compared, so that every field that is left out is shown.
        let (mut different, mut count) = (None, 0);
        for expected in &entry.expected {
            let compared = output(expected, folder).unwrap_or_else(|error| Compared {
                left_out: Vec::new(),
                different: Some(format!("it cannot be compared: {error}")),
            });
            left_out.extend(compared.left_out);
            let place = compared
                .different
                .map(|place| format!("{}: {place}", expected.file));
            count += usize::from(place.is_some());
            different = different.or(place);
        }
        Ok(match different {
            Some(place) if entry.expected.len() > 1 => Verdict::Different(format!(
                "{count} of {} outputs, first {place}",
                entry.expected.len()
            )),
            Some(place) => Verdict::Different(place),
            None if refusals.is_empty() => Verdict::Equal,
            None => Verdict::RefusedAsExpected(refusals.join("; ")),
        })
    }

    fn flags(&self) -> Result<(), Stop> {
        match self.options.flags.iter().find(|flag| flag.exists()) {
            Some(flag) => Err(not_run(format!("the flag {} stands", flag.display()))),
            None => Ok(()),
        }
    }

    fn limits(&self, entry: &Entry) -> Result<(), Stop> {
        let cost = &entry.cost;
        if let Some(limit) = self.options.core_hours
            && self.core_hours + cost.core_hours > limit
        {
            return Err(not_run(format!(
                "it costs {} core-hours, and {} of {limit} are used",
                cost.core_hours, self.core_hours
            )));
        }
        if let Some(limit) = self.options.memory_gib
            && cost.memory_gib > limit
        {
            return Err(not_run(format!(
                "it needs {} GiB, above {limit}",
                cost.memory_gib
            )));
        }
        if cost.licence && self.options.licence_wrapper.is_empty() {
            return Err(not_run(
                "it needs a licence, and no wrapper is given".to_owned(),
            ));
        }
        Ok(())
    }

    fn place_inputs(&mut self, entry: &Entry, folder: &Path) -> Result<(), Stop> {
        let search = match &mut self.search {
            Some(search) => search,
            None => self.search.insert(Search::new(&self.options.inputs)?),
        };
        let mut found = Vec::new();
        for input in &entry.inputs {
            let kind = if input.files.is_some() {
                "folder"
            } else {
                "file"
            };
            found.push(search.find(input)?.ok_or_else(|| {
                not_run(format!(
                    "the input {:?} is missing: no {kind} of {} bytes has the digest {}",
                    input.name, input.bytes, input.sha256
                ))
            })?);
        }
        fs::create_dir_all(folder)?;
        let digest_expected = entry.expected.iter().any(|e| e.sha256.is_some());
        for (input, found) in entry.inputs.iter().zip(found) {
            let copy = folder.join(&input.name);
            found.copy_to(&copy)?;
            // The digest by which it was found can be from an earlier entry.
            let sha256 = digest_of(&copy)?;
            if sha256 != input.sha256 {
                return Err(not_run(format!(
                    "the input {:?} changed after it was found: its copy has the digest {sha256}",
                    input.name
                )));
            }
            // The list is refused if an expected digest is that of an input itself.
            if digest_expected && input.files.is_some() {
                let files = digest::files_below(&copy)?;
                let parts = files.iter().flat_map(|name| Path::new(name).ancestors());
                for part in parts.collect::<BTreeSet<_>>() {
                    let sha256 = digest_of(&copy.join(part))?;
                    let same = |expected: &Expected| expected.sha256.as_ref() == Some(&sha256);
                    if entry.expected.iter().any(same) {
                        return Err(not_run(format!(
                            "an expected `sha256` is that of {} in the input {:?}: make it an \
                             input of its own and use `like`",
                            part.display(),
                            input.name
                        )));
                    }
                }
            }
        }
        for name in &entry.programs {
            let place = folder.join(PROGRAMS).join(name);
            fs::create_dir_all(place.parent().unwrap_or(folder))?;
            symlink(fs::canonicalize(self.options.programs.join(name))?, place)?;
        }
        Ok(())
    }

    /// Runs call number `n`; the verdict, if the entry ends with it.
    fn call(
        &mut self,
        entry: &Entry,
        call: &Call,
        n: usize,
        folder: &Path,
    ) -> Result<Option<Verdict>, Stop> {
        let arguments = call
            .arguments
            .iter()
            .map(|argument| self.argument(argument, n, folder))
            .collect::<Result<Vec<_>, _>>()?;
        let program = fs::canonicalize(self.options.programs.join(&call.program))?;
        let mut command = match self.options.licence_wrapper.split_first() {
            Some((wrapper, words)) if entry.cost.licence => {
                let mut command = Command::new(wrapper);
                command.args(words).arg(program);
                command
            }
            _ => Command::new(program),
        };
        let texts = ["stdout", "stderr"].map(|name| folder.join(format!("{name}.{n}")));
        command
            .args(arguments)
            .envs(&call.environment)
            .current_dir(folder)
            .stdin(Stdio::null())
            .stdout(File::create(&texts[0])?)
            .stderr(File::create(&texts[1])?);
        if self.options.call_seconds.is_some() {
            command.process_group(0);
        }
        let mut child = command
            .spawn()
            .map_err(|error| not_run(format!("call {n} did not start: {error}")))?;
        let status = match self.options.call_seconds {
            None => child.wait()?,
            Some(limit) => {
                let kill = |call| {
                    kill_process_group(call, Signal::KILL).map_err(|error| error.to_string())
                };
                match end_within(&mut child, Duration::from_secs(limit), kill)? {
                    Ok(status) => status,
                    Err(how) => {
                        self.stopped = true;
                        return Ok(Some(Verdict::Refused(format!("call {n} {how}"))));
                    }
                }
            }
        };
        let as_it_should = status.code() == Some(call.code);
        if as_it_should && call.refused.is_none() {
            return Ok(None);
        }
        let read =
            |path: &PathBuf| fs::read(path).map(|text| String::from_utf8_lossy(&text).into_owned());
        let texts = [read(&texts[0])?, read(&texts[1])?];
        let end = match (status.code(), status.signal()) {
            (Some(code), _) => format!("return code {code}"),
            (None, Some(signal)) => format!("signal {signal}"),
            (None, None) => "no return code".to_owned(),
        };
        let last = texts
            .iter()
            .rev()
            .find_map(|text| text.lines().rfind(|line| !line.trim().is_empty()))
            .unwrap_or("no text");
        let message = format!("call {n} ended with {end}: {}", shown_to(last.trim(), 400));
        let Some(refused) = &call.refused else {
            return Ok(Some(Verdict::Refused(message)));
        };
        let name = &refused.name;
        let mut lines = texts.iter().flat_map(|text| text.lines()).map(str::trim);
        let place = if status.success() {
            format!("the refusal {name} did not come: call {n} ended with {end}")
        } else if !as_it_should {
            format!(
                "not the refusal {name} with return code {}: {message}",
                call.code
            )
        } else if lines.clone().any(|line| line == refused.line) {
            return Ok(None);
        } else if let Some(line) = lines.find(|line| has_word(line, name)) {
            format!(
                "the refusal {name} says {:?}, not {:?}",
                shown_to(line, 400),
                refused.line
            )
        } else {
            format!("not the refusal {name}: {message}")
        };
        Ok(Some(Verdict::Different(place)))
    }

    /// An argument of call number `n`.
    fn argument(&self, argument: &Argument, n: usize, folder: &Path) -> Result<String, Stop> {
        let piece = |piece: &Piece| match piece {
            Piece::Text(text) => Ok(text.clone()),
            Piece::Commit => Ok(self.options.commit.clone()),
            Piece::Folder => fs::canonicalize(folder)?
                .into_os_string()
                .into_string()
                .map_err(|path| not_run(format!("the path {path:?} is not UTF-8"))),
            // An earlier call should have written the file.
            Piece::Sha256(name) => digest::file(&folder.join(name))
                .map(|(sha256, _)| sha256)
                .map_err(|error| {
                    Stop::Verdict(Verdict::Different(format!(
                        "call {n} needs the digest of {name}: {error}"
                    )))
                }),
        };
        argument.0.iter().map(piece).collect()
    }
}

/// The end of a call, if it comes within `limit`. If not, `kill` ends the call and all that is in
/// its process group, and the text says what became of it.
fn end_within(
    child: &mut Child,
    limit: Duration,
    kill: impl Fn(Pid) -> Result<(), String>,
) -> io::Result<Result<ExitStatus, String>> {
    let (start, mut pause) = (Instant::now(), Duration::from_millis(1));
    loop {
        if let Some(status) = child.try_wait()? {
            return Ok(Ok(status));
        }
        if start.elapsed() >= limit {
            let seconds = limit.as_secs();
            let Err(error) = kill(Pid::from_child(child)) else {
                child.wait()?;
                return Ok(Err(format!("was stopped after {seconds} s")));
            };
            // Nobody waits for a call that the signal did not reach. It may have ended just now.
            return Ok(Err(if child.try_wait()?.is_some() {
                format!("took longer than {seconds} s")
            } else {
                format!("took longer than {seconds} s and goes on: it cannot be stopped ({error})")
            }));
        }
        thread::sleep(pause);
        pause = (2 * pause).min(Duration::from_millis(100));
    }
}

/// See [`EntryResult::not_named`].
fn not_named(entry: &Entry, folder: &Path) -> io::Result<Vec<String>> {
    // A name that is no text is shown as far as it can be: nothing is compared here.
    let (mut names, others) =
        digest::names_below(folder, &|name| Ok(name.to_string_lossy().into_owned()))?;
    names.extend(others);
    names.sort_unstable();
    names.retain(|name| {
        let inputs = entry.inputs.iter().map(|input| &input.name);
        let mut named = inputs.chain(entry.expected.iter().map(|expected| &expected.file));
        let says_nothing = || fs::metadata(folder.join(name)).is_ok_and(|data| data.len() == 0);
        !entry.is_place_of_a_program(name)
            && !named.any(|place| Path::new(name).starts_with(place))
            && !(is_output_of_a_call(name) && says_nothing())
    });
    Ok(names)
}

fn output(expected: &Expected, folder: &Path) -> io::Result<Compared> {
    let found = folder.join(&expected.file);
    let name = expected.file.as_str();
    let whole = |different| Compared {
        left_out: Vec::new(),
        different,
    };
    if !found.exists() {
        return Ok(whole(Some("it was not written".to_owned())));
    }
    if let Some(like) = &expected.like {
        let like = folder.join(like);
        return compare::paths(&like, &found, name, &expected.but_for, expected.lines);
    }
    let sha256 = digest_of(&found)?;
    let wanted = expected.sha256.as_deref().unwrap_or_default();
    Ok(whole((sha256 != wanted).then(|| {
        format!("it has the digest {sha256}, not {wanted}")
    })))
}

/// The digest of the file or the folder `path`, as it is.
fn digest_of(path: &Path) -> io::Result<String> {
    Ok(if path.is_dir() {
        digest::folder(path)?.0
    } else {
        digest::file(path)?.0
    })
}

/// Writes `value` so that a run that is killed leaves the whole file or none.
fn write_whole(path: &Path, value: &impl Serialize) -> io::Result<()> {
    let part = path.with_extension("part");
    let mut file = File::create(&part)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    file.write_all(b"\n")?;
    fs::rename(part, path)
}

/// The processor time of all calls that have ended, on Linux: the fields `cutime` and
/// `cstime` of `/proc/self/stat`, in hundredths of a second.
fn core_hours_of_calls() -> Option<f64> {
    let stat = fs::read_to_string("/proc/self/stat").ok()?;
    let mut fields = stat[stat.rfind(')')? + 1..].split_whitespace().skip(13);
    let mut ticks = || fields.next()?.parse::<f64>().ok();
    Some((ticks()? + ticks()?) / 100.0 / 3600.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The signal does not reach a call of another user. The entry is refused all the same, for the
    /// call was started.
    #[test]
    fn a_call_that_cannot_be_stopped_is_named_as_one() {
        let mut child = Command::new("sleep").arg("60").spawn().unwrap();
        let refused = |_| Err("Operation not permitted".to_owned());
        let how = end_within(&mut child, Duration::ZERO, refused).unwrap();
        child.kill().unwrap();
        child.wait().unwrap();
        assert_eq!(
            how.unwrap_err(),
            "took longer than 0 s and goes on: it cannot be stopped (Operation not permitted)"
        );
    }
}
