//! The list of entries, read from TOML and checked before anything runs.

use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

use serde::Deserialize;

use crate::{Refusal, compare::Field, digest::sha256_of};

/// The folder, beside the inputs, of the programs that an entry names.
pub(crate) const PROGRAMS: &str = "programs";

/// The one format of a list.
pub const FORMAT: u32 = 1;

/// A list as it is written. An unknown member and a member written twice are refused.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct List {
    pub format: u32,
    /// Variables that must not be set when a run starts: a call inherits all variables.
    #[serde(default)]
    pub forbidden_variables: Vec<String>,
    #[serde(rename = "entry")]
    pub entries: Vec<Entry>,
    /// The digest of the text of the list.
    #[serde(skip)]
    pub sha256: String,
}

/// One check: inputs, calls, and what the calls must give.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Entry {
    pub name: String,
    /// The error that only this entry can find.
    pub finds: String,
    pub cost: Cost,
    /// Copies of these lie in the folder in which the calls run. No call may change one: each must
    /// have its digest after the last call. A change that a later call takes back is not seen.
    #[serde(default, rename = "input")]
    pub inputs: Vec<Input>,
    /// The programs that a program of the calls starts itself, and the files that it wants beside
    /// them. Each lies as `programs/NAME` in the folder in which the calls run, and each must
    /// hold the commit.
    #[serde(default)]
    pub programs: Vec<String>,
    #[serde(rename = "call")]
    pub calls: Vec<Call>,
    /// The expected outputs. An entry has these, or a call that must be refused, or both.
    #[serde(default, rename = "expected")]
    pub expected: Vec<Expected>,
}

/// What the last run of the entry took; before its first run, an estimate.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Cost {
    pub core_hours: f64,
    pub memory_gib: f64,
    /// Whether the programs need a licence, and with it the wrapper of the call.
    pub licence: bool,
}

/// A file or a folder that is found by its digest.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    /// The name in the folder in which the calls run.
    pub name: String,
    /// Of a file: the SHA-256 of its text, unpacked. Of a folder: see [`crate::digest::folder`].
    pub sha256: String,
    /// The length of the text, or the sum over the files of the folder.
    pub bytes: u64,
    /// The number of files; a folder has this member, a file does not.
    pub files: Option<u64>,
    pub made: Made,
}

/// How an input came about.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Made {
    pub program: String,
    pub commit: String,
    pub call: String,
    pub date: String,
}

/// One start of a program.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Call {
    pub program: String,
    #[serde(default)]
    pub arguments: Vec<Argument>,
    /// Variables that are set for this call, beside those of the crosscheck itself.
    #[serde(default)]
    pub environment: BTreeMap<String, String>,
    /// The return code of a call that ends as it should: 0, or that of the refusal.
    #[serde(default)]
    pub code: i32,
    /// The refusal with which the call must end.
    pub refused: Option<Refused>,
}

/// An expected refusal. The return code alone never shows one.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Refused {
    /// The name of the refusal, one word of `line`.
    pub name: String,
    /// The whole line of `stdout` or `stderr` that says what is refused, without the blanks
    /// around it.
    pub line: String,
}

/// An argument of a call. `{commit}` in it stands for the commit of the programs, `{folder}`
/// for the absolute path of the folder in which the calls run (another one at every start of the
/// entry), and `{sha256 FILE}` for the digest of a file that is there when the call starts.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
#[serde(try_from = "String")]
pub struct Argument(pub(crate) Vec<Piece>);

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Piece {
    Text(String),
    Commit,
    Folder,
    Sha256(String),
}

impl TryFrom<String> for Argument {
    type Error = String;

    fn try_from(written: String) -> Result<Self, String> {
        let mut pieces = Vec::new();
        let mut rest = written.as_str();
        while let Some((text, after)) = rest.split_once('{') {
            let unknown = || {
                format!("{written:?}: only {{commit}}, {{folder}} and {{sha256 FILE}} are known")
            };
            let (word, after) = after.split_once('}').ok_or_else(unknown)?;
            pieces.push(Piece::Text(text.to_owned()));
            pieces.push(match word.split_once(' ') {
                None if word == "commit" => Piece::Commit,
                None if word == "folder" => Piece::Folder,
                Some(("sha256", file)) => {
                    relative(file)?;
                    Piece::Sha256(file.to_owned())
                }
                _ => return Err(unknown()),
            });
            rest = after;
        }
        pieces.push(Piece::Text(rest.to_owned()));
        Ok(Self(pieces))
    }
}

/// One output of the calls: a file, a folder, or `stdout.N` and `stderr.N` of call `N`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Expected {
    pub file: String,
    /// The digest of the whole output. Only `like` sees that an output is taken from an input: a
    /// folder that is put together from input files, or a text that is only unpacked, passes here.
    pub sha256: Option<String>,
    /// The input to which the output must be equal.
    pub like: Option<String>,
    /// The fields whose values are left out of the comparison.
    #[serde(default)]
    pub but_for: Vec<ButFor>,
    /// Whether every line is a JSON text of its own.
    #[serde(default)]
    pub lines: bool,
}

/// A field that is left out of a comparison.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ButFor {
    /// A JSON pointer; the step `*` stands for every member or element.
    pub field: Field,
    /// Why its value may differ.
    pub why: String,
    /// Whether the member came after the reference was written: the reference must not have it,
    /// and in the output every object must that stands where the field says.
    #[serde(default)]
    pub new: bool,
    /// The JSON text that the value must have in the output, on one line: a line break and the
    /// blanks around it count as one blank.
    pub value: Option<String>,
}

impl List {
    /// Reads and checks the list in `path`.
    pub fn read(path: &Path) -> Result<Self, Refusal> {
        let text = std::fs::read_to_string(path)
            .map_err(|error| Refusal::List(format!("{}: {error}", path.display())))?;
        Self::parse(&text)
    }

    /// Reads and checks a list.
    pub fn parse(text: &str) -> Result<Self, Refusal> {
        let mut list: Self =
            toml::from_str(text).map_err(|error| Refusal::List(error.to_string()))?;
        list.sha256 = sha256_of(text.as_bytes());
        list.check().map_err(Refusal::List)?;
        Ok(list)
    }

    fn check(&self) -> Result<(), String> {
        if self.format != FORMAT {
            return Err(format!(
                "format {}, and only {FORMAT} is known",
                self.format
            ));
        }
        if self.entries.is_empty() {
            return Err("no entry".to_owned());
        }
        for name in &self.forbidden_variables {
            variable(name)?;
        }
        let mut names = BTreeSet::new();
        for entry in &self.entries {
            entry
                .check()
                .map_err(|reason| format!("entry {:?}: {reason}", entry.name))?;
            if !names.insert(&entry.name) {
                return Err(format!("two entries have the name {:?}", entry.name));
            }
        }
        Ok(())
    }
}

impl Entry {
    /// The programs that are called and those that a call starts itself.
    pub(crate) fn all_programs(&self) -> impl Iterator<Item = &String> {
        let called = self.calls.iter().map(|call| &call.program);
        called.chain(&self.programs)
    }

    fn check(&self) -> Result<(), String> {
        let plain = |c: char| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.');
        if self.name.is_empty() || self.name.starts_with('.') || !self.name.chars().all(plain) {
            return Err("a name has letters, digits, `_`, `-` and `.`, not first a `.`".to_owned());
        }
        if self.finds.trim().is_empty() {
            return Err("`finds` is empty".to_owned());
        }
        for (name, value) in [
            ("core_hours", self.cost.core_hours),
            ("memory_gib", self.cost.memory_gib),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(format!("`{name}` is no cost: {value}"));
            }
        }
        for program in &self.programs {
            relative(program)?;
        }
        self.check_inputs()?;
        if self.calls.is_empty() {
            return Err("no call".to_owned());
        }
        for call in &self.calls {
            call.check()
                .map_err(|reason| format!("a call of {:?}: {reason}", call.program))?;
        }
        if self.expected.is_empty() && self.calls.iter().all(|call| call.refused.is_none()) {
            return Err("neither `expected` nor a call with `refused`".to_owned());
        }
        for expected in &self.expected {
            self.check_expected(expected)
                .map_err(|reason| format!("expected {:?}: {reason}", expected.file))?;
        }
        Ok(())
    }

    fn check_inputs(&self) -> Result<(), String> {
        for (n, input) in self.inputs.iter().enumerate() {
            relative(&input.name)?;
            hexadecimal(&input.sha256)?;
            if is_output_of_a_call(&input.name) {
                return Err(format!("{:?} is the name of an output", input.name));
            }
            if self.is_place_of_a_program(&input.name) {
                return Err(format!("{:?} is the place of a program", input.name));
            }
            let made = &input.made;
            if [&made.program, &made.commit, &made.call, &made.date]
                .iter()
                .any(|text| text.trim().is_empty())
            {
                return Err(format!(
                    "input {:?}: `made` has an empty member",
                    input.name
                ));
            }
            for other in &self.inputs[..n] {
                let (a, b) = (Path::new(&input.name), Path::new(&other.name));
                if a.starts_with(b) || b.starts_with(a) {
                    return Err(format!(
                        "the inputs {:?} and {:?} are in one place",
                        other.name, input.name
                    ));
                }
            }
        }
        Ok(())
    }

    /// Whether `name` lies in the folder of the programs that the entry names.
    pub(crate) fn is_place_of_a_program(&self, name: &str) -> bool {
        !self.programs.is_empty() && Path::new(name).starts_with(PROGRAMS)
    }

    fn check_expected(&self, expected: &Expected) -> Result<(), String> {
        relative(&expected.file)?;
        if self.is_place_of_a_program(&expected.file) {
            return Err("this is the place of a program".to_owned());
        }
        // An output inside an input would be there before the first call.
        let file = Path::new(&expected.file);
        if let Some(input) = self
            .inputs
            .iter()
            .find(|input| file.starts_with(&input.name) || Path::new(&input.name).starts_with(file))
        {
            return Err(format!(
                "this and the input {:?} are in one place",
                input.name
            ));
        }
        if let Some(field) = expected
            .but_for
            .iter()
            .find(|field| field.why.trim().is_empty())
        {
            return Err(format!(
                "the field {} is left out without a reason",
                field.field
            ));
        }
        if let Some(by) = expected
            .but_for
            .iter()
            .find(|by| by.new && !by.field.is_named())
        {
            return Err(format!("the new member {} has no name", by.field));
        }
        match (&expected.sha256, &expected.like) {
            (Some(sha256), None) if expected.but_for.is_empty() && !expected.lines => {
                hexadecimal(sha256)?;
                // Only with `like` is an output seen that is a link to its reference.
                match self.inputs.iter().find(|input| input.sha256 == *sha256) {
                    Some(input) => Err(format!(
                        "`sha256` is that of the input {:?}: use `like`",
                        input.name
                    )),
                    None => Ok(()),
                }
            }
            (Some(_), None) => Err("`but_for` and `lines` need `like`".to_owned()),
            (None, Some(like)) if self.inputs.iter().any(|input| input.name == *like) => {
                if expected.lines && expected.but_for.is_empty() {
                    return Err("`lines` needs `but_for`".to_owned());
                }
                Ok(())
            }
            (None, Some(like)) => Err(format!("{like:?} is no input")),
            _ => Err("exactly one of `sha256` and `like` is needed".to_owned()),
        }
    }
}

impl Call {
    fn check(&self) -> Result<(), String> {
        relative(&self.program)?;
        for name in self.environment.keys() {
            variable(name)?;
        }
        let Some(refused) = &self.refused else {
            if self.code != 0 {
                return Err(format!(
                    "the return code {} needs `refused`: the code alone shows no refusal",
                    self.code
                ));
            }
            return Ok(());
        };
        if self.code == 0 {
            return Err("a call that must be refused needs its return code, not 0".to_owned());
        }
        if refused.line.trim() != refused.line || refused.line.contains('\n') {
            return Err("`line` is one line, without blanks around it".to_owned());
        }
        if !has_word(&refused.line, &refused.name) {
            return Err(format!("{:?} is no word of `line`", refused.name));
        }
        Ok(())
    }
}

fn variable(name: &str) -> Result<(), String> {
    if name.is_empty() || !name.chars().all(is_name) {
        return Err(format!("{name:?} is no name of a variable"));
    }
    Ok(())
}

fn is_name(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// Whether `word` stands in `text` as a whole word.
pub(crate) fn has_word(text: &str, word: &str) -> bool {
    !word.is_empty() && text.split(|c| !is_name(c)).any(|found| found == word)
}

/// Whether this is the name of the file for the text that a call prints.
pub(crate) fn is_output_of_a_call(name: &str) -> bool {
    name.starts_with("stdout.") || name.starts_with("stderr.")
}

fn relative(name: &str) -> Result<(), String> {
    let normal = |part: &str| !part.is_empty() && part != "." && part != "..";
    if name.split('/').all(normal) {
        Ok(())
    } else {
        Err(format!("{name:?} is no relative path"))
    }
}

fn hexadecimal(digest: &str) -> Result<(), String> {
    let hex = |c: char| c.is_ascii_digit() || ('a'..='f').contains(&c);
    if digest.len() == 64 && digest.chars().all(hex) {
        Ok(())
    } else {
        Err(format!("{digest:?} is no SHA-256"))
    }
}
