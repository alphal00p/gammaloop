//! The comparison of an output with its reference: by bytes, or by bytes but for the values
//! of named fields, which are reported. There is no tolerance.

use std::{borrow::Cow, fmt, fs, io, ops::Range, os::unix::fs::MetadataExt, path::Path};

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::{digest::files_below, list::ButFor};

/// The most characters of a value that a message shows.
const SHOWN: usize = 80;

/// A JSON pointer in which the step `*` stands for every member or element.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
#[serde(try_from = "String")]
pub struct Field {
    written: String,
    steps: Vec<String>,
}

impl TryFrom<String> for Field {
    type Error = String;

    fn try_from(written: String) -> Result<Self, String> {
        let Some(steps) = written.strip_prefix('/') else {
            return Err(format!("the field {written:?} does not begin with `/`"));
        };
        let steps = steps
            .split('/')
            .map(|step| step.replace("~1", "/").replace("~0", "~"))
            .collect();
        Ok(Self { written, steps })
    }
}

impl fmt::Display for Field {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.written)
    }
}

impl Field {
    /// Whether the last step is a name.
    pub(crate) fn is_named(&self) -> bool {
        self.steps.last().is_some_and(|step| step != "*")
    }

    /// The pointers of all values in `value` for which this field stands.
    fn places(&self, value: &Value) -> Vec<String> {
        let mut places = Vec::new();
        walk(value, &self.steps, "", &mut places);
        places
    }

    /// The first place in `value` where an object lacks the member that this field names.
    fn missing(&self, value: &Value) -> Option<String> {
        let (name, steps) = self.steps.split_last()?;
        let mut objects = Vec::new();
        walk(value, steps, "", &mut objects);
        let lacks = |object: &&String| match value.pointer(object) {
            Some(Value::Object(members)) => !members.contains_key(name),
            _ => false,
        };
        objects.iter().find(lacks).map(|object| below(object, name))
    }
}

/// Adds the pointers of all values that `steps` lead to from `value`, which is at `place`.
fn walk(value: &Value, steps: &[String], place: &str, places: &mut Vec<String>) {
    let Some((step, rest)) = steps.split_first() else {
        places.push(place.to_owned());
        return;
    };
    match value {
        Value::Object(members) => {
            for (name, member) in members {
                if step == "*" || step == name {
                    walk(member, rest, &below(place, name), places);
                }
            }
        }
        Value::Array(elements) => {
            for (n, element) in elements.iter().enumerate() {
                if step == "*" || *step == n.to_string() {
                    walk(element, rest, &below(place, &n.to_string()), places);
                }
            }
        }
        _ => {}
    }
}

fn below(place: &str, step: &str) -> String {
    format!("{place}/{}", step.replace('~', "~0").replace('/', "~1"))
}

/// What was found in a field that is left out of a comparison.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LeftOut {
    /// The output.
    pub file: String,
    pub field: String,
    /// The reason in the list.
    pub why: String,
    /// The number of places that the field stands for.
    pub places: usize,
    /// All pairs of values in these places, equal ones too.
    pub values: Vec<Pair>,
}

impl LeftOut {
    fn add(&mut self, reference: &str, found: &str, place: &str) {
        self.places += 1;
        let same = |pair: &&mut Pair| pair.reference == reference && pair.found == found;
        match self.values.iter_mut().find(same) {
            Some(pair) => pair.places += 1,
            None => self.values.push(Pair {
                reference: reference.to_owned(),
                found: found.to_owned(),
                first: place.to_owned(),
                places: 1,
            }),
        }
    }
}

/// The two values of a field that is left out, in full.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pair {
    pub reference: String,
    pub found: String,
    /// The first place with this pair, and the number of such places.
    pub first: String,
    pub places: usize,
}

impl Pair {
    /// The value of the reference and the one of the output as a message shows them: each on one
    /// line, and long ones cut so that the first difference is seen.
    pub fn shown(&self) -> (String, String) {
        let (reference, found) = (one_line(&self.reference), one_line(&self.found));
        if reference == found {
            let blanks = if self.reference == self.found {
                ""
            } else {
                " with other blanks"
            };
            return (shown(&reference), format!("{}{blanks}", shown(&found)));
        }
        let (found, reference) = shown_pair(&found, &reference);
        (reference, found)
    }
}

/// The outcome of a comparison.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Compared {
    /// One element for every field that the list leaves out.
    pub left_out: Vec<LeftOut>,
    /// The first place that differs, if there is one.
    pub different: Option<String>,
}

struct Comparison<'a> {
    but_for: &'a [ButFor],
    lines: bool,
    /// Whether a field was seen, in the references and in the outputs.
    seen: Vec<[bool; 2]>,
    left_out: Vec<LeftOut>,
}

/// Compares the file or folder `found`, which the list calls `name`, with `reference`. With
/// `lines` every line is a JSON text of its own. A field that is in no text is a difference:
/// the list is then wrong.
pub fn paths(
    reference: &Path,
    found: &Path,
    name: &str,
    but_for: &[ButFor],
    lines: bool,
) -> io::Result<Compared> {
    let left_out = |field: &ButFor| LeftOut {
        file: name.to_owned(),
        field: field.field.to_string(),
        why: field.why.clone(),
        places: 0,
        values: Vec::new(),
    };
    let mut comparison = Comparison {
        but_for,
        lines,
        seen: vec![[false; 2]; but_for.len()],
        left_out: but_for.iter().map(left_out).collect(),
    };
    let different = match (reference.is_dir(), found.is_dir()) {
        (false, false) => comparison.files(reference, found, "")?,
        (true, true) => comparison.folders(reference, found)?,
        _ => Err("one is a file and the other a folder".to_owned()),
    };
    let nowhere = || {
        but_for
            .iter()
            .zip(&comparison.seen)
            .find_map(|(field, seen)| {
                let n = seen.iter().position(|seen| !seen)?;
                let place = ["the reference", "the output"][n];
                Some(format!("the field {} is nowhere in {place}", field.field))
            })
    };
    let different = different.err().or_else(nowhere);
    Ok(Compared {
        left_out: comparison.left_out,
        different,
    })
}

impl Comparison<'_> {
    fn folders(&mut self, reference: &Path, found: &Path) -> io::Result<Result<(), String>> {
        let (wanted, given) = (files_below(reference)?, files_below(found)?);
        if let Some(name) = wanted
            .iter()
            .find(|name| given.binary_search(name).is_err())
        {
            return Ok(Err(format!("{name} is missing")));
        }
        if let Some(name) = given
            .iter()
            .find(|name| wanted.binary_search(name).is_err())
        {
            return Ok(Err(format!("{name} is not in the reference")));
        }
        for name in wanted {
            let file = format!("{name}: ");
            if let Err(place) = self.files(&reference.join(&name), &found.join(&name), &file)? {
                return Ok(Err(place));
            }
        }
        Ok(Ok(()))
    }

    fn files(
        &mut self,
        reference: &Path,
        found: &Path,
        file: &str,
    ) -> io::Result<Result<(), String>> {
        let (a, b) = (fs::metadata(reference)?, fs::metadata(found)?);
        if (a.dev(), a.ino()) == (b.dev(), b.ino()) {
            return Ok(Err(format!("{file}it is a link to the reference")));
        }
        Ok(self.texts(&fs::read(reference)?, &fs::read(found)?, file))
    }

    fn texts(&mut self, reference: &[u8], found: &[u8], file: &str) -> Result<(), String> {
        if self.but_for.is_empty() {
            if reference == found {
                return Ok(());
            }
            return Err(format!("{file}{}", first_difference(reference, found)));
        }
        let text = |bytes, which| {
            std::str::from_utf8(bytes).map_err(|error| format!("{file}{which} is no text: {error}"))
        };
        let (reference, found) = (
            text(reference, "the reference")?,
            text(found, "the output")?,
        );
        if !self.lines {
            return self.json(reference, found, file);
        }
        let (mut wanted, mut given) = (reference.split('\n'), found.split('\n'));
        for n in 1.. {
            let place = format!("{file}line {n}: ");
            match (wanted.next(), given.next()) {
                (None, None) => break,
                (Some(a), Some(b)) if a.is_empty() && b.is_empty() => {}
                (Some(a), Some(b)) if !a.is_empty() && !b.is_empty() => self.json(a, b, &place)?,
                (Some(a), _) if !a.is_empty() => return Err(format!("{place}missing")),
                _ => return Err(format!("{place}not in the reference")),
            }
        }
        Ok(())
    }

    fn json(&mut self, reference: &str, found: &str, file: &str) -> Result<(), String> {
        let found = &self.without_new(reference, found, file)?;
        let a = self
            .cut(reference, 0)
            .map_err(|error| format!("{file}the reference: {error}"))?;
        let b = self
            .cut(found, 1)
            .map_err(|error| format!("{file}the output: {error}"))?;
        if a.rest != b.rest {
            let place = if a.value == b.value {
                let bytes = first_difference(reference.as_bytes(), found.as_bytes());
                format!("{bytes}; read as JSON the two are equal")
            } else {
                first_value(&a, &b, "").unwrap_or_else(|| "the places that are left out".to_owned())
            };
            return Err(format!("{file}{place}"));
        }
        // The texts around the values are the same, so the places are the same in both.
        for (x, y) in a.left_out.iter().zip(&b.left_out) {
            self.leave_out(x.field, x.text, y.text, &format!("{file}{}", x.place))?;
        }
        Ok(())
    }

    /// Notes both values of field `n`, and holds that of the output against the list.
    fn leave_out(
        &mut self,
        n: usize,
        reference: &str,
        found: &str,
        place: &str,
    ) -> Result<(), String> {
        self.left_out[n].add(reference, found, place);
        let Some(value) = &self.but_for[n].value else {
            return Ok(());
        };
        let found = one_line(found);
        if found == *value {
            return Ok(());
        }
        let (found, value) = shown_pair(&found, value);
        Err(format!("{place}: {found}, and the list says {value}"))
    }

    /// The output without the members that the list calls new. The reference must have none, and
    /// in the output no object may lack one.
    fn without_new<'t>(
        &mut self,
        reference: &str,
        found: &'t str,
        file: &str,
    ) -> Result<Cow<'t, str>, String> {
        let mut text = Cow::Borrowed(found);
        for (n, by) in self.but_for.iter().enumerate().filter(|(_, by)| by.new) {
            let parse = |text: &str, which| {
                json_strict::parse(text).map_err(|error| format!("{file}{which}: {error}"))
            };
            let value = parse(reference, "the reference")?;
            if let Some(place) = by.field.places(&value).first() {
                return Err(format!(
                    "{file}{place} is no new member, the reference has it"
                ));
            }
            self.seen[n][0] = true;
            let value = parse(&text, "the output")?;
            if let Some(place) = by.field.missing(&value) {
                return Err(format!(
                    "{file}{place} is missing, and the list calls it new"
                ));
            }
            let stated = self.but_for.iter().filter(|by| by.value.is_some());
            let stated = stated
                .flat_map(|by| by.field.places(&value))
                .collect::<Vec<_>>();
            for place in by.field.places(&value) {
                let inside = format!("{place}/");
                if let Some(inner) = stated.iter().find(|inner| inner.starts_with(&inside)) {
                    return Err(format!("{file}{}", left_out_with_another(inner)));
                }
                let (rest, value) = without_member(&text, &place)
                    .ok_or_else(|| format!("{file}{place} is no member of an object"))?;
                self.seen[n][1] = true;
                self.leave_out(n, "nothing", value, &format!("{file}{place}"))?;
                text = Cow::Owned(rest);
            }
        }
        Ok(text)
    }

    /// The text without the values of the fields that may differ.
    fn cut<'t>(&mut self, text: &'t str, side: usize) -> Result<Cut<'t>, String> {
        let value = json_strict::parse(text).map_err(|error| error.to_string())?;
        let mut places = Vec::new();
        for (n, (field, seen)) in self.but_for.iter().zip(&mut self.seen).enumerate() {
            let found = field.field.places(&value);
            seen[side] |= !found.is_empty();
            places.extend(found.into_iter().map(|place| (n, place)));
        }
        let pointers = places
            .iter()
            .map(|(_, place)| place.as_str())
            .collect::<Vec<_>>();
        let (value, ranges) =
            json_strict::parse_located(text, &pointers).map_err(|error| error.to_string())?;
        let mut found = ranges
            .into_iter()
            .zip(places)
            .map(|(range, (field, place))| range.map(|range| (range, field, place)))
            .collect::<Option<Vec<(Range<usize>, usize, String)>>>()
            .ok_or("a field has no place in the text")?;
        // An outer field first: the fields inside it are left out with it.
        found.sort_by_key(|(range, ..)| (range.start, usize::MAX - range.end));
        let mut cut = Cut {
            value,
            rest: Vec::new(),
            left_out: Vec::new(),
        };
        let mut end = 0;
        for (range, field, place) in found {
            if range.start < end {
                if self.but_for[field].value.is_some() {
                    return Err(left_out_with_another(&place));
                }
                continue;
            }
            cut.rest.push(&text[end..range.start]);
            cut.left_out.push(CutValue {
                field,
                place,
                text: &text[range.clone()],
            });
            end = range.end;
        }
        cut.rest.push(&text[end..]);
        Ok(cut)
    }
}

/// A value that the list states would not be looked at.
fn left_out_with_another(place: &str) -> String {
    format!("{place} has a value in the list, and is left out with another field")
}

struct Cut<'t> {
    value: Value,
    /// The pieces of the text between the values that are left out.
    rest: Vec<&'t str>,
    left_out: Vec<CutValue<'t>>,
}

struct CutValue<'t> {
    /// The position of the field in the list.
    field: usize,
    place: String,
    text: &'t str,
}

/// The JSON text without the member `place` of an object and without its comma, and the value.
fn without_member<'t>(text: &'t str, place: &str) -> Option<(String, &'t str)> {
    let (_, ranges) = json_strict::parse_located(text, &[place]).ok()?;
    let value = ranges.into_iter().next()??;
    let name = text[..value.start].trim_end().strip_suffix(':')?;
    let name = name.trim_end().strip_suffix('"')?;
    // The quote that opens the name is the last one without a backslash that belongs to it.
    let is_free = |n: &usize| (n - name[..*n].trim_end_matches('\\').len()).is_multiple_of(2);
    let start = name.rmatch_indices('"').map(|(n, _)| n).find(is_free)?;
    let (before, after) = (&text[..start], &text[value.end..]);
    let rest = match (
        before.trim_end().strip_suffix(','),
        after.trim_start().strip_prefix(','),
    ) {
        (Some(before), _) => format!("{before}{after}"),
        (None, Some(after)) => format!("{before}{}", after.trim_start()),
        (None, None) => format!("{before}{after}"),
    };
    Some((rest, &text[value]))
}

/// The first value that differs and is in no field that is left out.
fn first_value(a: &Cut, b: &Cut, place: &str) -> Option<String> {
    if a.left_out
        .iter()
        .chain(&b.left_out)
        .any(|value| value.place == place)
    {
        return None;
    }
    let (x, y) = (a.value.pointer(place)?, b.value.pointer(place)?);
    let steps = |value: &Value| match value {
        Value::Object(members) => members.keys().cloned().collect::<Vec<_>>(),
        Value::Array(elements) => (0..elements.len()).map(|n| n.to_string()).collect(),
        _ => Vec::new(),
    };
    let same_kind = (x.is_object() && y.is_object()) || (x.is_array() && y.is_array());
    if !same_kind {
        let name = if place.is_empty() {
            "the whole text"
        } else {
            place
        };
        return (x != y).then(|| {
            let (found, reference) = shown_pair(&y.to_string(), &x.to_string());
            format!("{name}: {found}, not {reference}")
        });
    }
    for step in steps(x) {
        let place = below(place, &step);
        if b.value.pointer(&place).is_none() {
            return Some(format!("{place} is missing"));
        }
        if let Some(found) = first_value(a, b, &place) {
            return Some(found);
        }
    }
    steps(y)
        .iter()
        .map(|step| below(place, step))
        .find(|place| a.value.pointer(place).is_none())
        .map(|place| format!("{place} is not in the reference"))
}

/// The line and the column of the first byte that differs.
fn first_difference(reference: &[u8], found: &[u8]) -> String {
    let same = reference
        .iter()
        .zip(found)
        .take_while(|(a, b)| a == b)
        .count();
    let line = 1 + reference[..same]
        .iter()
        .filter(|byte| **byte == b'\n')
        .count();
    let start = reference[..same]
        .iter()
        .rposition(|byte| *byte == b'\n')
        .map_or(0, |n| n + 1);
    let rest = |bytes: &[u8]| {
        let end = bytes.len().min(same + 4 * SHOWN);
        shown(
            String::from_utf8_lossy(&bytes[same..end])
                .split('\n')
                .next()
                .unwrap_or(""),
        )
    };
    format!(
        "line {line}, column {}: {:?}, not {:?}",
        same - start + 1,
        rest(found),
        rest(reference)
    )
}

/// Two different values as a message shows them: long ones from a little before the first
/// character that differs.
fn shown_pair(found: &str, reference: &str) -> (String, String) {
    let same = found
        .chars()
        .zip(reference.chars())
        .take_while(|(a, b)| a == b)
        .count();
    let start = same.saturating_sub(SHOWN / 4);
    if same < SHOWN / 2 {
        return (shown(found), shown(reference));
    }
    let from = |text: &str| {
        let rest = text.chars().skip(start).collect::<String>();
        format!("...{}", shown(&rest))
    };
    (
        format!("{} (from character {})", from(found), start + 1),
        from(reference),
    )
}

/// A JSON text on one line: a line break and the blanks around it become one blank. No value
/// changes, for a text in quotes holds no line break.
fn one_line(text: &str) -> String {
    text.lines().map(str::trim).collect::<Vec<_>>().join(" ")
}

/// The first characters of a value.
pub(crate) fn shown(text: &str) -> String {
    shown_to(text, SHOWN)
}

/// The first `most` characters of `text`.
pub(crate) fn shown_to(text: &str, most: usize) -> String {
    match text.char_indices().nth(most) {
        Some((end, _)) => format!("{}...", &text[..end]),
        None => text.to_owned(),
    }
}
