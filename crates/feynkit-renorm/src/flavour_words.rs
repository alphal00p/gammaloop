//! Flavour words of an index model with declared generation spaces: the typed letters read from the model, the
//! canonical FLAVOUR FACTOR of a product (powers of the generation dimension, open chains, cyclic traces), its one
//! print form and its parser, composition, the map to one family and the evaluation over `GF(p)` at a numeric dimension
//! (for checks).
//!
//! Why a module of its own and not an extension of [`crate::flavour`]: that module's algebra is built from the
//! port's specification (`spec::Model`, an integer number of generations, words sampled for independence); this one
//! reads the DECLARED tensors of the index model, has symbolic powers `N_g^k` and a parser. It reuses
//! [`flavour::Letter`], [`flavour::Structure`] and its print form and [`flavour::canonical_trace`], so that there is
//! ONE spelling of words in the crate.
//!
//! # Letters
//! A letter is a declared tensor whose slots all lie in the FLAVOUR spaces the caller names (the spaces of the
//! model's flavour group), with exactly two slots, read as a matrix: slot 0 the ROW, slot 1 the COLUMN. Its
//! conjugate must be another tensor with `perm [1, 0]` and factor `1` (`conj(y(i,j)) = y_dag(j,i)`: the conjugate
//! IS the adjoint). Of such a pair the tensor that DECLARES the relation in the model is the letter `y` (name =
//! its tensor name), the other (relation derived) the letter `y^dag`; a pair where both declare it is refused (the
//! base would be a choice). Every flavour space has a ROLE, declared by the caller (from the flavour group's labels:
//! `Xbar`, the space of a field's conjugate, a leg that transforms like `fbar`, is a chain START, [`Role::Start`];
//! `X`, the field's space, a leg like `f`, a chain END, [`Role::End`]); a letter's row must be a start space and its
//! column an end space, else the alphabet is refused. Adjacent letters `l_k l_(k+1)` compose iff the column space of `l_k` is DUAL to the
//! row space of `l_(k+1)` (a summed label joins a space and its dual).
//!
//! # The flavour factor and its text
//! `prod_s s^k_s` (closed index loops on flavour spaces of symbolic dimension `s`, e.g. `N_g`) times chains
//! `[w]_(i,j)` (from the `i`-th start label to the `j`-th end label of the class, both 0-based in class leg order;
//! `1` the empty word, the identity) times traces `Tr(w)` (a closed non-empty word, written as its smallest
//! rotation; letter order `(name, dagger)`, unadjoint first). Text: the powers `s^k` (`k >= 1`, always with its
//! exponent, symbols in byte order), then the chains sorted by `i`, then the traces sorted, separated by ONE space;
//! the trivial factor is `1`. Example: `N_g^2 [y_u^dag y_d y_d^dag]_(0,0) Tr(y_e y_e^dag) Tr(y_u y_u^dag)`.
//! [`FlavourFactor::parse`] refuses a text that is not the canonical print of what it parses to
//! (`flavour_not_canonical`), so equal factors have equal bytes and a text is compared only through this parser.
//!
//! Refusals by name: [`SYNTAX`], [`NOT_CANONICAL`], [`UNKNOWN_LETTER`], [`TYPE`], [`ALPHABET`], [`MIXED`], [`LABELS`],
//! [`EVALUATION`], [`OVERFLOW`]. No input panics: a symbol written twice is not canonical, a sum of powers beyond `u32`
//! is refused.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use thiserror::Error;

pub use crate::flavour::{Letter, Role, Structure, Word, canonical_trace};

use crate::exact::PrimeField;
use crate::index_model::{Dim, Qi};
use crate::networks::contract::Arr;

/// A text that does not parse.
pub const SYNTAX: &str = "flavour_syntax";
/// A text that parses but is not the canonical print of its factor.
pub const NOT_CANONICAL: &str = "flavour_not_canonical";
/// A letter the alphabet does not have.
pub const UNKNOWN_LETTER: &str = "flavour_unknown_letter";
/// Letters that do not compose, a trace that does not close, a chain on the wrong spaces.
pub const TYPE: &str = "flavour_type";
/// The model's flavour tensors do not form an alphabet.
pub const ALPHABET: &str = "flavour_alphabet";
/// A tensor (or factor) with slots in flavour spaces and in other spaces.
pub const MIXED: &str = "flavour_mixed_factor";
/// Chain labels used twice, missing, or out of range.
pub const LABELS: &str = "flavour_labels";
/// An evaluation without its tables or dimensions, or with shapes that disagree.
pub const EVALUATION: &str = "flavour_evaluation";
/// A power of a dimension symbol or a letter count beyond `u32` (refused, never a panic).
pub const OVERFLOW: &str = "flavour_overflow";

/// A refusal of the words library, by name.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
#[error("refused [{name}]: {detail}")]
pub struct WordsRefusal {
    /// The name (one of the constants of this module).
    pub name: &'static str,
    /// What was refused.
    pub detail: String,
}

fn refuse(name: &'static str, detail: impl Into<String>) -> WordsRefusal {
    WordsRefusal {
        name,
        detail: detail.into(),
    }
}

fn word_text(w: &[Letter]) -> String {
    if w.is_empty() {
        "1".into()
    } else {
        w.iter()
            .map(|l| format!("{}{}", l.name, if l.dagger { "^dag" } else { "" }))
            .collect::<Vec<_>>()
            .join(" ")
    }
}

// ------------------------------------------------------------------------------------------ the flavour factor

/// The flavour factor of a product: powers of the generation dimension symbols, open chains, cyclic traces.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct FlavourFactor {
    /// Dimension symbol -> power (`>= 1`), from closed index loops on flavour spaces.
    pub powers: BTreeMap<String, u32>,
    /// Chains `(start label, word, end label)` and traces.
    pub structure: Structure,
}

impl FlavourFactor {
    /// The trivial factor `1`.
    pub fn one() -> Self {
        Self::default()
    }

    /// Whether it is `1`.
    pub fn is_one(&self) -> bool {
        self.powers.is_empty() && self.structure.chains.is_empty() && self.structure.traces.is_empty()
    }

    /// The number of letters.
    pub fn degree(&self) -> usize {
        self.structure.degree()
    }

    /// Every letter, chains first.
    pub fn letters(&self) -> impl Iterator<Item = &Letter> {
        self.structure
            .chains
            .iter()
            .flat_map(|(_, w, _)| w.iter())
            .chain(self.structure.traces.iter().flatten())
    }

    /// The canonical form: zero powers dropped, chains sorted by start label, traces as smallest rotations and
    /// sorted. Refused: a start or an end label used by two chains (`flavour_labels`), an empty trace (it is a
    /// power of a dimension symbol; `flavour_not_canonical`).
    pub fn canonical(mut self) -> Result<Self, WordsRefusal> {
        self.powers.retain(|_, k| *k > 0);
        self.structure.chains.sort();
        let starts: BTreeSet<usize> = self.structure.chains.iter().map(|c| c.0).collect();
        let ends: BTreeSet<usize> = self.structure.chains.iter().map(|c| c.2).collect();
        if starts.len() != self.structure.chains.len() || ends.len() != self.structure.chains.len() {
            return Err(refuse(LABELS, format!("{self}: a start or an end label carries two chains")));
        }
        if self.structure.traces.iter().any(Vec::is_empty) {
            return Err(refuse(NOT_CANONICAL, "an empty trace (it is written as a power of the dimension symbol)"));
        }
        let mut traces: Vec<Word> = self.structure.traces.iter().map(|t| canonical_trace(t)).collect();
        traces.sort();
        self.structure.traces = traces;
        Ok(self)
    }

    /// Whether the factor is in canonical form.
    pub fn is_canonical(&self) -> bool {
        self.clone().canonical().is_ok_and(|c| &c == self)
    }

    /// The product of two factors (labels of their chains disjoint), canonical.
    pub fn mul(&self, other: &Self) -> Result<Self, WordsRefusal> {
        let mut out = self.clone();
        for (s, k) in &other.powers {
            let e = out.powers.entry(s.clone()).or_insert(0);
            *e = e
                .checked_add(*k)
                .ok_or_else(|| refuse(OVERFLOW, format!("{s}^{e} times {s}^{k}: the power exceeds u32")))?;
        }
        out.structure.chains.extend(other.structure.chains.iter().cloned());
        out.structure.traces.extend(other.structure.traces.iter().cloned());
        out.canonical()
    }

    /// Parses the canonical text; refuses a text that does not parse (`flavour_syntax`) or is not the canonical
    /// print of what it parses to (`flavour_not_canonical`). Untyped: see [`Alphabet::parse`] for the typed
    /// reader.
    pub fn parse(text: &str) -> Result<Self, WordsRefusal> {
        let raw = parse_items(text)?;
        let canonical = raw.canonical()?;
        let printed = canonical.to_string();
        if printed != text {
            return Err(refuse(NOT_CANONICAL, format!("{text:?} is not canonical; its canonical print is {printed:?}")));
        }
        Ok(canonical)
    }
}

impl fmt::Display for FlavourFactor {
    /// `N_g^2 [y_u^dag y_d]_(0,0) Tr(y_e y_e^dag)`; `1` when trivial.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut parts: Vec<String> = self.powers.iter().map(|(s, k)| format!("{s}^{k}")).collect();
        if !(self.structure.chains.is_empty() && self.structure.traces.is_empty()) {
            parts.push(self.structure.to_string());
        }
        if parts.is_empty() {
            f.write_str("1")
        } else {
            f.write_str(&parts.join(" "))
        }
    }
}

fn is_name(s: &str) -> bool {
    let mut c = s.chars();
    matches!(c.next(), Some(x) if x.is_ascii_alphabetic() || x == '_')
        && c.all(|x| x.is_ascii_alphanumeric() || x == '_')
}

/// A non-negative integer without a leading zero.
fn read_index(s: &str, text: &str) -> Result<usize, WordsRefusal> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) || (s.len() > 1 && s.starts_with('0')) {
        return Err(refuse(SYNTAX, format!("{text:?}: {s:?} is not an index")));
    }
    s.parse().map_err(|_| refuse(SYNTAX, format!("{text:?}: {s:?} out of range")))
}

fn read_word(s: &str, text: &str) -> Result<Word, WordsRefusal> {
    if s == "1" {
        return Ok(Vec::new());
    }
    s.split(' ')
        .map(|tok| {
            let (name, dagger) = match tok.strip_suffix("^dag") {
                Some(n) => (n, true),
                None => (tok, false),
            };
            if !is_name(name) {
                return Err(refuse(SYNTAX, format!("{text:?}: {tok:?} is not a letter")));
            }
            Ok(Letter {
                name: name.to_owned(),
                dagger,
            })
        })
        .collect()
}

/// The items of a text in their written order (syntax only).
fn parse_items(text: &str) -> Result<FlavourFactor, WordsRefusal> {
    let mut out = FlavourFactor::one();
    if text == "1" {
        return Ok(out);
    }
    let mut rest = text;
    loop {
        if rest.is_empty() || rest.starts_with(' ') {
            return Err(refuse(SYNTAX, format!("{text:?}: an empty item")));
        }
        let consumed;
        if let Some(after) = rest.strip_prefix('[') {
            let close = after
                .find("]_(")
                .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: a chain without ]_(")))?;
            let word = read_word(&after[..close], text)?;
            let tail = &after[close + 3..];
            let end = tail
                .find(')')
                .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: a chain without its labels")))?;
            let (i, j) = tail[..end]
                .split_once(',')
                .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: chain labels not (i,j)")))?;
            out.structure.chains.push((read_index(i, text)?, word, read_index(j, text)?));
            consumed = 1 + close + 3 + end + 1;
        } else if let Some(after) = rest.strip_prefix("Tr(") {
            let close = after
                .find(')')
                .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: a trace without )")))?;
            let word = read_word(&after[..close], text)?;
            if word.is_empty() {
                return Err(refuse(NOT_CANONICAL, format!("{text:?}: Tr(1) is written as a power of the dimension")));
            }
            out.structure.traces.push(word);
            consumed = 3 + close + 1;
        } else {
            let tok = rest.split(' ').next().expect("a token");
            let (s, k) = tok
                .split_once('^')
                .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: {tok:?} is not a power, a chain or a trace")))?;
            if !is_name(s) {
                return Err(refuse(SYNTAX, format!("{text:?}: {s:?} is not a symbol")));
            }
            let k = read_index(k, text)?;
            if k == 0 {
                return Err(refuse(NOT_CANONICAL, format!("{text:?}: a power 0 is not written")));
            }
            let k = u32::try_from(k).map_err(|_| refuse(SYNTAX, format!("{text:?}: power out of range")))?;
            if out.powers.insert(s.to_owned(), k).is_some() {
                return Err(refuse(NOT_CANONICAL, format!("{text:?}: the symbol {s} written twice (one power per symbol)")));
            }
            consumed = tok.len();
        }
        rest = &rest[consumed..];
        if rest.is_empty() {
            return Ok(out);
        }
        rest = rest
            .strip_prefix(' ')
            .ok_or_else(|| refuse(SYNTAX, format!("{text:?}: items not separated by one space")))?;
    }
}

// ------------------------------------------------------------------------------------------ the alphabet

/// The type of a letter: its tensor, row space and column space.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LetterType {
    /// The declared tensor the letter denotes (`y_u` for `y_u`, `y_u_dag` for `y_u^dag`).
    pub tensor: String,
    /// The space of slot 0 (the row).
    pub row: String,
    /// The space of slot 1 (the column).
    pub column: String,
}

/// A flavour space as the alphabet reads it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlavourSpace {
    /// Its dual.
    pub dual: String,
    /// Its dimension.
    pub dim: Dim,
    /// `Start` for the space of a field's conjugate (a leg like `fbar`, label `Xbar` of the flavour group), `End`
    /// for the space of the field (a leg like `f`, label `X`).
    pub role: Role,
}

/// A declared tensor as the alphabet reads it: name, slot spaces, its conjugation relation
/// `(target, perm, factor, declared on this tensor)`.
#[derive(Clone, Debug)]
pub struct TensorDecl {
    /// The name.
    pub name: String,
    /// The slot spaces.
    pub slots: Vec<String>,
    /// The conjugation relation, declared or derived.
    pub conjugate: Option<(String, Vec<usize>, Qi, bool)>,
}

/// The typed letters of a model and its flavour spaces.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Alphabet {
    /// Letter -> type.
    pub letters: BTreeMap<Letter, LetterType>,
    /// Tensor -> letter.
    pub tensors: BTreeMap<String, Letter>,
    /// Flavour space -> its reading.
    pub spaces: BTreeMap<String, FlavourSpace>,
}

impl Alphabet {
    /// The alphabet of the flavour spaces `spaces` (each with its dual, dimension and role) and the declared
    /// tensors. Refused: a space whose dual is not a flavour space of the other role and the same dimension.
    pub fn new(spaces: &BTreeMap<String, FlavourSpace>, tensors: &[TensorDecl]) -> Result<Self, WordsRefusal> {
        let mut out = Alphabet::default();
        for (name, sp) in spaces {
            match spaces.get(&sp.dual) {
                Some(d) if d.dual == *name && d.role != sp.role && d.dim == sp.dim => {}
                _ => {
                    return Err(refuse(
                        ALPHABET,
                        format!("flavour space {name}: its dual {} is not its pair of the other role", sp.dual),
                    ));
                }
            }
        }
        out.spaces = spaces.clone();
        let by_name: BTreeMap<&str, &TensorDecl> = tensors.iter().map(|t| (t.name.as_str(), t)).collect();
        for t in tensors {
            let in_flavour = t.slots.iter().filter(|s| spaces.contains_key(*s)).count();
            if in_flavour == 0 {
                continue;
            }
            if in_flavour != t.slots.len() {
                return Err(refuse(MIXED, format!("tensor {}: slots {:?} mix flavour and other spaces", t.name, t.slots)));
            }
            if t.slots.len() != 2 {
                return Err(refuse(ALPHABET, format!("tensor {}: {} slots (a letter has two)", t.name, t.slots.len())));
            }
            let Some((target, perm, factor, declared)) = &t.conjugate else {
                return Err(refuse(ALPHABET, format!("tensor {}: no conjugate (a matrix without its adjoint)", t.name)));
            };
            if target == &t.name {
                return Err(refuse(ALPHABET, format!("tensor {}: its own conjugate (a hermitian matrix)", t.name)));
            }
            if perm != &[1, 0] || !factor.is_one() {
                return Err(refuse(
                    ALPHABET,
                    format!("tensor {}: conjugate {target} with perm {perm:?} and factor {factor} is not its adjoint", t.name),
                ));
            }
            let u = by_name
                .get(target.as_str())
                .ok_or_else(|| refuse(ALPHABET, format!("tensor {}: conjugate {target} not declared", t.name)))?;
            let u_declared = u.conjugate.as_ref().map(|c| c.3);
            let base = match (declared, u_declared) {
                (true, Some(false)) => t.name.clone(),
                (false, Some(true)) => target.clone(),
                (true, Some(true)) => {
                    return Err(refuse(
                        ALPHABET,
                        format!("tensors {} and {target} both declare their conjugate: which is the letter is not decided", t.name),
                    ));
                }
                _ => return Err(refuse(ALPHABET, format!("tensor {}: no declared conjugation relation with {target}", t.name))),
            };
            let letter = Letter {
                name: base.clone(),
                dagger: base != t.name,
            };
            let ty = LetterType {
                tensor: t.name.clone(),
                row: t.slots[0].clone(),
                column: t.slots[1].clone(),
            };
            if out.spaces[&ty.row].role != Role::Start || out.spaces[&ty.column].role != Role::End {
                return Err(refuse(
                    ALPHABET,
                    format!(
                        "tensor {}: row {} and column {} are not a conjugate's space and a field's space",
                        t.name, ty.row, ty.column
                    ),
                ));
            }
            out.tensors.insert(t.name.clone(), letter.clone());
            out.letters.insert(letter, ty);
        }
        // the adjoint of every letter is typed as the adjoint (column/row swapped and dualised)
        for (l, ty) in &out.letters {
            let adj = Letter {
                name: l.name.clone(),
                dagger: !l.dagger,
            };
            let a = out
                .letters
                .get(&adj)
                .ok_or_else(|| refuse(ALPHABET, format!("letter {}: no adjoint", word_text(std::slice::from_ref(l)))))?;
            if a.row != out.spaces[&ty.column].dual || a.column != out.spaces[&ty.row].dual {
                return Err(refuse(ALPHABET, format!("letters {} and its adjoint are not typed as adjoints", l.name)));
            }
        }
        Ok(out)
    }

    /// The dimension symbols of the flavour spaces.
    pub fn dimension_symbols(&self) -> BTreeSet<String> {
        self.spaces
            .values()
            .filter_map(|s| match &s.dim {
                Dim::Symbol(x) => Some(x.clone()),
                Dim::Int(_) => None,
            })
            .collect()
    }

    /// The type of a letter (`flavour_unknown_letter`).
    pub fn letter_type(&self, l: &Letter) -> Result<&LetterType, WordsRefusal> {
        self.letters
            .get(l)
            .ok_or_else(|| refuse(UNKNOWN_LETTER, format!("letter {}", word_text(std::slice::from_ref(l)))))
    }

    fn dual(&self, space: &str) -> &str {
        &self.spaces[space].dual
    }

    /// The (row space, column space) of a non-empty word whose letters compose; `None` for the empty word.
    pub fn word_type(&self, w: &[Letter]) -> Result<Option<(String, String)>, WordsRefusal> {
        let Some(first) = w.first() else { return Ok(None) };
        let mut cur = self.letter_type(first)?;
        let row = cur.row.clone();
        for l in &w[1..] {
            let next = self.letter_type(l)?;
            if self.dual(&cur.column) != next.row {
                return Err(refuse(
                    TYPE,
                    format!("word {}: column {} does not meet row {}", word_text(w), cur.column, next.row),
                ));
            }
            cur = next;
        }
        Ok(Some((row, cur.column.clone())))
    }

    /// The product `a b` of two words, refused when the column of `a` does not meet the row of `b`.
    pub fn compose(&self, a: &[Letter], b: &[Letter]) -> Result<Word, WordsRefusal> {
        self.word_type(a)?;
        self.word_type(b)?;
        let mut w = a.to_vec();
        w.extend_from_slice(b);
        self.word_type(&w)?;
        Ok(w)
    }

    /// Checks a factor against the alphabet: every letter known, every word composing, every trace closed, every
    /// power on a dimension symbol of the flavour spaces; with the spaces of the class's start and end labels
    /// (`labels = Some((starts, ends))`), every label carries exactly one chain and every chain sits on its labels'
    /// spaces (a word from the row of its start to the column of its end; the empty word from a start space to
    /// its dual).
    pub fn check(&self, f: &FlavourFactor, labels: Option<(&[String], &[String])>) -> Result<(), WordsRefusal> {
        let symbols = self.dimension_symbols();
        if let Some(s) = f.powers.keys().find(|s| !symbols.contains(*s)) {
            return Err(refuse(TYPE, format!("{f}: {s} is not the dimension of a flavour space")));
        }
        for t in &f.structure.traces {
            let (row, column) = self
                .word_type(t)?
                .ok_or_else(|| refuse(NOT_CANONICAL, format!("{f}: an empty trace")))?;
            if self.dual(&column) != row {
                return Err(refuse(TYPE, format!("{f}: Tr({}) does not close", word_text(t))));
            }
        }
        for (_, w, _) in &f.structure.chains {
            self.word_type(w)?;
        }
        let Some((starts, ends)) = labels else { return Ok(()) };
        let n = f.structure.chains.len();
        let used_s: BTreeSet<usize> = f.structure.chains.iter().map(|c| c.0).collect();
        let used_e: BTreeSet<usize> = f.structure.chains.iter().map(|c| c.2).collect();
        if n != starts.len() || n != ends.len() || used_s.len() != n || used_e.len() != n {
            return Err(refuse(
                LABELS,
                format!("{f}: {n} chains for {} start and {} end labels", starts.len(), ends.len()),
            ));
        }
        for (i, w, j) in &f.structure.chains {
            let (Some(s), Some(e)) = (starts.get(*i), ends.get(*j)) else {
                return Err(refuse(LABELS, format!("{f}: chain ({i},{j}) out of range")));
            };
            let ok = match self.word_type(w)? {
                Some((row, column)) => &row == s && &column == e,
                None => self.spaces.get(s).is_some_and(|x| &x.dual == e),
            };
            if !ok {
                return Err(refuse(TYPE, format!("{f}: chain [{}]_({i},{j}) is not from {s} to {e}", word_text(w))));
            }
        }
        Ok(())
    }

    /// Parses a canonical text and checks it against the alphabet (without labels).
    pub fn parse(&self, text: &str) -> Result<FlavourFactor, WordsRefusal> {
        let f = FlavourFactor::parse(text)?;
        self.check(&f, None)?;
        Ok(f)
    }

    /// The map to one family: every power of a dimension symbol -> 1, every chain's identity -> 1, every letter `y`
    /// and `y^dag` -> the real scalar named `y` (the name of the letter): the monomial scalar -> power. Words that
    /// coincide at one family stay separate in every factor; this map is for the comparison with the one-family
    /// model only.
    pub fn to_one_family(&self, f: &FlavourFactor) -> Result<BTreeMap<String, u32>, WordsRefusal> {
        self.check(f, None)?;
        let mut out: BTreeMap<String, u32> = BTreeMap::new();
        for l in f.letters() {
            let e = out.entry(l.name.clone()).or_insert(0);
            *e = e
                .checked_add(1)
                .ok_or_else(|| refuse(OVERFLOW, format!("{f}: more than u32 letters {}", l.name)))?;
        }
        Ok(out)
    }

    /// The value of a factor over `GF(p)` as an array of shape `shape`: chain `(i, w, j)` puts the matrix of `w`
    /// on axes `(starts[i], ends[j])`; `symbols` gives each dimension symbol its number, `tables` each letter's
    /// TENSOR its `[row, column]` table (`y_u_dag`'s for `y_u^dag`). Every axis must carry one chain end.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate(
        &self,
        f: &FlavourFactor,
        field: &PrimeField,
        symbols: &BTreeMap<String, u64>,
        tables: &BTreeMap<String, Arr>,
        starts: &[usize],
        ends: &[usize],
        shape: &[usize],
    ) -> Result<Arr, WordsRefusal> {
        let ev = |d: String| refuse(EVALUATION, d);
        let mut scalar = 1u64;
        for (s, k) in &f.powers {
            let n = symbols.get(s).ok_or_else(|| ev(format!("no value of {s}")))?;
            scalar = field.mul(scalar, field.pow(*n % field.p(), u64::from(*k)));
        }
        let matrix = |w: &[Letter], size: usize| -> Result<Vec<Vec<u64>>, WordsRefusal> {
            let mut m: Vec<Vec<u64>> = (0..size).map(|r| (0..size).map(|c| u64::from(r == c)).collect()).collect();
            for l in w {
                let ty = self.letter_type(l)?;
                let t = tables.get(&ty.tensor).ok_or_else(|| ev(format!("no table of {}", ty.tensor)))?;
                let have = m.first().map_or(size, Vec::len);
                if t.dims.len() != 2 || t.dims[0] != have {
                    return Err(ev(format!("table of {} has shape {:?}, {have} rows wanted", ty.tensor, t.dims)));
                }
                let cols = t.dims[1];
                m = m
                    .iter()
                    .map(|row| {
                        (0..cols)
                            .map(|c| (0..row.len()).fold(0, |acc, k| field.add(acc, field.mul(row[k], t.get(&[k, c])))))
                            .collect()
                    })
                    .collect();
            }
            Ok(m)
        };
        let space_dim = |space: &str| -> Result<usize, WordsRefusal> {
            match &self.spaces.get(space).ok_or_else(|| ev(format!("space {space}")))?.dim {
                Dim::Int(n) => Ok(*n as usize),
                Dim::Symbol(s) => symbols.get(s).map(|n| *n as usize).ok_or_else(|| ev(format!("no value of {s}"))),
            }
        };
        for t in &f.structure.traces {
            let (row, _) = self.word_type(t)?.ok_or_else(|| ev("an empty trace".into()))?;
            let m = matrix(t, space_dim(&row)?)?;
            let tr = (0..m.len()).fold(0, |acc, k| field.add(acc, m[k][k]));
            scalar = field.mul(scalar, tr);
        }
        let mut chains = Vec::new();
        let mut covered = BTreeSet::new();
        for (i, w, j) in &f.structure.chains {
            let (Some(a), Some(b)) = (starts.get(*i), ends.get(*j)) else {
                return Err(ev(format!("chain ({i},{j}) without its axes")));
            };
            if *a >= shape.len() || *b >= shape.len() || !covered.insert(*a) || !covered.insert(*b) {
                return Err(ev(format!("chain ({i},{j}) on axes {a}, {b} of shape {shape:?}")));
            }
            let m = matrix(w, shape[*a])?;
            let cols = m.first().map_or(shape[*a], Vec::len);
            if m.len() != shape[*a] || cols != shape[*b] {
                return Err(ev(format!("chain ({i},{j}): a {}x{cols} matrix on axes of {} and {}", m.len(), shape[*a], shape[*b])));
            }
            chains.push((*a, *b, m));
        }
        if covered.len() != shape.len() {
            return Err(ev(format!("axes {shape:?}: {} carry no chain end", shape.len() - covered.len())));
        }
        let mut out = Arr::zeros(shape);
        let mut idx = vec![0usize; shape.len()];
        for k in 0..out.data.len() {
            let v = chains.iter().fold(scalar, |acc, (a, b, m)| field.mul(acc, m[idx[*a]][idx[*b]]));
            out.data[k] = v;
            for ax in (0..shape.len()).rev() {
                idx[ax] += 1;
                if idx[ax] < shape[ax] {
                    break;
                }
                idx[ax] = 0;
            }
        }
        Ok(out)
    }
}
