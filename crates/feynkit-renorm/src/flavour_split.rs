//! The flavour split of a model with a symbolic multiplicity `N_g`.
//!
//! A density of the port model `sm_ng` carries its flavour as flavour labels
//! on the generation slots of the flavoured occurrences (the last slot),
//! the matrix heads `y_x(row, column)` and `conj(y_x(..))` (the adjoint
//! letter: `conj(y(b, a))` is `y^dag` from `a` to `b`), Kronecker deltas of
//! flavour labels and powers of the parameter `N_g`. [`flavour_split`] reads
//! every monomial as
//!
//! ```text
//! (flavour-free monomial) x N_g^k x (open chains from start to end labels) x (cyclic traces)
//! ```
//!
//! and returns the map {canonical flavour factor: flavour-free density}
//! ([`FlavourSplit`]). The key is the words library's [`FlavourFactor`] (the
//! power of `N_g` included); its text is the ONE print form of
//! [`crate::flavour_words`] (`N_g^2 [y_u^dag y_d]_(0,0) Tr(y_e y_e^dag)`) and is
//! read back only through that library's parser ([`FlavourSplit::from_texts`]).
//! A chain `[w]_(i,j)` runs from the `i`-th START occurrence (a leg like `fbar`)
//! to the `j`-th END occurrence (like `f`), both counted in the monomial's
//! occurrence order, as [`crate::bases::attach`] reads them.
//!
//! The flavour-free density keeps the flavoured occurrences with their slot;
//! the slot of the `i`-th start occurrence carries the FREE label
//! `flav(`[`START_LABEL`]` + i)`, of the `j`-th end occurrence
//! `flav(`[`END_LABEL`]` + j)`. [`flavour_join`] is the inverse: it multiplies
//! every piece by the tensor of its key on those labels
//! ([`crate::bases::flavour_expression`], the tensor [`crate::bases::attach`]
//! writes) and by `N_g^k`, writing an empty chain as a SHARED label (the
//! absorbed form of a flavour delta, as [`crate::functional::absorb`] and the
//! action builders write it): `flavour_join(flavour_split(x)) = x` exactly for
//! a density whose flavour deltas are absorbed, and equal after
//! [`Density::absorbed`] for any density. Where no flavoured field occurs twice
//! in a monomial, [`crate::bases::attach`] of a piece's monomial with its key's
//! structure (times `N_g^k`) is the same product up to that absorption (attach
//! writes an empty chain as `delta(a, b)`; attach on fresh slots, the design's
//! construction order).
//!
//! The split is exact (coefficients are moved, never evaluated) and canonical
//! (the key is canonical by the words library, the pieces are canonical
//! densities). It is defined for a model with a SYMBOLIC multiplicity only.
//!
//! # The zero route
//!
//! [`split_functional`] splits the VERTEX FUNCTIONS of a local functional on
//! the standard legs of each of its classes (momentum conservation imposed):
//! per class and canonical factor (chains labelled by the start and end legs in
//! leg order) the flavour-free vertex function. That is the per-piece input of
//! the exact reduction of [`crate::dirac_basis::decide_zero`] for a symbolic
//! model: the group step sees gauge factors only. It is split at the vertex
//! function and not at the density because there the decomposition is unique
//! for EVERY class: on fixed legs distinct canonical factors are independent
//! functions of the matrices and `N_g`, whereas a monomial with two
//! occurrences of one flavoured field can be written with its flavour labels
//! permuted (the density split is then a valid decomposition, not a unique one).
//!
//! # Refusals, by name ([`SplitError::name`])
//!
//! `ReversedChain` (a letter met against its orientation, a chain that joins two start or two end
//! labels, a key whose chain only types when read backwards), `NonCanonicalFlavourFactor` (a key
//! that is not the canonical form, e.g. a trace written in a non-smallest rotation),
//! `TwoChainsOnOneLine` (a flavour label that carries more than one chain end),
//! `NumericFlavourTrace` (a closed empty generation cycle: `N_g` itself, the guard),
//! `FlavourLetterType` (a letter between the wrong multiplets), `FreeFlavourLabel` (a flavour label
//! that occurs once: an output of the split is never split twice), `UnknownFlavourFactor` (a
//! flavour label or a matrix in any other factor), `NotSymbolic`, `FlavourSplitInput`.

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use thiserror::Error;

use crate::fields::Space;
use crate::flavour::{FlavourAlgebra, Letter, Role, Structure, Word, dagger, flavour_role};
use crate::flavour_words::{self, FlavourFactor};
use crate::functional::{
    Density, Leg, LabelKind, LocalFunctional, Monomial, factors, heads, label, label_kind, label_number,
    labels_in, parameter, small_integer, standard_legs, terms,
};
use crate::spec::{Model, NumericFlavourTrace};

/// The free label number of the `i`-th start occurrence of a split piece is
/// `START_LABEL + i` (below [`crate::functional::FRESH_START`], above the
/// standard legs' `10000 + 10 k + j`).
pub const START_LABEL: u64 = 900_000;
/// The free label number of the `j`-th end occurrence of a split piece is `END_LABEL + j`.
pub const END_LABEL: u64 = 950_000;

/// A refusal of the flavour split, by name ([`SplitError::name`]).
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SplitError {
    /// A letter met against its orientation, a chain from a start label to a
    /// start label (or end to end), a key whose chain types only read backwards.
    #[error("ReversedChain: {0}")]
    ReversedChain(String),
    /// A key that is not the canonical flavour factor (a trace in a rotation
    /// other than its smallest, unsorted chains or traces, ...).
    #[error("NonCanonicalFlavourFactor: {0}")]
    NonCanonical(String),
    /// A flavour label that carries more than one chain end (two open chains on
    /// one fermion line).
    #[error("TwoChainsOnOneLine: {0}")]
    TwoChainsOnOneLine(String),
    /// A closed generation cycle without a letter: the multiplicity itself.
    #[error(transparent)]
    NumericFlavourTrace(#[from] NumericFlavourTrace),
    /// A letter between the wrong multiplets (or a chain on the wrong legs).
    #[error("FlavourLetterType: {0}")]
    LetterType(String),
    /// A flavour label that occurs once: a density with free flavour labels
    /// (an output of the split) is never split again.
    #[error("FreeFlavourLabel: {0}")]
    FreeFlavourLabel(String),
    /// A factor with a flavour label or a flavour matrix that is not a letter,
    /// a flavour delta or a power of `N_g`.
    #[error("UnknownFlavourFactor: {0}")]
    UnknownFactor(String),
    /// The model's multiplicity is a number: there is no `N_g` to split off.
    #[error("NotSymbolic: the flavour split is for a symbolic multiplicity; model {0} has a numeric one")]
    NotSymbolic(String),
    /// An error of the layers below (densities, vertex functions, labels).
    #[error("FlavourSplitInput: {0}")]
    Input(String),
}

impl SplitError {
    /// The refusal's name.
    pub fn name(&self) -> &'static str {
        match self {
            SplitError::ReversedChain(_) => "ReversedChain",
            SplitError::NonCanonical(_) => "NonCanonicalFlavourFactor",
            SplitError::TwoChainsOnOneLine(_) => "TwoChainsOnOneLine",
            SplitError::NumericFlavourTrace(_) => "NumericFlavourTrace",
            SplitError::LetterType(_) => "FlavourLetterType",
            SplitError::FreeFlavourLabel(_) => "FreeFlavourLabel",
            SplitError::UnknownFactor(_) => "UnknownFlavourFactor",
            SplitError::NotSymbolic(_) => "NotSymbolic",
            SplitError::Input(_) => "FlavourSplitInput",
        }
    }
}

fn input(e: impl ToString) -> SplitError {
    SplitError::Input(e.to_string())
}

/// The product of factors (`1` for none).
fn product(parts: &[Atom]) -> Atom {
    if parts.is_empty() {
        Atom::num(1)
    } else {
        Atom::mul_many(parts.iter())
    }
}

// ------------------------------------------------------------------------------------------ the letters

/// The flavour vocabulary of a symbolic model: matrix symbols, `N_g`, the algebra.
struct Vocabulary<'a> {
    model: &'a Model,
    algebra: FlavourAlgebra,
    matrices: Vec<(Symbol, String)>,
    ng: Symbol,
    ng_name: String,
}

/// One edge of the flavour graph of a product: a letter from `row` to
/// `column`, or a delta (undirected).
#[derive(Clone, Debug)]
enum Edge {
    Letter { letter: Letter, row: Atom, column: Atom },
    Delta(Atom, Atom),
}

/// The flavour reading of a product: its edges, the power of `N_g`, the other factors.
struct Reading {
    edges: Vec<Edge>,
    power: u32,
    rest: Vec<Atom>,
}

fn is_flavour_label(view: AtomView) -> bool {
    label_kind(view) == Some(LabelKind::Flavour)
}

impl<'a> Vocabulary<'a> {
    fn new(model: &'a Model) -> Result<Self, SplitError> {
        let Some(ng_name) = model.multiplicity().symbol() else {
            return Err(SplitError::NotSymbolic(model.name().to_owned()));
        };
        let ng = parameter(model, ng_name).map_err(input)?;
        let mut matrices = Vec::new();
        for m in model.flavour_matrices() {
            matrices.push((parameter(model, &m.name).map_err(input)?, m.name.clone()));
        }
        Ok(Self {
            model,
            algebra: FlavourAlgebra::new(model),
            matrices,
            ng,
            ng_name: ng_name.to_owned(),
        })
    }

    fn matrix(&self, s: Symbol) -> Option<&str> {
        self.matrices.iter().find(|(m, _)| *m == s).map(|(_, n)| n.as_str())
    }

    /// `y(a, b)` with two flavour labels: the matrix name and the two labels.
    fn letter_call(&self, view: AtomView) -> Option<(String, Atom, Atom)> {
        let AtomView::Fun(fun) = view else { return None };
        let name = self.matrix(fun.get_symbol())?;
        let args: Vec<AtomView> = fun.iter().collect();
        if args.len() == 2 && is_flavour_label(args[0]) && is_flavour_label(args[1]) {
            Some((name.to_owned(), args[0].to_owned(), args[1].to_owned()))
        } else {
            None
        }
    }

    fn touches_flavour(&self, view: AtomView) -> bool {
        let a = view.to_owned();
        labels_in(view).iter().any(|l| is_flavour_label(l.as_view()))
            || a.contains_symbol(self.ng)
            || self.matrices.iter().any(|(s, _)| a.contains_symbol(*s))
    }

    /// The edges, the power of `N_g` and the other factors of a product term.
    fn read(&self, term: AtomView) -> Result<Reading, SplitError> {
        let h = heads();
        let mut out = Reading {
            edges: Vec::new(),
            power: 0,
            rest: Vec::new(),
        };
        let mut pending: Vec<Atom> = factors(term).into_iter().map(|f| f.to_owned()).collect();
        while let Some(f) = pending.pop() {
            let v = f.as_view();
            if !self.touches_flavour(v) {
                out.rest.push(f);
                continue;
            }
            match v {
                AtomView::Var(var) if var.get_symbol() == self.ng => out.power += 1,
                AtomView::Pow(pow) => {
                    let (base, exp) = pow.get_base_exp();
                    let n = small_integer(exp).filter(|n| *n > 0);
                    match (base, n) {
                        (AtomView::Var(var), Some(n)) if var.get_symbol() == self.ng => {
                            out.power += u32::try_from(n).map_err(input)?;
                        }
                        (AtomView::Fun(_), Some(n)) => {
                            for _ in 0..n {
                                pending.push(base.to_owned());
                            }
                        }
                        _ => return Err(SplitError::UnknownFactor(format!("{f}"))),
                    }
                }
                AtomView::Fun(fun) => {
                    let s = fun.get_symbol();
                    let args: Vec<AtomView> = fun.iter().collect();
                    if let Some((name, row, column)) = self.letter_call(v) {
                        out.edges.push(Edge::Letter {
                            letter: Letter { name, dagger: false },
                            row,
                            column,
                        });
                    } else if s == Symbol::CONJ
                        && args.len() == 1
                        && let Some((name, a, b)) = self.letter_call(args[0])
                    {
                        // conj(y(a, b)) = y^dag(b, a): the adjoint letter from b to a
                        out.edges.push(Edge::Letter {
                            letter: Letter { name, dagger: true },
                            row: b,
                            column: a,
                        });
                    } else if s == h.delta
                        && args.len() == 2
                        && is_flavour_label(args[0])
                        && is_flavour_label(args[1])
                    {
                        out.edges.push(Edge::Delta(args[0].to_owned(), args[1].to_owned()));
                    } else {
                        return Err(SplitError::UnknownFactor(format!("{f}")));
                    }
                }
                _ => return Err(SplitError::UnknownFactor(format!("{f}"))),
            }
        }
        Ok(out)
    }

    fn multiplet(&self, field: &str) -> Result<String, SplitError> {
        self.model
            .fields()
            .get(field)
            .and_then(|f| f.multiplet.clone())
            .ok_or_else(|| input(format!("the flavoured field {field} has no multiplet")))
    }

    fn word_text(w: &[Letter]) -> String {
        if w.is_empty() {
            return "1".into();
        }
        w.iter()
            .map(|l| format!("{}{}", l.name, if l.dagger { "^dag" } else { "" }))
            .collect::<Vec<_>>()
            .join(" ")
    }
}

// ------------------------------------------------------------------------------------------ the walk

/// A chain end of a product: an occurrence's flavour slot or a leg's flavour label.
#[derive(Clone, Debug)]
struct Endpoint {
    label: Atom,
    role: Role,
    /// The position among the start (or end) endpoints.
    index: usize,
    multiplet: String,
    field: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Node {
    End(usize),
    /// edge, side (0 = row or first argument, 1 = column or second)
    Edge(usize, usize),
}

fn edge_labels(e: &Edge) -> [&Atom; 2] {
    match e {
        Edge::Letter { row, column, .. } => [row, column],
        Edge::Delta(a, b) => [a, b],
    }
}

/// The structure of a product: chains from every start endpoint to an end
/// endpoint, traces of the remaining closed cycles. `what` names the product.
fn walk(voc: &Vocabulary, endpoints: &[Endpoint], edges: &[Edge], what: &str) -> Result<Structure, SplitError> {
    let mut seen: BTreeMap<String, Vec<Node>> = BTreeMap::new();
    let key = |a: &Atom| a.to_canonical_string();
    for (k, e) in endpoints.iter().enumerate() {
        seen.entry(key(&e.label)).or_default().push(Node::End(k));
    }
    for (k, e) in edges.iter().enumerate() {
        for (side, l) in edge_labels(e).into_iter().enumerate() {
            seen.entry(key(l)).or_default().push(Node::Edge(k, side));
        }
    }
    // a label with more than two ends first (a second chain on a line leaves its other end once)
    if let Some((l, nodes)) = seen.iter().find(|(_, nodes)| nodes.len() > 2) {
        return Err(SplitError::TwoChainsOnOneLine(format!(
            "{what}: the flavour label {l} occurs {} times (more than one chain on one fermion line)",
            nodes.len()
        )));
    }
    if let Some((l, _)) = seen.iter().find(|(_, nodes)| nodes.len() < 2) {
        return Err(SplitError::FreeFlavourLabel(format!(
            "{what}: the flavour label {l} occurs once (a free flavour label: an output of the split is never split again)"
        )));
    }
    let other = |at: &Atom, from: Node| -> Node {
        let nodes = &seen[&key(at)];
        if nodes[0] == from { nodes[1] } else { nodes[0] }
    };
    let mut used = vec![false; edges.len()];
    let mut reached = vec![false; endpoints.len()];
    let mut chains = Vec::new();
    // chains, from every start in start order
    let mut starts: Vec<usize> = (0..endpoints.len())
        .filter(|&k| endpoints[k].role == Role::Start)
        .collect();
    starts.sort_by_key(|&k| endpoints[k].index);
    for s in starts {
        reached[s] = true;
        let mut word: Word = Vec::new();
        let mut at = endpoints[s].label.clone();
        let mut from = Node::End(s);
        loop {
            match other(&at, from) {
                Node::End(k) => {
                    let e = &endpoints[k];
                    if e.role != Role::End {
                        return Err(SplitError::ReversedChain(format!(
                            "{what}: the chain from start {} ({}) ends at start {} ({})",
                            endpoints[s].index, endpoints[s].field, e.index, e.field
                        )));
                    }
                    reached[k] = true;
                    let (sm, em) = (&endpoints[s].multiplet, &e.multiplet);
                    if !voc.algebra.valid(&word, sm, em) {
                        return Err(SplitError::LetterType(format!(
                            "{what}: the chain [{}] from start {} ({}, multiplet {sm}) to end {} ({}, multiplet {em}) does not type",
                            Vocabulary::word_text(&word),
                            endpoints[s].index,
                            endpoints[s].field,
                            e.index,
                            e.field
                        )));
                    }
                    chains.push((endpoints[s].index, word, e.index));
                    break;
                }
                Node::Edge(k, side) => {
                    used[k] = true;
                    match &edges[k] {
                        Edge::Letter { letter, column, .. } => {
                            if side != 0 {
                                return Err(SplitError::ReversedChain(format!(
                                    "{what}: the letter {} is met at its column on the chain from start {} ({})",
                                    Vocabulary::word_text(std::slice::from_ref(letter)),
                                    endpoints[s].index,
                                    endpoints[s].field
                                )));
                            }
                            word.push(letter.clone());
                            at = column.clone();
                            from = Node::Edge(k, 1);
                        }
                        Edge::Delta(a, b) => {
                            let next = 1 - side;
                            at = if next == 0 { a.clone() } else { b.clone() };
                            from = Node::Edge(k, next);
                        }
                    }
                }
            }
        }
    }
    if let Some(k) = (0..endpoints.len()).find(|&k| !reached[k]) {
        return Err(SplitError::ReversedChain(format!(
            "{what}: end {} ({}) is reached by no chain from a start (a chain between two end labels)",
            endpoints[k].index, endpoints[k].field
        )));
    }
    // traces: the remaining closed cycles
    let mut traces = Vec::new();
    while let Some(k0) = (0..edges.len()).find(|&k| !used[k]) {
        let Some(first) = (0..edges.len()).find(|&k| !used[k] && matches!(edges[k], Edge::Letter { .. })) else {
            // only deltas are left: a closed generation cycle without a letter
            let cycle: Vec<String> = (k0..edges.len())
                .filter(|&k| !used[k])
                .map(|k| {
                    let [a, b] = edge_labels(&edges[k]);
                    format!("delta({a},{b})")
                })
                .collect();
            voc.model
                .refuse_flavour_trace("flavour_split", format!("{what}: a closed empty generation cycle {}", cycle.join(" ")))?;
            return Err(input("a closed empty cycle of a numeric model"));
        };
        let mut word: Word = Vec::new();
        let Edge::Letter { letter, row, column } = &edges[first] else { unreachable!() };
        used[first] = true;
        word.push(letter.clone());
        // walk from the column of the first letter until the cycle returns to its row
        let mut at = column.clone();
        let mut from = Node::Edge(first, 1);
        let mut steps = 0usize;
        loop {
            steps += 1;
            if steps > edges.len() + 1 {
                return Err(input(format!("{what}: a flavour cycle from {row} does not close")));
            }
            match other(&at, from) {
                Node::Edge(k, 0) if k == first => break,
                Node::End(_) => return Err(input(format!("{what}: a flavour cycle meets a chain end"))),
                Node::Edge(k, side) => {
                    used[k] = true;
                    match &edges[k] {
                        Edge::Letter { letter, column, .. } => {
                            if side != 0 {
                                return Err(SplitError::ReversedChain(format!(
                                    "{what}: the letter {} is met at its column in a closed flavour cycle",
                                    Vocabulary::word_text(std::slice::from_ref(letter))
                                )));
                            }
                            word.push(letter.clone());
                            at = column.clone();
                            from = Node::Edge(k, 1);
                        }
                        Edge::Delta(a, b) => {
                            let next = 1 - side;
                            at = if next == 0 { a.clone() } else { b.clone() };
                            from = Node::Edge(k, next);
                        }
                    }
                }
            }
        }
        let m = voc.algebra.source(&word[0]);
        if !voc.algebra.valid(&word, &m, &m) {
            return Err(SplitError::LetterType(format!(
                "{what}: the trace Tr({}) does not type",
                Vocabulary::word_text(&word)
            )));
        }
        traces.push(word);
    }
    Ok(Structure { chains, traces })
}

/// The canonical factor of a structure and a power of the multiplicity.
fn factor_of(voc: &Vocabulary, structure: Structure, power: u32) -> Result<FlavourFactor, SplitError> {
    let mut powers = BTreeMap::new();
    if power > 0 {
        powers.insert(voc.ng_name.clone(), power);
    }
    FlavourFactor { powers, structure }
        .canonical()
        .map_err(|e| SplitError::NonCanonical(e.to_string()))
}

// ------------------------------------------------------------------------------------------ densities

/// The flavour split of a density: canonical flavour factor -> flavour-free
/// density (module documentation). Equal keys have equal bytes
/// ([`FlavourSplit::texts`]); zero pieces are dropped.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FlavourSplit {
    pieces: BTreeMap<FlavourFactor, Density>,
}

impl FlavourSplit {
    /// The pieces.
    pub fn pieces(&self) -> &BTreeMap<FlavourFactor, Density> {
        &self.pieces
    }

    /// The number of pieces.
    pub fn len(&self) -> usize {
        self.pieces.len()
    }

    /// True if there is no piece (the zero density).
    pub fn is_empty(&self) -> bool {
        self.pieces.is_empty()
    }

    /// The piece of a factor.
    pub fn get(&self, factor: &FlavourFactor) -> Option<&Density> {
        self.pieces.get(factor)
    }

    /// The keys' texts (the words library's print form), in key order.
    pub fn texts(&self) -> Vec<String> {
        self.pieces.keys().map(ToString::to_string).collect()
    }

    /// A split from factors and densities AS GIVEN (no key is canonicalised:
    /// [`flavour_join`] checks every key against its piece and refuses by name).
    /// Pieces of one factor are added; zero pieces dropped.
    ///
    /// # Errors
    ///
    /// [`SplitError::Input`] (the sum of two pieces).
    pub fn from_pieces(fields: &crate::fields::FieldTable, pieces: Vec<(FlavourFactor, Density)>) -> Result<Self, SplitError> {
        let mut out: BTreeMap<FlavourFactor, Density> = BTreeMap::new();
        for (f, d) in pieces {
            let sum = match out.remove(&f) {
                Some(old) => Density::from_expression(fields, &(old.expression() + d.expression())).map_err(input)?,
                None => d,
            };
            if !sum.is_zero() {
                out.insert(f, sum);
            }
        }
        Ok(Self { pieces: out })
    }

    /// A split from texts and densities (e.g. as stored): every text is read by
    /// the words library's parser, which refuses a text that is not the
    /// canonical print of its factor (`NonCanonicalFlavourFactor`, e.g. a trace
    /// in a rotation other than its smallest, or `Tr(1)`, the spelling of `N_g^1`
    /// as a trace; an empty trace reaching [`flavour_join`] in a built factor is
    /// `NumericFlavourTrace`) and a text with two chains on one label
    /// (`TwoChainsOnOneLine`). Pieces of one factor are added;
    /// zero pieces dropped. The pieces are checked against their keys by
    /// [`flavour_join`].
    ///
    /// # Errors
    ///
    /// [`SplitError::NonCanonical`]; [`SplitError::Input`] for a text that does
    /// not parse.
    pub fn from_texts(fields: &crate::fields::FieldTable, pieces: Vec<(String, Density)>) -> Result<Self, SplitError> {
        let mut parsed = Vec::with_capacity(pieces.len());
        for (text, d) in pieces {
            let f = FlavourFactor::parse(&text).map_err(|e| {
                if e.name == flavour_words::NOT_CANONICAL {
                    SplitError::NonCanonical(e.to_string())
                } else if e.name == flavour_words::LABELS {
                    SplitError::TwoChainsOnOneLine(e.to_string())
                } else {
                    input(e)
                }
            })?;
            parsed.push((f, d));
        }
        Self::from_pieces(fields, parsed)
    }
}

/// The flavour split of a density of a model with a symbolic multiplicity
/// (module documentation): every monomial's flavour labels, letters, deltas
/// and powers of `N_g` become its canonical factor; the rest, with the free
/// labels [`START_LABEL`]` + i` and [`END_LABEL`]` + j` on the flavoured slots,
/// its piece.
///
/// # Errors
///
/// The refusals of [`SplitError`] (module documentation), naming the monomial.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::flavour_split::{flavour_join, flavour_split};
/// use feynkit_renorm::fields::Space;
/// use feynkit_renorm::functional::{Density, Occurrence, fresh, heads, parameter};
/// use feynkit_renorm::spec::{Model, SamplingSize};
/// use symbolica::atom::{Atom, AtomCore};
///
/// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 4, margin: 0 })?;
/// let fl = Space::Flavour { dim: model.generations() };
/// let (a, b, c) = (fresh(&fl), fresh(&fl), fresh(&fl));
/// let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
/// let y = parameter(&model, "y_e")?;
/// let ng = Atom::var(parameter(&model, "N_g")?);
/// // N_g Ebar_a [y_e^dag](a, c) [y_e](c, b) PL E_b: y_e^dag from a to c is conj(y_e(c, a))
/// let coef = &ng * y.call((&c, &a)).conj() * y.call((&c, &b)) * heads().pl.call((&s, &t));
/// let x = Density::monomial(model.fields(), coef, vec![
///     Occurrence::new("Ebar", vec![s, a]), Occurrence::new("E", vec![t, b])])?;
/// let split = flavour_split(&model, &x)?;
/// assert_eq!(split.texts(), vec!["N_g^1 [y_e^dag y_e]_(0,0)".to_owned()]);
/// assert_eq!(flavour_join(&model, &split)?, x);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn flavour_split(model: &Model, density: &Density) -> Result<FlavourSplit, SplitError> {
    let voc = Vocabulary::new(model)?;
    let mut grouped: BTreeMap<FlavourFactor, Vec<Monomial>> = BTreeMap::new();
    for (n, m) in density.monomials().map_err(input)?.into_iter().enumerate() {
        let what = format!("monomial {n} ({})", m.fields().join(" "));
        let mut endpoints = Vec::new();
        let mut occurrences = m.occurrences.clone();
        let (mut n_start, mut n_end) = (0usize, 0usize);
        for (k, o) in m.occurrences.iter().enumerate() {
            let Some(role) = flavour_role(model, &o.field) else { continue };
            let slot = o
                .slots
                .last()
                .filter(|l| is_flavour_label(l.as_view()))
                .ok_or_else(|| input(format!("{what}: {} has no flavour label on its last slot", o.field)))?;
            let index = match role {
                Role::Start => {
                    n_start += 1;
                    n_start - 1
                }
                Role::End => {
                    n_end += 1;
                    n_end - 1
                }
            };
            endpoints.push(Endpoint {
                label: slot.clone(),
                role,
                index,
                multiplet: voc.multiplet(&o.field)?,
                field: o.field.clone(),
            });
            let base = if role == Role::Start { START_LABEL } else { END_LABEL };
            let free = label(&Space::Flavour { dim: model.generations() }, base + index as u64);
            *occurrences[k].slots.last_mut().expect("a flavour slot") = free;
        }
        let reading = voc.read(m.coefficient.as_view())?;
        let structure = walk(&voc, &endpoints, &reading.edges, &what)?;
        let factor = factor_of(&voc, structure, reading.power)?;
        grouped.entry(factor).or_default().push(Monomial {
            coefficient: product(&reading.rest),
            occurrences,
        });
    }
    let mut pieces = BTreeMap::new();
    for (factor, monomials) in grouped {
        let d = Density::from_monomials(model.fields(), monomials).map_err(input)?;
        if !d.is_zero() {
            pieces.insert(factor, d);
        }
    }
    Ok(FlavourSplit { pieces })
}

/// A piece's coefficient is flavour-free: a closed cycle of flavour deltas is
/// the multiplicity (`NumericFlavourTrace`); any other flavour factor (a
/// letter, a power of `N_g`, a delta on a slot's label) belongs in the key
/// (`UnknownFlavourFactor`).
fn check_piece(voc: &Vocabulary, coefficient: &Atom, what: &str) -> Result<(), SplitError> {
    if !voc.touches_flavour(coefficient.as_view()) {
        return Ok(());
    }
    let reading = voc.read(coefficient.as_view())?;
    let mut ends: BTreeMap<String, usize> = BTreeMap::new();
    for e in &reading.edges {
        for l in edge_labels(e) {
            *ends.entry(l.to_canonical_string()).or_insert(0) += 1;
        }
    }
    let closed_deltas = reading.power == 0
        && !reading.edges.is_empty()
        && reading.edges.iter().all(|e| matches!(e, Edge::Delta(..)))
        && ends.values().all(|n| *n == 2);
    if closed_deltas {
        voc.model.refuse_flavour_trace(
            "flavour_join",
            format!("{what}: the piece holds a closed empty generation cycle"),
        )?;
    }
    Err(SplitError::UnknownFactor(format!(
        "{what}: the piece holds a flavour factor ({} edges, N_g^{}): it belongs in the key",
        reading.edges.len(),
        reading.power
    )))
}

/// The checks of a key against a piece monomial's start and end occurrences
/// (multiplets in order): every label carries one chain, every chain types,
/// powers only of the multiplicity; refusals by name.
fn check_key(voc: &Vocabulary, f: &FlavourFactor, starts: &[String], ends: &[String], what: &str) -> Result<(), SplitError> {
    if f.structure.traces.iter().any(Vec::is_empty) {
        voc.model
            .refuse_flavour_trace("flavour_join", format!("{what}: an empty trace Tr(1) in the key {f}"))?;
    }
    let mut start_used = vec![0usize; starts.len()];
    let mut end_used = vec![0usize; ends.len()];
    for (i, _, j) in &f.structure.chains {
        if *i >= starts.len() || *j >= ends.len() {
            return Err(input(format!("{what}: the chain ({i},{j}) of the key {f} is out of range")));
        }
        start_used[*i] += 1;
        end_used[*j] += 1;
    }
    if start_used.iter().chain(&end_used).any(|n| *n > 1) {
        return Err(SplitError::TwoChainsOnOneLine(format!("{what}: the key {f} puts two chains on one label")));
    }
    if start_used.iter().chain(&end_used).any(|n| *n == 0) {
        return Err(input(format!("{what}: the key {f} leaves a flavoured occurrence without a chain")));
    }
    if !f.is_canonical() {
        let canonical = f.clone().canonical().map(|c| c.to_string()).unwrap_or_else(|e| e.to_string());
        return Err(SplitError::NonCanonical(format!("{what}: the key {f} is not canonical ({canonical})")));
    }
    if let Some(s) = f.powers.keys().find(|s| **s != voc.ng_name) {
        return Err(SplitError::UnknownFactor(format!("{what}: the key {f} has a power of {s}")));
    }
    if let Some(l) = f.letters().find(|l| !voc.matrices.iter().any(|(_, n)| *n == l.name)) {
        return Err(SplitError::UnknownFactor(format!(
            "{what}: the key {f} has the letter {}, not a flavour matrix of model {}",
            Vocabulary::word_text(std::slice::from_ref(l)),
            voc.model.name()
        )));
    }
    for (i, w, j) in &f.structure.chains {
        if !voc.algebra.valid(w, &starts[*i], &ends[*j]) {
            if voc.algebra.valid(&dagger(w), &starts[*i], &ends[*j]) {
                return Err(SplitError::ReversedChain(format!(
                    "{what}: the chain [{}]_({i},{j}) of the key {f} types only read backwards",
                    Vocabulary::word_text(w)
                )));
            }
            return Err(SplitError::LetterType(format!(
                "{what}: the chain [{}]_({i},{j}) of the key {f} does not type from {} to {}",
                Vocabulary::word_text(w),
                starts[*i],
                ends[*j]
            )));
        }
    }
    for t in &f.structure.traces {
        let m = voc.algebra.source(&t[0]);
        if !voc.algebra.valid(t, &m, &m) {
            return Err(SplitError::LetterType(format!(
                "{what}: the trace Tr({}) of the key {f} does not type",
                Vocabulary::word_text(t)
            )));
        }
    }
    Ok(())
}

/// The inverse of [`flavour_split`]: the sum over the pieces of each monomial
/// times the tensor of its key on the free labels [`START_LABEL`]` + i`,
/// [`END_LABEL`]` + j` of its flavoured slots ([`crate::bases::flavour_expression`])
/// and `N_g^k`; an empty chain is written as a shared label (the absorbed form,
/// module documentation). Every key is checked against every monomial of its
/// piece first.
///
/// # Errors
///
/// [`SplitError::NumericFlavourTrace`] (an empty trace in a key),
/// [`SplitError::NonCanonical`], [`SplitError::ReversedChain`],
/// [`SplitError::LetterType`], [`SplitError::TwoChainsOnOneLine`],
/// [`SplitError::UnknownFactor`] (also a letter that is not a flavour matrix of
/// the model, and a piece whose coefficient holds a flavour factor),
/// [`SplitError::Input`] (a piece whose flavoured slots do not carry the split's
/// free labels, a chain out of range).
pub fn flavour_join(model: &Model, split: &FlavourSplit) -> Result<Density, SplitError> {
    let voc = Vocabulary::new(model)?;
    let ng = Atom::var(voc.ng);
    let mut out = Vec::new();
    for (f, d) in &split.pieces {
        for (n, m) in d.monomials().map_err(input)?.into_iter().enumerate() {
            let what = format!("piece {f}, monomial {n} ({})", m.fields().join(" "));
            check_piece(&voc, &m.coefficient, &what)?;
            let mut starts: Vec<(usize, Atom, String)> = Vec::new();
            let mut ends: Vec<(usize, Atom, String)> = Vec::new();
            for o in &m.occurrences {
                let Some(role) = flavour_role(model, &o.field) else { continue };
                let slot = o.slots.last().cloned().unwrap_or_default();
                let number = label_number(slot.as_view())
                    .filter(|_| is_flavour_label(slot.as_view()))
                    .ok_or_else(|| input(format!("{what}: {} carries no flavour label", o.field)))?;
                let (base, list) = match role {
                    Role::Start => (START_LABEL, &mut starts),
                    Role::End => (END_LABEL, &mut ends),
                };
                let index = number
                    .checked_sub(base)
                    .filter(|i| *i < 50_000)
                    .ok_or_else(|| input(format!("{what}: {} carries {slot}, not a free label of the split", o.field)))?;
                list.push((index as usize, slot, voc.multiplet(&o.field)?));
            }
            starts.sort_by_key(|x| x.0);
            ends.sort_by_key(|x| x.0);
            if starts.iter().enumerate().any(|(k, x)| x.0 != k) || ends.iter().enumerate().any(|(k, x)| x.0 != k) {
                return Err(input(format!("{what}: the free labels of its flavoured slots are not 0..n")));
            }
            let sm: Vec<String> = starts.iter().map(|x| x.2.clone()).collect();
            let em: Vec<String> = ends.iter().map(|x| x.2.clone()).collect();
            check_key(&voc, f, &sm, &em, &what)?;
            let sl: Vec<Atom> = starts.into_iter().map(|x| x.1).collect();
            let el: Vec<Atom> = ends.into_iter().map(|x| x.1).collect();
            // an empty chain is the SHARED label (the end occurrence takes the start's label: the
            // absorbed form); every other chain and trace is the tensor `attach` writes
            let mut occurrences = m.occurrences.clone();
            let mut rest = f.structure.clone();
            rest.chains.retain(|(_, w, _)| !w.is_empty());
            for (i, _, j) in f.structure.chains.iter().filter(|(_, w, _)| w.is_empty()) {
                for o in &mut occurrences {
                    if flavour_role(model, &o.field) == Some(Role::End)
                        && let Some(slot) = o.slots.last_mut()
                        && *slot == el[*j]
                    {
                        *slot = sl[*i].clone();
                    }
                }
            }
            let tensor = crate::bases::flavour_expression(model, &rest, &sl, &el).map_err(|e| match e {
                crate::bases::BasisError::NumericFlavourTrace(t) => SplitError::NumericFlavourTrace(t),
                e => input(e),
            })?;
            let power = f.powers.get(&voc.ng_name).copied().unwrap_or(0);
            let mut c = &m.coefficient * &tensor;
            for _ in 0..power {
                c = &c * &ng;
            }
            out.push(Monomial { coefficient: c, occurrences });
        }
    }
    Density::from_monomials(model.fields(), out).map_err(input)
}

// ------------------------------------------------------------------------------------------ vertex functions

/// The flavour split of a vertex function on `legs` (the flavour labels of
/// the flavoured legs are the chain ends: the `i`-th start leg and the `j`-th
/// end leg in leg order): canonical factor -> flavour-free vertex function
/// (zero parts dropped). The expression is expanded first.
///
/// # Errors
///
/// The refusals of [`SplitError`], naming the term.
pub fn split_vertex(model: &Model, vertex: &Atom, legs: &[Leg]) -> Result<BTreeMap<FlavourFactor, Atom>, SplitError> {
    let voc = Vocabulary::new(model)?;
    let mut endpoints = Vec::new();
    let (mut n_start, mut n_end) = (0usize, 0usize);
    for leg in legs {
        let Some(role) = flavour_role(model, &leg.field) else { continue };
        let index = match role {
            Role::Start => {
                n_start += 1;
                n_start - 1
            }
            Role::End => {
                n_end += 1;
                n_end - 1
            }
        };
        let l = leg
            .labels
            .last()
            .filter(|l| is_flavour_label(l.as_view()))
            .ok_or_else(|| input(format!("the leg {} has no flavour label", leg.field)))?;
        endpoints.push(Endpoint {
            label: l.clone(),
            role,
            index,
            multiplet: voc.multiplet(&leg.field)?,
            field: leg.field.clone(),
        });
    }
    let expanded = vertex.expand();
    let mut grouped: BTreeMap<FlavourFactor, Vec<Atom>> = BTreeMap::new();
    for (n, term) in terms(&expanded).into_iter().enumerate() {
        let what = format!("term {n} of the vertex function on {}", legs.iter().map(|l| l.field.as_str()).collect::<Vec<_>>().join(" "));
        let reading = voc.read(term)?;
        let structure = walk(&voc, &endpoints, &reading.edges, &what)?;
        let factor = factor_of(&voc, structure, reading.power)?;
        grouped.entry(factor).or_default().push(product(&reading.rest));
    }
    let mut out = BTreeMap::new();
    for (f, parts) in grouped {
        let sum = Atom::add_many(parts.iter()).expand();
        if !sum.is_zero() {
            out.insert(f, sum);
        }
    }
    Ok(out)
}

/// The flavour split of a local functional at its vertex functions: per leg
/// class (in [`LocalFunctional::leg_classes`] order) and canonical factor, the
/// flavour-free vertex function on the standard legs with momentum
/// conservation imposed (the per-piece input of the exact reduction; module
/// documentation).
///
/// # Errors
///
/// The vertex functions ([`SplitError::Input`]) and [`split_vertex`].
pub fn split_functional(model: &Model, f: &LocalFunctional) -> Result<Vec<(Vec<String>, FlavourFactor, Atom)>, SplitError> {
    let fields = model.fields();
    let mut out = Vec::new();
    for class in f.leg_classes(fields).map_err(input)? {
        let legs = standard_legs(fields, &class).map_err(input)?;
        let v = f.vertex_function(fields, &legs, true).map_err(input)?;
        for (factor, piece) in split_vertex(model, &v, &legs)? {
            out.push((class.clone(), factor, piece));
        }
    }
    Ok(out)
}
