//! The DOT text of one graph in the one form the generator writes: the lines of FeynKit's writer
//! (`FeynmanDiagram::to_dot`) for an amplitude graph with a rule at every vertex.
//!
//! The vertex check ([`super::vertex_cut`], [`super::sealed`]) says which vertices and lines a graph has, and the engine
//! gets the graph from another reader, FeynKit's. Two readers of a wide language can see two graphs in one text: behind
//! a comment, in a default for all nodes, in an attribute that stands twice, in a second graph of the file. So this
//! reader has no DOT grammar. It goes through the text byte by byte and admits the writer's lines only, with the
//! writer's attributes in the writer's order:
//!
//! ```text
//! digraph feynkit {
//!   graph [feynkit_name=S, model_fingerprint=S, symmetry_factor=N, .., cuts="[]", topology_threshold_candidates="[]"];
//!   v0 [id=0, feynkit_name="v0", interaction_id=N, interaction=S, numerator=S];
//!   ext0 [style=invis];
//!   ext0 -> v0 [id=0, .., power=1, dir=forward, external="{..}", is_dummy=false, numerator=S];
//!   v0 -> v1 [id=1, .., power=1, dir=none, external="null", is_dummy=false, numerator=S, lmb_id=0];
//! }
//! ```
//!
//! Vertices and lines are numbered from 0 without a gap. The outer lines come first, each after its hidden end, which
//! has no other attribute, and its `external` is an object that states the line's own number and direction. Every other
//! token, attribute or value is refused by name ([`GENERATOR_FORM`]), with the line of the text, what stands there and
//! what the generator writes there. The numerators and factors are read as strings and not judged.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fmt::Display;
use std::str::FromStr;

use feynkit_graph::{DiagramHalfEdge, LoopMomentumBasis};
use serde::{Serialize, de::DeserializeOwned};

/// The refusal of a text that is not in the generator's form.
pub const GENERATOR_FORM: &str = "GeneratorForm";
/// linnet, which reads the text for FeynKit, decodes a string that begins so into another one.
const ENCODED: &str = "__linnet_hex_id_";

/// One graph as its text states it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Graph<'t> {
    /// Its `feynkit_name`.
    pub name: Cow<'t, str>,
    /// Its `model_fingerprint`.
    pub model_fingerprint: Cow<'t, str>,
    /// The rule of every vertex: its place in the model (`interaction_id`) and its name (`interaction`).
    pub vertices: Vec<(usize, Cow<'t, str>)>,
    /// The lines: first the outer ones, which have one end, in the order of the external index.
    pub lines: Vec<Line<'t>>,
    /// How many lines carry a loop momentum: the loops that FeynKit counts.
    pub loop_lines: usize,
}

/// One line of a [`Graph`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Line<'t> {
    /// The vertex it comes from (`None`: an incoming outer line).
    pub from: Option<usize>,
    /// The vertex it goes to (`None`: an outgoing outer line).
    pub to: Option<usize>,
    /// Its particle: the place in the model, the PDG code and the name.
    pub particle: (usize, i64, Cow<'t, str>),
    /// Whether it has a direction.
    pub directed: bool,
}

#[derive(Clone, Copy)]
struct Text<'t> {
    text: &'t str,
    at: usize,
}

impl<'t> Text<'t> {
    fn rest(&self) -> &'t str {
        &self.text[self.at..]
    }

    /// What stands at the cursor, and what the generator writes there.
    fn no(&self, wanted: impl Display) -> String {
        let line = self.text[..self.at].matches('\n').count() + 1;
        let have: String = self.rest().chars().take(60).collect();
        format!("line {line} has {have:?} where the generator writes {wanted}")
    }

    /// Whether `word` comes next; then the cursor goes behind it.
    fn has(&mut self, word: &str) -> bool {
        let yes = self.rest().starts_with(word);
        self.at += if yes { word.len() } else { 0 };
        yes
    }

    fn word(&mut self, word: &str) -> Result<(), String> {
        if self.has(word) { Ok(()) } else { Err(self.no(format!("{word:?}"))) }
    }

    /// A number in its one decimal form.
    fn number<N: FromStr + Display>(&mut self) -> Result<N, String> {
        let digits = self.rest().bytes().take_while(|b| b.is_ascii_digit() || *b == b'-').count();
        let text = &self.rest()[..digits];
        match text.parse::<N>() {
            Ok(n) if n.to_string() == text => {
                self.at += digits;
                Ok(n)
            }
            _ => Err(self.no("a number")),
        }
    }

    /// The value of a quoted string: a backslash stands only before a quote, and there is no control character.
    fn string(&mut self) -> Result<Cow<'t, str>, String> {
        let wanted = "a string";
        let body = self.rest().strip_prefix('"').ok_or_else(|| self.no(wanted))?;
        let (bytes, mut n, mut escaped) = (body.as_bytes(), 0, false);
        loop {
            match bytes.get(n) {
                Some(b'"') => break,
                Some(b'\\') if bytes.get(n + 1) == Some(&b'"') => (n, escaped) = (n + 2, true),
                Some(b) if *b != b'\\' && !b.is_ascii_control() => n += 1,
                _ => {
                    self.at += 1 + n;
                    return Err(self.no("the rest of a string"));
                }
            }
        }
        let value = &body[..n];
        if value.starts_with(ENCODED) {
            return Err(self.no("a string as it is"));
        }
        self.at += n + 2;
        Ok(if escaped { Cow::Owned(value.replace("\\\"", "\"")) } else { Cow::Borrowed(value) })
    }

    /// The value of a string that holds a `J` as the generator writes it.
    fn json<J: Serialize + DeserializeOwned>(&mut self) -> Result<J, String> {
        let before = *self;
        let text = self.string()?;
        let read = serde_json::from_str::<J>(&text).ok();
        let same = |j: &J| serde_json::to_string(j).is_ok_and(|t| t == text);
        read.filter(same).ok_or_else(|| before.no("its own JSON of this value"))
    }

    /// The number of one of the `n` vertices.
    fn vertex(&mut self, n: usize) -> Result<usize, String> {
        let before = *self;
        let v = if self.has("v") { self.number().unwrap_or(n) } else { n };
        if v < n { Ok(v) } else { Err(before.no("one of the graph's vertices")) }
    }
}

/// Reads one graph (module documentation).
///
/// # Errors
///
/// The first place where the text is not the generator's.
pub fn read(text: &str) -> Result<Graph<'_>, String> {
    let mut t = Text { text, at: 0 };
    t.word("digraph feynkit {\n  graph [feynkit_name=")?;
    let name = t.string()?;
    t.word(", model_fingerprint=")?;
    let model_fingerprint = t.string()?;
    t.word(", symmetry_factor=")?;
    t.number::<u64>()?;
    for key in [", overall_factor=", ", numerator=", ", numerator_prefactor=", ", projector="] {
        t.word(key)?;
        t.string()?;
    }
    t.word(", loop_momentum_edges=")?;
    let loop_edges = t.string()?;
    t.word(", loop_momentum_basis=")?;
    let basis: LoopMomentumBasis = t.json()?;
    t.word(", half_edge_order=")?;
    t.json::<Vec<DiagramHalfEdge>>()?;
    t.word(", cuts=\"[]\", topology_threshold_candidates=\"[]\"")?;
    for key in [", num_interface=", ", numerator_prefactor_interface=", ", projector_interface="] {
        if t.has(key) {
            t.string()?;
        }
    }
    t.word("];\n")?;

    let mut vertices = Vec::new();
    while t.has(&format!("  v{} [", vertices.len())) {
        let v = vertices.len();
        t.word(&format!("id={v}, feynkit_name=\"v{v}\", interaction_id="))?;
        let id = t.number()?;
        t.word(", interaction=")?;
        vertices.push((id, t.string()?));
        if t.has(", num_interface=") {
            t.string()?;
        }
        t.word(", numerator=")?;
        t.string()?;
        t.word("];\n")?;
    }
    let mut lines: Vec<Line> = Vec::new();
    let mut slots = BTreeMap::new();
    while !t.has("}\n") {
        let (e, n) = (lines.len(), vertices.len());
        let outer = lines.last().is_none_or(|l| l.from.is_none() || l.to.is_none()) && t.has("  ext");
        let end = format!("ext{e}");
        if outer {
            t.word(&format!("{e} [style=invis];\n"))?;
        }
        t.word("  ")?;
        let from = if outer && t.has(&end) { None } else { Some(t.vertex(n)?) };
        t.word(" -> ")?;
        let to = if outer && from.is_some() { t.word(&end).map(|()| None)? } else { Some(t.vertex(n)?) };
        t.word(&format!(" [id={e}, particle_id="))?;
        let id = t.number()?;
        t.word(", pdg=")?;
        let pdg = t.number()?;
        t.word(", particle=")?;
        let particle = (id, pdg, t.string()?);
        t.word(", directed=")?;
        let directed = t.has("true");
        if !directed {
            t.word("false")?;
        }
        for key in [", source_slot=", ", target_slot="] {
            t.word(key)?;
            t.number::<usize>()?;
        }
        t.word(if directed { ", power=1, dir=forward, external=" } else { ", power=1, dir=none, external=" })?;
        t.word(&if outer {
            let state = if from.is_none() { "incoming" } else { "outgoing" };
            format!(r#""{{\"name\":\"ext{e}\",\"index\":{e},\"state\":\"{state}\",\"connection\":{e}}}""#)
        } else {
            "\"null\"".to_owned()
        })?;
        t.word(", is_dummy=false, numerator=")?;
        t.string()?;
        if t.has(", num_interface=") {
            t.string()?;
        }
        if t.has(", lmb_id=") {
            let slot: usize = t.number()?;
            if outer || slots.insert(slot, e).is_some() {
                return Err(t.no(format!("no lmb_id {slot} for the line {e}")));
            }
        }
        t.word("];\n")?;
        lines.push(Line { from, to, particle, directed });
    }
    if !t.rest().is_empty() {
        return Err(t.no("the end of the file"));
    }
    // the loop lines are stated three times
    let stated: Vec<String> = slots.values().map(ToString::to_string).collect();
    let of_basis: Vec<String> = basis.loop_edges.iter().map(|e| e.0.to_string()).collect();
    if !slots.keys().copied().eq(0..slots.len()) || stated.join(",") != loop_edges || of_basis != stated {
        return Err(format!(
            "the loop lines are {loop_edges:?} in loop_momentum_edges, {of_basis:?} in loop_momentum_basis and {stated:?} by lmb_id"
        ));
    }
    Ok(Graph { name, model_fingerprint, vertices, lines, loop_lines: stated.len() })
}

