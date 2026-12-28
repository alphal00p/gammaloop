//! The sign of a graph from the exchange of its anticommuting fields.
//!
//! By Wick's theorem the sign is the parity of the permutation that takes the anticommuting
//! fields of the vertices, vertex by vertex, to the pairs that the propagators contract, a field
//! before its conjugate, followed by the external legs in the order of the process. A vertex with
//! one field and one conjugate field commutes with all others and only continues the line through
//! it. A line between two external legs therefore leaves the pair of its ends, the conjugate one
//! first, and a closed line leaves a factor of -1.
//!
//! Preparation and counting both read their sign from [`FieldLines`], which knows the lines of a
//! graph only by the numbers of the nodes that they join.

use super::GenerationError;
use feynkit_model::Particle;

/// The order of the external legs to which the sign of a graph refers.
#[derive(Clone, Copy, Debug)]
pub(super) enum ExternalOrder {
    /// The order of the leg indices.
    Process,
    /// The two legs `b` and `beams + b` of each of this many beams together, beam by beam, with
    /// the conjugate end first: the spin sum of the beam contracts the pair in this order.
    Beams(usize),
}

/// The signs of the two kinds of lines of a graph.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct LineSigns {
    /// Whether the number of closed lines is odd.
    pub(super) internal_negative: bool,
    /// Whether the external lines are an odd permutation of the external order.
    pub(super) external_negative: bool,
}

/// An external leg of an anticommuting field.
#[derive(Clone, Copy, Debug)]
struct ExternalLeg {
    index: usize,
    /// The particle of the leg with all legs incoming.
    pdg_code: i64,
    /// Whether the leg ends its line with the conjugate field.
    conjugate: bool,
}

/// The line that starts at an external leg.
#[derive(Clone, Copy, Debug)]
struct ExternalLine {
    leg: ExternalLeg,
    /// The leg at the other end, once the line reaches it.
    other: Option<ExternalLeg>,
}

/// The lines of the anticommuting fields through a graph, joined edge by edge. At most two edges
/// or legs may meet at a node. One value serves many graphs, so its buffers are allocated once.
#[derive(Debug, Default)]
pub(super) struct FieldLines {
    /// The union-find forest of the nodes joined so far.
    parents: Vec<usize>,
    /// For the root of a line, its external leg whose other end has not been met.
    open: Vec<Option<ExternalLeg>>,
    /// The lines of the anticommuting legs by the index of the leg.
    external: Vec<Option<ExternalLine>>,
    /// The places of a leg in the process and among the fields of the lines.
    places: Vec<[usize; 2]>,
    closed_negative: bool,
}

impl FieldLines {
    /// Start a graph of `nodes` nodes.
    pub(super) fn reset(&mut self, nodes: usize) {
        self.parents.clear();
        self.parents.extend(0..nodes);
        self.open.clear();
        self.open.resize(nodes, None);
        self.external.clear();
        self.closed_negative = false;
    }

    /// Add an edge between two nodes. An edge within a line closes it.
    pub(super) fn join(&mut self, left: usize, right: usize) {
        let (left, right) = (self.root(left), self.root(right));
        if left == right {
            self.closed_negative ^= true;
            return;
        }
        self.parents[left] = right;
        if let Some(leg) = self.open[left].take() {
            self.end(right, leg);
        }
    }

    /// Add the external leg `index` at a node, where `particle` enters the graph.
    pub(super) fn external(&mut self, node: usize, index: usize, particle: &Particle) {
        let leg = ExternalLeg {
            index,
            pdg_code: particle.pdg_code,
            conjugate: particle.is_antiparticle(),
        };
        if self.external.len() <= index {
            self.external.resize(index + 1, None);
        }
        self.external[index] = Some(ExternalLine { leg, other: None });
        let root = self.root(node);
        self.end(root, leg);
    }

    /// End the line of `root` with a leg: its first end waits for the second.
    fn end(&mut self, root: usize, leg: ExternalLeg) {
        let Some(other) = self.open[root].take() else {
            self.open[root] = Some(leg);
            return;
        };
        for (leg, other) in [(leg, other), (other, leg)] {
            if let Some(line) = &mut self.external[leg.index] {
                line.other = Some(other);
            }
        }
    }

    /// The signs of the complete graph.
    ///
    /// # Errors
    ///
    /// The first leg whose line ends inside the graph, or at a leg of the same kind, or whose beam
    /// has no other anticommuting leg.
    pub(super) fn signs(&mut self, order: ExternalOrder) -> Result<LineSigns, GenerationError> {
        self.places.clear();
        for ExternalLine { leg, other } in self.external.iter().flatten() {
            let Some(other) = other else {
                return Err(GenerationError::InvalidExternalFermionLegCount {
                    legs: vec![leg.index],
                });
            };
            if leg.conjugate == other.conjugate {
                return Err(GenerationError::InvalidExternalFermionPair {
                    legs: [leg.index, other.index],
                    particles: [leg.pdg_code, other.pdg_code],
                });
            }
            if let ExternalOrder::Beams(beams) = order {
                let end = (leg.index + beams) % (2 * beams);
                if self.external.get(end).is_none_or(Option::is_none) {
                    return Err(GenerationError::InvalidExternalFermionLegCount {
                        legs: vec![leg.index],
                    });
                }
            }
            let second = usize::from(!leg.conjugate);
            self.places
                .push([leg.index, 2 * leg.index.min(other.index) + second]);
        }
        let external_negative = match order {
            ExternalOrder::Process => {
                let mut odd = false;
                for (index, left) in self.places.iter().enumerate() {
                    for right in &self.places[index + 1..] {
                        odd ^= (left[0] < right[0]) != (left[1] < right[1]);
                    }
                }
                odd
            }
            ExternalOrder::Beams(beams) => self.cycles_negative(beams),
        };
        Ok(LineSigns {
            internal_negative: self.closed_negative,
            external_negative,
        })
    }

    /// Whether the cycles to which the beams close the lines between external legs give a factor
    /// of -1. A cycle of `r` lines gives `r - 1` exchanges. No order of the two ends of a beam is
    /// needed for this: two ends of one kind, those of a particle that is its own antiparticle,
    /// have none.
    fn cycles_negative(&mut self, beams: usize) -> bool {
        let first = self.parents.len();
        self.parents.extend(first..first + beams);
        let mut odd = false;
        for index in 0..self.external.len() {
            if let Some(ExternalLine { leg, other }) = self.external[index]
                && let Some(other) = other
                && leg.index < other.index
            {
                let [left, right] = [leg, other].map(|leg| self.root(first + leg.index % beams));
                odd ^= left != right;
                self.parents[left] = right;
            }
        }
        self.parents.truncate(first);
        odd
    }

    fn root(&mut self, mut node: usize) -> usize {
        while self.parents[node] != node {
            self.parents[node] = self.parents[self.parents[node]];
            node = self.parents[node];
        }
        node
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generation::enumeration::permutations;
    use feynkit_model::Model;

    /// Whether an odd number of exchanges of neighbours takes `fields` to `target`.
    fn odd_exchanges(mut fields: Vec<usize>, target: &[usize]) -> bool {
        let mut odd = false;
        for (place, field) in target.iter().enumerate() {
            let mut position = fields.iter().position(|other| other == field).unwrap();
            while position > place {
                fields.swap(position - 1, position);
                position -= 1;
                odd ^= true;
            }
        }
        assert_eq!(fields, target);
        odd
    }

    /// Every graph of `vertices` vertices with one conjugate field, `2 * vertex`, and one field,
    /// `2 * vertex + 1`, and with `pairs` pairs of external legs, in every order of the legs.
    fn check_every_graph(vertices: usize, pairs: usize, beams: bool) -> usize {
        let model = Model::qed();
        let [field, conjugate] = ["e-", "e+"].map(|name| model.particle(name).unwrap());
        let mut lines = FieldLines::default();
        let mut graphs = 0;
        for order in permutations(2 * pairs) {
            // Leg `order[pair]` ends with a conjugate field and leg `order[pairs + pair]` with a
            // field. The two legs of a beam enter and leave with it.
            if beams && (0..pairs).any(|pair| order[pair] % pairs != order[pairs + pair] % pairs) {
                continue;
            }
            // The field end `line` contracts with the conjugate end `ends[line]`; the numbers
            // from `vertices` on are external legs.
            for ends in permutations(vertices + pairs) {
                if (vertices..vertices + pairs).any(|line| ends[line] >= vertices) {
                    continue;
                }
                lines.reset(vertices);
                let mut target = Vec::new();
                let mut legs = vec![0; 2 * pairs];
                for (line, &end) in ends.iter().enumerate() {
                    if line >= vertices {
                        let index = order[line - vertices];
                        lines.external(end, index, conjugate);
                        legs[index] = 2 * end;
                    } else if end >= vertices {
                        let index = order[pairs + end - vertices];
                        lines.external(line, index, field);
                        legs[index] = 2 * line + 1;
                    } else {
                        lines.join(line, end);
                        target.extend([2 * line + 1, 2 * end]);
                    }
                }
                let external_order = if beams {
                    for beam in 0..pairs {
                        let mut ends = [legs[beam], legs[pairs + beam]];
                        ends.sort_by_key(|field| field % 2);
                        target.extend(ends);
                    }
                    ExternalOrder::Beams(pairs)
                } else {
                    target.extend(legs);
                    ExternalOrder::Process
                };
                let signs = lines.signs(external_order).unwrap();
                assert_eq!(
                    signs.internal_negative ^ signs.external_negative,
                    odd_exchanges((0..2 * vertices).collect(), &target),
                    "legs {order:?}, lines {ends:?}, {external_order:?}"
                );
                graphs += 1;
            }
        }
        graphs
    }

    #[test]
    fn signs_equal_the_exchanges_of_neighbouring_fields() {
        for (vertices, pairs) in [(1, 0), (4, 0), (1, 1), (4, 1), (2, 2), (4, 2), (3, 3)] {
            for beams in [false, true] {
                assert!(check_every_graph(vertices, pairs, beams) > 0);
            }
        }
    }

    #[test]
    fn closed_lines_exclude_the_lines_through_external_legs() {
        let model = Model::qed();
        let electron = model.particle("e-").unwrap();
        let positron = model.particle("e+").unwrap();
        let mut lines = FieldLines::default();
        // a self-loop, a cycle of two edges, and a line with the legs 1 and 0
        lines.reset(4);
        lines.join(0, 0);
        assert!(
            lines
                .signs(ExternalOrder::Process)
                .unwrap()
                .internal_negative
        );
        lines.join(1, 2);
        lines.join(2, 1);
        lines.external(3, 0, electron);
        lines.external(3, 1, positron);
        let signs = |internal_negative, external_negative| LineSigns {
            internal_negative,
            external_negative,
        };
        assert_eq!(
            lines.signs(ExternalOrder::Process).unwrap(),
            signs(false, true)
        );
        // the spin sum of one beam contracts the two ends in the order of the line
        assert_eq!(
            lines.signs(ExternalOrder::Beams(1)).unwrap(),
            signs(false, false)
        );
    }

    /// Two ghosts that are their own antiparticles can be the two kinds of ends of a line. Then
    /// both ends of a beam are of one kind.
    #[test]
    fn beams_with_two_ends_of_one_kind_have_the_sign_of_their_cycles() {
        let model = Model::qed();
        let mut lines = FieldLines::default();
        // The beams 0 and 2 have two fields, and the beams 1 and 3 two conjugate fields.
        let mut signs = |beams: usize, pairs: &[[usize; 2]]| {
            lines.reset(pairs.len());
            for (node, pair) in pairs.iter().enumerate() {
                for &index in pair {
                    let name = ["e-", "e+"][index % beams % 2];
                    lines.external(node, index, model.particle(name).unwrap());
                }
            }
            let signs = lines.signs(ExternalOrder::Beams(beams)).unwrap();
            [signs.internal_negative, signs.external_negative]
        };
        // Two lines from one beam to the other are one cycle, across the cut or on its two sides.
        assert_eq!(signs(2, &[[0, 3], [1, 2]]), [false, true]);
        assert_eq!(signs(2, &[[0, 1], [2, 3]]), [false, true]);
        // Two such cycles, and one cycle of four lines.
        assert_eq!(signs(4, &[[0, 5], [1, 4], [2, 7], [3, 6]]), [false, false]);
        assert_eq!(signs(4, &[[0, 5], [1, 6], [2, 7], [3, 4]]), [false, true]);
    }

    #[test]
    fn a_beam_with_one_anticommuting_end_is_refused() {
        let model = Model::qed();
        let mut lines = FieldLines::default();
        // One line joins two beams whose other ends commute.
        lines.reset(1);
        for (index, name) in ["e-", "e+"].into_iter().enumerate() {
            lines.external(0, index, model.particle(name).unwrap());
        }
        let error = lines.signs(ExternalOrder::Beams(2)).unwrap_err();
        let expected = "external fermion flow must have exactly two legs, found [0]";
        assert!(error.to_string().starts_with(expected), "{error}");
    }

    #[test]
    fn the_first_leg_without_a_partner_is_refused() {
        let model = Model::qed();
        let electron = model.particle("e-").unwrap();
        let mut lines = FieldLines::default();
        for (nodes, expected) in [
            ([0, 1, 0], "external fermion flow between legs [0, 2]"),
            (
                [0, 1, 1],
                "external fermion flow must have exactly two legs, found [0]",
            ),
        ] {
            lines.reset(2);
            for (index, node) in nodes.into_iter().enumerate() {
                lines.external(node, index, electron);
            }
            let error = lines.signs(ExternalOrder::Process).unwrap_err();
            assert!(error.to_string().starts_with(expected), "{error}");
        }
    }
}
