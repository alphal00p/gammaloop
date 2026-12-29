//! The sign of a graph from the exchange of its anticommuting fields.
//!
//! By Wick's theorem the sign is the parity of the permutation that takes the anticommuting
//! fields of the vertices, vertex by vertex, to the pairs that the propagators contract, a field
//! before its conjugate, followed by the external legs in the order of the process. The fields of
//! a vertex stand in the reference order of its rule,
//! [`reference_order`](feynkit_model::VertexRule::reference_order), to which
//! [`coupling_sign`](feynkit_model::VertexRule::coupling_sign) takes the coefficient of the rule:
//! the order that a model file states for a rule is no part of the sign of a graph.
//!
//! A vertex with one field and one conjugate field commutes with all others and only continues
//! the line through it. A line between two external legs therefore leaves the pair of its ends,
//! the conjugate one first, and a closed line leaves a factor of -1. At every other vertex with
//! anticommuting legs, a contact, each of these legs ends a line. The order of the vertices is
//! irrelevant as long as at most one of them has an odd number of anticommuting legs.
//!
//! No rule with a sign has two equal anticommuting legs, so the field of an edge fixes the leg at
//! which it ends. Another order of the edges or the exchange of equal beams therefore only permutes
//! pairs of a field and its conjugate, and the sign of a graph is the same in all these frames.
//! The mirror image of a cross section is another case: it has the conjugate rules, and if these
//! list two legs of one kind in another order, only the product of sign and couplings is the same.
//! So a numerator and a sign belong together only if they are those of one frame. In a model of
//! version 2 the image is used only if it is a graph of the same request: a ghost of a beam or a
//! cut is in general another particle in it.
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

/// The sign of a graph in two parts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct LineSigns {
    /// Whether what remains of a graph with contacts and at most two external legs without their
    /// exchange, or the closed lines of any other graph, give a factor of -1.
    pub(super) internal_negative: bool,
    /// Whether two external legs of different kinds stand against the reference order of a rule,
    /// or the lines of any other graph that are not closed give a factor of -1.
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
    /// The place of its kind in the reference order of a rule: 0 for an antiparticle, 1 for a
    /// particle that is its own antiparticle, 2 for another particle.
    kind: u8,
}

/// What ends a line.
#[derive(Clone, Copy, Debug)]
enum LineEnd {
    External(ExternalLeg),
    /// A leg of a contact, by its place among the legs of all contacts.
    Contact {
        place: usize,
        conjugate: bool,
    },
}

/// The line that starts at an external leg.
#[derive(Clone, Copy, Debug)]
struct ExternalLine {
    leg: ExternalLeg,
    /// The other end, once the line reaches it.
    other: Option<LineEnd>,
}

/// The lines of the anticommuting fields through a graph, joined edge by edge. At most two edges
/// or legs may meet at a node. One value serves many graphs, so its buffers are allocated once.
#[derive(Debug, Default)]
pub(super) struct FieldLines {
    /// The union-find forest of the nodes joined so far.
    parents: Vec<usize>,
    /// For the root of a line, its end whose other end has not been met.
    open: Vec<Option<LineEnd>>,
    /// The lines of the anticommuting legs by the index of the leg.
    external: Vec<Option<ExternalLine>>,
    /// The number of legs of all contacts.
    contact_legs: usize,
    /// The places of a field after and before the permutation: the pairs that contract two legs
    /// of contacts, then the external legs.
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
        self.contact_legs = 0;
        self.places.clear();
        self.closed_negative = false;
    }

    /// Add a contact by its anticommuting legs in the reference order of the rule, each with
    /// whether it is a conjugate field. Every leg ends a line at a node of its own. The first of
    /// these nodes is returned, and the others follow it.
    pub(super) fn contact(&mut self, legs: impl IntoIterator<Item = bool>) -> usize {
        let first = self.parents.len();
        for conjugate in legs {
            self.parents.push(self.parents.len());
            self.open.push(Some(LineEnd::Contact {
                place: self.contact_legs,
                conjugate,
            }));
            self.contact_legs += 1;
        }
        first
    }

    /// The number of nodes, those of the contacts included.
    pub(super) fn nodes(&self) -> usize {
        self.parents.len()
    }

    /// Add an edge between two nodes. An edge within a line closes it.
    pub(super) fn join(&mut self, left: usize, right: usize) {
        let (left, right) = (self.root(left), self.root(right));
        if left == right {
            self.closed_negative ^= true;
            return;
        }
        self.parents[left] = right;
        if let Some(end) = self.open[left].take() {
            self.end(right, end);
        }
    }

    /// Add the external leg `index` at a node, where `particle` enters the graph.
    pub(super) fn external(
        &mut self,
        node: usize,
        index: usize,
        particle: &Particle,
        self_conjugate: bool,
    ) {
        let conjugate = particle.is_antiparticle();
        let leg = ExternalLeg {
            index,
            pdg_code: particle.pdg_code,
            conjugate,
            kind: match (self_conjugate, conjugate) {
                (true, _) => 1,
                (false, true) => 0,
                (false, false) => 2,
            },
        };
        if self.external.len() <= index {
            self.external.resize(index + 1, None);
        }
        self.external[index] = Some(ExternalLine { leg, other: None });
        let root = self.root(node);
        self.end(root, LineEnd::External(leg));
    }

    /// End the line of `root`: its first end waits for the second.
    fn end(&mut self, root: usize, end: LineEnd) {
        let Some(other) = self.open[root].take() else {
            self.open[root] = Some(end);
            return;
        };
        if let (
            LineEnd::Contact { place, conjugate },
            LineEnd::Contact {
                place: other_place,
                conjugate: other_conjugate,
            },
        ) = (end, other)
        {
            debug_assert_ne!(conjugate, other_conjugate, "an edge joins unlike ends");
            // The propagator contracts the field with the conjugate field, in this order.
            let mut pair = [place, other_place];
            if conjugate {
                pair.reverse();
            }
            for place in pair {
                self.places.push([self.places.len(), place]);
            }
        }
        for (end, other) in [(end, other), (other, end)] {
            if let LineEnd::External(leg) = end
                && let Some(line) = &mut self.external[leg.index]
            {
                line.other = Some(other);
            }
        }
    }

    /// The signs of the complete graph.
    ///
    /// # Errors
    ///
    /// The first external leg whose line has no other end, or ends at a leg of the same kind, or
    /// whose beam has no other anticommuting leg. Then a leg of a contact without a partner.
    pub(super) fn signs(&mut self, order: ExternalOrder) -> Result<LineSigns, GenerationError> {
        let contracted = self.places.len();
        for ExternalLine { leg, other } in self.external.iter().flatten() {
            let second = usize::from(!leg.conjugate);
            let place = match other {
                None => {
                    return Err(GenerationError::InvalidExternalFermionLegCount {
                        legs: vec![leg.index],
                    });
                }
                Some(LineEnd::External(other)) if leg.conjugate == other.conjugate => {
                    return Err(GenerationError::InvalidExternalFermionPair {
                        legs: [leg.index, other.index],
                        particles: [leg.pdg_code, other.pdg_code],
                    });
                }
                Some(LineEnd::External(other)) => {
                    self.contact_legs + 2 * leg.index.min(other.index) + second
                }
                // The external leg takes the place of the leg of the contact, a leg of the same
                // kind.
                Some(LineEnd::Contact { place, conjugate }) => {
                    debug_assert!(
                        leg.kind == 1 || leg.conjugate == *conjugate,
                        "an external leg stands for a leg of its kind"
                    );
                    *place
                }
            };
            let external = match order {
                ExternalOrder::Process => leg.index,
                ExternalOrder::Beams(beams) => {
                    let end = (leg.index + beams) % (2 * beams);
                    if self.external.get(end).is_none_or(Option::is_none) {
                        return Err(GenerationError::InvalidExternalFermionLegCount {
                            legs: vec![leg.index],
                        });
                    }
                    2 * (leg.index % beams) + second
                }
            };
            self.places.push([contracted + external, place]);
        }
        if self.open.iter().any(Option::is_some) {
            return Err(GenerationError::GraphConstruction(
                "an anticommuting leg of a contact has no partner".to_owned(),
            ));
        }
        let odd = match order {
            ExternalOrder::Beams(beams) if self.contact_legs == 0 => self.cycles_negative(beams),
            _ => {
                let mut odd = false;
                for (index, left) in self.places.iter().enumerate() {
                    for right in &self.places[index + 1..] {
                        odd ^= (left[0] < right[0]) != (left[1] < right[1]);
                    }
                }
                odd
            }
        };
        let legs = self.places.len() - contracted;
        self.places.truncate(contracted);
        Ok(if legs > 2 || self.contact_legs == 0 {
            LineSigns {
                internal_negative: self.closed_negative,
                external_negative: odd,
            }
        } else {
            // The spin sum of a beam has the conjugate field first. In a process, legs of one kind
            // have no order but that of the process.
            let kinds = self.external.iter().flatten().map(|line| line.leg.kind);
            let exchanged = matches!(order, ExternalOrder::Process) && !kinds.is_sorted();
            LineSigns {
                internal_negative: self.closed_negative ^ odd ^ exchanged,
                external_negative: exchanged,
            }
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
                && let Some(LineEnd::External(other)) = other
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
    use std::sync::LazyLock;

    /// The anticommuting legs of a vertex in the reference order: whether each is a conjugate
    /// field.
    type Vertex = [bool];
    const PAIR: &Vertex = &[true, false];
    const FOUR: &Vertex = &[true, true, false, false];

    /// Whether an odd number of exchanges of neighbours takes the fields `0, 1, ...` to `target`.
    fn odd_exchanges(target: &[usize]) -> bool {
        let mut fields = (0..target.len()).collect::<Vec<_>>();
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

    /// The signs of the graph of `vertices` that contracts the pairs `[field, conjugate field]`
    /// of `contractions` and has the external leg `index` at `field` for each `(index, field)` of
    /// `legs`. The fields are numbered through all vertices.
    fn signs(
        vertices: &[&Vertex],
        contractions: &[[usize; 2]],
        legs: &[(usize, usize)],
        order: ExternalOrder,
    ) -> LineSigns {
        static MODEL: LazyLock<Model> = LazyLock::new(Model::qed);
        let mut lines = FieldLines::default();
        lines.reset(vertices.len());
        let mut nodes = Vec::new();
        for (vertex, &fields) in vertices.iter().enumerate() {
            if fields == PAIR {
                nodes.extend([vertex, vertex]);
            } else {
                let first = lines.contact(fields.iter().copied());
                nodes.extend(first..first + fields.len());
            }
        }
        for &[field, conjugate] in contractions {
            lines.join(nodes[field], nodes[conjugate]);
        }
        let fields = vertices.concat();
        for &(index, field) in legs {
            let name = if fields[field] { "e+" } else { "e-" };
            lines.external(nodes[field], index, MODEL.particle(name).unwrap(), false);
        }
        lines.signs(order).unwrap()
    }

    /// Compare the sign of every graph of `vertices` with at most six external legs with the
    /// exchanges of neighbours, and return the number of these graphs.
    fn check_every_graph(vertices: &[&Vertex]) -> usize {
        let fields = vertices.concat();
        // Every set of contractions; the other fields are external.
        let mut contractions = vec![Vec::<[usize; 2]>::new()];
        for field in (0..fields.len()).filter(|&field| !fields[field]) {
            let mut more = Vec::new();
            for pairs in &contractions {
                for conjugate in (0..fields.len()).filter(|&conjugate| fields[conjugate]) {
                    if pairs.iter().all(|[_, used]| *used != conjugate) {
                        more.push([pairs.as_slice(), &[[field, conjugate]]].concat());
                    }
                }
            }
            contractions.extend(more);
        }
        let mut graphs = 0;
        for pairs in &contractions {
            let mut check = |legs: &[(usize, usize)], order: ExternalOrder, target: &[usize]| {
                let signs = signs(vertices, pairs, legs, order);
                assert_eq!(
                    signs.internal_negative ^ signs.external_negative,
                    odd_exchanges(&[pairs.as_flattened(), target].concat()),
                    "{vertices:?}: {pairs:?}, {legs:?}, {order:?}"
                );
                graphs += 1;
            };
            let external = (0..fields.len())
                .filter(|field| !pairs.as_flattened().contains(field))
                .collect::<Vec<_>>();
            if external.len() > 6 {
                continue;
            }
            for order in permutations(external.len()) {
                let target = order.iter().map(|&leg| external[leg]).collect::<Vec<_>>();
                let legs = target.iter().copied().enumerate().collect::<Vec<_>>();
                check(&legs, ExternalOrder::Process, &target);
            }
            // Every pairing of the external legs in beams. The conjugate end of each beam enters
            // or leaves.
            let [conjugate, field]: [Vec<_>; 2] = [true, false].map(|kind| {
                (external.iter().copied())
                    .filter(|&f| fields[f] == kind)
                    .collect()
            });
            let beams = conjugate.len();
            if beams != field.len() || beams == 0 {
                continue;
            }
            for order in permutations(beams) {
                // Bit `beam` of `entering`: whether the conjugate end enters.
                for entering in 0..(1 << beams) {
                    let mut legs = Vec::new();
                    let mut target = Vec::new();
                    for beam in 0..beams {
                        let ends = [conjugate[beam], field[order[beam]]];
                        target.extend(ends);
                        let enters = (entering >> beam) & 1 == 1;
                        let [first, second] = if enters { [0, 1] } else { [1, 0] };
                        legs.push((beam, ends[first]));
                        legs.push((beams + beam, ends[second]));
                    }
                    check(&legs, ExternalOrder::Beams(beams), &target);
                }
            }
        }
        graphs
    }

    #[test]
    fn signs_equal_the_exchanges_of_neighbouring_fields() {
        for vertices in [
            &[PAIR][..],
            &[PAIR, PAIR, PAIR],
            &[PAIR, PAIR, PAIR, PAIR],
            &[FOUR],
            &[FOUR, PAIR],
            &[PAIR, FOUR, PAIR],
            &[FOUR, FOUR],
            // legs of one kind, as for a pair of fields where one is named by its antiparticle
            &[&[true, true], &[false, false], PAIR],
            &[&[false, false], FOUR, &[true, true]],
            // one vertex with an odd number of legs
            &[&[false]],
            &[PAIR, &[true]],
            &[PAIR, &[true, false, false], PAIR],
            &[FOUR, &[true, true, false], PAIR],
        ] {
            assert!(check_every_graph(vertices) > 0);
        }
    }

    #[test]
    fn signs_calculated_by_hand() {
        let process = ExternalOrder::Process;
        let signs = |vertices: &[&Vertex], contractions: &[[usize; 2]], fields: &[usize]| {
            let legs = fields.iter().copied().enumerate().collect::<Vec<_>>();
            let signs = signs(vertices, contractions, &legs, process);
            [signs.internal_negative, signs.external_negative]
        };
        // One vertex ψ̄ χ̄ ψ χ. Scattering ψ(0) χ(1) → ψ(2) χ(3), where the final states are the
        // conjugate fields: ψ̄ χ̄ ψ χ → ψ χ ψ̄ χ̄ takes 4 exchanges.
        assert_eq!(signs(&[FOUR], &[], &[2, 3, 0, 1]), [false, false]);
        // The same with exchanged final states.
        assert_eq!(signs(&[FOUR], &[], &[2, 3, 1, 0]), [false, true]);
        // The ψ line closed at the vertex, χ from leg 0 to leg 1: ψ̄ χ̄ ψ χ → ψ ψ̄ χ χ̄ takes 3
        // exchanges, one of them the exchange of the external legs. The kernel is that of the
        // rule χ̄ χ: ψ̄ χ̄ ψ χ = -ψ̄ ψ χ̄ χ, and the closed line gives the other sign.
        assert_eq!(signs(&[FOUR], &[[2, 0]], &[3, 1]), [false, true]);
        assert_eq!(signs(&[FOUR], &[[2, 0]], &[1, 3]), [false, false]);
        // The same with the rule in the order χ̄ ψ̄ ψ χ, which is +ψ̄ ψ χ̄ χ.
        assert_eq!(signs(&[FOUR], &[[2, 1]], &[3, 0]), [true, true]);
        // The line of a vertex ψ̄ ω ψ closed through a pair vertex, with the leg ω: ω moves out
        // of the closed line with one exchange.
        let odd: &Vertex = &[true, false, false];
        assert_eq!(signs(&[odd, PAIR], &[[2, 3], [4, 0]], &[1]), [false, false]);
        // The external legs of two equal fields, exchanged.
        assert_ne!(
            signs(&[&[false, false, false]], &[], &[0, 1, 2]),
            signs(&[&[false, false, false]], &[], &[1, 0, 2])
        );
        // A line closed through two pair vertices.
        assert_eq!(signs(&[PAIR, PAIR], &[[1, 2], [3, 0]], &[]), [true, false]);
    }

    #[test]
    fn closed_lines_exclude_the_lines_through_external_legs() {
        // a self-loop, a cycle of two edges, and a line with the legs 1 and 0
        let vertices = [PAIR; 4];
        let contractions = [[1, 0], [3, 4], [5, 2]];
        let legs = [(0, 7), (1, 6)];
        let signs = |contractions, order| {
            let signs = signs(&vertices, contractions, &legs, order);
            [signs.internal_negative, signs.external_negative]
        };
        let process = ExternalOrder::Process;
        assert_eq!(signs(&contractions[..1], process), [true, true]);
        assert_eq!(signs(&contractions, process), [false, true]);
        // the spin sum of one beam contracts the two ends in the order of the line
        let beam = ExternalOrder::Beams(1);
        assert_eq!(signs(&contractions, beam), [false, false]);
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
                    lines.external(node, index, model.particle(name).unwrap(), true);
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
    fn an_anticommuting_leg_without_a_partner_is_refused() {
        let model = Model::qed();
        let [electron, positron] = ["e-", "e+"].map(|name| model.particle(name).unwrap());
        let mut lines = FieldLines::default();
        // One line joins two beams whose other ends commute.
        lines.reset(1);
        lines.external(0, 0, electron, false);
        lines.external(0, 1, positron, false);
        let error = lines.signs(ExternalOrder::Beams(2)).unwrap_err();
        let expected = "external fermion flow must have exactly two legs, found [0]";
        assert!(error.to_string().starts_with(expected), "{error}");
        // The second leg of a contact ends nowhere.
        lines.reset(0);
        let first = lines.contact([true, false]);
        lines.external(first, 0, positron, false);
        let error = lines.signs(ExternalOrder::Process).unwrap_err();
        assert!(error.to_string().contains("no partner"), "{error}");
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
                lines.external(node, index, electron, false);
            }
            let error = lines.signs(ExternalOrder::Process).unwrap_err();
            assert!(error.to_string().starts_with(expected), "{error}");
        }
    }
}
