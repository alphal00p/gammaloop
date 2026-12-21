//! Exact amplitude counts read from enumerated assignments, without physical preparation.
//!
//! Physical preparation of an amplitude assignment without pruning hooks accepts it unchanged:
//! it has no cut, sewn-pair or mirror filter, charge-conjugation repair keeps the generator's
//! rules, and those already passed the vertex restrictions. What [`crate::Request::count`] reads
//! from it is the automorphism order of the compact assignment, the multiplicity of its
//! interchangeable legs, its coupling orders and the Grassmann sign of its prepared input. When
//! every rule joins anticommuting lines pairwise and in flow (one incoming and one outgoing
//! anticommuting stub, or none), and every anticommuting leg is a directed particle or
//! antiparticle, those lines neither branch nor end inside the graph, so preparation raises no
//! fermion-flow error and the sign is a property of the compact assignment: the parity of its
//! closed anticommuting loops, and unless symmetrized external fermions drop it, the parity of
//! its external line ordering. Other requests count through physical preparation.

use super::{
    BTreeMap, BigInt, BigRational, CompactDiagram, Counts, ExternalLabel, GenerationError,
    GenerationReport, GenerationType, LoopCounts, Model, OrderClasses, ParticleId, PreparedSearch,
    Request, Run, Stage,
};
use crate::generation;
use linnet::half_edge::involution::Flow;

/// The diagrams and their summed signed multiplicity in one order class, loop order and
/// automorphism order.
#[derive(Default)]
struct Bucket {
    diagrams: u64,
    weight: i128,
}

/// An anticommuting leg of an assignment.
#[derive(Clone, Copy)]
struct Leg {
    index: usize,
    /// Whether the leg's all-incoming particle is the antiparticle of its field.
    antiparticle: bool,
    field: ParticleId,
}

/// Counts of the assignments of one search; see the module documentation.
pub(super) struct Counter<'a> {
    search: &'a PreparedSearch,
    /// Per particle index: whether the particle anticommutes.
    anticommuting: Vec<bool>,
    /// Per particle index: the PDG codes of the particle and of its antiparticle.
    pdg_codes: Vec<[i64; 2]>,
    /// Whether some rule has anticommuting stubs; otherwise every sign is positive.
    signed: bool,
    /// Whether the external line ordering enters the sign.
    external_ordering: bool,
    multiplicity: i128,
    /// Per local rule, its nonzero coupling orders, when squared orders classify diagrams.
    rule_orders: Option<Vec<BTreeMap<String, usize>>>,
    buckets: BTreeMap<(BTreeMap<String, usize>, usize, u128), Bucket>,
    // Reused per-assignment buffers.
    parents: Vec<usize>,
    touched: Vec<bool>,
    open: Vec<Option<Leg>>,
    lines: Vec<((i64, i64), usize, [usize; 2])>,
}

impl<'a> Counter<'a> {
    /// The counter of `search`, or `None` when its request counts through preparation.
    pub(super) fn new(
        search: &'a PreparedSearch,
        model: &Model,
    ) -> Result<Option<Self>, GenerationError> {
        let request = &search.request;
        if request.kind != GenerationType::Amplitude
            || request.has_pruning_hooks()
            || search.externals.has_sewn_pairs()
            || search.resolved.identifies_mirror_images()
        {
            return Ok(None);
        }
        let anticommuting = model
            .particles()
            .iter()
            .map(|particle| particle.is_anticommutating())
            .collect::<Vec<_>>();
        let mut signed = false;
        for stubs in &search.signatures.stubs {
            for stub in stubs {
                let particle = model.particle_by_id(stub.field)?;
                if anticommuting[stub.field.index()] != anticommuting[particle.antiparticle.index()]
                {
                    return Ok(None);
                }
            }
            let mut flows = stubs
                .iter()
                .filter(|stub| anticommuting[stub.field.index()])
                .map(|stub| stub.flow);
            match (flows.next(), flows.next(), flows.next()) {
                (None, ..) => {}
                (Some(Some(first)), Some(Some(second)), None) if first != second => signed = true,
                _ => return Ok(None),
            }
        }
        let resolved = &search.resolved;
        let external_ordering = !(resolved.symmetrize_external_fermions
            && (resolved.symmetrize_initial || resolved.symmetrize_final));
        for (label, stub) in search.externals.legs() {
            let particle = model.particle_by_id(stub.field)?;
            if anticommuting[stub.field.index()] != anticommuting[particle.antiparticle.index()] {
                return Ok(None);
            }
            if !anticommuting[stub.field.index()] {
                continue;
            }
            if stub.flow.is_none()
                || particle.is_antiparticle()
                || !model
                    .particle_by_id(particle.antiparticle)?
                    .is_antiparticle()
                || (external_ordering && !matches!(label, ExternalLabel::Exact { .. }))
            {
                return Ok(None);
            }
        }
        let pdg_codes = model
            .particles()
            .iter()
            .map(|particle| {
                Ok([
                    particle.pdg_code,
                    model.particle_by_id(particle.antiparticle)?.pdg_code,
                ])
            })
            .collect::<Result<Vec<_>, GenerationError>>()?;
        let classify = OrderClasses::classifies(request);
        if !classify && !Self::coupling_order_sums_fit_usize(search) {
            return Ok(None);
        }
        let rule_orders = classify.then(|| {
            search
                .signatures
                .rules
                .iter()
                .map(|&rule| search.rule_orders[rule.index()].clone())
                .collect::<Vec<_>>()
        });
        Ok(Some(Self {
            search,
            anticommuting,
            pdg_codes,
            signed,
            external_ordering,
            multiplicity: search.externals.interchangeable_leg_permutations()?.into(),
            rule_orders,
            buckets: BTreeMap::new(),
            parents: Vec::new(),
            touched: Vec::new(),
            open: Vec::new(),
            lines: Vec::new(),
        }))
    }

    /// Proves that summing per-rule coupling orders across any accepted graph cannot
    /// overflow `usize`, matching `PreparedSearch::prepare`'s overflow check without
    /// rebuilding per-diagram order maps when squared orders are absent.
    fn coupling_order_sums_fit_usize(search: &PreparedSearch) -> bool {
        let mut max_power = 0usize;
        for &rule in &search.signatures.rules {
            for &power in search.rule_orders[rule.index()].values() {
                max_power = max_power.max(power);
            }
        }
        if max_power == 0 {
            return true;
        }
        let leg_count = search.externals.legs().count();
        let structural_cap = if search.signatures.stubs.iter().all(|stubs| stubs.len() >= 3) {
            (*search.request.loops.range().end())
                .checked_mul(2)
                .and_then(|twice| twice.checked_add(leg_count))
                .map(|sum| sum.saturating_sub(2))
        } else {
            None
        };
        let max_vertices = match (search.request.topology.max_vertices, structural_cap) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        };
        max_vertices.is_some_and(|vertices| vertices.checked_mul(max_power).is_some())
    }

    /// Count every assignment, reporting each as prepared, as preparation does.
    pub(super) fn count(mut self, request: &Request, run: &Run) -> Result<Counts, GenerationError> {
        let search = self.search;
        let mut prepared = 0usize;
        let (report, mut per_loop) = search.enumerate(run, |batch| {
            if run.cancellation_requested() {
                return Ok(());
            }
            for compact in batch {
                self.add(&compact)?;
                prepared += 1;
                if run.has_progress() {
                    run.report_progress(Stage::Prepare, prepared, None);
                }
                if run.cancellation_requested() {
                    break;
                }
            }
            Ok(())
        })?;
        let classes = OrderClasses::resolve(
            request,
            self.buckets.keys().map(|(orders, ..)| orders.clone()),
        );
        for ((orders, loops, aut), bucket) in self.buckets {
            if classes
                .as_ref()
                .is_some_and(|classes| !classes.retained(classes.class(&orders)))
            {
                continue;
            }
            let row = per_loop.entry(loops).or_default();
            row.diagrams += bucket.diagrams;
            row.sum_inv_aut += BigRational::new(bucket.diagrams.into(), aut.into());
            row.physical_weight += BigRational::new(bucket.weight.into(), BigInt::from(aut));
        }
        Ok(Counts::of(report, per_loop, run))
    }

    fn add(
        &mut self,
        compact: &CompactDiagram<ParticleId, ExternalLabel>,
    ) -> Result<(), GenerationError> {
        let aut = compact.symmetry_factor()?;
        let negative = self.signed && self.negative(compact);
        let orders = match &self.rule_orders {
            Some(rule_orders) => {
                let mut orders = BTreeMap::<String, usize>::new();
                for &rule in compact.rules() {
                    for (name, &power) in &rule_orders[rule as usize] {
                        let entry = orders.entry(name.clone()).or_default();
                        *entry = entry
                            .checked_add(power)
                            .ok_or(GenerationError::ArithmeticOverflow("coupling order"))?;
                    }
                }
                orders
            }
            None => BTreeMap::new(),
        };
        let bucket = self
            .buckets
            .entry((orders, compact.loops, aut))
            .or_default();
        let overflow = || GenerationError::ArithmeticOverflow("signed multiplicity");
        bucket.diagrams = bucket.diagrams.checked_add(1).ok_or_else(overflow)?;
        let weight = if negative {
            -self.multiplicity
        } else {
            self.multiplicity
        };
        bucket.weight = bucket.weight.checked_add(weight).ok_or_else(overflow)?;
        Ok(())
    }

    /// The Grassmann sign of the prepared input of `compact`: the parity of its closed
    /// anticommuting loops, ghosts included, and of its external line ordering when included.
    fn negative(&mut self, compact: &CompactDiagram<ParticleId, ExternalLabel>) -> bool {
        let vertices = compact.rules().len();
        self.parents.clear();
        self.parents.extend(0..vertices);
        self.touched.clear();
        self.touched.resize(vertices, false);
        self.open.clear();
        self.open.resize(vertices, None);
        self.lines.clear();
        for edge in compact.edges() {
            let stub = edge.stub.expect("a complete diagram assigns every edge");
            if self.anticommuting[stub.field.index()] {
                let [left, right] = edge.vertices;
                self.touched[left] = true;
                self.touched[right] = true;
                let (left, right) = (self.root(left), self.root(right));
                self.parents[left] = right;
            }
        }
        // Every anticommuting component is a closed loop or a line between two legs.
        let mut legs = 0;
        for (vertex, label, stub) in compact.legs() {
            if !self.anticommuting[stub.field.index()] {
                continue;
            }
            self.touched[vertex] = true;
            legs += 1;
            if !self.external_ordering {
                continue;
            }
            let ExternalLabel::Exact { index, .. } = *label else {
                unreachable!("ordered anticommuting legs are labelled exactly")
            };
            let leg = Leg {
                index,
                antiparticle: stub.flow == Some(Flow::Source),
                field: *stub.field,
            };
            let root = self.root(vertex);
            if let Some(other) = self.open[root].take() {
                let [anti, particle] = if leg.antiparticle {
                    [leg, other]
                } else {
                    [other, leg]
                };
                let key = (
                    self.pdg_codes[anti.field.index()][1],
                    self.pdg_codes[particle.field.index()][0],
                );
                self.lines.push((
                    key,
                    anti.index.min(particle.index),
                    [anti.index, particle.index],
                ));
            } else {
                self.open[root] = Some(leg);
            }
        }
        let components = (0..vertices)
            .filter(|&vertex| self.touched[vertex] && self.root(vertex) == vertex)
            .count();
        let closed_loops = components - legs / 2;
        let mut negative = closed_loops % 2 == 1;
        if self.external_ordering {
            // Preparation concatenates the lines by species key, each species in the order of
            // its lines' first legs.
            self.lines.sort_unstable();
            let ordering = self
                .lines
                .iter()
                .flat_map(|(_, _, legs)| *legs)
                .collect::<Vec<_>>();
            negative ^= generation::permutation_is_odd(&ordering);
        }
        negative
    }

    fn root(&mut self, mut vertex: usize) -> usize {
        while self.parents[vertex] != vertex {
            self.parents[vertex] = self.parents[self.parents[vertex]];
            vertex = self.parents[vertex];
        }
        vertex
    }
}

impl Counts {
    /// The totals of a search report with the per-loop rows of its counted diagrams.
    pub(super) fn of(
        report: GenerationReport,
        per_loop: BTreeMap<usize, LoopCounts>,
        run: &Run,
    ) -> Self {
        let mut result = Counts {
            skeletons: report.topology_count,
            dressings: report.interaction_assignment_count,
            complete: report.completed,
            per_loop,
            ..Default::default()
        };
        for row in result.per_loop.values() {
            result.diagrams += &row.diagrams;
            result.sum_inv_aut += &row.sum_inv_aut;
            result.physical_weight += &row.physical_weight;
        }
        run.report_progress(Stage::Done, result.diagrams.clone(), None);
        result.complete &= !run.cancellation_requested();
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generation::Generator;
    use crate::generation::cases::Case;
    use crate::{Classes, Loops, Orders, Process, Symmetrize, TopologyRules};
    use num_bigint::BigUint;
    use std::sync::Arc;

    /// The counts of `request` read from its assignments, when it has them, and through
    /// physical preparation.
    fn counts(model: &Arc<Model>, request: &Request, run: &Run) -> (Option<Counts>, Counts) {
        let generator = Generator::new(Arc::clone(model));
        let search = generator.search(request, run.classes).unwrap();
        let fast = Counter::new(&search, &generator.model)
            .unwrap()
            .map(|counter| counter.count(request, run).unwrap());
        let prepared = request.count_prepared(&generator, &search, run).unwrap();
        (fast, prepared)
    }

    fn check(name: &str, model: &Arc<Model>, request: &Request, fast_path: bool) {
        for classes in [Classes::Auto, Classes::None] {
            for threads in [1, 3] {
                let run = Run::default().threads(threads).classes(classes);
                let (fast, prepared) = counts(model, request, &run);
                assert!(
                    prepared.complete && prepared.diagrams > BigUint::default(),
                    "{name}"
                );
                assert_eq!(fast.is_some(), fast_path, "{name}");
                if let Some(fast) = fast {
                    assert_eq!(fast, prepared, "{name} {classes:?} threads={threads}");
                }
            }
        }
    }

    #[test]
    fn assignment_counts_equal_counts_through_preparation() {
        // Fermion lines and loops, ghosts, symmetrized gluons, counterterm copies, vacua and
        // tadpoles, the Standard Model with its CKM and Goldstone rules; a filtering hook and
        // cross sections take the preparation path.
        for (name, fast_path) in [
            ("qed_eemm_L1", true),
            ("qed_ee4f_L1", true),
            ("qed_eeaaa_L1", true),
            ("qed_ese_L3", true),
            ("qcd_gggg_L1", true),
            ("qcd_uugg_L1", true),
            ("qcd_uuuu_L2", true),
            ("qcd_gggg_sym_L1", true),
            ("qcd_gggg_ghost_veto_L1", true),
            ("qcd_tad_L2", true),
            ("qcd_vac_L2", true),
            ("ct_qcd_uugg_L1", true),
            ("ctorder_qcd_uugg_L1", true),
            ("phi34_2pt_L2", true),
            ("sm_eemm_L1", true),
            ("sm_ee4f_L0", true),
            ("ew_eemm_L1", true),
            ("qcd_gggg_ghost_filter_L1", false),
            ("xs_qed_eemm_L1", false),
            ("xs_qed_eeaa_L2", false),
        ] {
            let case = Case::named(name);
            let model = Arc::new(case.model());
            check(name, &model, &case.request(&model), fast_path);
        }
    }

    #[test]
    fn assignment_counts_cover_symmetrized_fermions_and_squared_orders() {
        let qed = Arc::new(Model::qed());
        let moller = Process::new(["e-", "e-"], ["e-", "e-"]).amplitude(Loops::total(1..=1));
        for symmetrize in [
            Symmetrize::default(),
            Symmetrize::INITIAL | Symmetrize::FINAL,
            Symmetrize::INITIAL | Symmetrize::FINAL | Symmetrize::EXTERNAL_FERMIONS,
            Symmetrize::FINAL | Symmetrize::EXTERNAL_FERMIONS,
        ] {
            let request = moller.clone().with_symmetrize(symmetrize);
            check("moller", &qed, &request, true);
        }
        let crossed = Process::new(["e-", "e+"], ["e-", "e+"])
            .amplitude(Loops::total(1..=1))
            .with_symmetrize(
                Symmetrize::INITIAL
                    | Symmetrize::FINAL
                    | Symmetrize::EXTERNAL_FERMIONS
                    | Symmetrize::LEFT_RIGHT,
            );
        check("crossed bhabha", &qed, &crossed, true);

        let sm = Arc::new(Model::standard_model());
        let squared = Process::new(["u", "u~"], ["d", "d~"])
            .amplitude(Loops::total(0..=1))
            .with_orders(Orders::new().max("QED", 2).squared_exact("QCD", 2));
        check("uu~ -> dd~ squared", &sm, &squared, true);
        let gluon_fusion = Process::new(["g", "g"], ["H", "g"])
            .amplitude(Loops::total(2..=2))
            .with_orders(Orders::new().exact("QCD", 5))
            .with_topology(TopologyRules::amputated());
        check("gg -> Hg", &sm, &gluon_fusion, true);

        // Unbounded coupling-order sums that could overflow usize must fall back
        // to full preparation and report ArithmeticOverflow rather than bypassing it.
        let half_max_plus_one = usize::MAX / 2 + 1;
        let overflow_model = Arc::new(
            Model::from_json(&format!(
                r#"{{
                    "name": "overflow_order",
                    "restriction": null,
                    "orders": [{{"name": "BIG", "expansion_order": 99, "hierarchy": 1}}],
                    "parameters": [
                        {{"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": null}}
                    ],
                    "particles": [
                        {{"pdg_code": 25, "name": "phi", "antiname": "phi", "spin": 1, "color": 1, "mass": "ZERO", "width": "ZERO", "texname": "phi", "antitexname": "phi", "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0}}
                    ],
                    "propagators": [
                        {{"name": "phi_prop", "particle": "phi", "numerator": "1", "denominator": "P^2"}}
                    ],
                    "lorentz_structures": [
                        {{"name": "SSS1", "spins": [1, 1, 1], "structure": "1"}}
                    ],
                    "couplings": [
                        {{"name": "GC_BIG", "expression": "1", "orders": [["BIG", {half_max_plus_one}]], "value": null}}
                    ],
                    "vertex_rules": [
                        {{"name": "V_phi3", "particles": ["phi", "phi", "phi"], "color_structures": ["1"], "lorentz_structures": ["SSS1"], "couplings": [["GC_BIG"]]}}
                    ],
                    "functions": [],
                    "form_factors": []
                }}"#
            ))
            .unwrap(),
        );
        let overflow_req =
            Process::new(["phi", "phi"], ["phi", "phi"]).amplitude(Loops::total(0..=0));
        let err = overflow_req
            .count(overflow_model, &Run::default().threads(1))
            .unwrap_err();
        assert!(
            matches!(err, GenerationError::ArithmeticOverflow("coupling order")),
            "expected coupling-order overflow, got {err:?}"
        );
    }
}
