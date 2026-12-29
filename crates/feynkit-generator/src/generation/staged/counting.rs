//! Exact amplitude counts read from enumerated assignments, without physical preparation.
//!
//! Physical preparation of an amplitude assignment without pruning hooks accepts it unchanged:
//! it has no cut, sewn-pair or mirror filter, charge-conjugation repair keeps the generator's
//! rules, and those already passed the vertex restrictions. What [`crate::Request::count`] reads
//! from it is the automorphism order of the compact assignment, the multiplicity of its
//! interchangeable legs, its coupling orders and the Grassmann sign of its prepared input.
//! [`FieldLines`] reads this sign from the compact assignment as it does from a prepared graph if
//! preparation refuses no rule ([`feynkit_model::VertexRule::has_graph_sign`] and a limit of the
//! fermion loops) and every anticommuting leg is a directed particle or antiparticle. Other
//! requests count through physical preparation.

use super::{
    BTreeMap, BigInt, BigRational, CompactDiagram, Counts, ExternalLabel, GenerationError,
    GenerationReport, GenerationType, Generator, LoopCounts, OrderClasses, ParticleId,
    ParticleStub, PreparedSearch, Request, Run, Stage,
};
use crate::generation::fermion_sign::{ExternalOrder, FieldLines};
use linnet::half_edge::involution::Flow;

/// The diagrams and their summed signed multiplicity in one order class, loop order and
/// automorphism order.
#[derive(Default)]
struct Bucket {
    diagrams: u64,
    weight: i128,
}

/// Counts of the assignments of one search; see the module documentation.
pub(super) struct Counter<'a> {
    search: &'a PreparedSearch,
    generator: &'a Generator,
    /// Per particle index: whether the particle anticommutes.
    anticommuting: Vec<bool>,
    /// Whether some rule is a contact.
    contacts: bool,
    /// Whether some rule has anticommuting stubs; otherwise every sign is positive.
    signed: bool,
    /// Whether the external line ordering enters the sign.
    external_ordering: bool,
    multiplicity: i128,
    /// Per local rule, its nonzero coupling orders, when squared orders classify diagrams.
    rule_orders: Option<Vec<BTreeMap<String, usize>>>,
    buckets: BTreeMap<(BTreeMap<String, usize>, usize, u128), Bucket>,
    // Reused for every assignment.
    lines: FieldLines,
    /// The node of every vertex, the first one of a contact.
    nodes: Vec<usize>,
}

impl<'a> Counter<'a> {
    /// The counter of `search`, or `None` when its request counts through preparation.
    pub(super) fn new(
        search: &'a PreparedSearch,
        generator: &'a Generator,
    ) -> Result<Option<Self>, GenerationError> {
        let model = &*generator.model;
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
        let external_ordering = search.resolved.orders_external_fermions();
        let mut contacts = false;
        let mut signed = false;
        for (&rule, stubs) in search.signatures.rules.iter().zip(&search.signatures.stubs) {
            let definition = model.vertex_rule_by_id(rule)?;
            if !definition.has_graph_sign(model)?
                || generator.evades_loop_limit(request, definition)?
            {
                return Ok(None);
            }
            contacts |= generator.cache.stars.rule(rule).contact().len() > 0;
            for stub in stubs {
                let particle = model.particle_by_id(stub.field)?;
                let anticommutes = anticommuting[stub.field.index()];
                if anticommutes != anticommuting[particle.antiparticle.index()]
                    || anticommutes && stub.flow.is_none()
                {
                    return Ok(None);
                }
                signed |= anticommutes;
            }
        }
        // Preparation refuses a contact if the external fermions are not ordered.
        if contacts && !external_ordering {
            return Ok(None);
        }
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
            generator,
            anticommuting,
            contacts,
            signed,
            external_ordering,
            multiplicity: search.externals.interchangeable_leg_permutations()?.into(),
            rule_orders,
            buckets: BTreeMap::new(),
            lines: FieldLines::default(),
            nodes: Vec::new(),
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
        let negative = self.signed && self.negative(compact)?;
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

    /// Whether the sign of the prepared input of `compact` is negative.
    fn negative(
        &mut self,
        compact: &CompactDiagram<ParticleId, ExternalLabel>,
    ) -> Result<bool, GenerationError> {
        let rules = compact.rules();
        self.lines.reset(rules.len());
        self.nodes.clear();
        self.nodes.extend(0..rules.len());
        let model = &*self.generator.model;
        let stars = &self.generator.cache.stars;
        let rule = |rule: u32| self.search.signatures.rules[rule as usize];
        if self.contacts {
            stars.check_odd_contacts(rules.iter().copied().map(rule), model)?;
            for (node, &local) in self.nodes.iter_mut().zip(rules) {
                let contact = stars.rule(rule(local)).contact();
                if contact.len() > 0 {
                    *node = self.lines.contact(contact);
                }
            }
        }
        // The node of a leg of a vertex. The nodes of contacts follow those of all vertices.
        let node = |vertex: usize, field: ParticleId, flow: Option<Flow>| {
            let first = self.nodes[vertex];
            if first < rules.len() {
                return first;
            }
            let leg = stars
                .rule(rule(rules[vertex]))
                .contact_leg(&ParticleStub { field, flow });
            first + leg.expect("a contact has every anticommuting leg of its vertex")
        };
        for edge in compact.edges() {
            let stub = edge.stub.expect("a complete diagram assigns every edge");
            if self.anticommuting[stub.field.index()] {
                let [left, right] = edge.vertices;
                let left = node(left, *stub.field, stub.flow);
                let right = node(right, *stub.field, stub.flow.map(|flow| -flow));
                self.lines.join(left, right);
            }
        }
        if self.external_ordering {
            for (vertex, label, stub) in compact.legs() {
                if !self.anticommuting[stub.field.index()] {
                    continue;
                }
                let ExternalLabel::Exact { index, .. } = *label else {
                    unreachable!("ordered anticommuting legs are labelled exactly")
                };
                let mut particle = model.particle_by_id(*stub.field)?;
                if stub.flow == Some(Flow::Source) {
                    particle = model.particle_by_id(particle.antiparticle)?;
                }
                let node = node(vertex, *stub.field, stub.flow);
                // A leg without a direction counts through preparation.
                self.lines.external(node, index, particle, false);
            }
        }
        let signs = self.lines.signs(ExternalOrder::Process)?;
        Ok(signs.internal_negative ^ signs.external_negative)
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
    use feynkit_model::Model;
    use num_bigint::BigUint;
    use serde_json::{Value, json};
    use std::sync::Arc;

    /// The counts of `request` read from its assignments, when it has them, and through
    /// physical preparation.
    fn counts(model: &Arc<Model>, request: &Request, run: &Run) -> (Option<Counts>, Counts) {
        let generator = Generator::new(Arc::clone(model));
        let search = generator.search(request, run.classes).unwrap();
        let fast = Counter::new(&search, &generator)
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

    /// Quantum electrodynamics in version 2 with a contact of an electron and a muon line.
    fn contact_model() -> Arc<Model> {
        let mut definition: Value = serde_json::from_str(&Model::qed().to_json().unwrap()).unwrap();
        definition["schema_version"] = json!(2);
        (definition["lorentz_structures"].as_array_mut().unwrap()).push(json!({
            "name": "LINES", "spins": [2, 2, 2, 2], "structure": "Identity(1,2)*Identity(3,4)"
        }));
        let rules = definition["vertex_rules"].as_array_mut().unwrap();
        for rule in rules.iter_mut() {
            rule["grassmann_order"] = json!([0, 1]);
        }
        let coupling = rules[0]["couplings"].clone();
        rules.push(json!({
            "name": "EM", "particles": ["e+", "e-", "mu+", "mu-"],
            "grassmann_order": [0, 1, 2, 3], "color_structures": ["1"],
            "lorentz_structures": ["LINES"], "couplings": coupling
        }));
        Arc::new(Model::from_json(&definition.to_string()).unwrap())
    }

    #[test]
    fn assignment_counts_include_contacts_of_different_legs() {
        for (process, loops) in [
            (Process::new(["e-", "mu-"], ["e-", "mu-"]), 2),
            (Process::new(["e-", "e+"], ["mu-", "mu+"]), 1),
            (Process::new(["e-"], ["e-"]), 2),
            (Process::new(["a"], ["a"]), 2),
        ] {
            let request = process.amplitude(Loops::total(0..=loops));
            check("contact", &contact_model(), &request, true);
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
