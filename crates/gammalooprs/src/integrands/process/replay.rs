//! Evaluation of a cross-section graph from recorded operations.
//!
//! [`record`] evaluates one point with the number type `utils::rec::Rec`. The tape is valid for every point with the
//! same accepted cuts, existing thresholds and overlap groups ([`Signature`]), as long as the recorded comparisons have
//! the same outcome.
pub(crate) mod center;
pub(crate) mod machine;
pub mod observables;
pub mod production;
pub mod sampler;

use super::cross_section::CrossSectionIntegrand;
use machine::{Compiled, Machine};
use super::*;
use crate::subtraction::lu_counterterm::{CanonicalOverlaps, CanonicalPrecision, SolveGroupLayout};
use crate::utils::rec::{self, Rec, Tape};

impl MomentumSpaceEvaluationInput {
    /// Loop momenta only, unit weight and no selection.
    pub fn plain(momenta: &[f64]) -> Self {
        Self {
            loop_momenta: momenta.chunks_exact(3).map(|k| ThreeMomentum::new(F(k[0]), F(k[1]), F(k[2]))).collect(),
            integrator_weight: F(1.0),
            graph_id: None,
            group_id: None,
            orientation: None,
            channel_id: None,
        }
    }
}

/// Accepted cuts, existing thresholds, overlap groups and the zero components of their centers.
pub type Signature = Vec<u32>;

/// Inputs of a tape: loop momenta, spatial external momenta, then the center components of every overlap group.
pub struct Inputs {
    pub values: Vec<f64>,
    pub signature: Signature,
}

fn center_components(overlaps: &CanonicalOverlaps) -> Vec<f64> {
    overlaps.center_components()
}

/// Tapes by signature, shared between the threads of one integrand.
#[derive(Default)]
pub struct Library {
    tapes: std::sync::RwLock<std::collections::HashMap<Signature, Option<Arc<Compiled>>>>,
    /// failed recordings by signature with the last reason
    failures: std::sync::Mutex<std::collections::HashMap<Signature, (usize, String)>>,
}

/// What happened to the points of one thread.
#[derive(Default, Clone, Debug)]
pub struct Counters {
    pub points: usize,
    pub replayed: usize,
    pub recorded: usize,
    pub refused: usize,
    pub blocks: usize,
    pub geometry: std::time::Duration,
    pub replay: std::time::Duration,
    pub programs: std::time::Duration,
    /// comparisons with another outcome, by the functions around them
    pub failed: std::collections::BTreeMap<String, usize>,
}

/// Evaluate points with the tapes of `library`; new signatures are recorded. `NaN` marks points that need the standard
/// evaluation.
pub fn evaluate(
    integrand: &mut ProcessIntegrand,
    model: &Model,
    library: &Library,
    machine: &mut ReplayMachine,
    points: &[&[f64]],
    counters: &mut Counters,
) -> Result<Vec<f64>> {
    let started = Instant::now();
    let mut out = vec![f64::NAN; points.len()];
    let mut groups = std::collections::BTreeMap::<Signature, Vec<(usize, Vec<f64>)>>::new();
    for (index, point) in points.iter().enumerate() {
        let ProcessIntegrand::CrossSection(graph) = &mut *integrand else {
            return Err(eyre!("only cross sections can be recorded"));
        };
        let input = MomentumSpaceEvaluationInput::plain(point);
        let mut metadata = EvaluationMetaData::new_empty();
        let Ok(anchor) = prepare(graph, model, &input, &mut metadata) else {
            continue;
        };
        let inputs = tape_inputs(&anchor);
        groups.entry(inputs.signature).or_default().push((index, inputs.values));
    }
    counters.geometry += started.elapsed();
    counters.points += points.len();
    for (signature, members) in groups {
        let known = library.tapes.read().unwrap().get(&signature).cloned();
        let compiled = match known {
            Some(compiled) => compiled,
            None => {
                // A point close to the boundary of a threshold cannot be recorded; others with the same signature can.
                const ATTEMPTS: usize = 8;
                let mut compiled = None;
                for (index, _) in members.iter().take(ATTEMPTS) {
                    let input = MomentumSpaceEvaluationInput::plain(points[*index]);
                    counters.recorded += 1;
                    let reason = match record(integrand, model, &input) {
                        Ok(tape) if tape.signature == signature => {
                            compiled = Some(Arc::new(Compiled::new(&tape.tape, tape.re, &[])));
                            break;
                        }
                        Ok(_) => "the signature changed".to_string(),
                        Err(error) => format!("{error:#}"),
                    };
                    let mut failures = library.failures.lock().unwrap();
                    let entry = failures.entry(signature.clone()).or_default();
                    *entry = (entry.0 + 1, reason);
                    if entry.0 >= ATTEMPTS {
                        break;
                    }
                }
                let failed = library.failures.lock().unwrap().get(&signature).map_or(0, |x| x.0);
                if compiled.is_some() || failed >= ATTEMPTS {
                    library.tapes.write().unwrap().insert(signature, compiled.clone());
                }
                compiled
            }
        };
        let started = Instant::now();
        let Some(compiled) = compiled else {
            counters.refused += members.len();
            continue;
        };
        for block in members.chunks(evaluators::block::LANES) {
            let inputs = block.iter().map(|x| x.1.as_slice()).collect_vec();
            let values = machine.0.run(&compiled, &inputs, false);
            counters.blocks += 1;
            for &(check, lane) in &machine.0.failed_checks {
                if lane < block.len() {
                    *counters.failed.entry(compiled.origins[check].clone()).or_default() += 1;
                }
            }
            for ((index, _), value) in block.iter().zip(values) {
                out[*index] = value;
                if value.is_nan() { counters.refused += 1 } else { counters.replayed += 1 }
            }
        }
        counters.replay += started.elapsed();
    }
    counters.programs = machine.0.program_time;
    Ok(out)
}

#[derive(Default)]
pub struct ReplayMachine(Machine);

impl Library {
    pub fn describe(&self) -> String {
        let tapes = self.tapes.read().unwrap();
        let failures = self.failures.lock().unwrap();
        let reasons = failures.values().map(|x| x.1.as_str()).unique().take(3).join(" | ");
        format!(
            "{} signatures, {} failed recordings [{reasons}], {} refused; largest: {}",
            tapes.len(),
            failures.values().map(|x| x.0).sum::<usize>(),
            tapes.values().filter(|x| x.is_none()).count(),
            tapes.values().flatten().map(|x| x.describe()).max_by_key(|x| x.len()).unwrap_or_default()
        )
    }
}

/// The inputs in the order in which [`record`] declares them.
fn tape_inputs(anchor: &GammaLoopSample<ArbPrec>) -> Inputs {
    let (mut values, mut signature) = (Vec::new(), Vec::new());
    for row in anchor.groups.iter().flat_map(|(_, rows)| rows) {
        let mut spatial = |p: &ThreeMomentum<F<ArbPrec>>| {
            values.extend([&p.px, &p.py, &p.pz].map(|x| x.0.into_f64()));
        };
        row.sample.sample.loop_moms.iter().for_each(&mut spatial);
        row.sample.sample.external_moms.iter().for_each(|p| spatial(&p.spatial));
        if let Some(overlaps) = &row.physical_overlaps {
            values.extend(center_components(overlaps));
            signature.extend(overlaps.signature());
        }
    }
    Inputs { values, signature }
}

pub struct Recorded {
    pub(crate) tape: Tape,
    pub(crate) re: u32,
    pub signature: Signature,
    pub value: f64,
    /// spatial components of the external momenta
    pub(crate) externals: Vec<f64>,
    /// solve groups in the order of the center components
    pub(crate) groups: Vec<SolveGroupLayout>,
}

/// Prepare one point exactly as the standard evaluation does and return the tape inputs.
fn prepare(
    integrand: &mut CrossSectionIntegrand,
    model: &Model,
    input: &MomentumSpaceEvaluationInput,
    metadata: &mut EvaluationMetaData,
) -> Result<GammaLoopSample<ArbPrec>> {
    let source = EvaluationSource::Momentum { input, candidate_lmb: None };
    let mut anchor = source
        .prepare_draw(integrand, metadata)?
        .ok_or_else(|| eyre!("a momentum source has a canonical draw"))?;
    anchor.prepare_physical_overlaps(integrand, model, CanonicalPrecision::Guarded, metadata)?;
    Ok(anchor)
}

pub fn record(
    integrand: &mut ProcessIntegrand,
    model: &Model,
    input: &MomentumSpaceEvaluationInput,
) -> Result<Recorded> {
    let ProcessIntegrand::CrossSection(integrand) = integrand else {
        return Err(eyre!("only cross sections can be recorded"));
    };
    let mut metadata = EvaluationMetaData::new_empty();
    let mut anchor = prepare(integrand, model, input, &mut metadata)?;
    for row in anchor.groups.iter_mut().flat_map(|(_, rows)| rows) {
        row.physical_overlaps = row.physical_overlaps.as_ref().map(|x| Arc::new(x.with_distinct_components()));
    }
    let representation = integrand
        .get_settings()
        .stability
        .levels
        .first()
        .copied()
        .ok_or_else(|| eyre!("no stability level"))?
        .resolved_representation(integrand.generated_representations())?;
    let original = EvaluationSource::Momentum { input, candidate_lmb: None };
    let source = original.with_anchor(Some(&anchor));
    let mut sample = source.build_gamma_sample::<Rec, _>(integrand, &mut metadata)?;
    rec::start();
    let mut signature = Vec::new();
    let (mut externals, mut groups) = (Vec::new(), Vec::new());
    for row in sample.groups.iter_mut().flat_map(|(_, rows)| rows) {
        let variable = |x: &mut F<Rec>| x.0 = rec::input(x.0.v);
        for p in row.sample.sample.loop_moms.0.iter_mut() {
            [&mut p.px, &mut p.py, &mut p.pz].into_iter().for_each(variable);
        }
        for p in row.sample.sample.external_moms.iter_mut() {
            let p = &mut p.spatial;
            externals.extend([p.px.0.v, p.py.0.v, p.pz.0.v]);
            [&mut p.px, &mut p.py, &mut p.pz].into_iter().for_each(variable);
        }
        if let Some(overlaps) = &row.physical_overlaps {
            rec::register(&center_components(overlaps));
            signature.extend(overlaps.signature());
            let term = integrand.get_graph(row.graph_id);
            groups.extend(term.counterterm.solve_group_layouts(overlaps, &term.lmbs));
        }
    }
    static IDENTITY: std::sync::OnceLock<Rotation> = std::sync::OnceLock::new();
    let rotation = IDENTITY.get_or_init(|| Rotation::new(crate::momentum::RotationMethod::Identity));
    let result = evaluate_single::<Rec, _>(
        integrand,
        EvaluationTarget::Physical(model),
        &sample,
        rotation,
        &mut metadata,
        Some(&anchor),
        representation,
    );
    let mut tape = *rec::finish().ok_or_else(|| eyre!("the tape is gone"))?;
    let value = result?.integrand_result.re.0;
    if let Some(error) = &metadata.threshold_counterterm_error {
        return Err(eyre!("{error}"));
    }
    if let Some(reason) = &tape.failure {
        return Err(eyre!("cannot replay: {reason}"));
    }
    let re = tape.operand(value);
    Ok(Recorded { tape, re, signature, value: value.v, externals, groups })
}

impl Recorded {
    /// Number of comparisons by the functions around them, for `GL55_TAPE_TRACE=1`.
    pub fn comparisons(&self) -> String {
        let mut count = std::collections::BTreeMap::<&str, (usize, String)>::new();
        for (guard, origin) in self.tape.guards.iter().zip(&self.tape.guard_origins) {
            let (n, example) = count.entry(origin).or_default();
            *n += 1;
            let value = |i: u32| self.tape.values[i as usize];
            *example = format!("{:e} {:?} {:e}", value(guard.a), guard.ordering, value(guard.b));
        }
        count.iter().map(|(origin, (n, example))| format!("\nGUARD {n} x {origin}; {example}")).collect()
    }

    pub fn statistics(&self) -> String {
        let t = &self.tape;
        let mut count = std::collections::BTreeMap::<String, usize>::new();
        for node in &t.nodes {
            *count.entry(format!("{:?}", node.op)).or_default() += 1;
        }
        // nodes needed for the result
        let (needed, calls) = machine::dependencies(t, vec![self.re]);
        let used = needed.iter().filter(|x| **x).count();
        let live_guards = t.guards.iter().filter(|g| needed[g.a as usize] && needed[g.b as usize]).count();
        format!(
            "value {:e}: {} nodes ({} needed), {} inputs, {} roots, {} calls ({} needed, {} distinct programs, {} without block form, {} parameters), {} guards ({} on needed nodes); {:?}",
            self.value,
            t.nodes.len(),
            used,
            t.input_count,
            t.roots.len(),
            t.calls.len(),
            calls.iter().filter(|x| **x).count(),
            t.calls.iter().map(|c| Arc::as_ptr(&c.program) as usize).collect::<std::collections::BTreeSet<_>>().len(),
            t.calls.iter().filter(|c| c.block.is_none()).count(),
            t.calls.iter().map(|c| c.inputs.len()).sum::<usize>(),
            t.guards.len(),
            live_guards,
            count,
        )
    }

    /// Start points of the counterterm rays for `GL55_TAPE_TRACE=1`: active lines, lines of the thresholds, and for every
    /// overlap group its thresholds and its point.
    pub fn start_points(&self) -> String {
        let line = |g: &SolveGroupLayout| format!("\nSTART lines {:?} thresholds {:?} points {:?}", g.active, g.thresholds, g.overlaps);
        self.groups.iter().map(line).collect()
    }
}
