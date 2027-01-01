use std::{fs, path::PathBuf};

use clap::Args;
use color_eyre::eyre::Context;
use colored::Colorize;
use ndarray::Array2;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::algebra::complex::Complex;
use tracing::info;

use crate::{
    commands::evaluate_samples::{evaluate_sample, EvaluateSamples},
    commands::CliArgumentMetadataExt,
    completion::CompletionArgExt,
    state::{ProcessRef, State},
};
use color_eyre::Result;
use eyre::eyre;
use gammalooprs::utils::F;

#[derive(Debug, Args, Serialize, Deserialize, Clone, JsonSchema, PartialEq, Default)]
pub struct Inspect {
    /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
    #[arg(
        short = 'p',
        long = "process",
        value_name = "PROCESS",
        completion_process_selector(crate::completion::SelectorKind::Any)
    )]
    pub process: Option<ProcessRef>,
    /// The integrand name to inspect
    #[arg(
        short = 'i',
        long = "integrand-name",
        value_name = "NAME",
        completion_integrand_selector(crate::completion::SelectorKind::Any)
    )]
    pub integrand_name: Option<String>,
    /// Integration coordinates, or flattened loop momenta `(px, py, pz) ...` with `--momentum-space`
    #[arg(
        short = 'x',
        long = "point",
        num_args = 2..,
        value_name = "POINT",
        value_delimiter = ',',
        allow_negative_numbers = true,
    )]
    pub point: Vec<f64>,

    /// Force arbitrary-precision (Arb) internal evaluation; output remains f64
    #[arg(short = 'f', long = "use_arb_prec")]
    pub use_arb_prec: bool,

    /// Interpret `--point` as spatial loop-momentum triplets; energy components are not accepted
    #[arg(short = 'm', long)]
    pub momentum_space: bool,

    /// The discrete dimensions of the sample
    #[arg(
        short = 'd',
        long = "discrete-dim",
        value_name = "DIMS",
        num_args = 1..,
        value_delimiter = ',',
        conflicts_with_all = ["graph_id", "orientation_id"],
    )]
    pub discrete_dim: Vec<usize>,

    /// Select a specific graph in momentum-space inspect
    #[arg(long = "graph-id", value_name = "GRAPH_ID")]
    pub graph_id: Option<usize>,

    /// Select a specific orientation of the selected graph in momentum-space inspect
    #[arg(
        long = "orientation-id",
        value_name = "ORIENTATION_ID",
        cli_requires("graph_id"),
        conflicts_with = "discrete_dim"
    )]
    pub orientation_id: Option<usize>,

    /// Write the inspection result as pretty JSON to this path.
    #[arg(long = "json-output", value_name = "PATH")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub json_output: Option<PathBuf>,
}

impl Inspect {
    fn validate_selector_mode(&self) -> Result<()> {
        if !self.momentum_space && (self.graph_id.is_some() || self.orientation_id.is_some()) {
            return Err(eyre!(
                "Graph and orientation selectors are only supported in momentum-space inspect."
            ));
        }
        Ok(())
    }

    fn resolve_graph_name(
        &self,
        state: &mut State,
        process_id: usize,
        integrand_name: &str,
    ) -> Result<Option<String>> {
        let Some(graph_id) = self.graph_id else {
            return Ok(None);
        };
        let integrand = state
            .process_list
            .get_integrand_mut(process_id, integrand_name)?;
        let graph_name = integrand.graph_name_by_id(graph_id).ok_or_else(|| {
            eyre!(
                "Graph id {} is out of range for integrand '{}'; it has {} graphs.",
                graph_id,
                integrand_name,
                integrand.graph_count()
            )
        })?;
        Ok(Some(graph_name.to_string()))
    }

    fn validate_x_space_point(
        &self,
        state: &mut State,
        process_id: usize,
        integrand_name: &str,
    ) -> Result<()> {
        let integrand = state
            .process_list
            .get_integrand_mut(process_id, integrand_name)?;
        let expected_dimension = integrand.expected_x_space_dimension(&self.discrete_dim)?;
        if self.point.len() != expected_dimension {
            return Err(eyre!(
                "Expected {} x-space coordinates for this integrand selection, got {}.",
                expected_dimension,
                self.point.len()
            ));
        }
        Ok(())
    }

    /// Evaluate all points of a raw binary file on several threads and write one record per point.
    ///
    /// Input: little-endian `u64` header `[rows, coordinates, discrete, momentum_space]`, then
    /// `rows * coordinates` `f64`, then `rows * discrete` `u64`. Output: `f64` records
    /// `[re, im, jacobian, precision, total_s, evaluator_s, parameterization_s, events]`
    /// followed by `[re, im, bare_re, local_re, local_local_re, integrated_integrated_re]` for each of
    /// `GL_BATCH_CUTS` cut ids. `GL_BATCH_KINDS` maps component ids to 3 (local), 4 (local x local),
    /// 5 (integrated x integrated) or 9 (imaginary parts only, not recorded). With `GL_BATCH_PDG` the last four
    /// numbers of a cut are the momentum `E, px, py, pz` of the first outgoing particle with this PDG number.
    /// `GL_BATCH_EVENTS=file` also writes the events of all points: lines of JSON with the number of the point, the
    /// particles and weights of its cuts, and the momenta and weights, see `replay::observables::Events`.
    /// Integrals from recorded evaluations (`GL55_PRODUCE=job.json`), see `replay::production`.
    fn run_production(
        &self,
        state: &mut State,
        process_id: usize,
        integrand_name: &str,
        job: PathBuf,
    ) -> Result<(Option<f64>, Complex<f64>)> {
        use crate::commands::evaluate_samples::with_warmed_integrand;
        use gammalooprs::integrands::process::{ProcessIntegrand, replay::{observables::Events, production}};
        let threads: usize = std::env::var("GL_BATCH_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
        let job: production::Job = serde_json::from_slice(&fs::read(&job)?)?;
        let name = integrand_name.to_string();
        let events = job.needs_events();
        let evaluate = |worker: &mut ProcessIntegrand, model: &gammalooprs::model::Model, points: &[f64], arb: bool| -> Result<Vec<(f64, Events)>> {
            let rows = points.len() / 12;
            let view = Array2::from_shape_vec((rows, 12), points.to_vec())?;
            let choice = Array2::<usize>::zeros((rows, 0));
            let result = EvaluateSamples {
                process_id: Some(process_id),
                integrand_name: Some(name.clone()),
                use_arb_prec: arb,
                minimal_output: false,
                return_generated_events: Some(events),
                momentum_space: true,
                points: view.view(),
                integrator_weights: None,
                discrete_dims: Some(choice.view()),
                graph_names: None,
                orientations: None,
            }
            .run_warmed(worker, model)?;
            let numbers = |s: &gammalooprs::integrands::evaluation::EvaluationResultOutput| {
                (s.integrand_result.re.0, Events::of_groups(&s.event_groups))
            };
            Ok(result.samples.iter().map(|s| numbers(&s.evaluation)).collect())
        };
        // All points at once, one by one if one of them fails.
        let standard = |worker: &mut ProcessIntegrand, model: &gammalooprs::model::Model, points: &[f64], arb: bool| -> Vec<(f64, Events)> {
            evaluate(worker, model, points, arb).unwrap_or_else(|_| {
                let single = |k| evaluate(worker, model, k, arb).map_or((f64::NAN, Events::default()), |mut v| v.swap_remove(0));
                points.chunks_exact(12).map(single).collect()
            })
        };
        let result = with_warmed_integrand(state, process_id, integrand_name, Some(events), |integrand, model| {
            production::produce(integrand, model, &job, threads, &standard)
        })?;
        fs::write(&job.output, serde_json::to_string(&result)?)?;
        Ok((None, Complex::new(0.0, 0.0)))
    }

    fn run_batch(
        &self,
        state: &mut State,
        process_id: usize,
        integrand_name: &str,
        input: PathBuf,
    ) -> Result<(Option<f64>, Complex<f64>)> {
        use crate::commands::evaluate_samples::with_warmed_integrand;
        use gammalooprs::observables::AdditionalWeightKey;
        let output = std::env::var_os("GL_BATCH_OUT").ok_or_else(|| eyre!("GL_BATCH_OUT is not set"))?;
        let threads: usize = std::env::var("GL_BATCH_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
        let n_cuts: usize = std::env::var("GL_BATCH_CUTS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
        let raw = fs::read(&input)?;
        let word = |i: usize| -> [u8; 8] { raw[8 * i..8 * i + 8].try_into().unwrap() };
        let header: Vec<usize> = (0..4).map(|i| u64::from_le_bytes(word(i)) as usize).collect();
        let (rows, dims, discrete, momentum) = (header[0], header[1], header[2], header[3] != 0);
        let points: Vec<f64> = (0..rows * dims).map(|i| f64::from_le_bytes(word(4 + i))).collect();
        let selections: Vec<usize> =
            (0..rows * discrete).map(|i| u64::from_le_bytes(word(4 + rows * dims + i)) as usize).collect();
        // Optional `rows` more `f64` in a second file: the integrator weight of every point.
        let weights: Option<Vec<f64>> = match std::env::var_os("GL_BATCH_WGT") {
            Some(path) => {
                let raw = fs::read(path)?;
                Some(raw.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect())
            }
            None => None,
        };
        let width = 8 + 6 * n_cuts;
        let particle: Option<isize> = std::env::var("GL_BATCH_PDG").ok().and_then(|v| v.parse().ok());
        let kinds: Vec<usize> = std::env::var("GL_BATCH_KINDS")
            .map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect())
            .unwrap_or_default();
        if let Some(n) = std::env::var("GL55_TAPE_STAT").ok().and_then(|v| v.parse::<usize>().ok()) {
            use gammalooprs::integrands::process::replay;
            with_warmed_integrand(state, process_id, integrand_name, Some(false), |integrand, model| {
                let mut worker = gammalooprs::integrands::process::evaluators::evaluation_copy(integrand);
                let mut seen = std::collections::BTreeMap::<Vec<u32>, usize>::new();
                for row in 0..n.min(rows) {
                    let input = gammalooprs::integrands::process::MomentumSpaceEvaluationInput::plain(&points[row * dims..(row + 1) * dims]);
                    let started = std::time::Instant::now();
                    match replay::record(&mut worker, model, &input) {
                        Ok(tape) => {
                            *seen.entry(tape.signature.clone()).or_default() += 1;
                            println!("TAPE {row} {:.1} ms, signature {} of {}: {}", 1e3 * started.elapsed().as_secs_f64(), seen[&tape.signature], seen.len(), tape.statistics());
                            if row == 0 { println!("{}", tape.comparisons()); }
                            if std::env::var("GL55_TAPE_TRACE").is_ok_and(|v| v == "1") { println!("{}", tape.start_points()); }
                        }
                        Err(error) => println!("TAPE {row} failed: {error:#}"),
                    }
                }
                Ok(())
            })?;
        }
        // 1: also with recorded evaluations, 2: only with them
        let replay_mode = std::env::var("GL55_REPLAY").unwrap_or_default();
        if replay_mode == "1" || replay_mode == "2" {
            use gammalooprs::integrands::process::replay;
            let library = replay::Library::default();
            let next = std::sync::atomic::AtomicUsize::new(0);
            let values = std::sync::Mutex::new((vec![f64::NAN; rows], vec![replay::Counters::default(); 0]));
            let started = std::time::Instant::now();
            with_warmed_integrand(state, process_id, integrand_name, Some(false), |integrand, model| {
                std::thread::scope(|scope| {
                    for _ in 0..threads {
                        let mut worker = gammalooprs::integrands::process::evaluators::evaluation_copy(integrand);
                        let (points, next, values, library) = (&points, &next, &values, &library);
                        scope.spawn(move || {
                            let mut machine = replay::ReplayMachine::default();
                            let mut counters = replay::Counters::default();
                            let chunk = 256;
                            loop {
                                let start = next.fetch_add(chunk, std::sync::atomic::Ordering::Relaxed);
                                if start >= rows {
                                    break;
                                }
                                let end = (start + chunk).min(rows);
                                let batch: Vec<&[f64]> = (start..end).map(|r| &points[r * dims..(r + 1) * dims]).collect();
                                match replay::evaluate(&mut worker, model, library, &mut machine, &batch, &mut counters) {
                                    Ok(out) => values.lock().unwrap().0[start..end].copy_from_slice(&out),
                                    Err(error) => println!("REPLAY failed: {error:#}"),
                                }
                            }
                            values.lock().unwrap().1.push(counters);
                        });
                    }
                });
                Ok(())
            })?;
            let (values, counters) = values.into_inner().unwrap();
            let sum = |f: fn(&replay::Counters) -> f64| counters.iter().map(f).sum::<f64>();
            println!(
                "REPLAY {} points: {} replayed in {} blocks, {} refused, {} recordings; per point: geometry {:.3} ms, replay {:.3} ms (programs {:.3} ms); wall {:.1} s; {}",
                rows,
                sum(|c| c.replayed as f64),
                sum(|c| c.blocks as f64),
                sum(|c| c.refused as f64),
                sum(|c| c.recorded as f64),
                1e3 * sum(|c| c.geometry.as_secs_f64()) / rows as f64,
                1e3 * sum(|c| c.replay.as_secs_f64()) / rows as f64,
                1e3 * sum(|c| c.programs.as_secs_f64()) / rows as f64,
                started.elapsed().as_secs_f64(),
                library.describe(),
            );
            for counter in &counters[..1] {
                for (origin, n) in &counter.failed {
                    println!("REFUSED {n} comparisons in {origin}");
                }
            }
            let mut file = output.clone();
            file.push(".replay");
            fs::write(file, values.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>())?;
            if replay_mode == "2" {
                fs::write(&output, vec![0_u8; 8 * rows * width])?;
                return Ok((None, Complex::new(0.0, 0.0)));
            }
        }
        let next = std::sync::atomic::AtomicUsize::new(0);
        let chunk = (rows / (4 * threads.max(1))).clamp(1, 512);
        let results = std::sync::Mutex::new(vec![0.0f64; rows * width]);
        let event_file = std::env::var_os("GL_BATCH_EVENTS").map(fs::File::create).transpose()?;
        let event_file = event_file.map(std::io::BufWriter::new).map(std::sync::Mutex::new);
        let events = n_cuts > 0 || event_file.is_some();
        let name = integrand_name.to_string();
        let use_arb_prec = self.use_arb_prec;
        with_warmed_integrand(state, process_id, integrand_name, Some(events), |integrand, model| {
            std::thread::scope(|scope| -> Result<()> {
                let mut handles = Vec::new();
                for _ in 0..threads {
                    let mut worker = gammalooprs::integrands::process::evaluators::evaluation_copy(integrand);
                    let (points, selections, next, results, name, kinds) = (&points, &selections, &next, &results, &name, &kinds);
                    let event_file = event_file.as_ref();
                    let weights = weights.as_deref();
                    handles.push(scope.spawn(move || -> Result<()> {
                        loop {
                            let start = next.fetch_add(chunk, std::sync::atomic::Ordering::Relaxed);
                            if start >= rows {
                                return Ok(());
                            }
                            let end = (start + chunk).min(rows);
                            let mut local = vec![0.0f64; (end - start) * width];
                            let mut lines = String::new();
                            // Whole chunk at once (block evaluation); single rows only if one of them fails.
                            let evaluate = |worker: &mut _, from: usize, to: usize| -> Result<_> {
                                let view = Array2::from_shape_vec((to - from, dims), points[from * dims..to * dims].to_vec())?;
                                let choice = Array2::from_shape_vec((to - from, discrete), selections[from * discrete..to * discrete].to_vec())?;
                                EvaluateSamples {
                                    process_id: Some(process_id),
                                    integrand_name: Some(name.clone()),
                                    use_arb_prec,
                                    minimal_output: false,
                                    return_generated_events: Some(events),
                                    momentum_space: momentum,
                                    points: view.view(),
                                    integrator_weights: weights.map(|w| ndarray::ArrayView1::from(&w[from..to])),
                                    discrete_dims: Some(choice.view()),
                                    graph_names: None,
                                    orientations: None,
                                }
                                .run_warmed(worker, model)
                            };
                            let whole = evaluate(&mut worker, start, end).ok();
                            for row in start..end {
                                let record = &mut local[(row - start) * width..(row - start + 1) * width];
                                let single;
                                let sample = match &whole {
                                    Some(batch) => &batch.samples[row - start],
                                    None => match evaluate(&mut worker, row, row + 1) {
                                        Ok(batch) => {
                                            single = batch;
                                            &single.samples[0]
                                        }
                                        Err(_) => {
                                            record[0] = f64::NAN;
                                            record[3] = -1.0;
                                            continue;
                                        }
                                    },
                                };
                                let evaluation = &sample.evaluation;
                                record[0] = evaluation.integrand_result.re.0;
                                record[1] = evaluation.integrand_result.im.0;
                                record[2] = evaluation.parameterization_jacobian.map_or(1.0, |jac| jac.0);
                                if let Some(meta) = &evaluation.evaluation_metadata {
                                    record[3] = meta.stability_results.len() as f64;
                                    record[4] = meta.total_timing.as_secs_f64();
                                    record[5] = meta.evaluator_evaluation_time.as_secs_f64();
                                    record[6] = meta.parameterization_time.as_secs_f64();
                                }
                                if event_file.is_some() {
                                    let events = gammalooprs::integrands::process::replay::observables::Events::of_groups(&evaluation.event_groups);
                                    lines += &format!("[{row},{}]\n", events.to_json());
                                }
                                let mut count = 0.0;
                                for group in evaluation.event_groups.iter() {
                                    for event in group.iter() {
                                        count += 1.0;
                                        let cut = event.cut_info.cut_id;
                                        if cut < n_cuts {
                                            let base = 8 + 6 * cut;
                                            record[base] += event.weight.re.0;
                                            record[base + 1] += event.weight.im.0;
                                            if let Some(pdg) = particle {
                                                let outgoing = event.cut_info.particle_pdgs.1.iter();
                                                if let Some(i) = outgoing.into_iter().position(|x| *x == pdg) {
                                                    let p = &event.kinematic_configuration.1[i];
                                                    let p = [&p.temporal.value, &p.spatial.px, &p.spatial.py, &p.spatial.pz];
                                                    p.into_iter().zip(&mut record[base + 2..base + 6]).for_each(|(x, r)| *r = x.0);
                                                }
                                                continue;
                                            }
                                            // Stored partial weights exclude the common overall factor.
                                            let factor = event
                                                .additional_weights
                                                .weights
                                                .get(&AdditionalWeightKey::FullMultiplicativeFactor)
                                                .map_or(1.0, |value| value.re.0);
                                            let bare = event
                                                .additional_weights
                                                .weights
                                                .get(&AdditionalWeightKey::Original)
                                                .map_or(0.0, |value| value.re.0);
                                            record[base + 2] += factor * bare;
                                            if let Some(info) = &event.additional_weights.threshold_counterterms {
                                                let scale = if info.original.re.0 == 0.0 { 0.0 } else { factor * bare / info.original.re.0 };
                                                for component in &info.components {
                                                    match kinds.get(component.component_id) {
                                                        Some(kind) if (3..6).contains(kind) => {
                                                            record[base + kind] += scale * component.weighted.re.0;
                                                        }
                                                        _ => {}
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                                record[7] = count;
                            }
                            results.lock().unwrap()[start * width..end * width].copy_from_slice(&local);
                            if let Some(file) = event_file {
                                std::io::Write::write_all(&mut *file.lock().unwrap(), lines.as_bytes())?;
                            }
                        }
                    }));
                }
                for handle in handles {
                    handle.join().map_err(|_| eyre!("batch worker panicked"))??;
                }
                Ok(())
            })
        })?;
        let results = results.into_inner().unwrap();
        fs::write(output, results.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>())?;
        info!("batch evaluated {rows} points on {threads} threads");
        Ok((None, Complex::new(0.0, 0.0)))
    }

    pub fn run(&self, state: &mut State) -> Result<(Option<f64>, Complex<f64>)> {
        let (process_id, integrand_name) =
            state.find_integrand_ref(self.process.as_ref(), self.integrand_name.as_ref())?;
        if let Some(job) = std::env::var_os("GL55_PRODUCE") {
            return self.run_production(state, process_id, &integrand_name, job.into());
        }
        if let Some(input) = std::env::var_os("GL_BATCH_IN") {
            return self.run_batch(state, process_id, &integrand_name, input.into());
        }
        self.validate_selector_mode()?;
        if !self.momentum_space {
            self.validate_x_space_point(state, process_id, &integrand_name)?;
        }
        let graph_name = self.resolve_graph_name(state, process_id, &integrand_name)?;
        let show_detailed_output = state
            .process_list
            .get_integrand_mut(process_id, &integrand_name)?
            .get_settings()
            .general
            .generate_events;
        let points = Array2::from_shape_vec((1, self.point.len()), self.point.clone())?;
        let discrete_dims =
            Array2::from_shape_vec((1, self.discrete_dim.len()), self.discrete_dim.clone())?;
        let result = evaluate_sample(
            state,
            &EvaluateSamples {
                process_id: Some(process_id),
                integrand_name: Some(integrand_name.clone()),
                use_arb_prec: self.use_arb_prec,
                minimal_output: !show_detailed_output,
                return_generated_events: None,
                momentum_space: self.momentum_space,
                points: points.view(),
                integrator_weights: None,
                discrete_dims: Some(discrete_dims.view()),
                graph_names: graph_name.map(|name| vec![Some(name)]),
                orientations: self
                    .orientation_id
                    .map(|orientation| vec![Some(orientation)]),
            },
        )?;
        self.write_json_output(&result.sample)?;
        let evaluation = &result.sample.evaluation;

        let raw_result = evaluation.integrand_result;
        let jacobian = evaluation.parameterization_jacobian.map(|jac| jac.0);
        let displayed_result = if self.momentum_space {
            raw_result
        } else {
            let jacobian = jacobian.ok_or_else(|| {
                eyre!("x-space inspect requires a parameterization jacobian, but none was returned")
            })?;
            raw_result.map(|entry| entry * F(jacobian))
        };

        let point_label = if self.momentum_space {
            "Input point in momentum space"
        } else {
            "Input point in unit hypercube xs"
        };
        info!(
            "\n{}:\n\n{}\n\nThe evaluation of integrand '{}' is:\n\n{}\n",
            point_label,
            format!(
                "( {} )",
                self.point
                    .iter()
                    .map(|x| format!("{x:.16}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            )
            .blue(),
            integrand_name.green(),
            format!(
                "( {:+.16e}, {:+.16e} i)",
                displayed_result.re, displayed_result.im
            )
            .blue(),
        );

        if let Some(jacobian) = jacobian {
            info!(
                "Parameterization jacobian for this point: {:+.16e}",
                jacobian
            );
        }
        if show_detailed_output {
            info!("\n{}", result);
        }

        Ok((jacobian, displayed_result.map(|entry| entry.0)))
    }

    fn write_json_output<T: Serialize>(&self, value: &T) -> Result<()> {
        let Some(path) = self.json_output.as_deref() else {
            return Ok(());
        };
        let path = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir()?.join(path)
        };
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent)
                .with_context(|| format!("Could not create {}", parent.display()))?;
        }
        fs::write(&path, serde_json::to_vec_pretty(value)?)
            .with_context(|| format!("Could not write inspect JSON output {}", path.display()))?;
        info!(
            "Wrote inspect JSON output to {}",
            path.display().to_string().green()
        );
        Ok(())
    }
}
