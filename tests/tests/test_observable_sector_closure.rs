//! Integrated NLO closure of sharp observables under observable-sectored threshold subtraction.
//!
//! `e+ e- -> Z -> t t~` at NLO in QCD has large, independently known inclusive and
//! forward-backward rates. Every configuration below evaluates the same frozen draws, so that
//! the counterterms are isolated by draw-by-draw differences to the unsubtracted inclusive rate.
//!
//! GammaLoop implements no `gamma_5` prescription for integrated UV counterterms and rejects
//! them for the axial `Z` vertex. The integrands are therefore the locally UV-subtracted ones,
//! whose difference to the on-shell-mass result is known analytically; see
//! [`LeftHandedBeams::local_uv_remainder`].

use std::fmt::{Display, Formatter, Result as FmtResult};
use std::path::Path;
use std::time::Instant;

use color_eyre::Result;
use color_eyre::eyre::{ensure, eyre};
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{
    CLIState, SERIAL_TEST_LOCK, clean_test, get_example_cli, get_tests_workspace_path,
};
use gammalooprs::integrands::HasIntegrand;
use gammalooprs::integrands::evaluation::StabilityStatus;
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::model::{Model, ModelGammaLoopExt};
use gammalooprs::observables::{AdditionalWeightKey, Event, EventProcessingRuntime};
use gammalooprs::settings::RuntimeSettings;
use gammalooprs::settings::runtime::{DEFAULT_OBSERVABLE_SECTOR_BOUNDARY_GUARD, Precision};
use gammalooprs::utils::F;
use itertools::Itertools;
use massive_quark_nlo::{AngularDistribution, LeftHandedBeams};
use rayon::prelude::{IndexedParallelIterator, IntoParallelRefMutIterator, ParallelIterator};
use spenso::algebra::complex::Complex;
use symbolica::numerical_integration::{ContinuousGrid, MonteCarloRng, Sample};

#[path = "test_observable_sector_closure/massive_quark_nlo.rs"]
mod massive_quark_nlo;

const E_CM: f64 = 600.0;
const TOP_MASS: f64 = 173.0;
const UV_MASS: f64 = TOP_MASS;
const SHARP_GUARD: [f64; 2] = [0.0, 0.0];
const WIDE_GUARD: [f64; 2] = [0.02, 0.08];
const DRAWS: usize = 40_000;
/// The leading draws that also serve the finer partitions.
const DIFFERENTIAL_DRAWS: usize = 24_000;
const BOOSTED_DRAWS: usize = 48_000;
const TRAINING_ITERATIONS: usize = 4;
const TRAINING_DRAWS: usize = 12_000;
/// Two orders of magnitude above the mean rate in picobarn.
const MAX_TRAINING_WEIGHT: f64 = 5.0;
const SEED: u64 = 1;
/// Statistical agreement, in standard errors.
const MAX_SIGMA: f64 = 3.0;

/// The beam energies of `e+` along `+z` and `e-` along `-z`.
#[derive(Clone, Copy, Debug)]
enum Beams {
    CenterOfMass,
    /// Unequal beams of the same invariant mass, `2 sqrt(200 * 450) GeV = 600 GeV`.
    Boosted,
}

impl Beams {
    fn energies(self) -> [f64; 2] {
        match self {
            Self::CenterOfMass => [E_CM / 2.0; 2],
            Self::Boosted => [200.0, 450.0],
        }
    }

    fn settings(self) -> String {
        let [positron, electron] = self.energies();
        format!(
            r#"
[kinematics]
e_cm = {E_CM:?}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
momenta = [[{positron:?}, 0.0, 0.0, {positron:?}], [{electron:?}, 0.0, 0.0, -{electron:?}]]
helicities = [1, -1]
"#
        )
    }
}

/// How the threshold poles of the cuts are treated.
#[derive(Clone, Copy, Debug)]
enum Subtraction {
    /// No threshold counterterm: only the inclusive rate converges.
    Bare { uv_mass: f64 },
    Sectors {
        boundary_guard: [f64; 2],
        multichannel_scale: Option<f64>,
    },
}

impl Subtraction {
    const BARE: Self = Self::Bare { uv_mass: UV_MASS };
    const GUARDED: Self = Self::sectors(DEFAULT_OBSERVABLE_SECTOR_BOUNDARY_GUARD);
    const SHARP: Self = Self::sectors(SHARP_GUARD);

    const fn sectors(boundary_guard: [f64; 2]) -> Self {
        Self::Sectors {
            boundary_guard,
            multichannel_scale: None,
        }
    }

    fn uv_mass(self) -> f64 {
        match self {
            Self::Bare { uv_mass } => uv_mass,
            Self::Sectors { .. } => UV_MASS,
        }
    }

    /// The `[subtraction]` settings with sectors in the common refinement of `partition`.
    ///
    /// The projected counterterms carry the Jacobian `(r_star / r)^2` of their threshold radius.
    /// It is unbounded at the subtraction centre, where its square is not integrable. Restricting
    /// them to `|r - r_star| < r_star / 2` bounds it and keeps their principal value.
    fn settings(self, partition: &[Histogram]) -> String {
        match self {
            Self::Bare { .. } => {
                "[subtraction]\ndisable_threshold_subtraction = true\n".to_string()
            }
            Self::Sectors {
                boundary_guard,
                multichannel_scale,
            } => {
                let partition = partition
                    .iter()
                    .map(|histogram| histogram.name())
                    .collect_vec();
                let scale = multichannel_scale
                    .map(|scale| format!("multichannel_scale = {scale:?}\n"))
                    .unwrap_or_default();
                format!(
                    r#"
[subtraction.local_ct_settings.uv_localisation]
dynamic_width = true
sliver_width = 0.5
smooth_sliver = true

[subtraction.observable_sectors]
enabled = true
partition_observables = {partition:?}
boundary_guard = {boundary_guard:?}
{scale}"#
                )
            }
        }
    }
}

/// A partition observable of the top quark.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Histogram {
    /// Backward and forward hemispheres about the electron.
    TopCos,
    TopCos4Bin,
    /// `[0, 125]` and `[125, 250] GeV`, which cover the kinematic limit of `245 GeV`.
    TopPt,
}

impl Histogram {
    fn name(self) -> &'static str {
        match self {
            Self::TopCos => "top_cos",
            Self::TopCos4Bin => "top_cos_4bin",
            Self::TopPt => "top_pt",
        }
    }

    fn bins(self) -> usize {
        match self {
            Self::TopCos | Self::TopPt => 2,
            Self::TopCos4Bin => 4,
        }
    }

    fn settings(self) -> String {
        let name = self.name();
        let bins = self.bins();
        let (quantity, minimum, maximum) = match self {
            Self::TopCos | Self::TopCos4Bin => {
                ("quantity = \"CosTheta\"\nbeam_pdg = 11", -1.0, 1.0)
            }
            Self::TopPt => ("quantity = \"PT\"", 0.0, 250.0),
        };
        format!(
            r#"
[quantities.{name}]
type = "particle"
pdgs = [6]
{quantity}

[observables.{name}]
quantity = "{name}"
x_min = {minimum:?}
x_max = {maximum:?}
n_bins = {bins}
include_upper_edge = true
"#
        )
    }
}

fn runtime_settings(
    beams: Beams,
    subtraction: Subtraction,
    histograms: &[Histogram],
) -> Result<RuntimeSettings> {
    let uv_mass = subtraction.uv_mass();
    Ok(toml::from_str(&format!(
        r#"
{kinematics}
[general]
evaluator_method = "SingleParametric"
mu_r = {E_CM:?}
m_uv = {uv_mass:?}
integral_unit = "picobarn"
generate_events = true
store_additional_weights_in_event = true

[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"

[[stability.rotation_axis]]
type = "z"

[[stability.levels]]
precision = "Double"
required_precision_for_re = 1.0e-8
required_precision_for_im = 1.0e-8
escalate_for_large_weight_threshold = -1.0

[[stability.levels]]
precision = "Quad"
required_precision_for_re = 1.0e-8
required_precision_for_im = 1.0e-8
escalate_for_large_weight_threshold = -1.0
{subtraction}
{histograms}"#,
        kinematics = beams.settings(),
        subtraction = subtraction.settings(histograms),
        histograms = histograms
            .iter()
            .map(|histogram| histogram.settings())
            .join(""),
    ))?)
}

/// One frozen draw, including its sampling weight.
#[derive(Clone, Debug)]
struct Draw {
    /// The real part of the integrand.
    value: f64,
    /// The bins of every requested histogram, accumulated at the accepted precision.
    bins: Vec<Vec<f64>>,
    /// The smallest distance of an event to a sharp bin boundary, in bin widths.
    margin: f64,
}

impl Draw {
    fn backward(&self) -> f64 {
        self.bins[0][..self.bins[0].len() / 2].iter().sum()
    }

    fn forward(&self) -> f64 {
        self.bins[0][self.bins[0].len() / 2..].iter().sum()
    }

    fn inclusive(&self) -> f64 {
        self.bins[0].iter().sum()
    }

    fn odd(&self) -> f64 {
        self.forward() - self.backward()
    }
}

/// A sample mean and its standard error.
#[derive(Clone, Copy, Debug)]
struct Estimate {
    mean: f64,
    error: f64,
}

impl Estimate {
    fn of(values: impl IntoIterator<Item = f64>) -> Self {
        let values = values.into_iter().collect_vec();
        let count = values.len() as f64;
        let mean = values.iter().sum::<f64>() / count;
        let squares = values
            .iter()
            .map(|value| (value - mean).powi(2))
            .sum::<f64>();
        Self {
            mean,
            error: (squares / (count * (count - 1.0))).sqrt(),
        }
    }

    fn z_score(self, expected: f64) -> f64 {
        (self.mean - expected) / self.error
    }

    /// Report the comparison and assert agreement within [`MAX_SIGMA`].
    fn assert_agrees(self, label: impl Display, expected: f64) {
        let z = self.z_score(expected);
        println!("CLOSURE {label}: {self}, expected {expected:.5e}, z = {z:+.2}");
        assert!(
            z.abs() < MAX_SIGMA,
            "{label}: {self} differs from {expected:e} by {z:+.2} standard errors",
        );
    }
}

impl Display for Estimate {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{:.5e} +- {:.1e}", self.mean, self.error)
    }
}

/// The draw-by-draw difference of an observable of two configurations.
fn correlated_difference(
    left: &[Draw],
    right: &[Draw],
    left_value: impl Fn(&Draw) -> f64,
    right_value: impl Fn(&Draw) -> f64,
) -> Estimate {
    assert_eq!(left.len(), right.len());
    Estimate::of(
        left.iter()
            .zip(right)
            .map(|(left, right)| left_value(left) - right_value(right)),
    )
}

/// The Hill estimator of the tail index of `|values|` on their largest 1%.
///
/// An unsubtracted threshold pole has index one. The rarer draws beyond this range have an index
/// near 3/2 for sharp bins, with or without the boundary guard: the counterterms of two cuts that
/// differ by a soft gluon grow as its inverse square, and a boundary between their events keeps
/// them from cancelling.
fn hill_tail_index(values: impl IntoIterator<Item = f64>) -> f64 {
    let magnitudes = values
        .into_iter()
        .map(f64::abs)
        .sorted_by(|left, right| right.total_cmp(left))
        .collect_vec();
    let tail = magnitudes.len() / 100;
    let threshold = magnitudes[tail];
    tail as f64
        / magnitudes[..tail]
            .iter()
            .map(|magnitude| (magnitude / threshold).ln())
            .sum::<f64>()
}

/// A generated integrand, its model, and one copy per evaluation thread.
struct Sampler {
    model: Model,
    workers: Vec<ProcessIntegrand>,
}

impl Sampler {
    fn new(cli: &CLIState, process: &str) -> Result<Self> {
        let process_id = cli
            .state
            .resolve_process_ref(Some(&ProcessRef::Unqualified(process.to_string())))?;
        let model = cli.state.resolve_model_for_integrand(process_id, process)?;
        let integrand = cli
            .state
            .process_list
            .get_integrand(process_id, process)?
            .require_generated()?;
        // Integrands are Send but not Sync, so every thread owns a copy.
        let threads = rayon::current_num_threads().min(128);
        Ok(Self {
            model,
            workers: vec![integrand.clone(); threads],
        })
    }

    fn evaluate(
        &mut self,
        samples: &[Sample<F<f64>>],
        beams: Beams,
        subtraction: Subtraction,
        histograms: &[Histogram],
    ) -> Result<Vec<Draw>> {
        let start = Instant::now();
        let settings = runtime_settings(beams, subtraction, histograms)?;
        let model = &self.model;
        let chunk_size = samples.len().div_ceil(self.workers.len());
        let draws = self
            .workers
            .par_iter_mut()
            .enumerate()
            .map(|(index, integrand)| {
                *integrand.get_mut_settings() = settings.clone();
                integrand.warm_up(model)?;
                let mut observables = integrand.new_observable_accumulator()?;
                samples
                    .chunks(chunk_size)
                    .nth(index)
                    .unwrap_or_default()
                    .iter()
                    .map(|sample| {
                        evaluate_draw(integrand, model, &mut observables, histograms, sample)
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?
            .concat();
        ensure!(
            draws.len() == samples.len(),
            "every frozen draw is evaluated once"
        );
        println!(
            "EVALUATED {} draws of {beams:?} {subtraction:?} {histograms:?} in {:.1?}",
            draws.len(),
            start.elapsed(),
        );
        Ok(draws)
    }

    /// Adapt a grid to the hemispheres under `subtraction` and freeze `draws` points of it.
    fn frozen_samples(
        &mut self,
        dimensions: usize,
        draws: usize,
        beams: Beams,
        subtraction: Subtraction,
    ) -> Result<Vec<Sample<F<f64>>>> {
        let mut grid = ContinuousGrid::<F<f64>>::new(dimensions, 24, 200, None, false)
            .map_err(|error| eyre!(error))?;
        for iteration in 1..=TRAINING_ITERATIONS {
            let samples = draw_samples(&mut grid, iteration, TRAINING_DRAWS);
            let draws = self.evaluate(&samples, beams, subtraction, &[Histogram::TopCos])?;
            for (sample, draw) in samples.iter().zip(draws) {
                // A cap keeps single rare draws from starving the neighbouring bins of points.
                let magnitude =
                    (draw.forward().abs() + draw.backward().abs()).min(MAX_TRAINING_WEIGHT);
                grid.add_training_sample(sample, F(magnitude / sample.get_weight().0))
                    .map_err(|error| eyre!(error))?;
            }
            grid.update(F(1.0));
        }
        Ok(draw_samples(&mut grid, 0, draws))
    }
}

fn draw_samples(
    grid: &mut ContinuousGrid<F<f64>>,
    stream: usize,
    count: usize,
) -> Vec<Sample<F<f64>>> {
    let mut rng = MonteCarloRng::new(SEED, stream);
    (0..count)
        .map(|_| {
            let mut sample = Sample::new();
            grid.sample(&mut rng, &mut sample);
            sample
        })
        .collect()
}

/// The magnitude of the original residue and of its counterterms, which cancel near a threshold.
fn rounding_scale(event: &Event) -> f64 {
    let (factors, terms): (Vec<_>, Vec<_>) = event
        .additional_weights
        .weights
        .iter()
        .partition(|(key, _)| **key == AdditionalWeightKey::FullMultiplicativeFactor);
    let magnitude = |weights: Vec<(&AdditionalWeightKey, &Complex<F<f64>>)>| {
        weights
            .iter()
            .map(|(_, weight)| weight.re.0.abs())
            .sum::<f64>()
    };
    magnitude(factors) * magnitude(terms)
}

/// Evaluate one draw, checking that it is finite and that every histogram sums to it.
fn evaluate_draw(
    integrand: &mut ProcessIntegrand,
    model: &Model,
    observables: &mut EventProcessingRuntime,
    histograms: &[Histogram],
    sample: &Sample<F<f64>>,
) -> Result<Draw> {
    let weight = sample.get_weight();
    let result = integrand.evaluate_sample(sample, model, weight, 1, false, Complex::new_zero())?;
    let last_stability = result.evaluation_metadata.stability_results.last();
    ensure!(
        !result.evaluation_metadata.is_nan
            && result.integrand_result.re.0.is_finite()
            && !matches!(
                last_stability.map(|entry| &entry.status),
                Some(StabilityStatus::Unstable(_))
            ),
        "nonfinite or unstable draw {sample:?}",
    );
    let accepted_precision = last_stability.map(|entry| entry.precision);

    let names = histograms
        .iter()
        .map(|histogram| histogram.name())
        .collect_vec();
    let mut scale = 0.0;
    let mut margin = f64::INFINITY;
    for event in result.event_groups.iter().flat_map(|group| group.iter()) {
        scale += rounding_scale(event) * weight.0.abs();
        let observable_event = event.to_observable_event()?;
        let partition = observables
            .event_classifier(&observable_event)
            .classify_partition_with_margin(&names)?;
        ensure!(
            !partition.has_nonfinite_coordinate,
            "nonfinite event of {sample:?}"
        );
        for distance in partition.boundary_distances {
            margin = margin.min(distance.0);
        }
    }

    let sample_bins = result.prepare_observable_sample(observables, &weight)?;
    let sorted_names = observables
        .definition()
        .histograms()
        .map(|(name, _)| name.to_string())
        .collect_vec();
    let bins = histograms
        .iter()
        .map(|histogram| {
            let mut bins = vec![0.0; histogram.bins()];
            for filled in sample_bins
                .histograms()
                .iter()
                .filter(|filled| sorted_names[filled.observable_index] == histogram.name())
                .flat_map(|filled| &filled.bins)
            {
                *bins.get_mut(filled.index).ok_or_else(|| {
                    eyre!("an event lies outside of the {} range", histogram.name())
                })? = filled.weight;
            }
            Ok(bins)
        })
        .collect::<Result<Vec<_>>>()?;

    let draw = Draw {
        value: result.integrand_result.re.0 * weight.0,
        bins,
        margin,
    };
    // Weights of the far LU tail are subnormal before normalization and have no relative precision.
    // On Quad/Arb draws, cancellation happens natively before rounding each bin to f64, so the
    // parity tolerance must scale with the cancelled bin magnitudes rather than the uncancelled
    // event-weight sum.
    let floor = f64::MIN_POSITIVE / f64::EPSILON.powi(2);
    let native_high_precision =
        matches!(accepted_precision, Some(Precision::Quad | Precision::Arb));
    for bins in &draw.bins {
        let sum = bins.iter().sum::<f64>();
        let tolerance = if native_high_precision {
            let bin_scale = bins.iter().map(|bin| bin.abs()).sum::<f64>();
            1.0e-12 * (bin_scale + 1.0e-18 * scale + floor)
        } else {
            1.0e-12 * (scale + floor)
        };
        ensure!(
            sum.is_finite() && (draw.value - sum).abs() <= tolerance,
            "the bins of {sample:?} add up to {sum:e} instead of {:e} (tol {tolerance:e})",
            draw.value,
        );
    }
    Ok(draw)
}

/// The generated LO and NLO cross sections.
struct Fixture {
    lo: Sampler,
    nlo: Sampler,
    theory: LeftHandedBeams,
}

impl Fixture {
    fn generate(root: &Path) -> Result<Self> {
        let start = Instant::now();
        let mut cli = get_example_cli(
            "epem_a_ddx/NLO/epem_a_ddx_NLO.toml",
            &[],
            Some(root.join("state")),
            None,
            true,
        )?;
        // Generation fixes the polarization of the beams. Left-handed electrons make the
        // asymmetry of a pure Z large.
        cli.default_runtime_settings.kinematics =
            runtime_settings(Beams::CenterOfMass, Subtraction::BARE, &[])?.kinematics;
        let generation = &mut cli.cli_settings.global.generation;
        // Cuts separated into different sectors no longer cancel each other's thresholds, so
        // cut-coinciding thresholds must be generated; E-surface checks are disabled at generation
        // because the boosted runtime kinematics differ from the CM generation frame.
        generation
            .threshold_subtraction
            .skip_thresholds_that_are_cuts = false;
        generation
            .threshold_subtraction
            .check_esurface_at_generation = false;
        generation.uv.generate_integrated = false;

        cli.run_command("import model sm-default.json")?;
        cli.run_command("run set_model_parameters")?;
        cli.run_command("set model WZ=0.0")?;
        // The LU rescaling acts on these loop momenta. For boosted beams, it must start inside every
        // cut surface and keep soft gluons (edge 8) soft, where the sampling channels expect them: the
        // gluon is a basis edge of the self-energy graphs and the difference of the two basis tops
        // of the vertex graph.
        for (process, orders, bases) in [
            ("lo", "QCD^2==0 QED^2==4 [{{1}} QCD=0]", ""),
            (
                "nlo",
                "QCD^2==2 QED^2==4 [{{2}} QCD=1]",
                "--loop-momentum-bases GL0=2,8 GL1=2,8 GL2=2,5",
            ),
        ] {
            cli.run_command(&format!(
                r#"generate xs e+ e- > t t~ | e+ e- t t~ g ghG ghG~ Z {orders}
                    --numerator-grouping group_identical_graphs_up_to_scalar_rescaling
                    -p {process} -i {process} --only-diagrams
                    --filter-selfenergies true --filter-snails true --filter-tadpoles true
                    --n-cut-blobs 1 1 --n-cut-spectators 0 0 {bases}"#,
            ))?;
            cli.run_command(&format!("generate existing -p {process} -i {process}"))?;
        }

        let lo = Sampler::new(&cli, "lo")?;
        let parameter = |name: &str| {
            lo.model
                .get_parameter(name)
                .value
                .map(|value| value.re)
                .ok_or_else(|| eyre!("the model parameter {name} has no value"))
        };
        let theory = LeftHandedBeams {
            center_of_mass_energy: E_CM,
            top_mass: parameter("MT")?,
            z_mass: parameter("MZ")?,
            fermi_constant: parameter("Gf")?,
            inverse_alpha_qed: parameter("aEWM1")?,
            alpha_s: parameter("aS")?,
        };
        ensure!(
            theory.top_mass == TOP_MASS && parameter("WT")? == 0.0 && parameter("WZ")? == 0.0,
            "the analytic reference needs a stable top and a zero-width Z",
        );
        let nlo = Sampler::new(&cli, "nlo")?;
        println!(
            "GENERATED the LO and NLO integrands in {:.1?}",
            start.elapsed()
        );
        Ok(Self { lo, nlo, theory })
    }
}

/// The angular distributions that the generated integrands must reproduce.
#[derive(Clone, Copy, Debug)]
struct Reference {
    leading_order: AngularDistribution,
    /// The physical correction, for an on-shell top mass.
    on_shell: AngularDistribution,
    local_uv_remainder: AngularDistribution,
}

impl Reference {
    fn new(theory: &LeftHandedBeams) -> Self {
        Self {
            leading_order: theory.leading_order(),
            on_shell: theory.on_shell_correction(),
            local_uv_remainder: theory.local_uv_remainder(UV_MASS),
        }
    }

    /// What the locally UV-subtracted NLO integrand integrates to.
    fn generated(&self) -> AngularDistribution {
        self.on_shell + self.local_uv_remainder
    }
}

/// LO, then sharp hemispheres and their inclusive rate against the analytic NLO results.
fn check_forward_backward_closure(
    fixture: &mut Fixture,
    samples: &[Sample<F<f64>>],
    bare: &[Draw],
    reference: &Reference,
) -> Result<()> {
    const HEMISPHERES: [Histogram; 1] = [Histogram::TopCos];
    let born = reference.leading_order;
    let lo_samples =
        fixture
            .lo
            .frozen_samples(3, 4 * DRAWS, Beams::CenterOfMass, Subtraction::BARE)?;
    let lo = fixture.lo.evaluate(
        &lo_samples,
        Beams::CenterOfMass,
        Subtraction::BARE,
        &HEMISPHERES,
    )?;
    let lo_inclusive = Estimate::of(lo.iter().map(Draw::inclusive));
    let lo_odd = Estimate::of(lo.iter().map(Draw::odd));
    lo_inclusive.assert_agrees("LO D", born.inclusive());
    lo_odd.assert_agrees("LO N", born.forward_minus_backward());

    let generated = reference.generated();
    Estimate::of(bare.iter().map(Draw::inclusive)).assert_agrees("bare D", generated.inclusive());
    // The UV mass only moves the local counterterms. Its logarithm checks their mass shift.
    let shifted_uv_mass = fixture.nlo.evaluate(
        samples,
        Beams::CenterOfMass,
        Subtraction::Bare { uv_mass: E_CM },
        &HEMISPHERES,
    )?;
    correlated_difference(&shifted_uv_mass, bare, Draw::inclusive, Draw::inclusive).assert_agrees(
        "bare D(m_uv = 600 GeV) - D(m_uv = 173 GeV)",
        fixture.theory.local_uv_remainder(E_CM).inclusive()
            - reference.local_uv_remainder.inclusive(),
    );

    let mut evaluate = |subtraction| {
        fixture
            .nlo
            .evaluate(samples, Beams::CenterOfMass, subtraction, &HEMISPHERES)
    };
    let guarded = evaluate(Subtraction::GUARDED)?;
    let sharp = evaluate(Subtraction::SHARP)?;
    for (label, draws) in [("guarded", &guarded), ("sharp", &sharp)] {
        let closure = correlated_difference(draws, bare, Draw::inclusive, Draw::inclusive);
        closure.assert_agrees(format_args!("{label} F + B - bare D"), 0.0);
        assert!(
            closure.error < 0.02 * reference.on_shell.inclusive(),
            "{label}: the closure {closure} does not resolve the NLO correction",
        );

        // Undo the known local-UV remainder to compare physical, on-shell-mass corrections.
        let physical = |values: Estimate, remainder: f64| Estimate {
            mean: values.mean - remainder,
            error: values.error,
        };
        let inclusive = physical(
            Estimate::of(draws.iter().map(Draw::inclusive)),
            reference.local_uv_remainder.inclusive(),
        );
        let odd = physical(
            Estimate::of(draws.iter().map(Draw::odd)),
            reference.local_uv_remainder.forward_minus_backward(),
        );
        let expected = reference.on_shell;
        inclusive.assert_agrees(format_args!("{label} NLO dD"), expected.inclusive());
        odd.assert_agrees(
            format_args!("{label} NLO dN"),
            expected.forward_minus_backward(),
        );

        let total = [(lo_inclusive, inclusive), (lo_odd, odd)].map(|(lo, correction)| Estimate {
            mean: lo.mean + correction.mean,
            error: lo.error.hypot(correction.error),
        });
        let [total_inclusive, total_odd] = total;
        let nlo = born + expected;
        total_inclusive.assert_agrees(format_args!("{label} D_NLO"), nlo.inclusive());
        total_odd.assert_agrees(format_args!("{label} N_NLO"), nlo.forward_minus_backward());

        // Propagate the correlated numerator and denominator of both orders.
        let ratio = total_odd.mean / total_inclusive.mean;
        let projected = |draws: &[Draw]| {
            Estimate::of(
                draws
                    .iter()
                    .map(|draw| draw.odd() - ratio * draw.inclusive()),
            )
            .error
        };
        let asymmetry = Estimate {
            mean: ratio,
            error: projected(&lo).hypot(projected(draws)) / total_inclusive.mean,
        };
        asymmetry.assert_agrees(
            format_args!("{label} A_FB"),
            nlo.forward_minus_backward() / nlo.inclusive(),
        );
        assert!(
            asymmetry.error < 0.02 * asymmetry.mean && total_odd.error < 0.02 * total_odd.mean,
            "{label}: N = {total_odd} and A_FB = {asymmetry} are not resolved",
        );
        assert!(
            total_odd.z_score(born.forward_minus_backward()) > 5.0
                && total_inclusive.z_score(born.inclusive()) > 5.0,
            "{label}: N = {total_odd} and D = {total_inclusive} are not distinguished from LO",
        );
    }
    for (label, value) in [
        ("F", Draw::forward as fn(&Draw) -> f64),
        ("B", Draw::backward),
    ] {
        correlated_difference(&guarded, &sharp, value, value)
            .assert_agrees(format_args!("guarded - sharp {label}"), 0.0);
    }
    Ok(())
}

/// The four-bin `cos theta` histogram, then the common refinement of `cos theta` and `p_T`.
fn check_differential_closure(
    fixture: &mut Fixture,
    samples: &[Sample<F<f64>>],
    bare: &[Draw],
    reference: &Reference,
) -> Result<()> {
    let generated = reference.generated();
    let nlo_scale = reference.on_shell.inclusive();
    let four_bins = fixture.nlo.evaluate(
        samples,
        Beams::CenterOfMass,
        Subtraction::GUARDED,
        &[Histogram::TopCos4Bin],
    )?;
    let four_bin_closure =
        correlated_difference(&four_bins, bare, Draw::inclusive, Draw::inclusive);
    four_bin_closure.assert_agrees("four-bin sum - bare D", 0.0);
    assert!(
        four_bin_closure.error < 0.04 * nlo_scale,
        "four-bin closure {four_bin_closure} is not resolved",
    );
    for bin in 0..4_u32 {
        let lower = f64::from(bin) / 2.0 - 1.0;
        let estimate = Estimate::of(four_bins.iter().map(|draw| draw.bins[0][bin as usize]));
        estimate.assert_agrees(
            format_args!("cos theta in [{lower}, {}]", lower + 0.5),
            generated.bin(lower, lower + 0.5),
        );
        assert!(
            estimate.error < 0.06 * nlo_scale,
            "cos theta bin {bin} estimate {estimate} is not resolved",
        );
    }
    let four_bin_odd = Estimate::of(four_bins.iter().map(Draw::odd));
    four_bin_odd.assert_agrees("four-bin N", generated.forward_minus_backward());
    assert!(
        four_bin_odd.error < 0.1 * nlo_scale,
        "four-bin N {four_bin_odd} is not resolved",
    );

    let mut joint = |subtraction| {
        fixture.nlo.evaluate(
            samples,
            Beams::CenterOfMass,
            subtraction,
            &[Histogram::TopCos, Histogram::TopPt],
        )
    };
    let default = joint(Subtraction::GUARDED)?;
    let wide_guard = joint(Subtraction::sectors(WIDE_GUARD))?;
    let doubled_scale = joint(Subtraction::Sectors {
        boundary_guard: DEFAULT_OBSERVABLE_SECTOR_BOUNDARY_GUARD,
        multichannel_scale: Some(2.0 * E_CM),
    })?;
    for (label, draws) in [
        ("default", &default),
        ("wide guard", &wide_guard),
        ("doubled scale", &doubled_scale),
    ] {
        for (index, histogram) in [Histogram::TopCos, Histogram::TopPt].iter().enumerate() {
            let closure = correlated_difference(
                draws,
                bare,
                |draw| draw.bins[index].iter().sum(),
                Draw::inclusive,
            );
            closure.assert_agrees(
                format_args!("joint {label} {} sum - bare D", histogram.name()),
                0.0,
            );
            assert!(
                closure.error < 0.04 * nlo_scale,
                "joint {label} {} closure {closure} is not resolved",
                histogram.name(),
            );
        }
        let joint_odd = Estimate::of(draws.iter().map(Draw::odd));
        joint_odd.assert_agrees(
            format_args!("joint {label} N"),
            generated.forward_minus_backward(),
        );
        assert!(
            joint_odd.error < 0.1 * nlo_scale,
            "joint {label} N {joint_odd} is not resolved",
        );
    }
    for bin in 0..Histogram::TopPt.bins() {
        let default_bin = Estimate::of(default.iter().map(|draw| draw.bins[1][bin]));
        assert!(
            default_bin.error < 0.06 * nlo_scale
                && default_bin.mean.abs() > 3.0 * default_bin.error,
            "default top_pt bin {bin} estimate {default_bin} is not resolved",
        );
    }
    for (label, draws) in [
        ("wide guard", &wide_guard),
        ("doubled scale", &doubled_scale),
    ] {
        for bin in 0..Histogram::TopPt.bins() {
            let value = |draw: &Draw| draw.bins[1][bin];
            println!(
                "TOP_PT bin {bin}: default {}, {label} {}",
                Estimate::of(default.iter().map(value)),
                Estimate::of(draws.iter().map(value)),
            );
            let diff = correlated_difference(draws, &default, value, value);
            diff.assert_agrees(
                format_args!("joint {label} - default top_pt bin {bin}"),
                0.0,
            );
            assert!(
                diff.error < 0.04 * nlo_scale,
                "joint {label} - default top_pt bin {bin} difference {diff} is not resolved",
            );
        }
    }
    Ok(())
}

/// Boosted beams, where the LU rescaling moves `cos theta` across the sharp boundary.
fn check_boosted_closure(fixture: &mut Fixture, reference: &Reference) -> Result<()> {
    const HEMISPHERES: [Histogram; 1] = [Histogram::TopCos];
    const MARGINS: [f64; 5] = [0.2, 0.1, 0.05, 0.02, 0.01];
    let inclusive = reference.generated().inclusive();
    let samples =
        fixture
            .nlo
            .frozen_samples(6, BOOSTED_DRAWS, Beams::Boosted, Subtraction::GUARDED)?;
    let mut evaluate = |subtraction| {
        fixture
            .nlo
            .evaluate(&samples, Beams::Boosted, subtraction, &HEMISPHERES)
    };
    let bare = evaluate(Subtraction::BARE)?;
    Estimate::of(bare.iter().map(Draw::inclusive)).assert_agrees("boosted bare D", inclusive);
    // Without counterterms, the threshold poles of cuts in different hemispheres do not cancel.
    let unsubtracted = hill_tail_index(bare.iter().map(Draw::forward));
    println!("TAIL boosted bare F: index {unsubtracted:.2}");
    assert!(
        unsubtracted < 2.0,
        "the sharp forward rate needs no counterterm: tail index {unsubtracted}",
    );

    let guarded = evaluate(Subtraction::GUARDED)?;
    let sharp = evaluate(Subtraction::SHARP)?;
    for (label, draws) in [("guarded", &guarded), ("sharp", &sharp)] {
        let closure = correlated_difference(draws, &bare, Draw::inclusive, Draw::inclusive);
        closure.assert_agrees(format_args!("boosted {label} F + B - bare D"), 0.0);
        assert!(
            closure.error < 0.02 * reference.on_shell.inclusive(),
            "boosted {label}: the closure {closure} does not resolve the NLO correction",
        );
        Estimate::of(draws.iter().map(Draw::inclusive))
            .assert_agrees(format_args!("boosted {label} D"), inclusive);

        // The mean closure of the draws farther than `margin` from the boundary. A biased sector
        // weight leaves a constant as the margin vanishes. Conditioning itself has an effect that is
        // linear in the margin and below this resolution: a counterterm averages to zero along its
        // whole ray, on which the events of the other cuts move.
        for margin in MARGINS {
            let profile = Estimate::of(
                draws
                    .iter()
                    .zip(&bare)
                    .filter(|(draw, _)| draw.margin > margin)
                    .map(|(draw, bare)| draw.inclusive() - bare.inclusive()),
            );
            println!(
                "MARGIN boosted {label} M({margin}) = {profile}, z = {:+.2}",
                profile.z_score(0.0),
            );
            assert!(
                profile.mean.abs() < MAX_SIGMA * profile.error,
                "boosted {label}: M({margin}) = {profile} does not vanish with the margin",
            );
        }

        let tails = [
            ("F", Draw::forward as fn(&Draw) -> f64),
            ("B", Draw::backward),
            ("F - B", Draw::odd),
        ]
        .map(|(name, value)| {
            let index = hill_tail_index(draws.iter().map(value));
            println!(
                "TAIL boosted {label} {name}: index {index:.2}, mean {}, largest {:.2e}",
                Estimate::of(draws.iter().map(value)),
                draws
                    .iter()
                    .map(|draw| value(draw).abs())
                    .fold(0.0, f64::max),
            );
            (name, index)
        });
        if label == "guarded" {
            for (name, index) in tails {
                assert!(
                    index > 2.0,
                    "boosted |{name}| has the infinite-variance tail index {index}"
                );
            }
        }
    }
    Ok(())
}

/// One generation and one set of frozen draws serve every comparison: Nextest runs each test in
/// its own process, which could not share them.
#[test]
fn observable_sectors_close_on_the_analytic_nlo_top_distributions() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let root = get_tests_workspace_path().join("observable_sector_closure");
    clean_test(&root);
    let mut fixture = Fixture::generate(&root)?;
    let reference = Reference::new(&fixture.theory);

    let samples =
        fixture
            .nlo
            .frozen_samples(6, DRAWS, Beams::CenterOfMass, Subtraction::GUARDED)?;
    let bare = fixture.nlo.evaluate(
        &samples,
        Beams::CenterOfMass,
        Subtraction::BARE,
        &[Histogram::TopCos],
    )?;
    check_forward_backward_closure(&mut fixture, &samples, &bare, &reference)?;
    check_differential_closure(
        &mut fixture,
        &samples[..DIFFERENTIAL_DRAWS],
        &bare[..DIFFERENTIAL_DRAWS],
        &reference,
    )?;
    check_boosted_closure(&mut fixture, &reference)?;
    clean_test(&root);
    Ok(())
}
