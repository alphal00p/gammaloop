//! Forward-backward asymmetry of `e+ e- -> gamma/Z -> t t~` against
//! M. Hofer, "Computing electroweak quantum corrections using Local Unitarity"
//! (ETH semester thesis, 2022), table 1, with the inputs of its table 2.

use std::array;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;

use color_eyre::Result;
use color_eyre::eyre::eyre;
use gammaloop_api::commands::integrate::RendererOption;
use gammaloop_api::commands::{Inspect, Integrate};
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{
    CLIState, SERIAL_TEST_LOCK, clean_test, get_example_cli, get_tests_workspace_path,
};
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::observables::HistogramSnapshot;
use gammalooprs::settings::global::VectorPolarizationSumGauge;
use gammalooprs::uv::lorentz::UvLorentzScheme;
use gammalooprs::uv::settings::{ApproximationType, FinalIntegrandDimension};
use gammalooprs::uv::uv_graph::UVE;
use gammalooprs::uv::{CTIdentifier, CTRenormalizationRule};
use linnet::half_edge::involution::HedgePair;
use serde_json::Value;
use which::which;

const GEV_SQUARED_TO_PICOBARN: f64 = 0.389379304e9;

/// Table 2 of the thesis; the remaining electroweak parameters follow from
/// `G_F`, `alpha(M_Z)` and `M_Z` as in the UFO SM (`MW`, `sw2`).
#[derive(Clone, Copy, Debug)]
struct StandardModelInputs {
    z_mass: f64,
    z_width: f64,
    top_mass: f64,
    inverse_alpha: f64,
    fermi_constant: f64,
}

const TABLE_2: StandardModelInputs = StandardModelInputs {
    z_mass: 91.188,
    // Eq. (5) has no width; at 360-700 GeV a 2.44 GeV width shifts
    // sigma and A_FB by about 2e-6 relative, far below the table's digits.
    z_width: 0.0,
    top_mass: 173.0,
    inverse_alpha: 132.507,
    fermi_constant: 1.16639e-5,
};

/// Which neutral bosons are exchanged in the s channel.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Exchange {
    Photon,
    PhotonAndZ,
}

/// Born cross-section in pb and forward-backward asymmetry, with `theta`
/// between the incoming electron and the outgoing top and massless electrons.
///
/// For electron helicity `lambda = +-1` the top current has the vector and
/// axial couplings `V = Q_e Q_t + g_lambda v_t chi` and `A = g_lambda a_t chi`,
/// with `g_lambda = v_e + lambda a_e`, `chi = s / (s - M_Z^2 + i M_Z Gamma_Z) /
/// (4 sw2 cw2)` and the thesis' `c_V`, `c_A` couplings. Then
///
/// ```text
/// dsigma/dcos = N_c pi alpha^2 beta / (2 s) * 1/2 sum_lambda [|V|^2 (2 - beta^2 + beta^2 c^2)
///               + |A|^2 beta^2 (1 + c^2) + 4 lambda beta c Re(V A*)]
/// ```
///
/// Eq. (5) is its pure-Z, width-free form.
fn born_cross_section_and_asymmetry(
    e_cm: f64,
    inputs: StandardModelInputs,
    exchange: Exchange,
) -> (f64, f64) {
    let alpha = inputs.inverse_alpha.recip();
    let z_mass_squared = inputs.z_mass.powi(2);
    let w_mass_squared = z_mass_squared / 2.0
        + (z_mass_squared.powi(2) / 4.0
            - PI * alpha * z_mass_squared / (2.0_f64.sqrt() * inputs.fermi_constant))
            .sqrt();
    let sw2 = 1.0 - w_mass_squared / z_mass_squared;
    let s = e_cm.powi(2);
    let beta = (1.0 - 4.0 * inputs.top_mass.powi(2) / s).sqrt();
    let (chi_re, chi_im) = match exchange {
        Exchange::Photon => (0.0, 0.0),
        Exchange::PhotonAndZ => {
            let (re, im) = (s - z_mass_squared, inputs.z_mass * inputs.z_width);
            let norm = s / (4.0 * sw2 * (1.0 - sw2) * (re * re + im * im));
            (norm * re, -norm * im)
        }
    };
    let (v_e, a_e) = (-0.5 + 2.0 * sw2, -0.5);
    let (v_t, a_t) = (0.5 - 4.0 / 3.0 * sw2, 0.5);
    let charges = -2.0 / 3.0;
    let (mut total, mut forward_minus_backward) = (0.0, 0.0);
    for helicity in [1.0, -1.0] {
        let g = v_e + helicity * a_e;
        let (vector_re, vector_im) = (charges + g * v_t * chi_re, g * v_t * chi_im);
        let (axial_re, axial_im) = (g * a_t * chi_re, g * a_t * chi_im);
        let vector_squared = vector_re.powi(2) + vector_im.powi(2);
        let axial_squared = axial_re.powi(2) + axial_im.powi(2);
        // Integrals over cos theta of the three angular structures.
        total += 0.5
            * (vector_squared * (2.0 * (2.0 - beta * beta) + 2.0 * beta * beta / 3.0)
                + axial_squared * beta * beta * 8.0 / 3.0);
        forward_minus_backward +=
            0.5 * 4.0 * helicity * beta * (vector_re * axial_re + vector_im * axial_im);
    }
    let prefactor = 3.0 * PI * alpha.powi(2) * beta / (2.0 * s) * GEV_SQUARED_TO_PICOBARN;
    (prefactor * total, forward_minus_backward / total)
}

#[test]
fn born_forward_backward_oracle_reproduces_the_thesis_table() {
    // (sqrt(s), sigma_LO [pb], A_FB^LO) from table 1, rounded as published;
    // MG5 is used at 700 GeV, where the alphaLoop entry has a MC error.
    for (energy, sigma, asymmetry) in [
        (360.0, 0.4347, 0.1534),
        (400.0, 0.6231, 0.2823),
        (700.0, 0.3227, 0.5144),
    ] {
        let (oracle_sigma, oracle_asymmetry) =
            born_cross_section_and_asymmetry(energy, TABLE_2, Exchange::PhotonAndZ);
        assert!(
            (oracle_sigma - sigma).abs() <= 5.0e-5,
            "{energy} GeV: sigma={oracle_sigma} vs {sigma}"
        );
        assert!(
            (oracle_asymmetry - asymmetry).abs() <= 5.0e-5,
            "{energy} GeV: A_FB={oracle_asymmetry} vs {asymmetry}"
        );
    }
    // The pure photon has no axial coupling, and the vector current alone
    // reproduces the massive QED tree.
    let (sigma, asymmetry) = born_cross_section_and_asymmetry(400.0, TABLE_2, Exchange::Photon);
    let beta_squared = 1.0 - 4.0 * 173.0_f64.powi(2) / 400.0_f64.powi(2);
    let qed = 4.0 * PI / (3.0 * 400.0_f64.powi(2) * 132.507_f64.powi(2))
        * 3.0
        * (4.0 / 9.0)
        * beta_squared.sqrt()
        * (3.0 - beta_squared)
        / 2.0
        * GEV_SQUARED_TO_PICOBARN;
    assert_eq!(asymmetry, 0.0);
    assert!((sigma - qed).abs() <= 1.0e-12 * qed);
}

/// Correlated forward-minus-backward numerator `N = F - B` and rate `D = F + B`.
///
/// The s channel exchanges spin one, so after all other variables are integrated
/// `dsigma/dc = a + b c + g c^2` in the top's polar cosine `c` at every QCD order.
/// The smooth moment `1.5 c` therefore averages to `F - B = b` without a hemisphere
/// boundary. It shares a full-covariance histogram with the unit moment.
#[derive(Clone, Copy, Debug)]
struct ForwardBackward {
    numerator: f64,
    denominator: f64,
    numerator_variance: f64,
    denominator_variance: f64,
    covariance: f64,
}

impl ForwardBackward {
    /// Read the moments `(1, 1.5 c)` from bins zero and one.
    fn from_moments(moments: &HistogramSnapshot) -> Result<Self> {
        Ok(Self {
            numerator: moments.bins[1].average(moments.sample_count),
            denominator: moments.bins[0].average(moments.sample_count),
            numerator_variance: moments.variance(1)?,
            denominator_variance: moments.variance(0)?,
            covariance: moments.covariance(0, 1)?,
        })
    }

    /// Combine the bins `(backward, forward)` of a two-bin cosine histogram.
    fn from_hemispheres(hemispheres: &HistogramSnapshot) -> Result<Self> {
        let [backward, forward] =
            [0, 1].map(|bin| hemispheres.bins[bin].average(hemispheres.sample_count));
        let (backward_variance, forward_variance) =
            (hemispheres.variance(0)?, hemispheres.variance(1)?);
        let cross = hemispheres.covariance(0, 1)?;
        let diagonal = backward_variance + forward_variance;
        Ok(Self {
            numerator: forward - backward,
            denominator: forward + backward,
            numerator_variance: diagonal - 2.0 * cross,
            denominator_variance: diagonal + 2.0 * cross,
            covariance: forward_variance - backward_variance,
        })
    }

    /// The sum of two statistically independent estimates.
    fn plus_independent(self, other: Self) -> Self {
        Self {
            numerator: self.numerator + other.numerator,
            denominator: self.denominator + other.denominator,
            numerator_variance: self.numerator_variance + other.numerator_variance,
            denominator_variance: self.denominator_variance + other.denominator_variance,
            covariance: self.covariance + other.covariance,
        }
    }

    fn numerator_error(self) -> f64 {
        self.numerator_variance.sqrt()
    }

    fn denominator_error(self) -> f64 {
        self.denominator_variance.sqrt()
    }

    fn asymmetry(self) -> f64 {
        self.numerator / self.denominator
    }

    /// First-order propagation of the correlated errors to `N / D`.
    fn asymmetry_error(self) -> f64 {
        let asymmetry = self.asymmetry();
        let variance = self.numerator_variance - 2.0 * asymmetry * self.covariance
            + asymmetry.powi(2) * self.denominator_variance;
        variance.max(0.0).sqrt() / self.denominator.abs()
    }
}

/// One integration of a generated process and its forward-backward estimates.
struct Run {
    sigma: f64,
    sigma_error: f64,
    electron: ForwardBackward,
    positron: ForwardBackward,
    hemispheres: ForwardBackward,
}

impl Run {
    /// Integrate in four growing Vegas iterations (10%, 20%, 30% and 40% of
    /// `samples`), so the heavy-tailed weights of the untrained first grid
    /// carry little of the estimate.
    fn integrate(
        cli: &mut CLIState,
        process: &str,
        integrand: &str,
        workspace: &str,
        seed: u64,
        samples: usize,
    ) -> Result<Self> {
        let iteration = samples / 10;
        cli.run_command(&format!(
            r#"set process -p {process} -i {integrand} kv
                integrator.integrated_phase="real"
                integrator.min_samples_for_update={iteration}
                integrator.n_start={iteration}
                integrator.n_increase={iteration}
                integrator.n_max={samples}
                integrator.target_relative_accuracy=1.0e-12
                integrator.seed={seed}
                integrator.discrete_dim_learning_rate=0.0
                integrator.continuous_dim_learning_rate=1.5"#,
        ))?;
        let output = Integrate {
            process: vec![ProcessRef::Unqualified(process.to_string())],
            integrand_name: vec![integrand.to_string()],
            n_cores: Some(10),
            workspace_path: Some(workspace.into()),
            restart: true,
            renderer: RendererOption::Tabled,
            show_max_weight_info: false,
            no_stream_iterations: true,
            no_stream_updates: true,
            ..Default::default()
        }
        .run(&mut cli.state, &cli.cli_settings)?;
        let integral = output
            .single_slot_integral()
            .ok_or_else(|| eyre!("expected one {process} integration slot"))?;
        let histograms = &output
            .single_slot_observables()
            .ok_or_else(|| eyre!("expected the {process} observables"))?
            .histograms;
        Ok(Self {
            sigma: integral.result.re.0,
            sigma_error: integral.error.re.0.abs(),
            electron: ForwardBackward::from_moments(&histograms["moments_electron"])?,
            positron: ForwardBackward::from_moments(&histograms["moments_positron"])?,
            hemispheres: ForwardBackward::from_hemispheres(&histograms["top_hemispheres"])?,
        })
    }

    /// Check the run against the oracle within `3 sigma` plus `slack`.
    fn assert_matches(&self, label: &str, sigma: f64, asymmetry: f64) {
        println!(
            "{label}: sigma = {:.6} ± {:.6} pb (oracle {sigma:.6}), A_FB = {:.6} ± {:.6} (oracle {asymmetry:.6}), N = {:.6e} ± {:.2e}, D = {:.6} ± {:.2e}, corr(N, D) = {:.3}",
            self.sigma,
            self.sigma_error,
            self.electron.asymmetry(),
            self.electron.asymmetry_error(),
            self.electron.numerator,
            self.electron.numerator_error(),
            self.electron.denominator,
            self.electron.denominator_error(),
            self.electron.covariance
                / (self.electron.numerator_error() * self.electron.denominator_error()),
        );
        let sigma_tolerance = 3.0 * self.sigma_error + 1.0e-4 * sigma;
        assert!(
            (self.sigma - sigma).abs() <= sigma_tolerance,
            "{label}: sigma={} ± {} pb, oracle={sigma} pb",
            self.sigma,
            self.sigma_error,
        );
        let asymmetry_tolerance = 3.0 * self.electron.asymmetry_error() + 1.0e-4;
        assert!(
            (self.electron.asymmetry() - asymmetry).abs() <= asymmetry_tolerance,
            "{label}: A_FB={} ± {}, oracle={asymmetry}",
            self.electron.asymmetry(),
            self.electron.asymmetry_error(),
        );
        // D is the same weighted sum as the integral; N about the positron is
        // exactly -N about the electron because the beams are back to back.
        assert!(
            (self.electron.denominator - self.sigma).abs()
                <= 3.0 * self.electron.denominator_error().hypot(self.sigma_error),
            "{label}: D={} ± {} vs sigma={} ± {}",
            self.electron.denominator,
            self.electron.denominator_error(),
            self.sigma,
            self.sigma_error,
        );
        let scale = self.electron.denominator.abs();
        assert!(
            (self.electron.numerator + self.positron.numerator).abs() <= 1.0e-12 * scale
                && (self.electron.covariance + self.positron.covariance).abs()
                    <= 1.0e-9 * self.electron.covariance.abs().max(f64::MIN_POSITIVE),
            "{label}: reversing the reference beam must flip N: {:?} vs {:?}",
            self.electron,
            self.positron,
        );
        // The sharp two-bin estimator has the same rate and, within errors, the same
        // asymmetry as the smooth moment.
        let hemispheres = self.hemispheres;
        assert!(
            (hemispheres.denominator - self.electron.denominator).abs() <= 1.0e-10 * scale,
            "{label}: hemisphere rate {hemispheres:?} vs {:?}",
            self.electron,
        );
        assert!(
            (hemispheres.numerator - self.electron.numerator).abs()
                <= 3.0
                    * hemispheres
                        .numerator_error()
                        .hypot(self.electron.numerator_error()),
            "{label}: hemisphere numerator {hemispheres:?} vs {:?}",
            self.electron,
        );
    }
}

fn set_runtime(cli: &mut CLIState, process: &str, e_cm: f64, positron_along_z: bool) -> Result<()> {
    let beam = e_cm / 2.0;
    // `e+ e- > ...` lists the positron first; it moves along +z unless reversed.
    let z = if positron_along_z { beam } else { -beam };
    let mu_r = TABLE_2.z_mass;
    cli.run_command(&format!(
        r#"set process -p {process} string '
            [kinematics]
            e_cm = {e_cm}

            [kinematics.externals]
            type = "constant"

            [kinematics.externals.data]
            momenta = [
                [{beam}, 0.0, 0.0, {z}],
                [{beam}, 0.0, 0.0, {minus_z}],
            ]
            helicities = ["summed_averaged", "summed_averaged"]

            [general]
            mu_r = {mu_r}
            m_uv = {mu_r}
            renormalization_localization_scale = {mu_r}
            integral_unit = "picobarn"

            [sampling]
            graphs = "summed"
            orientations = "summed"
            sampling_multichanneling = true
            sampling_channels = "summed"
            sampling_channel_weight = "ose"

            [quantities.moments_electron]
            type = "particle"
            pdgs = [6]
            computation = "moments"
            quantity = "CosTheta"
            beam_pdg = 11
            moments = {{ basis = "polynomials", coefficients = [[1.0], [0.0, 1.5]] }}

            [quantities.moments_positron]
            type = "particle"
            pdgs = [6]
            computation = "moments"
            quantity = "CosTheta"
            beam_pdg = -11
            moments = {{ basis = "polynomials", coefficients = [[1.0], [0.0, 1.5]] }}

            [quantities.top_cos_theta]
            type = "particle"
            pdgs = [6]
            quantity = "CosTheta"
            beam_pdg = 11

            [observables.moments_electron]
            quantity = "moments_electron"
            domain = {{ type = "moments" }}
            covariance = {{ type = "full" }}

            [observables.moments_positron]
            quantity = "moments_positron"
            domain = {{ type = "moments" }}
            covariance = {{ type = "full" }}

            [observables.top_hemispheres]
            quantity = "top_cos_theta"
            x_min = -1.0
            x_max = 1.0
            n_bins = 2
            include_upper_edge = true
            covariance = {{ type = "full" }}
        '"#,
        minus_z = -z,
    ))?;
    Ok(())
}

/// The LO `e+ e- -> gamma/Z -> t t~` acceptance: absolute cross-section and
/// correlated A_FB against eq. (5) and table 1, the vanishing asymmetry of the
/// pure photon, the sign flip of the reference beam, invariance under exchanging
/// the beam momenta, and grouped against ungrouped numerator generation.
#[test]
fn epem_az_ttx_lo_forward_backward_asymmetry_matches_the_born_oracle() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const E_CM: f64 = 400.0;
    const GROUPED: &str = "epem_az_ttx_lo_grouped";
    const UNGROUPED: &str = "epem_az_ttx_lo_ungrouped";
    const PHOTON: &str = "epem_a_ttx_lo_photon";
    const SAMPLES: usize = 200_000;
    let test_root = get_tests_workspace_path().join("epem_az_ttx_lo_forward_backward_asymmetry");
    clean_test(&test_root);
    let mut cli = get_example_cli(
        "epem_a_ddx/NLO/epem_a_ddx_NLO.toml",
        &[],
        Some(test_root.join("state")),
        None,
        true,
    )?;
    {
        let generation = &mut cli.cli_settings.global.generation;
        generation.orientation_pattern = Default::default();
        generation.explicit_orientation_sum_only = true;
        generation
            .tropical_subgraph_table
            .disable_tropical_generation = true;
    }
    cli.run_command("import model sm-default.json")?;
    cli.run_command("run set_model_parameters")?;
    cli.run_command(&format!("set model WZ={}", TABLE_2.z_width))?;
    for (process, particles, grouping) in [
        (
            GROUPED,
            "e+ e- t t~ a z",
            "group_identical_graphs_up_to_scalar_rescaling",
        ),
        (UNGROUPED, "e+ e- t t~ a z", "no_grouping"),
        (
            PHOTON,
            "e+ e- t t~ a",
            "group_identical_graphs_up_to_scalar_rescaling",
        ),
    ] {
        cli.run_command(&format!(
            r#"generate xs e+ e- > t t~ | {particles} QCD^2==0 QED^2==4 [{{{{1}}}} QCD=0]
                --numerator-grouping {grouping}
                --symmetrize-left-right-states true
                -p {process} -i LO --only-diagrams"#,
        ))?;
        cli.run_command(&format!("generate existing -p {process} -i LO"))?;
        set_runtime(&mut cli, process, E_CM, true)?;
    }

    let (lo_process_id, lo_name) = cli.state.find_integrand_ref(
        Some(&ProcessRef::Unqualified(GROUPED.to_string())),
        Some(&"LO".to_string()),
    )?;
    let model_parameters = cli
        .state
        .resolve_effective_model_parameter_card_for_integrand(lo_process_id, &lo_name)?;
    for (parameter, expected) in [
        ("MZ", TABLE_2.z_mass),
        ("WZ", TABLE_2.z_width),
        ("MT", TABLE_2.top_mass),
        ("aEWM1", TABLE_2.inverse_alpha),
        ("Gf", TABLE_2.fermi_constant),
    ] {
        let (re, im) = model_parameters
            .data
            .get(parameter)
            .ok_or_else(|| eyre!("the effective model parameters do not contain {parameter}"))?;
        assert_eq!(
            (re.0, im.0),
            (expected, 0.0),
            "{parameter} differs from table 2"
        );
    }

    let workspace = |name: &str| test_root.join(name).display().to_string();
    let (sigma, asymmetry) = born_cross_section_and_asymmetry(E_CM, TABLE_2, Exchange::PhotonAndZ);
    let grouped = Run::integrate(
        &mut cli,
        GROUPED,
        "LO",
        &workspace("grouped"),
        4001,
        SAMPLES,
    )?;
    // The oracle reproduces table 1 exactly; see
    // `born_forward_backward_oracle_reproduces_the_thesis_table`.
    grouped.assert_matches("grouped gamma/Z", sigma, asymmetry);

    let ungrouped = Run::integrate(
        &mut cli,
        UNGROUPED,
        "LO",
        &workspace("ungrouped"),
        4002,
        SAMPLES,
    )?;
    ungrouped.assert_matches("ungrouped gamma/Z", sigma, asymmetry);
    assert!(
        (grouped.sigma - ungrouped.sigma).abs()
            <= 3.0 * grouped.sigma_error.hypot(ungrouped.sigma_error),
        "grouped and ungrouped generation disagree: {} ± {} vs {} ± {}",
        grouped.sigma,
        grouped.sigma_error,
        ungrouped.sigma,
        ungrouped.sigma_error,
    );

    // Exchanging the beam momenta mirrors every event; measured about the
    // electron, the asymmetry is unchanged.
    set_runtime(&mut cli, GROUPED, E_CM, false)?;
    let reversed = Run::integrate(
        &mut cli,
        GROUPED,
        "LO",
        &workspace("reversed_beams"),
        4003,
        SAMPLES,
    )?;
    reversed.assert_matches("exchanged beam momenta", sigma, asymmetry);

    let (photon_sigma, photon_asymmetry) =
        born_cross_section_and_asymmetry(E_CM, TABLE_2, Exchange::Photon);
    let photon = Run::integrate(&mut cli, PHOTON, "LO", &workspace("photon"), 4004, SAMPLES)?;
    photon.assert_matches("pure photon", photon_sigma, photon_asymmetry);
    assert!(
        photon.electron.numerator.abs() <= 3.0 * photon.electron.numerator_error(),
        "the pure photon must have N = 0: {:?}",
        photon.electron,
    );

    clean_test(&test_root);
    Ok(())
}

/// A high-statistics probe of the LO normalization; run explicitly with
/// `--run-ignored only` when investigating sampling bias against eq. (5).
#[test]
#[ignore = "about 10 minutes on ten cores"]
fn epem_az_ttx_lo_high_statistics_probe() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const E_CM: f64 = 400.0;
    const PROCESS: &str = "epem_az_ttx_lo_probe";
    let test_root = get_tests_workspace_path().join("epem_az_ttx_lo_high_statistics_probe");
    clean_test(&test_root);
    let mut cli = get_example_cli(
        "epem_a_ddx/NLO/epem_a_ddx_NLO.toml",
        &[],
        Some(test_root.join("state")),
        None,
        true,
    )?;
    {
        let generation = &mut cli.cli_settings.global.generation;
        generation.orientation_pattern = Default::default();
        generation.explicit_orientation_sum_only = true;
        generation
            .tropical_subgraph_table
            .disable_tropical_generation = true;
    }
    cli.run_command("import model sm-default.json")?;
    cli.run_command("run set_model_parameters")?;
    cli.run_command(&format!("set model WZ={}", TABLE_2.z_width))?;
    cli.run_command(&format!(
        r#"generate xs e+ e- > t t~ | e+ e- t t~ a z QCD^2==0 QED^2==4 [{{{{1}}}} QCD=0]
            --numerator-grouping group_identical_graphs_up_to_scalar_rescaling
            --symmetrize-left-right-states true
            -p {PROCESS} -i LO --only-diagrams"#,
    ))?;
    cli.run_command(&format!("generate existing -p {PROCESS} -i LO"))?;
    set_runtime(&mut cli, PROCESS, E_CM, true)?;
    let (sigma, asymmetry) = born_cross_section_and_asymmetry(E_CM, TABLE_2, Exchange::PhotonAndZ);
    let run = Run::integrate(
        &mut cli,
        PROCESS,
        "LO",
        &test_root.join("probe").display().to_string(),
        4101,
        4_000_000,
    )?;
    run.assert_matches("high-statistics gamma/Z", sigma, asymmetry);
    clean_test(&test_root);
    Ok(())
}

/// The NLO generation settings shared with `gamma_star_ttx`'s pole-mass route:
/// MUV local UV counterterms, the OS top self-energy, threshold subtraction and
/// Feynman-gauge polarization sums, with the requested Lorentz scheme.
fn nlo_cli(test_root: &Path, scheme: UvLorentzScheme) -> Result<CLIState> {
    let mut cli = get_example_cli(
        "epem_a_ddx/NLO/epem_a_ddx_NLO.toml",
        &[],
        Some(test_root.join("state")),
        None,
        true,
    )?;
    {
        let generation = &mut cli.cli_settings.global.generation;
        generation.orientation_pattern = Default::default();
        generation.explicit_orientation_sum_only = true;
        generation
            .tropical_subgraph_table
            .disable_tropical_generation = true;
        generation.threshold_subtraction.enable_thresholds = true;
        generation.threshold_subtraction.disable_integrated_ct = false;
        generation.vector_polarization_sum_gauge = VectorPolarizationSumGauge::Feynman;
        let uv = &mut generation.uv;
        uv.softct = false;
        uv.generate_integrated = true;
        uv.subtract_uv = true;
        uv.final_integrand = FinalIntegrandDimension::ThreeD;
        uv.local_uv_cts_from_expanded_4d_integrands = false;
        uv.renormalization_prescription.log_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.massive_power_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.massless_power_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            CTIdentifier::new(
                [-6, 6].into_iter().collect(),
                Some([6, 21].into_iter().collect()),
            ),
            ApproximationType::OS,
        )];
        uv.vakint.normalization = "MSbar".to_string();
        uv.vakint.additional_normalization = "1".to_string();
        uv.vakint.form_exe_path = which("form")?.display().to_string();
        uv.lorentz_scheme = scheme;
    }
    cli.default_runtime_settings
        .subtraction
        .disable_threshold_subtraction = false;
    cli.run_command("import model sm-default.json")?;
    cli.run_command("run set_model_parameters")?;
    cli.run_command(&format!("set model WZ={}", TABLE_2.z_width))?;
    Ok(cli)
}

fn generate_nlo(cli: &mut CLIState, process: &str) -> Result<()> {
    cli.run_command(&format!(
        r#"generate xs e+ e- > t t~ | e+ e- t t~ g ghG ghG~ a z QCD^2==2 QED^2==4 [{{{{2}}}} QCD=1]
            --numerator-grouping group_identical_graphs_up_to_scalar_rescaling
            --symmetrize-left-right-states true
            -p {process} -i NLO --only-diagrams"#,
    ))?;
    cli.run_command(&format!("generate existing -p {process} -i NLO"))?;
    Ok(())
}

/// The QCD vertex correction of the `Z t t~` coupling puts `gamma5` inside an
/// integrated UV subgraph. The conventional scheme refuses it with a typed
/// error naming the setting; BMHV and NDR generate every supergraph. The
/// subtracted integrand is finite. A single-`gamma5` trace contributes the
/// T-odd `i epsilon(p_e+, p_e-, p_t, p_g)` pointwise, so under the mirror
/// `y -> -y`, which fixes the beams, the real part is even and the imaginary
/// part odd. NDR's anticommuting `gamma5` on the open top line equals BMHV
/// with its finite non-singlet `Z_5` restoration, so both schemes give the same
/// finite integrand.
#[test]
fn epem_az_ttx_nlo_axial_vertex_needs_a_chiral_scheme() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const E_CM: f64 = 400.0;
    const POINTS: [[f64; 6]; 2] = [
        [17.0, -31.0, 43.0, -29.0, 53.0, 71.0],
        [40.0, 25.0, -60.0, 10.0, -35.0, 20.0],
    ];
    let test_root = get_tests_workspace_path().join("epem_az_ttx_nlo_axial_vertex_needs_bmhv");
    clean_test(&test_root);

    let mut conventional = nlo_cli(
        &test_root.join("conventional"),
        UvLorentzScheme::Conventional,
    )?;
    let refusal = generate_nlo(&mut conventional, "epem_az_ttx_nlo_conventional")
        .expect_err("the conventional scheme must refuse gamma5 in the integrated vertex");
    let message = format!("{refusal:?}");
    assert!(
        message.contains("uv.lorentz_scheme") && message.contains("Gamma5"),
        "the refusal must name the scheme setting: {message}"
    );
    drop(conventional);

    let mut probes = Vec::new();
    for scheme in [UvLorentzScheme::Bmhv, UvLorentzScheme::Ndr] {
        let process = format!("epem_az_ttx_nlo_{scheme}");
        let mut cli = nlo_cli(&test_root.join(scheme.to_string()), scheme)?;
        generate_nlo(&mut cli, &process)?;
        set_runtime(&mut cli, &process, E_CM, true)?;
        let mut inspect = |point: Vec<f64>| {
            Inspect {
                process: Some(ProcessRef::Unqualified(process.clone())),
                integrand_name: Some("NLO".to_string()),
                point,
                momentum_space: true,
                ..Default::default()
            }
            .run(&mut cli.state)
            .map(|(_, value)| value)
        };
        let mut values = Vec::new();
        for point in POINTS {
            let mirrored = point
                .iter()
                .enumerate()
                .map(|(index, component)| {
                    if index % 3 == 1 {
                        -component
                    } else {
                        *component
                    }
                })
                .collect::<Vec<_>>();
            let (value, mirror) = (inspect(point.to_vec())?, inspect(mirrored)?);
            println!("{scheme} NLO probe {point:?}: {value:e}, mirrored: {mirror:e}");
            let scale = value.re.abs().max(value.im.abs());
            assert!(
                value.re.is_finite() && value.im.is_finite() && value.re.abs() > 0.0,
                "{scheme}: the subtracted NLO integrand must be finite and nonzero, got {value:e}",
            );
            assert!(
                (value.re - mirror.re).abs() <= 1.0e-9 * scale
                    && (value.im + mirror.im).abs() <= 1.0e-9 * scale,
                "{scheme}: the mirror y -> -y must keep Re and flip Im: {value:e} vs {mirror:e}",
            );
            values.push(value);
        }
        probes.push(values);
    }
    for (point, (bmhv, ndr)) in POINTS.iter().zip(probes[0].iter().zip(&probes[1])) {
        let scale = bmhv.re.abs().max(bmhv.im.abs());
        assert!(
            (bmhv.re - ndr.re).abs() <= 1.0e-9 * scale
                && (bmhv.im - ndr.im).abs() <= 1.0e-9 * scale,
            "NDR and BMHV must agree at {point:?}: {ndr:e} vs {bmhv:e}",
        );
    }
    clean_test(&test_root);
    Ok(())
}

/// Generation and runtime settings that subtract the thresholds coinciding with physical cuts.
///
/// On the vertex-correction supergraphs each two-body `t t~` cut carries a `t t~` threshold of
/// its one-loop side. Without its counterterm, the threshold's `1/(|q| - |p|)` pole cancels
/// between the two cuts only in inclusive observables. The counterterm can become pinched by the
/// soft gluon, so its local part is damped there; this keeps the subtraction exact.
fn subtract_cut_thresholds(cli: &mut CLIState) {
    cli.cli_settings
        .global
        .generation
        .threshold_subtraction
        .skip_thresholds_that_are_cuts = false;
    cli.default_runtime_settings
        .subtraction
        .local_ct_settings
        .soft_pinch_damping
        .enabled = true;
}

/// Per-cut real weights of one momentum-space point of one supergraph, keyed by cut ID.
fn cut_weights(
    cli: &mut CLIState,
    process: &str,
    graph_id: usize,
    point: &[f64],
    json_output: &Path,
) -> Result<BTreeMap<u64, f64>> {
    Inspect {
        process: Some(ProcessRef::Unqualified(process.to_string())),
        integrand_name: Some("NLO".to_string()),
        point: point.to_vec(),
        momentum_space: true,
        graph_id: Some(graph_id),
        json_output: Some(json_output.to_path_buf()),
        ..Default::default()
    }
    .run(&mut cli.state)?;
    let report: Value = serde_json::from_str(&fs::read_to_string(json_output)?)?;
    let mut weights = BTreeMap::new();
    for event in report["evaluation"]["event_groups"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(Value::as_array)
        .flatten()
    {
        let cut_id = event["cut_info"]["cut_id"]
            .as_u64()
            .ok_or_else(|| eyre!("inspect event without a cut ID: {event}"))?;
        let weight = event["weight"]["re"]
            .as_f64()
            .ok_or_else(|| eyre!("inspect event without a real weight: {event}"))?;
        *weights.entry(cut_id).or_default() += weight;
    }
    Ok(weights)
}

/// The double-triangle supergraph with the photon on both sides, identified by its structure.
struct PhotonDoubleTriangle {
    graph_id: usize,
    /// Cut IDs of the two `t t~` cuts, through the tops of momentum `p` and `q`.
    two_body_cuts: [u64; 2],
    /// Loop signatures of a top on each two-body cut, oriented so that the gluon
    /// carries their difference.
    top_signatures: [[f64; 2]; 2],
}

impl PhotonDoubleTriangle {
    fn resolve(cli: &CLIState, process: &str) -> Result<Self> {
        let (process_id, name) = cli.state.find_integrand_ref(
            Some(&ProcessRef::Unqualified(process.to_string())),
            Some(&"NLO".to_string()),
        )?;
        let resolved = cli.state.process_list.get_integrand(process_id, &name)?;
        let ProcessIntegrand::CrossSection(integrand) = resolved.require_generated()? else {
            return Err(eyre!("{process} must be a cross section"));
        };
        let mut matches = Vec::new();
        for (graph_id, term) in integrand.data.graph_terms.iter().enumerate() {
            let mut edges = BTreeMap::<isize, Vec<_>>::new();
            for (pair, edge, data) in term.graph.underlying.iter_edges() {
                let HedgePair::Paired { source, sink } = pair else {
                    continue;
                };
                let pdg = data
                    .data
                    .particle_pdg_code(&term.graph.model)
                    .ok_or_else(|| eyre!("edge {edge} has no PDG code"))?;
                let mut ends = [source, sink].map(|hedge| term.graph.underlying.node_id(hedge));
                ends.sort();
                edges.entry(pdg.abs()).or_default().push((edge, ends));
            }
            let count = |pdg| edges.get(&pdg).map_or(0, Vec::len);
            if (count(6), count(21), count(22)) != (4, 1, 2) {
                continue;
            }
            let (gluon, gluon_ends) = edges[&21][0];
            // A top parallel to the gluon is a self-energy insertion.
            if edges[&6].iter().any(|(_, ends)| *ends == gluon_ends) {
                continue;
            }
            let loops = |edge| {
                term.graph.loop_momentum_basis.edge_signatures[edge]
                    .internal
                    .iter()
                    .map(|sign| f64::from(*sign as i8))
                    .collect::<Vec<_>>()
            };
            let two_body = term
                .cut_esurface
                .iter()
                .enumerate()
                .filter(|(_, surface)| surface.energies.len() == 2)
                .map(|(cut, surface)| (cut as u64, loops(surface.energies[0])))
                .collect::<Vec<_>>();
            let [(p_cut, p), (q_cut, q)] = two_body.as_slice() else {
                return Err(eyre!("expected two t t~ cuts, found {two_body:?}"));
            };
            let gluon = loops(gluon);
            let p = [p[0], p[1]];
            let q = [1.0, -1.0]
                .map(|sign| [sign * q[0], sign * q[1]])
                .into_iter()
                .find(|q| {
                    [1.0, -1.0]
                        .iter()
                        .any(|sign| (0..2).all(|i| gluon[i] == sign * (q[i] - p[i])))
                })
                .ok_or_else(|| eyre!("the gluon must carry the difference of the tops"))?;
            matches.push(Self {
                graph_id,
                two_body_cuts: [*p_cut, *q_cut],
                top_signatures: [p, q],
            });
        }
        let found = matches.len();
        match matches.pop() {
            Some(triangle) if found == 1 => Ok(triangle),
            _ => Err(eyre!("{process} has {found} photon double triangles")),
        }
    }

    /// Loop momenta at which the tops of the two cuts carry `p` and `q`.
    fn loop_momenta(&self, p: [f64; 3], q: [f64; 3]) -> Vec<f64> {
        let [a, b] = self.top_signatures;
        let determinant = a[0] * b[1] - a[1] * b[0];
        let first = array::from_fn::<_, 3, _>(|i| (b[1] * p[i] - a[1] * q[i]) / determinant);
        let second = array::from_fn::<_, 3, _>(|i| (a[0] * q[i] - b[0] * p[i]) / determinant);
        [first, second].concat()
    }
}

/// On the photon double triangle `|q| = |p|` puts the one-loop side of both two-body cuts on
/// its `t t~` threshold, at different top directions, and `q -> p` makes the exchanged gluon soft.
#[test]
fn epem_az_ttx_nlo_cut_threshold_counterterms_are_soft_pinch_damped() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const E_CM: f64 = 400.0;
    const PROCESS: &str = "epem_az_ttx_nlo_cut_thresholds";
    let test_root = get_tests_workspace_path().join("epem_az_ttx_nlo_cut_threshold_damping");
    clean_test(&test_root);
    let mut cli = nlo_cli(&test_root, UvLorentzScheme::Ndr)?;
    subtract_cut_thresholds(&mut cli);
    generate_nlo(&mut cli, PROCESS)?;
    let triangle = PhotonDoubleTriangle::resolve(&cli, PROCESS)?;
    set_runtime(&mut cli, PROCESS, E_CM, true)?;
    cli.run_command(&format!(
        "set process -p {PROCESS} -i NLO kv general.generate_events=true"
    ))?;
    let set_counterterms = |cli: &mut CLIState, subtract: bool, damp: bool| {
        cli.run_command(&format!(
            "set process -p {PROCESS} -i NLO kv
                subtraction.disable_threshold_subtraction={}
                subtraction.local_ct_settings.soft_pinch_damping.enabled={damp}",
            !subtract,
        ))
    };
    let json_output = test_root.join("inspect.json");

    let p = [30.0, 0.0, 50.0];
    let p_norm = p.iter().map(|x| x * x).sum::<f64>().sqrt();
    let direction = {
        let v = [-20.0, 25.0, -40.0];
        let norm = v.iter().map(|x: &f64| x * x).sum::<f64>().sqrt();
        v.map(|x| x / norm)
    };
    let threshold_point =
        |delta: f64| triangle.loop_momenta(p, direction.map(|x| p_norm * (1.0 + delta) * x));
    let soft_point = |lambda: f64| {
        let q = array::from_fn::<f64, 3, _>(|i| p[i] + lambda * p_norm * direction[i]);
        triangle.loop_momenta(p, q)
    };

    // Without counterterms each two-body cut has a simple pole at the threshold.
    set_counterterms(&mut cli, false, false)?;
    let unsubtracted = [1.0e-4, 1.0e-6].map(|delta| {
        cut_weights(
            &mut cli,
            PROCESS,
            triangle.graph_id,
            &threshold_point(delta),
            &json_output,
        )
    });
    let [far, near] = unsubtracted;
    let (far, near) = (far?, near?);
    for cut in triangle.two_body_cuts {
        let ratio = near[&cut] / far[&cut];
        assert!(
            (ratio - 100.0).abs() < 1.0,
            "cut {cut} must have a simple threshold pole without counterterms: ratio {ratio}",
        );
    }

    // The damped counterterms remove that pole from each cut. Closer than `1e-5` the
    // cancellation exceeds seven digits and double-precision roundoff dominates.
    set_counterterms(&mut cli, true, true)?;
    let subtracted = [1.0e-4, -1.0e-4, 1.0e-5].map(|delta| {
        cut_weights(
            &mut cli,
            PROCESS,
            triangle.graph_id,
            &threshold_point(delta),
            &json_output,
        )
    });
    let [above, below, near] = subtracted;
    let (above, below, near) = (above?, below?, near?);
    for cut in triangle.two_body_cuts {
        for weight in [below[&cut], near[&cut]] {
            assert!(
                (weight - above[&cut]).abs() <= 1.0e-2 * above[&cut].abs(),
                "cut {cut} must be finite at its subtracted threshold: {weight:e} vs {:e}",
                above[&cut],
            );
        }
    }

    // On the soft ray the summed graph scales like `lambda^-1` with damped counterterms, as
    // without counterterms; undamped counterterms raise it to `lambda^-2`.
    let soft_ray = |cli: &mut CLIState| -> Result<[f64; 2]> {
        let mut totals = [0.0; 2];
        for (total, lambda) in totals.iter_mut().zip([1.0e-3, 1.0e-4]) {
            let weights = cut_weights(
                cli,
                PROCESS,
                triangle.graph_id,
                &soft_point(lambda),
                &json_output,
            )?;
            *total = weights.values().sum();
        }
        Ok(totals)
    };
    let [far, near] = soft_ray(&mut cli)?;
    let damped_ratio = near / far;
    assert!(
        (damped_ratio - 10.0).abs() < 0.5,
        "damped soft ray must scale like lambda^-1: ratio {damped_ratio}",
    );
    set_counterterms(&mut cli, true, false)?;
    let [far, near] = soft_ray(&mut cli)?;
    let undamped_ratio = near / far;
    assert!(
        (undamped_ratio - 100.0).abs() < 5.0,
        "undamped soft ray scales like lambda^-2: ratio {undamped_ratio}",
    );
    clean_test(&test_root);
    Ok(())
}

/// The NLO `e+ e- -> gamma/Z -> t t~(g)` acceptance against table 1 at
/// `sqrt(s) = 400 GeV`: the pure O(alpha_s) increment `D_1 = Delta sigma_NLO`
/// and signed numerator `N_1` are integrated with the NDR axial vertex, OS top
/// mass and local threshold subtraction, then combined with an independent LO
/// run into the unexpanded `A_FB^NLO = (N_0 + N_1)/(D_0 + D_1)`. `N_1` needs the
/// soft-pinch-damped cut thresholds of [`subtract_cut_thresholds`]: without them
/// the two-body cuts' opposite threshold poles cancel in `D_1` but not in `N_1`.
#[test]
#[ignore = "NLO Monte Carlo acceptance; about five hours on ten cores"]
fn epem_az_ttx_nlo_forward_backward_asymmetry_matches_the_thesis() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const E_CM: f64 = 400.0;
    const LO_PROCESS: &str = "epem_az_ttx_lo";
    const NLO_PROCESS: &str = "epem_az_ttx_nlo";
    // Table 1, alphaLoop and MG5_aMC@NLO.
    const DELTA_SIGMA_NLO: f64 = 0.1973;
    const AFB_NLO: f64 = 0.2911;
    let test_root = get_tests_workspace_path().join("epem_az_ttx_nlo_forward_backward_asymmetry");
    clean_test(&test_root);
    let mut cli = nlo_cli(&test_root, UvLorentzScheme::Ndr)?;
    subtract_cut_thresholds(&mut cli);
    cli.run_command(&format!(
        r#"generate xs e+ e- > t t~ | e+ e- t t~ a z QCD^2==0 QED^2==4 [{{{{1}}}} QCD=0]
            --numerator-grouping group_identical_graphs_up_to_scalar_rescaling
            --symmetrize-left-right-states true
            -p {LO_PROCESS} -i LO --only-diagrams"#,
    ))?;
    cli.run_command(&format!("generate existing -p {LO_PROCESS} -i LO"))?;
    generate_nlo(&mut cli, NLO_PROCESS)?;
    for process in [LO_PROCESS, NLO_PROCESS] {
        set_runtime(&mut cli, process, E_CM, true)?;
    }
    let workspace = |name: &str| test_root.join(name).display().to_string();
    let (sigma, asymmetry) = born_cross_section_and_asymmetry(E_CM, TABLE_2, Exchange::PhotonAndZ);
    let lo = Run::integrate(
        &mut cli,
        LO_PROCESS,
        "LO",
        &workspace("lo"),
        5001,
        2_000_000,
    )?;
    lo.assert_matches("LO", sigma, asymmetry);

    // The pole-mass sampling of `gamma_star_ttx`: native LMB channels with
    // map-density weights in spherical coordinates.
    cli.run_command(&format!(
        r#"set process -p {NLO_PROCESS} -i NLO kv
            sampling.graphs="summed"
            sampling.orientations="summed"
            sampling.sampling_multichanneling=true
            sampling.sampling_channels="summed"
            sampling.sampling_channel_weight="map_density"
            sampling.coordinate_system="spherical"
            sampling.default_channel_selection=["auto:lmb"]"#,
    ))?;
    let nlo = Run::integrate(
        &mut cli,
        NLO_PROCESS,
        "NLO",
        &workspace("nlo"),
        5002,
        2_000_000,
    )?;
    let combined = lo.electron.plus_independent(nlo.electron);
    println!(
        "NLO: Delta sigma = {:.6} ± {:.6} pb (integral {:.6} ± {:.6}), N_1 = {:.6} ± {:.6}, A_FB^NLO = {:.6} ± {:.6}",
        nlo.electron.denominator,
        nlo.electron.denominator_error(),
        nlo.sigma,
        nlo.sigma_error,
        nlo.electron.numerator,
        nlo.electron.numerator_error(),
        combined.asymmetry(),
        combined.asymmetry_error(),
    );
    assert!(
        (nlo.sigma - DELTA_SIGMA_NLO).abs() <= 3.0 * nlo.sigma_error + 1.0e-4,
        "Delta sigma_NLO = {} ± {} pb, table 1: {DELTA_SIGMA_NLO} pb",
        nlo.sigma,
        nlo.sigma_error,
    );
    assert!(
        (combined.asymmetry() - AFB_NLO).abs() <= 3.0 * combined.asymmetry_error() + 1.0e-4,
        "A_FB^NLO = {} ± {}, table 1: {AFB_NLO}",
        combined.asymmetry(),
        combined.asymmetry_error(),
    );
    // The O(alpha_s) shift of the asymmetry itself is resolved.
    assert!(combined.asymmetry() > lo.electron.asymmetry());
    clean_test(&test_root);
    Ok(())
}
