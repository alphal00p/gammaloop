//! Lorentz schemes of the axial QCD vertex in `e+ e- -> gamma/Z -> t t~` at NLO.

use std::path::Path;

use color_eyre::Result;
use gammaloop_api::commands::Inspect;
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{
    CLIState, SERIAL_TEST_LOCK, clean_test, get_example_cli, get_tests_workspace_path,
};
use gammalooprs::settings::global::VectorPolarizationSumGauge;
use gammalooprs::uv::lorentz::UvLorentzScheme;
use gammalooprs::uv::settings::{ApproximationType, FinalIntegrandDimension};
use gammalooprs::uv::{CTIdentifier, CTRenormalizationRule};
use which::which;

/// The renormalization scale: the Z mass.
const MU_R: f64 = 91.188;

fn set_runtime(cli: &mut CLIState, process: &str, e_cm: f64) -> Result<()> {
    let beam = e_cm / 2.0;
    // `e+ e- > ...` lists the positron first; it moves along +z.
    let mu_r = MU_R;
    cli.run_command(&format!(
        r#"set process -p {process} string '
            [kinematics]
            e_cm = {e_cm}

            [kinematics.externals]
            type = "constant"

            [kinematics.externals.data]
            momenta = [
                [{beam}, 0.0, 0.0, {beam}],
                [{beam}, 0.0, 0.0, -{beam}],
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
        '"#,
    ))?;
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
    // A vanishing width keeps the tree-level Ward identities exact.
    cli.run_command("set model WZ=0")?;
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
        set_runtime(&mut cli, &process, E_CM)?;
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
