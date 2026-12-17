//! The two-loop `Z g g` triangle with a gluon across its axial vertex, the
//! smallest singlet amplitude that needs Larin's finite non-singlet
//! renormalization of a closed axial current.
//!
//! The one-loop vertex subgraph around the `Z` is cut open from the quark loop,
//! which its enclosing two-loop subgraph closes: NDR refuses the latter, and
//! NDR-Larin reduces both with one Larin current. The complete forest is either
//! projected from local 4D counterterms or built in 3D, and evaluated. Every
//! divergent limit of the subtracted integrand must fall off, for the vertex
//! alone and for both loops, which the integrated counterterm of the vertex,
//! reinserted into the triangle, only does if its Larin tensor is evaluated
//! and subtracted consistently. The restored vertex multiplies the mass-dependent
//! one-loop triangle, so the anomaly-free doublet difference `F(m_t) - F(m_b)`
//! must not vanish.

use std::path::Path;

use color_eyre::Result;
use gammaloop_api::commands::Inspect;
use gammaloop_api::commands::Profile;
use gammaloop_api::commands::profile::UltraVioletProfile;
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{CLIState, clean_test, get_test_cli, get_tests_workspace_path};
use gammalooprs::uv::lorentz::UvLorentzScheme;
use spenso::algebra::complex::Complex;

const MZ: f64 = 91.1876;
const MT: f64 = 173.34;
const MB: f64 = 60.0;
const PROCESS: &str = "z_gg_current_correction";
const INTEGRAND: &str = "singlet";
/// The corrected top loop between transverse gluons of one color.
const GRAPH: &str = r#"digraph z_gg_current_correction {
    projector = "1/8*spenso::g(spenso::coad(8,gammalooprs::hedge(1)),spenso::coad(8,gammalooprs::hedge(2)))*gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0)))*gammalooprs::ϵbar(1,spenso::mink(4,gammalooprs::hedge(1)))*gammalooprs::ϵbar(2,spenso::mink(4,gammalooprs::hedge(2)))"
    ext [style=invis]
    ext -> tz:0 [id=0 particle=Z]
    ta:1 -> ext [id=1 particle=g]
    tb:2 -> ext [id=2 particle=g]
    ta:3 -> tb:4 [id=3 particle=t lmb_id=0]
    tb:5 -> tc:6 [id=4 particle=t]
    tc:7 -> tz:8 [id=5 particle=t lmb_id=1]
    tz:9 -> td:10 [id=6 particle=t]
    td:11 -> ta:12 [id=7 particle=t]
    tc:13 -> td:14 [id=8 particle=g]
}"#;
/// Two loop momenta at fixed points of momentum space.
const POINTS: [[f64; 6]; 2] = [
    [17.0, -31.0, 43.0, -29.0, 53.0, 71.0],
    [40.0, 25.0, -60.0, 10.0, -35.0, 20.0],
];

fn cli(test_root: &Path, scheme: UvLorentzScheme, projected: bool) -> Result<CLIState> {
    let mut cli = get_test_cli(None, test_root.join("state"), None, true)?;
    let uv = &mut cli.cli_settings.global.generation.uv;
    uv.lorentz_scheme = scheme;
    uv.local_uv_cts_from_expanded_4d_integrands = projected;
    uv.vakint.normalization = "MSbar".to_string();
    uv.vakint.additional_normalization = "1".to_string();
    for command in [
        "import model sm-default.json".to_string(),
        format!("set global kv global.generation.explicit_orientation_sum_only={projected} global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false"),
        "set global kv global.generation.threshold_subtraction.enable_thresholds=false global.generation.uv.subtract_uv=true global.generation.uv.generate_integrated=true global.generation.uv.softct=false".to_string(),
        format!(
            r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
mu_r = {MZ}
m_uv = {MZ}
renormalization_localization_scale = {MZ}
[subtraction]
disable_threshold_subtraction = true
[sampling]
graphs = "summed"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
[kinematics]
e_cm = {MZ}
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[{energy}, 10.0, 20.0, 5.0], [40.0, 24.0, 0.0, 32.0], "dependent"]
helicities = [1, 1, 1]
'"#,
            energy = (MZ * MZ + 525.0).sqrt(),
        ),
    ] {
        cli.run_command(&command)?;
    }
    Ok(cli)
}

fn generate(cli: &mut CLIState) -> Result<()> {
    cli.run_command(&format!(
        "import graphs --inline-dot \"\"\"{GRAPH}\"\"\" -p {PROCESS} -i {INTEGRAND}"
    ))?;
    cli.run_command("generate")
}

/// The integrand at the fixed points for the loop mass `mass`.
fn integrand(cli: &mut CLIState, mass: f64) -> Result<Vec<Complex<f64>>> {
    cli.run_command(&format!("set model MT={mass}"))?;
    POINTS
        .iter()
        .map(|point| {
            Inspect {
                process: Some(ProcessRef::Unqualified(PROCESS.to_string())),
                integrand_name: Some(INTEGRAND.to_string()),
                point: point.to_vec(),
                momentum_space: true,
                ..Default::default()
            }
            .run(&mut cli.state)
            .map(|(_, value)| value)
        })
        .collect()
}

fn scale(value: Complex<f64>) -> f64 {
    value.re.abs().max(value.im.abs())
}

/// Generates the restored forest on one local UV route and checks its values and
/// its ultraviolet limits.
fn assert_uv_finite_and_survives_the_doublet(route: &str, projected: bool) -> Result<()> {
    let test_root = get_tests_workspace_path().join(format!("{PROCESS}_{route}"));
    clean_test(&test_root);
    let mut cli = cli(&test_root, UvLorentzScheme::NdrLarin, projected)?;
    generate(&mut cli)?;
    let top = integrand(&mut cli, MT)?;
    let bottom = integrand(&mut cli, MB)?;
    for (top, bottom) in top.iter().zip(&bottom) {
        println!("{route}: F(m_t) = {top:e}, F(m_b) = {bottom:e}");
        for value in [top, bottom] {
            assert!(
                value.re.is_finite() && value.im.is_finite() && scale(*value) > 0.0,
                "{route}: the subtracted integrand must be finite and nonzero: {value:e}"
            );
        }
        assert!(
            scale(top - bottom) > 1.0e-6 * scale(*top),
            "{route}: the doublet difference must not vanish: {top:e} vs {bottom:e}"
        );
    }
    cli.run_command(&format!("set model MT={MT}"))?;
    let verdict = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified(PROCESS.to_string())),
        integrand_name: Some(INTEGRAND.to_string()),
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv()
    .pass_fail(-0.9);
    println!("{route}: {verdict}");
    assert!(verdict.total > 0, "{route}: the profile covers no limit");
    assert_eq!(verdict.failed, 0, "{route}: {verdict}");
    clean_test(&test_root);
    Ok(())
}

#[test]
fn z_gg_current_correction_is_refused_by_ndr() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_root = get_tests_workspace_path().join(format!("{PROCESS}_ndr"));
    clean_test(&test_root);
    let mut cli = cli(&test_root, UvLorentzScheme::Ndr, true)?;
    let refusal = generate(&mut cli).expect_err("NDR must refuse the closed axial loop");
    let message = format!("{refusal:?}");
    assert!(message.contains("closed fermion loop"), "{message}");
    clean_test(&test_root);
    Ok(())
}

#[test]
fn z_gg_current_correction_survives_the_doublet_with_projected_4d_counterterms() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    assert_uv_finite_and_survives_the_doublet("projected_4d", true)
}

#[test]
fn z_gg_current_correction_survives_the_doublet_with_direct_3d_counterterms() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    assert_uv_finite_and_survives_the_doublet("direct_3d", false)
}
