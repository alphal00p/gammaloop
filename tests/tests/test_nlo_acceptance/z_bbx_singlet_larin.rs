//! The two-loop singlet axial vertex of `Z -> b b~`, the third-generation
//! singlet building block of NNLO `e+ e- -> Z -> b b~`: the `Z` couples to a
//! closed top triangle whose two gluons attach to the open `b` line.
//!
//! Only the `Z t t~`, `t t~ g` and `b b~ g` vertices are allowed, so the
//! generated graphs are the two orientations of the top triangle. Their axial
//! vertex lies on a closed fermion loop: NDR refuses it before any numerator
//! algebra, and NDR-Larin lowers it to Larin's current in the analytic UV
//! counterterms of the triangle and of the enclosing vertex.
//!
//! Every UV counterterm of the triangle forest is independent of the top mass.
//! The bottom triangle is the top one with `a_b = -a_t`, and its vector part
//! cancels between the two orientations, so the anomaly-free doublet sum is
//! `a_t [F(m_t) - F(m_b)]`: the bare difference of the top-triangle integrand
//! at the two masses. It must therefore be finite, nonzero for unequal masses,
//! zero for equal ones, and independent of the UV regulator mass point by
//! point, while each single-mass integrand depends on it through its
//! counterterms.

use std::path::Path;

use color_eyre::Result;
use gammaloop_api::commands::Inspect;
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{CLIState, clean_test, get_test_cli, get_tests_workspace_path};
use gammalooprs::uv::lorentz::UvLorentzScheme;
use spenso::algebra::complex::Complex;

const MZ: f64 = 91.1876;
const MT: f64 = 173.34;
const MB: f64 = 4.89;
const PROCESS: &str = "z_bbx_singlet";
const INTEGRAND: &str = "singlet";
/// Closes the open `b b~` spinor, `Z` Lorentz and color ports into the axial
/// trace `Tr[gamma5 gamma_mu M^mu] delta_c / 3`, nonzero for the axial current.
const AXIAL_PROJECTOR: &str = "'1/3*spenso::g(spenso::cof(3,gammalooprs::hedge(1)),spenso::dind(spenso::cof(3,gammalooprs::hedge(2))))*spenso::gamma5(spenso::bis(4,gammalooprs::hedge(1)),spenso::bis(4,101))*spenso::gamma(spenso::bis(4,101),spenso::bis(4,gammalooprs::hedge(2)),spenso::mink(4,gammalooprs::hedge(0)))'";
/// Two loop momenta at fixed points of momentum space.
const POINTS: [[f64; 6]; 2] = [
    [17.0, -31.0, 43.0, -29.0, 53.0, 71.0],
    [40.0, 25.0, -60.0, 10.0, -35.0, 20.0],
];

fn singlet_cli(test_root: &Path, scheme: UvLorentzScheme) -> Result<CLIState> {
    let mut cli = get_test_cli(None, test_root.join("state"), None, true)?;
    let uv = &mut cli.cli_settings.global.generation.uv;
    uv.lorentz_scheme = scheme;
    uv.vakint.normalization = "MSbar".to_string();
    uv.vakint.additional_normalization = "1".to_string();
    let momentum = (MZ * MZ / 4.0 - MB * MB).sqrt();
    for command in [
        "import model sm-default.json".to_string(),
        "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false".to_string(),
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
momenta = [[{MZ}, 0.0, 0.0, 0.0], [{half}, 0.0, 0.0, {momentum}], "dependent"]
helicities = [1, 1, 1]
'"#,
            half = MZ / 2.0,
        ),
    ] {
        cli.run_command(&command)?;
    }
    Ok(cli)
}

/// Both triangle orientations stay separate graphs: grouping moves a supplied
/// projector between diagram frames as if its half-edges were provisional ones,
/// while it names process legs, and loses the `b~` leg. Without grouping, the
/// color filter removes the vanishing `Z g` mixing graphs instead.
fn generate(cli: &mut CLIState) -> Result<()> {
    cli.run_command(&format!(
        "generate amp z > b b~ [{{2}}] --allowed-vertex-interactions V_144 V_137 V_76 --numerator-grouping no_grouping --filter-zero-color --global-prefactor-projector {AXIAL_PROJECTOR} -p {PROCESS} -i {INTEGRAND}"
    ))
}

fn inspect(cli: &mut CLIState, point: &[f64]) -> Result<Complex<f64>> {
    Inspect {
        process: Some(ProcessRef::Unqualified(PROCESS.to_string())),
        integrand_name: Some(INTEGRAND.to_string()),
        point: point.to_vec(),
        momentum_space: true,
        ..Default::default()
    }
    .run(&mut cli.state)
    .map(|(_, value)| value)
}

/// The top-triangle integrand at `points` for top mass `mass` and UV mass `m_uv`.
fn integrand(cli: &mut CLIState, mass: f64, m_uv: f64) -> Result<Vec<Complex<f64>>> {
    cli.run_command(&format!("set model MT={mass}"))?;
    cli.run_command(&format!(
        "set process -p {PROCESS} -i {INTEGRAND} kv general.m_uv={m_uv}"
    ))?;
    POINTS.iter().map(|point| inspect(cli, point)).collect()
}

fn scale(value: Complex<f64>) -> f64 {
    value.re.abs().max(value.im.abs())
}

#[test]
fn z_bbx_singlet_triangle_needs_ndr_larin_and_its_doublet_is_uv_finite() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_root = get_tests_workspace_path().join("z_bbx_singlet_larin");
    clean_test(&test_root);

    let mut ndr = singlet_cli(&test_root.join("ndr"), UvLorentzScheme::Ndr)?;
    let refusal = generate(&mut ndr).expect_err("NDR must refuse the closed axial triangle");
    let message = format!("{refusal:?}");
    assert!(
        message.contains("closed fermion loop") && message.contains("ndr_larin"),
        "the refusal must name the closed loop and the NDR-Larin scheme: {message}"
    );
    drop(ndr);

    let mut cli = singlet_cli(&test_root.join("ndr_larin"), UvLorentzScheme::NdrLarin)?;
    generate(&mut cli)?;
    let mut doublets = Vec::new();
    for m_uv in [MZ, 3.0 * MZ] {
        let top = integrand(&mut cli, MT, m_uv)?;
        let bottom = integrand(&mut cli, MB, m_uv)?;
        let repeated = integrand(&mut cli, MT, m_uv)?;
        for ((top, bottom), repeated) in top.iter().zip(&bottom).zip(&repeated) {
            println!("m_uv = {m_uv}: F(m_t) = {top:e}, F(m_b) = {bottom:e}");
            for value in [top, bottom] {
                assert!(
                    value.re.is_finite() && value.im.is_finite() && scale(*value) > 0.0,
                    "the subtracted singlet integrand must be finite and nonzero: {value:e}"
                );
            }
            assert!(
                scale(top - repeated) <= 1.0e-12 * scale(*top),
                "equal masses must cancel exactly: {top:e} vs {repeated:e}"
            );
        }
        doublets.push((top, bottom));
    }
    let [(top, bottom), (top_shifted, bottom_shifted)] = doublets.as_slice() else {
        unreachable!("two UV masses");
    };
    for index in 0..POINTS.len() {
        let doublet = top[index] - bottom[index];
        let shifted = top_shifted[index] - bottom_shifted[index];
        println!("doublet difference: {doublet:e} at m_uv = MZ, {shifted:e} at m_uv = 3 MZ");
        assert!(
            scale(doublet) > 1.0e-6 * scale(top[index]),
            "unequal masses leave a nonzero doublet difference: {doublet:e}"
        );
        assert!(
            scale(top[index] - top_shifted[index]) > 1.0e-6 * scale(top[index]),
            "each single-mass integrand depends on the UV mass through its counterterms"
        );
        assert!(
            scale(doublet - shifted) <= 1.0e-9 * scale(doublet),
            "the doublet difference is independent of the UV mass: {doublet:e} vs {shifted:e}"
        );
    }
    clean_test(&test_root);
    Ok(())
}
