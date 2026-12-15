//! Smooth-reference Legendre moments of `e+ e- -> Z* -> b b~` at NLO, with the NDR open-line
//! `gamma5`, the on-shell bottom mass and soft-pinch-damped counterterms of the thresholds
//! that are cuts.

use std::array;
use std::fs;
use std::path::Path;

use color_eyre::Result;
use color_eyre::eyre::eyre;
use gammaloop_api::commands::Inspect;
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{
    CLIState, SERIAL_TEST_LOCK, clean_test, get_tests_workspace_path,
};
use gammalooprs::uv::lorentz::UvLorentzScheme;
use serde_json::Value;

use crate::massive_quark_pair::{self, DoubleTriangle};

const PROCESS: &str = "epem_z_bbx_nlo_smooth_moments";
const BOTTOM_PDG: isize = 5;
const Z_PDG: isize = 23;
const E_CM: f64 = 200.0;
const Z_MASS: f64 = 91.188;
/// The Legendre moments `P_0`, `P_1` and `P_2` of the bottom angle against the electron.
const MOMENTS: usize = 3;
const OBSERVABLE: &str = "b_legendre";

/// Beams along `z`, the three Legendre moments as one moments observable that is also the
/// smooth reference observable, and a double-precision check under rotations about `x` and `y`.
fn set_runtime(cli: &mut CLIState) -> Result<()> {
    let beam = E_CM / 2.0;
    cli.run_command(&format!(
        r#"set process -p {PROCESS} string '
            [kinematics]
            e_cm = {E_CM}

            [kinematics.externals]
            type = "constant"

            [kinematics.externals.data]
            momenta = [
                [{beam}, 0.0, 0.0, {beam}],
                [{beam}, 0.0, 0.0, -{beam}],
            ]
            helicities = ["summed_averaged", "summed_averaged"]

            [general]
            mu_r = {Z_MASS}
            m_uv = {Z_MASS}
            renormalization_localization_scale = {Z_MASS}
            generate_events = true

            [quantities.{OBSERVABLE}]
            type = "particle"
            pdgs = [{BOTTOM_PDG}]
            computation = "moments"
            quantity = "CosTheta"
            beam_pdg = 11
            moments = {{ basis = "legendre", degree = 2 }}

            [observables.{OBSERVABLE}]
            quantity = "{OBSERVABLE}"
            domain = {{ type = "moments" }}
            covariance = {{ type = "full" }}

            [subtraction.smooth_reference]
            observable = "{OBSERVABLE}"

            [[stability.rotation_axis]]
            type = "x"
            [[stability.rotation_axis]]
            type = "y"

            [[stability.levels]]
            precision = "Double"
            required_precision_for_re = 1.0e-5
            required_precision_for_im = 1.0e-5
            escalate_for_large_weight_threshold = -1.0
        '"#,
    ))?;
    Ok(())
}

/// The smooth bins of one momentum-space point, and the stability status of its evaluation.
struct Probe {
    integrand: [f64; 2],
    moments: [[f64; 2]; MOMENTS],
    stable: bool,
}

impl Probe {
    fn inspect(
        cli: &mut CLIState,
        graph_id: Option<usize>,
        point: &[f64],
        json_output: &Path,
    ) -> Result<Self> {
        Inspect {
            process: Some(ProcessRef::Unqualified(PROCESS.to_string())),
            integrand_name: Some("NLO".to_string()),
            point: point.to_vec(),
            momentum_space: true,
            graph_id,
            json_output: Some(json_output.to_path_buf()),
            ..Default::default()
        }
        .run(&mut cli.state)?;
        let report: Value = serde_json::from_str(&fs::read_to_string(json_output)?)?;
        let evaluation = &report["evaluation"];
        let complex = |value: &Value| -> Result<[f64; 2]> {
            let part = |name| {
                value[name]
                    .as_f64()
                    .ok_or_else(|| eyre!("expected a real {name} part: {value}"))
            };
            Ok([part("re")?, part("im")?])
        };
        let bins = evaluation["smooth_bins"]["bins"]
            .as_array()
            .ok_or_else(|| eyre!("the evaluation reports no smooth bins: {evaluation}"))?
            .iter()
            .map(complex)
            .collect::<Result<Vec<_>>>()?;
        // The moments domain has no underflow or overflow, which stay zero.
        if bins.len() != MOMENTS + 2 || bins[MOMENTS..] != [[0.0; 2]; 2] {
            return Err(eyre!(
                "expected {MOMENTS} moments and two empty bins: {bins:?}"
            ));
        }
        let statuses = evaluation["evaluation_metadata"]["stability_results"]
            .as_array()
            .ok_or_else(|| eyre!("the evaluation reports no stability results: {evaluation}"))?;
        Ok(Self {
            integrand: complex(&evaluation["integrand_result"])?,
            moments: array::from_fn(|moment| bins[moment]),
            stable: !statuses.is_empty()
                && statuses
                    .iter()
                    .all(|result| result["status"].get("Stable").is_some()),
        })
    }

    fn magnitude(&self, moment: usize) -> f64 {
        let [re, im] = self.moments[moment];
        re.hypot(im)
    }
}

/// `delta |M_k|` of the double triangle along a ray approaching its hard threshold.
fn threshold_scan(
    cli: &mut CLIState,
    triangle: &DoubleTriangle,
    subtract: bool,
    json_output: &Path,
) -> Result<Vec<[f64; MOMENTS]>> {
    const DELTAS: [f64; 3] = [1.0e-2, 1.0e-3, 1.0e-4];
    cli.run_command(&format!(
        "set process -p {PROCESS} -i NLO kv subtraction.disable_threshold_subtraction={}",
        !subtract,
    ))?;
    let p = [30.0, 0.0, 50.0];
    let p_norm = p.iter().map(|x| x * x).sum::<f64>().sqrt();
    let direction = {
        let v = [-20.0, 25.0, -40.0];
        let norm = v.iter().map(|x: &f64| x * x).sum::<f64>().sqrt();
        v.map(|x| x / norm)
    };
    DELTAS
        .iter()
        .map(|&delta| {
            let q = direction.map(|x| p_norm * (1.0 + delta) * x);
            let probe = Probe::inspect(
                cli,
                Some(triangle.graph_id),
                &triangle.loop_momenta(p, q),
                json_output,
            )?;
            Ok(array::from_fn(|moment| delta * probe.magnitude(moment)))
        })
        .collect()
}

/// The NLO `e+ e- -> Z* -> b b~(g)` supergraphs generate with the NDR axial vertex and the
/// OS bottom mass, and evaluate the three Legendre moments in one smooth-reference pass:
/// finite, stable under the stability rotations, with the primary integrand equal to `P_0`.
/// On the Z double triangle `|q| = |p|` puts the one-loop side of both two-body cuts on its
/// `b b~` threshold at different bottom angles. Without counterterms the poles of the two cuts
/// cancel in `P_0` only; the weighted counterterms cancel them in all three moments, and
/// leave `P_0` untouched because its weight `O_c - O_ref` vanishes exactly.
#[test]
fn epem_z_bbx_nlo_smooth_moments_cancel_the_cut_threshold_pole() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const POINTS: [[f64; 6]; 2] = [
        [17.0, -31.0, 43.0, -29.0, 53.0, 71.0],
        [40.0, 25.0, -60.0, 10.0, -35.0, 20.0],
    ];
    let test_root = get_tests_workspace_path().join("epem_z_bbx_nlo_smooth_moments");
    clean_test(&test_root);
    let mut cli = massive_quark_pair::nlo_cli(&test_root, BOTTOM_PDG, UvLorentzScheme::Ndr)?;
    cli.run_command("set model WZ=0.0")?;
    // Smooth reference subtraction weights the counterterms of thresholds that are cuts.
    massive_quark_pair::subtract_cut_thresholds(&mut cli);
    cli.run_command(&format!(
        r#"generate xs e+ e- > b b~ | e+ e- b b~ g ghG ghG~ z QCD^2==2 QED^2==4 [{{{{2}}}} QCD=1]
            --numerator-grouping group_identical_graphs_up_to_scalar_rescaling
            --symmetrize-left-right-states true
            -p {PROCESS} -i NLO --only-diagrams"#,
    ))?;
    cli.run_command(&format!("generate existing -p {PROCESS} -i NLO"))?;
    let triangle = DoubleTriangle::resolve(&cli, PROCESS, BOTTOM_PDG, Z_PDG)?;
    set_runtime(&mut cli)?;
    let json_output = test_root.join("inspect.json");

    for point in POINTS {
        let probe = Probe::inspect(&mut cli, None, &point, &json_output)?;
        println!(
            "Z* -> b b~ smooth moments at {point:?}: {:?}, integrand {:?}",
            probe.moments, probe.integrand
        );
        let scale = (0..MOMENTS)
            .map(|moment| probe.magnitude(moment))
            .fold(0.0, f64::max);
        assert!(
            scale.is_finite() && scale > 0.0,
            "the summed smooth moments must be finite and nonzero: {:?}",
            probe.moments,
        );
        assert!(
            probe.stable,
            "the smooth moments must pass the rotation check at {point:?}"
        );
        for part in 0..2 {
            assert!(
                (probe.integrand[part] - probe.moments[0][part]).abs() <= 1.0e-12 * scale,
                "the default primary is P_0: {:?} vs {:?}",
                probe.integrand,
                probe.moments[0],
            );
        }
    }

    let unsubtracted = threshold_scan(&mut cli, &triangle, false, &json_output)?;
    println!("without counterterms: delta |M_k| = {unsubtracted:?}");
    // P_1 approaches its pole residue; P_2 keeps a pole whose finite part still shows at
    // these distances, so it falls well short of the decade of a finite moment.
    let pole = unsubtracted[2][1];
    assert!(
        pole > 0.0 && (unsubtracted[1][1] - pole).abs() <= 2.0e-2 * pole,
        "without counterterms delta |M_1| must approach the pole residue: {unsubtracted:?}",
    );
    assert!(
        unsubtracted[2][2] >= 0.5 * unsubtracted[1][2],
        "without counterterms delta |M_2| must approach a pole: {unsubtracted:?}",
    );
    let subtracted = threshold_scan(&mut cli, &triangle, true, &json_output)?;
    println!("with counterterms: delta |M_k| = {subtracted:?}");
    for moment in 0..MOMENTS {
        let scaled = subtracted
            .iter()
            .map(|deltas| deltas[moment])
            .collect::<Vec<_>>();
        assert!(
            scaled.iter().all(|value| value.is_finite())
                && scaled[2] <= 1.0e-2 * pole
                && (scaled[2] <= 1.0e-12 * pole || scaled[2] <= 2.0e-2 * scaled[0]),
            "the counterterms leave a threshold pole in moment {moment}: {scaled:?}",
        );
    }
    for (subtracted, unsubtracted) in subtracted.iter().zip(&unsubtracted) {
        assert!(
            (subtracted[0] - unsubtracted[0]).abs() <= 1.0e-12 * unsubtracted[0],
            "the counterterm weights of P_0 vanish: {subtracted:?} vs {unsubtracted:?}",
        );
    }
    clean_test(&test_root);
    Ok(())
}
