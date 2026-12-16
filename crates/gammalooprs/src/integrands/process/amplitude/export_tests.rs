use std::env;
use std::fs;
use std::io::Cursor;
use std::sync::Arc;

use color_eyre::Result;
use rug::Rational;
use symbolica::state::State;

use super::{
    AmplitudeIntegrand, STANDALONE_EVALUATORS_VERSION, StandaloneEvaluatorArchive,
    standalone_rust_script,
};
use crate::graph::Graph;
use crate::initialisation;
use crate::integrands::process::{GenericEvaluatorFloat, ProcessIntegrand};
use crate::model::Model;
use crate::momentum::sample::MomentumSample;
use crate::momentum::{ExternalMomenta, ThreeMomentum};
use crate::processes::{
    Amplitude, StandaloneDataFormat, StandaloneExportMode, StandaloneExportSettings,
    StandaloneNumericTarget,
};
use crate::settings::runtime::kinematic::Externals;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{self, ArbPrec, F, f128};
use crate::{DependentMomentaConstructor, GammaLoopContextContainer};

fn three_leg_bubble() -> Result<(Arc<Model>, ProcessIntegrand)> {
    initialisation::test_initialise()?;
    let model = Arc::new(utils::load_generic_model("scalars"));
    let graphs = Graph::unit_numerator_fixtures(
        r#"digraph three_leg_bubble {
            node [num=1]; edge [num=1 particle=scalar_2];
            a [style=invis]; b [style=invis]; c [style=invis];
            a -> A:0 [id=2,particle=scalar_1]; b -> A:1 [id=3,particle=scalar_1];
            B:2 -> c [id=4,particle=scalar_1];
            A -> B [id=0,lmb_id=0,mass=2]; A -> B [id=1,mass=2];
        }"#,
        &model,
    )?;
    let global: GlobalSettings = toml::from_str(
        r#"
[generation.medium]
mode = "thermodynamic_equilibrium"
[generation.uv]
subtract_uv = false
generate_integrated = false
[generation.threshold_subtraction]
enable_thresholds = false
[generation.evaluator]
compile = false
store_atom = true
"#,
    )?;
    let settings: RuntimeSettings = toml::from_str(
        r#"
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[1.0,0.0,0.0,0.0],[0.0,0.0,0.0,0.0],"dependent"]
helicities = [0,0,0]
"#,
    )?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let mut amplitude = Amplitude::from_graph_list("three_leg_bubble", graphs)?;
    amplitude.preprocess(&model, &global.generation, &(&settings).into(), &pool)?;
    amplitude.build_integrand(
        &model,
        "three_leg_bubble",
        &global,
        (&settings).into(),
        &pool,
    )?;
    let mut runtime = amplitude.integrand.take().unwrap();
    let Externals::Constant { momenta, .. } = &mut runtime.get_mut_settings().kinematics.externals;
    momenta[0] = ExternalMomenta::ComplexEnergy(([F(1.0), F(1e16)], F(0.0), F(0.0), F(0.0)));
    momenta[1] = ExternalMomenta::ComplexEnergy(([F(0.0), F(0.1)], F(0.0), F(0.0), F(0.0)));
    Ok((model, runtime))
}

#[test]
fn complex_external_energy_export_and_reload() -> Result<()> {
    let (model, mut runtime) = three_leg_bubble()?;
    let ProcessIntegrand::Amplitude(amp) = &runtime else {
        unreachable!()
    };
    let term = &amp.data.graph_terms[0];
    let slot = term.param_builder.pairs.external_energies.value_range.end - 1;
    let exact = Rational::from(10_000_000_000_000_000_i64) + Rational::from((1, 10));
    let dir = env::temp_dir().join(format!("gammaloop-energy-export-{}", rand::random::<u64>()));
    fs::create_dir(&dir)?;
    for (precision, expected) in [
        (
            StandaloneNumericTarget::Quad,
            F::<f128>::from_settings_rational(&exact).to_string(),
        ),
        (
            StandaloneNumericTarget::Arb,
            F::<ArbPrec>::from_settings_rational(&exact).to_string(),
        ),
    ] {
        let export = StandaloneExportSettings {
            precision,
            mode: StandaloneExportMode::Rust,
            format: StandaloneDataFormat::Json,
        };
        runtime.export_standalone(&dir, &export)?;
        let archive: StandaloneEvaluatorArchive<(), String> =
            serde_json::from_reader(fs::File::open(dir.join("standalone_evaluators.json"))?)?;
        let stack = archive.graph_terms[0]
            .original_integrand
            .values()
            .next()
            .unwrap();
        assert_eq!(stack.representative_input[slot].im, expected);
    }
    runtime.warm_up(&model)?;
    let ProcessIntegrand::Amplitude(amp) = &runtime else {
        unreachable!()
    };
    let saved = dir.join("saved");
    fs::create_dir(&saved)?;
    amp.save(&saved, true)?;
    let mut symbols = Vec::new();
    State::export(&mut symbols)?;
    let state_map = State::import(&mut Cursor::new(symbols), None)?;
    let context = GammaLoopContextContainer {
        model: &model,
        state_map: &state_map,
    };
    let mut loaded = AmplitudeIntegrand::load(&saved, context)?;
    // Exercise the decoded builder directly, without an export or a second warm-up.
    let check_restored = |loaded: &mut AmplitudeIntegrand| -> Result<()> {
        let external = &loaded.settings.kinematics.externals;
        let sample = MomentumSample::new(
            vec![ThreeMomentum::default()].into_iter().collect(),
            0,
            external,
            0,
            F::<ArbPrec>::from_f64(1.0),
            DependentMomentaConstructor::Amplitude(&loaded.data.external_signature),
            None,
        )?;
        let term = &mut loaded.data.graph_terms[0];
        let params = ArbPrec::get_parameters(
            &mut term.param_builder,
            (false, false),
            &term.graph,
            &sample,
            external.get_helicities(),
            &loaded.settings.additional_params(),
            None,
            None,
            None,
        );
        assert_eq!(
            params.as_slice()[slot].im,
            F::from_settings_rational(&exact)
        );
        Ok(())
    };
    check_restored(&mut loaded)?;
    let bytes = bincode::encode_to_vec(&runtime, bincode::config::standard())?;
    let (ProcessIntegrand::Amplitude(mut decoded), _): (ProcessIntegrand, usize) =
        bincode::decode_from_slice_with_context(&bytes, bincode::config::standard(), context)?
    else {
        unreachable!()
    };
    check_restored(&mut decoded)?;

    runtime.get_mut_settings().general.generate_events = true;
    let export = StandaloneExportSettings {
        precision: StandaloneNumericTarget::Double,
        mode: StandaloneExportMode::Rust,
        format: StandaloneDataFormat::Json,
    };
    let error = runtime.export_standalone(&dir, &export).unwrap_err();
    assert!(error.to_string().contains("events"), "{error}");
    fs::remove_dir_all(dir)?;
    Ok(())
}

#[test]
fn complex_external_energy_rewarm_checks_updated_real_momenta() -> Result<()> {
    let (model, mut runtime) = three_leg_bubble()?;
    runtime.warm_up(&model)?;
    // The finite-medium bubble has an identically zero mixed-sign denominator only
    // at the real origin. Re-warming must validate both parts of the edited point.
    let Externals::Constant { momenta, .. } = &mut runtime.get_mut_settings().kinematics.externals;
    momenta[0] = [F(0.0); 4].into();
    momenta[1] = [F(0.0); 4].into();
    let error = runtime.warm_up(&model).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("vanishes for every loop momentum"),
        "{error}"
    );
    Ok(())
}

#[test]
fn generated_standalone_loader_tracks_threshold_archive_version_and_fields() {
    let script = standalone_rust_script();
    assert!(script.contains("symbolica = { version = \"=3.0.1\""));
    assert!(script.contains(&format!(
        "const STANDALONE_EVALUATORS_VERSION: u32 = {STANDALONE_EVALUATORS_VERSION};"
    )));
    for field in [
        "threshold_counterterms_are_variants",
        "threshold_variants",
        "threshold_multipliers",
        "metadata_registry",
    ] {
        assert!(script.contains(field), "standalone loader omits {field}");
    }
}
