//! A numerator of the model file that is not read stops a graph before anything is calculated with it.

use super::*;
use feynkit_model::Model;
use gammaloop_integration_tests::SERIAL_TEST_LOCK;
use gammalooprs::utils::GS;
use std::fs;
use symbolica::atom::{Atom, AtomCore, Symbol};

/// A vacuum graph with one line of the electron and one of the muon.
const RING: &str = r#"import graphs --inline-dot """digraph ring {
    projector=1; num=1; overall_factor=1;
    a [num="spenso::g(spenso::bis(4,gammalooprs::hedge(0,1)),spenso::bis(4,gammalooprs::hedge(3,1)))"];
    b [num="spenso::g(spenso::bis(4,gammalooprs::hedge(1,1)),spenso::bis(4,gammalooprs::hedge(2,1)))"];
    a:0 -> b:1 [id=0 lmb_id=0 particle="e-"]; b:2 -> a:3 [id=1 particle="mu-"];
}""" -p ring -i i -o"#;

/// Its pole, with these names for the two masses in the numerators of the Standard Model file.
fn pole(scheme: &str, masses: [&str; 2]) -> Result<Atom> {
    let name = format!("unread_numerator_{scheme}");
    let root = get_tests_workspace_path().join(&name);
    clean_test(&root);
    fs::create_dir_all(&root)?;
    let mut model = serde_json::to_value(Model::standard_model())?;
    let leptons = [("e-", "Me"), ("e+", "Me"), ("mu-", "MM"), ("mu+", "MM")];
    for propagator in model["propagators"].as_array_mut().unwrap() {
        let index = (leptons.iter()).position(|(particle, _)| propagator["particle"] == *particle);
        if let Some(index) = index {
            let numerator = propagator["numerator"].as_str().unwrap();
            assert!(numerator.contains(leptons[index].1));
            let numerator = numerator.replace(leptons[index].1, masses[index / 2]);
            propagator["numerator"] = numerator.into();
        }
    }
    let file = root.join("model.json");
    fs::write(&file, model.to_string())?;
    let mut cli = get_test_cli(None, root.join("state"), Some(name), true)?;
    run_commands(
        &mut cli,
        &[
            &format!("import model {}", file.display()),
            &format!("set global kv global.generation.uv.lorentz_scheme={scheme}"),
            RING,
        ],
    )?;
    let command = Renormalize {
        process: Some(ProcessRef::Unqualified("ring".to_owned())),
        integrand_name: Some("i".to_owned()),
        ..Default::default()
    };
    let mut parts = command.run(&mut cli.state, &cli.cli_settings)?;
    assert_eq!(parts.len(), 1);
    clean_test(&root);
    Ok(parts.remove(0))
}

/// With `Mass(id)` for both masses, the pole had one symbol for the two: `Mass(id)^2` in place of the product of the masses.
fn check(scheme: &str) -> Result<()> {
    let [electron, muon] = ["Me", "MM"].map(|mass| Atom::from(UFOSymbol::from(mass)));
    let sum = &electron * &muon + electron.pow(2) + muon.pow(2);
    let expected =
        Atom::i() / Atom::num(4) * sum / (Atom::var(Symbol::PI).pow(2) * Atom::var(GS.dim_epsilon));
    let found = pole(scheme, ["Me", "MM"])?;
    assert!((&found - expected).expand().is_zero(), "{found}");

    let error = match pole(scheme, ["Mass(id)"; 2]) {
        Ok(pole) => panic!("not refused: {pole}"),
        Err(error) => format!("{error:#}"),
    };
    assert!(
        error.contains("of the particle 'e-' has 'Mass(id)'"),
        "{error}"
    );
    Ok(())
}

#[test]
fn a_numerator_that_is_not_read_stops_a_calculation_with_one_lorentz_space() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    check("conventional")
}

#[test]
fn a_numerator_that_is_not_read_stops_a_calculation_with_split_lorentz_spaces() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    check("bmhv")
}
