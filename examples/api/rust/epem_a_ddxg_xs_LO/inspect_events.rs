#!/usr/bin/env rust-script
//! ```cargo
//! [dependencies]
//! color-eyre = "0.6"
//! ndarray = "0.17"
//! gammaloop-api = { path = "../../../../crates/gammaloop-api", default-features = false, features = ["cli"] }
//! gammalooprs = { path = "../../../../crates/gammalooprs" }
//!
//! # Symbolica, Graphica, and Numerica use their published 3.0 releases.
//! #graphica = { git = "https://github.com/benruijl/symbolica", branch = "dev" }
//! #numerica = { git = "https://github.com/benruijl/symbolica", branch = "dev" }
//! #symbolica = { git = "https://github.com/benruijl/symbolica", branch = "dev" }
//!
//! ```
//!
//! Run from the repository root with `rust-script`, for example:
//! `SYMBOLICA_LICENSE=... EXTRA_MACOS_LIBS_FOR_GNU_GCC=T rust-script --debug examples/api/rust/epem_a_ddxg_xs_LO/inspect_events.rs`
//!
//! This library example uses your runtime Symbolica license, not the CLI's OEM
//! token. Add `--force` after dependency changes to refresh rust-script's cache.

use std::{env, path::PathBuf};

use color_eyre::Result;
use gammaloop_api::{
    StateLoadOption,
    commands::evaluate_samples::{
        EvaluateSamples, EvaluateSamplesPrecise, evaluate_sample, evaluate_sample_precise,
    },
    state::CommandHistory,
};
use ndarray::{Array2, arr2};

fn example_dir() -> Result<PathBuf> {
    Ok(PathBuf::from(file!())
        .canonicalize()?
        .parent()
        .unwrap()
        .to_path_buf())
}

fn main() -> Result<()> {
    let example_dir = example_dir()?;
    let run_card = example_dir.join("run.toml");
    let state_dir = example_dir.join("state");

    let mut loaded = StateLoadOption {
        clean_state: true,
        boot_commands_path: Some(run_card),
        state_folder: Some(state_dir),
        ..StateLoadOption::default()
    }
    .load()?;

    // The example card ships a small block of `display quantities`,
    // `display observables`, and `display selectors` commands. Run it through
    // the CLI session before switching to the lower-level evaluation APIs.
    {
        let mut session = loaded.cli_session();
        let _ = session.execute_command(CommandHistory::from_raw_string(
            "run display_named_settings_examples",
        )?)?;
    }

    let single_point: Array2<f64> = arr2(&[[0.17, 0.31, 0.53, 0.23, 0.41, 0.67]]);
    let single_result = evaluate_sample(
        &mut loaded.state,
        &EvaluateSamples {
            process_id: None,
            integrand_name: None,
            use_arb_prec: false,
            minimal_output: false,
            return_generated_events: Some(true),
            momentum_space: false,
            points: single_point.view(),
            integrator_weights: None,
            discrete_dims: None,
            graph_names: None,
            orientations: None,
        },
    )?;
    println!("\n== evaluate_sample ==\n");
    println!("{single_result}");

    let (process_id, integrand_name) = loaded.state.find_integrand_ref(None, None)?;
    let mut accumulator = loaded
        .state
        .process_list
        .get_integrand_mut(process_id, &integrand_name)?
        .new_observable_accumulator()?;
    let sample = &single_result.sample.evaluation;
    accumulator.accumulate_sample(&sample.event_groups, &sample.integrator_weight)?;
    for (name, histogram) in accumulator.snapshot_bundle()?.histograms {
        println!(
            "{name}: {} samples, {} bins",
            histogram.sample_count,
            histogram.bins.len()
        );
    }

    // Momentum-space rows contain one flattened (px, py, pz) triplet per loop;
    // neither loop energies nor external momenta are input here.
    // let momentum_point: Array2<f64> = arr2(&[[
    //     0.11, -0.07, 0.19, // k1 = (px, py, pz)
    //     -0.13, 0.05, 0.29, // k2 = (px, py, pz)
    // ]]);
    // let momentum_result = evaluate_sample(
    //     &mut loaded.state,
    //     &EvaluateSamples {
    //         process_id: None,
    //         integrand_name: None,
    //         use_arb_prec: false,
    //         minimal_output: false,
    //         return_generated_events: Some(true),
    //         momentum_space: true,
    //         points: momentum_point.view(),
    //         integrator_weights: None,
    //         discrete_dims: None,
    //         graph_names: None,
    //         orientations: None,
    //     },
    // )?;
    // println!("\n== momentum-space evaluate_sample ==\n");
    // println!("{momentum_result}");

    // let precise_result = evaluate_sample_precise(
    //     &mut loaded.state,
    //     &EvaluateSamplesPrecise {
    //         process_id: None,
    //         integrand_name: None,
    //         use_arb_prec: true,
    //         minimal_output: false,
    //         return_generated_events: Some(true),
    //         momentum_space: false,
    //         points: single_point.view(),
    //         integrator_weights: None,
    //         discrete_dims: None,
    //         graph_names: None,
    //         orientations: None,
    //     },
    // )?;
    // println!("\n== evaluate_sample_precise ==\n");
    // println!("{precise_result}");

    // let batch_points: Array2<f64> = arr2(&[
    //     [0.17, 0.31, 0.53, 0.23, 0.41, 0.67],
    //     [0.11, 0.29, 0.47, 0.19, 0.37, 0.59],
    // ]);
    // let batch_results = EvaluateSamples {
    //     process_id: None,
    //     integrand_name: None,
    //     use_arb_prec: false,
    //     minimal_output: false,
    //     return_generated_events: Some(true),
    //     momentum_space: false,
    //     points: batch_points.view(),
    //     integrator_weights: None,
    //     discrete_dims: None,
    //     graph_names: None,
    //     orientations: None,
    // }
    // .run(&mut loaded.state)?;

    // println!("\n== evaluate_samples ==\n");
    // println!("{batch_results}");

    // let precise_batch_results = EvaluateSamplesPrecise {
    //     process_id: None,
    //     integrand_name: None,
    //     use_arb_prec: true,
    //     minimal_output: true,
    //     return_generated_events: Some(true),
    //     momentum_space: false,
    //     points: batch_points.view(),
    //     integrator_weights: None,
    //     discrete_dims: None,
    //     graph_names: None,
    //     orientations: None,
    // }
    // .run(&mut loaded.state)?;
    // println!("\n== evaluate_samples_precise ==\n");
    // println!("{precise_batch_results}");

    Ok(())
}
