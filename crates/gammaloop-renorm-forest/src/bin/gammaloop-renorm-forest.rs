//! `gammaloop-renorm-forest <plan|drive|worker|merge|report>`: the driver's command line with the synthetic, the
//! forest, the order-step, the groups and the `multiplet-packed` back-ends; `groups-status`, `groups-dots` and
//! `groups-gate` (the end gate) of the groups run, and `groups-recon-monitor` (the end gate's reconstruction monitor
//! alone), `groups-join-draw`, `groups-join-sample-begin`, `groups-join-sample-end`, `groups-join` and
//! `groups-class-verdict` (the proof that joins two campaigns of one order: `gammaloop_renorm_forest::groups_join`)
//! (`gammaloop_renorm_forest::groups_status`).

fn main() {
    // The producers' fields of this process's inputs, the engine's and the fits' window (prime offset 0, the only
    // admitted one); see certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let own = match args.first().map(String::as_str) {
        Some("groups-status") => Some(gammaloop_renorm_forest::groups_status::status_main(
            &args[1..],
        )),
        Some("groups-dots") => Some(gammaloop_renorm_forest::groups_status::dots_main(
            &args[1..],
        )),
        Some("groups-measure") => Some(gammaloop_renorm_forest::groups_status::measure_main(
            &args[1..],
        )),
        Some("groups-keys") => Some(gammaloop_renorm_forest::groups_status::keys_main(
            &args[1..],
        )),
        Some("groups-estimate") => Some(gammaloop_renorm_forest::groups_status::estimate_main(
            &args[1..],
        )),
        Some("groups-frozen") => Some(gammaloop_renorm_forest::groups::frozen_main(&args[1..])),
        Some("groups-gate") => Some(gammaloop_renorm_forest::groups_gate::gate_main(&args[1..])),
        Some("groups-join-draw") => Some(gammaloop_renorm_forest::groups_join::draw_main(&args[1..])),
        Some("groups-class-verdict") => Some(gammaloop_renorm_forest::groups_join::class_verdict_main(&args[1..])),
        Some("groups-join-sample-begin") => Some(gammaloop_renorm_forest::groups_join::sample_main(&args[1..], false)),
        Some("groups-join-sample-end") => Some(gammaloop_renorm_forest::groups_join::sample_main(&args[1..], true)),
        Some("groups-join") => Some(gammaloop_renorm_forest::groups_join::join_main(&args[1..])),
        Some("groups-recon-monitor") => Some(gammaloop_renorm_forest::recon_monitor::monitor_main(
            &args[1..],
        )),
        _ => None,
    };
    if let Some(r) = own {
        match r {
            Ok(code) => std::process::exit(code),
            Err(e) => {
                // a failed write of a diagnostic is ignored (never a panic, the exit code stands)
                use std::io::Write;
                let _ = writeln!(std::io::stderr(), "gammaloop-renorm-forest: {e:#}");
                std::process::exit(1);
            }
        }
    }
    let mut registry = gammaloop_renorm::backend::Registry::with_builtin();
    registry.add(Box::new(gammaloop_renorm_forest::backend::ForestFactory));
    registry.add(Box::new(
        gammaloop_renorm_forest::order_step::OrderStepFactory,
    ));
    registry.add(Box::new(gammaloop_renorm_forest::groups::GroupsFactory));
    registry.add(Box::new(gammaloop_renorm_forest::multiplet::packed::MultipletPackedFactory));
    match gammaloop_renorm::cli::main_with(&registry, std::env::args_os().skip(1)) {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("gammaloop-renorm-forest: {e:#}");
            std::process::exit(1);
        }
    }
}
