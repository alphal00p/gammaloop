//! The runner's engine options against the ENGINE'S OWN PARSER. The command line the runner's renderer makes
//! (`gammaloop_renorm_forest::groups::EngineRun::commands`) from the closed table's canonical tokens
//! (`groups::science_options`) is parsed by the engine's own parser of a command of a run card
//! (`state::CommandHistory::from_raw_string`: shell words, then clap into `Renormalize`), and the parsed VALUES are
//! the ones the configuration states: a boundary operand of each integer type, an enumeration value, both `on`/`off`
//! values, the presence flag, the runner's own flags; an omitted flag parses as omitted, and an unconditional default
//! given is written omitted. This test lives on the engine-API side because this crate depends on the runners, not
//! the reverse.

use std::path::Path;

use gammaloop_api::commands::Commands;
use gammaloop_api::commands::renormalize::{RecordLevelOption, Renormalize};
use gammaloop_api::state::CommandHistory;
use gammaloop_renorm_forest::groups::{EngineRun, science_options};

/// The engine's parsed `renormalize` of the command the production renderer makes from `options`.
fn parsed(options: &[&str]) -> Renormalize {
    let tokens = science_options(&options.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>()).unwrap();
    let p = Path::new("/x");
    let run = EngineRun {
        run_dir: p,
        engine: p,
        model: Path::new("/m.json"),
        settings: Path::new("/s.toml"),
        options: &tokens,
        wall_limit_s: 60.0,
        work: Path::new("/w"),
        dots: Path::new("/w/dots"),
        order: 2,
        unit: "u",
        group: "g",
        chunk: 0,
        chunks: 1,
        graphs: 1,
        role: "engine",
        ledger: p.to_path_buf(),
        rss_guard_bytes: None,
        prefix: vec![],
        group_record: true,
    };
    let card: toml::Value = toml::from_str(&run.commands()).unwrap();
    let line = card["commands"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|c| c.as_str())
        .find(|c| c.starts_with("renormalize"))
        .unwrap()
        .to_owned();
    match CommandHistory::from_raw_string(&line).unwrap_or_else(|e| panic!("{e}\n{line}")).command {
        Commands::Renormalize(r) => r,
        _ => panic!("not a renormalize command: {line}"),
    }
}

#[test]
fn the_engine_parses_the_runners_command_to_the_stated_values() {
    let r = parsed(&[
        "--alias-loop-coefficients",
        "on",
        "--depth-margin",
        "4294967295",
        "--loop-momentum-rule",
        "off",
        "--max-split-gammas",
        "18446744073709551615",
        "--open-slot-threshold",
        "0",
        "--record-level",
        "numerators",
        "--separate-term-calls-above-bytes",
        "0",
        "--symbolic-couplings",
    ]);
    assert_eq!(r.alias_loop_coefficients, Some(true));
    assert_eq!(r.depth_margin, Some(u32::MAX));
    assert_eq!(r.loop_momentum_rule, Some(false));
    assert_eq!(r.max_split_gammas, Some(usize::MAX));
    assert_eq!(r.open_slot_threshold, Some(0));
    assert_eq!(r.record_level, Some(RecordLevelOption::Numerators));
    assert_eq!(r.separate_term_calls_above_bytes, Some(0));
    assert!(r.symbolic_couplings);
    // the runner's own flags and the operations' wall limit, after the science
    assert_eq!(r.records.as_deref(), Some(Path::new("/w/records.jsonl")));
    assert!(r.resume);
    assert_eq!(r.wall_limit, Some(60.0));
    assert_eq!(r.group_record.as_deref(), Some(Path::new("/w/group.json")));
    assert_eq!(r.group_order, Some(2));
    // the other values of each kind
    let r = parsed(&["--alias-loop-coefficients", "off", "--loop-momentum-rule", "on", "--record-level", "none"]);
    assert_eq!((r.alias_loop_coefficients, r.loop_momentum_rule), (Some(false), Some(true)));
    assert_eq!(r.record_level, Some(RecordLevelOption::None));
    // omitted flags parse as omitted; the unconditional defaults given are written omitted (one text)
    for options in [&[][..], &["--depth-margin", "0", "--record-level", "elements"][..]] {
        let r = parsed(options);
        assert_eq!(
            (
                r.depth_margin,
                r.record_level,
                r.loop_momentum_rule,
                r.max_split_gammas,
                r.alias_loop_coefficients,
                r.open_slot_threshold,
                r.separate_term_calls_above_bytes,
                r.symbolic_couplings
            ),
            (None, None, None, None, None, None, None, false),
            "{options:?}"
        );
    }
    // a value the engine cannot hold is refused at the factory, before any command is made
    assert!(science_options(&["--depth-margin".to_owned(), "4294967296".to_owned()]).is_err());
}
