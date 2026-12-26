//! The run control over the stand-in engine ([`gammaloop_renorm::packed::standin`]), for tests and dry runs:
//! `gammaloop-renorm-standin make ROOT PER_UNIT CLASSES.tsv [PLANTED.tsv]` makes inputs (`class TAB ghost number TAB
//! units`; `<class>#<unit>:<place> TAB words`), `... engine ...` is the engine, anything else the command line of
//! `gammaloop-renorm` with the back-end `packed-standin`.

use std::collections::BTreeMap;
use std::path::Path;

use eyre::{Result, eyre};
use gammaloop_renorm::packed::standin::{MadeClass, StandinFactory, engine_main, make_inputs};

fn make(args: &[String]) -> Result<i32> {
    let (root, per_unit, classes, planted) = match args {
        [r, n, c] => (r, n, c, None),
        [r, n, c, p] => (r, n, c, Some(p)),
        _ => return Err(eyre!("make ROOT PER_UNIT CLASSES.tsv [PLANTED.tsv]")),
    };
    let classes: Vec<MadeClass> = std::fs::read_to_string(classes)?
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let [class, ghost, units] = f[..] else { return Err(eyre!("the line {l:?}")) };
            Ok(MadeClass { class: class.to_owned(), ghost_number: ghost.parse()?, units: units.parse()? })
        })
        .collect::<Result<_>>()?;
    let mut plant = BTreeMap::new();
    if let Some(p) = planted {
        for l in std::fs::read_to_string(p)?.lines() {
            let (k, w) = l.split_once('\t').ok_or_else(|| eyre!("the line {l:?}"))?;
            plant.insert(k.to_owned(), w.to_owned());
        }
    }
    let index = make_inputs(Path::new(root), &classes, per_unit.parse()?, &plant, 8)?;
    let units: usize = index.classes.values().map(|c| c.units).sum();
    println!("{} classes, {units} units, {} planted", index.classes.len(), plant.len());
    Ok(0)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let end = match args.first().map(String::as_str) {
        Some("make") => make(&args[1..]),
        Some("engine") => engine_main(&args[1..]),
        _ => {
            let mut registry = gammaloop_renorm::backend::Registry::with_builtin();
            registry.add(Box::new(StandinFactory));
            gammaloop_renorm::cli::main_with(&registry, args)
        }
    };
    match end {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("gammaloop-renorm-standin: {e:#}");
            std::process::exit(1);
        }
    }
}
