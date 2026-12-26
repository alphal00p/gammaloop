//! `gammaloop-relabel`: the record of an orbit member from its group's representative
//! (`gammalooprs::uv::relabel`, level 1 of the SU(2) copies).
//!
//! ```text
//! gammaloop-relabel --model M --plan PLAN.json --group ID --member COMPONENTS --record IN --out OUT
//!                   [--sign S] [--permutation P]
//! ```
//!
//! `COMPONENTS` names the member by its particles in leg order, space separated (as the plan's
//! `orbit.members[].components`). `IN` is a group record or a records file (every line relabelled; a record not `ok` is
//! copied with its status), decided as `gammaloop-multiplet-guard` decides: a `.json` input is ONE group record of the
//! schema `gammaloop.renormalize.group/1` (`NotAGroupRecord` otherwise); every other input, whatever its name, is a
//! records file read through the scheme its journal's `begin` line declares
//! (`feynkit_renorm::records_read::read_records_file`: `SchemeUndeclared` without one). A direct input, records file or
//! group record, is refused (`DirectInputRefused`), and the relabelled records file gets `OUT.journal` with a tagged
//! `begin` line. The permutation and the sign are the plan's; the sign is checked against the rule (the permutation
//! restricted to the Grassmann-odd legs, from the model's `statistics`). `--sign` / `--permutation` replace them
//! (planted controls only: the output says so).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use clap::Parser;
use eyre::{eyre, Result, WrapErr};
use feynkit_renorm::direct_completion::RecordsScheme;
use feynkit_renorm::records_read::{is_direct_record, read_records_file};
use gammalooprs::uv::relabel::{name_representative_record, relabel_record, Relabelling};
use serde_json::{json, Value};

/// The schema of a group record, the one document of a `.json` input.
const GROUP_SCHEMA: &str = feynkit_renorm::engine_sets::GROUP_SCHEMA;

/// What `--record` holds ([`read_input`]).
#[derive(Debug)]
enum Input {
    /// A records file's records, in file order, read through its journal's scheme (tagged).
    Records(Vec<Value>),
    /// ONE group record (tagged).
    Group(Value),
}

/// Reads `--record` (the rule of `gammaloop-multiplet-guard`'s inputs): a `.json` input is ONE group record of the
/// schema [`GROUP_SCHEMA`], refused `NotAGroupRecord` otherwise; every other input, whatever its name, is a records
/// file read through its journal's scheme ([`read_records_file`]: `SchemeUndeclared`, `DirectRunNotFinished`,
/// `SchemeContradiction`, ...). A direct input is refused `DirectInputRefused`: a records file whose journal begins a
/// direct run, a group record of direct records ([`is_direct_record`], or the direct run's stamp `direct_option`).
fn read_input(path: &Path) -> Result<Input> {
    if path.extension().is_some_and(|extension| extension == "json") {
        let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        let document: Value = serde_json::from_str(&text).map_err(|error| {
            eyre!("REFUSED NotAGroupRecord: {}: a .json input is ONE group record, not JSON ({error})", path.display())
        })?;
        if document["schema"].as_str() != Some(GROUP_SCHEMA) {
            return Err(eyre!(
                "REFUSED NotAGroupRecord: {}: a .json input is ONE group record (schema {GROUP_SCHEMA}), not schema {} \
                 (a records file is read through its journal under any other name)",
                path.display(),
                document["schema"]
            ));
        }
        if is_direct_record(&document) || document.get("direct_option").is_some() {
            return Err(eyre!(
                "REFUSED DirectInputRefused: {}: a group record of a direct run; gammaloop-relabel relabels tagged \
                 records only",
                path.display()
            ));
        }
        return Ok(Input::Group(document));
    }
    // The records file through its journal's scheme (its `begin` line); a relabelled copy of a direct run's
    // records could not pass the completion check, so a direct input is refused by name, and the copy of a tagged
    // one gets a tagged `begin` line (`run`)
    let read = read_records_file(path).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
    if read.scheme == RecordsScheme::Direct {
        return Err(eyre!(
            "REFUSED DirectInputRefused: {}: a direct run's records; gammaloop-relabel relabels tagged records only",
            path.display()
        ));
    }
    Ok(Input::Records(read.records.into_iter().map(|(_, record)| record).collect()))
}

#[derive(Parser)]
#[command(about = "The record of an orbit member from its representative's, by relabelling")]
struct Cli {
    #[arg(long)]
    model: PathBuf,
    #[arg(long)]
    plan: PathBuf,
    #[arg(long)]
    group: String,
    #[arg(long)]
    member: String,
    #[arg(long)]
    record: PathBuf,
    #[arg(long)]
    out: PathBuf,
    /// A planted control: this sign instead of the plan's.
    #[arg(long, allow_hyphen_values = true)]
    sign: Option<i64>,
    /// A planted control: this permutation (comma separated) instead of the plan's.
    #[arg(long)]
    permutation: Option<String>,
    /// For a records file: the map of `feynkit-group-graphs relabel-map` (its map.json); every relabelled graph
    /// record takes the member's NATIVE graph id and carries its DOT (`dot`, from the map's `dots/`).
    #[arg(long)]
    graph_map: Option<PathBuf>,
}

fn run(cli: &Cli) -> Result<()> {
    gammalooprs::initialisation::initialise().map_err(|e| eyre!("initialising GammaLoop: {e}"))?;
    let model_text = std::fs::read_to_string(&cli.model).wrap_err("the model")?;
    let model_json: Value = serde_json::from_str(&model_text)?;
    let codes: BTreeMap<String, (i64, String)> = model_json["particles"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|p| {
            Some((
                p["name"].as_str()?.to_owned(),
                (p["pdg_code"].as_i64()?, p["antiname"].as_str()?.to_owned()),
            ))
        })
        .collect();
    let odd_of: BTreeMap<String, bool> = model_json["particles"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|p| {
            Some((
                p["name"].as_str()?.to_owned(),
                p["statistics"].as_str()? == "fermionic",
            ))
        })
        .collect();
    let model = gammalooprs::uv::bmhv_order1::model(&model_text)?;
    let settings = gammaloop_api::commands::compare_records::bmhv_settings();
    let plan: Value =
        serde_json::from_str(&std::fs::read_to_string(&cli.plan).wrap_err("the plan")?)?;
    let g = plan["groups"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|g| g["id"].as_str() == Some(cli.group.as_str()))
        .ok_or_else(|| eyre!("the plan has no group {}", cli.group))?;
    let class: Vec<String> = g["legs"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|l| l["field"].as_str().unwrap_or("").to_owned())
        .collect();
    let representative: Vec<String> = g["legs"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|l| l["particle"].as_str().unwrap_or("").to_owned())
        .collect();
    let want: Vec<String> = cli.member.split_whitespace().map(str::to_owned).collect();
    let m = g["orbit"]["members"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|m| {
            m["components"].as_array().is_some_and(|c| {
                c.iter()
                    .map(|x| x.as_str().unwrap_or(""))
                    .eq(want.iter().map(String::as_str))
            })
        })
        .ok_or_else(|| eyre!("the group {} has no orbit member {want:?}", cli.group))?;
    let plan_perm: Vec<usize> = m["permutation"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_u64().map(|v| v as usize))
        .collect();
    let plan_sign = m["sign"]
        .as_i64()
        .ok_or_else(|| eyre!("the member has no sign"))?;
    let permutation = match &cli.permutation {
        Some(p) => p
            .split(',')
            .map(|x| x.trim().parse::<usize>())
            .collect::<Result<Vec<_>, _>>()?,
        None => plan_perm.clone(),
    };
    let odd: Vec<bool> = representative
        .iter()
        .map(|p| {
            odd_of
                .get(p)
                .copied()
                .ok_or_else(|| eyre!("the model has no particle {p}"))
        })
        .collect::<Result<_>>()?;
    let member_id = format!("{}__{}", class.join("_"), want.join("_"));
    let r = Relabelling {
        class,
        representative,
        member: want.clone(),
        permutation: permutation.clone(),
        odd,
        representative_id: cli.group.clone(),
        member_id,
        particles: codes,
    };
    if cli.permutation.is_none() && cli.sign.is_none() && r.sign() != plan_sign {
        return Err(eyre!(
            "the plan's sign {plan_sign} is not the rule's {} for {want:?}",
            r.sign()
        ));
    }
    let sign = cli.sign.unwrap_or(plan_sign);
    let control = cli.sign.is_some() || cli.permutation.is_some();
    // a planted wrong permutation still has to map the representative onto a tuple: relabel onto what it gives
    let r = if cli.permutation.is_some() {
        Relabelling {
            member: r
                .permutation
                .iter()
                .map(|j| r.representative[*j].clone())
                .collect(),
            ..r
        }
    } else {
        r
    };
    let mark = |mut v: Value| {
        if control {
            v["relabelled_from"]["planted_control"] = json!({"sign": cli.sign, "permutation": cli.permutation, "plan_permutation": plan_perm, "plan_sign": plan_sign});
        }
        v
    };
    let (graph_map, dots_dir): (Option<BTreeMap<String, String>>, PathBuf) = match &cli.graph_map {
        Some(p) => {
            let m: Value =
                serde_json::from_str(&std::fs::read_to_string(p).wrap_err("the graph map")?)?;
            if m["clean"] != json!(true) {
                return Err(eyre!(
                    "the graph map is not clean (not one to one or the sign rule fails): refused"
                ));
            }
            let pairs = m["pairs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| {
                    Some((
                        x["rep"].as_str()?.to_owned(),
                        x["native"].as_str()?.to_owned(),
                    ))
                })
                .collect();
            (
                Some(pairs),
                p.parent().unwrap_or(std::path::Path::new(".")).join("dots"),
            )
        }
        None => (None, PathBuf::new()),
    };
    let input = read_input(&cli.record)?;
    let is_lines = matches!(input, Input::Records(_));
    let out = match input {
        Input::Records(records) => {
            let mut s = String::new();
            for rec in records {
                // every line is admitted, also a line copied with its status
                feynkit_renorm::record_admission::admit_record(
                    gammalooprs::uv::multiplet_guard::index_model_fingerprint(&model).as_deref(),
                    &rec,
                )
                .map_err(|refusal| eyre!("not relabelled: {refusal}"))?;
                let mut v = if rec["status"].as_str() == Some("ok") {
                    mark(
                        relabel_record(&settings, &model, &rec, &r, sign)
                            .wrap_err_with(|| format!("graph {}", rec["id"]))?,
                    )
                } else {
                    rec.clone()
                };
                if let Some(map) = &graph_map {
                    let rep_id = rec["id"].as_str().unwrap_or("");
                    let native = map.get(rep_id).ok_or_else(|| {
                        eyre!("graph {rep_id}: not in the graph map (no native graph of the member)")
                    })?;
                    let dot = std::fs::read_to_string(dots_dir.join(format!("{native}.dot")))
                        .wrap_err_with(|| format!("the native DOT of {native}"))?;
                    v["id"] = json!(native);
                    v["dot"] = json!(dot);
                    name_representative_record(&mut v, rep_id);
                }
                s.push_str(&serde_json::to_string(&v)?);
                s.push('\n');
            }
            s
        }
        Input::Group(rec) => {
            serde_json::to_string(&mark(relabel_record(&settings, &model, &rec, &r, sign)?))? + "\n"
        }
    };
    std::fs::write(&cli.out, out)?;
    if is_lines {
        feynkit_renorm::direct_completion::write_derived_tagged_journal(&cli.out, "gammaloop-relabel")?;
    }
    println!(
        "relabelled {} onto {want:?} (permutation {permutation:?}, sign {sign}) -> {}",
        cli.group,
        cli.out.display()
    );
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    std::process::exit(match run(&cli) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("gammaloop-relabel: {e:#}");
            2
        }
    });
}

#[cfg(test)]
mod tests {
    //! `--record` under any name other than `.json` is read through the reader of records files; a `.json` input is ONE
    //! group record or refused by name. (Read as ONE JSON document, such an input would have no journal and no
    //! schema.)

    use super::*;
    use feynkit_renorm::direct_completion::journal_path;
    use serde_json::json;

    fn lines(values: &[Value]) -> String {
        values.iter().map(|value| value.to_string() + "\n").collect()
    }

    fn refusal(path: &Path) -> String {
        format!("{:#}", read_input(path).expect_err("refused"))
    }

    fn tagged_begin() -> Value {
        json!({"event": "begin", "graphs": 1, "resume": false})
    }

    fn direct_begin() -> Value {
        json!({"event": "begin", "graphs": 1, "lorentz_scheme": "bmhv_direct", "resume": false})
    }

    fn record() -> Value {
        json!({"id": "g0", "status": "ok"})
    }

    fn group() -> Value {
        json!({"schema": GROUP_SCHEMA, "order": 1, "graphs": ["g0"], "keys": []})
    }

    #[test]
    fn a_one_line_records_file_under_another_name_is_read_through_its_journal() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("records.txt");
        std::fs::write(&path, lines(&[record()])).unwrap();
        // no journal: refused by the scheme reader (relabelled as ONE document)
        assert!(refusal(&path).contains("REFUSED SchemeUndeclared"), "{}", refusal(&path));
        std::fs::write(journal_path(&path), lines(&[tagged_begin()])).unwrap();
        match read_input(&path).unwrap() {
            Input::Records(records) => assert_eq!(records, vec![record()]),
            other => panic!("not a records file: {other:?}"),
        }
        // a record of the direct method in a tagged run's file
        let mut direct = record();
        direct["lorentz_scheme"] = json!("bmhv_direct");
        std::fs::write(&path, lines(&[direct])).unwrap();
        assert!(refusal(&path).contains("REFUSED SchemeContradiction"), "{}", refusal(&path));
    }

    #[test]
    fn a_direct_records_file_under_another_name_is_refused_by_name() {
        let dir = tempfile::tempdir().unwrap();
        // a running direct run (0-byte records): not finished
        let running = dir.path().join("running");
        std::fs::write(&running, "").unwrap();
        std::fs::write(journal_path(&running), lines(&[direct_begin(), json!({"event": "started", "graph": "g0"})]))
            .unwrap();
        assert!(refusal(&running).contains("REFUSED DirectRunNotFinished"), "{}", refusal(&running));
        // a finished direct run: read, then refused as direct
        let finished = dir.path().join("records.txt");
        let mut direct = record();
        direct["lorentz_scheme"] = json!("bmhv_direct");
        let text = lines(&[direct]);
        std::fs::write(&finished, &text).unwrap();
        let done = json!({"event": "finished", "ok": 1, "failed": 0,
            "records_sha256": feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()), "records_bytes": text.len()});
        std::fs::write(journal_path(&finished), lines(&[direct_begin(), done])).unwrap();
        assert!(refusal(&finished).contains("REFUSED DirectInputRefused"), "{}", refusal(&finished));
    }

    #[test]
    fn a_json_input_is_one_group_record_or_refused_by_name() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.json");
        std::fs::write(&path, group().to_string()).unwrap();
        match read_input(&path).unwrap() {
            Input::Group(document) => assert_eq!(document, group()),
            other => panic!("not a group record: {other:?}"),
        }
        // a per-graph record named .json (relabelled unchecked)
        std::fs::write(&path, record().to_string()).unwrap();
        assert!(refusal(&path).contains("REFUSED NotAGroupRecord"), "{}", refusal(&path));
        // a records file named .json
        std::fs::write(&path, lines(&[record(), record()])).unwrap();
        std::fs::write(journal_path(&path), lines(&[tagged_begin()])).unwrap();
        assert!(refusal(&path).contains("REFUSED NotAGroupRecord"), "{}", refusal(&path));
        // a direct group record: its stamp, or its key form
        let mut stamped = group();
        stamped["direct_option"] = json!("A");
        std::fs::write(&path, stamped.to_string()).unwrap();
        assert!(refusal(&path).contains("REFUSED DirectInputRefused"), "{}", refusal(&path));
        let mut keyed = group();
        keyed["key_form"] = json!("bmhv_direct/1");
        std::fs::write(&path, keyed.to_string()).unwrap();
        assert!(refusal(&path).contains("REFUSED DirectInputRefused"), "{}", refusal(&path));
    }
}
