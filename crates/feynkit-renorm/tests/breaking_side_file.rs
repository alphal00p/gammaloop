//! `order-step --breaking-out FILE`, the step's `X_L` as a side file (`mu_ladder::order_l::breaking_out`). On
//! sm_one_family's tree breaking (a ghost-number-1 functional): one entry per ghost-number-1 fit class
//! (`orders::model_fit_classes`), each the class restriction of the whole (`"0"` when zero), and the restrictions with
//! the part outside the classes add up to the whole. On the command line: the option is read only with the full step,
//! and an existing side file is refused before any input is opened, as is one that overlaps the output directory. The
//! report's bytes are untouched by construction (the side file is formed from `Solved` and written by `publish` first,
//! exclusively, after the report is sealed and before the store and the report); on data this is shown by the accepted
//! step's rerun against its report (guard (b)). The exclusive writer and the publication order are tested on files in
//! `side_file_publication.rs`.

use std::process::Command;

use feynkit_renorm::brst::Brst;
use feynkit_renorm::functional::{Density, LocalFunctional};
use feynkit_renorm::mu_ladder::order_l::breaking_out;
use feynkit_renorm::orders::model_fit_classes;
use feynkit_renorm::spec::Model;
use symbolica::atom::AtomCore;

fn step(args: &[&str]) -> (i32, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder")).args(args).output().expect("the binary runs");
    (out.status.code().unwrap_or(-1), String::from_utf8_lossy(&out.stderr).into_owned())
}

#[test]
fn the_breaking_side_file_is_the_whole_and_its_class_restrictions() {
    // the side file's content
    let model = Model::builtin("sm_one_family").unwrap();
    let x = Brst::new(&model).breaking().unwrap().clone();
    assert!(!x.is_zero());
    let v = breaking_out(&model, &x).unwrap();
    let classes = model_fit_classes(&model, 1).unwrap();
    let by = v["by_class"].as_object().unwrap();
    assert_eq!((v["class_count"].as_u64().unwrap() as usize, by.len()), (classes.len(), classes.len()));
    let text = |f: &LocalFunctional| f.density().expression().to_canonical_string();
    assert_eq!(v["whole"], text(&x));
    let mut sum = Density::zero();
    let mut nonzero = 0;
    for c in &classes {
        let d = x.density().restricted(c).unwrap();
        sum = &sum + &d;
        let f = LocalFunctional::integrate(d).unwrap();
        let want = if f.is_zero() { "0".to_owned() } else { text(&f) };
        nonzero += usize::from(!f.is_zero());
        assert_eq!(by[&c.join(" ")], want, "{c:?}");
    }
    assert!(nonzero > 0 && nonzero < classes.len(), "{nonzero} of {}", classes.len());
    assert_eq!(v["nonzero_classes"].as_u64().unwrap() as usize, nonzero);
    let rest = LocalFunctional::integrate(x.density() - &sum).unwrap();
    assert_eq!(v["outside_the_classes"], if rest.is_zero() { "0".to_owned() } else { text(&rest) });

    // the command line
    let tmp = std::env::temp_dir().join(format!("x1_breaking_out_{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let side = tmp.join("x1.json");
    let out = tmp.join("out");
    let (side_s, out_s) = (side.to_str().unwrap(), out.to_str().unwrap());
    let common = [
        "order-step", "--order", "1", "--target", "2", "--port-model", "sm_one_family", "--model", "/nonexistent/m.json",
        "--classes", "/nonexistent/classes", "--plan", "/nonexistent/plan.json", "--bases", "/nonexistent/bases",
        "--verdict", "/nonexistent/verdict.json", "--verdict-sha256", "00", "--out", out_s,
    ];
    // read with the full step: past the options, refused at the binding file that does not exist; no side file
    let mut a = common.to_vec();
    a.extend(["--breaking-out", side_s]);
    let (rc, e) = step(&a);
    assert!(rc != 0 && !e.contains("breaking-out") && e.contains("/nonexistent/verdict.json"), "{e}");
    assert!(!side.exists());
    // not read with --admission-only (given and not read: refused by name)
    let mut b = a.clone();
    b.push("--admission-only");
    let (rc, e) = step(&b);
    assert!(rc != 0 && e.contains("breaking-out"), "{e}");
    assert!(!side.exists());
    // an existing side file: refused before any input is opened, the file untouched
    std::fs::write(&side, "keep").unwrap();
    let (rc, e) = step(&a);
    assert!(rc != 0 && e.contains("--breaking-out") && e.contains("exists") && !e.contains("/nonexistent/"), "{e}");
    assert_eq!(std::fs::read_to_string(&side).unwrap(), "keep");
    let _ = std::fs::remove_dir_all(tmp);
}

/// A side file that overlaps the step's output directory (the store, the report, their `.tmp` names, a path below the
/// report, the directory itself, an ancestor of it, the same through a symbolic link), whose staging name exists, or
/// whose directory does not exist, is refused BEFORE ANY INPUT IS OPENED (the inputs here do not exist: their names are
/// never in the error); nothing is written, the output directory is not made. A distinct side file passes the check
/// (the command stops at the binding that does not exist). So is a side file's path ending in a separator or `/.`, and
/// an output directory given through a dangling symbolic link, `--out L/` as `--out L`.
#[test]
fn a_side_file_overlapping_the_output_directory_is_refused_before_any_input() {
    let tmp = std::env::temp_dir().join(format!("x1_side_overlap_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let common = |out: &std::path::Path, side: &std::path::Path| -> Vec<String> {
        [
            "order-step", "--order", "1", "--target", "2", "--port-model", "sm_one_family", "--model",
            "/nonexistent/m.json", "--classes", "/nonexistent/classes", "--plan", "/nonexistent/plan.json", "--bases",
            "/nonexistent/bases", "--verdict", "/nonexistent/verdict.json", "--verdict-sha256", "00",
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .chain(["--out".into(), out.display().to_string(), "--breaking-out".into(), side.display().to_string()])
        .collect()
    };
    let refused = |out: &std::path::Path, side: &std::path::Path, why: &str| {
        let a = common(out, side);
        let (rc, e) = step(&a.iter().map(String::as_str).collect::<Vec<_>>());
        assert!(
            rc != 0 && e.contains("--breaking-out") && e.contains(why) && e.contains("REFUSED before any input is opened")
                && !e.contains("/nonexistent/"),
            "{} with --out {}: {e}",
            side.display(),
            out.display()
        );
    };
    // the output directory absent, then present and empty: the store, the report, their .tmp names
    let absent = tmp.join("absent_out");
    let empty = tmp.join("empty_out");
    std::fs::create_dir_all(&empty).unwrap();
    for out in [&absent, &empty] {
        for name in ["store_o1_T2.json", "order1_T2_step.json", "store_o1_T2.json.tmp", "order1_T2_step.json.tmp"] {
            let side = out.join(name);
            refused(out, &side, if out == &absent { "must exist" } else { "overlap" });
            assert!(!side.exists());
        }
        // below the report path (the deterministic example): its directory does not exist
        refused(out, &out.join("order1_T2_step.json").join("X"), "must exist");
    }
    assert!(!absent.exists(), "the output directory is not made");
    assert_eq!(std::fs::read_dir(&empty).unwrap().count(), 0, "nothing written");
    // the output directory itself (absent: they overlap; present: it exists), and an ancestor of it
    refused(&absent, &absent, "overlap");
    refused(&empty, &empty, "exists");
    refused(&tmp.join("a").join("out"), &tmp.join("a"), "overlap");
    // the same directory through a symbolic link
    let link = tmp.join("link_to_out");
    std::os::unix::fs::symlink(&empty, &link).unwrap();
    refused(&empty, &link.join("store_o1_T2.json"), "overlap");
    refused(&link, &empty.join("order1_T2_step.json"), "overlap");
    // an existing staging name: refused, left as it was
    let side = tmp.join("x_side.json");
    std::fs::write(tmp.join("x_side.json.tmp"), "theirs").unwrap();
    refused(&absent, &side, "exists");
    assert_eq!(std::fs::read_to_string(tmp.join("x_side.json.tmp")).unwrap(), "theirs");
    assert!(!side.exists());
    // A side file's path ending in a separator or `/.` (the verdict is never reached: its name is not in the
    // error); nothing is made at the name
    for side in [format!("{}/x_dir/", tmp.display()), format!("{}/x_dir/.", tmp.display())] {
        refused(&absent, std::path::Path::new(&side), "ends in a separator");
    }
    assert!(!tmp.join("x_dir").exists() && !tmp.join("x_dir.tmp").exists() && !tmp.join("x_dir").join(".tmp").exists());
    // An output directory given through a DANGLING symbolic link whose target is the side file, with a trailing
    // separator and without one: refused (its target is not resolved, so it cannot be shown distinct)
    let side = tmp.join("x_dangling.json");
    let dangling = tmp.join("L");
    std::os::unix::fs::symlink(&side, &dangling).unwrap();
    for out in [format!("{}/", dangling.display()), dangling.display().to_string()] {
        refused(std::path::Path::new(&out), &side, "a dangling symbolic link");
    }
    assert!(!side.exists() && std::fs::symlink_metadata(&dangling).unwrap().file_type().is_symlink());
    // a distinct side file: past the check, refused at the binding that does not exist; nothing written
    let side = tmp.join("x_distinct.json");
    let a = common(&absent, &side);
    let (rc, e) = step(&a.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(rc != 0 && !e.contains("breaking-out") && e.contains("/nonexistent/verdict.json"), "{e}");
    assert!(!side.exists() && !absent.exists());
    let _ = std::fs::remove_dir_all(tmp);
}
