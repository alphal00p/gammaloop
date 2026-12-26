//! The carrier of the bd prunes. A collector receives every bd prune made on its thread, in call order, with the
//! producers' fields bound at each call; nested collectors keep their own; an `Err` or a panic pops the scope; a
//! not-carried scope passes a `bd_image` and records nothing, except under a collector, which still receives the
//! prune; with neither, a `bd_image` refuses by the name `certificate::BD_PRUNES_NOT_COLLECTED`, as its FIRST
//! statement (before `exclusive()`): a worker thread with no scope refuses instead of waiting on the lock its joiner
//! holds.

use std::sync::mpsc;
use std::time::Duration;

use feynkit_renorm::{
    action::{ActionError, gauge_kinetic},
    brst::{self, Brst, CertifiedPrune},
    certificate::{
        self, BD_PRUNES_NOT_COLLECTED, BoundPrune, PruneBinding, RefusalName,
        bd_prunes_not_carried, collect_bd_prunes, require_bd_collector,
    },
    functional::LocalFunctional,
    spec::Model,
};

fn model() -> Model {
    Model::from_toml(Model::builtin_text("toy_flavour").unwrap()).unwrap()
}

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

/// The input of every call: the gauge kinetic terms.
fn input(m: &Model) -> LocalFunctional {
    gauge_kinetic(m).unwrap()
}

/// `l` as `prune_certified` writes it (sorted, without repetition).
fn sorted(l: &[u64]) -> Vec<u64> {
    let mut s = l.to_vec();
    s.sort_unstable();
    s.dedup();
    s
}

/// The text a refusal of `bd_image` carries (`ActionError::Certificate`, unchanged).
fn refusal<T: std::fmt::Debug>(r: Result<T, ActionError>) -> String {
    match r {
        Err(ActionError::Certificate(t)) => t,
        other => panic!("expected ActionError::Certificate, got {other:?}"),
    }
}

/// A refusal by the name, followed by `": "`, with the suffix.
fn not_collected(t: &str) -> bool {
    t.starts_with(&format!("{BD_PRUNES_NOT_COLLECTED}: ")) && t.ends_with(" (refused)")
}

/// The evidence of a prune bound `"fields"`.
fn fields(p: &CertifiedPrune) -> certificate::PruneEvidence {
    BoundPrune::fields(p.clone()).unwrap().evidence()
}

/// Three `bd_image` calls in one collector give three entries, in call order, each bound `"fields"` with the
/// producers' fields bound at its call.
#[test]
fn c11j_three_bd_images_in_one_collector_give_three_entries_in_call_order() {
    let m = model();
    let gk = input(&m);
    let w = window();
    let lists = [w.clone(), w[..2].to_vec(), w[..1].to_vec()];
    let (made, collected) = collect_bd_prunes(|| {
        let brst = Brst::new(&m);
        lists
            .iter()
            .map(|l| {
                let _bound = certificate::bind_producers(l);
                brst.bd_image_certified(&gk)
            })
            .collect::<Result<Vec<_>, _>>()
    })
    .unwrap();
    assert_eq!(collected.len(), 3, "one entry per call");
    for ((p, e), l) in made.iter().zip(&collected).zip(&lists) {
        assert_eq!(e.evidence(), fields(p));
        assert_eq!(*e.binding(), PruneBinding::Fields);
        assert_eq!(e.prune().invocation.producer_fields, sorted(l));
    }
    assert_ne!(
        collected[0].evidence(),
        collected[1].evidence(),
        "the calls are told apart by their producers"
    );
}

/// Nested collectors: an inner call goes to the inner list only, the outer keeps its own, in call order.
#[test]
fn c11j_nested_collectors_keep_their_own_prunes() {
    let m = model();
    let gk = input(&m);
    let w = window();
    let (l1, l2, l3) = (w.clone(), w[..2].to_vec(), w[..1].to_vec());
    let brst = Brst::new(&m);
    let call = |l: &[u64]| {
        let _bound = certificate::bind_producers(l);
        brst.bd_image_certified(&gk)
    };
    let ((a, b, c, inner), outer) = collect_bd_prunes(|| {
        let a = call(&l1)?;
        let (b, inner) = collect_bd_prunes(|| call(&l2))?;
        let c = call(&l3)?;
        Ok::<_, ActionError>((a, b, c, inner))
    })
    .unwrap();
    assert_eq!(inner.len(), 1);
    assert_eq!(inner[0].evidence(), fields(&b));
    assert_eq!(outer.len(), 2);
    assert_eq!(outer[0].evidence(), fields(&a));
    assert_eq!(outer[1].evidence(), fields(&c));
}

/// With no collector and no not-carried scope, `bd_image_certified` and `bd_image` refuse by the name, FIRST: also
/// with no producers' fields declared (the scope check comes before `producer_fields()`).
#[test]
fn c11k_with_no_scope_a_bd_image_refuses_by_name_first() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let t = refusal(brst.bd_image_certified(&gk));
    assert!(not_collected(&t) && t.contains("bd_image"), "{t}");
    let t = refusal(brst.bd_image(&gk));
    assert!(not_collected(&t), "{t}");
    let _bound = certificate::bind_producers(&window());
    let t = refusal(brst.bd_image_certified(&gk));
    assert!(not_collected(&t), "with producers bound: {t}");
}

/// `require_bd_collector` refuses with no collector (a not-carried scope alone does not count) and passes inside one,
/// also under a not-carried scope opened inside it.
#[test]
fn c11j_require_bd_collector_refuses_without_a_collector_and_passes_inside_one() {
    let t = require_bd_collector("tests/bd_collector.rs:site").unwrap_err();
    assert!(
        not_collected(&t) && t.contains("tests/bd_collector.rs:site"),
        "{t}"
    );
    let inside_not_carried = bd_prunes_not_carried("tests/bd_collector.rs:nc", || {
        Ok::<_, ()>(require_bd_collector("nc"))
    })
    .unwrap();
    assert!(not_collected(&inside_not_carried.unwrap_err()));
    let ((), none) = collect_bd_prunes(|| {
        require_bd_collector("collector")?;
        bd_prunes_not_carried("tests/bd_collector.rs:nested", || {
            require_bd_collector("nested")
        })
    })
    .unwrap();
    assert!(none.is_empty());
}

/// `f` returns `Err`: its prunes are discarded, the stack is popped, and a following scope starts empty.
#[test]
fn c11j_an_err_discards_the_prunes_and_a_following_scope_starts_empty() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let _bound = certificate::bind_producers(&window());
    let r: Result<((), Vec<BoundPrune>), String> = collect_bd_prunes(|| {
        brst.bd_image_certified(&gk).map_err(|e| e.to_string())?;
        Err("planted".to_owned())
    });
    assert_eq!(r.unwrap_err(), "planted");
    assert!(
        not_collected(&refusal(brst.bd_image_certified(&gk))),
        "the collector is popped"
    );
    let ((), after) = collect_bd_prunes(|| Ok::<(), ()>(())).unwrap();
    assert!(after.is_empty());
    let r: Result<(), String> =
        bd_prunes_not_carried("tests/bd_collector.rs:err", || Err("planted".to_owned()));
    assert!(r.is_err());
    assert!(
        not_collected(&refusal(brst.bd_image_certified(&gk))),
        "the not-carried scope is popped"
    );
}

/// A panic inside `f` (`catch_unwind`) leaves both stacks popped.
#[test]
fn c11j_a_panic_inside_a_scope_leaves_the_stacks_popped() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let _bound = certificate::bind_producers(&window());
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        collect_bd_prunes(|| -> Result<(), ActionError> {
            brst.bd_image_certified(&gk)?;
            panic!("planted panic inside a collector")
        })
    }));
    assert!(r.is_err());
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        bd_prunes_not_carried("tests/bd_collector.rs:panic", || -> Result<(), ()> {
            panic!("planted panic inside a not-carried scope")
        })
    }));
    assert!(r.is_err());
    assert!(
        not_collected(&refusal(brst.bd_image_certified(&gk))),
        "both stacks popped"
    );
    let ((), after) = collect_bd_prunes(|| Ok::<(), ()>(())).unwrap();
    assert!(after.is_empty());
}

/// C11: the scope's thread holds `exclusive()` inside a collector and spawns a worker that calls `bd_image`: the worker
/// has no scope and REFUSES by the name, before any lock; the wait is BOUNDED (30 s) and a timeout fails the test,
/// naming the held `exclusive()`. Nothing is collected.
#[test]
fn c11k_placement_a_worker_without_a_scope_refuses_while_its_joiner_holds_exclusive() {
    let (tx, rx) = mpsc::channel::<Result<(), String>>();
    let (got, collected) = collect_bd_prunes(|| {
        let _held = certificate::exclusive();
        // a detached worker: a hang never blocks the test's end
        std::thread::spawn(move || {
            let m = model();
            let gk = input(&m);
            let _bound = certificate::bind_producers(&window());
            let r = Brst::new(&m)
                .bd_image_certified(&gk)
                .map(|_| ())
                .map_err(|e| match e {
                    ActionError::Certificate(t) => t,
                    other => other.to_string(),
                });
            let _ = tx.send(r);
        });
        Ok::<_, ()>(rx.recv_timeout(Duration::from_secs(30)))
    })
    .unwrap();
    let got = got.unwrap_or_else(|e| {
        panic!("the worker did not answer in 30 s ({e}): it waits on the exclusive() its joiner holds; the scope check is not the first statement")
    });
    let t = got.unwrap_err();
    assert!(not_collected(&t), "{t}");
    assert!(collected.is_empty(), "a worker's prune is never collected");
}

/// A not-carried scope inside a collector: the prune is still COLLECTED; a collector inside a not-carried scope
/// receives too.
#[test]
fn c11k_a_not_carried_scope_inside_a_collector_still_collects() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let _bound = certificate::bind_producers(&window());
    let (p, l) = collect_bd_prunes(|| {
        bd_prunes_not_carried("tests/bd_collector.rs:inner", || {
            brst.bd_image_certified(&gk)
        })
    })
    .unwrap();
    assert_eq!(l.len(), 1);
    assert_eq!(l[0].evidence(), fields(&p));
    let (q, l) = bd_prunes_not_carried("tests/bd_collector.rs:outer", || {
        collect_bd_prunes(|| brst.bd_image_certified(&gk))
    })
    .unwrap();
    assert_eq!(l.len(), 1);
    assert_eq!(l[0].evidence(), fields(&q));
}

/// Under a not-carried scope the result is the one a collector's call gives (the same functional, the same
/// invocation), and nothing is recorded; C11: the same input twice in one process gives `to_json`-identical entries.
#[test]
fn c11k_not_carried_gives_the_same_result_and_records_nothing() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let _bound = certificate::bind_producers(&window());
    let plain = bd_prunes_not_carried("tests/bd_collector.rs:plain", || {
        brst.bd_image_certified(&gk)
    })
    .unwrap();
    let image =
        bd_prunes_not_carried("tests/bd_collector.rs:image", || brst.bd_image(&gk)).unwrap();
    let (twice, l) = collect_bd_prunes(|| {
        let a = brst.bd_image_certified(&gk)?;
        let b = Brst::new(&m).bd_image_certified(&gk)?;
        Ok::<_, ActionError>((a, b))
    })
    .unwrap();
    assert_eq!(plain.invocation, twice.0.invocation);
    assert_eq!(
        brst::prune_scope(&plain.result),
        brst::prune_scope(&twice.0.result)
    );
    assert_eq!(brst::prune_scope(&image), brst::prune_scope(&plain.result));
    assert_eq!(l.len(), 2);
    assert_eq!(
        l[0].evidence().to_json(),
        l[1].evidence().to_json(),
        "the same input twice: one decision"
    );
    let ((), after) = collect_bd_prunes(|| Ok::<(), ()>(())).unwrap();
    assert!(after.is_empty(), "the not-carried calls recorded nothing");
}

/// A bd prune with NO producers' fields cannot be carried: the collector refuses it (`check_shape`'s
/// `ReceiptRefused`, inside `ActionError::Certificate`); under a not-carried scope it passes.
#[test]
fn c11j_a_prune_without_producers_fields_is_refused_by_the_collector() {
    let m = model();
    let gk = input(&m);
    let brst = Brst::new(&m);
    let _bound = certificate::bind_producers(&[]);
    let t = refusal(collect_bd_prunes(|| brst.bd_image_certified(&gk)));
    assert!(
        t.starts_with("ReceiptRefused: ") && t.ends_with(" (refused)"),
        "{t}"
    );
    bd_prunes_not_carried("tests/bd_collector.rs:empty", || {
        brst.bd_image_certified(&gk)
    })
    .unwrap();
}

/// The variant's text is the const; the name round-trips through `RefusalName::from_name` with the 17 earlier names
/// (the closed list of 18); the literal is spelled, in the crate's `.rs` files, only in the `pub const` and in the
/// `#[error]` attribute.
#[test]
fn c11k_name_the_refusal_name_is_one_const_and_the_eighteenth_of_the_list() {
    assert_eq!(
        RefusalName::BdPrunesNotCollected.to_string(),
        BD_PRUNES_NOT_COLLECTED
    );
    let names = [
        "FieldsDisagree",
        "StandardPairDisagree",
        "IndependentPairDisagree",
        "FieldsOverlap",
        "ProducerFieldsMissing",
        "ProducerFieldsMismatch",
        "FieldFamily",
        "OperandMissing",
        "EvidenceMissing",
        "OperandUnbound",
        "Undecided",
        "UnaccountedDecision",
        "DuplicateEvidence",
        "SubstitutedEvidence",
        "CheckFails",
        "ReaderMismatch",
        "NgEvidenceMismatch",
        BD_PRUNES_NOT_COLLECTED,
    ];
    for n in names {
        let r = RefusalName::from_name(n).unwrap_or_else(|| panic!("{n} is not on the list"));
        assert_eq!(r.to_string(), n);
    }
    assert_eq!(
        RefusalName::from_name(BD_PRUNES_NOT_COLLECTED),
        Some(RefusalName::BdPrunesNotCollected)
    );
    assert_eq!(RefusalName::from_name("BdPrunesNotCarried"), None);
    // the literal, built here so that this file does not spell it; a hit is the name INSIDE A STRING LITERAL (an odd
    // number of `"` before it on its line, a longer string such as a refusal's text included): the variant
    // `RefusalName::BdPrunesNotCollected` is an identifier, not a spelling of the name
    let literal = format!("{}{}", "BdPrunes", "NotCollected");
    let in_string = |line: &str| {
        line.match_indices(literal.as_str())
            .any(|(at, _)| line[..at].matches('"').count() % 2 == 1)
    };
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hits = Vec::new();
    let mut dirs = vec![root.join("src"), root.join("tests")];
    while let Some(d) = dirs.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                dirs.push(p);
            } else if p.extension().is_some_and(|x| x == "rs") {
                let text = std::fs::read_to_string(&p).unwrap();
                for (i, line) in text.lines().enumerate() {
                    if in_string(line) {
                        let rel = p.strip_prefix(root).unwrap().display().to_string();
                        hits.push((rel, i + 1, line.trim().to_owned()));
                    }
                }
            }
        }
    }
    hits.sort();
    let lines: Vec<&str> = hits.iter().map(|(_, _, l)| l.as_str()).collect();
    assert_eq!(hits.len(), 2, "{hits:?}");
    assert!(
        hits.iter().all(|(f, _, _)| f == "src/certificate.rs"),
        "{hits:?}"
    );
    assert!(
        lines.contains(
            &format!("pub const BD_PRUNES_NOT_COLLECTED: &str = \"{literal}\";").as_str()
        ),
        "{hits:?}"
    );
    assert!(
        lines.contains(&format!("#[error(\"{literal}\")]").as_str()),
        "{hits:?}"
    );
}
