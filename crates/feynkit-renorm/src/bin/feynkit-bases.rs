//! `feynkit-bases`: the operator bases of an order's context, generated natively
//! (`feynkit_renorm::bases::native`).
//!
//! ```text
//! feynkit-bases write --port-model M --out DIR
//!     Q, N and the singular basis of the built-in model M, written as
//!     DIR/bases/M_counterterm_Q.json.gz, DIR/bases/M_breaking_N.json.gz,
//!     DIR/bases_rows/singular<generations>.json.gz (the layout `feynkit-mu-ladder --bases DIR` reads),
//!     and DIR/manifest.json (build commit, sha256 of each file, sizes).
//! feynkit-bases write --port-model sm_ng --order L [--sampling-margin K] --out DIR
//!     the same at loop order L (the flavour structures of order L) for a model with a SYMBOLIC
//!     multiplicity, sampled at the step's sampling minimum of order L
//!     (`classes::step_sampling_minimum`) plus the margin K (default 0), both recorded in the
//!     manifest (`order`, `sampling`); `--order` is refused for a numeric model only when it is not 1.
//! feynkit-bases all-order --port-model M --order L --ghost G [--sampling-margin K] [--class "A B C"]... --out DIR
//!     the all-order basis of ghost number G at loop order L (`bases::all_order_basis_at`; for a symbolic
//!     model the native flavoured basis), written as DIR/all_order_<M>_o<L>_g<G>.json.gz (every element: name,
//!     digest, class, classes, sterile, form, degree, kind, hermiticity, flavour_legs, flavour when flavoured,
//!     density) and DIR/all_order_<M>_o<L>_g<G>.manifest.json (the sha256 of the manifest text, the sha256 of
//!     the file, the counts per form and per flavour structure, the sampling size, the seconds); `--class`
//!     restricts it to the units of the listed classes (a PART of the basis, so named in the manifest);
//!     `--forms barred` leaves the hatted elements unbuilt (`bases::BasisForms`, as the direct closing asks for
//!     ghost number one on four-dimensional external legs); the manifest's `forms` says which forms were built and
//!     how many elements the exact count of structures gives for each.
//! feynkit-bases compare-elements --one FILE [--one FILE]... --other FILE [--other FILE]... [--form b|e] [--out FILE]
//!     the elements of `all-order` files, united per side (the parts of a basis), name by name in every field as
//!     text: name, digest, class, classes, sterile, form, degree, kind, hermiticity, flavour legs, flavour, density.
//!     `--form` compares that form only and counts the other as not compared. A name twice on one side or files of
//!     different models, orders or ghost numbers are refused; exit 1 when an element is missing on a side or
//!     differs, 0 when all are equal.
//! feynkit-bases fit-cost --port-model M --order L --ghost G [--sampling-margin K] [--class "A B C"]...
//!         [--basis FILE] [--bases DIR] [--pilot] [--restoring] --out FILE
//!     the cost of the joint fit of ghost number G at order L (`fit_cost`): the real layout of the fit of the
//!     all-order basis (read from FILE, an `all-order` output, or built; `--class` restricts it to the units of
//!     the listed classes and the fit to their classes) and the allocation bound of the code as it stands;
//!     `--pilot`: the real fit (`orders::match_local`, key c[0, 1]) on synthetic data of full support, timed;
//!     `--restoring` (needs `--bases DIR`, the `write` output of the order): the stacked matrix of the
//!     restoring solve. JSON to FILE and stdout.
//! feynkit-bases compare --port-model M --native DIR --reference DIR [--out FILE]
//!     the three bases of DIR (native) against those of DIR (reference), both read by the order step's
//!     own reader, as spans and element by element; the comparison as JSON (stdout, or FILE);
//!     exit 1 when a basis differs (every difference named), 0 when all three are equal.
//! ```

use std::path::{Path, PathBuf};

use feynkit_renorm::{
    bases::{
        BasisForms,
        native::{OrderBases, compare_order_bases},
    },
    cli_args::Args,
    matching::Basis,
    order_loop::{basis_from_json, read_input_text, singular_basis_from_json},
    spec::Model,
};
use serde_json::{Value, json};
use symbolica::atom::AtomCore;

type Res<T> = Result<T, String>;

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
    let r = match args.first().map(String::as_str) {
        Some("write") => write(&args[1..]),
        Some("compare") => compare(&args[1..]),
        Some("all-order") => all_order(&args[1..]),
        Some("compare-elements") => compare_elements(&args[1..]),
        Some("fit-cost") => fit_cost(&args[1..]),
        _ => Err(
            "usage: feynkit-bases <write|all-order|compare-elements|fit-cost|compare> ... (see the code)"
                .into(),
        ),
    };
    let unread = feynkit_renorm::cli_args::unread_options();
    let code = match r {
        Ok(true) if unread.is_empty() => 0,
        Ok(_) if !unread.is_empty() => {
            eprintln!(
                "feynkit-bases: option(s) {} given and never read: REFUSED",
                unread.join(", ")
            );
            2
        }
        Ok(_) => 1,
        Err(e) => {
            eprintln!("feynkit-bases: {e}");
            2
        }
    };
    std::process::exit(code);
}

fn model(a: &Args) -> Res<(String, Model)> {
    let name = a.one("port-model")?.to_owned();
    let m = Model::builtin(&name).map_err(|e| format!("--port-model {name:?}: {e}"))?;
    Ok((name, m))
}

/// The model of `--port-model` at the loop order `order`: a SYMBOLIC multiplicity sampled at the
/// sampling minimum of an order step of that order (derived from the model's own class enumeration,
/// never typed in) plus `--sampling-margin` (default 0); a numeric model as built (a margin refused).
/// Also the record of the sampling size (`None` for a numeric model).
fn model_at(a: &Args, order: u32) -> Res<(String, Model, Option<Value>)> {
    // one sampling logic for the bases and the step: classes::step_model, and the record classes::sampling_record
    // (the manifest's `sampling`, the step header's `port_sampling`)
    let name = a.one("port-model")?.to_owned();
    let margin = a
        .opt("sampling-margin")?
        .map(|t| t.parse::<usize>().map_err(|e| format!("--sampling-margin {t:?}: {e}")))
        .transpose()?;
    let (m, sampling) = feynkit_renorm::classes::step_model(&name, order, margin).map_err(|e| {
        if e.contains("numeric multiplicity") {
            format!("--sampling-margin: {name} has a numeric multiplicity (refused)")
        } else {
            format!("--port-model {name:?}: {e}")
        }
    })?;
    let record = sampling.map(|(step, size)| feynkit_renorm::classes::sampling_record(&step, &size));
    Ok((name, m, record))
}

fn order_of(a: &Args) -> Res<Option<u32>> {
    a.opt("order")?
        .map(|t| t.parse::<u32>().map_err(|e| format!("--order {t:?}: {e}")))
        .transpose()
}

fn paths(dir: &Path, name: &str, m: &Model) -> [PathBuf; 3] {
    [
        dir.join(format!("bases/{name}_counterterm_Q.json.gz")),
        dir.join(format!("bases/{name}_breaking_N.json.gz")),
        dir.join(format!(
            "bases_rows/singular{}.json.gz",
            m.spec().generations
        )),
    ]
}

fn write(args: &[String]) -> Res<bool> {
    let a = Args::parse(
        args,
        &[],
        &["port-model", "out", "order", "sampling-margin"],
    )?;
    let order = order_of(&a)?;
    let (name, m, sampling) = match order {
        Some(l) => model_at(&a, l)?,
        None => {
            let (n, m) = model(&a)?;
            (n, m, None)
        }
    };
    if !m.is_symbolic() && order.is_some_and(|l| l != 1) {
        return Err(format!(
            "--order: {name} has a numeric multiplicity; its bases are those of order 1 (refused)"
        ));
    }
    let out = PathBuf::from(a.one("out")?);
    let started = std::time::Instant::now();
    let bases = OrderBases::generate_at(&m, order.unwrap_or(1)).map_err(|e| e.to_string())?;
    let written = bases.write(&m, &name, &out)?;
    let files: Vec<Value> = written
        .iter()
        .map(|p| -> Res<Value> {
            let bytes = std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))?;
            Ok(
                json!({"path": p.strip_prefix(&out).unwrap_or(p).display().to_string(),
                      "sha256": feynkit_renorm::group_graphs::sha256_hex(&bytes)}),
            )
        })
        .collect::<Res<_>>()?;
    let mut manifest = json!({
        "tool": "feynkit-bases write",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "port_model": name,
        "sizes": {"Q": bases.counterterm.len(), "N": bases.breaking.len(),
                  "singular_continued": bases.singular.continued.len(),
                  "singular_evanescent": bases.singular.evanescent.len()},
        "files": files,
        "seconds": started.elapsed().as_secs_f64(),
    });
    // the loop order and the sampling size only when given (the order-1 manifest keeps its keys)
    if let Some(l) = order {
        manifest["order"] = json!(l);
    }
    if let Some(s) = sampling {
        manifest["sampling"] = s;
    }
    let mpath = out.join("manifest.json");
    std::fs::write(&mpath, format!("{manifest:#}\n"))
        .map_err(|e| format!("{}: {e}", mpath.display()))?;
    println!("{manifest:#}");
    Ok(true)
}

fn read_bases(dir: &Path, name: &str, m: &Model) -> Res<(Basis, Basis, Basis)> {
    let [q, n, s] = paths(dir, name, m);
    let doc = |p: &Path| -> Res<Value> {
        let text = read_input_text(p, "bases").map_err(|e| e.to_string())?;
        serde_json::from_str(&text).map_err(|e| format!("{}: {e}", p.display()))
    };
    let q = basis_from_json(m, &doc(&q)?)?;
    let n = basis_from_json(m, &doc(&n)?)?;
    let s = singular_basis_from_json(m, &doc(&s)?, &q)?;
    Ok((q, n, s))
}

fn compare(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], &["port-model", "native", "reference", "out"])?;
    let (name, m) = model(&a)?;
    let native = read_bases(Path::new(a.one("native")?), &name, &m)?;
    let reference = read_bases(Path::new(a.one("reference")?), &name, &m)?;
    let all = compare_order_bases(&m, &native, &reference).map_err(|e| e.to_string())?;
    let equal = all.iter().all(|c| c.verdict().is_ok());
    let doc = json!({
        "tool": "feynkit-bases compare",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "port_model": name,
        "native": a.one("native")?,
        "reference": a.one("reference")?,
        "equal": equal,
        "bases": all.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
    });
    match a.opt("out")? {
        Some(f) => std::fs::write(f, format!("{doc:#}\n")).map_err(|e| format!("{f}: {e}"))?,
        None => println!("{doc:#}"),
    }
    Ok(equal)
}

fn all_order(args: &[String]) -> Res<bool> {
    use std::io::Write as _;
    let a = Args::parse(
        args,
        &[],
        &[
            "port-model",
            "out",
            "order",
            "ghost",
            "sampling-margin",
            "class",
            "forms",
        ],
    )?;
    let order = order_of(&a)?.ok_or("--order is required")?;
    let ghost: i32 = a
        .one("ghost")?
        .parse()
        .map_err(|e| format!("--ghost: {e}"))?;
    let forms = match a.opt("forms")? {
        None | Some("all") => BasisForms::All,
        Some("barred") => BasisForms::Barred,
        Some(x) => return Err(format!("--forms {x:?}: all or barred (refused)")),
    };
    let (name, m, sampling) = model_at(&a, order)?;
    let only: Vec<Vec<String>> = a
        .many("class")?
        .iter()
        .map(|c| c.split_whitespace().map(str::to_owned).collect())
        .collect();
    let out = PathBuf::from(a.one("out")?);
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let started = std::time::Instant::now();
    let basis = feynkit_renorm::bases::all_order_basis_forms(
        &m,
        ghost,
        order,
        (!only.is_empty()).then_some(only.as_slice()),
        forms,
    )
    .map_err(|e| e.to_string())?;
    let seconds = started.elapsed().as_secs_f64();
    basis.check_complete().map_err(|e| e.to_string())?;
    let elements: Vec<Value> = basis
        .elements
        .iter()
        .map(|e| {
            let mut v = json!({
                "name": e.name, "digest": e.digest, "class": e.leg_class, "classes": e.classes,
                "sterile": e.sterile, "form": e.form.to_string(), "degree": e.degree, "kind": e.kind,
                "hermiticity": e.hermiticity, "flavour_legs": e.flavour_legs,
                "density": feynkit_renorm::store::to_oracle_text(
                    &e.functional.density().expression().to_canonical_string()),
            });
            if let Some(s) = &e.flavour {
                v["flavour"] = json!(s.to_string());
            }
            v
        })
        .collect();
    let stem = format!("all_order_{name}_o{order}_g{ghost}");
    let mut doc = json!({"model": name, "ghost_number": ghost, "order": order, "elements": elements});
    // the file of a full basis is unchanged; one with a form left out says so
    if forms != BasisForms::All {
        doc["forms"] = json!(forms.as_str());
    }
    let path = out.join(format!("{stem}.json.gz"));
    let file = std::fs::File::create(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::default());
    gz.write_all(format!("{doc}\n").as_bytes())
        .and_then(|()| gz.finish().map(|_| ()))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    let bytes = std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut per_form: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut per_word: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    for e in &basis.elements {
        *per_form.entry(e.form.to_string()).or_insert(0) += 1;
        let w = e
            .flavour
            .as_ref()
            .map_or_else(|| "-".to_owned(), ToString::to_string);
        *per_word.entry(w).or_insert(0) += 1;
    }
    let units: std::collections::BTreeSet<Vec<Vec<String>>> =
        basis.elements.iter().map(|e| e.classes.clone()).collect();
    let mut manifest = json!({
        "tool": "feynkit-bases all-order",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "port_model": name, "order": order, "ghost_number": ghost,
        "elements": basis.len(), "units": units.len(), "per_form": per_form, "per_flavour": per_word,
        "manifest_sha256": feynkit_renorm::group_graphs::sha256_hex(basis.manifest_text().as_bytes()),
        "file": {"path": format!("{stem}.json.gz"), "sha256": feynkit_renorm::group_graphs::sha256_hex(&bytes)},
        "seconds": seconds,
        "forms": {"asked": forms.as_str(), "barred": form_record(&basis, 'b'), "hatted": form_record(&basis, 'e')},
    });
    if !only.is_empty() {
        manifest["part"] = json!({"classes": only.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
            "note": "the units of these classes only: a PART of the basis"});
    }
    if let Some(s) = sampling {
        manifest["sampling"] = s;
    }
    let mpath = out.join(format!("{stem}.manifest.json"));
    std::fs::write(&mpath, format!("{manifest:#}\n"))
        .map_err(|e| format!("{}: {e}", mpath.display()))?;
    println!("{manifest:#}");
    Ok(true)
}

/// A form in the manifest: built with its number of elements, or not built with the number the exact count gives.
fn form_record(basis: &feynkit_renorm::bases::AllOrderBasis, form: char) -> Value {
    if basis.forms.builds(form) {
        json!({"status": "built", "elements": basis.elements.iter().filter(|e| e.form == form).count(),
            "elements_by_count": basis.counted(form)})
    } else {
        json!({"status": "not built", "elements_by_count": basis.counted(form),
            "reason": "not asked for (--forms); its absence is no zero"})
    }
}

/// One side of `compare-elements`: the elements of the files by name, with (model, order, ghost number).
fn elements_by_name(
    paths: &[String],
    side: &str,
) -> Res<(Value, std::collections::BTreeMap<String, Value>)> {
    let mut head: Option<Value> = None;
    let mut out = std::collections::BTreeMap::new();
    for p in paths {
        let text = read_input_text(Path::new(p), "basis").map_err(|e| e.to_string())?;
        let mut doc: Value = serde_json::from_str(&text).map_err(|e| format!("{p}: {e}"))?;
        let h = json!([doc["model"], doc["order"], doc["ghost_number"]]);
        if h.as_array().is_some_and(|x| x.iter().any(Value::is_null)) {
            return Err(format!("{p}: no all-order file (model, order, ghost number: {h}; refused)"));
        }
        if head.as_ref().is_some_and(|x| *x != h) {
            return Err(format!(
                "{side}: {p} is of (model, order, ghost number) {h}, the files before it of {} (refused)",
                head.unwrap_or_default()
            ));
        }
        head = Some(h);
        let Value::Array(elements) = doc["elements"].take() else {
            return Err(format!("{p}: no elements (refused)"));
        };
        for e in elements {
            let name = e["name"]
                .as_str()
                .ok_or_else(|| format!("{p}: an element without a name (refused)"))?
                .to_owned();
            if out.insert(name.clone(), e).is_some() {
                return Err(format!("{side}: the name {name} twice, at last in {p} (refused)"));
            }
        }
    }
    Ok((head.ok_or_else(|| format!("{side}: no file (refused)"))?, out))
}

fn compare_elements(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], &["one", "other", "form", "out"])?;
    let form = a.opt("form")?.map(str::to_owned);
    if form.as_deref().is_some_and(|f| f != "b" && f != "e") {
        return Err(format!("--form {form:?}: b or e (refused)"));
    }
    let (h1, one) = elements_by_name(&a.many("one")?, "--one")?;
    let (h2, other) = elements_by_name(&a.many("other")?, "--other")?;
    if h1 != h2 {
        return Err(format!(
            "(model, order, ghost number) is {h1} on one side and {h2} on the other (refused)"
        ));
    }
    let taken = |e: &Value| form.as_ref().is_none_or(|f| e["form"] == json!(f));
    let mut equal = 0usize;
    let mut differing: Vec<Value> = Vec::new();
    let mut only_one: Vec<&String> = Vec::new();
    for (n, e) in one.iter().filter(|(_, e)| taken(e)) {
        match other.get(n) {
            None => only_one.push(n),
            Some(f) if e == f => equal += 1,
            Some(f) => {
                let keys: std::collections::BTreeSet<&String> = [e, f]
                    .iter()
                    .filter_map(|x| x.as_object())
                    .flat_map(|o| o.keys())
                    .collect();
                let fields: Vec<&String> =
                    keys.into_iter().filter(|k| e.get(k.as_str()) != f.get(k.as_str())).collect();
                differing.push(json!({"name": n, "fields": fields}));
            }
        }
    }
    let only_other: Vec<&String> = other
        .iter()
        .filter(|(n, e)| taken(e) && !one.contains_key(*n))
        .map(|(n, _)| n)
        .collect();
    let compared = |m: &std::collections::BTreeMap<String, Value>| m.values().filter(|e| taken(e)).count();
    let (c1, c2) = (compared(&one), compared(&other));
    if c1 == 0 && c2 == 0 {
        return Err("no element to compare on either side (refused, no agreement)".into());
    }
    let verdict = differing.is_empty() && only_one.is_empty() && only_other.is_empty();
    let first = |v: &[&String]| v.iter().take(20).map(|s| (*s).clone()).collect::<Vec<_>>();
    let doc = json!({
        "tool": "feynkit-bases compare-elements",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "model_order_ghost": h1, "form": form.as_deref().unwrap_or("every form"),
        "compared": {"one": c1, "other": c2},
        "not_compared": {"one": one.len() - c1, "other": other.len() - c2},
        "equal": equal,
        "differing": {"count": differing.len(), "first": differing.iter().take(20).collect::<Vec<_>>()},
        "only_in_one": {"count": only_one.len(), "first": first(&only_one)},
        "only_in_other": {"count": only_other.len(), "first": first(&only_other)},
        "verdict": if verdict { "equal" } else { "different" },
    });
    match a.opt("out")? {
        Some(f) => std::fs::write(f, format!("{doc:#}\n")).map_err(|e| format!("{f}: {e}"))?,
        None => println!("{doc:#}"),
    }
    Ok(verdict)
}

/// The elements of an `all-order` output file (checked against the model, the order and the ghost number).
fn read_all_order(
    path: &Path,
    m: &Model,
    name: &str,
    order: u32,
    ghost: i32,
) -> Res<Vec<feynkit_renorm::matching::Element>> {
    let text = read_input_text(path, "basis").map_err(|e| e.to_string())?;
    let doc: Value = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    if doc["model"] != json!(name)
        || doc["order"] != json!(order)
        || doc["ghost_number"] != json!(ghost)
    {
        return Err(format!(
            "{}: an all-order basis of model {}, order {}, ghost number {} (wanted {name}, {order}, {ghost}; refused)",
            path.display(),
            doc["model"],
            doc["order"],
            doc["ghost_number"]
        ));
    }
    if !doc["forms"].is_null() {
        return Err(format!(
            "{}: the forms built are {} only: no full basis for a fit (refused)",
            path.display(),
            doc["forms"]
        ));
    }
    doc["elements"]
        .as_array()
        .ok_or("an all-order file without elements")?
        .iter()
        .map(|e| feynkit_renorm::order_loop::basis_element(m, e, e["form"] == json!("e")))
        .collect()
}

fn fit_cost(args: &[String]) -> Res<bool> {
    use feynkit_renorm::{
        fit_cost::{fit_layout, restoring_layout, synthetic_data},
        matching::OrderContext,
        orders::{ClassSelection, FitOptions, KeyData, elements, fit_classes, match_local},
        readout::Readout,
    };
    let a = Args::parse(
        args,
        &["pilot", "restoring"],
        &[
            "port-model",
            "order",
            "ghost",
            "sampling-margin",
            "class",
            "basis",
            "bases",
            "out",
            "records",
            "run-model",
            "target",
        ],
    )?;
    let order = order_of(&a)?.ok_or("--order is required")?;
    if let Some(dir) = a.opt("records")? {
        return record_fit_cost(&a, order, Path::new(dir));
    }
    let ghost: i32 = a
        .one("ghost")?
        .parse()
        .map_err(|e| format!("--ghost: {e}"))?;
    let (name, m, sampling) = model_at(&a, order)?;
    let out = PathBuf::from(a.one("out")?);
    let pilot = a.flag("pilot")?;
    let restoring = a.flag("restoring")?;
    let started = std::time::Instant::now();
    let ctx = match a.opt("bases")? {
        Some(dir) => {
            let [q, n, s] = paths(Path::new(dir), &name, &m);
            feynkit_renorm::order_loop::read_context(
                &m,
                order,
                &feynkit_renorm::order_loop::BasesPaths {
                    counterterm: q,
                    breaking: n,
                    singular: s,
                },
            )
            .map_err(|e| e.to_string())?
        }
        None => {
            if restoring {
                return Err("--restoring needs --bases DIR (Q of the order)".into());
            }
            OrderContext::new(&m, order, Basis::default(), None, None).map_err(|e| e.to_string())?
        }
    };
    let context_seconds = started.elapsed().as_secs_f64();
    let only: Vec<Vec<String>> = a
        .many("class")?
        .iter()
        .map(|c| {
            feynkit_renorm::classes::canonical(
                &m,
                &c.split_whitespace().map(str::to_owned).collect::<Vec<_>>(),
            )
        })
        .collect();
    let t = std::time::Instant::now();
    let (mut els, source) = match a.opt("basis")? {
        Some(f) => (
            read_all_order(Path::new(f), &m, &name, order, ghost)?,
            format!("file {f}"),
        ),
        None => {
            let b = feynkit_renorm::bases::all_order_basis_on(
                &m,
                ghost,
                order,
                (!only.is_empty()).then_some(only.as_slice()),
            )
            .map_err(|e| e.to_string())?;
            (elements(&b), "built (bases::all_order_basis_on)".to_owned())
        }
    };
    let basis_seconds = t.elapsed().as_secs_f64();
    let classes: Vec<Vec<String>> = if only.is_empty() {
        fit_classes(&ctx, ghost).map_err(|e| e.to_string())?
    } else {
        let wanted: std::collections::BTreeSet<&Vec<String>> = only.iter().collect();
        els.retain(|e| {
            e.classes
                .iter()
                .any(|c| wanted.contains(&feynkit_renorm::classes::canonical(&m, c)))
        });
        let cs: std::collections::BTreeSet<Vec<String>> =
            els.iter().flat_map(|e| e.classes.clone()).collect();
        cs.into_iter().collect()
    };
    let complex = ghost != 0 || ctx.complex_parameters();
    let opts = FitOptions::default();
    let layout = fit_layout(&ctx, &els, &classes, &opts, complex).map_err(|e| e.to_string())?;
    let mut doc = json!({
        "tool": "feynkit-bases fit-cost",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "port_model": name, "order": order, "ghost_number": ghost, "complex": complex,
        "basis": {"source": source, "elements": els.len(), "seconds": basis_seconds},
        "context_seconds": context_seconds,
        "part": (!only.is_empty()).then(|| only.iter().map(|c| c.join(" ")).collect::<Vec<_>>()),
        "layout": layout.to_json(),
    });
    if let Some(s) = sampling {
        doc["sampling"] = s;
    }
    if pilot {
        let t = std::time::Instant::now();
        let data = synthetic_data(&ctx, &els).map_err(|e| e.to_string())?;
        let mut c = symbolica::atom::Atom::num(1);
        for _ in 1..order {
            c *= symbolica::atom::Atom::num(-1) * symbolica::atom::Atom::i();
        }
        let amp = feynkit_renorm::functional::LocalFunctional::integrate(
            data.density()
                .scale(m.fields(), &c.expand())
                .map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
        let data_seconds = t.elapsed().as_secs_f64();
        let kd = KeyData::new(
            order,
            [((0, 1), amp)].into(),
            Default::default(),
            true,
            Default::default(),
        )
        .map_err(|e| e.to_string())?;
        let sel = if only.is_empty() {
            ClassSelection::Enumeration
        } else {
            ClassSelection::subset(&classes, "the pilot's classes (feynkit-bases fit-cost)")
        };
        let t = std::time::Instant::now();
        let fit = match_local(
            &ctx,
            &kd,
            &[Readout::kf(0, 1).map_err(|e| e.to_string())?],
            &els,
            &sel,
            &opts,
        );
        let fit_seconds = t.elapsed().as_secs_f64();
        doc["pilot"] = match fit {
            Ok(r) => {
                let nonzero = r.coefficients().values().filter(|p| !p.is_empty()).count();
                // the fitted coefficients as text (channel, element, exponents, real and imaginary parts), hashed:
                // two builds of the fit compare their results by this digest
                let mut text = String::new();
                for (t, per) in &r.channels {
                    for (name, poly) in per {
                        for (e, c) in poly {
                            text.push_str(&format!("{t};{name};{e:?};{};{}\n", c.re, c.im));
                        }
                    }
                }
                let digest = feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
                json!({"data": "synthetic, full support (fit_cost::synthetic_data)", "data_seconds": data_seconds,
                       "fit_seconds": fit_seconds, "outcome": feynkit_renorm::fit_cost::fit_outcome(&r.dimensions),
                       "nonzero_coefficients": nonzero, "coefficients_sha256": digest,
                       "dimensions": r.dimensions.record("pilot").to_json().to_serde()})
            }
            Err(e) => {
                json!({"data_seconds": data_seconds, "fit_seconds": fit_seconds, "outcome": format!("refused: {e}")})
            }
        };
    }
    if restoring {
        let t = std::time::Instant::now();
        let r = restoring_layout(&ctx, opts.max_primes).map_err(|e| e.to_string())?;
        doc["restoring"] = r.to_json();
        doc["restoring"]["seconds"] = json!(t.elapsed().as_secs_f64());
    }
    doc["seconds"] = json!(started.elapsed().as_secs_f64());
    std::fs::write(&out, format!("{doc:#}\n")).map_err(|e| format!("{}: {e}", out.display()))?;
    println!("{doc:#}");
    Ok(true)
}

/// `fit-cost --records DIR --run-model FILE --order L [--target T]`: the joint fits of the step's keys on a run's
/// class records (`DIR/<class>/class_record.json`, read by the reader of class records), one fit per key and ghost
/// number, timed: a MEASUREMENT (`fit_cost::record_fits`; the records are not bound by a verdict, nothing is a result).
fn record_fit_cost(a: &Args, order: u32, dir: &Path) -> Res<bool> {
    use feynkit_renorm::{fit_cost::record_fits, matching::OrderContext, orders::FitOptions};
    let target: u32 = match a.opt("target")? {
        Some(t) => t.parse().map_err(|e| format!("--target {t:?}: {e}"))?,
        None => order,
    };
    let (name, m, sampling) = model_at(a, order)?;
    let run_model = a.one("run-model")?;
    let model_text = std::fs::read_to_string(run_model).map_err(|e| format!("{run_model}: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let mut records = Vec::new();
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.join("class_record.json").is_file())
        .collect();
    dirs.sort();
    for d in &dirs {
        let p = d.join("class_record.json");
        let text = std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        records.push((p.display().to_string(), text));
    }
    let started = std::time::Instant::now();
    let ctx =
        OrderContext::new(&m, order, Basis::default(), None, None).map_err(|e| e.to_string())?;
    let (read, fits) = record_fits(&ctx, &model_text, &records, target, &FitOptions::default())?;
    let mut doc = json!({
        "tool": "feynkit-bases fit-cost --records",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "port_model": name, "order": order, "target": target,
        "records": {"dir": dir.display().to_string(), "read": read, "run_model": run_model,
                    "run_model_sha256": feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes())},
        "note": "a MEASUREMENT of the joint fits on the run's class records: the records are not bound by a gate verdict; nothing here is a result",
        "fits": fits.iter().map(|f| json!({"ghost_number": f.ghost, "key": [f.key.0, f.key.1], "classes": f.classes,
            "columns": f.columns, "seconds": f.seconds, "outcome": f.outcome,
            "coefficients_sha256": f.coefficients_sha256})).collect::<Vec<_>>(),
        "seconds": started.elapsed().as_secs_f64(),
    });
    if let Some(s) = sampling {
        doc["sampling"] = s;
    }
    std::fs::write(&out, format!("{doc:#}\n")).map_err(|e| format!("{}: {e}", out.display()))?;
    println!("{doc:#}");
    Ok(true)
}
