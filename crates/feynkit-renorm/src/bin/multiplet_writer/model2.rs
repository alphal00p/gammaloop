//! The physical renormalised model of an order store at any loop order and its checks, as subcommands
//! of `feynkit-multiplet-writer`.
//!
//! * [`physical_store`]: the composition of the physical file: every bookkeeping-B\* entry of the
//!   store left out (`E<l>`, `hatDelta<l>`, `deltaS<l>_eta`, `Lambda<l>`), then `S0`, `Delta1` and
//!   `b_d` of every `deltaS<l>`, `DeltaS<l>` added by [`feynkit_renorm::writer::full_store`] (every
//!   loop order of the store).
//! * [`read_pinned`]: a file read by pin (its bytes and their sha256), the first read of a command.
//! * [`pinned_basis`]: the native all-order basis of one ghost number with the stable names of the
//!   pinned manifest ([`AllOrderBasis::pin`]: every native element identified BY VALUE with one
//!   element of the given export, which gives only its name and digest).
//! * `readback`: the written file READ BACK and compared with the store, entry by entry,
//!   key by key, coupling monomial by coupling monomial, exactly (the parameters' rational numbers
//!   times the basis operators of the file against the store's coefficient; where the
//!   difference is not the zero functional in canonical form, the crate's one recorded zero decision).
//! * `vetting`: the hand-vetting sheet, from the FILE only.
//! * `usable`: schema, run admission, FeynKit's loader, the generator's scheme, the
//!   minimal form.
//! * [`physical_texts`]: the physical file's texts (the conventions block, the library's
//!   insertion-model texts replaced); `leaves`: two files compared leaf by leaf.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::Read as _;
use std::process::ExitCode;

use feynkit_renorm::{
    bases::{AllOrderBasis, all_order_basis},
    functional::{Density, LocalFunctional, heads, parameter},
    group_graphs::sha256_hex,
    spec::Model,
    store::{Bookkeeping, OrderStore, Role, StoreEntry, json::Json},
};
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

pub fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|k| args.get(k + 1).cloned())
}

// ------------------------------------------------------------------------------------------ pins and composition

/// The bytes of `path`, refused unless their sha256 is `want` (64 hexadecimal digits).
pub fn read_pinned(path: &str, want: &str, what: &str) -> Result<Vec<u8>, String> {
    if want.len() != 64 || !want.chars().all(|c| c.is_ascii_hexdigit()) {
        return Err(format!(
            "{what}: the pin {want:?} is not a sha256 (64 hexadecimal digits)"
        ));
    }
    let bytes = std::fs::read(path).map_err(|e| format!("{what}: {path}: {e}"))?;
    let got = sha256_hex(&bytes);
    if got != want.to_ascii_lowercase() {
        return Err(format!(
            "{what}: {path} has sha256 {got}, the pin is {want}: refused (nothing else was read)"
        ));
    }
    Ok(bytes)
}

/// The store of the PHYSICAL renormalised file (`S_0`, `Delta_1`, `deltaS<l>`, `DeltaS<l>`, the
/// bookkeeping-A images `bd_*<l>`; never a bookkeeping-B\* object): the store without its
/// bookkeeping-B\* entries, completed by [`feynkit_renorm::writer::full_store`] (`S0`, `Delta1` and
/// `b_d` of every `deltaS<l>`, `DeltaS<l>` of every loop order it holds). Returns the store and the
/// names left out.
///
/// # Errors
///
/// The store's refusals; `full_store`'s (a loop order without `deltaS<l>` or `DeltaS<l>`).
pub fn physical_store(m: &Model, lower: &OrderStore) -> Result<(OrderStore, Vec<String>), String> {
    let e = |x: &dyn std::fmt::Display| x.to_string();
    let mut kept = OrderStore::new(lower.model(), lower.target()).map_err(|x| e(&x))?;
    for b in lower.basis() {
        kept.add_basis(b.clone(), m.fields()).map_err(|x| e(&x))?;
    }
    let mut left_out = Vec::new();
    for entry in lower.entries() {
        if entry.bookkeeping == Bookkeeping::B {
            left_out.push(entry.name.clone());
            continue;
        }
        kept.add(entry.clone()).map_err(|x| e(&x))?;
        if let Some(n) = lower.restoring_normalisation(&entry.name) {
            kept.set_restoring_normalisation(&entry.name, n.clone())
                .map_err(|x| e(&x))?;
        }
    }
    let full = feynkit_renorm::writer::full_store(m, &kept)?;
    Ok((full, left_out))
}

/// The native all-order basis of the ghost number of a pinned export (`.json.gz` with
/// `ghost_number` and `elements`), its names and digests pinned to the export's by value.
pub fn pinned_basis(m: &Model, path: &str, sha: &str) -> Result<(i32, AllOrderBasis), String> {
    let bytes = read_pinned(path, sha, "--all-order-basis")?;
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..])
        .read_to_string(&mut text)
        .map_err(|e| format!("--all-order-basis {path}: {e}"))?;
    let doc: Value =
        serde_json::from_str(&text).map_err(|e| format!("--all-order-basis {path}: {e}"))?;
    if doc["model"].as_str() != Some(m.name()) {
        return Err(format!(
            "--all-order-basis {path}: model {} is not {}",
            doc["model"],
            m.name()
        ));
    }
    let ghost = doc["ghost_number"]
        .as_i64()
        .ok_or_else(|| format!("--all-order-basis {path}: no ghost_number"))?
        as i32;
    let mut oracle = Vec::new();
    for el in doc["elements"].as_array().into_iter().flatten() {
        let (Some(n), Some(d), Some(dens)) = (
            el["name"].as_str(),
            el["digest"].as_str(),
            el["density"].as_str(),
        ) else {
            return Err(format!(
                "--all-order-basis {path}: an element without name, digest or density"
            ));
        };
        let f = LocalFunctional::from_oracle(m.fields(), dens)
            .map_err(|e| format!("--all-order-basis {path}: {n}: {e}"))?;
        oracle.push((n.to_owned(), d.to_owned(), f));
    }
    let mut basis = all_order_basis(m, ghost)
        .map_err(|e| format!("the native all-order basis of ghost number {ghost}: {e}"))?;
    if basis.len() != oracle.len() {
        return Err(format!(
            "the native all-order basis of ghost number {ghost} has {} elements, the pinned export {}: refused",
            basis.len(),
            oracle.len()
        ));
    }
    basis
        .pin(m, &oracle)
        .map_err(|e| format!("pinning the native basis of ghost number {ghost} to {path}: {e}"))?;
    Ok((ghost, basis))
}

/// `extensions.hepkit_renorm.provenance` of a written document set to `block`.
pub fn set_provenance(doc: &mut Json, block: Json) -> Result<(), String> {
    let Json::Object(items) = doc else {
        return Err("the document is not an object".into());
    };
    let Some((_, ext)) = items.iter_mut().find(|(k, _)| k == "extensions") else {
        return Err("the document has no extensions".into());
    };
    let Json::Object(ext) = ext else {
        return Err("extensions is not an object".into());
    };
    let Some((_, hr)) = ext.iter_mut().find(|(k, _)| k == "hepkit_renorm") else {
        return Err("the document has no extensions.hepkit_renorm".into());
    };
    if hr.get("provenance").is_some() {
        return Err("the document already has a provenance block".into());
    }
    hr.set("provenance", block);
    Ok(())
}

/// Every string of `block` made relative to `root`: `<root>/x` becomes `x`, a bare `root` becomes
/// `<path-root>` (the publication form).
pub fn relativise(block: &mut Json, root: &str) {
    match block {
        Json::Str(s) => {
            *s = s
                .replace(&format!("{root}/"), "")
                .replace(root, "<path-root>");
        }
        Json::Array(items) => items.iter_mut().for_each(|x| relativise(x, root)),
        Json::Object(items) => items.iter_mut().for_each(|(_, x)| relativise(x, root)),
        _ => {}
    }
}

/// The host paths in a text: every occurrence of `/shared/`, `/common/`, `/home/`, `/tmp/` or `/nix/`,
/// with 40 characters of context.
pub fn host_paths(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for pat in ["/shared/", "/common/", "/home/", "/tmp/", "/nix/"] {
        for (k, _) in text.match_indices(pat) {
            let end = (k + 40).min(text.len());
            let end = (end..text.len())
                .find(|&e| text.is_char_boundary(e))
                .unwrap_or(text.len());
            out.push(text[k..end].to_owned());
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ the physical file's texts

/// The writer's own conventions sentence (`writer.rs`, every model file).
const WRITER_CONVENTIONS: &str = "vertex = i V (package leg order); grassmann_order = the odd legs in that order; P(mu,k) incoming momentum of leg k";

/// The library's texts of `extensions.hepkit_renorm.lagrangian` that a PHYSICAL file replaces: (member,
/// the library's text, the physical file's text). The library writes them for every model in the
/// internal-parameter form, the insertion model of the next order included (whose bytes the order loop
/// pins), so the library keeps them and the physical file corrects them here (the insertion-model
/// objects and pieces it does not hold, the pivot rule per piece and coupling-order class, the units,
/// plain names).
const LAGRANGIAN_TEXTS: [(&str, &str, &str); 5] = [
    (
        "formula",
        "S_ren = S_0 + sum_{l >= 1} (1/(16 pi^2))^l sum_alpha [sum_j eps^-j P(deltaS<l>__<alpha>__pole<j>) + P(DeltaS<l>__<alpha>__fin)] Q_alpha; insertion model: + sum_n eta^n P(Estar<l>__<alpha>__eta<n>), P(hatDeltaStar<l>__<alpha>__eta<n>)",
        "S_ren = S_0 + sum_{l >= 1} (1/(16 pi^2))^l sum_alpha [sum_j eps^-j P(deltaS<l>__<alpha>__pole<j>) + P(DeltaS<l>__<alpha>__fin)] Q_alpha",
    ),
    (
        "keys",
        "names <object><l>__<element>__<piece>__<monomial>: piece pole<j> (eps^-j), fin (eps^0 of the action), eta<n> (B* remainders); monomial: the input couplings with their powers (table monomials: abbreviation -> parameter); without __<monomial>: the sum over the monomials; with a coupling-order class instead (GB2YUK2): the sum over that class. The meaning of every parameter: extensions.hepkit_renorm.parameters. An auxiliary table (deltaS<l>_eta, Lambda<l>) uses t<r>em<k>",
        "names <object><l>__<element>__<piece>__<monomial>: piece pole<j> (eps^-j), fin (eps^0 of the action); monomial: the input couplings with their powers (table monomials: abbreviation -> parameter); without __<monomial>: the sum over the monomials; with a coupling-order class instead (GB2YUK2): the sum over that class. The meanings of the counterterm parameters are recorded in extensions.hepkit_renorm.parameters.",
    ),
    (
        "units",
        "the coefficients are in loop-factor units: the couplings carry i (1/(16 pi^2))^l and the powers of eps and eta",
        "the coefficients are in loop-factor units: a coupling of loop order l contains (1/(16 pi^2))^l and the powers of eps; the value of a partial counterterm parameter is its numerical coefficient times its coupling monomial, i.e. the coefficient of Q_alpha in the action before the loop factor and the power of eps are applied (formula); the vertex i is not in it; the factor i of a vertex rule (i times the vertex function) is carried by its coupling, colour and Lorentz structures together",
    ),
    (
        "parts",
        "one parameter per element, piece and monomial (its expression is the exact number times the monomial; the number alone: parameters[<name>].coefficient). Vertex rules in minimal form: per coupling-order class the elements whose rows (numbers per monomial) are a basis are pivots, the couplings are the pivots' parameters of the class, and each structure is the pivot's operator plus the exact multiples of the other elements of the class; so the parameters of a non-pivot element enter no coupling, and switching a piece off is done on the pivot parameters (the class sum follows its monomial parameters)",
        "one parameter per element, piece and monomial (its expression is the exact number times the monomial; the number alone: parameters[<name>].coefficient). For each object, loop order, field class, piece and coupling-order class the writer chooses as pivots elements whose coefficient rows (numbers per monomial) are independent; every other element's row is an exact rational combination of them. The Lorentz structure of a pivot's cells holds its own operator plus those rational multiples of the other elements' operators, and the cells' couplings carry the pivot's parameter (a monomial parameter or a class sum). A printed coupling may include several pivot contributions, Laurent powers and explicit external factors. To remove a counterterm piece from the vertices, remove its pivot contributions consistently. A coupling-order-class parameter is the sum of its monomial parameters (top-level parameters), so it changes with them.",
    ),
    (
        "bd",
        "b_d deltaS<l>, b_d DeltaS<l> (bookkeeping A) use the parameters of deltaS<l>, DeltaS<l> with the unit rules of b_d Q_alpha",
        "b_d deltaS<l>, b_d DeltaS<l> (the operators bd_deltaS<l>, bd_DeltaS<l>: the linearised Slavnov-Taylor operator b_d applied to the counterterms, conventions.brst) use the parameters of deltaS<l>, DeltaS<l> with the unit rules of b_d Q_alpha",
    ),
];

/// The library's name text of the pinned basis and the physical file's.
const BASIS_NAMES_TEXT: (&str, &str) = (
    "pinned: the oracle's all-order basis (names and digests of its export)",
    "pinned: the all-order basis exported by the project's earlier reference program (the names and digests of its export)",
);

/// The objects of `lagrangian.objects` that only the insertion model holds.
const INSERTION_OBJECTS: [&str; 3] = ["Estar", "hatDeltaStar", "Sq"];

/// A member of an object, mutable.
fn member_mut<'a>(j: &'a mut Json, key: &str) -> Option<&'a mut Json> {
    match j {
        Json::Object(items) => items.iter_mut().find(|(k, _)| k == key).map(|(_, v)| v),
        _ => None,
    }
}

/// The texts of a PHYSICAL file, set in the written document of loop order 2:
/// `extensions.hepkit_renorm.conventions` becomes an object, the writer's sentence (`vertex_rules`)
/// followed by the stated texts (`stated`, an object of texts, or null for none), and the library's
/// texts of `lagrangian` that describe the insertion model or are imprecise are replaced
/// ([`LAGRANGIAN_TEXTS`], [`BASIS_NAMES_TEXT`], [`INSERTION_OBJECTS`]). Every replacement checks
/// the text it replaces: a library text other than the expected one is a refusal, never a silent
/// overwrite; the insertion-model objects are dropped only if no parameter of the file belongs to
/// them and no piece is an `eta<n>`. No value, parameter, basis or rule is touched.
pub fn physical_texts(doc: &mut Json, stated: Json) -> Result<(), String> {
    let ext = member_mut(doc, "extensions")
        .and_then(|e| member_mut(e, "hepkit_renorm"))
        .ok_or("the document has no extensions.hepkit_renorm")?;
    // the conventions: the writer's sentence, then the stated texts
    match ext.get("conventions") {
        Some(Json::Str(s)) if s == WRITER_CONVENTIONS => {}
        other => {
            return Err(format!(
                "extensions.hepkit_renorm.conventions is {other:?}, not the writer's sentence"
            ));
        }
    }
    let mut conventions = vec![("vertex_rules".to_owned(), Json::str(WRITER_CONVENTIONS))];
    match stated {
        Json::Null => {}
        Json::Object(items) => {
            for (k, v) in items {
                if conventions.iter().any(|(c, _)| *c == k) {
                    return Err(format!("--conventions: the member {k} is the writer's"));
                }
                fn texts_only(v: &Json) -> bool {
                    match v {
                        Json::Str(_) => true,
                        Json::Array(xs) => xs.iter().all(texts_only),
                        Json::Object(xs) => xs.iter().all(|(_, x)| texts_only(x)),
                        _ => false,
                    }
                }
                if !texts_only(&v) {
                    return Err(format!("--conventions: the member {k} is not a text"));
                }
                conventions.push((k, v));
            }
        }
        _ => return Err("--conventions: not an object of texts".into()),
    }
    ext.set("conventions", Json::Object(conventions));
    // the file holds no insertion-model object, piece or table
    if ext.get("auxiliary").is_some() {
        return Err("the file holds auxiliary tables: not the physical texts".into());
    }
    if let Some(Json::Object(params)) = ext.get("parameters") {
        for (name, rec) in params {
            let object = match rec.get("object") {
                Some(Json::Str(o)) => o.as_str(),
                _ => continue,
            };
            let piece = match rec.get("piece") {
                Some(Json::Str(p)) => p.as_str(),
                _ => "",
            };
            let piece_ok = piece == "fin"
                || piece
                    .strip_prefix("pole")
                    .is_some_and(|j| !j.is_empty() && j.bytes().all(|b| b.is_ascii_digit()));
            if !matches!(object, "deltaS" | "DeltaS") || !piece_ok {
                return Err(format!(
                    "the parameter {name} (object {object}, piece {piece}) is not of the physical file"
                ));
            }
        }
    }
    // the lagrangian texts (written by the internal-parameter form only)
    let Some(lag) = member_mut(ext, "lagrangian") else {
        return Ok(());
    };
    for (key, old, new) in LAGRANGIAN_TEXTS {
        match lag.get(key) {
            Some(Json::Str(s)) if s == old => lag.set(key, Json::str(new)),
            other => {
                return Err(format!(
                    "lagrangian.{key} is {other:?}, not the library text this correction replaces"
                ));
            }
        }
    }
    let names = member_mut(lag, "names").ok_or("lagrangian has no names")?;
    let Json::Object(items) = names else {
        return Err("lagrangian.names is not an object".into());
    };
    for (_, v) in items.iter_mut() {
        match v {
            Json::Str(s) if s == BASIS_NAMES_TEXT.0 => *s = BASIS_NAMES_TEXT.1.to_owned(),
            other => {
                return Err(format!(
                    "lagrangian.names holds {other:?}, not the library text this correction replaces"
                ));
            }
        }
    }
    let objects = member_mut(lag, "objects").ok_or("lagrangian has no objects")?;
    let Json::Object(items) = objects else {
        return Err("lagrangian.objects is not an object".into());
    };
    for o in INSERTION_OBJECTS {
        if !items.iter().any(|(k, _)| k == o) {
            return Err(format!("lagrangian.objects has no {o}: not the library text"));
        }
    }
    items.retain(|(k, _)| !INSERTION_OBJECTS.contains(&k.as_str()));
    Ok(())
}

// ------------------------------------------------------------------------------------------ leaf-by-leaf comparison

/// The members of `extensions.hepkit_renorm` that hold values (the basis, the coefficient and
/// parameter records, the maps): no leaf of them may change in a correction of texts.
const VALUE_MEMBERS: [&str; 9] = [
    "basis",
    "parameters",
    "monomials",
    "renormalisation_constants",
    "reverse_map",
    "operators",
    "regularization",
    "schema",
    "writer",
];

/// Every leaf of a value: (JSON pointer, value); an empty array or object is a leaf.
fn leaves_of<'a>(v: &'a Value, path: String, out: &mut BTreeMap<String, &'a Value>) {
    match v {
        Value::Object(o) if !o.is_empty() => {
            for (k, x) in o {
                let k = k.replace('~', "~0").replace('/', "~1");
                leaves_of(x, format!("{path}/{k}"), out);
            }
        }
        Value::Array(a) if !a.is_empty() => {
            for (i, x) in a.iter().enumerate() {
                leaves_of(x, format!("{path}/{i}"), out);
            }
        }
        _ => {
            out.insert(path, v);
        }
    }
}

/// The JSON pointer of a member of `extensions.hepkit_renorm` named in dotted form with zero-based
/// list indices (`conventions.known_properties[0]`, `provenance.stated.closed_limits[0].opened`).
fn member_pointer(key: &str) -> Result<String, String> {
    let mut ptr = String::from("/extensions/hepkit_renorm");
    for seg in key.split('.') {
        let (name, rest) = seg.split_at(seg.find('[').unwrap_or(seg.len()));
        if name.is_empty() || name.contains(['/', '~', ']']) {
            return Err(format!("{key}: the segment {seg:?} is not a member name"));
        }
        ptr.push('/');
        ptr.push_str(name);
        let mut rest = rest;
        while let Some(r) = rest.strip_prefix('[') {
            let (n, r) = r
                .split_once(']')
                .ok_or(format!("{key}: an index without ']'"))?;
            if n.is_empty() || !n.bytes().all(|b| b.is_ascii_digit()) {
                return Err(format!("{key}: the index {n:?} is not a number"));
            }
            ptr.push('/');
            ptr.push_str(n);
            rest = r;
        }
        if !rest.is_empty() {
            return Err(format!("{key}: {rest:?} after an index"));
        }
    }
    Ok(ptr)
}

/// The keys of a texts file (an object: key = a member in the dotted form of [`member_pointer`]).
fn texts_of(path: &str) -> Result<(serde_json::Map<String, Value>, String), String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    let v: Value = serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))?;
    let Value::Object(o) = v else {
        return Err(format!("{path}: not an object"));
    };
    Ok((o, sha256_hex(&bytes)))
}

/// `members --model <file> --texts <texts.json> [--report <out.json>]`: every entry of the texts
/// file (key: a member of `extensions.hepkit_renorm` in dotted form, value: its complete new value)
/// compared with that member of the model file, exactly (equal JSON values: a string byte for
/// byte). Prints "<n> of <m> equal"; passes when all are.
pub fn members(args: &[String]) -> ExitCode {
    let run = || -> Result<bool, String> {
        let (Some(model), Some(texts)) = (arg(args, "--model"), arg(args, "--texts")) else {
            return Err("usage: members --model <file> --texts <texts.json> [--report <out.json>]".into());
        };
        let bytes = std::fs::read(&model).map_err(|e| format!("{model}: {e}"))?;
        let doc: Value = serde_json::from_slice(&bytes).map_err(|e| format!("{model}: {e}"))?;
        let (entries, texts_sha) = texts_of(&texts)?;
        println!(
            "MEMBERS model {} (sha256 {}) against texts {} (sha256 {texts_sha})",
            model.rsplit('/').next().unwrap_or(&model),
            sha256_hex(&bytes),
            texts.rsplit('/').next().unwrap_or(&texts)
        );
        let mut rows = Vec::new();
        let mut equal = 0usize;
        for (key, want) in &entries {
            let ptr = member_pointer(key)?;
            let got = doc.pointer(&ptr);
            let same = got == Some(want);
            equal += usize::from(same);
            let detail = match (got, want) {
                (Some(Value::String(g)), Value::String(w)) if !same => {
                    let k = g.bytes().zip(w.bytes()).take_while(|(a, b)| a == b).count();
                    format!("strings differ from byte {k} (file {} bytes, text {} bytes)", g.len(), w.len())
                }
                (None, _) => "absent from the file".to_owned(),
                _ if !same => "values differ".to_owned(),
                (_, Value::String(w)) => format!("{} bytes", w.len()),
                _ => "equal".to_owned(),
            };
            println!("{} {key} ({ptr}): {detail}", if same { "EQUAL" } else { "DIFFER" });
            rows.push(serde_json::json!({"key": key, "pointer": ptr, "equal": same, "detail": detail}));
        }
        let pass = equal == entries.len() && !entries.is_empty();
        println!("MEMBERS {equal} of {} equal: {}", entries.len(), if pass { "PASS" } else { "FAIL" });
        if let Some(out) = arg(args, "--report") {
            let rep = serde_json::json!({
                "model": {"file": model.rsplit('/').next(), "sha256": sha256_hex(&bytes)},
                "texts": {"file": texts.rsplit('/').next(), "sha256": texts_sha},
                "equal": equal, "entries": entries.len(), "rows": rows, "pass": pass,
            });
            std::fs::write(&out, serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?)
                .map_err(|e| format!("{out}: {e}"))?;
        }
        Ok(pass)
    };
    match run() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("REFUSE members: {e}");
            ExitCode::from(2)
        }
    }
}

/// `leaves --a <old.json> --b <new.json> [--allow-texts <texts.json>] [--allow-file <list>]
/// [--report <out.json>]`: two model files compared leaf by leaf. Passes when the bytes before the
/// last top-level member `extensions` are identical, every leaf outside `/extensions/hepkit_renorm`
/// is identical, and no leaf of [`VALUE_MEMBERS`] changed; with an allow-list (the members of a
/// texts file, and the members of a list file, one dotted member per line, `#` comments), also every
/// changed leaf lies in an allowed member. Prints (and reports) every changed, added or removed
/// leaf.
pub fn leaves(args: &[String]) -> ExitCode {
    match leaves_inner(args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("REFUSE leaves: {e}");
            ExitCode::from(2)
        }
    }
}

fn leaves_inner(args: &[String]) -> Result<bool, String> {
    let (Some(a), Some(b)) = (arg(args, "--a"), arg(args, "--b")) else {
        return Err("usage: leaves --a <old.json> --b <new.json> [--allow-texts <texts.json>] [--allow-file <list>] [--report <out.json>]".into());
    };
    // the allowed members, as JSON pointers
    let mut allowed: Option<Vec<String>> = None;
    if let Some(t) = arg(args, "--allow-texts") {
        let (entries, _) = texts_of(&t)?;
        let list = allowed.get_or_insert_with(Vec::new);
        for k in entries.keys() {
            list.push(member_pointer(k)?);
        }
    }
    if let Some(f) = arg(args, "--allow-file") {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("{f}: {e}"))?;
        let list = allowed.get_or_insert_with(Vec::new);
        for line in text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
            list.push(member_pointer(line)?);
        }
    }
    let is_allowed = |p: &str| match &allowed {
        None => true,
        Some(l) => l
            .iter()
            .any(|pre| p == pre || p.strip_prefix(pre.as_str()).is_some_and(|r| r.starts_with('/'))),
    };
    let mut not_allowed: Vec<String> = Vec::new();
    let (ta, tb) = (
        std::fs::read(&a).map_err(|e| format!("{a}: {e}"))?,
        std::fs::read(&b).map_err(|e| format!("{b}: {e}"))?,
    );
    // the bytes before the member `extensions` (the writer prints it last)
    let cut = |t: &[u8], name: &str| -> Result<usize, String> {
        let pat = b"\n \"extensions\": {";
        let k = t
            .windows(pat.len())
            .position(|w| w == pat)
            .ok_or(format!("{name}: no top-level member extensions"))?;
        if t.windows(pat.len()).skip(k + 1).any(|w| w == pat) {
            return Err(format!("{name}: the member extensions twice"));
        }
        Ok(k)
    };
    let (ka, kb) = (cut(&ta, &a)?, cut(&tb, &b)?);
    let prefix_same = ta[..ka] == tb[..kb];
    let va: Value = serde_json::from_slice(&ta).map_err(|e| format!("{a}: {e}"))?;
    let vb: Value = serde_json::from_slice(&tb).map_err(|e| format!("{b}: {e}"))?;
    let ext_last = |t: &[u8], k: usize| -> bool {
        // after the member extensions only the closing brace of the document
        let mut depth = 0i64;
        let mut in_str = false;
        let mut esc = false;
        for (i, &c) in t[k..].iter().enumerate() {
            if in_str {
                match (esc, c) {
                    (true, _) => esc = false,
                    (false, b'\\') => esc = true,
                    (false, b'"') => in_str = false,
                    _ => {}
                }
                continue;
            }
            match c {
                b'"' => in_str = true,
                b'{' | b'[' => depth += 1,
                b'}' | b']' => {
                    depth -= 1;
                    if depth == 0 {
                        return t[k + i + 1..].iter().all(|c| c.is_ascii_whitespace() || *c == b'}')
                            && t[k + i + 1..].iter().filter(|c| **c == b'}').count() == 1;
                    }
                }
                _ => {}
            }
        }
        false
    };
    let (la, lb) = (ext_last(&ta, ka), ext_last(&tb, kb));
    let (mut fa, mut fb) = (BTreeMap::new(), BTreeMap::new());
    leaves_of(&va, String::new(), &mut fa);
    leaves_of(&vb, String::new(), &mut fb);
    let inside = |p: &str| p.starts_with("/extensions/hepkit_renorm/");
    let member = |p: &str| -> String {
        let rest = p.strip_prefix("/extensions/hepkit_renorm/").unwrap_or(p);
        rest.split('/').next().unwrap_or_default().to_owned()
    };
    let paths: BTreeSet<&String> = fa.keys().chain(fb.keys()).collect();
    let mut changed: Vec<Value> = Vec::new();
    let (mut outside_bad, mut value_bad) = (0usize, 0usize);
    let mut by_member: BTreeMap<String, [usize; 3]> = BTreeMap::new();
    let mut equal = (0usize, 0usize);
    for p in paths {
        let (x, y) = (fa.get(p), fb.get(p));
        if x == y {
            if inside(p) {
                equal.1 += 1;
            } else {
                equal.0 += 1;
            }
            continue;
        }
        let kind = match (x, y) {
            (Some(_), Some(_)) => 0,
            (None, Some(_)) => 1,
            _ => 2,
        };
        if !inside(p) {
            outside_bad += 1;
        } else if VALUE_MEMBERS.contains(&member(p).as_str()) {
            value_bad += 1;
        }
        let key = if inside(p) {
            member(p)
        } else {
            format!("(outside) {}", p.split('/').nth(1).unwrap_or_default())
        };
        by_member.entry(key).or_default()[kind] += 1;
        if !is_allowed(p) {
            not_allowed.push(p.clone());
        }
        let kind_name = ["changed", "added", "removed"][kind];
        changed.push(serde_json::json!({
            "path": p, "kind": kind_name,
            "old": x.copied().cloned().unwrap_or(Value::Null),
            "new": y.copied().cloned().unwrap_or(Value::Null),
        }));
    }
    let pass = prefix_same
        && la
        && lb
        && outside_bad == 0
        && value_bad == 0
        && not_allowed.is_empty()
        && va.get("extensions").and_then(Value::as_object).map(|o| o.len())
            == Some(1)
        && vb.get("extensions").and_then(Value::as_object).map(|o| o.len()) == Some(1);
    println!(
        "LEAVES {a} ({}) vs {b} ({})",
        sha256_hex(&ta),
        sha256_hex(&tb)
    );
    println!(
        "BYTES before the member extensions: {} and {} bytes, identical: {prefix_same}; extensions the last member, alone in its object: {la} {lb}",
        ka, kb
    );
    println!(
        "LEAVES identical: {} outside /extensions/hepkit_renorm, {} inside; differing: {} outside, {} in the value members {VALUE_MEMBERS:?}, {} in all",
        equal.0,
        equal.1,
        outside_bad,
        value_bad,
        changed.len()
    );
    for (m, [c, ad, rm]) in &by_member {
        println!("CHANGED in {m}: {c} changed, {ad} added, {rm} removed");
    }
    if let Some(l) = &allowed {
        println!(
            "ALLOWED members: {}; changed leaves outside them: {} {:?}",
            l.len(),
            not_allowed.len(),
            not_allowed
        );
    }
    for c in &changed {
        let short = |v: &Value| {
            let s = v.to_string();
            if s.chars().count() > 120 {
                format!("{}...", s.chars().take(120).collect::<String>())
            } else {
                s
            }
        };
        println!(
            "LEAF {} {}: {} -> {}",
            c["kind"].as_str().unwrap_or_default(),
            c["path"].as_str().unwrap_or_default(),
            short(&c["old"]),
            short(&c["new"])
        );
    }
    println!("LEAVES {}", if pass { "PASS" } else { "FAIL" });
    if let Some(out) = arg(args, "--report") {
        let rep = serde_json::json!({
            "a": {"file": a.rsplit('/').next(), "sha256": sha256_hex(&ta)},
            "b": {"file": b.rsplit('/').next(), "sha256": sha256_hex(&tb)},
            "bytes_before_extensions_identical": prefix_same,
            "extensions_last_and_alone": la && lb,
            "identical_leaves": {"outside": equal.0, "inside": equal.1},
            "differing_outside": outside_bad,
            "differing_in_value_members": value_bad,
            "value_members": VALUE_MEMBERS,
            "by_member": by_member.iter().map(|(m, [c, ad, rm])| (m.clone(), serde_json::json!({"changed": c, "added": ad, "removed": rm}))).collect::<serde_json::Map<_, _>>(),
            "allowed_members": allowed,
            "changed_outside_the_allowed_members": not_allowed,
            "leaves": changed,
            "pass": pass,
        });
        std::fs::write(
            &out,
            serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?,
        )
        .map_err(|e| format!("{out}: {e}"))?;
    }
    Ok(pass)
}

// ------------------------------------------------------------------------------------------ exact numbers and monomials

/// The terms of a sum (none for zero).
fn terms_of(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Add(a) => a.iter().collect(),
        AtomView::Num(n) if n.is_zero() => Vec::new(),
        v => vec![v],
    }
}

/// The factors of a product (or the atom itself).
fn factors_of(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Mul(m) => m.iter().collect(),
        v => vec![v],
    }
}

/// A number of the file (`(r)`, `(i)*1𝑖`, `((r)+(i)*1𝑖)`: the writer's `number_text`) as an atom.
fn file_number(text: &str) -> Result<Atom, String> {
    let t = text.replace(")*1\u{1d456}", ")*\u{1d456}");
    let a = Atom::parse(&t, "model_readback", Default::default())
        .map_err(|e| format!("the number {text:?}: {e}"))?;
    if !matches!(a.as_view(), AtomView::Num(_)) && !a.get_all_symbols(false).is_empty() {
        return Err(format!("the number {text:?} holds a symbol"));
    }
    Ok(a)
}

/// A monomial of the file's meaning table (`1`, `g^2*y_u^2`) as (name -> power).
fn file_monomial(text: &str) -> Result<BTreeMap<String, i64>, String> {
    let mut out = BTreeMap::new();
    if text == "1" {
        return Ok(out);
    }
    for f in text.split('*') {
        let (n, p) = match f.split_once('^') {
            Some((n, p)) => (
                n,
                p.parse::<i64>()
                    .map_err(|e| format!("monomial {text:?}: {e}"))?,
            ),
            None => (f, 1),
        };
        if n.is_empty() {
            return Err(format!("monomial {text:?}: an empty factor"));
        }
        *out.entry(n.to_owned()).or_insert(0) += p;
    }
    Ok(out)
}

/// The monomial as the writer names it (`gp2_yu2`, `one`): the naming scheme of
/// `writer/model_names.rs` (`monomial`), re-implemented here as an independent reader.
fn monomial_token(mono: &BTreeMap<String, i64>) -> String {
    const ORDER: [(&str, &str); 8] = [
        ("g_s", "gs"),
        ("g", "g"),
        ("gp", "gp"),
        ("y_u", "yu"),
        ("y_d", "yd"),
        ("y_e", "ye"),
        ("lambda", "lam"),
        ("m2", "msq"),
    ];
    let mut out: Vec<String> = Vec::new();
    for (name, abbr) in ORDER {
        if let Some(p) = mono.get(name)
            && *p != 0
        {
            out.push(format!("{abbr}{p}"));
        }
    }
    for (n, p) in mono {
        if *p != 0 && !ORDER.iter().any(|(m, _)| m == n) {
            out.push(format!("{}{p}", n.replace('_', "")));
        }
    }
    if out.is_empty() {
        "one".into()
    } else {
        out.join("_")
    }
}

/// A monomial as readable text (`g^2*y_u^2`; `1`).
fn monomial_text(mono: &BTreeMap<String, i64>) -> String {
    const ORDER: [&str; 8] = ["g_s", "g", "gp", "y_u", "y_d", "y_e", "lambda", "m2"];
    let mut names: Vec<&String> = mono.keys().collect();
    names.sort_by_key(|n| {
        (
            ORDER.iter().position(|o| o == n).unwrap_or(usize::MAX),
            (*n).clone(),
        )
    });
    let parts: Vec<String> = names
        .into_iter()
        .filter(|n| mono[*n] != 0)
        .map(|n| {
            if mono[n] == 1 {
                n.clone()
            } else {
                format!("{n}^{}", mono[n])
            }
        })
        .collect();
    if parts.is_empty() {
        "1".into()
    } else {
        parts.join("*")
    }
}

/// The key `(r, e)` of a piece (`pole<j>`, `fin`, `eta<r>pole<j>`, `eta<r>eps<e>`) of the
/// counterterm objects `deltaS` / `DeltaS`.
fn piece_key(piece: &str) -> Option<(u32, i32)> {
    if piece == "fin" {
        return Some((0, 0));
    }
    if let Some(j) = piece.strip_prefix("pole") {
        return j.parse::<i32>().ok().filter(|j| *j > 0).map(|j| (0, -j));
    }
    let rest = piece.strip_prefix("eta")?;
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    let r: u32 = digits.parse().ok()?;
    let tail = &rest[digits.len()..];
    if let Some(j) = tail.strip_prefix("pole") {
        return j.parse::<i32>().ok().map(|j| (r, -j));
    }
    tail.strip_prefix("eps")?
        .parse::<i32>()
        .ok()
        .map(|e| (r, e))
}

/// The piece of a key, as the writer names it for the counterterm objects.
fn key_piece(key: (u32, i32)) -> String {
    match key {
        (0, e) if e < 0 => format!("pole{}", -e),
        (0, 0) => "fin".into(),
        (r, e) if e < 0 => format!("eta{r}pole{}", -e),
        (r, e) => format!("eta{r}eps{e}"),
    }
}

/// The coefficients of a counterterm entry of the store as the parameter form reads them: per key
/// (after `d = 4 - 2 eps` is re-expanded) and per monomial of the model's parameters, the
/// functional of numbers times structures, in loop-factor units (times `(16 pi^2)^l`) with the
/// substitutions applied. A symbol that is not a parameter of the model, a leftover `pi`, or the
/// tag in a scalar factor is refused by name.
#[allow(clippy::type_complexity)]
fn store_parts(
    m: &Model,
    entry: &StoreEntry,
    subs: &[(Symbol, Atom)],
) -> Result<BTreeMap<(u32, i32), BTreeMap<BTreeMap<String, i64>, Atom>>, String> {
    let h = heads();
    let x = symbolica::symbol!("model_readback::eps_reexpansion");
    let scale = (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2)))
        .pow(Atom::num(i64::from(entry.loop_order)));
    let mut per_key: BTreeMap<(u32, i32), Atom> = BTreeMap::new();
    for (&(r, e0), f) in &entry.laurent {
        let mut expr = f.density().expression() * &scale;
        for (s, v) in subs {
            expr = expr
                .replace(Atom::var(*s).to_pattern())
                .with(v.to_pattern());
        }
        let expr = expr.expand();
        if expr.contains_symbol(h.d) {
            let rep = expr
                .replace(Atom::var(h.d).to_pattern())
                .with((Atom::num(4) - Atom::num(2) * Atom::var(x)).to_pattern())
                .expand();
            for t in terms_of(rep.as_view()) {
                let mut k = 0i64;
                let mut rest = Atom::num(1);
                for fa in factors_of(t) {
                    match fa {
                        AtomView::Var(v) if v.get_symbol() == x => k += 1,
                        AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == x) =>
                        {
                            let n = p.get_base_exp().1.to_canonical_string();
                            k += n
                                .parse::<i64>()
                                .map_err(|_| format!("{}: a power {n} of eps", entry.name))?;
                        }
                        other => rest *= other.to_owned(),
                    }
                }
                let slot = per_key.entry((r, e0 + k as i32)).or_default();
                *slot = &*slot + &rest;
            }
        } else {
            let slot = per_key.entry((r, e0)).or_default();
            *slot = &*slot + &expr;
        }
    }
    let mut out = BTreeMap::new();
    for (key, expr) in per_key {
        let expr = expr.expand();
        let mut groups: BTreeMap<BTreeMap<String, i64>, Atom> = BTreeMap::new();
        for term in terms_of(expr.as_view()) {
            let mut mono: BTreeMap<String, i64> = BTreeMap::new();
            let mut rest = Atom::num(1);
            for fa in factors_of(term) {
                let (base, power) = match fa {
                    AtomView::Var(_) => (fa, 1i64),
                    AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(_)) => {
                        let (b, ex) = p.get_base_exp();
                        let n = ex.to_canonical_string();
                        (
                            b,
                            n.parse::<i64>()
                                .map_err(|_| format!("{}: the power {n} of {b}", entry.name))?,
                        )
                    }
                    other => {
                        rest *= other.to_owned();
                        continue;
                    }
                };
                let AtomView::Var(v) = base else {
                    unreachable!()
                };
                let s = v.get_symbol();
                let name = s.get_stripped_name().to_owned();
                let ok = parameter(m, &name).is_ok_and(|p| p == s);
                if !ok {
                    return Err(format!(
                        "{} key {key:?}: the scalar factor {} is not a parameter of the model (refused)",
                        entry.name,
                        s.get_name()
                    ));
                }
                *mono.entry(name).or_insert(0) += power;
            }
            mono.retain(|_, p| *p != 0);
            let slot = groups.entry(mono).or_default();
            *slot = &*slot + &rest;
        }
        let groups: BTreeMap<_, _> = groups
            .into_iter()
            .map(|(k, v)| (k, v.expand()))
            .filter(|(_, v)| !v.is_zero())
            .collect();
        if !groups.is_empty() {
            out.insert(key, groups);
        }
    }
    Ok(out)
}

/// The zero decision of a difference: the crate's ONE recorded zero decision for a check
/// (`orders::zero_in_check`: rule 1 in the fields of `exact::decision_fields`, the standard pair
/// and two fields the engine's reconstruction cannot have used, the exact reduction onto the
/// antisymmetrised gamma basis cross-checking: no second zero decision, enforced by
/// `tests/zero_decision_routes.rs`).
fn decided_zero(m: &Model, f: &LocalFunctional, what: &str) -> Result<bool, String> {
    if f.is_zero() {
        return Ok(true);
    }
    feynkit_renorm::orders::zero_in_check(m, f, &[4, 6, 8, 10], what).map_err(|e| e.to_string())
}

// ------------------------------------------------------------------------------------------ readback

#[derive(Default)]
struct EntryCount {
    keys: BTreeSet<(u32, i32)>,
    monomials: BTreeSet<String>,
    structures: BTreeSet<String>,
    unit: usize,
    totals: usize,
    classes: usize,
    comparisons: usize,
    canonical: usize,
    class_tests: usize,
}

/// `readback --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]`.
pub fn readback(args: &[String]) -> ExitCode {
    match readback_inner(args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("REFUSE readback: {e}");
            ExitCode::from(1)
        }
    }
}

fn readback_inner(args: &[String]) -> Result<bool, String> {
    let (Some(model_path), Some(store_path), Some(pin)) = (
        arg(args, "--model"),
        arg(args, "--store"),
        arg(args, "--store-sha256"),
    ) else {
        return Err("usage: readback --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]".into());
    };
    let t0 = std::time::Instant::now();
    let store_bytes = read_pinned(&store_path, &pin, "--store")?;
    let m = Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
    let store_text = String::from_utf8(store_bytes).map_err(|e| format!("--store: {e}"))?;
    let store = OrderStore::from_json(&m, &store_text).map_err(|e| format!("--store: {e}"))?;
    let model_bytes =
        std::fs::read(&model_path).map_err(|e| format!("--model {model_path}: {e}"))?;
    let model_sha = sha256_hex(&model_bytes);
    let doc: Value = serde_json::from_slice(&model_bytes).map_err(|e| format!("--model: {e}"))?;
    let hr = &doc["extensions"]["hepkit_renorm"];
    let mut failures: Vec<String> = Vec::new();
    // (1) the declarations: every parameter once
    let mut declared: BTreeMap<String, &Value> = BTreeMap::new();
    for p in doc["parameters"].as_array().ok_or("no parameters")? {
        let n = p["name"].as_str().ok_or("a parameter without a name")?;
        if declared.insert(n.to_owned(), p).is_some() {
            failures.push(format!("parameter {n} declared twice"));
        }
    }
    let table = hr["parameters"]
        .as_object()
        .ok_or("no meaning table extensions.hepkit_renorm.parameters")?;
    let basis = hr["basis"]
        .as_object()
        .ok_or("no basis block extensions.hepkit_renorm.basis")?;
    // every counterterm parameter of the declarations is in the meaning table
    let ct_prefix = |n: &str| {
        ["deltaS", "DeltaS", "Estar", "hatDeltaStar", "Sq"]
            .iter()
            .any(|o| {
                n.strip_prefix(o).is_some_and(|r| {
                    r.chars().next().is_some_and(|c| c.is_ascii_digit()) && r.contains("__")
                })
            })
    };
    for n in declared.keys() {
        if ct_prefix(n) && !table.contains_key(n) {
            failures.push(format!(
                "parameter {n}: a counterterm parameter without a meaning record"
            ));
        }
    }
    // (2) the meaning records: names, expressions, sums; the parts by (entry, key, monomial)
    type Parts = BTreeMap<
        (String, (u32, i32)),
        BTreeMap<BTreeMap<String, i64>, Vec<(String, Atom, String)>>,
    >;
    let mut parts: Parts = BTreeMap::new();
    let mut counts: BTreeMap<String, EntryCount> = BTreeMap::new();
    let mut unit_by_group: BTreeMap<(String, String, String), BTreeSet<String>> = BTreeMap::new();
    let mut objects: BTreeSet<String> = BTreeSet::new();
    for (name, rec) in table {
        let Some(p) = declared.get(name) else {
            failures.push(format!("{name}: in the meaning table, not declared"));
            continue;
        };
        if p["nature"].as_str() != Some("internal") {
            failures.push(format!("{name}: not an internal parameter"));
        }
        let expr = p["expression"].as_str().unwrap_or_default();
        let (Some(object), Some(l), Some(element), Some(piece), Some(mono_text)) = (
            rec["object"].as_str(),
            rec["loop_order"].as_i64(),
            rec["element"].as_str(),
            rec["piece"].as_str(),
            rec["monomial"].as_str(),
        ) else {
            failures.push(format!(
                "{name}: a meaning record without object, loop_order, element, piece or monomial"
            ));
            continue;
        };
        objects.insert(format!("{object}{l}"));
        if !basis.contains_key(element) {
            failures.push(format!(
                "{name}: the element {element} is not in the basis block"
            ));
            continue;
        }
        if object != "deltaS" && object != "DeltaS" {
            failures.push(format!(
                "{name}: the object {object} is not a counterterm of the physical file"
            ));
            continue;
        }
        let Some(key) = piece_key(piece) else {
            failures.push(format!("{name}: the piece {piece} is not a key"));
            continue;
        };
        if (object == "deltaS") != (key.1 < 0) {
            failures.push(format!(
                "{name}: the object {object} with the piece {piece}"
            ));
        }
        let entry = format!("{object}{l}");
        let base = format!("{object}{l}__{}__{piece}", element.replace("~s", "_s"));
        let c = counts.entry(entry.clone()).or_default();
        c.keys.insert(key);
        if let Some(terms) = rec["terms"].as_array() {
            // the sum over the monomials
            c.totals += 1;
            let want: Vec<&str> = terms.iter().filter_map(Value::as_str).collect();
            if name != &base {
                failures.push(format!("{name}: a sum record whose name is not {base}"));
            }
            if expr != want.join("+") {
                failures.push(format!("{name}: the sum {expr} is not {}", want.join("+")));
            }
            unit_by_group
                .entry((entry.clone(), element.to_owned(), piece.to_owned()))
                .or_default();
            continue;
        }
        if mono_text.starts_with("(class ") {
            c.classes += 1;
            // the class sum: a sum of monomial parameters of the same element and piece
            let mut ok = name.starts_with(&format!("{base}__"));
            let members: Vec<&str> = expr.split('+').collect();
            let distinct: BTreeSet<&str> = members.iter().copied().collect();
            if distinct.len() != members.len() {
                failures.push(format!("{name}: the class sum {expr} lists a term twice"));
            }
            for t in expr.split('+') {
                ok &= t.starts_with(&format!("{base}__"))
                    && declared.contains_key(t)
                    && table.contains_key(t);
            }
            if !ok {
                failures.push(format!(
                    "{name}: the class sum {expr} is not a sum of monomial parameters of {base}"
                ));
            }
            continue;
        }
        // a monomial parameter: (number) x (monomial)
        c.unit += 1;
        let mono = match file_monomial(mono_text) {
            Ok(x) => x,
            Err(e) => {
                failures.push(format!("{name}: {e}"));
                continue;
            }
        };
        let want_name = format!("{base}__{}", monomial_token(&mono));
        if *name != want_name {
            failures.push(format!("{name}: the record says {want_name}"));
        }
        let Some(coef) = rec["coefficient"].as_str() else {
            failures.push(format!("{name}: no coefficient"));
            continue;
        };
        let number = match file_number(coef) {
            Ok(x) => x,
            Err(e) => {
                failures.push(format!("{name}: {e}"));
                continue;
            }
        };
        if number.is_zero() {
            failures.push(format!(
                "{name}: the coefficient is zero (a parameter without a store term)"
            ));
        }
        // the declaration's expression is the number times the monomial (names as the file prints them)
        let parsed = Atom::parse(
            &expr.replace(")*1\u{1d456}", ")*\u{1d456}"),
            "model_readback",
            Default::default(),
        );
        let mono_atom = Atom::parse(
            &monomial_text(&mono),
            "model_readback",
            Default::default(),
        );
        match (parsed, mono_atom) {
            (Ok(e), Ok(ma)) => {
                if !(&e - &(&number * &ma)).expand().is_zero() {
                    failures.push(format!(
                        "{name}: the expression {expr} is not {coef}*{}",
                        monomial_text(&mono)
                    ));
                }
            }
            _ => failures.push(format!(
                "{name}: the expression {expr} or the monomial does not parse"
            )),
        }
        c.monomials.insert(monomial_text(&mono));
        c.structures.insert(element.to_owned());
        unit_by_group
            .entry((entry.clone(), element.to_owned(), piece.to_owned()))
            .or_default()
            .insert(name.clone());
        parts
            .entry((entry, key))
            .or_default()
            .entry(mono)
            .or_default()
            .push((element.to_owned(), number, name.clone()));
    }
    // every sum record lists exactly the monomial parameters of its element and piece
    for ((entry, element, piece), units) in &unit_by_group {
        let base = format!("{entry}__{}__{piece}", element.replace("~s", "_s"));
        // with multiplicities: a term listed twice is a failure
        let mut terms: Vec<String> = table
            .get(&base)
            .and_then(|r| r["terms"].as_array())
            .map(|t| {
                t.iter()
                    .filter_map(Value::as_str)
                    .map(str::to_owned)
                    .collect()
            })
            .unwrap_or_default();
        terms.sort();
        let units: Vec<String> = units.iter().cloned().collect();
        if terms != units {
            failures.push(format!(
                "{base}: the sum lists {terms:?}, the monomial parameters are {units:?}"
            ));
        }
    }
    // (3) the store's entries: counterterms of the physical file against the parts; the rest absent
    let subs: Vec<(Symbol, Atom)> = feynkit_renorm::writer::WriterOptions::feynman_gauge(&m)
        .substitutions
        .iter()
        .map(|(n, v)| {
            Ok((
                parameter(&m, n).map_err(|e| e.to_string())?,
                Atom::num(v.clone()),
            ))
        })
        .collect::<Result<_, String>>()?;
    let operators: BTreeSet<String> = doc["operators"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|o| o["name"].as_str().map(str::to_owned))
        .collect();
    let auxiliary: BTreeSet<String> = hr["auxiliary"]
        .as_object()
        .map(|o| o.keys().cloned().collect())
        .unwrap_or_default();
    let mut excluded = Vec::new();
    let mut compared_entries = Vec::new();
    // every class part decided by the zero decision, and the comparisons of the Levi-Civita operators
    let mut zero_decided: Vec<String> = Vec::new();
    let mut levi_civita: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for entry in store.entries() {
        let physical = entry.bookkeeping == Bookkeeping::Common
            && matches!(entry.role, Role::CtSingular | Role::CtFinite)
            && entry.vertex;
        if !physical {
            // bookkeeping B*: not in the physical file (no operator, no auxiliary record, no parameter)
            excluded.push(entry.name.clone());
            if operators.contains(&entry.name)
                || auxiliary.contains(&entry.name)
                || objects.contains(&entry.name)
            {
                failures.push(format!(
                    "{}: a bookkeeping-B* entry found in the file",
                    entry.name
                ));
            }
            continue;
        }
        compared_entries.push(entry.name.clone());
        if !operators.contains(&entry.name) {
            failures.push(format!(
                "{}: the store's entry has no operator in the file",
                entry.name
            ));
        }
        let want = store_parts(&m, entry, &subs)?;
        let object = if entry.role == Role::CtSingular {
            "deltaS"
        } else {
            "DeltaS"
        };
        let entry_name = format!("{object}{}", entry.loop_order);
        if entry_name != entry.name {
            failures.push(format!(
                "{}: the store's entry is read as {entry_name}",
                entry.name
            ));
        }
        let c = counts.entry(entry_name.clone()).or_default();
        let have_keys: BTreeSet<(u32, i32)> = parts
            .keys()
            .filter(|(e, _)| *e == entry_name)
            .map(|(_, k)| *k)
            .collect();
        let want_keys: BTreeSet<(u32, i32)> = want.keys().copied().collect();
        for k in want_keys.difference(&have_keys) {
            failures.push(format!(
                "{entry_name} key {k:?} ({}): a store term without a place in the file",
                key_piece(*k)
            ));
        }
        for k in have_keys.difference(&want_keys) {
            failures.push(format!(
                "{entry_name} key {k:?} ({}): parameters in the file without a store term",
                key_piece(*k)
            ));
        }
        for (key, groups) in &want {
            let empty = BTreeMap::new();
            let have = parts.get(&(entry_name.clone(), *key)).unwrap_or(&empty);
            let monos: BTreeSet<&BTreeMap<String, i64>> =
                groups.keys().chain(have.keys()).collect();
            for mono in monos {
                let what = format!("{entry_name} {} {}", key_piece(*key), monomial_text(mono));
                let (Some(target), Some(recs)) = (groups.get(mono), have.get(mono)) else {
                    if groups.contains_key(mono) {
                        failures.push(format!("{what}: a store term without a place in the file"));
                    } else {
                        failures.push(format!(
                            "{what}: parameters {:?} without a store term",
                            have[mono].iter().map(|r| &r.2).collect::<Vec<_>>()
                        ));
                    }
                    continue;
                };
                // the file's sum: number x basis operator (from the file's definition)
                let mut sum = Atom::Zero;
                for (element, number, _) in recs {
                    let def = basis[element]["definition"].as_str().unwrap_or_default();
                    let q = LocalFunctional::from_oracle(m.fields(), def)
                        .map_err(|e| format!("{what}: the definition of {element}: {e}"))?;
                    sum += q.density().expression() * number;
                }
                let diff = (target - &sum).expand();
                let d = LocalFunctional::integrate(
                    Density::from_expression(m.fields(), &diff)
                        .map_err(|e| format!("{what}: {e}"))?,
                )
                .map_err(|e| format!("{what}: {e}"))?;
                c.comparisons += 1;
                if d.is_zero() {
                    // equal in canonical form: the difference is the zero functional
                    c.canonical += 1;
                }
                let by_class = d.by_class().map_err(|e| format!("{what}: {e}"))?;
                let mut outcome = if d.is_zero() {
                    "equal in canonical form".to_owned()
                } else {
                    String::new()
                };
                let mut ok = true;
                for (cls, part) in by_class {
                    c.class_tests += 1;
                    let w = format!("{what} class {}", cls.join(" "));
                    let r = match decided_zero(&m, &part, &w) {
                        Ok(true) => "zero",
                        Ok(false) => {
                            ok = false;
                            failures.push(format!(
                                "{w}: the file's coefficient differs from the store's"
                            ));
                            "NON-ZERO"
                        }
                        Err(e) => {
                            ok = false;
                            failures.push(format!("{w}: {e}"));
                            "REFUSED"
                        }
                    };
                    zero_decided.push(format!("{w}: {r}"));
                    outcome = format!(
                        "{outcome}{}class {}: {r}",
                        if outcome.is_empty() {
                            "difference decided by the zero decision per class: "
                        } else {
                            "; "
                        },
                        cls.join(" ")
                    );
                }
                // the Levi-Civita operators of the file, named with every comparison they enter
                for (element, _, name) in recs {
                    if basis[element]["definition"]
                        .as_str()
                        .is_some_and(|t| t.contains("::eps("))
                    {
                        levi_civita
                            .entry(element.clone())
                            .or_default()
                            .push(format!(
                                "{name} ({what}): {}{outcome}",
                                if ok { "EQUAL, " } else { "DIFFERS, " }
                            ));
                    }
                }
            }
        }
    }
    // the file's counterterm objects that the store does not hold
    for o in &objects {
        if !compared_entries.contains(o) {
            failures.push(format!(
                "{o}: parameters in the file, no counterterm entry {o} in the store"
            ));
        }
    }
    let derived: Vec<String> = operators
        .iter()
        .filter(|o| !compared_entries.contains(o))
        .cloned()
        .collect();
    // (4) the report
    let mut per_entry = serde_json::Map::new();
    for (e, c) in &counts {
        println!(
            "G1 {e}: keys {} ({}), monomials {}, structures {}, parameters {} (monomial) + {} (sum) + {} (class sum); (key, monomial) comparisons {} ({} equal in canonical form, the others decided by zero tests on {} class parts)",
            c.keys.len(),
            c.keys
                .iter()
                .map(|k| key_piece(*k))
                .collect::<Vec<_>>()
                .join(", "),
            c.monomials.len(),
            c.structures.len(),
            c.unit,
            c.totals,
            c.classes,
            c.comparisons,
            c.canonical,
            c.class_tests
        );
        per_entry.insert(
            e.clone(),
            serde_json::json!({
                "keys": c.keys.iter().map(|k| key_piece(*k)).collect::<Vec<_>>(),
                "monomials": c.monomials.iter().collect::<Vec<_>>(),
                "structures": c.structures.len(),
                "parameters_monomial": c.unit, "parameters_sum": c.totals, "parameters_class_sum": c.classes,
                "comparisons_key_monomial": c.comparisons, "equal_in_canonical_form": c.canonical, "zero_tests_by_class": c.class_tests,
            }),
        );
    }
    println!(
        "G1 store entries compared: {compared_entries:?}; left out of the physical file (bookkeeping B*), checked absent: {excluded:?}; operators of the file without parameters (S0, Delta1, b_d images: no parameters of their own, compared by vertex value in G2): {derived:?}"
    );
    for z in &zero_decided {
        println!("G1 zero decision: {z}");
    }
    let lc_elements: Vec<&String> = basis
        .iter()
        .filter(|(_, b)| {
            b["definition"]
                .as_str()
                .is_some_and(|t| t.contains("::eps("))
        })
        .map(|(n, _)| n)
        .collect();
    println!(
        "G1 Levi-Civita operators (basis elements whose definition holds eps): {lc_elements:?}"
    );
    for (el, lines) in &levi_civita {
        for l in lines {
            println!("G1 Levi-Civita {el}: {l}");
        }
    }
    for f in failures.iter().take(60) {
        println!("FAIL {f}");
    }
    let pass = failures.is_empty() && !compared_entries.is_empty();
    println!(
        "G1 {}: {} failures; model {model_path} sha256 {model_sha}; store sha256 {pin}; {:.1} s",
        if pass { "PASS" } else { "FAIL" },
        failures.len(),
        t0.elapsed().as_secs_f64()
    );
    if let Some(out) = arg(args, "--report") {
        let r = serde_json::json!({
            "format": "o2-model-readback/1",
            "tool": "feynkit-multiplet-writer readback",
            "build_commit": feynkit_renorm::build_identity::build_commit(),
            "model": model_path, "model_sha256": model_sha,
            "store": store_path, "store_sha256": pin,
            "zero_decision": "per (entry, key, monomial) the difference store - file, split by field class; each part decided zero by orders::zero_in_check (rule 1 in the fields of exact::decision_fields: the two standard primes and two independent ones, zero only if zero in all, a disagreement refused by name (FieldsDisagree); the exact reduction cross-checking; D = 4, 6, 8, 10 added); a difference that is the zero functional in canonical form needs no test (counted as equal in canonical form)",
            "decision_fields": feynkit_renorm::exact::decision_fields_text(),
            "store_entries_compared": compared_entries,
            "store_entries_left_out_checked_absent": excluded,
            "file_operators_without_parameters": derived,
            "per_entry": per_entry,
            "zero_decided_class_parts": zero_decided,
            "levi_civita_operators": lc_elements,
            "levi_civita_comparisons": levi_civita,
            "failures": failures,
            "pass": pass,
            "seconds": t0.elapsed().as_secs_f64(),
        });
        std::fs::write(
            &out,
            serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?,
        )
        .map_err(|e| format!("--report {out}: {e}"))?;
    }
    Ok(pass)
}

// ------------------------------------------------------------------------------------------ usable

/// `usable --model <file>`: schema (`index_model::validate`), run admission
/// (`index_model::admit_for_run`), FeynKit's loader (`feynkit_model::Model::from_json`), the
/// generator's scheme (`group_graphs::Scheme`), the minimal form (`index_rules::check_minimal`).
pub fn usable(args: &[String]) -> ExitCode {
    let Some(path) = arg(args, "--model") else {
        eprintln!("usage: usable --model <file>");
        return ExitCode::from(2);
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("REFUSE input: {path}: {e}");
            return ExitCode::from(1);
        }
    };
    println!("model {path} sha256 {}", sha256_hex(text.as_bytes()));
    let hp = host_paths(&text);
    println!(
        "PUBLICATION: host paths (/shared/, /common/, /home/, /tmp/, /nix/) in the file: {} {:?}",
        hp.len(),
        hp.iter().take(5).collect::<Vec<_>>()
    );
    let value: Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("REFUSE input: {path}: {e}");
            return ExitCode::from(1);
        }
    };
    let mut fail = false;
    let mut line = |what: &str, r: Result<String, String>| match r {
        Ok(s) => println!("ACCEPT {what}: {s}"),
        Err(e) => {
            println!("REFUSE {what}: {e}");
            fail = true;
        }
    };
    line(
        "schema (index_model::validate)",
        feynkit_renorm::index_model::validate(&value)
            .map(|_| "valid".into())
            .map_err(|e| e.to_string()),
    );
    line(
        "run (index_model::admit_for_run)",
        feynkit_renorm::index_model::admit_for_run(&value)
            .map(|_| "admitted".into())
            .map_err(|e| e.to_string()),
    );
    // the census behind a refusal of the run admission by a Levi-Civita vertex: every such rule
    let eps = epsilon_rules(&value);
    let mut by_op: BTreeMap<String, usize> = BTreeMap::new();
    for (_, op, _, _) in &eps {
        *by_op.entry(op.clone()).or_default() += 1;
    }
    println!(
        "LEVI-CIVITA: {} vertex rules with an Epsilon Lorentz structure, by operator {by_op:?}: {:?}",
        eps.len(),
        eps.iter().map(|e| e.0.as_str()).collect::<Vec<_>>()
    );
    // where the run admission is applied (the forest runner's loader applies it only to a file with the
    // index-model block)
    let block = value
        .pointer("/extensions/hepkit_renorm/index_model")
        .is_some();
    println!(
        "LEVI-CIVITA ADMISSION: index_model::admit_for_run refuses these rules wherever it is called on this file (feynkit-group-graphs on the /3 plan path and on dropped-classes with --model and --order, whose ordinary generate and component /2 plan paths do not run this admission for a file without the block; feynkit-index-model run; this tool); group_graphs::Scheme::from_text, hence the forest runner's load_generator, calls it only for a file with extensions.hepkit_renorm.index_model: this file {} the block{}; the engine (gammaloop import model) and FeynKit's loader and generator never call it. No run with these rules is validated on any path.",
        if block { "HAS" } else { "has NOT" },
        if block {
            ""
        } else {
            ", so on that path its Levi-Civita rules are NOT refused"
        }
    );
    let (ne, hat, metric) = epsilon_structures(&value);
    println!(
        "LEVI-CIVITA STRUCTURES: {ne} Lorentz structures hold Epsilon; with a hatted index: {} {hat:?}; with a metric: {} {metric:?}",
        hat.len(),
        metric.len()
    );
    let loaded = feynkit_model::Model::from_json(&text);
    line(
        "FeynKit loader (feynkit_model::Model::from_json)",
        loaded
            .as_ref()
            .map(|_| "loaded".into())
            .map_err(|e| e.to_string()),
    );
    match feynkit_renorm::group_graphs::Scheme::from_text(&text) {
        Ok(scheme) => {
            if let Ok(model) = &loaded {
                line(
                    "generator scheme (group_graphs::Scheme::check_model)",
                    scheme
                        .check_model(model)
                        .map(|_| "accepted".into())
                        .map_err(|e| e.to_string()),
                );
            }
        }
        Err(e) => line(
            "generator scheme (group_graphs::Scheme::from_text)",
            Err(e.to_string()),
        ),
    }
    let doc = Json::from_serde(&value);
    let evanescent: BTreeSet<String> = value["operators"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|o| o["role"].as_str() == Some("breaking"))
        .filter_map(|o| o["name"].as_str().map(str::to_owned))
        .collect();
    line(
        "minimal form (index_rules::check_minimal; evanescent: the operators of role breaking)",
        feynkit_renorm::writer::index_rules::check_minimal(&doc, &evanescent)
            .map(|(n, fewer)| format!("its own minimal form; {n} Lorentz structures of evanescent rules hatted; fewer couplings or terms on the same structures: {}", fewer.len())),
    );
    if fail {
        ExitCode::from(1)
    } else {
        ExitCode::SUCCESS
    }
}

/// The Lorentz structures of a model file that hold a Levi-Civita tensor (`Epsilon`): (their number, those with a
/// hatted index anywhere, those with a metric anywhere). A written `Epsilon` carries barred indices only and absorbs
/// every metric (`eps.ghat = 0`, `eps.gbar` absorbed); a hatted index or a metric beside it would be a term the
/// library's projection left unreduced (as on signed `eps` factors).
fn epsilon_structures(doc: &Value) -> (usize, Vec<String>, Vec<String>) {
    let mut n = 0;
    let (mut hat, mut metric) = (Vec::new(), Vec::new());
    for l in doc["lorentz_structures"].as_array().into_iter().flatten() {
        let (Some(name), Some(t)) = (l["name"].as_str(), l["structure"].as_str()) else {
            continue;
        };
        if !t.contains("Epsilon") {
            continue;
        }
        n += 1;
        if t.contains("Hat(") {
            hat.push(name.to_owned());
        }
        if t.contains("Metric(") {
            metric.push(name.to_owned());
        }
    }
    (n, hat, metric)
}

/// The vertex rules of a model file whose Lorentz structures hold a Levi-Civita tensor (`Epsilon`): (rule,
/// operator, loop order, particles), in file order.
fn epsilon_rules(doc: &Value) -> Vec<(String, String, i64, String)> {
    let eps: BTreeSet<&str> = doc["lorentz_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|l| {
            l["structure"]
                .as_str()
                .is_some_and(|s| s.contains("Epsilon"))
        })
        .filter_map(|l| l["name"].as_str())
        .collect();
    doc["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|r| {
            r["lorentz_structures"]
                .as_array()
                .into_iter()
                .flatten()
                .any(|l| l.as_str().is_some_and(|n| eps.contains(n)))
        })
        .map(|r| {
            (
                r["name"].as_str().unwrap_or("?").to_owned(),
                r["operator"].as_str().unwrap_or("?").to_owned(),
                r["loop_order"].as_i64().unwrap_or(-1),
                r["particles"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(Value::as_str)
                    .collect::<Vec<_>>()
                    .join(" "),
            )
        })
        .collect()
}

// ------------------------------------------------------------------------------------------ vetting

struct Rec {
    name: String,
    object: String,
    loop_order: i64,
    element: String,
    piece: String,
    monomial: String,
    coefficient: String,
    meaning: String,
}

fn formula_of(meaning: &str, element: &str) -> String {
    let tag = format!("{element} = ");
    let Some(start) = meaning.find(&tag) else {
        return String::new();
    };
    let rest = &meaning[start + tag.len()..];
    match rest.rfind(", order ") {
        Some(end) => rest[..end].to_owned(),
        None => rest.to_owned(),
    }
}

fn sorted_class(v: &Value) -> Vec<String> {
    let mut c: Vec<String> = v
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_str().map(str::to_owned))
        .collect();
    c.sort();
    c
}

/// `vetting --model <file> --out <SHEET>`: the hand-vetting sheet, from the file only.
pub fn vetting(args: &[String]) -> ExitCode {
    match vetting_inner(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("REFUSE vetting: {e}");
            ExitCode::from(1)
        }
    }
}

#[allow(clippy::too_many_lines)]
fn vetting_inner(args: &[String]) -> Result<(), String> {
    let (Some(path), Some(out)) = (arg(args, "--model"), arg(args, "--out")) else {
        return Err("usage: vetting --model <file> --out <VETTING.md>".into());
    };
    let bytes = std::fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
    let sha = sha256_hex(&bytes);
    let doc: Value = serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))?;
    let hr = &doc["extensions"]["hepkit_renorm"];
    let basis = hr["basis"].as_object().ok_or("no basis block")?;
    let table = hr["parameters"].as_object().ok_or("no meaning table")?;
    let mut recs: Vec<Rec> = Vec::new();
    let (mut totals, mut class_sums) = (0usize, 0usize);
    for (name, r) in table {
        if r.get("terms").is_some() {
            totals += 1;
            continue;
        }
        let mono = r["monomial"].as_str().unwrap_or_default();
        if mono.starts_with("(class ") {
            class_sums += 1;
            continue;
        }
        recs.push(Rec {
            name: name.clone(),
            object: r["object"].as_str().unwrap_or_default().to_owned(),
            loop_order: r["loop_order"].as_i64().unwrap_or(-1),
            element: r["element"].as_str().unwrap_or_default().to_owned(),
            piece: r["piece"].as_str().unwrap_or_default().to_owned(),
            monomial: mono.to_owned(),
            coefficient: r["coefficient"].as_str().unwrap_or_default().to_owned(),
            meaning: r["meaning"].as_str().unwrap_or_default().to_owned(),
        });
    }
    let role_of = |o: &str| {
        if o == "deltaS" {
            "singular (deltaS)"
        } else {
            "finite restoring (DeltaS)"
        }
    };
    let mut s = String::new();
    let w = &mut s;
    let orders: BTreeSet<i64> = recs.iter().map(|r| r.loop_order).collect();
    let _ = writeln!(
        w,
        "# Vetting sheet of the renormalised model through loop order {} (written from the FILE by `feynkit-multiplet-writer vetting`)\n",
        orders.iter().next_back().copied().unwrap_or(0)
    );
    let _ = writeln!(
        w,
        "File: `{}`  \nsha256: `{sha}`, {} bytes  \nTool build: `{}`\n",
        path.rsplit('/').next().unwrap_or(&path),
        bytes.len(),
        feynkit_renorm::build_identity::build_commit()
    );
    let prov = &hr["provenance"];
    if !prov.is_null() {
        let _ = writeln!(
            w,
            "Status stated in the file: **{}**; model `{}`; store sha256 `{}`.\n",
            prov["stated"]["status"].as_str().unwrap_or("(none)"),
            doc["name"].as_str().unwrap_or_default(),
            prov["store"]["sha256"].as_str().unwrap_or("(none)")
        );
    }
    let _ = writeln!(
        w,
        "Conventions of the file (`extensions.hepkit_renorm.lagrangian`): {}  \nUnits: {}\n",
        hr["lagrangian"]["formula"].as_str().unwrap_or_default(),
        hr["lagrangian"]["units"].as_str().unwrap_or_default()
    );
    let _ = writeln!(
        w,
        "Every coefficient below is printed as `exact number x coupling monomial` from the meaning table `extensions.hepkit_renorm.parameters` (field `coefficient` times field `monomial`); the operator in words is the readable formula of the meaning record, in the file's notation the element name and its `definition` (in `extensions.hepkit_renorm.basis`). No comparison with beta functions or any renormalisation-group result.\n"
    );
    // (a) counts
    let _ = writeln!(w, "## (a) Counts\n");
    let ops = doc["operators"].as_array().cloned().unwrap_or_default();
    let rules = doc["vertex_rules"].as_array().cloned().unwrap_or_default();
    let mut rules_by_op: BTreeMap<String, usize> = BTreeMap::new();
    let mut rules_by_lr: BTreeMap<(i64, String), usize> = BTreeMap::new();
    let role_of_op: BTreeMap<String, String> = ops
        .iter()
        .filter_map(|o| {
            Some((
                o["name"].as_str()?.to_owned(),
                o["role"].as_str().unwrap_or("?").to_owned(),
            ))
        })
        .collect();
    for r in &rules {
        let op = r["operator"].as_str().unwrap_or("?").to_owned();
        *rules_by_op.entry(op.clone()).or_default() += 1;
        // the rule's own role (a tree operator holds rules of role tree and source)
        let role = r["role"]
            .as_str()
            .map(str::to_owned)
            .or_else(|| role_of_op.get(&op).cloned())
            .unwrap_or_else(|| "?".into());
        *rules_by_lr
            .entry((r["loop_order"].as_i64().unwrap_or(-1), role))
            .or_default() += 1;
    }
    let _ = writeln!(
        w,
        "Operators (`operators[]`): {}; vertex rules: {}; parameters declared: {} (of which counterterm parameters: {} monomial, {} sums over monomials, {} coupling-order-class sums); basis elements listed: {}.\n",
        ops.len(),
        rules.len(),
        doc["parameters"].as_array().map_or(0, Vec::len),
        recs.len(),
        totals,
        class_sums,
        basis.len()
    );
    let _ = writeln!(
        w,
        "| operator | role | loop order | vertex rules |\n|---|---|---|---|"
    );
    for o in &ops {
        let n = o["name"].as_str().unwrap_or("?");
        let _ = writeln!(
            w,
            "| `{n}` | {} | {} | {} |",
            o["role"].as_str().unwrap_or("?"),
            rules
                .iter()
                .find(|r| r["operator"].as_str() == Some(n))
                .map_or("-".to_owned(), |r| r["loop_order"].to_string()),
            rules_by_op.get(n).copied().unwrap_or(0)
        );
    }
    let _ = writeln!(
        w,
        "\nCounterterm vertex rules by loop order and role:\n\n| loop order | role | vertex rules |\n|---|---|---|"
    );
    for ((l, role), n) in &rules_by_lr {
        let _ = writeln!(w, "| {l} | {role} | {n} |");
    }
    let mut by_lrp: BTreeMap<(i64, String, String), (usize, BTreeSet<String>)> = BTreeMap::new();
    let mut monos_by_l: BTreeMap<i64, BTreeMap<String, usize>> = BTreeMap::new();
    for r in &recs {
        let e = by_lrp
            .entry((r.loop_order, r.object.clone(), r.piece.clone()))
            .or_default();
        e.0 += 1;
        e.1.insert(r.element.clone());
        *monos_by_l
            .entry(r.loop_order)
            .or_default()
            .entry(r.monomial.clone())
            .or_default() += 1;
    }
    let _ = writeln!(
        w,
        "\nMonomial parameters by loop order, role and pole order (piece):\n\n| loop order | role | piece | parameters | operators (basis elements) |\n|---|---|---|---|---|"
    );
    for ((l, o, p), (n, els)) in &by_lrp {
        let _ = writeln!(w, "| {l} | {} | `{p}` | {n} | {} |", role_of(o), els.len());
    }
    for (l, monos) in &monos_by_l {
        let _ = writeln!(
            w,
            "\nCoupling monomials at loop order {l} ({} monomials; parameters each):\n",
            monos.len()
        );
        let line: Vec<String> = monos.iter().map(|(m, n)| format!("`{m}` {n}")).collect();
        let _ = writeln!(w, "{}", line.join("; "));
    }
    // the pieces
    let print_elements = |w: &mut String,
                          title: &str,
                          filter: &dyn Fn(&str, &Value) -> bool,
                          only: &dyn Fn(&Rec) -> bool| {
        let mut els: Vec<&String> = basis
            .keys()
            .filter(|n| filter(n.as_str(), &basis[n.as_str()]))
            .collect();
        els.sort();
        let _ = writeln!(w, "\n### {title}\n");
        let mut any = false;
        for el in els {
            let mine: Vec<&Rec> = recs
                .iter()
                .filter(|r| r.element == *el && only(r))
                .collect();
            if mine.is_empty() {
                continue;
            }
            any = true;
            let b = &basis[el];
            let _ = writeln!(
                w,
                "**`{el}`** ({} operator, form `{}`, kind `{}`, degree {}, class {}): {}\n",
                if b["form"].as_str() == Some("e") {
                    "evanescent (hatted)"
                } else {
                    "four-dimensional"
                },
                b["form"].as_str().unwrap_or("?"),
                b["kind"].as_str().unwrap_or("?"),
                b["degree"],
                sorted_class(&b["leg_class"]).join(" "),
                formula_of(&mine[0].meaning, el)
            );
            let _ = writeln!(
                w,
                "<details><summary>definition (file notation)</summary>\n\n`{}`\n\n</details>\n",
                b["definition"].as_str().unwrap_or_default()
            );
            let _ = writeln!(
                w,
                "| loop | role | piece | coefficient x monomial | parameter |\n|---|---|---|---|---|"
            );
            let mut mine = mine;
            mine.sort_by(|a, b| {
                (a.loop_order, &a.object, &a.piece, &a.monomial).cmp(&(
                    b.loop_order,
                    &b.object,
                    &b.piece,
                    &b.monomial,
                ))
            });
            for r in mine {
                let _ = writeln!(
                    w,
                    "| {} | {} | `{}` | `{}` x `{}` | `{}` |",
                    r.loop_order,
                    role_of(&r.object),
                    r.piece,
                    r.coefficient,
                    r.monomial,
                    r.name
                );
            }
            let _ = writeln!(w);
        }
        if !any {
            let _ = writeln!(w, "(no parameter in the file)\n");
        }
    };
    let _ = writeln!(w, "\n## (b) Pieces in readable form\n");
    let class_is = |want: &[&str]| {
        let mut want: Vec<String> = want.iter().map(|s| (*s).to_owned()).collect();
        want.sort();
        move |_: &str, b: &Value| sorted_class(&b["leg_class"]) == want
    };
    let all = |_: &Rec| true;
    for g in ["G", "W", "B"] {
        print_elements(
            w,
            &format!(
                "Gauge-field self-energy `{g} {g}` (singular and finite, both loop orders, every monomial)"
            ),
            &class_is(&[g, g]),
            &all,
        );
    }
    print_elements(
        w,
        "Ghost sector (every class with a ghost or antighost leg; the gauge fixing itself is fixed at tree level and is not a basis operator)",
        &|_, b| {
            sorted_class(&b["leg_class"])
                .iter()
                .any(|f| f.starts_with("gh_") || f.starts_with("agh_"))
        },
        &all,
    );
    for f in ["Q", "U", "L", "E"] {
        let fb = format!("{f}bar");
        print_elements(
            w,
            &format!("Fermion `{f}`: kinetic term `{f} {fb}`"),
            &class_is(&[f, fb.as_str()]),
            &all,
        );
        for g in ["G", "W", "B"] {
            print_elements(
                w,
                &format!("Fermion `{f}`: coupling to `{g}` (`{g} {f} {fb}`)"),
                &class_is(&[g, f, fb.as_str()]),
                &all,
            );
        }
    }
    let fermions = [
        "Q", "Qbar", "U", "Ubar", "D", "Dbar", "L", "Lbar", "E", "Ebar",
    ];
    print_elements(
        w,
        "Yukawa vertices (one Higgs leg, two fermion legs)",
        &|_, b| {
            let c = sorted_class(&b["leg_class"]);
            c.len() == 3
                && c.iter().filter(|x| *x == "H" || *x == "Hdag").count() == 1
                && c.iter().filter(|x| fermions.contains(&x.as_str())).count() == 2
        },
        &all,
    );
    print_elements(
        w,
        "Higgs kinetic and mass terms `H Hdag`",
        &class_is(&["H", "Hdag"]),
        &all,
    );
    print_elements(
        w,
        "Higgs quartic `H H Hdag Hdag`",
        &class_is(&["H", "H", "Hdag", "Hdag"]),
        &all,
    );
    // every finite restoring counterterm of order 2
    let fin2: Vec<&Rec> = recs
        .iter()
        .filter(|r| r.object == "DeltaS" && r.loop_order == 2)
        .collect();
    let fin2_els: BTreeSet<&String> = fin2.iter().map(|r| &r.element).collect();
    print_elements(
        w,
        &format!(
            "ALL finite restoring counterterms of loop order 2 (`DeltaS2`): {} operators, {} monomial parameters",
            fin2_els.len(),
            fin2.len()
        ),
        &|n, _| fin2_els.contains(&n.to_owned()),
        &|r: &Rec| r.object == "DeltaS" && r.loop_order == 2,
    );
    // the Higgs mass parameter m2 with two gauge fields: every parameter of loop order 2 whose monomial holds m2 on
    // an operator whose leg class is two gauge fields (barred or hatted metric)
    let gauge = ["G", "W", "B"];
    let two_gauge = |b: &Value| {
        let c = sorted_class(&b["leg_class"]);
        c.len() == 2 && c.iter().all(|f| gauge.contains(&f.as_str()))
    };
    let holds_m2 = |r: &Rec| {
        r.monomial
            .split('*')
            .any(|f| f.split('^').next() == Some("m2"))
    };
    let m2_2: Vec<&Rec> = recs
        .iter()
        .filter(|r| r.loop_order == 2 && holds_m2(r) && two_gauge(&basis[&r.element]))
        .collect();
    let m2_els: BTreeSet<&String> = m2_2.iter().map(|r| &r.element).collect();
    let mut m2_counts: BTreeMap<(String, String), usize> = BTreeMap::new();
    for r in &m2_2 {
        let c = sorted_class(&basis[&r.element]["leg_class"]).join(" ");
        *m2_counts
            .entry((c, format!("{}2 {}", r.object, r.piece)))
            .or_default() += 1;
    }
    let m2_1 = recs
        .iter()
        .filter(|r| r.loop_order == 1 && holds_m2(r) && two_gauge(&basis[&r.element]))
        .count();
    print_elements(
        w,
        &format!(
            "The Higgs mass parameter `m2` with two gauge fields at loop order 2 (every class of two gauge legs: `G G`, `W W`, `B B`, mixed; barred and hatted metric; `deltaS2` at each pole order and `DeltaS2`): {} operators, {} monomial parameters; by (class, object and piece): {:?}; the same selection at loop order 1: {} parameters",
            m2_els.len(),
            m2_2.len(),
            m2_counts,
            m2_1
        ),
        &|n, b| m2_els.contains(&n.to_owned()) && two_gauge(b),
        &|r: &Rec| r.loop_order == 2 && holds_m2(r),
    );
    // the parity-odd terms: every operator holding the Levi-Civita tensor
    let lc = |b: &Value| {
        b["definition"]
            .as_str()
            .is_some_and(|t| t.contains("::eps("))
    };
    let lc_recs: Vec<&Rec> = recs.iter().filter(|r| lc(&basis[&r.element])).collect();
    let lc_els: BTreeSet<&String> = lc_recs.iter().map(|r| &r.element).collect();
    // what the file's provenance states on the Levi-Civita projection (closed limits)
    let lc_question: String = prov["stated"]["closed_limits"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|c| c["closed"].as_str())
        .collect::<Vec<_>>()
        .join("; ");
    let lc_question = if lc_question.is_empty() {
        "(no closure recorded in the file)".to_owned()
    } else {
        format!("CLOSED: {lc_question}")
    };
    let lc_where: BTreeSet<String> = lc_recs
        .iter()
        .map(|r| format!("{}{} {}", r.object, r.loop_order, r.piece))
        .collect();
    print_elements(
        w,
        &format!(
            "The parity-odd terms: every operator holding the Levi-Civita tensor `eps` ({} operators, {} monomial parameters, in {:?}). What the file's provenance states on the projection of Levi-Civita terms: {}",
            lc_els.len(),
            lc_recs.len(),
            lc_where,
            lc_question
        ),
        &|_, b| lc(b),
        &all,
    );
    // (c) evanescent singular of order 2
    let _ = writeln!(
        w,
        "\n## (c) Every evanescent singular operator of loop order 2\n"
    );
    let ev2: Vec<&Rec> = recs
        .iter()
        .filter(|r| {
            r.object == "deltaS"
                && r.loop_order == 2
                && basis[&r.element]["form"].as_str() == Some("e")
        })
        .collect();
    let ev2_els: BTreeSet<&String> = ev2.iter().map(|r| &r.element).collect();
    print_elements(
        w,
        &format!(
            "`deltaS2` on hatted elements: {} operators, {} monomial parameters",
            ev2_els.len(),
            ev2.len()
        ),
        &|n, b| ev2_els.contains(&n.to_owned()) && b["form"].as_str() == Some("e"),
        &|r: &Rec| r.object == "deltaS" && r.loop_order == 2,
    );
    // (d) the unexpected
    let _ = writeln!(w, "\n## (d) What one might not expect\n");
    let zero: Vec<&String> = recs
        .iter()
        .filter(|r| {
            let t = r.coefficient.replace(['(', ')', ' '], "");
            t == "0" || t == "-0"
        })
        .map(|r| &r.name)
        .collect();
    let _ = writeln!(
        w,
        "- Parameters whose coefficient is zero: {} {:?}",
        zero.len(),
        zero
    );
    for (l, monos) in &monos_by_l {
        let once: Vec<String> = monos
            .iter()
            .filter(|(_, n)| **n == 1)
            .map(|(m, _)| {
                let r = recs
                    .iter()
                    .find(|r| r.loop_order == *l && r.monomial == *m)
                    .map(|r| r.name.clone())
                    .unwrap_or_default();
                format!("`{m}` (`{r}`)")
            })
            .collect();
        let _ = writeln!(
            w,
            "- Monomials occurring in exactly one parameter at loop order {l}: {} {}",
            once.len(),
            once.join(", ")
        );
    }
    for o in ["deltaS", "DeltaS"] {
        let at = |l: i64| -> BTreeSet<&String> {
            recs.iter()
                .filter(|r| r.object == o && r.loop_order == l)
                .map(|r| &r.element)
                .collect()
        };
        let (one, two) = (at(1), at(2));
        let gone: Vec<&&String> = one.difference(&two).collect();
        let new: Vec<&&String> = two.difference(&one).collect();
        let _ = writeln!(
            w,
            "- `{o}`: operators present at loop order 1 and absent at loop order 2: {} {:?}",
            gone.len(),
            gone
        );
        let _ = writeln!(
            w,
            "- `{o}`: operators new at loop order 2 (absent at loop order 1): {} {:?}",
            new.len(),
            new
        );
    }
    let hatted_fin: Vec<&String> = recs
        .iter()
        .filter(|r| r.object == "DeltaS" && basis[&r.element]["form"].as_str() == Some("e"))
        .map(|r| &r.name)
        .collect();
    let _ = writeln!(
        w,
        "- Finite restoring parameters on hatted (evanescent) elements (expected none: the hatted coordinates of every DeltaS are zero, DeltaS being four-dimensional): {} {:?}",
        hatted_fin.len(),
        hatted_fin
    );
    let odd_pole: Vec<&String> = recs
        .iter()
        .filter(|r| {
            r.object == "deltaS"
                && piece_key(&r.piece).is_some_and(|k| -k.1 > r.loop_order as i32 || k.0 != 0)
        })
        .map(|r| &r.name)
        .collect();
    let _ = writeln!(
        w,
        "- Singular parameters with a pole order above the loop order or an eta power: {} {:?}",
        odd_pole.len(),
        odd_pole
    );
    let rc = hr["renormalisation_constants"]
        .as_object()
        .map_or(0, |o| o.len());
    let rc2 = hr["renormalisation_constants"].as_object().map_or(0, |o| {
        o.values()
            .filter(|v| v["loop_order"].as_i64() == Some(2))
            .count()
    });
    let _ = writeln!(
        w,
        "- The file carries {rc} naive read-off constants `dZ<l>__...` ({rc2} at loop order 2), labelled \"{}\": the writer's read-off of the relative simple pole, NOT a renormalisation constant of a derivation; not to be compared with any RG result.",
        hr["renormalisation_constants"]
            .as_object()
            .and_then(|o| o.values().next())
            .and_then(|v| v["label"].as_str())
            .unwrap_or("")
    );
    let aux = hr["auxiliary"]
        .as_object()
        .map(|o| o.keys().cloned().collect::<Vec<_>>())
        .unwrap_or_default();
    let _ = writeln!(
        w,
        "- Auxiliary (bookkeeping) tables in the file: {aux:?} (expected none in the physical file)."
    );
    let eps = epsilon_rules(&doc);
    let _ = writeln!(
        w,
        "- Vertex rules with a Levi-Civita Lorentz structure (`Epsilon`): {}. `index_model::admit_for_run` admits such a rule only in the qualified form (one `Epsilon` per product term, four barred indices, each dummy contracted once with a barred slot, the leg bound of the rule) and refuses every other form by name (`not_runnable_epsilon`, naming the condition) wherever it is called on the file (`feynkit-group-graphs`: on the /3 plan path and on dropped-classes with --model and --order; its ordinary generate and component /2 plan paths do not run this admission for a file without the block); the forest runner's model loader (`group_graphs::Scheme::from_text`) calls it only for a file with the `index_model` block ({}), the engine's `import model` and FeynKit's generator never: a run with these rules is validated only on the paths that call it.",
        eps.len(),
        if doc
            .pointer("/extensions/hepkit_renorm/index_model")
            .is_some()
        {
            "this file has it"
        } else {
            "this file has NOT: on that path these rules are not refused"
        }
    );
    let (ne, hat, metric) = epsilon_structures(&doc);
    let _ = writeln!(
        w,
        "- Lorentz structures holding `Epsilon`: {ne}; with a hatted index: {} {hat:?}; with a metric: {} {metric:?} (expected none: `eps` is four-dimensional, `eps.ghat = 0`)",
        hat.len(),
        metric.len()
    );
    for (rule, op, l, parts) in &eps {
        let _ = writeln!(
            w,
            "  - `{rule}` (operator `{op}`, loop order {l}, particles {parts})"
        );
    }
    std::fs::write(&out, s.as_bytes()).map_err(|e| format!("{out}: {e}"))?;
    eprintln!(
        "vetting: {out} written ({} bytes) from {path} (sha256 {sha})",
        s.len()
    );
    Ok(())
}

// ------------------------------------------------------------------------------------------ complete table

/// `table --model <file> --out TABLE`: every partial (monomial) parameter of the file exactly once,
/// grouped by field class and operator (basis element), with loop order, role, piece, exact coefficient
/// and coupling monomial; the count printed and compared with the file's.
pub fn table(args: &[String]) -> ExitCode {
    match table_inner(args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("REFUSE table: {e}");
            ExitCode::from(1)
        }
    }
}

fn table_inner(args: &[String]) -> Result<bool, String> {
    let (Some(path), Some(out)) = (arg(args, "--model"), arg(args, "--out")) else {
        return Err("usage: table --model <file> --out <COUNTERTERMS_complete.md>".into());
    };
    let bytes = std::fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
    let sha = sha256_hex(&bytes);
    let doc: Value = serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))?;
    let hr = &doc["extensions"]["hepkit_renorm"];
    let basis = hr["basis"].as_object().ok_or("no basis block")?;
    let meanings = hr["parameters"].as_object().ok_or("no meaning table")?;
    // the file's monomial parameters: meaning records with a coefficient and a monomial (not a sum, not a class)
    let mut rows: BTreeMap<(String, String), Vec<(i64, String, String, String, String, String)>> =
        BTreeMap::new();
    let mut names: BTreeSet<String> = BTreeSet::new();
    let mut expected = 0usize;
    for (name, r) in meanings {
        let mono = r["monomial"].as_str().unwrap_or_default();
        if r.get("terms").is_some() || mono.starts_with('(') || r["coefficient"].is_null() {
            continue;
        }
        expected += 1;
        let element = r["element"].as_str().unwrap_or("?").to_owned();
        let class = sorted_class(&basis[&element]["leg_class"]).join(" ");
        if !names.insert(name.clone()) {
            return Err(format!("{name} twice"));
        }
        rows.entry((class, element)).or_default().push((
            r["loop_order"].as_i64().unwrap_or(-1),
            r["object"].as_str().unwrap_or("?").to_owned(),
            r["piece"].as_str().unwrap_or("?").to_owned(),
            r["coefficient"].as_str().unwrap_or("?").to_owned(),
            mono.to_owned(),
            name.clone(),
        ));
    }
    let listed: usize = rows.values().map(Vec::len).sum();
    let mut by: BTreeMap<(i64, String, String), usize> = BTreeMap::new();
    for v in rows.values() {
        for (l, o, p, ..) in v {
            *by.entry((*l, o.clone(), p.clone())).or_default() += 1;
        }
    }
    let mut w = String::new();
    let _ = writeln!(
        w,
        "# Every partial counterterm parameter of the model file (written from the FILE by `feynkit-multiplet-writer table`)\n"
    );
    let _ = writeln!(
        w,
        "File: `{}`, sha256 `{sha}`, {} bytes. Tool build: `{}`.\n",
        path.rsplit('/').next().unwrap_or(&path),
        bytes.len(),
        feynkit_renorm::build_identity::build_commit()
    );
    let _ = writeln!(
        w,
        "Status stated in the file: **{}**. Coefficients are exact, in loop-factor units (a coupling of loop order `l` contains `(1/(16 pi^2))^l`; the coefficients are without that factor, without `i` and without `eps`; the file's conventions: `extensions.hepkit_renorm.conventions`); `deltaS` is the singular counterterm (piece `pole<j>` = `1/eps^j`), `DeltaS` the finite restoring counterterm (piece `fin`). Each row is one internal parameter of the file: coefficient x monomial.\n",
        hr["provenance"]["stated"]["status"]
            .as_str()
            .unwrap_or("(none)")
    );
    let _ = writeln!(
        w,
        "**Partial parameters listed: {listed}; the file's monomial parameters: {expected}; every one exactly once: {}.**\n",
        listed == expected && names.len() == listed
    );
    let _ = writeln!(
        w,
        "| loop | object | piece | parameters |\n|---|---|---|---|"
    );
    for ((l, o, p), n) in &by {
        let _ = writeln!(w, "| {l} | {o} | `{p}` | {n} |");
    }
    let mut current = String::new();
    for ((class, element), v) in &mut rows {
        if *class != current {
            let _ = writeln!(w, "\n## Field class `{class}`\n");
            current = class.clone();
        }
        let b = &basis[element.as_str()];
        let _ = writeln!(
            w,
            "### `{element}` ({}, form `{}`, kind `{}`)\n",
            if b["form"].as_str() == Some("e") {
                "evanescent (hatted)"
            } else {
                "four-dimensional"
            },
            b["form"].as_str().unwrap_or("?"),
            b["kind"].as_str().unwrap_or("?")
        );
        let _ = writeln!(
            w,
            "| loop | role | piece | coefficient | monomial | parameter |\n|---|---|---|---|---|---|"
        );
        v.sort();
        for (l, o, p, c, m, n) in v.iter() {
            let role = if o == "deltaS" {
                "singular"
            } else {
                "finite restoring"
            };
            let _ = writeln!(w, "| {l} | {role} | `{p}` | `{c}` | `{m}` | `{n}` |");
        }
    }
    std::fs::write(&out, w.as_bytes()).map_err(|e| format!("{out}: {e}"))?;
    println!(
        "TABLE: {listed} partial parameters listed, the file's monomial parameters {expected}, each exactly once: {}; {out} ({} bytes)",
        listed == expected && names.len() == listed,
        w.len()
    );
    Ok(listed == expected && names.len() == listed)
}

// ------------------------------------------------------------------------------------------ store-values

/// `store-values --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]`: every printed
/// rule group of the file's operators `S0`, `Delta1`, `deltaS<l>`, `DeltaS<l>`, `bd_deltaS<l>`, `bd_DeltaS<l>`
/// compared by value (`model_values::compare_with_vertices`) with the vertex function `V` of
/// `rules::vertex_rule` of: the store's entry (`deltaS<l>`, `DeltaS<l>`), the model's tree action and tree
/// breaking (`brst::Brst::action`, `breaking`: `S0`, `Delta1`), `b_d` of the store's entry (`brst::Brst::b_d`:
/// `bd_*`). The store side reads no printed structure, no coupling cell and no parameter of the file except the
/// shared external parameters; the file side is `model_values`' reader of the printed rules.
pub fn store_values(args: &[String]) -> ExitCode {
    match store_values_inner(args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("REFUSE store-values: {e}");
            ExitCode::from(1)
        }
    }
}

fn store_values_inner(args: &[String]) -> Result<bool, String> {
    use feynkit_renorm::{
        brst::Brst,
        model_values::{ExpectedVertex, compare_with_vertices},
        rules::{Eliminate, is_vertex_class, vertex_rule},
    };
    use rayon::prelude::*;
    let (Some(model_path), Some(store_path), Some(pin)) = (
        arg(args, "--model"),
        arg(args, "--store"),
        arg(args, "--store-sha256"),
    ) else {
        return Err("usage: store-values --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]".into());
    };
    let t0 = std::time::Instant::now();
    let store_bytes = read_pinned(&store_path, &pin, "--store")?;
    let m = Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
    // The store's texts under THE CLOSED LIST (feynkit_renorm::closed_list), as written, before the store is read:
    // the heads of the store's vocabulary, the model file's parameters, the specification's fields and factors; the
    // admitted store is the token `compare_with_vertices` takes
    let admitted = {
        let model_doc: Value = serde_json::from_slice(
            &std::fs::read(&model_path).map_err(|e| format!("{model_path}: {e}"))?,
        )
        .map_err(|e| format!("{model_path}: {e}"))?;
        feynkit_renorm::closed_list::admit_store_file(
            &store_bytes,
            &feynkit_renorm::closed_list::StoreDeclared::new(&m, &model_doc)
                .map_err(|e| format!("{model_path}: {e}"))?,
        )
        .map_err(|e| format!("--store: {e}"))?
    };
    let store = OrderStore::from_json(
        &m,
        &String::from_utf8(store_bytes).map_err(|e| e.to_string())?,
    )
    .map_err(|e| format!("--store: {e}"))?;
    let model_bytes = std::fs::read(&model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let model_sha = sha256_hex(&model_bytes);
    let doc: Value =
        serde_json::from_slice(&model_bytes).map_err(|e| format!("{model_path}: {e}"))?;
    let fields = m.fields();
    let brst = Brst::new(&m);
    let bd = brst.b_d().map_err(|e| e.to_string())?;
    // the functionals per operator: (operator, loop order, roles, keys -> functional, tree?)
    type Source = (
        String,
        i64,
        Vec<String>,
        Vec<((u32, i32), LocalFunctional)>,
        bool,
    );
    let mut sources: Vec<Source> = vec![
        (
            "S0".into(),
            0,
            vec!["tree".into(), "source".into()],
            vec![((0, 0), brst.action().map_err(|e| e.to_string())?.clone())],
            true,
        ),
        (
            "Delta1".into(),
            0,
            vec!["breaking".into()],
            vec![((0, 0), brst.breaking().map_err(|e| e.to_string())?.clone())],
            false,
        ),
    ];
    for e in store.entries() {
        let physical = e.bookkeeping == Bookkeeping::Common
            && matches!(e.role, Role::CtSingular | Role::CtFinite)
            && e.vertex;
        if !physical {
            continue;
        }
        let role = if e.role == Role::CtSingular {
            "ct_singular"
        } else {
            "ct_finite"
        };
        let keys: Vec<((u32, i32), LocalFunctional)> =
            e.laurent.iter().map(|(k, f)| (*k, f.clone())).collect();
        let mut images = Vec::new();
        for (k, f) in &keys {
            let img = bd.apply(fields, f.density()).map_err(|x| x.to_string())?;
            images.push((
                *k,
                LocalFunctional::integrate(img).map_err(|x| x.to_string())?,
            ));
        }
        sources.push((
            e.name.clone(),
            i64::from(e.loop_order),
            vec![role.into()],
            keys,
            false,
        ));
        sources.push((
            format!("bd_{}", e.name),
            i64::from(e.loop_order),
            vec!["breaking".into()],
            images,
            false,
        ));
    }
    // the jobs: one per (operator, class)
    let mut jobs: Vec<(usize, Vec<String>)> = Vec::new();
    for (i, (_, _, _, keys, tree)) in sources.iter().enumerate() {
        let mut classes: BTreeSet<Vec<String>> = BTreeSet::new();
        for (_, f) in keys {
            for c in f.leg_classes(fields).map_err(|e| e.to_string())? {
                if !*tree || is_vertex_class(fields, &c) {
                    classes.insert(c);
                }
            }
        }
        jobs.extend(classes.into_iter().map(|c| (i, c)));
    }
    // a class with a field that has no particle in the file cannot be printed: it must vanish (decided by the
    // crate's one zero decision on the class part of every key); otherwise a failure
    let file_fields: BTreeSet<String> = doc
        .pointer("/extensions/hepkit_renorm/reverse_map/particles")
        .and_then(Value::as_object)
        .map(|o| {
            o.values()
                .filter_map(|r| r["field"].as_str().map(str::to_owned))
                .collect()
        })
        .unwrap_or_default();
    let mut unprintable: Vec<String> = Vec::new();
    let mut unprintable_failures: Vec<String> = Vec::new();
    jobs.retain(|(i, cls)| {
        if cls.iter().all(|f| file_fields.contains(f)) {
            return true;
        }
        let (op, l, _, keys, _) = &sources[*i];
        // in loop-factor units: (16 pi^2)^l taken out, so that no pi is left for the zero test
        let scale = (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2))).pow(Atom::num(*l));
        let mut sorted = cls.clone();
        sorted.sort();
        for (k, f) in keys {
            let part = f.by_class().ok().and_then(|parts| {
                parts.into_iter().find(|(c, _)| {
                    let mut c = c.clone();
                    c.sort();
                    c == sorted
                })
            });
            let Some((_, part)) = part else { continue };
            let what = format!("{op} {k:?} class {}", cls.join(" "));
            let scaled =
                Density::from_expression(fields, &(part.density().expression() * &scale).expand())
                    .and_then(LocalFunctional::integrate);
            let part = match scaled {
                Ok(x) => x,
                Err(e) => {
                    unprintable_failures.push(format!("{what}: {e}"));
                    continue;
                }
            };
            match feynkit_renorm::orders::zero_in_check(&m, &part, &[4, 6, 8, 10], &what) {
                Ok(true) => {}
                Ok(false) => unprintable_failures.push(format!(
                    "{what}: a non-zero vertex on a field the file has no particle for"
                )),
                Err(e) => unprintable_failures.push(format!("{what}: {e}")),
            }
        }
        unprintable.push(format!("{op} {}", cls.join(" ")));
        false
    });
    eprintln!(
        "store-values: {} classes with a field the file has no particle for (each must vanish): {} failures; {} (operator, class) vertex functions to derive",
        unprintable.len(),
        unprintable_failures.len(),
        jobs.len()
    );
    let expected: Vec<ExpectedVertex> = jobs
        .par_iter()
        .map(|(i, cls)| {
            let (op, l, roles, keys, _) = &sources[*i];
            let cls_ref: Vec<&str> = cls.iter().map(String::as_str).collect();
            let mut out_keys = Vec::new();
            let mut legs = None;
            let mut parities = Vec::new();
            for (k, f) in keys {
                let rule = vertex_rule(&m, f, &cls_ref, &[], Eliminate::None)
                    .map_err(|e| format!("{op} {cls:?} {k:?}: {e}"))?;
                if legs.is_none() {
                    legs = Some(rule.legs.clone());
                    parities = rule.parities.clone();
                }
                out_keys.push((*k, rule.value));
            }
            // Made under the admitted store (its sha256 recorded; compare_with_vertices checks it)
            Ok(ExpectedVertex::new(
                &admitted,
                op.clone(),
                legs.unwrap_or_default(),
                out_keys,
                parities,
                *l,
                roles.clone(),
            ))
        })
        .collect::<Result<_, String>>()?;
    eprintln!(
        "store-values: derived in {:.1} s",
        t0.elapsed().as_secs_f64()
    );
    let group_n: std::collections::HashMap<String, usize> = m
        .group()
        .factors()
        .iter()
        .filter(|f| !f.is_abelian())
        .map(|f| (f.name().to_owned(), f.n()))
        .collect();
    let mut subs: std::collections::HashMap<String, (i64, i64)> = std::collections::HashMap::new();
    for (n, v) in feynkit_renorm::writer::WriterOptions::feynman_gauge(&m).substitutions {
        let (a, b) = (v.numerator().to_i64(), v.denominator().to_i64());
        let (Some(a), Some(b)) = (a, b) else {
            return Err(format!("the substitution {n}"));
        };
        subs.insert(n, (a, b));
    }
    let c = compare_with_vertices(
        &admitted,
        &doc,
        &expected,
        &group_n,
        &subs,
        &[4, 6, 8],
        &[1, 2],
    )?;
    let pass = c.failures.is_empty() && unprintable_failures.is_empty();
    println!(
        "STORE-VALUES classes the file cannot print (a field without particle), each decided zero: {} {:?}; failures {:?}",
        unprintable.len(),
        unprintable,
        unprintable_failures
    );
    println!(
        "STORE-VALUES {}: {} comparisons, {} non-zero, {} failures; printed groups {}, store tuples {}; per operator (comparisons, non-zero, failed) {:?}; model sha256 {model_sha}; store sha256 {pin}; {:.1} s",
        if pass { "PASS" } else { "FAIL" },
        c.compared(),
        c.nonzero(),
        c.failures.len(),
        c.groups_a,
        c.groups_b,
        c.per_operator,
        t0.elapsed().as_secs_f64()
    );
    // The statement of a comparison that read a named indeterminate, verbatim
    if let Some(s) = c.statement {
        println!("STATEMENT {s}");
    }
    for f in c.failures.iter().take(40) {
        println!("FAIL {f}");
    }
    if let Some(out) = arg(args, "--report") {
        let r = serde_json::json!({
            "format": "o2-model-store-values/1",
            "statement": c.statement,
            "tool": "feynkit-multiplet-writer store-values",
            "build_commit": feynkit_renorm::build_identity::build_commit(),
            "model_sha256": model_sha, "store_sha256": pin,
            "store_side": "rules::vertex_rule of the store's entries, of brst::Brst::action / breaking (S0, Delta1) and of brst::Brst::b_d of the store's entries (bd_*), evaluated by model_values::compare_with_vertices from the package heads at the points of the file's rules",
            "file_side": "model_values' reader of the printed rules (couplings, colour and Lorentz structures)",
            "decision_fields": feynkit_renorm::exact::decision_fields_text(),
            "fields_used": "the store classes without particles: decided zero by orders::zero_in_check in decision_fields; the vertex comparison: model_values' own field 2^61 - 1 (outside the engine's first eight primes; one field, not decision_fields)",
            "comparisons": c.compared(), "non_zero": c.nonzero(),
            "per_operator": c.per_operator.iter().map(|(k, v)| (k.clone(), serde_json::json!(v))).collect::<serde_json::Map<_, _>>(),
            "printed_groups": c.groups_a, "store_tuples": c.groups_b,
            "failed_groups": c.failed_keys.iter().map(|k| format!("{} {:?}", k.0, k.1)).collect::<Vec<_>>(),
            "failures": c.failures, "pass": pass,
            "store_classes_without_particles_decided_zero": unprintable,
            "store_classes_without_particles_failures": unprintable_failures, "seconds": t0.elapsed().as_secs_f64(),
        });
        std::fs::write(
            &out,
            serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?,
        )
        .map_err(|e| format!("--report {out}: {e}"))?;
    }
    Ok(pass)
}
