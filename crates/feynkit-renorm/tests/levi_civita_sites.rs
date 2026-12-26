//! The sources of the crates that handle the Levi-Civita tensor, scanned: the two conventions of
//! `feynkit_model::levi_civita` (the algebra library's factor, the model file's sign) are DEFINED once, in that
//! module, and no other production source holds a literal factor or sign beside a Levi-Civita object. A new literal
//! next to a Levi-Civita head fails this test with its file and line; a site that is not a conversion (the
//! permutation sign of the tensor's own components) is listed below with its reason, and a listed site that no
//! longer exists fails too. The scan prints its inventory: every line of production code that names a Levi-Civita
//! object. A second test runs the scanner on the converting code as it stood before that module: every one of those
//! literals is found.
//!
//! Production code: `src/**/*.rs` of the crates below, without files named `*_tests.rs` / `tests.rs` and without the
//! text after a top-level `#[cfg(test)]`; comment lines ignored. A "site" is a line naming a Levi-Civita object; its
//! window is the next lines up to 24, stopping at a line indented more than one level (4 spaces) less than the site.

use std::path::{Path, PathBuf};

const CRATES: [&str; 7] = [
    "feynkit-model",
    "feynkit-generator",
    "feynkit-renorm",
    "gammalooprs",
    "gammaloop-renorm",
    "gammaloop-renorm-forest",
    "gammaloop-api",
];

/// The home of the two conventions.
const HOME: &str = "feynkit-model/src/levi_civita.rs";

/// A Lorentz Levi-Civita object in code.
const HEADS: [&str; 12] = [
    "EPSILON_SYMBOL",
    "levi_civita_symbol()",
    "\"levi_civita\"",
    "\"epsilon\"",
    "\"Epsilon\"",
    "h.eps",
    "Bosonic::Eps",
    "Factor::Epsilon",
    "Shape::Eps",
    ".eps()",
    "eps.set(",
    "FILE_EPSILON_SIGN",
];

/// A literal factor or sign.
const LITERALS: [&str; 15] = [
    "Atom::i()",
    "-Atom::",
    "num(-1)",
    "int(-1)",
    "-self.sign",
    "sign = -",
    "= -sign",
    ".neg()",
    "p - 1",
    "p() - 1",
    "-1i",
    "scale(-1)",
    "* -1",
    "-𝑖",
    "= -1",
];

/// Windows that hold a literal and are NOT a conversion of a convention: (file, text of the literal's line, reason).
const NOT_CONVERSIONS: [(&str, &str, &str); 3] = [
    (
        "feynkit-renorm/src/fingerprint.rs",
        "eps.set(&perm, if odd { p - 1 } else { 1 });",
        "the readout's components of the convention's own tensor: the sign of the permutation (eps^{0123} = +1)",
    ),
    (
        "feynkit-renorm/src/model_values.rs",
        "sign = -sign;",
        "the file reader's components: the sign of the permutation; the file's sign is file_sign()",
    ),
    (
        "feynkit-renorm/src/rules_min/explicit.rs",
        "let sign = if FILE_EPSILON_SIGN < 0 { f.p() - 1 } else { 1 };",
        "the image in GF(p) of FILE_EPSILON_SIGN, the value of file_sign()",
    ),
];

/// What a scan found.
#[derive(Default)]
struct Scan {
    definitions: Vec<String>,
    sites: Vec<String>,
    flagged: Vec<String>,
    allowed_seen: Vec<bool>,
}

/// The production lines of a file: (line number, text), comments removed and every item gated by a top-level
/// `#[cfg(test)]` skipped: its further attributes and the item itself (a `;`-terminated declaration such as `mod x;`,
/// or a braced item to its matching `}`). The scan resumes AFTER the gated item (it stopped at the first one once, so
/// the production code after a gated `mod` declaration was never scanned).
fn production(text: &str) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    let mut skipping = false;
    let mut depth: i64 = 0;
    let mut opened = false;
    for (i, line) in text.lines().enumerate() {
        if skipping {
            let t = line.trim();
            if !opened && t.starts_with("#[") {
                continue;
            }
            for c in line.chars() {
                match c {
                    '{' => {
                        depth += 1;
                        opened = true;
                    }
                    '}' => depth -= 1,
                    _ => {}
                }
            }
            if (opened && depth <= 0) || (!opened && t.ends_with(';')) {
                skipping = false;
                depth = 0;
                opened = false;
            }
            continue;
        }
        if line.starts_with("#[cfg(test)]") {
            skipping = true;
            continue;
        }
        if line.trim_start().starts_with("//") {
            continue;
        }
        out.push((i + 1, line.to_owned()));
    }
    out
}

/// the scan reaches the production code after a gated item: the generator's converting arm (after its gated `mod
/// main_generation_regressions;`) is scanned, and a literal planted beside its Levi-Civita object is flagged.
#[test]
fn the_scan_resumes_after_a_gated_item_and_flags_a_literal_planted_in_the_production_arm() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let rel = "feynkit-generator/src/generation.rs".to_owned();
    let text = std::fs::read_to_string(root.join(&rel)).unwrap();
    let gate = text
        .lines()
        .position(|l| l.starts_with("#[cfg(test)]"))
        .expect("the gated item")
        + 1;
    let lines = production(&text);
    assert!(
        lines.iter().any(|(n, _)| *n > gate + 3),
        "the scan stops at the gated item (line {gate})"
    );
    assert!(
        lines
            .iter()
            .all(|(_, l)| !l.contains("mod main_generation_regressions")),
        "the gated item is scanned"
    );
    let s = scan(&[(rel.clone(), text.clone())]);
    let arm: Vec<&String> = s
        .sites
        .iter()
        .filter(|x| {
            x.split(':')
                .nth(1)
                .and_then(|n| n.parse::<usize>().ok())
                .is_some_and(|n| n > gate)
        })
        .collect();
    assert!(
        !arm.is_empty(),
        "no Levi-Civita site after the gated item: {:?}",
        s.sites
    );
    assert!(s.flagged.is_empty(), "{:?}", s.flagged);
    // a literal planted on the line after the first site after the gated item
    let n: usize = arm[0].split(':').nth(1).unwrap().parse().unwrap();
    let mut planted: Vec<String> = text.lines().map(str::to_owned).collect();
    let pad = " ".repeat(indent(&planted[n - 1]));
    planted.insert(n, format!("{pad}let planted = x * -1;"));
    let s = scan(&[(rel, planted.join("\n"))]);
    assert!(
        s.flagged.iter().any(|f| f.contains("* -1")),
        "the planted literal is not flagged: {:?}",
        s.flagged
    );
}

fn indent(s: &str) -> usize {
    s.len() - s.trim_start().len()
}

/// The scan of `(path relative to crates/, text)`.
fn scan(files: &[(String, String)]) -> Scan {
    let mut out = Scan {
        allowed_seen: vec![false; NOT_CONVERSIONS.len()],
        ..Default::default()
    };
    for (rel, text) in files {
        let lines = production(text);
        for (n, l) in &lines {
            if l.contains("fn idenso_factor(") || l.contains("fn file_sign(") {
                out.definitions.push(format!("{rel}:{n}"));
            }
        }
        if rel == HOME {
            continue;
        }
        for (k, (n, l)) in lines.iter().enumerate() {
            if !HEADS.iter().any(|h| l.contains(h)) {
                continue;
            }
            out.sites.push(format!("{rel}:{n}: {}", l.trim()));
            let floor = indent(l).saturating_sub(4);
            for (m, w) in lines.iter().skip(k).take(24) {
                if m != n && !w.trim().is_empty() && indent(w) < floor {
                    break;
                }
                if let Some(lit) = LITERALS.iter().find(|x| w.contains(**x)) {
                    match NOT_CONVERSIONS.iter().position(|(file, text, _)| rel == file && w.trim() == *text) {
                        Some(i) => out.allowed_seen[i] = true,
                        None => out.flagged.push(format!(
                            "{rel}:{m}: literal {lit:?} beside the Levi-Civita object of line {n}: {}",
                            w.trim()
                        )),
                    }
                }
            }
        }
    }
    out.flagged.sort();
    out.flagged.dedup();
    out
}

fn sources(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            sources(&p, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            let name = p.file_name().unwrap().to_string_lossy().to_string();
            if !name.ends_with("_tests.rs") && name != "tests.rs" {
                out.push(p);
            }
        }
    }
}

#[test]
fn the_conventions_are_defined_once_and_no_literal_sits_beside_a_levi_civita_object() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut paths = Vec::new();
    for c in CRATES {
        sources(&root.join(c).join("src"), &mut paths);
    }
    paths.sort();
    let files: Vec<(String, String)> = paths
        .iter()
        .map(|p| {
            (
                p.strip_prefix(&root)
                    .unwrap()
                    .to_string_lossy()
                    .replace('\\', "/"),
                std::fs::read_to_string(p).unwrap(),
            )
        })
        .collect();
    let s = scan(&files);
    for site in &s.sites {
        println!("site {site}");
    }
    println!(
        "{} files scanned, {} lines naming a Levi-Civita object",
        files.len(),
        s.sites.len()
    );
    for (i, (file, text, why)) in NOT_CONVERSIONS.iter().enumerate() {
        println!(
            "not a conversion: {file}: {text}  ({why}){}",
            if s.allowed_seen[i] { "" } else { "  NOT FOUND" }
        );
    }
    assert!(
        s.definitions.len() == 2 && s.definitions.iter().all(|d| d.starts_with(HOME)),
        "the two functions are defined once, in {HOME}: {:?}",
        s.definitions
    );
    assert!(
        s.allowed_seen.iter().all(|x| *x),
        "a listed non-conversion no longer exists: update the list"
    );
    assert!(
        s.flagged.is_empty(),
        "a literal factor or sign beside a Levi-Civita object outside {HOME} (convert through \
         feynkit_model::levi_civita):\n{}",
        s.flagged.join("\n")
    );
    // every converting site calls the functions
    for (file, calls) in [
        (
            "gammalooprs/src/uv/blocks.rs",
            &["levi_civita::idenso_factor()"][..],
        ),
        (
            "feynkit-generator/src/generation.rs",
            &["levi_civita::file_sign()", "levi_civita::idenso_factor()"][..],
        ),
        (
            "feynkit-renorm/src/writer.rs",
            &["levi_civita::file_sign()"][..],
        ),
        (
            "feynkit-renorm/src/rules_min/lorentz.rs",
            &["levi_civita::file_sign()"][..],
        ),
        (
            "feynkit-renorm/src/dirac_basis/lorentz.rs",
            &["levi_civita::file_sign()"][..],
        ),
        (
            "feynkit-renorm/src/model_values.rs",
            &["levi_civita::file_sign()"][..],
        ),
    ] {
        let text = std::fs::read_to_string(root.join(file)).unwrap();
        for c in calls {
            assert!(text.contains(c), "{file} does not call {c}");
        }
    }
}

/// The scanner on the converting code as it stood before the module `levi_civita`, copied verbatim but for the
/// function's name: each literal conversion is found (the scan would have failed on the tree it replaced).
#[test]
fn the_scan_finds_every_literal_conversion_of_the_code_before_part_2() {
    let before = [
        (
            "gammalooprs/src/uv/blocks.rs",
            "pub fn convert_idenso_levi_civita(value: &Atom) -> Atom {
    let head = levi_civita_symbol();
    value.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == *EPSILON_SYMBOL
        {
            let builder = f
                .iter()
                .fold(FunctionBuilder::new(head), |b, a| b.add_arg(a.to_owned()));
            **out = -Atom::i() * builder.finish();
        }
    })
}",
        ),
        (
            "feynkit-generator/src/generation.rs",
            "                \"Epsilon\" => self.exact_arguments(term, &arguments, 4).and_then(|args| {
                    let mut epsilon = FunctionBuilder::new(*EPSILON_SYMBOL);
                    for argument in args {
                        if self.lowering.space_of(argument.as_view()).0 == IndexSpace::Hat {
                            return Err(self.invalid_tensor(
                                term,
                                \"Epsilon is four-dimensional and takes no hatted index\",
                            ));
                        }
                        epsilon = epsilon
                            .add_arg(self.lorentz_slot(term, argument, &mut next_dummy, &mut embeddings)?);
                    }
                    Ok(-Atom::i() * epsilon.finish())
                }),",
        ),
        (
            "feynkit-renorm/src/writer.rs",
            "        if s == h.eps {
            let ix: Vec<String> = args.iter().map(|a| self.label(*a)).collect();
            self.mark(Some(true), &ix);
            self.sign = -self.sign;
            return Ok(vec![piece(\"Epsilon\", ix, vec![])]);",
        ),
        ("feynkit-renorm/src/rules_min/lorentz.rs", "pub const FILE_EPSILON_SIGN: i64 = -1;"),
        (
            "feynkit-renorm/src/forest_keys.rs",
            "                \"epsilon\" => {
                    need(4)?;
                    Atom::num(-1) * Atom::i() * h.eps.call((labs[0], labs[1], labs[2], labs[3]))
                }",
        ),
    ];
    for (file, text) in before {
        let s = scan(&[(file.to_owned(), text.to_owned())]);
        println!("{file}: {:?}", s.flagged);
        assert!(
            !s.flagged.is_empty(),
            "{file}: the literal conversion of the old code is not found"
        );
    }
}
