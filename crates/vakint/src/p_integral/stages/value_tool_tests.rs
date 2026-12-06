//! A value tool for comparisons across p-library sides (consolidated build 2,
//! amendment 1, A3 (b); lane vkpool1 for pbatch1): vakint's own finaliser on a
//! finished result, and an exact comparison of two finalised values. Two
//! `#[ignore]`d tests driven by environment variables, each run alone
//! (`--ignored --exact <name>`):
//!
//! - `value_tool_finalize`: `VKV_INPUT=<file>`, `VKV_OUT=<file>`. The p library
//!   is the one of the environment, set as the producing run set it
//!   (`VAKINT_P_LIBRARY=<package directory>` for a package, or the external data);
//!   a reduced capture is refused when its header names another library or
//!   library source.
//!   - a reduced capture (`*.vks`, stage d)'s output): stage e)
//!     ([`super::finalize`]) with the capture header's settings (ε, μ²,
//!     normalisation, dot notation), master mode Symbolic, through the
//!     capture's exactness bound; writes one line per order,
//!     `eps^<k>\t<coefficient>`.
//!   - a raw `p5l_library` result (any other file: its output text):
//!     `retained_from_p5l_output` + [`crate::Vakint::refinalise_p_retained`]
//!     (master mode Symbolic, G-scheme as `p5l_result_finalize`),
//!     `VKV_LOOPS` (default 5), `VKV_EPS_TERMS` (default 4); writes
//!     `value\t<value>`.
//!
//!     **Caveat: the raw path expects terms reduced onto the TERMINALS**, as
//!     `p5l_library`'s reduce files are (`onto_masters = false`). Terms
//!     reduced ONTO THE MASTERS (`onto_masters = true`: vakint's own requests,
//!     the sum times `(ε G(1,1))^-L`) fed in directly finalise to the value
//!     times `(ε G(1,1))^-L`, L = `VKV_LOOPS`. Comparisons of two sides that
//!     both carry the factor still agree; the absolute value is not vakint's.
//!     Undo the factor in the input first (pbatch1, build 2: their converter
//!     `l6terms_to_p5l.py --undo-onto-masters L`, checked 15 / 15 through this
//!     tool).
//!
//!   `VKV_PLANT=1` plants a defect in the INPUT before finalising: the first
//!   term's coefficient doubled (a capture: the first entry's first term, its
//!   terms digest recomputed; a p5l text: the first `<terminal> : <coefficient>`
//!   line).
//! - `value_tool_compare`: `VKV_A=<file>`, `VKV_B=<file>` (two outputs of the
//!   finalise mode): the same keys, each difference expanded (and put over a
//!   common denominator) to zero; every differing key is printed and the test
//!   fails (exit code 101).
//!
//! Values are written as canonical text and compared after parsing, so two
//! sides compare by VALUE, never by bytes: guards and terminal ids may differ
//! across libraries; finalised values may not.

#![allow(clippy::result_large_err)]

use std::collections::BTreeMap;
use std::path::PathBuf;

use symbolica::atom::{Atom, AtomCore};

use super::{FinalizeOptions, ReducedCapture, finalize, parse_normalization};
use crate::rustred_evaluation::p_integral::{native_terms_digest, retained_from_p5l_output};
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintSettings,
};

fn path(name: &str) -> PathBuf {
    std::env::var_os(name)
        .map(PathBuf::from)
        .unwrap_or_else(|| panic!("{name} is not set"))
}

fn symbolic(normalization: LoopNormalizationFactor) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: normalization,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

/// The finalised value of a reduced capture, one coefficient per order.
fn finalize_capture(vakint: &Vakint, bytes: &[u8], plant: bool) -> Vec<(String, Atom)> {
    let mut capture = ReducedCapture::read(vakint, &mut &bytes[..]).expect("a reduced capture");
    if plant {
        let entry = capture
            .entries
            .iter_mut()
            .find(|entry| !entry.channel.terms.is_empty())
            .expect("an entry with terms");
        let term = &mut entry.channel.terms[0];
        term.coefficient = &term.coefficient + &term.coefficient;
        entry.channel.digest = native_terms_digest(&entry.channel.terms);
        eprintln!(
            "VKV planted: the first term of entry {:?} doubled",
            entry.context
        );
    }
    let header = capture.header();
    eprintln!(
        "VKV capture of library {} ({})",
        header.library, header.library_source
    );
    let mut settings =
        symbolic(parse_normalization(&header.normalization).expect("a known normalisation"));
    settings.epsilon_symbol = header.epsilon.clone();
    settings.mu_r_sq_symbol = header.mu_r_sq.clone();
    settings.use_dot_product_notation = header.dot_notation;
    let bound = capture
        .exact_through_bound()
        .expect("a capture with an exactness bound");
    let (series, _) = finalize(vakint, &settings, &capture, &FinalizeOptions::new(bound))
        .unwrap_or_else(|error| panic!("stage e): {error}"));
    series
        .coefficients
        .iter()
        .enumerate()
        .map(|(at, coefficient)| {
            (
                format!("eps^{}", series.valuation + at as i64),
                coefficient.clone(),
            )
        })
        .collect()
}

/// The finalised value of a raw `p5l_library` result.
fn finalize_p5l(vakint: &Vakint, text: &str, plant: bool) -> Vec<(String, Atom)> {
    let text = if plant {
        let mut planted = false;
        text.lines()
            .map(|line| match line.rsplit_once(" : ") {
                Some((terminal, coefficient)) if !planted && !line.starts_with('{') => {
                    planted = true;
                    eprintln!("VKV planted: {terminal} doubled");
                    format!("{terminal} : 2*({coefficient})")
                }
                _ => line.to_owned(),
            })
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    } else {
        text.to_owned()
    };
    let loops: usize = std::env::var("VKV_LOOPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5);
    let mut settings = symbolic(LoopNormalizationFactor::GScheme);
    settings.number_of_terms_in_epsilon_expansion = std::env::var("VKV_EPS_TERMS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4);
    // The side's own catalogue: the package of the environment is loaded
    // first (the finaliser otherwise takes the built-in catalogue).
    let handle = vakint
        .p_library()
        .expect("the p library of the environment");
    let catalogue = vakint.p_master_catalogue();
    eprintln!(
        "VKV library {} ({}); master catalogue {}",
        handle.library.identity(),
        handle.source().unwrap_or_default(),
        catalogue
            .as_ref()
            .map(|catalogue| format!(
                "{} sha256 {}",
                catalogue.data_version(),
                catalogue.content_digest()
            ))
            .unwrap_or_else(|| "none".to_owned())
    );
    let retained = retained_from_p5l_output(&text, vk_symbol!(&settings.epsilon_symbol))
        .expect("a p5l_library result");
    let value = vakint
        .refinalise_p_retained(&settings, retained.as_view(), loops)
        .unwrap_or_else(|error| panic!("the finaliser: {error}"));
    vec![("value".to_owned(), value)]
}

/// The finalised value of `VKV_INPUT` into `VKV_OUT` (module documentation).
#[test]
#[ignore = "a tool: VKV_INPUT, VKV_OUT (module documentation)"]
fn value_tool_finalize() {
    Vakint::initialize_vakint_symbols();
    let input = path("VKV_INPUT");
    let out = path("VKV_OUT");
    let plant = std::env::var("VKV_PLANT").is_ok_and(|v| v == "1");
    let vakint = Vakint::new().unwrap();
    let bytes = std::fs::read(&input).unwrap();
    let values = if input.extension().is_some_and(|e| e == "vks") {
        finalize_capture(&vakint, &bytes, plant)
    } else {
        finalize_p5l(&vakint, &String::from_utf8(bytes).unwrap(), plant)
    };
    let text: String = values
        .iter()
        .map(|(key, value)| format!("{key}\t{}\n", value.to_canonical_string()))
        .collect();
    std::fs::write(&out, text).unwrap();
    eprintln!(
        "VKV finalised {} into {} ({} lines)",
        input.display(),
        out.display(),
        values.len()
    );
}

fn read_values(name: &str) -> BTreeMap<String, Atom> {
    let file = path(name);
    std::fs::read_to_string(&file)
        .unwrap()
        .lines()
        .map(|line| {
            let (key, value) = line
                .split_once('\t')
                .unwrap_or_else(|| panic!("{}: a line without a key", file.display()));
            (key.to_owned(), vk_parse!(value).unwrap())
        })
        .collect()
}

/// The keys of `a` and `b` whose values differ (a missing key is zero).
fn differing(a: &BTreeMap<String, Atom>, b: &BTreeMap<String, Atom>) -> (usize, Vec<String>) {
    let mut keys: Vec<&String> = a.keys().chain(b.keys()).collect();
    keys.sort();
    keys.dedup();
    let zero = Atom::Zero;
    let mut differing = Vec::new();
    for key in &keys {
        let difference = (a.get(*key).unwrap_or(&zero) - b.get(*key).unwrap_or(&zero)).expand();
        if !difference.is_zero() && !difference.together().expand().is_zero() {
            eprintln!("VKV DIFFERS {key}: A - B = {difference}");
            differing.push((*key).clone());
        }
    }
    (keys.len(), differing)
}

/// `VKV_A` and `VKV_B` equal by value (module documentation).
#[test]
#[ignore = "a tool: VKV_A, VKV_B (module documentation)"]
fn value_tool_compare() {
    Vakint::initialize_vakint_symbols();
    let (a, b) = (read_values("VKV_A"), read_values("VKV_B"));
    let (keys, differing) = differing(&a, &b);
    eprintln!(
        "VKV compare: {keys} keys, {} equal by value, {} differ",
        keys - differing.len(),
        differing.len()
    );
    assert!(differing.is_empty(), "values differ at {differing:?}");
}

/// The tool on a small reduced capture written as `.vks`: finalised twice,
/// equal by value through the text form; the planted copy differs and is
/// caught. The p5l planting rewrites only the first coefficient line.
#[test]
fn value_tool_finalises_and_catches_a_planted_defect() {
    use crate::p_integral::{DirectClosureInput, MassiveClosure};
    Vakint::initialize_vakint_symbols();
    let vakint = Vakint::new().unwrap();
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 5,
        ..symbolic(LoopNormalizationFactor::MSbar)
    };
    let parse = |text: &str| vk_parse!(text).unwrap();
    let inputs = vec![(
        MassiveClosure {
            momentum: parse("p(1)"),
            mass_squared: parse("vkvtoolm"),
            power: 2,
        },
        DirectClosureInput {
            topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
            routing: vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("p(1)"), parse("p(1)")),
            ],
            numerator: parse("dot(k(1),p(1))^2"),
        },
    )];
    let options = super::LowerOptions {
        remnant: super::RemnantPolicy::capture_only(),
        ..super::LowerOptions::default()
    };
    let (lowered, _) = super::lower(
        &vakint,
        &settings,
        super::StageInput::Direct(&inputs),
        &options,
    )
    .unwrap();
    let (reduced, _) = super::reduce(
        &vakint,
        &settings,
        &lowered,
        &super::ReduceOptions::default(),
    )
    .unwrap();
    let mut bytes = Vec::new();
    reduced.write(&mut bytes).unwrap();
    let text = |values: Vec<(String, Atom)>| -> BTreeMap<String, Atom> {
        values
            .into_iter()
            .map(|(key, value)| (key, vk_parse!(&value.to_canonical_string()).unwrap()))
            .collect()
    };
    let first = text(finalize_capture(&vakint, &bytes, false));
    let second = text(finalize_capture(&vakint, &bytes, false));
    assert!(!first.is_empty());
    assert!(differing(&first, &second).1.is_empty());
    let planted = text(finalize_capture(&vakint, &bytes, true));
    assert!(
        !differing(&first, &planted).1.is_empty(),
        "the planted defect is caught"
    );
}
