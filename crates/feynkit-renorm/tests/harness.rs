//! Comparison harness against the frozen Python oracle: every fixture is checked
//! for its provenance, every exported string is parsed by the Symbolica of this
//! workspace, and the functionals of the oracle are evaluated here on the
//! exported explicit samples.

#[path = "harness/fixtures.rs"]
mod fixtures;
#[path = "harness/map.rs"]
mod map;
#[path = "harness/oracle.rs"]
mod oracle;

use std::collections::{BTreeMap, HashMap};

use map::Scheme;
use oracle::{Functional, Samples};
use serde_json::Value;
use symbolica::atom::AtomCore;

/// Every string of a JSON document that holds an expression of the package.
fn expressions(value: &Value) -> Vec<&str> {
    let mut found = Vec::new();
    let mut stack = vec![value];
    while let Some(value) = stack.pop() {
        match value {
            // canonical strings qualify every symbol with its attributes (`::{..}::`)
            Value::String(text) if text.contains("hepkit_renorm::{") => found.push(text.as_str()),
            Value::Array(items) => stack.extend(items),
            Value::Object(items) => stack.extend(items.values()),
            _ => {}
        }
    }
    found
}

/// Parses a string and checks the canonical round trip; returns whether the canonical text is the given text.
fn round_trip(text: &str) -> bool {
    let atom = oracle::parse(text).unwrap_or_else(|error| panic!("{error}: {text}"));
    let canonical = atom.to_canonical_string();
    let again = oracle::parse(&canonical).expect("canonical string");
    assert_eq!(again, atom, "{text}");
    assert_eq!(again.to_canonical_string(), canonical, "{text}");
    canonical == text
}

const STORES: [&str; 2] = ["sm_one_family_store", "sm_store"];

#[test]
fn fixtures_have_provenance() {
    let record = fixtures::check_provenance();
    record.check_identity().unwrap();
    assert!(
        record.command.contains(&record.oracle),
        "{}",
        record.command
    );
}

/// The runs of the oracle among the fixtures: name and document.
fn runs(record: &fixtures::Provenance) -> Vec<(String, Value)> {
    record
        .files
        .keys()
        .filter(|name| name.starts_with("runs/"))
        .map(|name| (name.clone(), fixtures::json(name)))
        .collect()
}

#[test]
fn provenance_of_another_oracle_is_refused() {
    // the negative controls of the provenance: a record that does not name the oracle, or a run made elsewhere
    let zeros = "0".repeat(40);
    let altered = |change: &dyn Fn(&mut fixtures::Provenance)| {
        let mut record = fixtures::provenance();
        change(&mut record);
        record
    };
    for record in [
        altered(&|r| r.oracle_commit = zeros.clone()),
        altered(&|r| r.oracle_commit.clear()),
        altered(&|r| r.oracle = "another commit".to_owned()),
        altered(&|r| r.tool_sha256 = "0".repeat(64)),
    ] {
        let refused = record.check_identity().unwrap_err();
        println!("refused: {refused}");
    }
    let record = fixtures::provenance();
    let runs = runs(&record);
    assert!(!runs.is_empty(), "no run of the oracle");
    for (name, run) in &runs {
        record.check_run(name, run).unwrap();
        for (key, value) in [
            ("oracle_commit", Value::from(zeros.clone())),
            ("oracle_commit", Value::Null),
            ("package_trees", serde_json::json!({})),
            (
                "package_trees",
                serde_json::json!({"python/hepkit_renorm/hepkit_renorm": zeros}),
            ),
            ("run_report_sha256", Value::from("0".repeat(64))),
            ("run_report_sha256", Value::from("")),
        ] {
            let mut altered = run.clone();
            altered[key] = value;
            let refused = record.check_run(name, &altered).unwrap_err();
            println!("refused: {refused}");
        }
        let mut computed = fixtures::provenance();
        computed.files.get_mut(name).expect("record").origin = "computed".to_owned();
        computed.check_run(name, run).unwrap_err();
    }
}

#[test]
fn stores_and_order_data_parse() {
    // the base's Symbolica reads what the package's Symbolica wrote
    let mut report = String::new();
    for name in [
        "golden/sm_one_family_store.json.gz",
        "golden/sm_store.json.gz",
        "golden/sm_one_family_order_data.json.gz",
        "golden/sm_order_data.json.gz",
        "golden/toy_flavour_order_data.json.gz",
    ] {
        let document = fixtures::json(name);
        let strings = expressions(&document);
        let expected = if name.contains("store") {
            document["entries"]
                .as_array()
                .expect("entries")
                .iter()
                .map(|entry| entry["laurent"].as_object().expect("laurent").len())
                .sum()
        } else {
            2 * document["orders"].as_array().expect("orders").len()
        };
        assert_eq!(strings.len(), expected, "{name}: expressions in the file");
        let identical = strings.iter().filter(|text| round_trip(text)).count();
        report += &format!(
            "{name}: {} parsed, {identical} byte-identical\n",
            strings.len()
        );
    }
    // the synthetic inputs and outputs of the order-l tests, and the writer's synthetic store
    for name in [
        "orders/matching_chiral_qed.json.gz",
        "orders/writer_order2.json.gz",
        "orders/matching_more.json.gz",
    ] {
        let document = fixtures::json(name);
        let strings = expressions(&document);
        assert!(!strings.is_empty(), "{name}");
        let identical = strings.iter().filter(|text| round_trip(text)).count();
        report += &format!(
            "{name}: {} parsed, {identical} byte-identical\n",
            strings.len()
        );
    }
    print!("{report}");
}

fn samples(model: &str) -> Samples {
    Samples::new(&fixtures::json(&format!("samples/{model}.json.gz")))
}

/// The values of one exported record on every class and dimension, compared with the exported ones; returns the
/// number of compared values and the values.
fn compare(
    record: &Value,
    functional: &Functional,
    samples: &Samples,
    what: &str,
) -> (usize, Vec<u64>) {
    let mut compared = 0;
    let mut found = Vec::new();
    let values = record["values"].as_object().expect("values");
    assert!(!values.is_empty(), "{what}: no values");
    let antighost = record["antighost_values"].as_object().into_iter().flatten();
    for (class, by_dimension) in values.iter().chain(antighost) {
        for (dimension, expected) in by_dimension.as_object().expect("dimensions") {
            let dimension: usize = dimension.parse().expect("dimension");
            for (k, expected) in expected.as_array().expect("values").iter().enumerate() {
                let expected = expected.as_u64().expect("value");
                let value = functional.value(samples, dimension, class, k);
                assert_eq!(
                    value, expected,
                    "{what}: class {class}, D = {dimension}, sample {k}"
                );
                found.push(value);
                compared += 1;
            }
        }
    }
    (compared, found)
}

/// The dimensions and the number of samples of every value record of a file.
fn check_dimensions(record: &Value, expected: &[(usize, usize)], what: &str) {
    for key in ["values", "antighost_values"] {
        for (class, by_dimension) in record[key].as_object().into_iter().flatten() {
            let mut found: Vec<(usize, usize)> = by_dimension
                .as_object()
                .expect("dimensions")
                .iter()
                .map(|(dimension, values)| {
                    (
                        dimension.parse().expect("dimension"),
                        values.as_array().expect("values").len(),
                    )
                })
                .collect();
            found.sort_unstable();
            assert_eq!(found, expected, "{what} {class}");
        }
    }
}

/// Samples per class in the dimensions of the fixtures.
const ALL_DIMENSIONS: [(usize, usize); 4] = [(4, 2), (6, 2), (8, 1), (10, 1)];
/// The dimensions of the signatures; the three-family model has no other ones.
const SIGNATURE_DIMENSIONS: [usize; 2] = [4, 6];

fn compare_bases(model: &str, files: &[&str]) {
    compare_part(model, files, 0, 1);
}

/// The elements `part, part + parts, ...` of the bases.
fn compare_part(model: &str, files: &[&str], part: usize, parts: usize) {
    let samples = samples(model);
    for file in files {
        let document = fixtures::json(&format!("bases/{file}.json.gz"));
        let all = document["elements"].as_array().expect("elements");
        let elements: Vec<&Value> = all.iter().skip(part).step_by(parts).collect();
        let (mut compared, mut nonzero, mut identical, mut antighost) = (0, 0, 0, 0);
        for element in &elements {
            let name = element["name"].as_str().expect("name");
            check_dimensions(
                element,
                if model == "sm" {
                    &ALL_DIMENSIONS[..2]
                } else {
                    &ALL_DIMENSIONS
                },
                name,
            );
            antighost += element["antighost_values"]
                .as_object()
                .expect("antighost classes")
                .len();
            let density = element["density"].as_str().expect("density");
            identical += usize::from(round_trip(density));
            let functional = Functional::parse(density);
            let (count, found) = compare(element, &functional, &samples, &format!("{file} {name}"));
            compared += count;
            nonzero += found.iter().filter(|value| **value != 0).count();
        }
        println!(
            "{file}: {} of {} elements ({identical} densities byte-identical), {compared} values, {nonzero} non-zero, \
             {antighost} classes with antighost or auxiliary legs",
            elements.len(),
            all.len()
        );
        assert!(nonzero > 0, "{file}: only zeros compared");
    }
}

#[test]
fn ghost_0_basis_has_the_exported_values() {
    compare_bases("sm_one_family", &["sm_one_family_all_order_g0"]);
}

#[test]
fn ghost_1_basis_has_the_exported_values_in_its_first_half() {
    compare_part("sm_one_family", &["sm_one_family_all_order_g1"], 0, 2);
}

#[test]
fn ghost_1_basis_has_the_exported_values_in_its_second_half() {
    compare_part("sm_one_family", &["sm_one_family_all_order_g1"], 1, 2);
}

#[test]
fn counterterm_and_breaking_bases_have_the_exported_values() {
    compare_bases(
        "sm_one_family",
        &["sm_one_family_counterterm_Q", "sm_one_family_breaking_N"],
    );
    compare_bases("toy_flavour", &["toy_flavour_counterterm_Q"]);
}

#[test]
fn three_family_counterterm_basis_has_the_exported_values() {
    compare_bases("sm", &["sm_counterterm_Q"]);
}

/// The heads of a functional's factors.
fn heads(functional: &Functional) -> Vec<&str> {
    functional
        .terms
        .iter()
        .flat_map(|term| &term.factors)
        .filter_map(|factor| match &factor.head {
            oracle::Head::Tensor(name) => Some(name.as_str()),
            oracle::Head::Matrix(_) => None,
        })
        .collect()
}

#[test]
fn evaluator_paths_have_the_exported_values() {
    // the paths of the evaluator that no basis element reaches; where the algebra gives the value in another way, the
    // second functional has the same values by an identity of the algebra
    let document = fixtures::json("evaluator/paths.json.gz");
    let samples = samples(document["model"].as_str().expect("model"));
    let mut seen = Vec::new();
    for record in document["functionals"].as_array().expect("functionals") {
        let name = record["name"].as_str().expect("name");
        check_dimensions(record, &ALL_DIMENSIONS, name);
        let functional = Functional::parse(record["density"].as_str().expect("density"));
        let (count, found) = compare(record, &functional, &samples, name);
        // delta and the traces do not vanish in any dimension; the classical action has vanishing values
        assert!(
            found.iter().all(|value| *value != 0) || name == "yukawa",
            "{name}"
        );
        assert!(found.iter().any(|value| *value != 0), "{name}");
        let mut identity = "no second form";
        if let Some(other) = record.get("equals") {
            let second = Functional::parse(other["density"].as_str().expect("density"));
            assert_ne!(second, functional, "{name}");
            assert_eq!(compare(record, &second, &samples, name).1, found, "{name}");
            identity = other["what"].as_str().expect("identity");
        }
        // the functional does reach the path
        let heads = heads(&functional);
        let reaches = match name {
            "trace" => heads == ["gamma", "gamma"],
            "trace_gamma5" => heads.contains(&"gamma5") && heads.len() == 5,
            "dsym" => heads == ["dsym"],
            "gamma5" => heads == ["gamma5"],
            "conjugate_scalar" => functional.terms[0].scalars[0]
                .0
                .starts_with("symbolica::conj:"),
            "scalar" => !functional.terms[0].scalars[0].0.contains("conj"),
            "power_f" => heads == ["f", "f"],
            "power_eps" => heads == ["eps", "eps"],
            "power_gbar" => heads == ["gbar", "gbar"],
            "delta_lorentz" => heads == ["delta"],
            "yukawa" => functional.terms.iter().any(|term| {
                term.scalars
                    .iter()
                    .any(|(scalar, _)| scalar.starts_with("symbolica::conj:"))
            }),
            "antighost_order" => record["values"]
                .as_object()
                .expect("values")
                .keys()
                .eq(["agh_G gh_G G"]),
            other => panic!("unknown path {other}"),
        };
        assert!(reaches, "{name}: {heads:?}");
        println!("{name}: {count} values; {identity}");
        seen.push(name.to_owned());
    }
    assert_eq!(seen.len(), 12, "{seen:?}");
}

#[test]
fn order_l_functionals_have_the_exported_values() {
    // the functionals of the synthetic order-l data (they contain gamma5), by their JSON pointers
    let mut total = 0;
    for name in ["matching_chiral_qed", "matching_more", "writer_order2"] {
        let document = fixtures::json(&format!("evaluator/{name}.json.gz"));
        let strings = fixtures::json(document["document"].as_str().expect("document"));
        let records = document["functionals"].as_array().expect("functionals");
        let mut samples_of: HashMap<&str, Samples> = HashMap::new();
        let (mut compared, mut nonzero, mut gamma5) = (0, 0, 0);
        for record in records {
            let model = record["model"].as_str().expect("model");
            let samples = samples_of.entry(model).or_insert_with(|| samples(model));
            let pointer = record["pointer"].as_str().expect("pointer");
            let text = strings.pointer(pointer).and_then(Value::as_str);
            let functional = Functional::parse(text.expect("functional"));
            gamma5 += usize::from(heads(&functional).contains(&"gamma5"));
            if record["values"].as_object().expect("values").is_empty() {
                assert!(functional.terms.is_empty(), "{name} {pointer}");
                continue;
            }
            check_dimensions(record, &ALL_DIMENSIONS, pointer);
            let (count, found) = compare(record, &functional, samples, pointer);
            compared += count;
            nonzero += found.iter().filter(|value| **value != 0).count();
        }
        println!(
            "{name}: {} functionals ({gamma5} with gamma5), {compared} values, {nonzero} non-zero",
            records.len()
        );
        assert!(nonzero > 0, "{name}");
        total += gamma5;
    }
    assert!(total > 0, "no functional with gamma5");
}

#[test]
fn b_tables_and_run_have_the_recorded_results() {
    // rank and kernel of b and the cold run of the oracle
    for name in ["unit", "random_1", "random_2"] {
        let table = fixtures::json(&format!("btable/sm_one_family_{name}.json.gz"));
        assert_eq!(
            (&table["rank"], &table["kernel_dimension"]),
            (&84.into(), &25.into()),
            "{name}"
        );
        assert_eq!(table["rows"].as_object().expect("rows").len(), 109);
    }
    let record = fixtures::provenance();
    let runs = runs(&record);
    assert!(
        runs.iter()
            .any(|(name, _)| name == "runs/sm_one_family.json.gz")
    );
    for (name, run) in &runs {
        record.check_run(name, run).unwrap();
        assert_eq!(run["status"], "done", "{name}");
        assert_eq!(run["all_checks_passed"], true, "{name}");
        let checks = run["checks"].as_array().expect("checks");
        assert!(checks.iter().all(|check| check["passed"] == true), "{name}");
        println!("{name}: {} checks", checks.len());
    }
}

/// The table `b Q = B N` of one point of the parameters against the images `b Q` and the basis `N`: every row on every
/// class, both sides evaluated here at the parameter values of the table; returns the exact rows.
fn check_b_table(label: &str) -> BTreeMap<String, BTreeMap<String, (String, String)>> {
    const DIMENSION: usize = 4;
    let table = fixtures::json(&format!("btable/sm_one_family_{label}.json.gz"));
    let images = fixtures::json("btable/sm_one_family_images.json.gz");
    let target = fixtures::json("bases/sm_one_family_breaking_N.json.gz");
    let source = fixtures::json("bases/sm_one_family_counterterm_Q.json.gz");
    let names = |document: &Value, key: &str| -> Vec<String> {
        document[key]
            .as_array()
            .expect("elements")
            .iter()
            .map(|element| {
                let name = element.as_str().or_else(|| element["name"].as_str());
                name.expect("name").to_owned()
            })
            .collect()
    };
    assert_eq!(names(&table, "source"), names(&source, "elements"));
    assert_eq!(names(&table, "target"), names(&target, "elements"));
    assert_eq!(names(&images, "images"), names(&source, "elements"));
    let rows: BTreeMap<String, BTreeMap<String, (String, String)>> =
        serde_json::from_value(table["rows"].clone()).expect("rows");
    assert_eq!(
        rows.keys()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>(),
        names(&table, "source")
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
    );
    let mut samples = samples("sm_one_family");
    let representation = &samples.spaces[&DIMENSION].representation;
    let (field, i) = (representation.field, representation.i);
    for (name, value) in table["parameters"].as_object().expect("parameters") {
        let symbol = table["symbols"][name].as_str().expect("symbol");
        samples.set_scalar(symbol, field.rational(value.as_str().expect("value")));
    }
    // every element of N on its classes
    type Values = HashMap<(String, usize), u64>;
    let evaluate = |functional: &Functional, classes: Vec<&String>| -> Values {
        classes
            .into_iter()
            .flat_map(|class| (0..2).map(move |k| (class.clone(), k)))
            .map(|(class, k)| {
                let value = functional.value(&samples, DIMENSION, &class, k);
                ((class, k), value)
            })
            .collect()
    };
    let of = |record: &Value| -> Values {
        let functional = Functional::parse(record["density"].as_str().expect("density"));
        let classes = record["values"].as_object().expect("values").keys();
        evaluate(&functional, classes.collect())
    };
    let basis: HashMap<String, Values> = target["elements"]
        .as_array()
        .expect("elements")
        .iter()
        .map(|element| {
            (
                element["name"].as_str().expect("name").to_owned(),
                of(element),
            )
        })
        .collect();
    let (mut compared, mut nonzero, mut entries) = (0, 0, 0);
    for image in images["images"].as_array().expect("images") {
        let name = image["name"].as_str().expect("name");
        let left = if image["density"] == "0" {
            Values::new()
        } else {
            of(image)
        };
        let mut right = Values::new();
        for (element, (re, im)) in &rows[name] {
            let entry = field.add(field.rational(re), field.mul(field.rational(im), i));
            assert_ne!(entry, 0, "{name} {element}");
            entries += 1;
            for (key, value) in &basis[element] {
                let sum = right.entry(key.clone()).or_insert(0);
                *sum = field.add(*sum, field.mul(entry, *value));
            }
        }
        for key in left.keys().chain(right.keys()) {
            let (found, want) = (
                right.get(key).copied().unwrap_or(0),
                left.get(key).copied().unwrap_or(0),
            );
            assert_eq!(found, want, "{label} {name} {key:?}");
            compared += 1;
            nonzero += usize::from(want != 0);
        }
    }
    // the rank of the rows over GF(p)
    let columns: HashMap<String, usize> = names(&table, "target").into_iter().zip(0..).collect();
    let matrix: Vec<Vec<u64>> = rows
        .values()
        .map(|row| {
            let mut dense = vec![0; columns.len()];
            for (element, (re, im)) in row {
                dense[columns[element]] =
                    field.add(field.rational(re), field.mul(field.rational(im), i));
            }
            dense
        })
        .collect();
    let rank = rank(matrix, field);
    println!("{label}: {entries} entries, {compared} values ({nonzero} non-zero), rank {rank}");
    assert!(nonzero > 0);
    assert_eq!((rank, rows.len() - rank), (84, 25), "{label}");
    rows
}

fn rank(mut matrix: Vec<Vec<u64>>, field: oracle::Field) -> usize {
    let columns = matrix[0].len();
    let mut rank = 0;
    for column in 0..columns {
        let Some(pivot) = (rank..matrix.len()).find(|row| matrix[*row][column] != 0) else {
            continue;
        };
        matrix.swap(rank, pivot);
        let inverse = field.inv(matrix[rank][column]);
        let pivot_row: Vec<u64> = matrix[rank]
            .iter()
            .map(|x| field.mul(*x, inverse))
            .collect();
        for row in matrix.iter_mut().skip(rank + 1) {
            if row[column] != 0 {
                let factor = field.neg(row[column]);
                for (x, y) in row.iter_mut().zip(&pivot_row) {
                    *x = field.add(*x, field.mul(factor, *y));
                }
            }
        }
        rank += 1;
    }
    rank
}

#[test]
fn b_table_at_unit_couplings_maps_the_basis_onto_the_images() {
    check_b_table("unit");
}

#[test]
fn b_tables_at_random_couplings_map_the_basis_onto_the_images() {
    let points = ["random_1", "random_2"].map(check_b_table);
    let unit: BTreeMap<String, BTreeMap<String, (String, String)>> =
        serde_json::from_value(fixtures::json("btable/sm_one_family_unit.json.gz")["rows"].clone())
            .expect("rows");
    let count = |rows: &BTreeMap<String, BTreeMap<String, (String, String)>>| -> usize {
        rows.values().map(BTreeMap::len).sum()
    };
    for point in &points {
        // the support does not depend on the point; a wrong power of a coupling changes an entry at some point
        assert_eq!(count(point), count(&unit));
        let mut depends = 0;
        for (name, row) in &unit {
            for (element, entry) in row {
                depends += usize::from(point[name].get(element) != Some(entry));
            }
        }
        println!(
            "{depends} of {} entries depend on the couplings",
            count(&unit)
        );
        assert!(depends > 0);
    }
    assert_ne!(points[0], points[1]);
}

#[test]
fn store_coefficients_have_the_exported_values() {
    for store in STORES {
        let document = fixtures::json(&format!("functionals/{store}.json.gz"));
        let entries = fixtures::json(document["store"].as_str().expect("store"));
        let model = document["model"].as_str().expect("model");
        let samples = samples(model);
        let mut texts: HashMap<(String, String), String> = HashMap::new();
        for entry in entries["entries"].as_array().expect("entries") {
            for (key, text) in entry["laurent"].as_object().expect("laurent") {
                texts.insert(
                    (
                        entry["name"].as_str().expect("name").to_owned(),
                        key.clone(),
                    ),
                    text.as_str().expect("text").to_owned(),
                );
            }
        }
        let mut compared = 0;
        let records = document["coefficients"].as_array().expect("coefficients");
        for record in records {
            let name = record["entry"].as_str().expect("entry");
            let key: Vec<i64> = record["key"]
                .as_array()
                .expect("key")
                .iter()
                .map(|x| x.as_i64().expect("key"))
                .collect();
            let text = texts
                .iter()
                .find(|((entry, k), _)| entry == name && parse_key(k) == key)
                .unwrap_or_else(|| panic!("{store}: no coefficient {name} {key:?}"))
                .1;
            let functional = Functional::parse(text);
            compared += compare(
                record,
                &functional,
                &samples,
                &format!("{store} {name} {key:?}"),
            )
            .0;
        }
        assert_eq!(records.len(), texts.len(), "{store}");
        let unphysical = |name: &str, key: [i64; 2]| {
            let record = records
                .iter()
                .find(|r| r["entry"] == name && r["key"] == serde_json::json!(key))
                .expect("record");
            let classes = record["classes"].as_array().expect("classes");
            assert_eq!(classes.len(), record["values"].as_object().unwrap().len());
            let some = classes
                .iter()
                .filter(|class| {
                    class.as_array().expect("class").iter().any(|leg| {
                        let leg = leg.as_str().expect("leg");
                        leg.starts_with("agh_") || leg.starts_with("b_")
                    })
                })
                .count();
            (some, classes.len())
        };
        // the classes with antighost or auxiliary legs are among them
        assert_eq!(unphysical("S0", [0, 0]), (11, 77), "{store}");
        assert_eq!(unphysical("Delta1", [0, 0]), (2, 77), "{store}");
        assert_eq!(unphysical("deltaS1", [0, -1]), (4, 57), "{store}");
        println!("{store}: {} coefficients, {compared} values", records.len());
    }
}

/// The Laurent key of a store file, `"e"` or `"r,e"`, as `[r, e]`.
fn parse_key(text: &str) -> Vec<i64> {
    let parts: Vec<i64> = text
        .split(',')
        .map(|x| {
            x.trim()
                .trim_matches(['(', ')'])
                .trim()
                .parse()
                .expect("key")
        })
        .collect();
    if parts.len() == 1 {
        vec![0, parts[0]]
    } else {
        parts
    }
}

/// The signature of exact values (`export_fixtures.py`, `signature`): sha256 over the lines
/// `class|D|sample|value`, classes sorted as strings, dimensions (4, 6) and samples ascending.
fn signature(values: &BTreeMap<String, BTreeMap<usize, Vec<u64>>>) -> String {
    use sha2::{Digest, Sha256};

    let mut hasher = Sha256::new();
    for (class, by_dimension) in values {
        for (dimension, samples) in by_dimension {
            for (k, value) in samples.iter().enumerate() {
                hasher.update(format!("{class}|{dimension}|{k}|{value}\n"));
            }
        }
    }
    hasher
        .finalize()
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// The values of an element's functional on the classes of its signature in the dimensions of the signature.
fn values(
    record: &Value,
    functional: &Functional,
    samples: &Samples,
) -> BTreeMap<String, BTreeMap<usize, Vec<u64>>> {
    record["values"]
        .as_object()
        .expect("values")
        .iter()
        .map(|(class, by_dimension)| {
            let computed = by_dimension
                .as_object()
                .expect("dimensions")
                .iter()
                .map(|(dimension, expected)| {
                    let dimension: usize = dimension.parse().expect("dimension");
                    (dimension, expected)
                })
                .filter(|(dimension, _)| SIGNATURE_DIMENSIONS.contains(dimension))
                .map(|(dimension, expected)| {
                    let count = expected.as_array().expect("values").len();
                    let found = (0..count)
                        .map(|k| functional.value(samples, dimension, class, k))
                        .collect();
                    (dimension, found)
                })
                .collect();
            (class.clone(), computed)
        })
        .collect()
}

#[test]
fn deliberate_errors_are_noticed() {
    // negative controls: a reading of the functionals with one sign or projector exchanged disagrees with the oracle;
    // each control is applied to elements whose reading it changes at all (an element without the changed object
    // cannot notice it)
    use oracle::Mutation::*;

    let samples = samples("sm_one_family");
    let mut elements = Vec::new();
    for g in [0, 1] {
        let document = fixtures::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
        for element in document["elements"].as_array().expect("elements") {
            let density = element["density"].as_str().expect("density");
            elements.push((element.clone(), Functional::parse(density)));
        }
    }
    // the all-order bases are written with colour traces: the structure constants occur in the classical action
    let store = fixtures::json("functionals/sm_one_family_store.json.gz");
    let entries = fixtures::json("golden/sm_one_family_store.json.gz");
    for record in store["coefficients"].as_array().expect("coefficients") {
        if record["entry"] == "S0" {
            let text = entries["entries"]
                .as_array()
                .expect("entries")
                .iter()
                .find(|entry| entry["name"] == "S0")
                .and_then(|entry| entry["laurent"]["0"].as_str())
                .expect("S0");
            elements.push((record.clone(), Functional::parse(text)));
        }
    }
    for mutation in [
        GrassmannSigns,
        LeviCivita,
        Derivatives,
        Chirality,
        HattedGammas,
        StructureConstants,
    ] {
        let affected: Vec<_> = elements
            .iter()
            .filter(|(_, functional)| {
                // the signs of the assignments matter only for terms with two odd legs or more
                let odd_pairs = functional.terms.iter().any(|term| {
                    term.occurrences
                        .iter()
                        .filter(|o| samples.odd[&o.field])
                        .count()
                        > 1
                });
                (mutation != GrassmannSigns || odd_pairs)
                    && functional.mutated(mutation) != *functional
            })
            .collect();
        // a spread over the bases: every n-th of the affected elements
        let step = affected.len().div_ceil(40).max(1);
        let chosen: Vec<_> = affected.iter().step_by(step).collect();
        let mut changed = 0;
        for (element, functional) in &chosen {
            let found = values(element, &functional.mutated(mutation), &samples);
            let correct = values(element, functional, &samples);
            changed += usize::from(found != correct);
        }
        println!(
            "{mutation:?}: {changed} of {} tried elements notice ({} of {} elements contain the changed object)",
            chosen.len(),
            affected.len(),
            elements.len()
        );
        assert!(changed > 0, "{mutation:?}: no element notices the error");
    }
}

#[test]
fn name_map_covers_every_manifest_name_with_equal_fingerprints() {
    // the stable names of the oracle are found again by the exact fingerprints of the exported
    // samples, so that no random stream of the oracle has to be reproduced
    let golden = fixtures::json("golden/all_order_manifest_sm_one_family.json");
    let samples = samples("sm_one_family");
    let mut total = 0;
    for g in [0, 1] {
        let map = fixtures::json(&format!("names/sm_one_family_g{g}.json"));
        let document = fixtures::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
        assert_eq!(map["manifest_hash"], document["manifest_hash"]);
        let elements: HashMap<&str, &Value> = document["elements"]
            .as_array()
            .expect("elements")
            .iter()
            .map(|element| (element["name"].as_str().expect("name"), element))
            .collect();
        let mut seen = HashMap::new();
        for entry in map["names"].as_array().expect("names") {
            let name = entry["name"].as_str().expect("name");
            let element = elements
                .get(name)
                .unwrap_or_else(|| panic!("{name}: no exported element"));
            let functional = Functional::parse(element["density"].as_str().expect("density"));
            let found = signature(&values(element, &functional, &samples));
            assert_eq!(entry["signature"], found, "{name}");
            if let Some(other) = seen.insert(found, name.to_owned()) {
                panic!("{name} and {other} have the same signature");
            }
        }
        // the golden manifest (names and digests) and the map agree, in the same order
        let manifest = &golden[format!("ghost_{g}")];
        let names = map["names"].as_array().expect("names");
        let pairs: Vec<(String, String)> = manifest["elements"]
            .as_array()
            .expect("golden elements")
            .iter()
            .map(|pair| {
                (
                    pair[0].as_str().unwrap().to_owned(),
                    pair[1].as_str().unwrap().to_owned(),
                )
            })
            .collect();
        let mapped: Vec<(String, String)> = names
            .iter()
            .map(|entry| {
                (
                    entry["name"].as_str().unwrap().to_owned(),
                    entry["digest"].as_str().unwrap().to_owned(),
                )
            })
            .collect();
        assert_eq!(pairs, mapped, "ghost {g}: golden manifest and name map");
        assert_eq!(manifest["hash"], map["manifest_hash"], "ghost {g}");
        assert_eq!(
            seen.len(),
            names.len(),
            "ghost {g}: signatures are distinct"
        );
        total += names.len();
        println!("ghost {g}: {} names", names.len());
    }
    println!("{total} names found by their fingerprints");
}

#[test]
fn exported_tables_have_the_recorded_sizes() {
    // counts of the classes and bases, from the exported class lists
    let expected = [
        ("sm_one_family", [(85, 109), (168, 353), (280, 879)]),
        ("sm", [(85, 571), (168, 2892), (280, 8875)]),
    ];
    for (model, counts) in expected {
        let document = fixtures::json(&format!("classes/{model}.json.gz"));
        for (g, (classes, structures)) in counts.into_iter().enumerate() {
            let totals = &document["totals"][g.to_string()];
            assert_eq!(totals["classes"], classes, "{model} {g}");
            assert_eq!(totals["structures_with_flavour"], structures, "{model} {g}");
        }
        let fields = fixtures::json(&format!("fields/{model}.json"));
        assert_eq!(fields["model"], model);
        assert!(!fields["fields"].as_array().expect("fields").is_empty());
    }
    // the names of the bases of the first one-family run
    let golden = fixtures::json("golden/stage_a_one_family_bases.json");
    for (label, list) in [("counterterm_Q", "Q"), ("breaking_N", "N")] {
        let document = fixtures::json(&format!("bases/sm_one_family_{label}.json.gz"));
        let names: Vec<&str> = document["elements"]
            .as_array()
            .expect("elements")
            .iter()
            .map(|element| element["name"].as_str().expect("name"))
            .collect();
        let expected: Vec<&str> = golden[list]
            .as_array()
            .expect("names")
            .iter()
            .map(|name| name.as_str().expect("name"))
            .collect();
        assert_eq!(names, expected, "{label}");
    }
}

/// Where the vertex functions written for the Python reader go (below Cargo's target directory).
fn output_directory() -> std::path::PathBuf {
    let directory =
        std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("feynkit-renorm-harness");
    std::fs::create_dir_all(&directory).expect("output directory");
    directory
}

#[test]
fn mapped_vertex_functions_are_written_for_the_python_reader() {
    // the other direction: the package reads Idenso/Spenso expressions with its own reader
    // (`export_fixtures.py --check-rust <file>` of this directory)
    let scheme = Scheme::new();
    let mut records = Vec::new();
    let mut unmapped = 0;
    for g in [0, 1] {
        let document = fixtures::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
        let odd = samples("sm_one_family").odd.clone();
        for element in document["elements"].as_array().expect("elements") {
            let functional = Functional::parse(element["density"].as_str().expect("density"));
            for class in element["values"].as_object().expect("values").keys() {
                let legs: Vec<String> = class.split(' ').map(str::to_owned).collect();
                match map::vertex(&functional, &legs, &odd, &scheme) {
                    Some(value) => records.push(serde_json::json!({
                        "name": element["name"],
                        "ghost_number": g,
                        "class": class,
                        "expression": value.expand().to_canonical_string(),
                    })),
                    None => unmapped += 1,
                }
            }
        }
    }
    let path = output_directory().join("vertices.json");
    let document = serde_json::json!({"model": "sm_one_family", "vertices": records});
    std::fs::write(&path, serde_json::to_string(&document).expect("json")).expect("write");
    println!(
        "{} vertex functions written to {}; {unmapped} not in the map (other groups)",
        records.len(),
        path.display()
    );
    assert!(!records.is_empty());
}

#[test]
fn own_samples_are_written_for_the_python_reader() {
    // Rust draws its own samples, evaluates the functionals of the oracle on them and writes the numbers; the package
    // evaluates the same functionals on the same numbers (`export_fixtures.py --check-rust`)
    let mut samples = samples("sm_one_family");
    let mut stream = oracle::Stream::new(20_261_201);
    let mut records = Vec::new();
    for g in [0, 1] {
        let document = fixtures::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
        for element in document["elements"]
            .as_array()
            .expect("elements")
            .iter()
            .take(150)
        {
            let functional = Functional::parse(element["density"].as_str().expect("density"));
            let classes: Vec<String> = element["values"]
                .as_object()
                .expect("values")
                .keys()
                .cloned()
                .collect();
            for class in classes {
                for dimension in [4, 6] {
                    let field = samples.spaces[&dimension].representation.field;
                    let drawn =
                        samples.spaces[&dimension].classes[&class].redrawn(&mut stream, field);
                    let document = drawn.document();
                    let key = format!("{class}#own");
                    let count = drawn.count();
                    samples
                        .spaces
                        .get_mut(&dimension)
                        .expect("space")
                        .classes
                        .insert(key.clone(), drawn);
                    let values: Vec<u64> = (0..count)
                        .map(|k| functional.value(&samples, dimension, &key, k))
                        .collect();
                    records.push(serde_json::json!({
                        "name": element["name"],
                        "ghost_number": g,
                        "class": class,
                        "dimension": dimension,
                        "momenta": document["momenta"],
                        "polarisations": document["polarisations"],
                        "values": values,
                    }));
                }
            }
        }
    }
    let path = output_directory().join("own_samples.json");
    let document = serde_json::json!({"model": "sm_one_family", "records": records});
    std::fs::write(&path, serde_json::to_string(&document).expect("json")).expect("write");
    println!(
        "{} class evaluations on samples drawn here, written to {}",
        records.len(),
        path.display()
    );
}

#[test]
fn format2_model_round_trips() {
    // the Rust types of the base read and rewrite the generated model of the oracle (format version 2): the rewritten
    // text is a fixed point, and every difference from the original is a dropped default, an added empty value or an
    // equal expression printed differently; the text goes below the target directory for the package's own reader
    let original =
        String::from_utf8(fixtures::bytes("golden/sm_one_family_bmhv.json.gz")).expect("utf-8");
    let model = feynkit_model::Model::from_json(&original).expect("format version 2");
    let written = model.to_json().expect("json");
    let again = feynkit_model::Model::from_json(&written).expect("rewritten file");
    assert_eq!(
        again.to_json().expect("json"),
        written,
        "the rewritten text is not a fixed point"
    );
    let before: Value = serde_json::from_str(&original).expect("json");
    let after: Value = serde_json::from_str(&written).expect("json");
    let mut differences = Vec::new();
    diff("", &before, &after, &mut differences);
    let mut kinds: BTreeMap<String, usize> = BTreeMap::new();
    let mut unexplained = Vec::new();
    for (path, a, b) in &differences {
        match explain(path, a, b) {
            Some(kind) => *kinds.entry(kind).or_default() += 1,
            None => unexplained.push(format!("{path}: {a:?} / {b:?}")),
        }
    }
    println!("{} differences: {kinds:?}", differences.len());
    assert!(
        unexplained.is_empty(),
        "{} unexplained differences: {:?}",
        unexplained.len(),
        &unexplained[..unexplained.len().min(5)]
    );
    std::fs::write(output_directory().join("sm_one_family_bmhv.json"), &written).expect("write");
}

/// The kind of an admissible difference between the original and the rewritten file, or `None`.
fn explain(path: &str, a: &Option<Value>, b: &Option<Value>) -> Option<String> {
    let field = path.rsplit('/').next().unwrap_or_default();
    match (a, b) {
        (None, Some(added)) => {
            let empty = match added {
                Value::Null | Value::Bool(false) => true,
                Value::Array(items) => items.is_empty(),
                Value::Object(items) => items.is_empty(),
                _ => false,
            };
            empty.then(|| "empty value added".to_owned())
        }
        (Some(dropped), None) => {
            // defaults of the format-version-2 types
            let default = match field {
                "loop_order" => dropped == 0,
                "role" => dropped == "tree",
                "kind" => dropped == "coupling",
                "renormalization_scheme" => dropped == "MSbar",
                "native" => dropped.is_null(),
                "representations" => dropped.as_object().is_some_and(|o| o.is_empty()),
                _ => false,
            };
            default.then(|| format!("default dropped: {field}"))
        }
        (Some(x), Some(y)) => {
            if let (Some(x), Some(y)) = (number_of(x), number_of(y)) {
                return (x == y).then(|| "equal numbers".to_owned());
            }
            let (Value::String(x), Value::String(y)) = (x, y) else {
                return None;
            };
            let x = oracle_expression(x)?;
            let y = oracle_expression(y)?;
            (x.expand() == y.expand()).then(|| "equal expression".to_owned())
        }
        (None, None) => None,
    }
}

/// The value of a JSON number, or of a string that holds one.
fn number_of(value: &Value) -> Option<f64> {
    match value {
        Value::Number(number) => number.as_f64(),
        Value::String(text) => text.trim().parse().ok(),
        _ => None,
    }
}

fn oracle_expression(text: &str) -> Option<symbolica::atom::Atom> {
    symbolica::atom::Atom::parse(text, "UFO", symbolica::parser::ParseSettings::symbolica()).ok()
}

/// The paths at which two JSON documents differ, with the two values (`None`: absent).
fn diff(path: &str, a: &Value, b: &Value, out: &mut Vec<(String, Option<Value>, Option<Value>)>) {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for key in x
                .keys()
                .chain(y.keys())
                .collect::<std::collections::BTreeSet<_>>()
            {
                let path = format!("{path}/{key}");
                match (x.get(key), y.get(key)) {
                    (Some(u), Some(v)) => diff(&path, u, v, out),
                    (u, v) => out.push((path, u.cloned(), v.cloned())),
                }
            }
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (u, v) in x.iter().zip(y) {
                diff(&format!("{path}/[]"), u, v, out);
            }
        }
        _ if a == b => {}
        _ => out.push((path.to_owned(), Some(a.clone()), Some(b.clone()))),
    }
}

/// A rational number of the fixtures, `"n/d"` or `"n"`.
fn fraction(text: &str) -> (i64, i64) {
    let parse = |x: &str| x.parse::<i64>().expect("integer");
    match text.split_once('/') {
        Some((n, d)) => (parse(n), parse(d)),
        None => (parse(text), 1),
    }
}

/// `a b` of two rationals in lowest terms.
fn times((a, b): (i64, i64), (c, d): (i64, i64)) -> (i64, i64) {
    let (n, d) = (a * c, b * d);
    let (mut x, mut y) = (n.abs(), d.abs());
    while y != 0 {
        (x, y) = (y, x % y);
    }
    (n / x.max(1), d / x.max(1))
}

/// `a + b` of two rationals in lowest terms.
fn plus((a, b): (i64, i64), (c, d): (i64, i64)) -> (i64, i64) {
    times((a * d + c * b, 1), (1, b * d))
}

/// The coefficients of `sign copies Tr(T^a {T^b, T^c})` per combination of the factors of a multiplet, from its
/// representations: per non-abelian factor the fundamental has `Tr(T^a {T^b, T^c}) = d^{abc}/2` (no symmetric invariant
/// for SU(2)) and `Tr(T^a T^b) = delta^{ab}/2`, every other trace of one generator vanishes.
fn hand_coefficient(
    multiplet: &Value,
    factors: &[(String, usize, bool)],
    combination: &[&str],
) -> (i64, i64) {
    let group = |name: &str| {
        factors
            .iter()
            .find(|(factor, _, _)| factor == name)
            .expect("factor")
    };
    let rep = |name: &str| multiplet["reps"][name].as_str().unwrap_or("1");
    let sign = if multiplet["chirality"] == "L" { 1 } else { -1 };
    let mut value = (sign * multiplet["copies"].as_i64().expect("copies"), 1);
    // the dimensions of the representations, and the trace over each non-abelian factor
    for (name, n, abelian) in factors {
        if *abelian {
            continue;
        }
        let power = combination.iter().filter(|factor| *factor == name).count();
        let trace = match (rep(name), power) {
            ("1", 0) => (1, 1),
            ("F", 0) => (*n as i64, 1),
            ("F", 2) => (1, 2), // per pair; the anticommutator is counted below
            ("F", 3) if *n > 2 => (1, 4), // Tr(T^a T^b T^c) symmetrised is d^{abc}/4
            ("1", _) | ("F", _) => (0, 1),
            (other, _) => panic!("representation {other}"),
        };
        value = times(value, trace);
    }
    for factor in combination.iter().filter(|factor| group(factor).2) {
        value = times(value, fraction(rep(factor)));
    }
    times(value, (2, 1)) // Tr(A {B, C}) is twice the symmetrised trace
}

#[test]
fn anomaly_tensor_is_the_hand_computed_one_per_multiplet_and_in_the_sum() {
    // the numbers of the one-family Standard Model by hand (counted by hand): (combination, multiplet)
    let by_hand: BTreeMap<(&str, &str), &str> = BTreeMap::from([
        (("G G G", "Q"), "1"),
        (("G G G", "U"), "-1/2"),
        (("G G G", "D"), "-1/2"),
        (("G G B", "Q"), "1/3"),
        (("G G B", "U"), "-2/3"),
        (("G G B", "D"), "1/3"),
        (("W W B", "Q"), "1/2"),
        (("W W B", "L"), "-1/2"),
        (("B B B", "Q"), "1/18"),
        (("B B B", "U"), "-16/9"),
        (("B B B", "D"), "2/9"),
        (("B B B", "L"), "-1/2"),
        (("B B B", "E"), "2"),
    ]);
    let (mut models, mut anomalous, mut checked, mut nonzero) = (0, 0, 0, 0);
    for name in fixtures::provenance().files.keys() {
        let Some(model) = name
            .strip_prefix("anomaly/")
            .and_then(|name| name.strip_suffix(".json"))
        else {
            continue;
        };
        models += 1;
        let document = fixtures::json(name);
        let field = oracle::Field {
            p: document["prime"].as_u64().expect("prime"),
        };
        let factors: Vec<(String, usize, bool)> = document["adjoint"]
            .as_array()
            .expect("adjoint")
            .iter()
            .map(|factor| {
                let group = factor["group"].as_str().expect("group");
                let n = group
                    .strip_prefix("SU(")
                    .and_then(|x| x.strip_suffix(')'))
                    .map(|n| n.parse().expect("N"));
                (
                    factor["factor"].as_str().expect("factor").to_owned(),
                    n.unwrap_or(1),
                    n.is_none(),
                )
            })
            .collect();
        let entries = |record: &Value| -> BTreeMap<Vec<u64>, u64> {
            record["tensor"]
                .as_array()
                .expect("tensor")
                .iter()
                .map(|entry| {
                    let entry: Vec<u64> = serde_json::from_value(entry.clone()).expect("entry");
                    (entry[..3].to_vec(), entry[3])
                })
                .collect()
        };
        let multiplets = document["multiplets"].as_object().expect("multiplets");
        let mut tensor: BTreeMap<Vec<u64>, u64> = BTreeMap::new();
        let mut sums: BTreeMap<&str, (i64, i64)> = BTreeMap::new();
        for (multiplet, record) in multiplets {
            for (combination, exported) in record["coefficients"].as_object().expect("coefficients")
            {
                let exported = fraction(exported.as_str().expect("coefficient"));
                let names: Vec<&str> = combination.split(' ').collect();
                let hand = hand_coefficient(record, &factors, &names);
                assert_eq!(exported, hand, "{model} {multiplet} {combination}");
                if model == "sm_one_family" || model.starts_with("sm_one_family_without_") {
                    let key = (combination.as_str(), multiplet.as_str());
                    let typed = fraction(by_hand.get(&key).copied().unwrap_or("0"));
                    assert_eq!(exported, typed, "{model} {multiplet} {combination}");
                }
                let sum = sums.entry(combination).or_insert((0, 1));
                *sum = plus(*sum, exported);
                checked += 1;
                nonzero += usize::from(exported.0 != 0);
            }
            for (at, value) in entries(record) {
                let sum = tensor.entry(at).or_insert(0);
                *sum = field.add(*sum, value);
            }
        }
        tensor.retain(|_, value| *value != 0);
        assert_eq!(
            tensor,
            entries(&document["sum"]),
            "{model}: sum of the tensors"
        );
        for (combination, sum) in &sums {
            let exported = document["sum"]["coefficients"][*combination]
                .as_str()
                .expect("sum");
            assert_eq!(fraction(exported), *sum, "{model} {combination}");
        }
        let vanishes = sums.values().all(|(n, _)| *n == 0);
        assert_eq!(document["vanishes"], vanishes, "{model}");
        assert_eq!(tensor.is_empty(), vanishes, "{model}");
        // the single contributions never vanish: the vanishing sum is a cancellation
        assert!(
            multiplets
                .values()
                .any(|record| !entries(record).is_empty()),
            "{model}"
        );
        assert_eq!(vanishes, !model.contains("_without_"), "{model}");
        anomalous += usize::from(!vanishes);
        // the field table carries the same tensor in full
        let fields = format!("fields/{model}.json");
        if fixtures::provenance().files.contains_key(&fields) {
            let fields = fixtures::json(&fields);
            let size = document["size"].as_u64().expect("size");
            let flat = fields["anomaly_tensor"].as_array().expect("tensor");
            assert_eq!(flat.len() as u64, size.pow(3));
            let full: BTreeMap<Vec<u64>, u64> = flat
                .iter()
                .enumerate()
                .filter_map(|(n, value)| {
                    let (n, value) = (n as u64, value.as_u64().expect("value"));
                    (value != 0).then(|| (vec![n / size / size, n / size % size, n % size], value))
                })
                .collect();
            assert_eq!(full, tensor, "{model}");
        }
    }
    println!("{models} models ({anomalous} anomalous), {checked} coefficients, {nonzero} non-zero");
    assert_eq!((models, anomalous), (8, 5));
}

#[test]
fn anomaly_tensors_follow_from_the_exported_generators() {
    // every entry of D^{abc} of every multiplet, from the exported fundamental generators and the charges, by explicit
    // matrix products (the tensors of the fixture come from the package's own routine)
    for (model, samples) in [("sm_one_family", "sm_one_family"), ("sm", "sm")] {
        let document = fixtures::json(&format!("anomaly/{model}.json"));
        let samples = fixtures::json(&format!("samples/{samples}.json.gz"));
        let space = &samples["dimensions"]["4"];
        let field = oracle::Field {
            p: space["prime"].as_u64().expect("prime"),
        };
        assert_eq!(document["prime"], space["prime"]);
        let size = document["size"].as_u64().expect("size") as usize;
        for (name, record) in document["multiplets"].as_object().expect("multiplets") {
            let generators = multiplet_generators(&document, record, &space["groups"], field);
            assert_eq!(generators.len(), size);
            let n = generators[0].len();
            let product = |a: &[Vec<u64>], b: &[Vec<u64>]| -> Vec<Vec<u64>> {
                (0..n)
                    .map(|r| {
                        (0..n)
                            .map(|c| {
                                (0..n).fold(0, |s, k| field.add(s, field.mul(a[r][k], b[k][c])))
                            })
                            .collect()
                    })
                    .collect()
            };
            let sign = if record["chirality"] == "L" {
                1
            } else {
                field.p - 1
            };
            let copies = record["copies"].as_u64().expect("copies");
            let factor = field.mul(sign, copies);
            let mut found: BTreeMap<Vec<u64>, u64> = BTreeMap::new();
            for b in 0..size {
                for c in 0..size {
                    let (bc, cb) = (
                        product(&generators[b], &generators[c]),
                        product(&generators[c], &generators[b]),
                    );
                    for (a, generator) in generators.iter().enumerate() {
                        let mut value = 0;
                        for r in 0..n {
                            for k in 0..n {
                                let sum = field.add(bc[k][r], cb[k][r]);
                                value = field.add(value, field.mul(generator[r][k], sum));
                            }
                        }
                        let value = field.mul(value, factor);
                        if value != 0 {
                            found.insert(vec![a as u64, b as u64, c as u64], value);
                        }
                    }
                }
            }
            let exported: BTreeMap<Vec<u64>, u64> = record["tensor"]
                .as_array()
                .expect("tensor")
                .iter()
                .map(|entry| {
                    let entry: Vec<u64> = serde_json::from_value(entry.clone()).expect("entry");
                    (entry[..3].to_vec(), entry[3])
                })
                .collect();
            assert_eq!(found, exported, "{model} {name}");
            println!("{model} {name}: {} entries", found.len());
        }
    }
}

/// The generators of a multiplet on the product of its representations, over all factors in order.
fn multiplet_generators(
    document: &Value,
    record: &Value,
    groups: &Value,
    field: oracle::Field,
) -> Vec<Vec<Vec<u64>>> {
    // per factor: its generators on its own representation space
    let blocks: Vec<Vec<Vec<Vec<u64>>>> = document["adjoint"]
        .as_array()
        .expect("adjoint")
        .iter()
        .map(|factor| {
            let name = factor["factor"].as_str().expect("factor");
            let dimension = factor["dimension"].as_u64().expect("dimension") as usize;
            let rep = record["reps"][name].as_str().unwrap_or("1");
            if factor["group"] == "U(1)" {
                let charge = if rep == "1" && record["reps"][name].is_null() {
                    0
                } else {
                    field.rational(rep)
                };
                return vec![vec![vec![charge]]];
            }
            if rep == "1" {
                return vec![vec![vec![0]]; dimension];
            }
            assert_eq!(rep, "F");
            let table = oracle::Tensor::from_json(&groups[name]["generators"]);
            let n = table.shape[1];
            (0..dimension)
                .map(|a| {
                    (0..n)
                        .map(|r| table.data[(a * n + r) * n..(a * n + r + 1) * n].to_vec())
                        .collect()
                })
                .collect()
        })
        .collect();
    let dimensions: Vec<usize> = blocks.iter().map(|block| block[0].len()).collect();
    let total: usize = dimensions.iter().product();
    let mut out = Vec::new();
    for (position, block) in blocks.iter().enumerate() {
        let inner: usize = dimensions[position + 1..].iter().product();
        let own = dimensions[position];
        for generator in block {
            let mut matrix = vec![vec![0; total]; total];
            for (r, row) in matrix.iter_mut().enumerate() {
                for (c, value) in row.iter_mut().enumerate() {
                    let same = r % inner == c % inner && r / (inner * own) == c / (inner * own);
                    if same {
                        *value = generator[r / inner % own][c / inner % own];
                    }
                }
            }
            out.push(matrix);
        }
    }
    out
}
