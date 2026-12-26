//! Shared pieces of the flavour tests (`flavour_reduce`, `flavour_numeric`): a FIVE-SPACE test model built from the
//! accepted one-family multiplet model (fixture `multiplet/sm1f_multiplet_exact_rank.json.gz`): ten generation
//! spaces `gen.X`, `gen.Xbar` (X in Q U D L E) of dimension `N_g` in one group `Fl` of kind `flavour`, the slot
//! `gen.X` last on `X` and `src_Xbar`, the Yukawa tensors `y_u`, `y_d`, `y_e` (declared conjugate `y_x_dag`, perm
//! `[1, 0]`, factor 1), every rule with two fermion legs multiplied by `delta[gen.X](unbarred leg, barred leg)` or
//! by THE tensor whose slots are the two legs' spaces (barred first). The scalar Yukawa parameters stay in the
//! couplings: the networks are what is tested. A second concrete model `sm_ng_n3`: the gauge tables, `N_g = 3`,
//! exact random Yukawa tables (`y_x_dag` the conjugate transpose).
#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::group_graphs::{GroupRequest, Scheme, generate_group};
use feynkit_renorm::index_model::Qi;
use feynkit_renorm::networks::build::{GraphNets, NetModel};
use feynkit_renorm::networks::dotonly::class_legs;
use feynkit_renorm::networks::formats::CoordinatesLine;
use feynkit_renorm::networks::project::ClassProjector;
use serde_json::{Value, json};

pub const FIELDS: [&str; 5] = ["Q", "U", "D", "L", "E"];

pub fn accepted() -> Value {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    serde_json::from_str(&text).unwrap()
}

/// The generation field of a format-2 particle and whether it is the conjugate (`~`).
pub fn gen_field(p: &str) -> Option<(String, bool)> {
    let (base, conj) = match p.strip_suffix('~') {
        Some(b) => (b, true),
        None => (p, false),
    };
    if FIELDS.contains(&base) {
        return Some((base.to_owned(), conj));
    }
    let x = base.strip_prefix("src_")?.strip_suffix("bar")?;
    FIELDS.contains(&x).then(|| (x.to_owned(), conj))
}

pub const YUKAWAS: [(&str, &str, &str); 3] = [("y_u", "Q", "U"), ("y_d", "Q", "D"), ("y_e", "L", "E")];

/// The five-space model (module text).
pub fn five_space() -> Value {
    let mut v = accepted();
    let legs: BTreeMap<String, Vec<(usize, String, bool)>> = v["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            let l = r["particles"]
                .as_array()
                .unwrap()
                .iter()
                .enumerate()
                .filter_map(|(i, p)| gen_field(p.as_str().unwrap()).map(|(f, c)| (i + 1, f, c)))
                .collect();
            (r["name"].as_str().unwrap().to_owned(), l)
        })
        .collect();
    let im = &mut v["extensions"]["hepkit_renorm"]["index_model"];
    let mut group_spaces = serde_json::Map::new();
    for x in FIELDS {
        let (a, b) = (format!("gen.{x}"), format!("gen.{x}bar"));
        im["index_spaces"]
            .as_array_mut()
            .unwrap()
            .extend([json!({"name": a, "dim": "N_g", "dual": b}), json!({"name": b, "dim": "N_g", "dual": a})]);
        group_spaces.insert(x.to_owned(), json!(a));
        group_spaces.insert(format!("{x}bar"), json!(b));
    }
    im["groups"].as_array_mut().unwrap().push(json!({"name": "Fl", "kind": "flavour", "spaces": group_spaces}));
    for (y, row, col) in YUKAWAS {
        let dag = format!("{y}_dag");
        im["tensors"].as_array_mut().unwrap().extend([
            json!({"name": y, "slots": [format!("gen.{row}bar"), format!("gen.{col}")], "symmetric": [],
                   "antisymmetric": [], "conjugate": {"tensor": dag, "perm": [1, 0], "factor": "1"}}),
            json!({"name": dag, "slots": [format!("gen.{col}bar"), format!("gen.{row}")], "symmetric": [],
                   "antisymmetric": []}),
        ]);
    }
    for x in FIELDS {
        for p in [x.to_owned(), format!("src_{x}bar")] {
            im["particles"][&p]["slots"].as_array_mut().unwrap().push(json!(format!("gen.{x}")));
        }
    }
    let tensor_for = |barred: &str, unbarred: &str| -> Option<String> {
        if barred == unbarred {
            return None;
        }
        for (y, row, col) in YUKAWAS {
            if barred == row && unbarred == col {
                return Some(y.to_owned());
            }
            if barred == col && unbarred == row {
                return Some(format!("{y}_dag"));
            }
        }
        panic!("no Yukawa tensor on ({barred}bar, {unbarred})")
    };
    let rules = im["rules"].as_object_mut().unwrap();
    for (name, l) in &legs {
        if l.is_empty() {
            continue;
        }
        assert!(l.len() == 2 && l[0].2 != l[1].2, "rule {name}: fermion legs {l:?}");
        let (a, b) = if l[0].2 { (&l[1], &l[0]) } else { (&l[0], &l[1]) }; // a unbarred, b barred
        let t = match tensor_for(&b.1, &a.1) {
            None => format!("delta[gen.{}](leg({}),leg({}))", a.1, a.0, b.0),
            Some(y) => format!("{y}(leg({}),leg({}))", b.0, a.0),
        };
        let entry = rules
            .entry(name.clone())
            .or_insert_with(|| json!({"rank": 1, "rows": [{"label": null, "network": "1"}]}));
        for row in entry["rows"].as_array_mut().unwrap() {
            let n = row["network"].as_str().unwrap().to_owned();
            row["network"] = json!(if n == "1" { t.clone() } else { format!("({n})*{t}") });
        }
    }
    v
}

/// An exact "random" Gaussian-integer entry text.
pub fn entry(seed: &mut u64) -> String {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    let re = (*seed % 11) as i64 - 5;
    let im = ((*seed >> 8) % 11) as i64 - 5;
    Qi::new(re.into(), im.into()).to_text()
}

/// The five-space model with a second concrete model `sm_ng_n3`: the gauge tables of `sm_one_family`, `N_g = 3` and
/// exact random Yukawa tables, `y_x_dag` the conjugate transpose of `y_x`.
pub fn five_space_numeric() -> Value {
    let mut v = five_space();
    let im = &mut v["extensions"]["hepkit_renorm"]["index_model"];
    let mut set = im["values"]["sm_one_family"].clone();
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    for (y, _, _) in YUKAWAS {
        let m: Vec<Vec<String>> = (0..3).map(|_| (0..3).map(|_| entry(&mut seed)).collect()).collect();
        let dag: Vec<Vec<String>> = (0..3)
            .map(|i| (0..3).map(|j| Qi::parse(&m[j][i]).unwrap().conj().to_text()).collect())
            .collect();
        set[y] = json!({"entries": m});
        set[format!("{y}_dag")] = json!({"entries": dag});
    }
    set["dimensions"] = json!({"N_g": 3});
    im["values"]["sm_ng_n3"] = set;
    v
}

/// The five-space model with `sm_ng_n3` ([`five_space_numeric`], unchanged) and a third concrete model `sm_ng_n4`
/// (the every-class numeric check at a SECOND size, so that a factor `N_g / 3` is seen): the gauge tables of
/// `sm_one_family`, `N_g = 4` and exact random 4x4 Yukawa tables from their own seed, `y_x_dag` the conjugate
/// transpose of `y_x`.
pub fn five_space_numeric_n4() -> Value {
    let mut v = five_space_numeric();
    let im = &mut v["extensions"]["hepkit_renorm"]["index_model"];
    let mut set = im["values"]["sm_one_family"].clone();
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    for (y, _, _) in YUKAWAS {
        let m: Vec<Vec<String>> = (0..4).map(|_| (0..4).map(|_| entry(&mut seed)).collect()).collect();
        let dag: Vec<Vec<String>> = (0..4)
            .map(|i| (0..4).map(|j| Qi::parse(&m[j][i]).unwrap().conj().to_text()).collect())
            .collect();
        set[y] = json!({"entries": m});
        set[format!("{y}_dag")] = json!({"entries": dag});
    }
    set["dimensions"] = json!({"N_g": 4});
    im["values"]["sm_ng_n4"] = set;
    v
}

pub fn dots(text: &str, fields: &[&str], order: usize) -> Vec<String> {
    let scheme = Scheme::from_text(text).unwrap();
    let model = Arc::new(Model::from_json(text).unwrap());
    let g = generate_group(&model, &scheme, &GroupRequest::fields(order, fields)).unwrap();
    g.graphs.into_iter().map(|g| g.dot).collect()
}

pub fn build(m: &NetModel, fields: &[&str], order: usize) -> Vec<GraphNets> {
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let class = f.join("_");
    let mut out: Vec<GraphNets> = dots(&m.text, fields, order)
        .iter()
        .map(|d| m.build_graph(&class, &f, d).unwrap())
        .collect();
    out.sort_by(|a, b| a.graph.cmp(&b.graph));
    out
}

/// The coordinates lines of a class, or the projection's refusal name.
pub fn project(m: &NetModel, fields: &[&str], concrete: &str) -> Result<(Vec<GraphNets>, Vec<CoordinatesLine>), String> {
    let graphs = build(m, fields, 1);
    assert!(!graphs.is_empty(), "{fields:?}: no graphs");
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&f, &graphs).unwrap();
    let p = ClassProjector::new(m, &f.join("_"), &legs, concrete).map_err(|e| e.name)?;
    let mut lines = Vec::new();
    for g in &graphs {
        lines.extend(p.coordinates(g).map_err(|e| format!("{} {}", e.name, e.detail))?);
    }
    Ok((graphs, lines))
}

/// The written files of one class rebuilt in memory: its class line (counts of its graphs and decorations, its
/// basis), its networks lines and its coordinates lines.
pub fn written(
    m: &NetModel,
    fields: &[&str],
) -> Result<
    (
        feynkit_renorm::networks::formats::ClassBasisLine,
        Vec<feynkit_renorm::networks::formats::NetworksLine>,
        Vec<CoordinatesLine>,
    ),
    String,
> {
    let (graphs, lines) = project(m, fields, "sm_one_family")?;
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&f, &graphs).unwrap();
    let p = ClassProjector::new(m, &f.join("_"), &legs, "sm_one_family").map_err(|e| e.name)?;
    let nets: Vec<feynkit_renorm::networks::formats::NetworksLine> = graphs
        .iter()
        .flat_map(|g| feynkit_renorm::networks::build::networks_lines(m, g))
        .collect();
    let line = feynkit_renorm::networks::formats::ClassBasisLine {
        class: f.join("_"),
        legs,
        model_fingerprint: String::new(),
        model_file_sha256: String::new(),
        index_model_sha256: m.fingerprint.clone(),
        concrete_model: Some("sm_one_family".into()),
        conventions: json!({}),
        heads: json!({}),
        status: "generated".into(),
        refusal: None,
        counts: feynkit_renorm::networks::formats::ClassCounts {
            graphs: graphs.len() as u64,
            decorations: nets.len() as u64,
            computed_zero_decorations: None,
            computed_zero_graphs: None,
        },
        basis: Some(p.basis.clone()),
        networks_only: false,
    };
    Ok((line, nets, lines))
}

/// The words of a class of the model (every reader takes its form from the model through them).
pub fn words(m: &NetModel, fields: &[&str]) -> Option<feynkit_renorm::networks::flavour::FlavourCtx> {
    let graphs = build(m, fields, 1);
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&f, &graphs).unwrap();
    feynkit_renorm::networks::flavour::FlavourCtx::new(m, &legs, &f.join("_")).unwrap()
}

pub fn flavours(lines: &[CoordinatesLine]) -> BTreeSet<String> {
    lines
        .iter()
        .flat_map(|l| l.coordinates.iter().filter(|c| !c.value.is_zero()).map(|c| c.flavour.clone().unwrap()))
        .collect()
}

pub fn model(v: &Value) -> NetModel {
    NetModel::from_text(&serde_json::to_string(v).unwrap()).unwrap()
}

