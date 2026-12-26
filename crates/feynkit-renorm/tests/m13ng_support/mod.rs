//! Fixtures: `sm_ng` stores whose loop-order-1 entries are real basis elements of the order-1 flavoured basis
//! with the words the planted defects need, the run model `write_loops_upto` writes from them (loop order 1),
//! and `m13_ng` on a model text.
#![allow(dead_code)]

use std::{collections::BTreeSet, io::Read};

use feynkit_renorm::{
    bases::{AllOrderBasis, all_order_basis_on},
    classes::canonical,
    functional::LocalFunctional,
    flavour_split::flavour_split,
    functional::{Density, parameter},
    group_graphs::sha256_hex,
    m13_ng::{Admission, admit},
    mu_ladder::binding::{BindingInput, VERDICT_FORMAT, VerifiedBinding},
    ng_rules::RulesRefusal,
    spec::Model,
    store::{Bookkeeping, OrderStore, Role, StoreEntry, json::Json},
    writer::{
        flavour_rows::{one_family_density, write_loops_upto},
        generations,
        index_rules::{RowForm, finish, layout_options},
        insertion_model,
    },
};
use serde_json::{Value, json};

use crate::ng_fits_support::*;

/// The run's records as a binding (part 1: a FIXTURE gate verdict, `pass`, no class row, admitted through
/// [`VerifiedBinding::admit`] against its own sha256 as the pin; part 2 supplies the run's verdict and its pin).
pub fn fixture_binding(order: u32) -> VerifiedBinding {
    let bytes = serde_json::to_vec(&json!({
        "format": VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {}, "classes": [],
        "plan_sha256": sha256_hex(b"a fixture plan (no run)"),
        "run_id": "a fixture binding (no run)",
    }))
    .unwrap();
    let pin = sha256_hex(&bytes);
    VerifiedBinding::admit(&BindingInput { bytes: &bytes, pin: &pin }, order).expect("the fixture binding")
}

pub fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

pub fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

/// The loop-order-0 `N_g` document (the one-family T2 store's `S0`, `Delta1`, written with `N_g`).
pub fn base(one: &Model) -> Value {
    let store = OrderStore::from_json(one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(one, &store, &layout_options(one, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

/// The order-1 basis of ghost number `g` on one class (fields in any order).
pub fn basis(ng: &Model, g: i32, fields: &[&str]) -> AllOrderBasis {
    let cls = canonical(ng, &class(fields));
    all_order_basis_on(ng, g, 1, Some(std::slice::from_ref(&cls))).unwrap_or_else(|e| panic!("{fields:?}: {e}"))
}

/// Element `name` of `b` times its first coupling monomial with `N_g^power`.
pub fn piece(ng: &Model, b: &AllOrderBasis, name: &str, power: i64) -> LocalFunctional {
    let ctx = context(ng, 1);
    let e = b.elements.iter().find(|e| e.name == name).unwrap_or_else(|| {
        panic!(
            "no element {name}; elements: {:?}",
            b.elements
                .iter()
                .map(|e| format!("{} {}", e.name, e.flavour.as_ref().map_or("-".to_owned(), ToString::to_string)))
                .collect::<Vec<_>>()
        )
    });
    scale(ng, &e.functional, &monomial(&ctx, &e.functional, power))
}

/// A written fixture: the port models, the store the run model is written from (loop-order-1 entries), the tagged
/// path's store M13-ng composes from it (`m13_ng::tagged_store`: with `S0` and `Delta1` of `sm_ng`; for a diagnostic
/// scope), the written document, its new rules.
pub struct Fixture {
    pub one: Model,
    pub ng: Model,
    pub store: OrderStore,
    pub lower: OrderStore,
    pub doc: Value,
    pub rules: Vec<String>,
}

impl Fixture {
    pub fn text(&self) -> String {
        serde_json::to_string_pretty(&self.doc).unwrap()
    }

    /// The lower store's entries that the document writes (for a DIAGNOSTIC scope; the admission derives its own).
    pub fn ops(&self, doc: &Value) -> BTreeSet<String> {
        let file: BTreeSet<String> = doc["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|r| r["operator"].as_str().map(str::to_owned))
            .collect();
        self.lower.entries().iter().map(|e| e.name.clone()).filter(|n| file.contains(n)).collect()
    }

    /// The one-family model written from T2's tree entries and the image of the fixture store's loop-order-1
    /// entries (every factor `N_g -> 1`, every letter its one-family scalar; `tests/ng_rules_check_loop1.rs`): the
    /// reference of `ng-check` at `N_g = 1`.
    pub fn one_family_image(&self) -> Value {
        let t = OrderStore::from_json(&self.one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
        let mut s = OrderStore::for_model(&self.one, 2).unwrap();
        for n in ["S0", "Delta1"] {
            s.add(t.entry(n).unwrap().clone()).unwrap();
        }
        for e in self.store.entries() {
            let split = flavour_split(&self.ng, e.coefficient((0, 0)).density()).unwrap();
            let mut out = Density::zero();
            for (factor, d) in split.pieces() {
                let mut c = symbolica::atom::Atom::num(1);
                for l in factor.letters() {
                    c *= symbolica::atom::Atom::var(parameter(&self.one, &l.name).unwrap());
                }
                let d1 = one_family_density(&self.one, &self.ng, d).unwrap();
                out = &out + &d1.scale(self.one.fields(), &c).unwrap();
            }
            let mut x = StoreEntry::new(&e.name, e.loop_order, e.role, [((0, 0), LocalFunctional::integrate(out).unwrap())], "image")
                .unwrap();
            x.bookkeeping = e.bookkeeping;
            s.add(x).unwrap();
        }
        let o = layout_options(&self.one, "multiplet").unwrap();
        // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
        // 0), declared as a binary's main declares them
        feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
        let w = insertion_model(&self.one, &s, &o).unwrap();
        val(&finish(&self.one, &w.document, w.index.as_ref().unwrap(), RowForm::ExactRank).unwrap().document)
    }

    /// The bytes of the lower store the run model is written from (the fixture store, native format).
    pub fn lower_text(&self) -> String {
        self.store.to_native_json().expect("the fixture store")
    }

    /// M13-ng's ADMISSION of a model text: the text, the fixture store's bytes, the fixture binding of order 2
    /// (nothing else: [`admit`] derives the rest).
    pub fn m13(&self, text: &str) -> Result<Admission, RulesRefusal> {
        admit(text, &self.lower_text(), &fixture_binding(self.store.target()))
    }
}

pub fn write(one: Model, ng: Model, store: OrderStore) -> Fixture {
    let o = layout_options(&one, "multiplet").unwrap();
    let w = write_loops_upto(&one, &ng, &store, &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let lower = feynkit_renorm::m13_ng::tagged_store(&ng, &store).expect("the tagged path's store");
    Fixture {
        one,
        ng,
        store,
        lower,
        doc: w.document,
        rules: w.rules,
    }
}

/// A pick: the class fields and the basis elements with their powers of `N_g`.
type Pick = (&'static [&'static str], &'static [(&'static str, i64)]);

/// The rich `DeltaS1` fixture: real order-1 basis elements on the classes of the planted suite.
/// - `B B`: Tr(y_u y_u^dag) and the fermion-loop `N_g` term `1`;
/// - `G G`: `N_g x 1` and Tr(y_u y_u^dag);
/// - `B Q Qbar`: [y_d y_d^dag], `N_g x [1]`, [1] Tr(y_u y_u^dag);
/// - `G Q Qbar`: [y_u y_u^dag], `N_g x [1]`;
/// - `Q Ubar H`: [y_u^dag y_d y_d^dag], [y_u^dag] Tr(y_u y_u^dag);
/// - `H H Hdag Hdag`: Tr(y_u y_u^dag y_u y_u^dag), `N_g x` Tr(y_u y_u^dag);
/// - `W W H Hdag`: 1, Tr(y_u y_u^dag);
/// - `G G H Hdag`: Tr(y_u y_u^dag) + Tr(y_d y_d^dag);
/// - `G G G G`: two DIFFERENT elements of the word `1`, `N_g^0` and `N_g^1` (C6; the writer's joint reduction of
///   rows of different pivots: `ng_rules_admission_plants.rs::merged_rows_of_different_pivots_are_reduced_jointly`).
pub fn rich() -> Fixture {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let picks: &[Pick] = &[
        (&["B", "B"], &[("B_B_b2", 0), ("B_B_b3", 1)]),
        (&["G", "G"], &[("G_G_b2", 1), ("G_G_b4", 0)]),
        (&["Qbar", "Q", "B"], &[("B_Q_Qbar_b2", 0), ("B_Q_Qbar_b6", 1), ("B_Q_Qbar_b4", 0)]),
        (&["Qbar", "Q", "G"], &[("G_Q_Qbar_b5", 0), ("G_Q_Qbar_b1", 1)]),
        (&["Qbar", "U", "Hdag"], &[("Q_Ubar_H_b5", 0), ("Q_Ubar_H_b1", 0)]),
        (&["H", "H", "Hdag", "Hdag"], &[("H_H_Hdag_Hdag_b1", 0), ("H_H_Hdag_Hdag_b6", 1)]),
        (&["W", "W", "H", "Hdag"], &[("W_W_H_Hdag_b6", 0), ("W_W_H_Hdag_b5", 0)]),
        (&["G", "G", "H", "Hdag"], &[("G_G_H_Hdag_b5", 0), ("G_G_H_Hdag_b7", 0)]),
        (&["G", "G", "G", "G"], &[("G_G_G_G_b3", 0), ("G_G_G_G_b8", 1)]),
    ];
    let mut parts = Vec::new();
    for (cls, names) in picks {
        let b = basis(&ng, 0, cls);
        for (n, k) in *names {
            parts.push(piece(&ng, &b, n, *k));
        }
    }
    let refs: Vec<&LocalFunctional> = parts.iter().collect();
    let f = sum(&refs);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "fixture: rich").unwrap())
        .unwrap();
    write(one, ng, store)
}

/// The tagged-path fixture: `DeltaS1` (B Q Qbar), `E1` (ct_finite, G Q Qbar and Q Ubar H), `hatDelta1` (breaking,
/// ghost number 1) and `bd_DeltaS1` (breaking, bookkeeping A, ghost number 1) entries of real basis elements.
pub fn tagged() -> Fixture {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let bq = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let gq = basis(&ng, 0, &["Qbar", "Q", "G"]);
    let qu = basis(&ng, 0, &["Qbar", "U", "Hdag"]);
    let gh = basis(&ng, 1, &["gh_B", "Qbar", "Q"]);
    let ghw = basis(&ng, 1, &["gh_W", "Qbar", "Q"]);
    let words = |b: &AllOrderBasis| -> Vec<String> {
        b.elements
            .iter()
            .map(|e| format!("{} {}", e.name, e.flavour.as_ref().map_or("-".to_owned(), ToString::to_string)))
            .collect()
    };
    println!("ghost 1, gh_B Q Qbar: {:?}", words(&gh));
    println!("ghost 1, gh_W Q Qbar: {:?}", words(&ghw));
    let pick = |b: &AllOrderBasis, w: &str, k: i64| -> LocalFunctional {
        let e = b
            .elements
            .iter()
            .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == w))
            .unwrap_or_else(|| panic!("no element {w}: {:?}", words(b)));
        piece(&ng, b, &e.name.clone(), k)
    };
    let delta = sum(&[&pick(&bq, "[y_d y_d^dag]_(0,0)", 0), &pick(&bq, "[1]_(0,0)", 1)]);
    let e1 = sum(&[&pick(&gq, "[y_u y_u^dag]_(0,0)", 0), &pick(&qu, "[y_u^dag y_d y_d^dag]_(0,0)", 0)]);
    let hat = sum(&[&pick(&gh, "[y_u y_u^dag]_(0,0)", 0), &pick(&gh, "[1]_(0,0)", 1)]);
    let bd = sum(&[&pick(&ghw, "[y_d y_d^dag]_(0,0)", 0), &pick(&ghw, "[1]_(0,0) Tr(y_u y_u^dag)", 0)]);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), delta)], "fixture: tagged").unwrap())
        .unwrap();
    store
        .add(StoreEntry::new("E1", 1, Role::CtFinite, [((0, 0), e1)], "fixture: tagged").unwrap())
        .unwrap();
    store
        .add(StoreEntry::new("hatDelta1", 1, Role::Breaking, [((0, 0), hat)], "fixture: tagged").unwrap())
        .unwrap();
    let mut b = StoreEntry::new("bd_DeltaS1", 1, Role::Breaking, [((0, 0), bd)], "fixture: tagged").unwrap();
    b.bookkeeping = Bookkeeping::A;
    store.add(b).unwrap();
    write(one, ng, store)
}

/// Every rule of `doc` with the operator `op` and exactly the fields `fields` (sorted particles' fields).
pub fn rules_of(doc: &Value, op: &str, fields: &[&str]) -> Vec<String> {
    let mut want: Vec<String> = fields.iter().map(|f| (*f).to_owned()).collect();
    want.sort();
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["operator"] == op)
        .filter(|r| {
            let mut fs: Vec<String> = r["particles"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let p = p.as_str().unwrap();
                    doc.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{}", p.replace('~', "~0")))
                        .and_then(|x| x["field"].as_str())
                        .unwrap_or(p)
                        .to_owned()
                })
                .collect();
            fs.sort();
            fs == want
        })
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .collect()
}

/// The index-model rows of a rule (`network` texts).
pub fn rows(doc: &Value, rule: &str) -> Vec<String> {
    doc.pointer(&format!("/extensions/hepkit_renorm/index_model/rules/{rule}/rows"))
        .and_then(Value::as_array)
        .map(|a| a.iter().map(|r| r["network"].as_str().unwrap_or_default().to_owned()).collect())
        .unwrap_or_default()
}

/// Replace the network of row `row` of a rule.
pub fn set_row(doc: &mut Value, rule: &str, row: usize, network: &str) {
    let r = doc
        .pointer_mut(&format!("/extensions/hepkit_renorm/index_model/rules/{rule}/rows/{row}/network"))
        .unwrap_or_else(|| panic!("rule {rule} row {row}"));
    *r = Value::String(network.to_owned());
}

/// The coupling cells of a rule's colour row `row` (all rows: `None`).
pub fn cells(doc: &Value, rule: &str, row: Option<usize>) -> Vec<String> {
    let r = doc["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule).unwrap();
    r["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
        .filter(|(i, _)| row.is_none_or(|k| k == *i))
        .flat_map(|(_, x)| x.as_array().unwrap().iter().filter_map(|c| c.as_str().map(str::to_owned)).collect::<Vec<_>>())
        .collect()
}

/// The coupling `name`.
pub fn coupling<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["name"] == name)
        .unwrap_or_else(|| panic!("coupling {name}"))
}

/// Map the expression (`f(None, ..)`) and the Laurent terms (`f(Some(power), ..)`) of the couplings of a rule's
/// row (all: `None`), each cloned under a fresh name first (a plant local to the rule).
pub fn map_couplings(doc: &mut Value, rule: &str, row: Option<usize>, tag: &str, f: &dyn Fn(Option<&str>, &str) -> String) {
    let idx = doc["vertex_rules"].as_array().unwrap().iter().position(|r| r["name"] == rule).unwrap();
    let mut grid = doc["vertex_rules"][idx]["couplings"].clone();
    let mut new = Vec::new();
    for (i, x) in grid.as_array_mut().unwrap().iter_mut().enumerate() {
        if row.is_some_and(|k| k != i) {
            continue;
        }
        for (j, cell) in x.as_array_mut().unwrap().iter_mut().enumerate() {
            let Some(cn) = cell.as_str().map(str::to_owned) else { continue };
            let mut c = coupling(doc, &cn).clone();
            let name = format!("{cn}_{tag}_{i}_{j}");
            c["name"] = Value::String(name.clone());
            c["expression"] = Value::String(f(None, c["expression"].as_str().unwrap()));
            if let Some(t) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
                for (k, v) in t.iter_mut() {
                    *v = Value::String(f(Some(k), v.as_str().unwrap()));
                }
            }
            *cell = Value::String(name);
            new.push(c);
        }
    }
    doc["couplings"].as_array_mut().unwrap().extend(new);
    doc["vertex_rules"][idx]["couplings"] = grid;
}

pub fn delete_rule(doc: &mut Value, rule: &str) {
    doc["vertex_rules"].as_array_mut().unwrap().retain(|r| r["name"] != rule);
    if let Some(rules) = doc
        .pointer_mut("/extensions/hepkit_renorm/index_model/rules")
        .and_then(Value::as_object_mut)
    {
        rules.remove(rule);
    }
    for op in doc["operators"].as_array_mut().into_iter().flatten() {
        if let Some(l) = op["vertex_rules"].as_array_mut() {
            l.retain(|r| r != rule);
        }
    }
}

/// On the rows of `rule` holding `Tr(y_u y_u^dag)` (`A`) and `Tr(y_d y_d^dag)` (`B`), in the first Lorentz column where
/// both have a cell, `c` the `A` row's cell: `A` row `+ c`, `B` row `- (1089/1225) c` (expression and every Laurent
/// term), so the amplitude changes by `(c/1225) (1225 Tr(A) - 1089 Tr(B))`: zero on the one-family table (`y_u = 3/7`,
/// `y_d = -5/11`: both terms 225), not zero as a function of the Yukawa matrices.
pub fn d6_kernel(d: &mut Value, rule: &str) {
    let rs = rows(d, rule);
    let a = rs.iter().position(|x| x.contains("y_u(") && !x.contains("y_d(")).expect("a Tr(y_u y_u^dag) row");
    let b = rs.iter().position(|x| x.contains("y_d(") && !x.contains("y_u(")).expect("a Tr(y_d y_d^dag) row");
    let r = d["vertex_rules"].as_array().unwrap().iter().find(|x| x["name"] == rule).unwrap();
    let grid = r["couplings"].as_array().unwrap().clone();
    let col = (0..grid[a].as_array().unwrap().len())
        .find(|c| grid[a][*c].is_string() && grid[b][*c].is_string() && grid[a][*c] != grid[b][*c])
        .expect("a Lorentz column with cells in both rows");
    let (ca, cb) = (grid[a][col].as_str().unwrap().to_owned(), grid[b][col].as_str().unwrap().to_owned());
    let source = coupling(d, &ca).clone();
    for (id, factor) in [(&ca, "1"), (&cb, "-(1089/1225)")] {
        let shift = |current: &Value, original: &Value| {
            json!(format!("({})+({factor})*({})", current.as_str().unwrap(), original.as_str().unwrap()))
        };
        let c = coupling(d, id);
        c["expression"] = shift(&c["expression"], &source["expression"]);
        if let Some(terms) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
            for (k, v) in terms {
                *v = shift(v, &source["laurent"]["terms"][k]);
            }
        }
    }
}
