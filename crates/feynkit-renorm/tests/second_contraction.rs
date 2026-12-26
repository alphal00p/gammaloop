//! Tests of the second, independent contraction, on the fixtures in `tests/data/second_contraction/`:
//! `mj_subset.json` (the MJ rules the fixture rules pair with, copied from MJ), `multiplet_fixture.json` (a few
//! multiplet rules written for these tests), hand-written DOTs and synthetic class records whose coordinates are
//! derived by hand.

#![allow(clippy::type_complexity)]

use std::collections::BTreeMap;
use std::path::PathBuf;

use feynkit_renorm::second_contraction::{
    atoms::AtomPool,
    check_mj_colour,
    colour::{FReading, MjReading, TReading},
    compare::{compare_class, read_class_line, read_lines},
    contract::{bind, contract, decorations},
    coverage,
    dot::DotGraph,
    invariance::{check_invariance, decode},
    join::{LegJoin, leg_join},
    num::K,
    tables::{Group, TablePlant, Tables, check_algebra},
    vertex::{MjIndex, ModelData, VertexOptions, VertexTensors, vertex_tensors},
};
use serde_json::Value;

fn data(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/second_contraction")
        .join(rel)
}

fn text(rel: &str) -> String {
    std::fs::read_to_string(data(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"))
}

fn mj_text() -> String {
    text("mj_subset.json")
}

fn mm() -> ModelData {
    ModelData::read(&text("multiplet_fixture.json"), false).expect("multiplet fixture")
}

fn tensors_with(
    mj: &ModelData,
    mm: &ModelData,
    reading: MjReading,
) -> (BTreeMap<String, VertexTensors>, Vec<String>) {
    let tables = Tables::new(TablePlant::None).unwrap();
    let index = MjIndex::new(mj).unwrap();
    let mut pool = AtomPool::default();
    let mut out = BTreeMap::new();
    let mut refusals = Vec::new();
    for r in mm.rules.keys() {
        match vertex_tensors(
            mm,
            r,
            mj,
            &index,
            &tables,
            &mut pool,
            VertexOptions { reading },
        ) {
            Ok(t) => {
                if let Err(why) = t.check_invariance(&tables).unwrap() {
                    refusals.push(why);
                }
                out.insert(r.clone(), t);
            }
            Err(e) => refusals.push(format!("{r}: {e}")),
        }
    }
    (out, refusals)
}

fn tensors() -> BTreeMap<String, VertexTensors> {
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let (t, refusals) = tensors_with(&mj, &mm(), MjReading::default());
    assert!(refusals.is_empty(), "{refusals:#?}");
    t
}

fn dot(rel: &str) -> DotGraph {
    DotGraph::parse(&text(rel), rel).unwrap()
}

fn k(p: i128, q: i128) -> K {
    K::frac(p, q).unwrap()
}

// --------------------------------------------------------------------------------------- the group tables

#[test]
fn tables_close_exactly_with_the_textbook_invariants() {
    let t = Tables::new(TablePlant::None).unwrap();
    let r2 = check_algebra(&t.su2).unwrap();
    let r3 = check_algebra(&t.su3).unwrap();
    assert_eq!(r2.failure, None);
    assert_eq!(r3.failure, None);
    assert_eq!(r2.casimir_f, Some(k(3, 4)));
    assert_eq!(r3.casimir_f, Some(k(4, 3)));
    assert_eq!(r2.casimir_a, Some(K::int(2)));
    assert_eq!(r3.casimir_a, Some(K::int(3)));
    // d^acd d^bcd = (N^2 - 4)/N delta^ab = 5/3 delta^ab; summed over a = b: 8 * 5/3 = 40/3
    assert_eq!(r3.dd, Some((k(5, 3), k(40, 3))));
    // F, Fbar and A of both groups: 3*3*(4+4+9) + 8*8*(9+9+64) entries
    assert_eq!(r2.commutator_entries, 9 * (4 + 4 + 9));
    assert_eq!(r3.commutator_entries, 64 * (9 + 9 + 64));
}

#[test]
fn control_lambda_for_half_lambda_fails_the_trace() {
    let t = Tables::new(TablePlant::LambdaForHalfLambda).unwrap();
    let f = check_algebra(&t.su3).unwrap().failure.expect("must fail");
    assert!(f.contains("[T^") || f.contains("Tr T"), "{f}");
    // and the trace alone fails: Tr(lambda^a lambda^b) = 2 delta^ab
    let mut tr_fails = false;
    for a in 0..8 {
        let m = feynkit_renorm::second_contraction::num::mat_mul(&t.su3.fund[a], &t.su3.fund[a])
            .unwrap();
        let tr = feynkit_renorm::second_contraction::num::mat_trace(&m).unwrap();
        tr_fails |= tr != k(1, 2);
    }
    assert!(tr_fails);
}

#[test]
fn control_flipped_structure_constants_fail_the_commutator() {
    let t = Tables::new(TablePlant::FlipF).unwrap();
    let f = check_algebra(&t.su3).unwrap().failure.expect("must fail");
    assert!(f.contains("[T^"), "{f}");
}

#[test]
fn every_colour_structure_of_the_mj_subset_is_invariant() {
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let t = Tables::new(TablePlant::None).unwrap();
    let (structures, relations, failures) = check_mj_colour(&mj, &t, MjReading::default()).unwrap();
    assert!(failures.is_empty(), "{failures:#?}");
    assert!(structures >= 17 && relations > 0);
}

#[test]
fn control_transposed_t_breaks_the_quark_gluon_rules() {
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let t = Tables::new(TablePlant::None).unwrap();
    let (_, _, failures) = check_mj_colour(
        &mj,
        &t,
        MjReading {
            t: TReading::Transposed,
            ..MjReading::default()
        },
    )
    .unwrap();
    for r in ["S0_G_U_Ubar", "S0_G_Q1_Q1bar", "S0_G_Q2_Q2bar"] {
        assert!(
            failures
                .iter()
                .any(|f| f.contains(&format!("MJ rule {r} "))),
            "{r} not caught: {failures:#?}"
        );
    }
    // the colour-only rules (f, f f) stay invariant
    assert!(
        !failures.iter().any(|f| f.contains("S0_G_G_G ")),
        "{failures:#?}"
    );
}

// ------------------------------------------------------------------------------------------- the vertices

fn entry(t: &VertexTensors, row: usize, comps: &[(usize, usize)]) -> K {
    let dims: Vec<usize> = t.legs.iter().map(|l| l.dim()).collect();
    let mut flat = 0;
    for (kk, (s, c)) in comps.iter().enumerate() {
        flat = flat * dims[kk] + t.legs[kk].join(*s, *c);
    }
    t.dense[row][flat]
}

#[test]
fn fixture_rules_decompose_exactly_with_the_expected_tensors() {
    let ts = tensors();
    let tab = Tables::new(TablePlant::None).unwrap();
    // S0_W_W_W: eps^abc
    let w3 = &ts["S0_W_W_W"];
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                let e = K::int(i128::from(feynkit_renorm::rigid_su2::epsilon(a, b, c)));
                assert_eq!(
                    entry(w3, 0, &[(a, 0), (b, 0), (c, 0)]),
                    e,
                    "W W W at {a}{b}{c}"
                );
            }
        }
    }
    // S0_G_G_G: f^abc (MJ: g_s f(1,3,2) read as -g_s f^{a1 a3 a2} = g_s f^abc; the fixture coupling +g_s as for W W W)
    let g3 = &ts["S0_G_G_G"];
    for a in 0..8 {
        for b in 0..8 {
            for c in 0..8 {
                assert_eq!(entry(g3, 0, &[(0, a), (0, b), (0, c)]), tab.su3.f[a][b][c]);
            }
        }
    }
    // S0_W_Q_Q~ (legs W, Q, Q~): (T^a)_{row = Q~, column = Q} delta_colour
    let wqq = &ts["S0_W_Q_Q~"];
    for a in 0..3 {
        for col in 0..2 {
            for row in 0..2 {
                for c1 in 0..3 {
                    for c2 in 0..3 {
                        let want = if c1 == c2 {
                            tab.su2.fund[a][row][col]
                        } else {
                            K::ZERO
                        };
                        assert_eq!(entry(wqq, 0, &[(a, 0), (col, c1), (row, c2)]), want);
                    }
                }
            }
        }
    }
    // S0_Q_U~_H: eps_{jk} (j on Q, k on H), eps_12 = +1, delta in colour
    let y = &ts["S0_Q_U~_H"];
    assert_eq!(entry(y, 0, &[(0, 1), (0, 1), (1, 0)]), K::int(1));
    assert_eq!(entry(y, 0, &[(1, 1), (0, 1), (0, 0)]), K::int(-1));
    assert_eq!(entry(y, 0, &[(0, 1), (0, 1), (0, 0)]), K::ZERO);
    assert_eq!(entry(y, 0, &[(0, 1), (0, 2), (1, 0)]), K::ZERO);
    // S0_W_W_W_W: the rows
    let w4 = &ts["S0_W_W_W_W"];
    assert_eq!(w4.labels, vec![Some(101), Some(102)]);
    let d = |x: usize, y: usize| i128::from(x == y);
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                for e in 0..3 {
                    let n101 = 2 * d(a, b) * d(c, e) - d(a, c) * d(b, e) - d(a, e) * d(b, c);
                    let n102 = 2 * d(a, c) * d(b, e) - d(a, b) * d(c, e) - d(a, e) * d(b, c);
                    let t = [(a, 0), (b, 0), (c, 0), (e, 0)];
                    assert_eq!(entry(w4, 0, &t), K::int(n101), "row 101 at {a}{b}{c}{e}");
                    assert_eq!(entry(w4, 1, &t), K::int(n102), "row 102 at {a}{b}{c}{e}");
                }
            }
        }
    }
    // coverage: every MJ rule of the subset used by exactly one fixture rule
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let cov = coverage(&MjIndex::new(&mj).unwrap(), &ts);
    assert_eq!(cov["mj_rules_used"], Value::from(23), "{cov:#}");
    assert_eq!(cov["mj_rules_used_twice"], Value::Array(vec![]), "{cov:#}");
    assert_eq!(
        cov["multiplet_rules_without_mj_rule"],
        Value::Array(vec![]),
        "{cov:#}"
    );
}

#[test]
fn control_planted_yukawa_sign_is_found_and_named() {
    let mut doc: Value = serde_json::from_str(&mj_text()).unwrap();
    for r in doc["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "S0_Q2_Ubar_H1" {
            r["couplings"] = serde_json::json!([["GC_37"]]);
        }
    }
    let mj = ModelData::read(&doc.to_string(), true).unwrap();
    let (_, refusals) = tensors_with(&mj, &mm(), MjReading::default());
    assert_eq!(refusals.len(), 1, "{refusals:#?}");
    assert!(
        refusals[0].contains("S0_Q_U~_H") && refusals[0].contains("S0_Q2_Ubar_H1"),
        "{refusals:#?}"
    );
}

#[test]
fn control_removed_four_w_rule_is_found() {
    let mut doc: Value = serde_json::from_str(&mj_text()).unwrap();
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .retain(|r| r["name"] != "S0_W1_W1_W2_W2");
    let mj = ModelData::read(&doc.to_string(), true).unwrap();
    let (ts, refusals) = tensors_with(&mj, &mm(), MjReading::default());
    assert!(
        refusals
            .iter()
            .any(|r| r.contains("S0_W_W_W_W") && r.contains("not invariant")),
        "{refusals:#?}"
    );
    assert!(
        ts["S0_W_W_W_W"]
            .empty_su2_tuples
            .contains(&vec![1, 1, 2, 2])
    );
}

#[test]
fn a_rule_zero_on_both_sides_is_a_structural_zero() {
    // bd_deltaS1_gh_W_H_Hbar_2 (the writer's model) and its six component rules carry
    // P1.P2 - P1.P3 + P2.P2 - P3.P3, which momentum conservation removes
    let ts = tensors();
    let t = &ts["bd_deltaS1_gh_W_H_Hbar_2"];
    assert_eq!(
        t.structural_zero_su2_tuples.len(),
        6,
        "{:?}",
        t.structural_zero_su2_tuples
    );
    assert!(t.dense.iter().flatten().all(K::is_zero));
}

#[test]
fn control_a_zero_rule_against_a_non_zero_component_rule_is_refused() {
    let mut doc: Value = serde_json::from_str(&mj_text()).unwrap();
    doc["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::json!({
        "name": "L_planted", "spins": [-1, 1, 1], "structure": "P(dummy(1),1)*P(dummy(1),2)"}));
    for r in doc["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "bd_deltaS1_gh_W3_H1_H1bar_2" {
            r["lorentz_structures"] = serde_json::json!(["L_planted"]);
        }
    }
    let mj = ModelData::read(&doc.to_string(), true).unwrap();
    let (_, refusals) = tensors_with(&mj, &mm(), MjReading::default());
    assert!(
        refusals
            .iter()
            .any(|r| r.contains("bd_deltaS1_gh_W_H_Hbar_2") && r.contains("dependent")),
        "{refusals:#?}"
    );
}

// ---------------------------------------------------------------------------------------- the contraction

fn contract_one(rel: &str, ts: &BTreeMap<String, VertexTensors>) -> Vec<(Vec<(i64, i64)>, Vec<K>)> {
    let g = dot(rel);
    let b = bind(&g, &mm(), ts).unwrap();
    decorations(&b, ts)
        .into_iter()
        .map(|(d, mono)| (mono, contract(&b, ts, &d).unwrap().dense))
        .collect()
}

/// `x * delta^ab` over two adjoint legs of dimension `n`.
fn delta_times(n: usize, x: K) -> Vec<K> {
    (0..n * n)
        .map(|f| if f / n == f % n { x } else { K::ZERO })
        .collect()
}

fn hand_values_hold(tab: &Tables, ts: &BTreeMap<String, VertexTensors>) -> Vec<String> {
    let mut bad = Vec::new();
    let ca = |g: &feynkit_renorm::second_contraction::tables::GroupTable| {
        check_algebra(g).unwrap().casimir_a.unwrap()
    };
    let tf = |g: &feynkit_renorm::second_contraction::tables::GroupTable| {
        let m = feynkit_renorm::second_contraction::num::mat_mul(&g.fund[0], &g.fund[0]).unwrap();
        feynkit_renorm::second_contraction::num::mat_trace(&m).unwrap()
    };
    let mut check = |name: &str, got: &[K], want: &[K]| {
        if got != want {
            bad.push(name.to_owned());
        }
    };
    check(
        "W W gauge loop = C_A delta",
        &contract_one("dots/W_W/gauge_loop.dot", ts)[0].1,
        &delta_times(3, ca(&tab.su2)),
    );
    check(
        "G G gauge loop = C_A delta",
        &contract_one("dots/hand/GG_gauge_loop.dot", ts)[0].1,
        &delta_times(8, ca(&tab.su3)),
    );
    check(
        "G G quark loop = T_F delta",
        &contract_one("dots/hand/GG_quark_loop.dot", ts)[0].1,
        &delta_times(8, tf(&tab.su3)),
    );
    // the W loop of a colour-triplet doublet: N_c T_F delta
    check(
        "W W quark loop = 3 T_F delta",
        &contract_one("dots/W_W/quark_loop.dot", ts)[0].1,
        &delta_times(3, tf(&tab.su2).mul(&K::int(3)).unwrap()),
    );
    // triangle v0 (a,x,y) v1 (b,z,x) v2 (c,y,z): -(C_A/2) f^abc (derived in the report)
    for (rel, g) in [
        ("dots/hand/GGG_triangle.dot", &tab.su3),
        ("dots/hand/WWW_triangle.dot", &tab.su2),
    ] {
        let n = g.group.adjoint_dim();
        let half = ca(g).mul(&k(-1, 2)).unwrap();
        let want: Vec<K> = (0..n * n * n)
            .map(|f| {
                let t = decode(f, &[n, n, n]);
                g.f[t[0]][t[1]][t[2]].mul(&half).unwrap()
            })
            .collect();
        check(rel, &contract_one(rel, ts)[0].1, &want);
    }
    bad
}

#[test]
fn hand_values_of_the_brute_force_contraction() {
    let ts = tensors();
    let tab = Tables::new(TablePlant::None).unwrap();
    let bad = hand_values_hold(&tab, &ts);
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn control_sigma_for_half_sigma_fails_the_hand_values() {
    let ts = tensors();
    let planted = Tables::new(TablePlant::SigmaForHalfSigma).unwrap();
    let bad = hand_values_hold(&planted, &ts);
    assert!(bad.iter().any(|b| b.starts_with("W W")), "{bad:#?}");
}

#[test]
fn every_decoration_tensor_is_rigidly_invariant() {
    let ts = tensors();
    let tab = Tables::new(TablePlant::None).unwrap();
    for rel in [
        "dots/W_W/gauge_loop.dot",
        "dots/W_W/quark_loop.dot",
        "dots/W_W/quartic_tadpole.dot",
        "dots/hand/GG_gauge_loop.dot",
        "dots/hand/GG_quark_loop.dot",
        "dots/hand/GGG_triangle.dot",
        "dots/hand/WWW_triangle.dot",
        "dots/hand/WWWW_three_quartic.dot",
        "dots/hand/GGGG_three_quartic.dot",
        "dots/Q_Ubar_H/tree.dot",
        "dots/Q_Ubar_H/gluon.dot",
    ] {
        let g = dot(rel);
        let b = bind(&g, &mm(), &ts).unwrap();
        let legs: Vec<_> = b.externals.iter().map(|x| x.2).collect();
        for (d, mono) in decorations(&b, &ts) {
            let c = contract(&b, &ts, &d).unwrap();
            let r = check_invariance(&tab, &legs, &c.dense, &[Group::Su2, Group::Su3]).unwrap();
            assert!(r.is_ok(), "{rel} {mono:?}: {}", r.unwrap_err().text());
            assert!(c.dense.iter().any(|x| !x.is_zero()), "{rel} {mono:?}: zero");
        }
    }
}

#[test]
fn three_quartic_graph_distinguishes_the_rows_of_v_and_w() {
    let ts = tensors();
    for rel in [
        "dots/hand/WWWW_three_quartic.dot",
        "dots/hand/GGGG_three_quartic.dot",
    ] {
        let all: BTreeMap<Vec<(i64, i64)>, Vec<K>> = contract_one(rel, &ts).into_iter().collect();
        assert_eq!(all.len(), 8, "{rel}");
        let mut differing = 0;
        for (mono, val) in &all {
            // exchange the rows of v (vertex 0) and w (vertex 1)
            let row = |v: i64| mono.iter().find(|(_, x)| *x == v).unwrap().0;
            let (rv, rw) = (row(0), row(1));
            if rv == rw {
                continue;
            }
            let mut swapped: Vec<(i64, i64)> = mono
                .iter()
                .map(|(l, v)| {
                    (
                        if *v == 0 {
                            rw
                        } else if *v == 1 {
                            rv
                        } else {
                            *l
                        },
                        *v,
                    )
                })
                .collect();
            swapped.sort();
            assert_ne!(val, &all[&swapped], "{rel}: {mono:?} equals its v/w swap");
            differing += 1;
        }
        assert_eq!(differing, 4, "{rel}");
    }
}

#[test]
fn control_source_slot_on_a_leg_of_another_particle_is_refused() {
    let ts = tensors();
    let t = text("dots/Q_Ubar_H/gluon.dot").replace(
        "v1 -> v0 [id=3, particle=\"Q\", directed=true, source_slot=2, target_slot=0,",
        "v1 -> v0 [id=3, particle=\"Q\", directed=true, source_slot=2, target_slot=2,",
    );
    let g = DotGraph::parse(&t, "copy").unwrap();
    let err = bind(&g, &mm(), &ts).unwrap_err().to_string();
    assert!(
        err.contains("edge 3") && err.contains("leg of H") && err.contains("S0_Q_U~_H"),
        "{err}"
    );
}

#[test]
fn control_two_identical_legs_exchanged_change_the_three_quartic_tensor() {
    let ts = tensors();
    for rel in [
        "dots/hand/WWWW_three_quartic.dot",
        "dots/hand/GGGG_three_quartic.dot",
    ] {
        let orig = contract_one(rel, &ts);
        // exchange leg 1 (external b) and leg 2 (internal x) of vertex 0
        let t = text(rel)
            .replace(
                "ext1 -> v0 [id=1, particle=\"W\", directed=false, source_slot=1, target_slot=1,",
                "ext1 -> v0 [id=1, particle=\"W\", directed=false, source_slot=2, target_slot=2,",
            )
            .replace(
                "ext1 -> v0 [id=1, particle=\"G\", directed=false, source_slot=1, target_slot=1,",
                "ext1 -> v0 [id=1, particle=\"G\", directed=false, source_slot=2, target_slot=2,",
            )
            .replace("v0 -> v1 [id=4,", "v0 -> v1 [id=4, X=1,")
            .replace(
                "X=1, particle=\"W\", directed=false, source_slot=2,",
                "particle=\"W\", directed=false, source_slot=1,",
            )
            .replace(
                "X=1, particle=\"G\", directed=false, source_slot=2,",
                "particle=\"G\", directed=false, source_slot=1,",
            );
        let g = DotGraph::parse(&t, "copy").unwrap();
        let b = bind(&g, &mm(), &ts).unwrap();
        let swapped: Vec<_> = decorations(&b, &ts)
            .into_iter()
            .map(|(d, m)| (m, contract(&b, &ts, &d).unwrap().dense))
            .collect();
        assert_ne!(
            orig, swapped,
            "{rel}: exchanging two identical legs of v changed nothing"
        );
    }
}

// ------------------------------------------------------------------------------------- the comparison (frozen formats)

/// The files of production for one class, possibly edited (controls).
struct Prod {
    bases: String,
    networks: String,
    coordinates: String,
}

fn prod(class: &str) -> Prod {
    Prod {
        bases: text("production/class_bases.jsonl"),
        networks: text(&format!("production/{class}/networks.jsonl")),
        coordinates: text(&format!("production/{class}/coordinates.jsonl")),
    }
}

fn compare(class: &str, p: &Prod) -> feynkit_renorm::second_contraction::compare::ClassVerdict {
    let ts = tensors();
    let mm = mm();
    let tab = Tables::new(TablePlant::None).unwrap();
    let line = read_class_line(&p.bases, class, &mm).unwrap();
    let net = read_lines(&p.networks, "gamma5.multiplet.networks/1", class).unwrap();
    let co = read_lines(&p.coordinates, "gamma5.multiplet.coordinates/1", class).unwrap();
    let mut dots: Vec<DotGraph> = std::fs::read_dir(data(&format!("dots/{class}")))
        .unwrap()
        .map(|e| {
            let p = e.unwrap().path();
            DotGraph::parse(
                &std::fs::read_to_string(&p).unwrap(),
                &p.display().to_string(),
            )
            .unwrap()
        })
        .collect();
    dots.sort_by(|a, b| a.name.cmp(&b.name));
    compare_class(&line, &net, &co, &dots, &mm, &ts, &tab).unwrap()
}

#[test]
fn frozen_format_fixtures_agree() {
    for (class, pairs, joins) in [("W_W", 4, 8), ("Q_Ubar_H", 2, 6)] {
        let v = compare(class, &prod(class));
        assert!(v.passed(), "{class}: {:#?}", v.failures);
        assert_eq!((v.pairs, v.joins_compared), (pairs, joins), "{class}");
    }
}

#[test]
fn control_flipped_epsf_in_the_written_basis_fails_and_names_j() {
    let mut p = prod("Q_Ubar_H");
    p.bases = p.bases.replace(
        r#"{"head":"epsf","group":"W","args":[{"leg":1,"slot":1},{"leg":3,"slot":0}]}"#,
        r#"{"head":"epsf","group":"W","args":[{"leg":3,"slot":0},{"leg":1,"slot":1}]}"#,
    );
    let v = compare("Q_Ubar_H", &p);
    assert_eq!(v.failures.len(), 2, "{:#?}", v.failures);
    assert!(
        v.failures
            .iter()
            .all(|f| f.contains("class Q_Ubar_H") && f.contains("lies along j=0")),
        "{:#?}",
        v.failures
    );
}

#[test]
fn control_removed_lines_are_missing_pairs() {
    let mut p = prod("W_W");
    p.networks = p
        .networks
        .lines()
        .filter(|l| !l.contains(r#""labels":[[102,0]]"#))
        .map(|l| format!("{l}\n"))
        .collect();
    let v = compare("W_W", &p);
    assert!(
        v.failures
            .iter()
            .any(|f| f.contains("W_W-fixture-quartic-tadpole")
                && f.contains("[(102, 0)]")
                && f.contains("missing from networks.jsonl")),
        "{:#?}",
        v.failures
    );
    let mut p = prod("W_W");
    p.coordinates = p
        .coordinates
        .lines()
        .filter(|l| !l.contains("gauge-loop"))
        .map(|l| format!("{l}\n"))
        .collect();
    let v = compare("W_W", &p);
    assert!(
        v.failures
            .iter()
            .any(|f| f.contains("W_W-fixture-gauge-loop")
                && f.contains("missing from coordinates.jsonl")),
        "{:#?}",
        v.failures
    );
}

#[test]
fn control_a_written_leg_join_that_differs_is_a_failure() {
    // production writing the identity join (class leg k = external index k-1) on the Q U~ H graphs
    let mut p = prod("Q_Ubar_H");
    p.networks = p.networks.replace(
        r#""particle":"U~","state":"outgoing","external_index":2"#,
        r#""particle":"U~","state":"outgoing","external_index":1"#,
    );
    let v = compare("Q_Ubar_H", &p);
    assert!(
        v.failures.iter().any(|f| f.contains("LEG JOIN")
            && f.contains("class leg 2: external_index derived 2, written 1")),
        "{:#?}",
        v.failures
    );
}

#[test]
fn control_a_written_gram_that_differs_is_a_failure() {
    let mut p = prod("W_W");
    p.bases = p
        .bases
        .replace(r#""gram":[["3/4"]]"#, r#""gram":[["3/2"]]"#);
    let v = compare("W_W", &p);
    assert!(
        v.failures
            .iter()
            .any(|f| f.contains("Gram entry (0,0)") && f.contains("3/4")),
        "{:#?}",
        v.failures
    );
}

#[test]
fn control_heads_with_t_in_another_slot_order_is_refused() {
    // The format fixes T as (A, Fbar, F): T[W] declared (A, F, Fbar) is refused by name, even with the written
    // arguments in that order
    let mut p = prod("W_W");
    p.bases = p
        .bases
        .replace(
            r#""slots":["W.A","W.Fbar","W.F"]"#,
            r#""slots":["W.A","W.F","W.Fbar"]"#,
        )
        .replace(
            r#"{"head":"T","group":"W","args":[{"leg":1,"slot":0},{"sum":1},{"sum":2}]}"#,
            r#"{"head":"T","group":"W","args":[{"leg":1,"slot":0},{"sum":2},{"sum":1}]}"#,
        )
        .replace(
            r#"{"head":"T","group":"W","args":[{"leg":2,"slot":0},{"sum":2},{"sum":1}]}"#,
            r#"{"head":"T","group":"W","args":[{"leg":2,"slot":0},{"sum":1},{"sum":2}]}"#,
        );
    assert!(p.bases.contains(r#""slots":["W.A","W.F","W.Fbar"]"#));
    let err = read_class_line(&p.bases, "W_W", &mm())
        .err()
        .expect("refused")
        .to_string();
    assert!(err.contains("are not (A, Fbar, F)"), "{err}");
}

#[test]
fn control_heads_without_the_epsilon_or_as_text_are_refused() {
    let mm = mm();
    let p = prod("Q_Ubar_H");
    let no_eps = p
        .bases
        .replace(r#"{"tensor":"epsF","slots":["W.F","W.F"]},"#, "");
    let err = read_class_line(&no_eps, "Q_Ubar_H", &mm)
        .err()
        .expect("refused")
        .to_string();
    assert!(err.contains("no epsilon"), "{err}");
    let line: Vec<String> = p
        .bases
        .lines()
        .map(|l| {
            let mut v: Value = serde_json::from_str(l).unwrap();
            v["heads"] = v["heads"]["text"].clone();
            v.to_string()
        })
        .collect();
    let err = read_class_line(&line.join("\n"), "Q_Ubar_H", &mm)
        .err()
        .expect("refused")
        .to_string();
    assert!(err.contains("not the object"), "{err}");
}

#[test]
fn control_delta_against_the_declared_order_or_without_its_entry_is_refused() {
    let mm = mm();
    let p = prod("Q_Ubar_H");
    // delta[G](x, y) with x the Fbar label: admitted (one F and one Fbar label in either order), no note, the
    // comparison passes
    let swapped = p.bases.replace(
        r#"{"head":"delta","group":"G","args":[{"leg":1,"slot":0},{"leg":2,"slot":0}]}"#,
        r#"{"head":"delta","group":"G","args":[{"leg":2,"slot":0},{"leg":1,"slot":0}]}"#,
    );
    assert_ne!(swapped, p.bases);
    let line = read_class_line(&swapped, "Q_Ubar_H", &mm).unwrap();
    assert!(
        line.elements[0].notes.is_empty(),
        "{:?}",
        line.elements[0].notes
    );
    // two labels of ONE space in a delta stay refused
    let same = p.bases.replace(
        r#"{"head":"delta","group":"G","args":[{"leg":1,"slot":0},{"leg":2,"slot":0}]}"#,
        r#"{"head":"delta","group":"G","args":[{"leg":1,"slot":0},{"leg":1,"slot":0}]}"#,
    );
    assert!(read_class_line(&same, "Q_Ubar_H", &mm).is_err());
    let mut q = prod("Q_Ubar_H");
    q.bases = swapped.clone();
    let v = compare("Q_Ubar_H", &q);
    assert!(v.passed(), "{:#?}", v.failures);
    assert!(v.format_findings.is_empty(), "{:?}", v.format_findings);
    let lines: Vec<String> = p
        .bases
        .lines()
        .map(|l| {
            let mut v: Value = serde_json::from_str(l).unwrap();
            for g in v["heads"]["groups"].as_array_mut().unwrap() {
                g.as_object_mut().unwrap().remove("delta");
            }
            v.to_string()
        })
        .collect();
    let err = read_class_line(&lines.join("\n"), "Q_Ubar_H", &mm)
        .err()
        .expect("refused")
        .to_string();
    assert!(err.contains("without its delta entry"), "{err}");
}

#[test]
fn control_outputs_of_another_model_file_are_refused() {
    let mm = mm();
    let mut p = prod("Q_Ubar_H");
    let bad: String = p
        .bases
        .lines()
        .map(|l| {
            let mut v: Value = serde_json::from_str(l).unwrap();
            v["model_file_sha256"] = Value::from("0".repeat(64));
            v.to_string()
        })
        .collect::<Vec<_>>()
        .join("\n");
    let err = read_class_line(&bad, "Q_Ubar_H", &mm)
        .err()
        .expect("refused")
        .to_string();
    assert!(err.contains("model_file_sha256"), "{err}");
    // and one networks line made from another model file
    let first = p.networks.lines().next().unwrap().to_owned();
    let mut v: Value = serde_json::from_str(&first).unwrap();
    v["model_file_sha256"] = Value::from("0".repeat(64));
    p.networks = p.networks.replacen(&first, &v.to_string(), 1);
    let verdict = compare("Q_Ubar_H", &p);
    assert!(
        verdict
            .failures
            .iter()
            .any(|f| f.contains("model_file_sha256")),
        "{:#?}",
        verdict.failures
    );
}

#[test]
fn a_class_field_names_its_particle_through_multiplet_name() {
    // the class line writes the class FIELD Ubar for the particle U~ (multiplet.name Ubar), as production does
    let mm = mm();
    let line = read_class_line(&text("production/class_bases.jsonl"), "Q_Ubar_H", &mm).unwrap();
    assert_eq!(line.fields, vec!["Q", "Ubar", "H"]);
    assert_eq!(mm.particle_of_class_field("Ubar").unwrap().name, "U~");
}

// ------------------------------------------------------------------------------------------------- the leg join

fn mj_join(rel: &str, class: &[&str]) -> feynkit_renorm::second_contraction::Result<Vec<LegJoin>> {
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let g = dot(rel);
    let fields: Vec<String> = class.iter().map(|s| (*s).to_owned()).collect();
    leg_join(
        &g,
        &fields,
        &|rule: &str, slot: usize| Ok(mj.rule_particles(mj.rule(rule)?)[slot].clone()),
        &|p: &str| mj.particle(p).map(|x| x.antiname.clone()),
        &|p: &str| mj.particle(p).map(|x| x.field.clone()),
    )
}

#[test]
fn leg_join_of_the_counter_example() {
    // class gh_G Qbar src_Qbar; the graph file of the component model: external 1 is src_Qbar2 (class leg 3),
    // external 2 the outgoing Q2 = an incoming Q2~ (class leg 2)
    let j = mj_join(
        "dots/leg_join/gh_G_Qbar_src_Qbar-ef479f1a6279af2e.dot",
        &["gh_G", "Qbar", "src_Qbar"],
    )
    .unwrap();
    let got: Vec<(usize, usize, &str, &str, i64, i64, usize)> = j
        .iter()
        .map(|x| {
            (
                x.leg,
                x.external_index,
                x.particle.as_str(),
                x.state.as_str(),
                x.edge,
                x.vertex,
                x.vertex_slot,
            )
        })
        .collect();
    assert_eq!(
        got,
        vec![
            (1, 0, "gh_G", "incoming", 0, 1, 1),
            (2, 2, "Q2~", "outgoing", 2, 4, 2),
            (3, 1, "src_Qbar2", "incoming", 1, 0, 2),
        ]
    );
    // the identity join would put src_Qbar2 on class leg 2 (Qbar): refused by field
    let id = mj_join(
        "dots/leg_join/gh_G_Qbar_src_Qbar-ef479f1a6279af2e.dot",
        &["gh_G", "src_Qbar", "Qbar"],
    )
    .unwrap();
    assert_eq!(id[1].external_index, 1);
    let bad = mj_join(
        "dots/leg_join/gh_G_Qbar_src_Qbar-ef479f1a6279af2e.dot",
        &["gh_G", "Qbar", "Qbar"],
    )
    .unwrap_err()
    .to_string();
    assert!(bad.contains("class leg 3 (Qbar)"), "{bad}");
}

#[test]
fn leg_join_refuses_a_state_against_the_direction() {
    let t = text("dots/leg_join/gh_G_Qbar_src_Qbar-ef479f1a6279af2e.dot").replace(
        r#"\"index\":2,\"state\":\"outgoing\""#,
        r#"\"index\":2,\"state\":\"incoming\""#,
    );
    let g = DotGraph::parse(&t, "copy").unwrap();
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let fields: Vec<String> = ["gh_G", "Qbar", "src_Qbar"]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
    let err = leg_join(
        &g,
        &fields,
        &|rule: &str, slot: usize| Ok(mj.rule_particles(mj.rule(rule)?)[slot].clone()),
        &|p: &str| mj.particle(p).map(|x| x.antiname.clone()),
        &|p: &str| mj.particle(p).map(|x| x.field.clone()),
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("external edge 2") && err.contains("outgoing"),
        "{err}"
    );
}

// ----------------------------------------------------------------------------------------------- the reading of MJ's f

/// With the couplings of the `W` rules (`W W W`: `+g`; `W Q Q~`: `-i g`), the SU(2) vertices are `+eps` and `+sigma/2`;
/// with the SAME couplings for colour (`G G G`: `+g_s`; `G Q Q~`: `-i g_s`), the SU(3) vertices must be `+f` and `+T`
/// (one gauge structure for both groups). Returns the failures.
fn analogy_failures(reading: MjReading) -> Vec<String> {
    let mj = ModelData::read(&mj_text(), true).unwrap();
    let (ts, refusals) = tensors_with(&mj, &mm(), reading);
    let tab = Tables::new(TablePlant::None).unwrap();
    let mut bad = refusals;
    let w3 = &ts["S0_W_W_W"];
    let g3 = &ts["S0_G_G_G"];
    let gqq = &ts["S0_G_Q_Q~"];
    let wqq = &ts["S0_W_Q_Q~"];
    if entry(w3, 0, &[(0, 0), (1, 0), (2, 0)]) != K::ONE {
        bad.push("W W W is not +eps".into());
    }
    if entry(wqq, 0, &[(2, 0), (0, 0), (0, 0)]) != k(1, 2) {
        bad.push("W Q Q~ is not +sigma/2".into());
    }
    for a in 0..8 {
        for b in 0..8 {
            for c in 0..8 {
                if entry(g3, 0, &[(0, a), (0, b), (0, c)]) != tab.su3.f[a][b][c] {
                    bad.push(format!("G G G is not +f at {a}{b}{c}"));
                }
            }
        }
        for col in 0..3 {
            for row in 0..3 {
                if entry(gqq, 0, &[(0, a), (0, col), (0, row)]) != tab.su3.fund[a][row][col] {
                    bad.push(format!("G Q Q~ is not +T at {a} {row} {col}"));
                }
            }
        }
    }
    bad
}

#[test]
fn su2_su3_analogy_of_the_cubic_gauge_vertices() {
    let bad = analogy_failures(MjReading::default());
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn control_literal_f_breaks_the_su2_su3_analogy() {
    let bad = analogy_failures(MjReading {
        f: FReading::Literal,
        ..MjReading::default()
    });
    assert!(
        bad.iter().any(|b| b.starts_with("G G G is not +f")),
        "{bad:#?}"
    );
    assert!(
        !bad.iter()
            .any(|b| b.starts_with("G Q Q~") || b.starts_with("W ")),
        "{bad:#?}"
    );
}

// ------------------------------------------------------------------------------------------------- rung N

mod rung_n {
    use feynkit_renorm::second_contraction::network::{
        Block, Dim, Term, canonical_anomalies, classes, located_difference, production_network,
    };
    use serde_json::{Value, json};
    use std::collections::BTreeMap;

    /// A block of opaque tensors: f (antisymmetric), d (symmetric), T (no symmetry) on A (self-dual, dim 8) and the
    /// pair F, Fb (dim 3).
    fn blk() -> Block {
        let mut spaces = BTreeMap::new();
        spaces.insert("A".to_owned(), (Dim::Num(8), "A".to_owned()));
        spaces.insert("F".to_owned(), (Dim::Num(3), "Fb".to_owned()));
        spaces.insert("Fb".to_owned(), (Dim::Num(3), "F".to_owned()));
        let a3 = || vec!["A".to_owned(); 3];
        let mut tensors = BTreeMap::new();
        tensors.insert("f".to_owned(), (a3(), vec![(vec![0, 1, 2], -1)]));
        tensors.insert("d".to_owned(), (a3(), vec![(vec![0, 1, 2], 1)]));
        tensors.insert(
            "T".to_owned(),
            (vec!["A".into(), "Fb".into(), "F".into()], vec![]),
        );
        Block {
            spaces,
            tensors,
            particles: BTreeMap::new(),
            rules: BTreeMap::new(),
        }
    }

    fn o(l: u64, s: u64) -> Value {
        json!({"leg": l, "slot": s})
    }
    fn s(n: u64) -> Value {
        json!({"sum": n})
    }
    fn fac(h: &str, args: Vec<Value>) -> Value {
        json!({"head": h, "args": args})
    }
    fn delta(space: &str, a: Value, b: Value) -> Value {
        json!({"head": "delta", "space": space, "args": [a, b]})
    }
    fn term(coef: &str, dims: i64, factors: Vec<Value>) -> Value {
        json!({"coef": coef, "params": {}, "dims": {"number": dims, "symbols": {}}, "factors": factors})
    }
    fn net(terms: Vec<Value>) -> Vec<Term> {
        production_network(&blk(), &json!({"network": {"terms": terms}})).unwrap()
    }
    fn equal(a: &[Term], b: &[Term]) -> bool {
        located_difference(&blk(), a, b).unwrap().is_null()
    }

    #[test]
    fn equality_needs_renaming_and_a_signed_slot_permutation_at_once() {
        let a = net(vec![term(
            "1",
            1,
            vec![
                fac("f", vec![o(1, 0), s(1), s(2)]),
                fac("f", vec![o(2, 0), s(1), s(2)]),
            ],
        )]);
        let b = net(vec![term(
            "-1",
            1,
            vec![
                fac("f", vec![o(2, 0), s(9), s(7)]),
                fac("f", vec![o(1, 0), s(7), s(9)]),
            ],
        )]);
        assert!(
            equal(&a, &b),
            "control (i): renamed and a declared symmetry applied WITH its sign"
        );
        let c = net(vec![term(
            "1",
            1,
            vec![
                fac("f", vec![o(2, 0), s(9), s(7)]),
                fac("f", vec![o(1, 0), s(7), s(9)]),
            ],
        )]);
        assert!(!equal(&a, &c), "control (ii): the same without the sign");
    }

    #[test]
    fn which_slots_are_joined_matters() {
        // f(a,b,e) f(c,d,e) against f(a,c,e) f(b,d,e)
        let a = net(vec![term(
            "1",
            1,
            vec![
                fac("f", vec![o(1, 0), o(2, 0), s(1)]),
                fac("f", vec![o(3, 0), o(4, 0), s(1)]),
            ],
        )]);
        let b = net(vec![term(
            "1",
            1,
            vec![
                fac("f", vec![o(1, 0), o(3, 0), s(1)]),
                fac("f", vec![o(2, 0), o(4, 0), s(1)]),
            ],
        )]);
        assert!(!equal(&a, &b));
        // a T chain against the same chain with two generators exchanged
        let t = |x: u64, y: u64, z: u64| -> Vec<Value> {
            vec![
                fac("T", vec![o(x, 0), s(1), s(2)]),
                fac("T", vec![o(y, 0), s(2), s(3)]),
                fac("T", vec![o(z, 0), s(3), s(1)]),
            ]
        };
        assert!(!equal(
            &net(vec![term("1", 1, t(1, 2, 3))]),
            &net(vec![term("1", 1, t(2, 1, 3))])
        ));
        // a cyclic rotation of the same trace IS the same network
        assert!(equal(
            &net(vec![term("1", 1, t(1, 2, 3))]),
            &net(vec![term("1", 1, t(2, 3, 1))])
        ));
    }

    #[test]
    fn an_identity_that_holds_at_values_is_no_equality_of_networks() {
        // f(a,b,s) f(c,d,s) against delta(a,c) delta(b,d) - delta(a,d) delta(b,c) (true for SU(2)'s eps): DIFFERENT
        let a = net(vec![term(
            "1",
            1,
            vec![
                fac("f", vec![o(1, 0), o(2, 0), s(1)]),
                fac("f", vec![o(3, 0), o(4, 0), s(1)]),
            ],
        )]);
        let b = net(vec![
            term(
                "1",
                1,
                vec![delta("A", o(1, 0), o(3, 0)), delta("A", o(2, 0), o(4, 0))],
            ),
            term(
                "-1",
                1,
                vec![delta("A", o(1, 0), o(4, 0)), delta("A", o(2, 0), o(3, 0))],
            ),
        ]);
        assert!(!equal(&a, &b));
    }

    #[test]
    fn symbolic_loops_see_what_equal_products_hide() {
        // three loops of the doublet space (dimWF) against one loop of the colour adjoint (dimGA): 2^3 = 8 = 8
        let mut spaces = BTreeMap::new();
        spaces.insert("GA".to_owned(), (Dim::Sym("dimGA".into()), "GA".to_owned()));
        spaces.insert("WA".to_owned(), (Dim::Sym("dimWA".into()), "WA".to_owned()));
        let mut tensors = BTreeMap::new();
        tensors.insert(
            "f".to_owned(),
            (vec!["WA".to_owned(); 3], vec![(vec![0, 1, 2], -1)]),
        );
        let b = Block {
            spaces,
            tensors,
            particles: BTreeMap::new(),
            rules: BTreeMap::new(),
        };
        let f = fac("f", vec![o(1, 0), o(2, 0), o(3, 0)]);
        let ws = json!({"coef": "1", "params": {}, "dims": {"number": 1, "symbols": {"dimWF": 3}}, "factors": [f.clone()]});
        let ga = json!({"coef": "1", "params": {}, "dims": {"number": 1, "symbols": {"dimGA": 1}}, "factors": [f.clone()]});
        let n_ws = production_network(&b, &json!({"network": {"terms": [ws]}})).unwrap();
        let n_ga = production_network(&b, &json!({"network": {"terms": [ga]}})).unwrap();
        assert!(
            !located_difference(&b, &n_ws, &n_ga).unwrap().is_null(),
            "the monomial sees it"
        );
        let sm: BTreeMap<String, i128> = [("dimWF", 2), ("dimGA", 8)]
            .into_iter()
            .map(|(k, v)| (k.to_owned(), v))
            .collect();
        let bw = feynkit_renorm::second_contraction::network::bind_dims(&n_ws, &sm).unwrap();
        let bg = feynkit_renorm::second_contraction::network::bind_dims(&n_ga, &sm).unwrap();
        assert!(
            located_difference(&b, &bw, &bg).unwrap().is_null(),
            "the number does not"
        );
        // a closed loop of a symbolic space counts its symbol
        let lp = production_network(
            &b,
            &json!({"network": {"terms": [term("1", 1, vec![delta("WA", s(1), s(2)), delta("WA", s(2), s(1)), f.clone()])]}}),
        )
        .unwrap();
        assert_eq!(lp[0].dims.symbols.get("dimWA"), Some(&1));
    }

    #[test]
    fn structural_zeros_unmerged_terms_and_loops() {
        let b = blk();
        // d(a, s1, s2) f(b, s1, s2) = 0 by an automorphism of sign -1
        let z = net(vec![term(
            "1",
            1,
            vec![
                fac("d", vec![o(1, 0), s(1), s(2)]),
                fac("f", vec![o(2, 0), s(1), s(2)]),
            ],
        )]);
        assert_eq!(canonical_anomalies(&b, &z).0.len(), 1);
        assert!(classes(&b, &z).unwrap().is_empty());
        // two isomorphic terms not merged
        let u = net(vec![
            term(
                "1",
                1,
                vec![
                    fac("f", vec![o(1, 0), s(1), s(2)]),
                    fac("f", vec![o(2, 0), s(1), s(2)]),
                ],
            ),
            term(
                "2",
                1,
                vec![
                    fac("f", vec![o(1, 0), s(3), s(4)]),
                    fac("f", vec![o(2, 0), s(3), s(4)]),
                ],
            ),
        ]);
        assert_eq!(canonical_anomalies(&b, &u).1.len(), 1);
        assert!(equal(
            &u,
            &net(vec![term(
                "3",
                1,
                vec![
                    fac("f", vec![o(1, 0), s(1), s(2)]),
                    fac("f", vec![o(2, 0), s(1), s(2)])
                ]
            )])
        ));
        // a closed delta loop of A counts 8; a term with the wrong count is different (control (iv))
        let lp = net(vec![term(
            "1",
            1,
            vec![
                delta("A", s(5), s(6)),
                delta("A", s(6), s(5)),
                fac("f", vec![o(1, 0), o(2, 0), o(3, 0)]),
            ],
        )]);
        let eight = net(vec![term(
            "1",
            8,
            vec![fac("f", vec![o(1, 0), o(2, 0), o(3, 0)])],
        )]);
        let four = net(vec![term(
            "1",
            4,
            vec![fac("f", vec![o(1, 0), o(2, 0), o(3, 0)])],
        )]);
        assert!(equal(&lp, &eight));
        assert!(!equal(&lp, &four));
    }
}
