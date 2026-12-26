//! Rung D, determinism: the engine's records of the same graphs computed in two fresh processes (in
//! opposite, identical, or permuted orders), compared per graph and key BY VALUE (each value parsed by Symbolica,
//! the difference expanded and tested for zero) and BY THE BYTES of the key texts, across both post-mass and
//! pre-mass identification states, coordinates, decision evidence, elements, and status.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

pub type Res<T> = Result<T, String>;

/// Required graph-order relationship between `first` and `second`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VerifyMode {
    /// Strict reversed order (`first_ids == second_ids.rev()`; default).
    Reversed,
    /// Strict identical order (`first_ids == second_ids`).
    Forward,
    /// Non-trivial permutation (`first_ids != second_ids && first_ids != second_ids.rev()`).
    Permuted,
    /// Any ordering of the exact same unique graph-ID set.
    Unordered,
}

impl VerifyMode {
    pub fn parse(s: &str) -> Res<Self> {
        match s {
            "reversed" => Ok(Self::Reversed),
            "forward" => Ok(Self::Forward),
            "permuted" => Ok(Self::Permuted),
            "unordered" => Ok(Self::Unordered),
            other => Err(format!(
                "invalid --verify-mode {other:?}: expected reversed, forward, permuted, or unordered"
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Reversed => "reversed",
            Self::Forward => "forward",
            Self::Permuted => "permuted",
            Self::Unordered => "unordered",
        }
    }
}

/// Expectation on whether the compared records contain non-empty keys.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KeysExpectation {
    /// No emptiness constraint (default for backward compatibility).
    Any,
    /// Require at least one post-mass key across the compared files.
    NonEmpty,
    /// Require zero post-mass and pre-mass keys on every record.
    Empty,
}

impl KeysExpectation {
    pub fn parse(s: &str) -> Res<Self> {
        match s {
            "any" => Ok(Self::Any),
            "nonempty" => Ok(Self::NonEmpty),
            "empty" => Ok(Self::Empty),
            other => Err(format!(
                "invalid --expect-keys {other:?}: expected any, nonempty, or empty"
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Any => "any",
            Self::NonEmpty => "nonempty",
            Self::Empty => "empty",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SameRecordsOptions {
    pub verify_mode: VerifyMode,
    pub keys_expectation: KeysExpectation,
}

impl Default for SameRecordsOptions {
    fn default() -> Self {
        Self {
            verify_mode: VerifyMode::Reversed,
            keys_expectation: KeysExpectation::Any,
        }
    }
}

fn sha256_hex(bytes: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(bytes);
    format!("{:x}", h.finalize())
}

fn records(text: &str, what: &str) -> Res<Vec<Value>> {
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).map_err(|e| format!("{what}: {e}")))
        .collect()
}

fn parse(text: &str) -> Res<Atom> {
    Atom::parse(text, "feynkit_renorm_mu_ladder", Default::default())
        .map_err(|e| format!("does not parse: {e}"))
}

fn index_keys(ks: &[Value], context: &str) -> Res<BTreeMap<(i64, i64), (String, Option<String>)>> {
    let mut out = BTreeMap::new();
    for k in ks {
        let rk = (
            k["r"].as_i64().ok_or_else(|| format!("{context}: r"))?,
            k["k"].as_i64().ok_or_else(|| format!("{context}: k"))?,
        );
        let val = k["value"]
            .as_str()
            .ok_or_else(|| format!("{context}: value"))?
            .to_owned();
        let sym_col = match k.get("value_symbolic_colour") {
            Some(Value::String(s)) => Some(s.clone()),
            Some(Value::Null) | None => None,
            Some(_) => return Err(format!("{context}: non-string value_symbolic_colour")),
        };
        if out.insert(rk, (val, sym_col)).is_some() {
            return Err(format!("{context}: duplicate key ({}, {})", rk.0, rk.1));
        }
    }
    Ok(out)
}

fn is_spenso_dummy_symbol(sym: Symbol) -> bool {
    if sym.get_namespace() != "spenso" {
        return false;
    }
    let name = sym.get_name();
    let short = name.rsplit("::").next().unwrap_or(name);
    let Some(rest) = short.strip_prefix("d_") else {
        return false;
    };
    !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit())
}

/// Collect paired `spenso::d_<k>` dummy symbols inside a single monomial,
/// grouped by their enclosing 2-arg representation slot `(rep, dim)`.
/// Returns `None` if any `spenso::d_<k>` appears inside a `Pow`, outside a
/// 2-arg slot, in two distinct `(rep, dim)` spaces, or with multiplicity != 2.
fn paired_dummy_buckets(monomial: AtomView<'_>) -> Option<BTreeMap<(Symbol, Atom), Vec<Symbol>>> {
    fn walk(
        v: AtomView<'_>,
        in_pow: bool,
        counts: &mut BTreeMap<Symbol, (usize, Option<(Symbol, Atom)>)>,
    ) -> Option<()> {
        match v {
            AtomView::Var(var) => {
                let sym = var.get_symbol();
                if is_spenso_dummy_symbol(sym) {
                    // Bare dummy outside a 2-arg slot (or inside Pow) is unsupported.
                    return None;
                }
                Some(())
            }
            AtomView::Fun(f) => {
                if f.get_nargs() == 2
                    && let (Some(dim), Some(AtomView::Var(idx_var))) =
                        (f.iter().next(), f.iter().nth(1))
                    && is_spenso_dummy_symbol(idx_var.get_symbol())
                {
                    if in_pow {
                        return None;
                    }
                    let sym = idx_var.get_symbol();
                    let space = (f.get_symbol(), dim.to_owned());
                    let entry = counts.entry(sym).or_insert((0, None));
                    if let Some(prev) = &entry.1 {
                        if *prev != space {
                            return None;
                        }
                    } else {
                        entry.1 = Some(space);
                    }
                    entry.0 += 1;
                    return Some(());
                }
                for arg in f.iter() {
                    walk(arg, in_pow, counts)?;
                }
                Some(())
            }
            AtomView::Mul(m) => {
                for f in m.iter() {
                    walk(f, in_pow, counts)?;
                }
                Some(())
            }
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                walk(b, true, counts)?;
                walk(e, true, counts)?;
                Some(())
            }
            AtomView::Add(_) => None,
            _ => Some(()),
        }
    }

    let mut counts = BTreeMap::new();
    walk(monomial, false, &mut counts)?;
    let mut buckets: BTreeMap<(Symbol, Atom), Vec<Symbol>> = BTreeMap::new();
    for (sym, (c, space)) in counts {
        if c != 2 {
            return None;
        }
        buckets.entry(space?).or_default().push(sym);
    }
    Some(buckets)
}

fn next_permutation<T: Ord>(slice: &mut [T]) -> bool {
    let n = slice.len();
    if n < 2 {
        return false;
    }
    let mut i = n - 2;
    while slice[i] >= slice[i + 1] {
        if i == 0 {
            return false;
        }
        i -= 1;
    }
    let mut j = n - 1;
    while slice[j] <= slice[i] {
        j -= 1;
    }
    slice.swap(i, j);
    slice[i + 1..].reverse();
    true
}

/// Sound check that two expanded element atoms are identical up to a bijection
/// of paired (contracted, multiplicity-2) `spenso::d_<k>` dummy symbols within
/// identical `(rep, dim)` slot spaces. Used ONLY for intermediate `elements[*]`
/// (where `bmhv.canonical`'s `CookMode::ReversibleEncoding` +
/// `spenso::canonize` tie-breaks disjoint spinor chains by process-local
/// `hedge(...)` interning order). Root keys never call this helper.
fn equal_up_to_bound_dummy_bijection(pa: &Atom, pb: &Atom) -> bool {
    let ea = pa.expand();
    let eb = pb.expand();
    if (&ea - &eb).expand().is_zero() {
        return true;
    }
    fn summands<'a>(v: AtomView<'a>) -> Vec<AtomView<'a>> {
        match v {
            AtomView::Add(a) => a.iter().collect(),
            other => vec![other],
        }
    }
    let sa = summands(ea.as_view());
    let sb = summands(eb.as_view());
    if sa.len() != sb.len() || sa.len() != 1 {
        return false;
    }
    let (Some(ba), Some(bb)) = (paired_dummy_buckets(sa[0]), paired_dummy_buckets(sb[0])) else {
        return false;
    };
    if ba.len() != bb.len() || ba.is_empty() {
        return false;
    }
    let mut bucket_pairs: Vec<(Vec<Symbol>, Vec<Symbol>)> = Vec::with_capacity(ba.len());
    let mut total_perms: usize = 1;
    for ((space_a, syms_a), (space_b, mut syms_b)) in ba.into_iter().zip(bb.into_iter()) {
        if space_a != space_b || syms_a.len() != syms_b.len() {
            return false;
        }
        for k in 2..=syms_a.len() {
            total_perms = total_perms.saturating_mul(k);
            if total_perms > 720 {
                return false;
            }
        }
        syms_b.sort();
        bucket_pairs.push((syms_a, syms_b));
    }

    fn search(
        idx: usize,
        pairs: &mut [(Vec<Symbol>, Vec<Symbol>)],
        ea: &Atom,
        eb: &Atom,
    ) -> bool {
        if idx == pairs.len() {
            let mut map: BTreeMap<Symbol, Symbol> = BTreeMap::new();
            for (src, dst) in pairs.iter() {
                for (&s, &d) in src.iter().zip(dst.iter()) {
                    map.insert(s, d);
                }
            }
            let renamed = ea.replace_map(|view, _, out| {
                if let AtomView::Var(v) = view
                    && let Some(&target) = map.get(&v.get_symbol())
                {
                    **out = Atom::var(target);
                }
            });
            return (renamed - eb).expand().is_zero();
        }
        pairs[idx].1.sort();
        loop {
            if search(idx + 1, pairs, ea, eb) {
                return true;
            }
            if !next_permutation(&mut pairs[idx].1) {
                break;
            }
        }
        false
    }

    search(0, &mut bucket_pairs, &ea, &eb)
}

fn compare_key_arrays(
    id: &str,
    field: &str,
    ka: &[Value],
    kb: &[Value],
    allow_bound_dummy_alpha: bool,
    keys_count: &mut usize,
    value_equal: &mut usize,
    bytes_equal: &mut usize,
    differences: &mut Vec<Value>,
) -> Res<()> {
    let (xa, xb) = (
        index_keys(ka, &format!("{id}.{field}(first)"))?,
        index_keys(kb, &format!("{id}.{field}(second)"))?,
    );
    let all: BTreeSet<&(i64, i64)> = xa.keys().chain(xb.keys()).collect();
    for rk in all {
        *keys_count += 1;
        let (va, vb) = (xa.get(rk), xb.get(rk));
        let str_a = va.map(|(v, _)| v.as_str());
        let str_b = vb.map(|(v, _)| v.as_str());
        let sc_a = va.and_then(|(_, sc)| sc.as_deref());
        let sc_b = vb.and_then(|(_, sc)| sc.as_deref());
        let bytes_ok = str_a == str_b && sc_a == sc_b;
        if bytes_ok {
            *bytes_equal += 1;
        }
        let pa = str_a.map(parse).transpose()?.unwrap_or(Atom::Zero);
        let pb = str_b.map(parse).transpose()?.unwrap_or(Atom::Zero);
        let main_eq = (&pa - &pb).expand().is_zero()
            || (allow_bound_dummy_alpha && equal_up_to_bound_dummy_bijection(&pa, &pb));
        let sc_eq = match (sc_a, sc_b) {
            (None, None) => true,
            (Some(a), Some(b)) => {
                let sa = parse(a)?;
                let sb = parse(b)?;
                (&sa - &sb).expand().is_zero()
                    || (allow_bound_dummy_alpha && equal_up_to_bound_dummy_bijection(&sa, &sb))
            }
            _ => false,
        };
        if main_eq && sc_eq {
            *value_equal += 1;
        } else {
            differences.push(json!({
                "graph": id,
                "field": field,
                "key": [rk.0, rk.1],
                "first_chars": str_a.map_or(0, str::len),
                "second_chars": str_b.map_or(0, str::len),
                "symbolic_colour_match": sc_eq,
            }));
        }
    }
    Ok(())
}

const COORDINATE_AND_DECISION_FIELDS: &[&str] = &[
    "schema",
    "legs",
    "loops",
    "parameter_monomial",
    "momentum_eliminated",
    "insertion_roles",
    "lorentz_scheme",
    "key_form",
    "loop_ratio",
    "loop_normalisation",
    "regularization_sha256",
    "index_model",
    "checks",
    "checks_before_mass_identification",
    "constant",
    "constant_flagged_groups",
    "retained_constant_groups",
    "uncovered",
    "input_monomials",
    "occurrence_labels",
    "coloured_elements_clean",
    "c12",
];

const ELEMENT_META_FIELDS: &[&str] = &[
    "ct_identifier",
    "dod",
    "ghost_number",
    "loops",
    "prescription",
    "support",
    "checks",
    "checks_before_mass_identification",
    "retained_constant_groups",
    "removed_by_exact_reduction",
    "removed_by_exact_reduction_before_mass_identification",
];

/// The comparison of two records files of the same graphs (`a` in one order, `b` in the reverse order).
pub fn same_records(a_text: &str, b_text: &str) -> Res<Value> {
    same_records_with(a_text, b_text, SameRecordsOptions::default())
}

/// Full Rust record comparison with explicit ordering and empty-keys expectations.
pub fn same_records_with(a_text: &str, b_text: &str, opts: SameRecordsOptions) -> Res<Value> {
    let first_sha256 = sha256_hex(a_text.as_bytes());
    let second_sha256 = sha256_hex(b_text.as_bytes());
    let a = records(a_text, "first")?;
    let b = records(b_text, "second")?;
    if a.is_empty() || b.is_empty() {
        return Err("records file holds zero graphs".into());
    }
    let ids = |r: &[Value], what: &str| -> Res<Vec<String>> {
        r.iter()
            .map(|x| {
                x["id"]
                    .as_str()
                    .map(str::to_owned)
                    .ok_or_else(|| format!("{what}: a record without id"))
            })
            .collect()
    };
    let (ia, ib) = (ids(&a, "first")?, ids(&b, "second")?);
    let mut ma: BTreeMap<&String, &Value> = BTreeMap::new();
    for (id, rec) in ia.iter().zip(&a) {
        if ma.insert(id, rec).is_some() {
            return Err(format!("duplicate graph id in first: {id}"));
        }
    }
    let mut mb: BTreeMap<&String, &Value> = BTreeMap::new();
    for (id, rec) in ib.iter().zip(&b) {
        if mb.insert(id, rec).is_some() {
            return Err(format!("duplicate graph id in second: {id}"));
        }
    }
    if ma.keys().collect::<Vec<_>>() != mb.keys().collect::<Vec<_>>() {
        return Err("the two files hold different graphs".into());
    }
    let orders_identical = ia == ib;
    let mut rev = ib.clone();
    rev.reverse();
    let orders_reversed = ia == rev;
    let orders_permuted = !orders_identical && !orders_reversed;
    let order_ok = match opts.verify_mode {
        VerifyMode::Reversed => orders_reversed,
        VerifyMode::Forward => orders_identical,
        VerifyMode::Permuted => orders_permuted,
        VerifyMode::Unordered => true,
    };

    let (mut keys, mut value_equal, mut bytes_equal) = (0usize, 0usize, 0usize);
    let (mut pre_mass_keys, mut pre_mass_value_equal, mut pre_mass_bytes_equal) =
        (0usize, 0usize, 0usize);
    let (mut element_keys, mut element_value_equal, mut element_bytes_equal) =
        (0usize, 0usize, 0usize);
    let mut failed_status_graphs: Vec<String> = Vec::new();
    let mut differences = Vec::new();

    for (id, ra) in &ma {
        let rb = mb[id];
        // Any record declaring a status other than "ok" ALWAYS fails (even if both failed identically).
        let status_a_failed = ra.get("status").is_some_and(|s| s != "ok");
        let status_b_failed = rb.get("status").is_some_and(|s| s != "ok");
        if status_a_failed || status_b_failed || ra.get("status") != rb.get("status") {
            failed_status_graphs.push((*id).clone());
            differences.push(json!({
                "graph": id,
                "status": [ra.get("status"), rb.get("status")],
            }));
        }

        // Post-mass keys.
        let ka = ra["keys"].as_array().ok_or_else(|| format!("{id}: keys"))?;
        let kb = rb["keys"].as_array().ok_or_else(|| format!("{id}: keys"))?;
        compare_key_arrays(
            id,
            "keys",
            ka,
            kb,
            false,
            &mut keys,
            &mut value_equal,
            &mut bytes_equal,
            &mut differences,
        )?;

        // Pre-mass keys (both mass states).
        match (
            ra.get("keys_before_mass_identification"),
            rb.get("keys_before_mass_identification"),
        ) {
            (None, None) | (Some(Value::Null), Some(Value::Null)) => {}
            (Some(Value::Array(pa)), Some(Value::Array(pb))) => {
                compare_key_arrays(
                    id,
                    "keys_before_mass_identification",
                    pa,
                    pb,
                    false,
                    &mut pre_mass_keys,
                    &mut pre_mass_value_equal,
                    &mut pre_mass_bytes_equal,
                    &mut differences,
                )?;
            }
            (pa, pb) => {
                differences.push(json!({
                    "graph": id,
                    "field": "keys_before_mass_identification",
                    "mismatch": [pa.is_some(), pb.is_some()],
                }));
            }
        }

        // Coordinates and decision evidence.
        for &field in COORDINATE_AND_DECISION_FIELDS {
            if ra.get(field) != rb.get(field) {
                differences.push(json!({
                    "graph": id,
                    "field": field,
                    "first": ra.get(field),
                    "second": rb.get(field),
                }));
            }
        }

        // Elements (metadata + both mass states of element values).
        match (ra.get("elements"), rb.get("elements")) {
            (None, None) | (Some(Value::Null), Some(Value::Null)) => {}
            (Some(Value::Array(ea)), Some(Value::Array(eb))) => {
                if ea.len() != eb.len() {
                    differences.push(json!({
                        "graph": id,
                        "field": "elements.len",
                        "first": ea.len(),
                        "second": eb.len(),
                    }));
                } else {
                    for (idx, (el_a, el_b)) in ea.iter().zip(eb.iter()).enumerate() {
                        for &mf in ELEMENT_META_FIELDS {
                            if el_a.get(mf) != el_b.get(mf) {
                                differences.push(json!({
                                    "graph": id,
                                    "field": format!("elements[{idx}].{mf}"),
                                }));
                            }
                        }
                        for vf in ["value", "value_before_mass_identification"] {
                            match (el_a.get(vf), el_b.get(vf)) {
                                (None, None) | (Some(Value::Null), Some(Value::Null)) => {}
                                (Some(Value::Array(va)), Some(Value::Array(vb))) => {
                                    compare_key_arrays(
                                        id,
                                        &format!("elements[{idx}].{vf}"),
                                        va,
                                        vb,
                                        true,
                                        &mut element_keys,
                                        &mut element_value_equal,
                                        &mut element_bytes_equal,
                                        &mut differences,
                                    )?;
                                }
                                (va, vb) => {
                                    if va != vb {
                                        differences.push(json!({
                                            "graph": id,
                                            "field": format!("elements[{idx}].{vf}"),
                                        }));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            (ea, eb) => {
                differences.push(json!({
                    "graph": id,
                    "field": "elements",
                    "mismatch": [ea.is_some(), eb.is_some()],
                }));
            }
        }
    }

    let keys_expectation_ok = match opts.keys_expectation {
        KeysExpectation::Any => true,
        KeysExpectation::NonEmpty => keys > 0,
        KeysExpectation::Empty => keys == 0 && pre_mass_keys == 0,
    };
    if !keys_expectation_ok {
        differences.push(json!({
            "field": "keys_expectation",
            "expected": opts.keys_expectation.as_str(),
            "keys": keys,
            "pre_mass_keys": pre_mass_keys,
        }));
    }

    let content_pass = differences.is_empty()
        && failed_status_graphs.is_empty()
        && value_equal == keys
        && bytes_equal == keys
        && pre_mass_value_equal == pre_mass_keys
        && pre_mass_bytes_equal == pre_mass_keys
        && element_value_equal == element_keys
        && keys_expectation_ok;
    let forward_pass = orders_identical && content_pass;
    let reversed_pass = orders_reversed && content_pass;
    let pass = order_ok && content_pass;

    Ok(json!({
        "first_sha256": first_sha256,
        "second_sha256": second_sha256,
        "verify_mode": opts.verify_mode.as_str(),
        "keys_expectation": opts.keys_expectation.as_str(),
        "keys_expectation_ok": keys_expectation_ok,
        "graphs": ma.len(),
        "orders_identical": orders_identical,
        "orders_reversed": orders_reversed,
        "orders_permuted": orders_permuted,
        "keys": keys,
        "equal_by_value": value_equal,
        "equal_by_bytes": bytes_equal,
        "pre_mass_keys": pre_mass_keys,
        "pre_mass_equal_by_value": pre_mass_value_equal,
        "pre_mass_equal_by_bytes": pre_mass_bytes_equal,
        "element_keys": element_keys,
        "element_equal_by_value": element_value_equal,
        "element_equal_by_bytes": element_bytes_equal,
        "failed_status_graphs": failed_status_graphs,
        "keys_bytes_identical": serde_json::to_string(&ma.values().map(|r| &r["keys"]).collect::<Vec<_>>()).ok()
            == serde_json::to_string(&ma.keys().map(|k| &mb[*k]["keys"]).collect::<Vec<_>>()).ok(),
        "differences": differences,
        "content_pass": content_pass,
        "forward_pass": forward_pass,
        "reversed_pass": reversed_pass,
        "pass": pass,
    }))
}

/// Per record of a records file: the number of its keys whose value is not identically zero (Symbolica: parsed,
/// expanded). Returns `(id, keys, non-zero keys)` per record, in file order.
pub fn nonzero_keys(text: &str) -> Res<Vec<(String, usize, usize)>> {
    let mut out = Vec::new();
    for r in records(text, "records")? {
        let id = r["id"].as_str().ok_or("a record without id")?.to_owned();
        let ks = r["keys"].as_array().ok_or_else(|| format!("{id}: keys"))?;
        let mut nz = 0;
        for k in ks {
            let v = parse(k["value"].as_str().ok_or("value")?)?.expand();
            if !v.is_zero() {
                nz += 1;
            }
        }
        out.push((id, ks.len(), nz));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_lines(records: &[Value]) -> String {
        records
            .iter()
            .map(|r| serde_json::to_string(r).unwrap())
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    }

    #[test]
    fn same_records_with_enforces_modes_failed_status_dups_mass_states_and_emptiness() {
        let g1 = json!({
            "id": "g1",
            "status": "ok",
            "constant": "complete",
            "keys": [{"r": 0, "k": 1, "value": "3/2"}],
            "keys_before_mass_identification": [{"r": 0, "k": 1, "value": "5/2"}]
        });
        let g2 = json!({
            "id": "g2",
            "status": "ok",
            "constant": "complete",
            "keys": [{"r": 0, "k": 0, "value": "7"}],
            "keys_before_mass_identification": [{"r": 0, "k": 0, "value": "11"}]
        });
        let g3 = json!({
            "id": "g3",
            "status": "ok",
            "constant": "complete",
            "keys": [{"r": 0, "k": 1, "value": "13"}],
            "keys_before_mass_identification": [{"r": 0, "k": 1, "value": "17"}]
        });
        let fwd = mk_lines(&[g1.clone(), g2.clone(), g3.clone()]);
        let rev = mk_lines(&[g3.clone(), g2.clone(), g1.clone()]);
        let perm = mk_lines(&[g2.clone(), g1.clone(), g3.clone()]);

        // Forward passes in Forward mode, fails strict Reversed mode.
        let r_fwd = same_records_with(
            &fwd,
            &fwd,
            SameRecordsOptions {
                verify_mode: VerifyMode::Forward,
                keys_expectation: KeysExpectation::NonEmpty,
            },
        )
        .unwrap();
        assert_eq!(r_fwd["pass"], true);
        assert_eq!(r_fwd["forward_pass"], true);
        assert_eq!(r_fwd["reversed_pass"], false);
        assert_eq!(r_fwd["pre_mass_keys"], 3);
        assert_eq!(r_fwd["pre_mass_equal_by_bytes"], 3);
        assert!(r_fwd["first_sha256"].as_str().unwrap().len() == 64);

        let r_fwd_as_rev = same_records(&fwd, &fwd).unwrap();
        assert_eq!(r_fwd_as_rev["pass"], false, "default same_records keeps reversal strict");

        // Reversed passes strict default Reversed mode.
        let r_rev = same_records(&fwd, &rev).unwrap();
        assert_eq!(r_rev["pass"], true);

        // Non-reversal shuffle passes Permuted, fails Reversed & Forward.
        let r_perm = same_records_with(
            &fwd,
            &perm,
            SameRecordsOptions {
                verify_mode: VerifyMode::Permuted,
                keys_expectation: KeysExpectation::NonEmpty,
            },
        )
        .unwrap();
        assert_eq!(r_perm["pass"], true);
        assert_eq!(r_perm["orders_permuted"], true);

        // Empty expectation rejects non-empty files; NonEmpty rejects empty files.
        let r_bad_empty = same_records_with(
            &fwd,
            &fwd,
            SameRecordsOptions {
                verify_mode: VerifyMode::Forward,
                keys_expectation: KeysExpectation::Empty,
            },
        )
        .unwrap();
        assert_eq!(r_bad_empty["pass"], false);

        let empty_g = json!({
            "id": "g0",
            "status": "ok",
            "constant": "zero_convergent_root",
            "keys": [],
            "keys_before_mass_identification": []
        });
        let empty_txt = mk_lines(&[empty_g]);
        assert_eq!(
            same_records_with(
                &empty_txt,
                &empty_txt,
                SameRecordsOptions {
                    verify_mode: VerifyMode::Forward,
                    keys_expectation: KeysExpectation::Empty,
                },
            )
            .unwrap()["pass"],
            true
        );
        assert_eq!(
            same_records_with(
                &empty_txt,
                &empty_txt,
                SameRecordsOptions {
                    verify_mode: VerifyMode::Forward,
                    keys_expectation: KeysExpectation::NonEmpty,
                },
            )
            .unwrap()["pass"],
            false
        );

        // Failed records ALWAYS fail even when both sides fail identically.
        let failed = mk_lines(&[json!({"id": "gf", "status": "error", "keys": []})]);
        let r_fail = same_records_with(
            &failed,
            &failed,
            SameRecordsOptions {
                verify_mode: VerifyMode::Forward,
                keys_expectation: KeysExpectation::Any,
            },
        )
        .unwrap();
        assert_eq!(r_fail["pass"], false);
        assert_eq!(r_fail["failed_status_graphs"], json!(["gf"]));

        // Duplicate graph IDs are refused.
        let dup = mk_lines(&[g1.clone(), g1.clone()]);
        assert!(same_records(&dup, &dup).is_err());

        // Pre-mass mismatch fails even when post-mass keys match.
        let mut g1_pre_bad = g1.clone();
        g1_pre_bad["keys_before_mass_identification"] = json!([{"r": 0, "k": 1, "value": "99"}]);
        let r_pre = same_records_with(
            &mk_lines(&[g1]),
            &mk_lines(&[g1_pre_bad]),
            SameRecordsOptions {
                verify_mode: VerifyMode::Forward,
                keys_expectation: KeysExpectation::NonEmpty,
            },
        )
        .unwrap();
        assert_eq!(r_pre["pass"], false);

        // Intermediate elements differing only by a paired spenso::d_<k> dummy swap
        // pass element value equality, while unpaired swaps and root-key swaps fail.
        let elem_a = "spenso::gamma(spenso::bis(4,h10),spenso::bis(4,spenso::d_2))*spenso::projm(spenso::bis(4,spenso::d_2),spenso::bis(4,h5))*spenso::gamma(spenso::bis(4,h2),spenso::bis(4,spenso::d_3))*spenso::projm(spenso::bis(4,spenso::d_3),spenso::bis(4,h11))";
        let elem_b = "spenso::gamma(spenso::bis(4,h10),spenso::bis(4,spenso::d_3))*spenso::projm(spenso::bis(4,spenso::d_3),spenso::bis(4,h5))*spenso::gamma(spenso::bis(4,h2),spenso::bis(4,spenso::d_2))*spenso::projm(spenso::bis(4,spenso::d_2),spenso::bis(4,h11))";
        let elem_bad_free = "spenso::gamma(spenso::bis(4,h10),spenso::bis(4,spenso::d_2))";
        let elem_bad_free2 = "spenso::gamma(spenso::bis(4,h10),spenso::bis(4,spenso::d_3))";
        let mk_el = |val: &str| {
            mk_lines(&[json!({
                "id": "ge",
                "status": "ok",
                "keys": [{"r": 0, "k": 1, "value": "1"}],
                "keys_before_mass_identification": [{"r": 0, "k": 1, "value": "1"}],
                "elements": [{"value": [{"r": 0, "k": 2, "value": val}]}]
            })])
        };
        let opts_fwd = SameRecordsOptions {
            verify_mode: VerifyMode::Forward,
            keys_expectation: KeysExpectation::NonEmpty,
        };
        let r_el_ok = same_records_with(&mk_el(elem_a), &mk_el(elem_b), opts_fwd).unwrap();
        assert_eq!(r_el_ok["pass"], true);
        assert_eq!(r_el_ok["element_equal_by_value"], 1);
        assert_eq!(r_el_ok["element_equal_by_bytes"], 0);
        let r_el_free =
            same_records_with(&mk_el(elem_bad_free), &mk_el(elem_bad_free2), opts_fwd).unwrap();
        assert_eq!(r_el_free["pass"], false);
        // Root keys never accept dummy swaps.
        let mk_root = |val: &str| {
            mk_lines(&[json!({
                "id": "gr",
                "status": "ok",
                "keys": [{"r": 0, "k": 1, "value": val}],
                "keys_before_mass_identification": [{"r": 0, "k": 1, "value": val}]
            })])
        };
        let r_root_swap = same_records_with(&mk_root(elem_a), &mk_root(elem_b), opts_fwd).unwrap();
        assert_eq!(r_root_swap["pass"], false);
    }
}
