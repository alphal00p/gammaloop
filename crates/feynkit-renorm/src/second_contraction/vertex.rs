//! Vertex tensors from the COMPONENT model MJ, decomposed onto the multiplet rules' rows.
//!
//! For a multiplet rule with rows `t` (`Lrow_t = sum_col couplings[t][col] L_col`, the multiplet model's own format-2
//! keys) and every component tuple `c` of its legs (SU(2) component x colour component per leg), the component vertex
//! `V(c)` is the sum over the MJ rules on the same pairing key and component multiset, each relabelled onto the
//! multiplet leg order by `rigid_su2::rule_on_positions` (Lorentz canonical form, Grassmann sign) with its colour rows
//! split off and evaluated by [`super::colour`]; the exact linear solve `V(c) = sum_t G_t(c) Lrow_t` gives `G_t(c)`.
//! The pairing KEY: operator, role, loop order, the coupling-order multidegree and the multiset of FIELDS
//! (`multiplet.name`).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::atoms::AtomPool;
use super::colour::{ColourEval, MjReading, parse_colour};
use super::invariance::{LegSpace, check_invariance, decode, strides};
use super::num::{K, independent_columns, solve_left};
use super::tables::{Group, Rep, Tables};
use super::{Result, SecondError};
use crate::model_equivalence::{coupling_text, laurent_value};
use crate::rigid_su2::{ParticleRep, Su2Table, rule_on_positions};

fn model_err(s: impl Into<String>) -> SecondError {
    SecondError::Model(s.into())
}

/// One particle as the second contraction reads it.
#[derive(Clone, Debug)]
pub struct Particle {
    pub name: String,
    pub antiname: String,
    /// `multiplet.name`.
    pub field: String,
    pub space: LegSpace,
    /// The SU(2) component (MJ only; 0-based).
    pub su2_component: Option<usize>,
    pub odd: bool,
    pub spin: i64,
    pub ghost_number: i64,
    /// `representations` as written (U(1) charges included).
    pub representations: BTreeMap<String, String>,
}

/// The pairing key of a rule.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RuleKey {
    pub operator: String,
    pub role: String,
    pub loop_order: i64,
    pub orders: Vec<(String, i64)>,
    pub fields: Vec<String>,
}

impl RuleKey {
    pub fn text(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}",
            self.operator,
            self.role,
            self.loop_order,
            self.orders
                .iter()
                .map(|(o, k)| format!("{o}^{k}"))
                .collect::<Vec<_>>()
                .join(","),
            self.fields.join(",")
        )
    }
}

/// A model file read for the second contraction (MJ or a multiplet model).
pub struct ModelData {
    pub doc: Value,
    pub particles: BTreeMap<String, Particle>,
    pub lorentz: BTreeMap<String, String>,
    /// Coupling name -> the value text `rigid_su2` reads (Laurent block when present, order factors).
    pub couplings: BTreeMap<String, String>,
    pub coupling_orders: BTreeMap<String, Vec<(String, i64)>>,
    pub rules: BTreeMap<String, Value>,
    /// The table `rule_on_positions` reads (Grassmann parity of each particle).
    pub table: Su2Table,
    pub sha256: String,
}

fn coupling_maps(
    doc: &Value,
) -> Result<(
    BTreeMap<String, String>,
    BTreeMap<String, Vec<(String, i64)>>,
)> {
    let mut values = BTreeMap::new();
    let mut orders = BTreeMap::new();
    // The file's epsilon, read from the file; a named refusal of the declarations
    // (`ReservedSpelling`, `EpsilonDeclaration`, `DeclaredIndeterminate`) passes on, never swallowed
    let epsilon = crate::closed_list::declared(doc)
        .map_err(model_err)?
        .epsilon;
    for c in doc["couplings"]
        .as_array()
        .ok_or_else(|| model_err("no couplings"))?
    {
        let name = c["name"]
            .as_str()
            .ok_or_else(|| model_err("a coupling without name"))?;
        let expr = c["expression"]
            .as_str()
            .ok_or_else(|| model_err(format!("coupling {name} without an expression")))?;
        let read = match c.get("laurent").filter(|l| !l.is_null()) {
            None => format!("({})", coupling_text(expr)),
            Some(block) => laurent_value(block, expr, epsilon.as_deref())
                .map_err(|why| model_err(format!("coupling {name}: {why}")))?,
        };
        let mut s = format!("({read})");
        let mut ord = Vec::new();
        for o in c["orders"].as_array().into_iter().flatten() {
            let (Some(n), Some(k)) = (o[0].as_str(), o[1].as_i64()) else {
                return Err(model_err(format!("coupling {name}: unreadable orders {o}")));
            };
            s.push_str(&format!("*ord_{n}^({k})"));
            ord.push((n.to_owned(), k));
        }
        ord.sort();
        values.insert(name.to_owned(), s);
        orders.insert(name.to_owned(), ord);
    }
    Ok((values, orders))
}

fn rep_text(r: &str, what: &str) -> Result<Rep> {
    match r {
        "A" => Ok(Rep::Adjoint),
        "F" => Ok(Rep::Fundamental),
        "Fbar" => Ok(Rep::Antifundamental),
        other => Err(model_err(format!("{what}: representation {other:?}"))),
    }
}

impl ModelData {
    /// Reads a model file. `component`: MJ (SU(2) in components, colour native, `Su2Table` checked); otherwise a
    /// multiplet model (SU(2) and colour as slots, from `representations`).
    ///
    /// # Errors
    ///
    /// A missing or inconsistent datum, by name.
    pub fn read(text: &str, component: bool) -> Result<ModelData> {
        use sha2::{Digest, Sha256};
        let sha256 = format!("{:x}", Sha256::digest(text.as_bytes()));
        let doc: Value =
            serde_json::from_str(text).map_err(|e| model_err(format!("not JSON: {e}")))?;
        let table = if component {
            Su2Table::from_model(&doc).map_err(|e| model_err(e.to_string()))?
        } else {
            let mut particles = BTreeMap::new();
            for p in doc["particles"].as_array().into_iter().flatten() {
                let name = p["name"].as_str().unwrap_or_default().to_owned();
                particles.insert(
                    name.clone(),
                    ParticleRep {
                        field: p
                            .pointer("/multiplet/name")
                            .and_then(Value::as_str)
                            .unwrap_or(&name)
                            .to_owned(),
                        rep: None,
                        component: None,
                        slot: None,
                        antiname: p["antiname"].as_str().unwrap_or_default().to_owned(),
                        pdg: p["pdg_code"].as_i64().unwrap_or_default(),
                        odd: p["statistics"].as_str() == Some("fermionic"),
                    },
                );
            }
            Su2Table {
                factor: "W".into(),
                particles,
            }
        };
        let mut particles = BTreeMap::new();
        for p in doc["particles"]
            .as_array()
            .ok_or_else(|| model_err("no particles"))?
        {
            let name = p["name"]
                .as_str()
                .ok_or_else(|| model_err("a particle without name"))?
                .to_owned();
            let what = format!("particle {name}");
            let field = p
                .pointer("/multiplet/name")
                .and_then(Value::as_str)
                .ok_or_else(|| model_err(format!("{what}: no multiplet.name")))?
                .to_owned();
            let representations: BTreeMap<String, String> = p["representations"]
                .as_object()
                .into_iter()
                .flatten()
                .map(|(k, v)| (k.clone(), v.as_str().unwrap_or_default().to_owned()))
                .collect();
            let (su2, su2_component, colour) = if component {
                let r = table
                    .particle(&name)
                    .map_err(|e| model_err(e.to_string()))?;
                let colour = Rep::of_colour(p["color"].as_i64().unwrap_or(1))?;
                (r.rep.map(Rep::of_su2), r.component, colour)
            } else {
                let su2 = representations
                    .get("W")
                    .map(|r| rep_text(r, &what))
                    .transpose()?;
                let colour = representations
                    .get("G")
                    .map(|r| rep_text(r, &what))
                    .transpose()?;
                (su2, None, colour)
            };
            particles.insert(
                name.clone(),
                Particle {
                    name: name.clone(),
                    antiname: p["antiname"]
                        .as_str()
                        .ok_or_else(|| model_err(format!("{what}: no antiname")))?
                        .to_owned(),
                    field,
                    space: LegSpace { su2, colour },
                    su2_component,
                    odd: p["statistics"].as_str() == Some("fermionic"),
                    spin: p["spin"].as_i64().unwrap_or_default(),
                    ghost_number: p["ghost_number"].as_i64().unwrap_or_default(),
                    representations,
                },
            );
        }
        let lorentz: BTreeMap<String, String> = doc["lorentz_structures"]
            .as_array()
            .ok_or_else(|| model_err("no lorentz_structures"))?
            .iter()
            .map(|l| {
                (
                    l["name"].as_str().unwrap_or_default().to_owned(),
                    l["structure"].as_str().unwrap_or_default().to_owned(),
                )
            })
            .collect();
        let (couplings, coupling_orders) = coupling_maps(&doc)?;
        let mut rules = BTreeMap::new();
        for r in doc["vertex_rules"]
            .as_array()
            .ok_or_else(|| model_err("no vertex_rules"))?
        {
            let name = r["name"]
                .as_str()
                .ok_or_else(|| model_err("a rule without name"))?;
            if rules.insert(name.to_owned(), r.clone()).is_some() {
                return Err(model_err(format!("rule {name} twice")));
            }
        }
        Ok(ModelData {
            doc,
            particles,
            lorentz,
            couplings,
            coupling_orders,
            rules,
            table,
            sha256,
        })
    }

    pub fn particle(&self, name: &str) -> Result<&Particle> {
        self.particles
            .get(name)
            .ok_or_else(|| model_err(format!("unknown particle {name:?}")))
    }

    /// The particle a CLASS FIELD names: the particle of that name, else the one particle whose `multiplet.name` it is
    /// (FORMATS: a class leg carries the class field, e.g. `Ubar` for the particle `U~`).
    ///
    /// # Errors
    ///
    /// No particle or several, by name.
    pub fn particle_of_class_field(&self, field: &str) -> Result<&Particle> {
        if let Some(p) = self.particles.get(field) {
            return Ok(p);
        }
        let hits: Vec<&Particle> = self
            .particles
            .values()
            .filter(|p| p.field == field)
            .collect();
        match hits.as_slice() {
            [p] => Ok(p),
            [] => Err(model_err(format!(
                "no particle and no multiplet.name {field:?}"
            ))),
            _ => Err(model_err(format!(
                "several particles of multiplet.name {field:?}"
            ))),
        }
    }

    pub fn rule(&self, name: &str) -> Result<&Value> {
        self.rules
            .get(name)
            .ok_or_else(|| model_err(format!("unknown rule {name:?}")))
    }

    pub fn rule_particles(&self, rule: &Value) -> Vec<String> {
        rule["particles"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|p| p.as_str().unwrap_or_default().to_owned())
            .collect()
    }

    /// The pairing key of a rule.
    ///
    /// # Errors
    ///
    /// A rule whose couplings carry two orders maps, a missing field, by name.
    pub fn key(&self, rule: &Value) -> Result<RuleKey> {
        let name = rule["name"].as_str().unwrap_or_default();
        let get_s = |k: &str| -> Result<String> {
            rule[k]
                .as_str()
                .map(str::to_owned)
                .ok_or_else(|| model_err(format!("rule {name}: no {k}")))
        };
        let mut orders: BTreeSet<Vec<(String, i64)>> = BTreeSet::new();
        for c in rule["couplings"]
            .as_array()
            .into_iter()
            .flatten()
            .flat_map(|r| r.as_array().into_iter().flatten())
        {
            let Some(c) = c.as_str() else { continue };
            orders.insert(
                self.coupling_orders
                    .get(c)
                    .ok_or_else(|| model_err(format!("rule {name}: unknown coupling {c}")))?
                    .clone(),
            );
        }
        let [orders] = <[_; 1]>::try_from(orders.into_iter().collect::<Vec<_>>()).map_err(|v| {
            model_err(format!(
                "rule {name}: its couplings carry {} coupling-order maps (one is admitted)",
                v.len()
            ))
        })?;
        let mut fields = Vec::new();
        for p in self.rule_particles(rule) {
            fields.push(self.particle(&p)?.field.clone());
        }
        fields.sort();
        Ok(RuleKey {
            operator: get_s("operator")?,
            role: get_s("role")?,
            loop_order: rule["loop_order"]
                .as_i64()
                .ok_or_else(|| model_err(format!("rule {name}: no loop_order")))?,
            orders,
            fields,
        })
    }
}

/// A copy of `rule` with its colour rows replaced by `"1"` and only coupling row `row` kept (the Lorentz part of one
/// colour row).
fn lorentz_only(rule: &Value, row: usize) -> Result<Value> {
    let mut r = rule.clone();
    let name = rule["name"].as_str().unwrap_or_default();
    let couplings = rule["couplings"]
        .as_array()
        .ok_or_else(|| model_err(format!("rule {name}: no couplings")))?;
    let one = couplings
        .get(row)
        .ok_or_else(|| model_err(format!("rule {name}: no coupling row {row}")))?
        .clone();
    r["couplings"] = json!([one]);
    r["color_structures"] = json!(["1"]);
    Ok(r)
}

/// The first-match leg map of `rule_on_positions`: rule leg `k` -> position (0-based).
fn first_match(parts: &[String], positions: &[String]) -> Result<Vec<usize>> {
    let n = parts.len();
    let mut used = vec![false; n];
    let mut to = vec![0; n];
    for (k, p) in parts.iter().enumerate() {
        let j = (0..n)
            .find(|j| !used[*j] && positions[*j] == *p)
            .ok_or_else(|| {
                model_err(format!(
                    "particles {parts:?} are not the tuple {positions:?}"
                ))
            })?;
        used[j] = true;
        to[k] = j;
    }
    Ok(to)
}

/// The label rows of a multiplet rule (`None`: one row without label).
///
/// # Errors
///
/// A colour structure that is neither `"1"` (alone) nor `lab(<id>,dummy(<n>))`, by name.
pub fn label_rows(rule: &Value) -> Result<Vec<Option<i64>>> {
    let name = rule["name"].as_str().unwrap_or_default();
    let cs: Vec<&str> = rule["color_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|c| c.as_str().unwrap_or_default())
        .collect();
    if cs == ["1"] {
        return Ok(vec![None]);
    }
    let mut out = Vec::new();
    for c in &cs {
        let t: String = c.chars().filter(|x| !x.is_whitespace()).collect();
        // carrier 2: a labelled row is `lab(<id>)`, nothing else
        let parsed = t
            .strip_prefix("lab(")
            .and_then(|r| r.strip_suffix(')'))
            .and_then(|id| id.parse::<i64>().ok());
        let Some(id) = parsed else {
            return Err(model_err(format!(
                "multiplet rule {name}: colour structure {c:?} is neither \"1\" nor a label row lab(<id>) (carrier 2)"
            )));
        };
        if out.contains(&Some(id)) {
            return Err(model_err(format!(
                "multiplet rule {name}: label {id} twice"
            )));
        }
        out.push(Some(id));
    }
    if out.is_empty() {
        return Err(model_err(format!(
            "multiplet rule {name}: no colour structure"
        )));
    }
    Ok(out)
}

/// The vertex tensors of one multiplet rule: per row, the dense `G_t` over the legs' joint components.
#[derive(Clone, Debug)]
pub struct VertexTensors {
    pub rule: String,
    pub particles: Vec<String>,
    pub legs: Vec<LegSpace>,
    pub labels: Vec<Option<i64>>,
    /// `dense[t][flat]`, flat over `legs` (last leg fastest).
    pub dense: Vec<Vec<K>>,
    /// The MJ rules used, with the SU(2) tuples they served.
    pub mj_rules: BTreeSet<String>,
    /// SU(2) tuples (components per leg, 1-based in the output) without an MJ rule: zero.
    pub empty_su2_tuples: Vec<Vec<usize>>,
    /// SU(2) tuples where every row of the rule AND every MJ colour row vanish after the canonical form (a
    /// structural zero on both sides, e.g. a Lorentz structure that momentum conservation removes): zero.
    pub structural_zero_su2_tuples: Vec<Vec<usize>>,
    pub key: RuleKey,
}

/// Options of the decomposition (controls only).
#[derive(Clone, Copy, Debug, Default)]
pub struct VertexOptions {
    pub reading: MjReading,
}

/// Index of MJ rules by (key, sorted particle multiset).
pub struct MjIndex {
    pub by_key: BTreeMap<(RuleKey, Vec<String>), Vec<String>>,
    pub non_bd: BTreeSet<String>,
    /// Every rule with a key, `bd_*` included.
    pub all: BTreeSet<String>,
    /// Rules without a key (two coupling-order maps), with the reason.
    pub unkeyed: Vec<(String, String)>,
}

impl MjIndex {
    /// # Errors
    ///
    /// A rule without a key, by name.
    pub fn new(mj: &ModelData) -> Result<MjIndex> {
        let mut by_key: BTreeMap<(RuleKey, Vec<String>), Vec<String>> = BTreeMap::new();
        let mut non_bd = BTreeSet::new();
        let mut all = BTreeSet::new();
        let mut unkeyed = Vec::new();
        for (name, r) in &mj.rules {
            if !name.starts_with("bd_") {
                non_bd.insert(name.clone());
            }
            let key = match mj.key(r) {
                Ok(k) => k,
                Err(e) => {
                    unkeyed.push((name.clone(), e.to_string()));
                    continue;
                }
            };
            all.insert(name.clone());
            let mut parts = mj.rule_particles(r);
            parts.sort();
            by_key.entry((key, parts)).or_default().push(name.clone());
        }
        Ok(MjIndex {
            by_key,
            non_bd,
            all,
            unkeyed,
        })
    }
}

/// The MJ particle of `field` at SU(2) component `s` (`None` when the field has no SU(2) index: its one particle).
fn mj_particle<'a>(mj: &'a ModelData, field: &str, s: Option<usize>) -> Result<&'a str> {
    let hits: Vec<&Particle> = mj
        .particles
        .values()
        .filter(|p| p.field == field && p.su2_component == s)
        .collect();
    match hits.as_slice() {
        [p] => Ok(p.name.as_str()),
        [] => Err(model_err(format!(
            "MJ has no particle of field {field} at SU(2) component {s:?}"
        ))),
        _ => Err(model_err(format!(
            "MJ has several particles of field {field} at SU(2) component {s:?}"
        ))),
    }
}

/// Checks that a multiplet particle pairs with its MJ field: every MJ particle of the field has the same B and G
/// representations, spin, statistics and ghost number, and the W representation of the field.
fn check_particle_pairing(mp: &Particle, mj: &ModelData) -> Result<()> {
    let members: Vec<&Particle> = mj
        .particles
        .values()
        .filter(|p| p.field == mp.field)
        .collect();
    if members.is_empty() {
        return Err(model_err(format!(
            "multiplet particle {} has multiplet.name {} which is no MJ field",
            mp.name, mp.field
        )));
    }
    for p in members {
        let same_reps = ["B", "G", "W"]
            .iter()
            .all(|g| mp.representations.get(*g) == p.representations.get(*g));
        if !same_reps
            || p.odd != mp.odd
            || p.spin != mp.spin
            || p.ghost_number != mp.ghost_number
            || p.space != mp.space
        {
            return Err(model_err(format!(
                "multiplet particle {} ({:?}, spin {}, ghost {}, {}) does not pair with MJ particle {} ({:?}, spin \
                 {}, ghost {}, {})",
                mp.name,
                mp.representations,
                mp.spin,
                mp.ghost_number,
                mp.space.text(),
                p.name,
                p.representations,
                p.spin,
                p.ghost_number,
                p.space.text()
            )));
        }
    }
    Ok(())
}

/// The Lorentz vector of one rule relabelled onto positions: key -> value pieces.
pub(super) fn lorentz_vector(
    model: &ModelData,
    rule: &Value,
    row: usize,
    positions: &[String],
) -> Result<BTreeMap<String, Vec<String>>> {
    let r = lorentz_only(rule, row)?;
    rule_on_positions(
        &r,
        &model.lorentz,
        &model.couplings,
        &model.table,
        positions,
    )
    .map_err(|e| model_err(e.to_string()))
}

/// The decomposition of one multiplet rule (module documentation).
///
/// # Errors
///
/// Any refusal of the module, by name (rows dependent, a residual, an unknown rule or particle).
pub fn vertex_tensors(
    mm: &ModelData,
    rule_name: &str,
    mj: &ModelData,
    index: &MjIndex,
    tables: &Tables,
    pool: &mut AtomPool,
    opts: VertexOptions,
) -> Result<VertexTensors> {
    let rule = mm.rule(rule_name)?;
    let particles = mm.rule_particles(rule);
    let key = mm.key(rule)?;
    let labels = label_rows(rule)?;
    let mut legs = Vec::new();
    for p in &particles {
        let mp = mm.particle(p)?;
        check_particle_pairing(mp, mj)?;
        legs.push(mp.space);
    }
    let n = legs.len();
    let rows = labels.len();
    // the multiplet rows' Lorentz vectors
    let mrows: Vec<BTreeMap<String, Vec<String>>> = (0..rows)
        .map(|t| lorentz_vector(mm, rule, t, &particles))
        .collect::<Result<_>>()?;
    let dims: Vec<usize> = legs.iter().map(LegSpace::dim).collect();
    let total: usize = dims.iter().product();
    let st = strides(&dims);
    let mut dense = vec![vec![K::ZERO; total]; rows];
    let su2_dims: Vec<usize> = legs.iter().map(LegSpace::su2_dim).collect();
    let col_dims: Vec<usize> = legs.iter().map(LegSpace::colour_dim).collect();
    let su2_total: usize = su2_dims.iter().product();
    let col_total: usize = col_dims.iter().product();
    let mut mj_rules = BTreeSet::new();
    let mut empty_su2_tuples = Vec::new();
    let mut structural_zero_su2_tuples = Vec::new();
    for s_flat in 0..su2_total {
        let s = decode(s_flat, &su2_dims);
        // the MJ particles at this SU(2) tuple, in the multiplet leg order
        let mut positions = Vec::with_capacity(n);
        for (k, p) in particles.iter().enumerate() {
            let field = &mm.particle(p)?.field;
            let comp = legs[k].su2.map(|_| s[k]);
            positions.push(mj_particle(mj, field, comp)?.to_owned());
        }
        let mut sorted = positions.clone();
        sorted.sort();
        let Some(members) = index.by_key.get(&(key.clone(), sorted)) else {
            empty_su2_tuples.push(s.iter().map(|x| x + 1).collect());
            continue;
        };
        // every (MJ rule, colour row): its Lorentz vector and its colour evaluator on the multiplet leg order
        struct Row {
            lv: BTreeMap<String, Vec<String>>,
            colour: ColourEval,
        }
        let mut mrows_list: Vec<Row> = Vec::new();
        for m in members {
            mj_rules.insert(m.clone());
            let r = mj.rule(m)?;
            let parts = mj.rule_particles(r);
            let to = first_match(&parts, &positions)?;
            let map: Vec<usize> = to.iter().map(|j| j + 1).collect();
            let colours: Vec<&str> = r["color_structures"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|c| c.as_str().unwrap_or_default())
                .collect();
            let pos_colour: Vec<Option<Rep>> = positions
                .iter()
                .map(|p| mj.particle(p).map(|x| x.space.colour))
                .collect::<Result<_>>()?;
            for (i, c) in colours.iter().enumerate() {
                let prod = parse_colour(c)
                    .map_err(|e| model_err(format!("MJ rule {m}: {e}")))?
                    .relabelled(&map)?;
                let colour = ColourEval::new(prod, &pos_colour, opts.reading)
                    .map_err(|e| model_err(format!("MJ rule {m}: {e}")))?;
                let lv = lorentz_vector(mj, r, i, &positions)?;
                mrows_list.push(Row { lv, colour });
            }
        }
        // the value pieces on one verified basis
        let mut texts: Vec<&String> = Vec::new();
        for v in mrows.iter().chain(mrows_list.iter().map(|r| &r.lv)) {
            for pieces in v.values() {
                texts.extend(pieces.iter());
            }
        }
        let ids: Vec<usize> = texts
            .iter()
            .map(|t| pool.intern(t))
            .collect::<Result<_>>()?;
        let on = pool.on_basis(&ids)?;
        let coord_of: BTreeMap<&String, &Vec<K>> =
            texts.iter().copied().zip(on.coords.iter()).collect();
        // the dimensions: (Lorentz key, basis element)
        let mut keys: BTreeSet<&String> = BTreeSet::new();
        for v in mrows.iter().chain(mrows_list.iter().map(|r| &r.lv)) {
            keys.extend(v.keys());
        }
        let keys: Vec<&String> = keys.into_iter().collect();
        let nb = on.basis.len();
        let dimn = keys.len() * nb;
        let vectorise = |v: &BTreeMap<String, Vec<String>>| -> Result<Vec<K>> {
            let mut out = vec![K::ZERO; dimn];
            for (ki, k) in keys.iter().enumerate() {
                if let Some(pieces) = v.get(*k) {
                    for p in pieces {
                        for (b, x) in coord_of[p].iter().enumerate() {
                            if !x.is_zero() {
                                out[ki * nb + b] = out[ki * nb + b].add(x)?;
                            }
                        }
                    }
                }
            }
            Ok(out)
        };
        let lrow: Vec<Vec<K>> = mrows.iter().map(vectorise).collect::<Result<_>>()?;
        let pivots = independent_columns(&lrow)?;
        if pivots.is_empty() && lrow.iter().all(|r| r.iter().all(K::is_zero)) {
            // every row of the rule vanishes after the canonical form (momentum conservation): a STRUCTURAL zero,
            // admitted only when every MJ colour row on this tuple vanishes too (else refused below)
            let mut mj_zero = true;
            for r in &mrows_list {
                if vectorise(&r.lv)?.iter().any(|x| !x.is_zero()) {
                    mj_zero = false;
                }
            }
            if mj_zero {
                structural_zero_su2_tuples.push(s.iter().map(|x| x + 1).collect());
                continue;
            }
        }
        if pivots.len() < rows {
            return Err(SecondError::Check(format!(
                "multiplet rule {rule_name}: its {rows} rows' Lorentz parts are dependent after the canonical form \
                 (rank {}) (refused)",
                pivots.len()
            )));
        }
        let m: Vec<Vec<K>> = lrow
            .iter()
            .map(|r| pivots.iter().map(|p| r[*p]).collect())
            .collect();
        // per MJ row: h_i (coordinates on the rows at the pivots) and the residual vector r_i
        let mut h = Vec::new();
        let mut res = Vec::new();
        for r in &mrows_list {
            let v = vectorise(&r.lv)?;
            let vp: Vec<K> = pivots.iter().map(|p| v[*p]).collect();
            let hi = solve_left(&m, &vp)?;
            let mut ri = v.clone();
            for (t, ht) in hi.iter().enumerate() {
                if ht.is_zero() {
                    continue;
                }
                for d in 0..dimn {
                    if !lrow[t][d].is_zero() {
                        ri[d] = ri[d].sub(&ht.mul(&lrow[t][d])?)?;
                    }
                }
            }
            h.push(hi);
            res.push(ri);
        }
        // every colour tuple
        for c_flat in 0..col_total {
            let col = decode(c_flat, &col_dims);
            let cv: Vec<K> = mrows_list
                .iter()
                .map(|r| r.colour.value(&tables.su3, &col))
                .collect::<Result<_>>()?;
            // residual
            for d in 0..dimn {
                let mut acc = K::ZERO;
                for (i, ri) in res.iter().enumerate() {
                    if !cv[i].is_zero() && !ri[d].is_zero() {
                        acc = acc.add(&cv[i].mul(&ri[d])?)?;
                    }
                }
                if !acc.is_zero() {
                    return Err(SecondError::Check(format!(
                        "multiplet rule {rule_name}: MJ's vertex at SU(2) tuple {:?} (MJ rules {members:?}), colour \
                         tuple {col:?} is not a combination of the rule's rows: residual {acc} on Lorentz key {} \
                         (refused)",
                        s.iter().map(|x| x + 1).collect::<Vec<_>>(),
                        keys[d / nb]
                    )));
                }
            }
            let flat: usize = (0..n).map(|k| legs[k].join(s[k], col[k]) * st[k]).sum();
            for t in 0..rows {
                let mut g = K::ZERO;
                for (i, hi) in h.iter().enumerate() {
                    if !cv[i].is_zero() && !hi[t].is_zero() {
                        g = g.add(&cv[i].mul(&hi[t])?)?;
                    }
                }
                dense[t][flat] = g;
            }
        }
    }
    Ok(VertexTensors {
        rule: rule_name.to_owned(),
        particles,
        legs,
        labels,
        dense,
        mj_rules,
        empty_su2_tuples,
        structural_zero_su2_tuples,
        key,
    })
}

impl VertexTensors {
    /// Rigid invariance of every row under SU(2) and SU(3): the number of relations, or the first failure by name.
    ///
    /// # Errors
    ///
    /// An overflow.
    pub fn check_invariance(&self, tables: &Tables) -> Result<std::result::Result<usize, String>> {
        let mut total = 0;
        for (t, g) in self.dense.iter().enumerate() {
            match check_invariance(tables, &self.legs, g, &[Group::Su2, Group::Su3])? {
                Ok(n) => total += n,
                Err(f) => {
                    return Ok(Err(format!(
                        "multiplet rule {} row {} (label {:?}) not invariant: {} (MJ rules {:?})",
                        self.rule,
                        t + 1,
                        self.labels[t],
                        f.text(),
                        self.mj_rules
                    )));
                }
            }
        }
        Ok(Ok(total))
    }

    /// One JSON line per row (the deliverable `vertex_tensors.jsonl`): the non-zero entries with their component
    /// tuples (per leg `[su2, colour]`, 1-based).
    pub fn to_json_lines(&self) -> Vec<Value> {
        let dims: Vec<usize> = self.legs.iter().map(LegSpace::dim).collect();
        self.dense
            .iter()
            .enumerate()
            .map(|(t, g)| {
                let entries: Vec<Value> = g
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !v.is_zero())
                    .map(|(flat, v)| {
                        let tuple = decode(flat, &dims);
                        let comps: Vec<Value> = tuple
                            .iter()
                            .zip(&self.legs)
                            .map(|(c, l)| {
                                let (s, k) = l.split(*c);
                                json!([s + 1, k + 1])
                            })
                            .collect();
                        json!([comps, v.text()])
                    })
                    .collect();
                json!({
                    "rule": self.rule, "row": t + 1, "label": self.labels[t], "particles": self.particles,
                    "legs": self.legs.iter().map(|l| json!({"su2": l.su2.map(Rep::as_str), "colour": l.colour.map(Rep::as_str)})).collect::<Vec<_>>(),
                    "key": self.key.text(), "mj_rules": self.mj_rules, "structural_zero_su2_tuples": self.structural_zero_su2_tuples, "entries": entries,
                })
            })
            .collect()
    }
}
