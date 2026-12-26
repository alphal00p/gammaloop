//! The index-model layouts of the writer.
//!
//! With [`IndexLayout`] the writer keeps the slots of the DECLARED gauge
//! factors as index spaces instead of writing them in components: one particle
//! per multiplet (or per component of the remaining expanded factors), every
//! group factor of a vertex term printed as a network of the declared heads
//! (the package's `T(a, i, j)` is `(T^a)_{ij}` with the row on the barred leg
//! and its `f` the structure constants of `[T^a, T^b] = i f^{abc} T^c`, i.e.
//! conventions (ii) and (iii): `T` of a factor `F` is printed `T<F>`, `f` is
//! `f<F>` (`epsA` for `W`), `dsym` is `d<F>`, `epsf` is `epsF` / `epsFb`,
//! `delta` is `delta[<space>]`). The colour heads of the component model are
//! NOT read here: nothing of their translation enters the networks.
//!
//! # The rows of a rule
//!
//! Per (store entry, leg class, coupling-order class) the distinct group
//! products of the rule's terms are put in the canonical order of their
//! canonical forms ([`crate::index_model::canon`]) and a maximal linearly
//! independent subset by exact value (every component of every declared slot,
//! the package's exact group values) is taken greedily: the rule's
//! DIRECTIONS; every product is re-expressed on them exactly. The rule is
//! written with one colour row per direction (`dir:<id>`, the id of the
//! direction in the writer's registry) and goes through the minimal form
//! ([`crate::rules_min`], which keeps colour rows as they are). [`finish`]
//! then reads the rule's coupling matrix on the coordinates (canonical Lorentz
//! monomial of the full split, monomial of the coupling's Laurent polynomial),
//! takes its exact rank over `Q(i)` and writes:
//!
//! * rank 1: ONE row, the combined network `sum_d alpha_d N_d`, label `null`,
//!   the couplings of the first direction;
//! * rank above 1, [`RowForm::Basis`]: one row per (direction, Lorentz column)
//!   with a non-null coupling, direction-major, then column order; each row has
//!   ONE coupling;
//! * rank above 1, [`RowForm::ExactRank`]: one row per pivot direction (greedy
//!   in direction order), the network `N_pivot + sum_d A_{d,pivot} N_d` over
//!   the other directions, the couplings of the pivot direction (an echelon
//!   factorisation on the coupling side whose rows are rows of the matrix
//!   itself, so every coupling is one the writer wrote; the block admits any
//!   exact basis).
//!
//! Labels: `lab(<id>)` (carrier 2), ids `1, 2, ...` over the rules in the order
//! of their names, then rows, unique in the model.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use symbolica::{
    atom::{AtomCore, AtomView},
    domains::rational::Rational,
};

use crate::{
    fields::{Chirality as PortChirality, FieldKind, FieldTable, Space},
    functional::{LabelKind, heads, label_factor, label_kind},
    groups::Rep,
    index_model::{
        Arg, Builtin, Chirality, ConcreteValues, Conjugate, Dim, Dual, ExplicitFactor,
        ExplicitNetwork, ExplicitTerm, Factor, Grading, Group, GroupHeads, GroupKind, Head,
        IndexModel, IndexSpace, Label, Network, OpenLabel, ParticleEntry, Qi, Row, RuleEntry,
        Tensor, Term, ValueTable,
        canon::{Declarations, canonical},
    },
    rules_min::{lorentz::split_structure, num::Q, poly},
    spec::Model,
    store::json::Json,
};

/// Which gauge factors are written as declared index spaces.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct IndexLayout {
    /// The declared factors (every other non-abelian factor is native or in
    /// components).
    pub declared: BTreeSet<String>,
}

/// The row form of a rule of rank above one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowForm {
    /// One row per (direction, Lorentz column).
    Basis,
    /// One row per pivot direction: exactly the rank.
    ExactRank,
    /// The default: the basis form where it has at most four rows, the exact-rank form otherwise.
    Default,
}

impl RowForm {
    /// The form's name in files and reports.
    pub fn name(self) -> &'static str {
        match self {
            RowForm::Basis => "basis",
            RowForm::ExactRank => "exact_rank",
            RowForm::Default => "default",
        }
    }
}

/// What the writer hands to [`finish`]: the registry of directions and the
/// declarations of the block.
#[derive(Clone, Debug)]
pub struct IndexPending {
    /// The declared factors.
    pub declared: BTreeSet<String>,
    /// The native colour factor, if any.
    pub native: Option<String>,
    /// The block without particles, gradings and rules.
    pub skeleton: IndexModel,
    /// The directions by id (canonical networks).
    pub directions: Vec<ExplicitNetwork>,
}

// ------------------------------------------------------------------------------ names

/// The name of the index space of a slot of factor `f` in representation `rep`.
pub fn space_name(f: &str, rep: &Rep) -> Option<String> {
    match rep {
        Rep::Adjoint => Some(format!("{f}.A")),
        Rep::Fundamental => Some(format!("{f}.F")),
        Rep::Antifundamental => Some(format!("{f}.Fbar")),
        _ => None,
    }
}

/// The declared heads of a factor `(generator, structure, dsym, (epsF, epsFb))`.
pub fn head_names(f: &str, n: usize) -> (String, String, Option<String>, Option<(String, String)>) {
    let structure = if f == "W" {
        "epsA".to_owned()
    } else {
        format!("f{f}")
    };
    let eps = if n == 2 {
        if f == "W" {
            Some(("epsF".to_owned(), "epsFb".to_owned()))
        } else {
            Some((format!("eps{f}F"), format!("eps{f}Fb")))
        }
    } else {
        None
    };
    let dsym = (n >= 3).then(|| format!("d{f}"));
    (format!("T{f}"), structure, dsym, eps)
}

fn dual(space: &str) -> String {
    if let Some(f) = space.strip_suffix(".Fbar") {
        format!("{f}.F")
    } else if let Some(f) = space.strip_suffix(".F") {
        format!("{f}.Fbar")
    } else {
        space.to_owned()
    }
}

/// The block's declarations: index spaces, groups, tensors, values,
/// conventions (particles, gradings and rules are added by [`finish`]).
pub fn skeleton(model: &Model, layout: &IndexLayout, native: Option<&str>) -> IndexModel {
    let mut b = IndexModel::default();
    for (k, v) in [
        (
            "matrix_slots",
            "(adjoint, row = barred leg, column = unbarred leg)",
        ),
        (
            "T_F",
            "sigma/2 (SU(2)); generalised Gell-Mann/2 (SU(3)); T_Fbar = -T_F^T",
        ),
        (
            "structure",
            "[T^a, T^b] = i f^{abc} T^c with T(a, row, column); f of SU(2) = eps^{abc}, eps^{123} = +1",
        ),
        ("dsym", "d^{abc} = 2 Tr(T^a {T^b, T^c})"),
        ("eps_F", "eps_12 = +1"),
        ("adjoint_basis", "cartesian"),
        ("chain", "column to row"),
        (
            "like_spinors",
            "the first leg of grassmann_order is the row, the second the column (none in this model)",
        ),
        (
            "origin",
            "the port's writer (feynkit-renorm writer, index layout) from the order loop's order-1 store",
        ),
    ] {
        b.conventions.insert(k.to_owned(), v.to_owned());
    }
    let mut groups = Vec::new();
    let mut values = BTreeMap::new();
    for fa in model.group().factors() {
        let name = fa.name().to_owned();
        if fa.is_abelian() {
            groups.push(Group {
                name,
                kind: GroupKind::U1,
                n: None,
                native: false,
                spaces: Some(BTreeMap::new()),
                heads: None,
            });
            continue;
        }
        let n = fa.n();
        if native == Some(name.as_str()) {
            groups.push(Group {
                name,
                kind: GroupKind::Su,
                n: Some(n as u64),
                native: true,
                spaces: None,
                heads: None,
            });
            continue;
        }
        if !layout.declared.contains(&name) {
            continue; // written in components
        }
        let (a, f, fb) = (
            format!("{name}.A"),
            format!("{name}.F"),
            format!("{name}.Fbar"),
        );
        b.index_spaces.push(IndexSpace {
            name: a.clone(),
            dim: Dim::Int((n * n - 1) as u64),
            dual: Dual::SelfDual,
            metric: None,
        });
        b.index_spaces.push(IndexSpace {
            name: f.clone(),
            dim: Dim::Int(n as u64),
            dual: Dual::Space(fb.clone()),
            metric: None,
        });
        b.index_spaces.push(IndexSpace {
            name: fb.clone(),
            dim: Dim::Int(n as u64),
            dual: Dual::Space(f.clone()),
            metric: None,
        });
        let (tn, sn, dn, en) = head_names(&name, n);
        let tensor = |tname: &str, slots: Vec<String>| Tensor {
            name: tname.to_owned(),
            slots,
            symmetric: Vec::new(),
            antisymmetric: Vec::new(),
            conjugate: None,
            orders: None,
            mass_dimension: None,
            group: Some(name.clone()),
        };
        let mut t = tensor(&tn, vec![a.clone(), fb.clone(), f.clone()]);
        t.conjugate = Some(Conjugate {
            tensor: tn.clone(),
            perm: vec![0, 2, 1],
            factor: Qi::one(),
        });
        b.tensors.push(t);
        values.insert(tn.clone(), ValueTable::Builtin(Builtin::GeneratorF));
        let mut s = tensor(&sn, vec![a.clone(); 3]);
        s.antisymmetric = vec![vec![0, 1, 2]];
        b.tensors.push(s);
        values.insert(sn.clone(), ValueTable::Builtin(Builtin::Structure));
        if let Some(dn) = &dn {
            let mut d = tensor(dn, vec![a.clone(); 3]);
            d.symmetric = vec![vec![0, 1, 2]];
            b.tensors.push(d);
            values.insert(dn.clone(), ValueTable::Builtin(Builtin::Dsym));
        }
        if let Some((e1, e2)) = &en {
            let mut x = tensor(e1, vec![f.clone(); 2]);
            x.antisymmetric = vec![vec![0, 1]];
            x.conjugate = Some(Conjugate {
                tensor: e2.clone(),
                perm: vec![0, 1],
                factor: Qi::one(),
            });
            b.tensors.push(x);
            let mut y = tensor(e2, vec![fb.clone(); 2]);
            y.antisymmetric = vec![vec![0, 1]];
            b.tensors.push(y);
            values.insert(e1.clone(), ValueTable::Builtin(Builtin::LeviCivitaF));
            values.insert(e2.clone(), ValueTable::Builtin(Builtin::LeviCivitaF));
        }
        groups.push(Group {
            name: name.clone(),
            kind: GroupKind::Su,
            n: Some(n as u64),
            native: false,
            spaces: Some(BTreeMap::from([
                ("A".to_owned(), a),
                ("F".to_owned(), f),
                ("Fbar".to_owned(), fb),
            ])),
            heads: Some(GroupHeads {
                generator: Some(tn),
                structure: Some(sn),
                dsym: dn,
                epsilon: en.map(|(x, y)| vec![x, y]),
            }),
        });
    }
    b.groups = Some(groups);
    if !values.is_empty() {
        b.values = Some(BTreeMap::from([(
            model.name().to_owned(),
            ConcreteValues {
                dimensions: BTreeMap::new(),
                tables: values,
            },
        )]));
    }
    b
}

// ------------------------------------------------------------------------------ products

/// The declared slots of the legs of a vertex class: label (canonical text)
/// -> (leg, slot among the leg's declared slots, space).
#[derive(Clone, Debug, Default)]
pub struct LegSlots {
    /// The map.
    pub map: HashMap<String, (u32, u32, String)>,
}

/// One product of declared group heads as an explicit network (coefficient
/// 1): `T`, `f`, `dsym`, `epsf`, `delta` of the declared factors, the leg
/// labels open, every other label summed. The spaces of `epsf` and of a
/// fundamental `delta` follow from the legs and from the partner occurrence of
/// each summed label.
///
/// # Errors
///
/// A head outside the five, a label that occurs other than twice, spaces that
/// cannot be resolved or disagree (each named).
pub fn product_network(
    model: &Model,
    factors: &[AtomView],
    legs: &LegSlots,
) -> Result<ExplicitNetwork, String> {
    let h = heads();
    // occurrences: (factor, position, label key)
    struct Fa {
        head: u8, // 0 T, 1 f, 2 dsym, 3 epsf, 4 delta
        factor: String,
        n: usize,
        labels: Vec<String>,
        fixed: Vec<Option<String>>,
        adjoint: bool,
    }
    let mut fas = Vec::new();
    for fa in factors {
        let AtomView::Fun(f) = fa else {
            return Err(format!("a group factor that is not a head: {fa}"));
        };
        let s = f.get_symbol();
        let args: Vec<AtomView> = f.iter().collect();
        let first = *args
            .first()
            .ok_or_else(|| format!("a head without arguments: {fa}"))?;
        let factor = label_factor(first).ok_or_else(|| format!("no gauge factor in {fa}"))?;
        let gf = model
            .group()
            .factor(&factor)
            .ok_or_else(|| format!("unknown factor {factor} in {fa}"))?;
        let labels: Vec<String> = args.iter().map(|a| a.to_canonical_string()).collect();
        let (a, fnd, fb) = (
            format!("{factor}.A"),
            format!("{factor}.F"),
            format!("{factor}.Fbar"),
        );
        let (head, fixed, adjoint) = if s == h.t {
            (0, vec![Some(a), Some(fb), Some(fnd)], false)
        } else if s == h.f {
            (1, vec![Some(a); 3], false)
        } else if s == h.dsym {
            (2, vec![Some(a); 3], false)
        } else if s == h.epsf {
            (3, vec![None; args.len()], false)
        } else if s == h.delta {
            if label_kind(first) == Some(LabelKind::Adjoint) {
                (4, vec![Some(a.clone()), Some(a)], true)
            } else {
                (4, vec![None, None], false)
            }
        } else {
            return Err(format!("a group head the index layout cannot write: {fa}"));
        };
        if labels.len() != fixed.len() {
            return Err(format!("arity of {fa}"));
        }
        fas.push(Fa {
            head,
            factor,
            n: gf.n(),
            labels,
            fixed,
            adjoint,
        });
    }
    // the space of every occurrence
    let mut occ: Vec<(usize, usize)> = Vec::new();
    let mut space: Vec<Option<String>> = Vec::new();
    let mut by_label: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, fa) in fas.iter().enumerate() {
        for (p, lab) in fa.labels.iter().enumerate() {
            let k = occ.len();
            occ.push((i, p));
            let mut sp = fa.fixed[p].clone();
            if let Some((_, _, ls)) = legs.map.get(lab) {
                if let Some(x) = &sp
                    && x != ls
                {
                    return Err(format!(
                        "leg label {lab} of space {ls} in a slot of space {x}"
                    ));
                }
                sp = Some(ls.clone());
            }
            space.push(sp);
            by_label.entry(lab.clone()).or_default().push(k);
        }
    }
    for (lab, ks) in &by_label {
        let open = legs.map.contains_key(lab);
        if (open && ks.len() != 1) || (!open && ks.len() != 2) {
            return Err(format!(
                "label {lab} occurs {} times in a product of {} factors",
                ks.len(),
                fas.len()
            ));
        }
    }
    loop {
        let mut changed = false;
        for ks in by_label.values() {
            if ks.len() == 2 {
                let (x, y) = (ks[0], ks[1]);
                match (space[x].clone(), space[y].clone()) {
                    (Some(a), None) => {
                        space[y] = Some(dual(&a));
                        changed = true;
                    }
                    (None, Some(b)) => {
                        space[x] = Some(dual(&b));
                        changed = true;
                    }
                    (Some(a), Some(b)) if dual(&a) != b => {
                        return Err(format!("a summed label joins {a} and {b}"));
                    }
                    _ => {}
                }
            }
        }
        let mut base = 0;
        for fa in &fas {
            let ks: Vec<usize> = (base..base + fa.labels.len()).collect();
            base += fa.labels.len();
            if fa.head == 3 || (fa.head == 4 && !fa.adjoint) {
                let same = fa.head == 3;
                let known: Option<(usize, String)> =
                    ks.iter().find_map(|&k| space[k].clone().map(|s| (k, s)));
                if let Some((k0, s0)) = known {
                    for &k in &ks {
                        let want = if k == k0 || same {
                            s0.clone()
                        } else {
                            dual(&s0)
                        };
                        match &space[k] {
                            None => {
                                space[k] = Some(want);
                                changed = true;
                            }
                            Some(s) if *s != want => {
                                return Err(format!(
                                    "the slots of an epsf or delta disagree: {s} against {want}"
                                ));
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    if let Some(k) = space.iter().position(Option::is_none) {
        return Err(format!(
            "the space of label {} cannot be resolved",
            fas[occ[k].0].labels[occ[k].1]
        ));
    }
    // summed labels numbered by first occurrence
    let mut sums: HashMap<String, u32> = HashMap::new();
    let mut label = |lab: &String| -> Label {
        if let Some((leg, slot, _)) = legs.map.get(lab) {
            return Label::Open(OpenLabel {
                leg: *leg,
                slot: *slot,
            });
        }
        let n = sums.len() as u32 + 1;
        Label::Summed(*sums.entry(lab.clone()).or_insert(n))
    };
    let mut out = Vec::new();
    let mut base = 0;
    for fa in &fas {
        let sp: Vec<String> = (base..base + fa.labels.len())
            .map(|k| space[k].clone().expect("resolved"))
            .collect();
        base += fa.labels.len();
        let (tn, sn, dn, en) = head_names(&fa.factor, fa.n);
        let args: Vec<Label> = fa.labels.iter().map(&mut label).collect();
        let f = match fa.head {
            0 => ExplicitFactor {
                head: Head::Tensor(tn),
                args,
            },
            1 => ExplicitFactor {
                head: Head::Tensor(sn),
                args,
            },
            2 => ExplicitFactor {
                head: Head::Tensor(dn.ok_or_else(|| format!("no dsym in {}", fa.factor))?),
                args,
            },
            3 => {
                let (e1, e2) = en.ok_or_else(|| format!("no epsf in {}", fa.factor))?;
                let fund = format!("{}.F", fa.factor);
                ExplicitFactor {
                    head: Head::Tensor(if sp[0] == fund { e1 } else { e2 }),
                    args,
                }
            }
            _ => {
                if fa.adjoint {
                    ExplicitFactor {
                        head: Head::Delta(format!("{}.A", fa.factor)),
                        args,
                    }
                } else {
                    let fund = format!("{}.F", fa.factor);
                    let args = if sp[0] == fund {
                        args
                    } else {
                        vec![args[1], args[0]]
                    };
                    ExplicitFactor {
                        head: Head::Delta(fund),
                        args,
                    }
                }
            }
        };
        out.push(f);
    }
    Ok(ExplicitNetwork {
        terms: vec![ExplicitTerm {
            coef: Qi::one(),
            params: BTreeMap::new(),
            dims: Default::default(),
            factors: out,
        }],
    })
}

/// The declared slots of the legs of a class: for each leg its labels of the
/// declared factors, in slot order (leg one-based, slot zero-based).
pub fn leg_slots(
    table: &FieldTable,
    legs: &[(String, Vec<symbolica::atom::Atom>)],
    layout: &IndexLayout,
) -> Result<(LegSlots, Vec<symbolica::atom::Atom>), String> {
    let mut out = LegSlots::default();
    let mut open = Vec::new();
    for (j, (field, labels)) in legs.iter().enumerate() {
        let info = table.field(field).map_err(|e| e.to_string())?;
        let mut k = 0u32;
        for (lab, s) in labels.iter().zip(&info.slots) {
            let (Some(f), Some(rep)) = (&s.factor, &s.rep) else {
                continue;
            };
            if !layout.declared.contains(f) || matches!(s.space, Space::Flavour { .. }) {
                continue;
            }
            let sp = space_name(f, rep).ok_or_else(|| format!("{field}: slot of {f} {rep}"))?;
            out.map
                .insert(lab.to_canonical_string(), (j as u32 + 1, k, sp));
            open.push(lab.clone());
            k += 1;
        }
    }
    Ok((out, open))
}

// ------------------------------------------------------------------------------ exact linear algebra

/// A greedy maximal independent subset of `vectors` (in their order) and the
/// coordinates of every vector on it (exact over `Q(i)`).
pub fn directions(vectors: &[Vec<Qi>]) -> (Vec<usize>, Vec<Vec<Qi>>) {
    // echelon rows: (pivot column, row, its combination of chosen vectors)
    let mut ech: Vec<(usize, Vec<Qi>, Vec<Qi>)> = Vec::new();
    let mut chosen: Vec<usize> = Vec::new();
    let mut raw: Vec<Vec<Qi>> = Vec::new();
    for (vi, v) in vectors.iter().enumerate() {
        let mut r = v.clone();
        let mut comb: Vec<Qi> = vec![Qi::zero(); chosen.len()];
        for (piv, row, rc) in &ech {
            let c = r[*piv].clone();
            if c.is_zero() {
                continue;
            }
            for (x, y) in r.iter_mut().zip(row) {
                if !y.is_zero() {
                    *x = x.sub(&c.mul(y));
                }
            }
            for (k, y) in rc.iter().enumerate() {
                comb[k] = comb[k].add(&c.mul(y));
            }
        }
        match r.iter().position(|x| !x.is_zero()) {
            None => raw.push(comb),
            Some(piv) => {
                // r = v - sum comb_k chosen_k; normalise r so that r[piv] = 1
                let inv = r[piv].inv().expect("non-zero");
                let row: Vec<Qi> = r.iter().map(|x| x.mul(&inv)).collect();
                let mut rc: Vec<Qi> = comb.iter().map(|c| c.neg().mul(&inv)).collect();
                rc.push(inv.clone());
                // reduce the other echelon rows at this pivot (reduced form)
                for (_, orow, orc) in ech.iter_mut() {
                    let c = orow[piv].clone();
                    if c.is_zero() {
                        continue;
                    }
                    for (x, y) in orow.iter_mut().zip(&row) {
                        if !y.is_zero() {
                            *x = x.sub(&c.mul(y));
                        }
                    }
                    orc.push(Qi::zero());
                    for (k, y) in rc.iter().enumerate() {
                        orc[k] = orc[k].sub(&c.mul(y));
                    }
                }
                for (_, _, orc) in ech.iter_mut() {
                    orc.resize(chosen.len() + 1, Qi::zero());
                }
                ech.push((piv, row, rc));
                chosen.push(vi);
                let mut unit = vec![Qi::zero(); chosen.len()];
                unit[chosen.len() - 1] = Qi::one();
                raw.push(unit);
            }
        }
    }
    let k = chosen.len();
    let coords = raw
        .into_iter()
        .map(|mut c| {
            c.resize(k, Qi::zero());
            c
        })
        .collect();
    (chosen, coords)
}

/// [`directions`] over `GF(p)`: the group values of SU(3) are not rational
/// (`lambda_8` carries `1/sqrt(3)`), so the products are compared by value in
/// prime fields and only the COORDINATES (rational by the group's algebra) are
/// reconstructed ([`exact_coordinates`]).
pub fn directions_mod(
    field: &crate::exact::PrimeField,
    vectors: &[Vec<u64>],
) -> (Vec<usize>, Vec<Vec<u64>>) {
    let mut ech: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::new();
    let mut chosen: Vec<usize> = Vec::new();
    let mut raw: Vec<Vec<u64>> = Vec::new();
    for (vi, v) in vectors.iter().enumerate() {
        let mut r = v.clone();
        let mut comb: Vec<u64> = vec![0; chosen.len()];
        for (piv, row, rc) in &ech {
            let c = r[*piv];
            if c == 0 {
                continue;
            }
            for (x, y) in r.iter_mut().zip(row) {
                if *y != 0 {
                    *x = field.sub(*x, field.mul(c, *y));
                }
            }
            for (k, y) in rc.iter().enumerate() {
                comb[k] = field.add(comb[k], field.mul(c, *y));
            }
        }
        match r.iter().position(|x| *x != 0) {
            None => raw.push(comb),
            Some(piv) => {
                let inv = field.inv(r[piv]).expect("non-zero");
                let row: Vec<u64> = r.iter().map(|x| field.mul(*x, inv)).collect();
                let mut rc: Vec<u64> = comb.iter().map(|c| field.mul(field.neg(*c), inv)).collect();
                rc.push(inv);
                for (_, orow, orc) in ech.iter_mut() {
                    let c = orow[piv];
                    if c == 0 {
                        continue;
                    }
                    for (x, y) in orow.iter_mut().zip(&row) {
                        if *y != 0 {
                            *x = field.sub(*x, field.mul(c, *y));
                        }
                    }
                    orc.push(0);
                    for (k, y) in rc.iter().enumerate() {
                        orc[k] = field.sub(orc[k], field.mul(c, *y));
                    }
                }
                for (_, _, orc) in ech.iter_mut() {
                    orc.resize(chosen.len() + 1, 0);
                }
                ech.push((piv, row, rc));
                chosen.push(vi);
                let mut unit = vec![0; chosen.len()];
                unit[chosen.len() - 1] = 1;
                raw.push(unit);
            }
        }
    }
    let k = chosen.len();
    let coords = raw
        .into_iter()
        .map(|mut c| {
            c.resize(k, 0);
            c
        })
        .collect();
    (chosen, coords)
}

/// The directions of a set of products and the exact coordinates of every
/// product on them, from their values in several prime fields, each in both
/// embeddings of `i` (`values[g][v] = (plus, minus)` of vector `v` in field
/// `g`): the chosen set must be the same in every field and embedding, and the
/// coordinates are reconstructed as elements of `Q(i)` from the two
/// embeddings, equal in every field.
///
/// # Errors
///
/// A disagreement between fields or embeddings, or a coordinate beyond the
/// reconstruction bound (named).
pub fn exact_coordinates(
    fields: &[crate::exact::PrimeField],
    values: &[Vec<(Vec<u64>, Vec<u64>)>],
) -> Result<(Vec<usize>, Vec<Vec<Qi>>), String> {
    let mut result: Option<(Vec<usize>, Vec<Vec<Qi>>)> = None;
    for (g, field) in fields.iter().enumerate() {
        let plus: Vec<Vec<u64>> = values[g].iter().map(|(p, _)| p.clone()).collect();
        let minus: Vec<Vec<u64>> = values[g].iter().map(|(_, m)| m.clone()).collect();
        let (cp, xp) = directions_mod(field, &plus);
        let (cm, xm) = directions_mod(field, &minus);
        if cp != cm {
            return Err(format!(
                "the directions differ between the two embeddings of i: {cp:?} {cm:?}"
            ));
        }
        let mut coords = Vec::new();
        for (a, b) in xp.iter().zip(&xm) {
            let mut row = Vec::new();
            for (x, y) in a.iter().zip(b) {
                let (re, im) = field
                    .split_gaussian(*x, *y)
                    .map_err(|e| format!("a coordinate: {e}"))?;
                row.push(Qi::new(
                    field
                        .reconstruct(re)
                        .map_err(|e| format!("a coordinate: {e}"))?,
                    field
                        .reconstruct(im)
                        .map_err(|e| format!("a coordinate: {e}"))?,
                ));
            }
            coords.push(row);
        }
        match &result {
            None => result = Some((cp, coords)),
            Some(prev) if *prev == (cp.clone(), coords.clone()) => {}
            Some(_) => {
                return Err(
                    "the directions or their coordinates differ between two primes".to_owned(),
                );
            }
        }
    }
    result.ok_or_else(|| "no field".to_owned())
}

/// `(re, im)` pairs as elements of `Q(i)`.
pub fn qi_vector(v: &[(Rational, Rational)]) -> Vec<Qi> {
    v.iter()
        .map(|(re, im)| Qi::new(re.clone(), im.clone()))
        .collect()
}

fn q_to_qi(q: &Q) -> Qi {
    Qi::new(q.re.clone(), q.im.clone())
}

// ------------------------------------------------------------------------------ finish

/// One line of the rank table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RankLine {
    /// The rule.
    pub rule: String,
    /// Operator, role, loop order.
    pub operator: String,
    /// The rule's particles in leg order.
    pub particles: Vec<String>,
    /// The kinds of its legs (vector, fermion, scalar, ghost, source).
    pub kinds: Vec<String>,
    /// The exact rank over `Q(i)` on (canonical Lorentz monomial, coupling monomial).
    pub rank: usize,
    /// The directions (independent group products) of the rule.
    pub directions: usize,
    /// Rows in the basis form and in the exact-rank form (equal for rank 1: one).
    pub rows_basis: usize,
    /// Rows at the exact rank.
    pub rows_rank: usize,
    /// Distinct (row, canonical Lorentz monomial) pairs in each form.
    pub monomials_basis: usize,
    /// The same at the exact rank.
    pub monomials_rank: usize,
    /// Distinct canonical Lorentz monomials of the rule.
    pub monomials_rule: usize,
    /// Its label ids in the written form.
    pub labels: Vec<u64>,
}

/// The finished model: the document with its block, and the rank table.
#[derive(Clone, Debug)]
pub struct Finished {
    /// The document (format 2 with `extensions.hepkit_renorm.index_model`).
    pub document: Json,
    /// The rank table, one line per rule with declared slots.
    pub table: Vec<RankLine>,
}

fn coupling_polys(doc: &Json) -> Result<HashMap<String, poly::Poly>, String> {
    let mut out = HashMap::new();
    if let Some(Json::Array(cs)) = doc.get("couplings") {
        for c in cs {
            let (Some(Json::Str(n)), Some(Json::Str(e))) = (c.get("name"), c.get("expression"))
            else {
                return Err("a coupling without name or expression".into());
            };
            out.insert(n.clone(), poly::parse(e)?);
        }
    }
    Ok(out)
}

fn structures(doc: &Json) -> Result<HashMap<String, BTreeMap<String, Q>>, String> {
    let mut out = HashMap::new();
    if let Some(Json::Array(ls)) = doc.get("lorentz_structures") {
        for l in ls {
            let (Some(Json::Str(n)), Some(Json::Str(s))) = (l.get("name"), l.get("structure"))
            else {
                return Err("a Lorentz structure without name or text".into());
            };
            let split = split_structure(s)?;
            out.insert(
                n.clone(),
                split
                    .into_iter()
                    .map(|(m, c)| (format!("{m:?}"), c))
                    .collect(),
            );
        }
    }
    Ok(out)
}

fn strs(v: Option<&Json>) -> Vec<String> {
    match v {
        Some(Json::Array(a)) => a
            .iter()
            .filter_map(|x| match x {
                Json::Str(s) => Some(s.clone()),
                _ => None,
            })
            .collect(),
        _ => Vec::new(),
    }
}

fn to_network(net: &ExplicitNetwork) -> Result<Network, String> {
    let mut terms = Vec::new();
    for t in &net.terms {
        if !t.dims.is_one() {
            return Err("a closed delta loop in a written row".into());
        }
        let mut factors = Vec::new();
        for f in &t.factors {
            factors.push(Factor {
                head: f.head.clone(),
                args: f
                    .args
                    .iter()
                    .map(|a| match a {
                        Label::Open(o) => Arg::Leg {
                            leg: o.leg,
                            nth: None,
                        },
                        Label::Summed(n) => Arg::Sum(*n),
                    })
                    .collect(),
            });
        }
        terms.push(Term {
            coef: t.coef.clone(),
            params: t.params.clone(),
            factors,
        });
    }
    Ok(Network { terms })
}

fn combine(
    decl: &Declarations,
    parts: &[(Qi, &ExplicitNetwork)],
) -> Result<ExplicitNetwork, String> {
    let mut sum = ExplicitNetwork::default();
    for (c, n) in parts {
        if c.is_zero() {
            continue;
        }
        for t in &n.terms {
            let mut t = t.clone();
            t.coef = t.coef.mul(c);
            sum.terms.push(t);
        }
    }
    Ok(canonical(decl, &sum)
        .map_err(|e| e.to_string())?
        .to_explicit())
}

fn leg_kind(info: &crate::fields::FieldInfo) -> &'static str {
    match info.kind {
        FieldKind::Gauge => "vector",
        FieldKind::Fermion | FieldKind::FermionBar => "fermion",
        FieldKind::Scalar | FieldKind::ScalarConj => "scalar",
        FieldKind::Ghost | FieldKind::Antighost => "ghost",
        FieldKind::Source => "source",
        FieldKind::Auxiliary => "auxiliary",
    }
}

/// The written rows of one rule (before labels): (colour text, network,
/// coupling row), the rank and the counts of the table.
struct Rows {
    rows: Vec<(String, ExplicitNetwork, Vec<Option<String>>)>,
    line: RankLine,
}

#[allow(clippy::too_many_arguments)]
fn rule_rows(
    name: &str,
    rule: &Json,
    pending: &IndexPending,
    decl: &Declarations,
    polys: &HashMap<String, poly::Poly>,
    lor: &HashMap<String, BTreeMap<String, Q>>,
    form: RowForm,
    kinds: Vec<String>,
) -> Result<Rows, String> {
    let colours = strs(rule.get("color_structures"));
    let lnames = strs(rule.get("lorentz_structures"));
    let matrix: Vec<Vec<Option<String>>> = match rule.get("couplings") {
        Some(Json::Array(rows)) => rows
            .iter()
            .map(|r| match r {
                Json::Array(c) => c
                    .iter()
                    .map(|x| match x {
                        Json::Str(s) => Some(s.clone()),
                        _ => None,
                    })
                    .collect(),
                _ => Vec::new(),
            })
            .collect(),
        _ => return Err(format!("{name}: no couplings")),
    };
    // (native colour text, direction id) per row
    let mut parsed: Vec<(String, usize)> = Vec::new();
    for c in &colours {
        let (ufo, tag) = match c.rsplit_once('|') {
            Some((u, t)) => (u.to_owned(), t),
            None => ("1".to_owned(), c.as_str()),
        };
        let id: usize = tag
            .strip_prefix("dir:")
            .and_then(|x| x.parse().ok())
            .ok_or_else(|| format!("{name}: colour row {c} is not a direction"))?;
        parsed.push((ufo, id));
    }
    // the directions in order of first appearance
    let mut dirs: Vec<usize> = Vec::new();
    for (_, d) in &parsed {
        if !dirs.contains(d) {
            dirs.push(*d);
        }
    }
    // per direction: its vector on (native colour, Lorentz monomial, coupling monomial)
    let mut coords: BTreeMap<(String, String, String), usize> = BTreeMap::new();
    let mut mrows: Vec<BTreeMap<usize, Qi>> = vec![BTreeMap::new(); dirs.len()];
    let mut row_monos: Vec<BTreeSet<String>> = Vec::new();
    for (r, crow) in matrix.iter().enumerate() {
        let di = dirs
            .iter()
            .position(|d| *d == parsed[r].1)
            .expect("a direction");
        let mut monos = BTreeSet::new();
        for (c, g) in crow.iter().enumerate() {
            let Some(g) = g else { continue };
            let p = polys
                .get(g)
                .ok_or_else(|| format!("{name}: unknown coupling {g}"))?;
            let l = lor
                .get(&lnames[c])
                .ok_or_else(|| format!("{name}: unknown structure {}", lnames[c]))?;
            for (lm, lc) in l {
                monos.insert(lm.clone());
                for (pm, pc) in p {
                    let key = (parsed[r].0.clone(), lm.clone(), poly::mono_text(pm));
                    let n = coords.len();
                    let k = *coords.entry(key).or_insert(n);
                    let e = mrows[di].entry(k).or_insert_with(Qi::zero);
                    *e = e.add(&q_to_qi(lc).mul(&q_to_qi(pc)));
                }
            }
        }
        row_monos.push(monos);
    }
    let width = coords.len();
    let dense: Vec<Vec<Qi>> = mrows
        .iter()
        .map(|v| {
            let mut d = vec![Qi::zero(); width];
            for (k, x) in v {
                d[*k] = x.clone();
            }
            d
        })
        .collect();
    let (piv, co) = directions(&dense);
    let rank = piv.len();
    if rank == 0 {
        return Err(format!("{name}: the rule is zero"));
    }
    let ufos: BTreeSet<&String> = parsed.iter().map(|(u, _)| u).collect();
    if rank > 1 && ufos.iter().any(|u| *u != "1") {
        return Err(format!(
            "{name}: rank {rank} with native colour structures {ufos:?} (refused: label rows times a native colour structure)"
        ));
    }
    let net = |di: usize| -> &ExplicitNetwork { &pending.directions[dirs[di]] };
    let all_monos: BTreeSet<&String> = row_monos.iter().flatten().collect();
    // the basis form: one row per (direction, column); with rank above 1 every
    // direction has one format-2 row (no native colour)
    let mut basis = Vec::new();
    let mut monos_basis = 0;
    for (r, crow) in matrix.iter().enumerate() {
        let di = dirs
            .iter()
            .position(|d| *d == parsed[r].1)
            .expect("a direction");
        for (c, g) in crow.iter().enumerate() {
            if g.is_some() {
                let mut row = vec![None; crow.len()];
                row[c] = g.clone();
                basis.push((parsed[r].0.clone(), net(di).clone(), row));
                monos_basis += lor.get(&lnames[c]).map_or(0, |l| l.len());
            }
        }
    }
    // the exact-rank form: per pivot direction its network combination and its
    // format-2 rows (several only for native colour at rank 1)
    let mut exact = Vec::new();
    let mut monos_rank = 0;
    for (k, &p) in piv.iter().enumerate() {
        let parts: Vec<(Qi, &ExplicitNetwork)> = co
            .iter()
            .enumerate()
            .map(|(di, c)| (c[k].clone(), net(di)))
            .collect();
        let combined = combine(decl, &parts)?;
        for (r, crow) in matrix.iter().enumerate() {
            if parsed[r].1 == dirs[p] {
                exact.push((parsed[r].0.clone(), combined.clone(), crow.clone()));
                monos_rank += row_monos[r].len();
            }
        }
    }
    let rows = if rank == 1 {
        exact.clone()
    } else {
        match form {
            RowForm::Basis => basis.clone(),
            RowForm::ExactRank => exact.clone(),
            RowForm::Default if basis.len() <= 4 => basis.clone(),
            RowForm::Default => exact.clone(),
        }
    };
    Ok(Rows {
        rows,
        line: RankLine {
            rule: name.to_owned(),
            operator: rule
                .get("operator")
                .and_then(|x| match x {
                    Json::Str(s) => Some(s.clone()),
                    _ => None,
                })
                .unwrap_or_default(),
            particles: strs(rule.get("particles")),
            kinds,
            rank,
            directions: dirs.len(),
            rows_basis: if rank == 1 { 1 } else { basis.len() },
            rows_rank: rank,
            monomials_basis: if rank == 1 {
                all_monos.len()
            } else {
                monos_basis
            },
            monomials_rank: if rank == 1 {
                all_monos.len()
            } else {
                monos_rank
            },
            monomials_rule: all_monos.len(),
            labels: Vec::new(),
        },
    })
}

/// The finished document of an index layout in row form `form`: every rule with
/// declared slots written with its rows (label rows `lab(<id>)` for rank above
/// 1), and the block `extensions.hepkit_renorm.index_model` with particles,
/// gradings (hypercharge `Y`, baryon and lepton number) and rules, emitted
/// through [`IndexModel::write`].
///
/// # Errors
///
/// A rule the layout cannot write (named).
pub fn finish(
    model: &Model,
    document: &Json,
    pending: &IndexPending,
    form: RowForm,
) -> Result<Finished, String> {
    let table = model.fields();
    let decl = Declarations::from_model(&pending.skeleton);
    let polys = coupling_polys(document)?;
    let lor = structures(document)?;
    let mut block = pending.skeleton.clone();
    // particles and gradings
    let particles = match document.get("particles") {
        Some(Json::Array(ps)) => ps.clone(),
        _ => return Err("no particles".into()),
    };
    let mut field_of: HashMap<String, String> = HashMap::new();
    let u1: Vec<String> = model
        .group()
        .factors()
        .iter()
        .filter(|f| f.is_abelian())
        .map(|f| f.name().to_owned())
        .collect();
    let su3: Vec<String> = model
        .group()
        .factors()
        .iter()
        .filter(|f| !f.is_abelian() && f.n() == 3)
        .map(|f| f.name().to_owned())
        .collect();
    let mut gy = Grading {
        name: "Y".into(),
        modulus: None,
        charges: BTreeMap::new(),
    };
    let mut gb = Grading {
        name: "baryon".into(),
        modulus: None,
        charges: BTreeMap::new(),
    };
    let mut gl = Grading {
        name: "lepton".into(),
        modulus: None,
        charges: BTreeMap::new(),
    };
    let lepton = |info: &crate::fields::FieldInfo| -> i64 {
        let coloured = info
            .slots
            .iter()
            .any(|s| s.factor.as_ref().is_some_and(|f| su3.contains(f)));
        if coloured {
            return 0;
        }
        match info.kind {
            FieldKind::Fermion => 1,
            FieldKind::FermionBar => -1,
            _ => 0,
        }
    };
    for p in &particles {
        let (Some(Json::Str(name)), Some(Json::Str(anti))) = (p.get("name"), p.get("antiname"))
        else {
            return Err("a particle without name".into());
        };
        let field = match p.get("multiplet").and_then(|m| m.get("name")) {
            Some(Json::Str(f)) => f.clone(),
            _ => return Err(format!("{name}: no multiplet.name")),
        };
        field_of.insert(name.clone(), field.clone());
        let code = match p.get("pdg_code") {
            Some(Json::Int(c)) => *c,
            _ => 0,
        };
        if code < 0 && name != anti {
            continue; // the partner's entry covers it
        }
        let info = table.field(&field).map_err(|e| e.to_string())?;
        let mut slots = Vec::new();
        for s in &info.slots {
            if let (Some(f), Some(rep)) = (&s.factor, &s.rep)
                && pending.declared.contains(f)
            {
                slots.push(space_name(f, rep).ok_or_else(|| format!("{field}: slot {rep}"))?);
            }
        }
        let chirality = match (info.kind, info.chirality) {
            (FieldKind::Fermion | FieldKind::FermionBar, Some(PortChirality::Left)) => {
                Some(Chirality::L)
            }
            (FieldKind::Fermion | FieldKind::FermionBar, Some(PortChirality::Right)) => {
                Some(Chirality::R)
            }
            _ => None,
        };
        let source_of = match p.get("source_of") {
            Some(Json::Str(s)) => Some(s.clone()),
            _ => None,
        };
        block.particles.insert(
            name.clone(),
            ParticleEntry {
                slots,
                chirality,
                source_of,
                mass_dimension: None,
            },
        );
        // charges: a source carries minus the charges of its field
        let (src, base) = match (&info.source_of, info.is_source()) {
            (Some(of), true) => (true, table.field(of).map_err(|e| e.to_string())?),
            _ => (false, info),
        };
        let sign = if src { -1 } else { 1 };
        let y: Rational = u1
            .iter()
            .map(|f| base.charges.get(f).cloned().unwrap_or_default())
            .fold(Rational::from(0), |a, b| a + b);
        let y = if src { -y } else { y };
        let mut bnum = Rational::from(0);
        for s in &base.slots {
            if s.factor.as_ref().is_some_and(|f| su3.contains(f)) {
                match s.rep {
                    Some(Rep::Fundamental) => bnum += &Rational::new(1, 3),
                    Some(Rep::Antifundamental) => bnum -= &Rational::new(1, 3),
                    _ => {}
                }
            }
        }
        let bnum = if src { -bnum } else { bnum };
        let lnum = sign * lepton(base);
        if !y.is_zero() {
            gy.charges.insert(name.clone(), y);
        }
        if !bnum.is_zero() {
            gb.charges.insert(name.clone(), bnum);
        }
        if lnum != 0 {
            gl.charges.insert(name.clone(), Rational::from(lnum));
        }
    }
    block.gradings = vec![gy, gb, gl];
    // rules
    let mut doc = document.clone();
    let rules = match document.get("vertex_rules") {
        Some(Json::Array(rs)) => rs.clone(),
        _ => return Err("no vertex_rules".into()),
    };
    let mut written: BTreeMap<String, (Rows, usize)> = BTreeMap::new();
    for (i, r) in rules.iter().enumerate() {
        let Some(Json::Str(name)) = r.get("name") else {
            return Err("a rule without name".into());
        };
        let colours = strs(r.get("color_structures"));
        let tagged = colours.iter().any(|c| c.contains("dir:"));
        let parts = strs(r.get("particles"));
        let declared_slots = parts.iter().any(|p| {
            block
                .particles
                .get(p)
                .map(|e| !e.slots.is_empty())
                .unwrap_or_else(|| {
                    // the antiparticle: its partner's entry
                    particles
                        .iter()
                        .find(|q| q.get("name") == Some(&Json::str(p)))
                        .and_then(|q| match q.get("antiname") {
                            Some(Json::Str(a)) => block.particles.get(a),
                            _ => None,
                        })
                        .is_some_and(|e| !e.slots.is_empty())
                })
        });
        if tagged != declared_slots {
            return Err(format!(
                "{name}: declared slots {declared_slots}, direction rows {tagged}"
            ));
        }
        if !tagged {
            continue;
        }
        let kinds: Vec<String> = parts
            .iter()
            .map(|p| {
                field_of
                    .get(p)
                    .and_then(|f| table.get(f))
                    .map_or("?", leg_kind)
                    .to_owned()
            })
            .collect();
        let rows = rule_rows(name, r, pending, &decl, &polys, &lor, form, kinds)?;
        written.insert(name.clone(), (rows, i));
    }
    // labels in the order of the rule names
    let mut next = 1u64;
    let mut new_rules = rules.clone();
    let mut lines = Vec::new();
    for (name, (rows, i)) in written.iter_mut() {
        let labelled = rows.line.rank > 1;
        let mut colour_rows = Vec::new();
        let mut entry_rows = Vec::new();
        for (ufo, net, _) in &rows.rows {
            if !labelled && !entry_rows.is_empty() {
                // rank 1: one network, the format-2 rows its native colour structures
                colour_rows.push(Json::Str(ufo.clone()));
                continue;
            }
            let label = labelled.then(|| {
                next += 1;
                next - 1
            });
            if let Some(l) = label {
                rows.line.labels.push(l);
                colour_rows.push(Json::Str(format!("lab({l})")));
            } else {
                colour_rows.push(Json::Str(ufo.clone()));
            }
            entry_rows.push(Row {
                label,
                network: to_network(net)?,
            });
        }
        block.rules.insert(
            name.clone(),
            RuleEntry {
                rank: entry_rows.len() as u64,
                rows: entry_rows,
            },
        );
        let couplings = Json::Array(
            rows.rows
                .iter()
                .map(|(_, _, c)| {
                    Json::Array(
                        c.iter()
                            .map(|x| x.as_ref().map_or(Json::Null, Json::str))
                            .collect(),
                    )
                })
                .collect(),
        );
        new_rules[*i].set("color_structures", Json::Array(colour_rows));
        new_rules[*i].set("couplings", couplings);
        lines.push(rows.line.clone());
    }
    doc.set("vertex_rules", Json::Array(new_rules));
    let value = block.write();
    let mut ext = doc
        .get("extensions")
        .and_then(|e| e.get("hepkit_renorm"))
        .cloned()
        .ok_or("no extensions.hepkit_renorm")?;
    ext.set("index_model", Json::from_serde(&value));
    let mut e = doc.get("extensions").cloned().unwrap_or_else(Json::object);
    e.set("hepkit_renorm", ext);
    doc.set("extensions", e);
    Ok(Finished {
        document: doc,
        table: lines,
    })
}

/// The writer's options of a named layout (coupling form, Feynman gauge, the
/// oracle's frozen stores' full objects split): `component` (the run's
/// component model, colour native, SU(2) in components), `multiplet` (SU(2)
/// and colour declared), `component_colour` (SU(2) in components, colour
/// declared), `fallback` (SU(2) declared, colour native).
///
/// # Errors
///
/// An unknown layout name.
pub fn layout_options(model: &Model, layout: &str) -> Result<super::WriterOptions, String> {
    let mut o = super::WriterOptions::couplings(model);
    o.split_full_objects = true;
    let (declared, native): (&[&str], super::NativeColour) = match layout {
        "component" => return Ok(o),
        "multiplet" => (&["G", "W"], super::NativeColour::None),
        "component_colour" => (&["G"], super::NativeColour::None),
        "fallback" => (&["W"], super::NativeColour::Auto),
        other => return Err(format!("unknown layout {other}")),
    };
    o.native_colour = native;
    o.index_layout = Some(IndexLayout {
        declared: declared.iter().map(|s| (*s).to_owned()).collect(),
    });
    Ok(o)
}

/// The port's form check on a finished document (the test of
/// `WrittenModel::check_hatted`: labelled rules are written already minimal):
/// the minimal form of the document is the document itself (`rules_min` run
/// again keeps no rule and no rule gets fewer Lorentz structures: the criterion
/// of the minimal form; it reads label rows as opaque colour rows, so it never
/// recombines them), and no rule of an evanescent operator (`evanescent`) has a
/// full slash. Returns the number of Lorentz structures of those rules and the
/// rules where `rules_min` would still take fewer couplings or terms on the
/// same number of structures (the exact-rank rows combine the couplings of the
/// directions: both forms keep the structures of the rule, so that `same_rule`
/// compares them; named, not a refusal).
///
/// # Errors
///
/// A rule that is not in its minimal form, or the evanescent check's refusal.
pub fn check_minimal(
    doc: &Json,
    evanescent: &BTreeSet<String>,
) -> Result<(usize, Vec<String>), String> {
    let again = crate::rules_min::minimise_document(doc).map_err(|e| e.to_string())?;
    if let Some((n, why)) = again.kept.first() {
        return Err(format!("rule {n} is not in minimal form: {why}"));
    }
    let mut fewer = Vec::new();
    for r in &again.rules {
        if r.after.0 < r.before.0 {
            return Err(format!(
                "rule {} is not in minimal form: (structures, couplings, terms) {:?} -> {:?}",
                r.name, r.before, r.after
            ));
        }
        if r.after != r.before {
            fewer.push(format!("{} {:?} -> {:?}", r.name, r.before, r.after));
        }
    }
    Ok((
        crate::rules_min::evanescent_structures(doc, evanescent)?,
        fewer,
    ))
}
