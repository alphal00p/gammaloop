//! ε-shifted RustRed families for analytic line powers (lane-stages/ep,
//! option (iii)): a cut graph whose line `e` carries `(−q_e²/μ²)^(−m_e ε)` is
//! the integral of its own graph with that line's power raised to
//! `n_e + m_e ε` — a RustRed presentation with `eps_units = m_e` on the line,
//! reachable through RustRed's canonical graph key (the DAG node of the
//! normalised topology). This module finds that presentation.

use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, Mutex};

use rustred::propagator::PresentationId;
use rustred::propagator::topology::{Fate, Normalised, PTopo, canonical, normalise};

use super::input::PGraph;
use crate::rustred_evaluation::p_data::PLibraryHandle;

/// The lookup of an ε-shifted cut graph.
#[derive(Clone, Debug)]
pub(crate) enum EpsLookup {
    /// The presentations of the DAG node (the first is used), the normalised
    /// topology's fate of every input line (in the order of `graph.lines`),
    /// the canonical line map and the node's canonical topology (its lines
    /// `(u, v, ε units)` in canonical order).
    Found {
        presentations: Vec<PresentationId>,
        fates: Vec<Fate>,
        line_map: Vec<u8>,
        canonical: PTopo,
    },
    /// The normalised graph is scaleless.
    Zero,
    /// No node of the library has this canonical key (hex).
    Missing(String),
    /// A case this lookup does not handle (named).
    Unsupported(&'static str),
}

/// GraphKey bytes → presentations of that node, per loaded library.
type KeyIndex = HashMap<Arc<[u8]>, Vec<PresentationId>>;

/// A value derived from one shared owner, cached for that owner only. The
/// owner is held WEAKLY and compared by allocation: the weak reference keeps
/// the allocation (not the value) alive, so a dropped owner's address cannot
/// be reused by another owner while it is cached, and a dropped owner never
/// matches (astra-impl-9 finding 12: the ε-family index was keyed by a raw
/// `Arc` address without retaining it; the 1-4 and 1-5 packages share 437
/// keys and not one presentation id).
pub(crate) struct OwnedCache<O, V> {
    entry: Mutex<Option<(std::sync::Weak<O>, Arc<V>)>>,
}

impl<O, V> OwnedCache<O, V> {
    pub(crate) const fn new() -> Self {
        Self {
            entry: Mutex::new(None),
        }
    }

    /// The cached value of `owner`, else `build(owner)` (then cached).
    pub(crate) fn get(&self, owner: &Arc<O>, build: impl FnOnce(&O) -> V) -> Arc<V> {
        let mut cached = self.entry.lock().unwrap_or_else(|poison| poison.into_inner());
        if let Some((weak, value)) = cached.as_ref()
            && weak.upgrade().is_some_and(|present| Arc::ptr_eq(&present, owner))
        {
            return Arc::clone(value);
        }
        let value = Arc::new(build(owner));
        *cached = Some((Arc::downgrade(owner), Arc::clone(&value)));
        value
    }
}

fn key_index(handle: &PLibraryHandle) -> Arc<KeyIndex> {
    static INDEX: OwnedCache<rustred::propagator::library::PLibrary, KeyIndex> = OwnedCache::new();
    INDEX.get(&handle.library, |library| {
        let mut index = KeyIndex::new();
        for presentation in library.presentations() {
            if let Some(node) = &presentation.node {
                index
                    .entry(Arc::clone(&node.graph_key))
                    .or_default()
                    .push(presentation.id);
            }
        }
        index
    })
}

/// The line slots of `presentation` that are lines of its node, in order: an
/// INDUCED presentation (a sector of a top) keeps the top's other lines as
/// slots outside its sector `mask`, so the node's i-th line is the i-th line
/// slot inside the mask, not slot i (astra-impl-9 finding 12: P4L_J2
/// presentation 5739 has sector slots [0,1,2,3,5,7,9,10]); every line slot
/// for any other kind.
pub(crate) fn sector_line_slots(presentation: &rustred::propagator::presentation::Presentation) -> Vec<usize> {
    let mask = match presentation.kind {
        rustred::propagator::presentation::PresentationKind::Induced { mask, .. } => mask,
        _ => u64::MAX,
    };
    presentation
        .slots
        .iter()
        .enumerate()
        .filter(|(index, slot)| matches!(slot, rustred::propagator::presentation::Slot::Line(_)) && (*index >= 64 || mask >> index & 1 == 1))
        .map(|(index, _)| index)
        .collect()
}

/// The ε-shifted family of `graph` with `marks` (line id → eps units).
pub(crate) fn find_eps_presentation(
    handle: &PLibraryHandle,
    graph: &PGraph,
    marks: &BTreeMap<i64, u8>,
) -> EpsLookup {
    let mut vertices = BTreeMap::<i64, u8>::new();
    let mut vertex = |v: i64| -> Option<u8> {
        let next = u8::try_from(vertices.len()).ok()?;
        Some(*vertices.entry(v).or_insert(next))
    };
    let (Some(s), Some(t)) = (vertex(graph.entry), vertex(graph.exit)) else {
        return EpsLookup::Unsupported("too many vertices");
    };
    let mut lines = Vec::with_capacity(graph.lines.len());
    for line in &graph.lines {
        if line.power < 1 {
            return EpsLookup::Unsupported("a line of power < 1");
        }
        let (Some(u), Some(v)) = (vertex(line.ends.0), vertex(line.ends.1)) else {
            return EpsLookup::Unsupported("too many vertices");
        };
        lines.push((u, v, marks.get(&line.id).copied().unwrap_or(0)));
    }
    let n = match u8::try_from(vertices.len()) {
        Ok(n) => n,
        Err(_) => return EpsLookup::Unsupported("too many vertices"),
    };
    let topology = PTopo::new(n, s, t, lines);
    match normalise(&topology) {
        Normalised::Zero => EpsLookup::Zero,
        Normalised::Trivial => EpsLookup::Unsupported("a trivial topology"),
        Normalised::Topo(normalised, fates) => {
            // A line carrying q alone is a factor `(−q²)^(−n)` of the result
            // (its power counts in the scale); a marked line never carries q.
            if fates.iter().any(|fate| matches!(fate, Fate::Contracted)) {
                return EpsLookup::Unsupported("a contracted line");
            }
            let (key, canon) = canonical(&normalised);
            match key_index(handle).get(key.as_bytes()) {
                Some(presentations) => EpsLookup::Found {
                    presentations: presentations.clone(),
                    fates,
                    canonical: canon.apply(&normalised),
                    line_map: canon.line_map,
                },
                None => EpsLookup::Missing(
                    key.as_bytes()
                        .iter()
                        .map(|b| format!("{b:02x}"))
                        .collect(),
                ),
            }
        }
    }
}

/// Coverage probe (`VAKINT_TEST_EP_PROBE_DUMPS=<dir>:..`, `*.record.txt`
/// below): for every cut graph of every dumped closure record and every line
/// that carries no external momentum, the ε-shifted families with that line at
/// `m = 1..4` units, and with two such lines at one unit each; counts found /
/// missing / zero / unsupported by remainder loop count.
#[cfg(test)]
mod probe {
    use std::collections::BTreeMap;

    use symbolica::atom::AtomCore;

    use super::*;
    use crate::symbols::S;

    #[test]
    fn eps_family_coverage_of_dumped_remainders() {
        let Some(directories) = std::env::var_os("VAKINT_TEST_EP_PROBE_DUMPS") else {
            eprintln!("VAKINT_TEST_EP_PROBE_DUMPS unset: skipped");
            return;
        };
        fn walk(directory: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
            for entry in std::fs::read_dir(directory).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    walk(&path, out);
                } else if path.to_string_lossy().ends_with(".record.txt") {
                    out.push(path);
                }
            }
        }
        let mut files = Vec::new();
        for directory in std::env::split_paths(&directories) {
            walk(&directory, &mut files);
        }
        files.sort();
        let vakint = crate::Vakint::new().unwrap();
        let handle = vakint.p_library().unwrap();
        eprintln!("library {}", handle.library.identity());
        let settings = crate::VakintSettings {
            epsilon_symbol: "gammalooprs::ε".into(),
            mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
            number_of_terms_in_epsilon_expansion: 3,
            use_dot_product_notation: true,
            n_cores: 1,
            ..Default::default()
        };
        // (loops, case) -> [found, missing, zero, unsupported]
        let mut counts = BTreeMap::<(usize, String), [usize; 4]>::new();
        let mut reasons = BTreeMap::<&'static str, usize>::new();
        let mut graphs = std::collections::BTreeSet::new();
        for path in &files {
            let value = crate::p_integral::FactorizedNumerator::from_text(
                &std::fs::read_to_string(path).unwrap(),
            )
            .unwrap();
            let Ok(cuts) =
                crate::p_integral::factorized::record_cut_graphs(&vakint, &settings, &value)
            else {
                continue;
            };
            for cut in cuts {
                if !graphs.insert(cut.to_canonical_string()) {
                    continue;
                }
                let Ok(graph) = PGraph::parse(cut.as_view()) else {
                    continue;
                };
                let candidates = graph
                    .lines
                    .iter()
                    .filter(|line| !line.momentum.contains_symbol(S.p))
                    .map(|line| line.id)
                    .collect::<Vec<_>>();
                let mut cases = Vec::new();
                for &line in &candidates {
                    for m in 1..=4u8 {
                        cases.push((format!("one line m={m}"), BTreeMap::from([(line, m)])));
                    }
                }
                for (i, &a) in candidates.iter().enumerate() {
                    for &b in &candidates[i + 1..] {
                        cases.push(("two lines m=1,1".to_owned(), BTreeMap::from([(a, 1), (b, 1)])));
                    }
                }
                for (case, marks) in cases {
                    let slot = match find_eps_presentation(&handle, &graph, &marks) {
                        EpsLookup::Found { .. } => 0,
                        EpsLookup::Missing(_) => 1,
                        EpsLookup::Zero => 2,
                        EpsLookup::Unsupported(reason) => {
                            *reasons.entry(reason).or_default() += 1;
                            3
                        }
                    };
                    counts.entry((graph.loops, case)).or_default()[slot] += 1;
                }
            }
        }
        eprintln!("EP_PROBE {} distinct cut graphs from {} records", graphs.len(), files.len());
        eprintln!("EP_PROBE unsupported reasons {reasons:?}");
        for ((loops, case), [found, missing, zero, unsupported]) in &counts {
            eprintln!(
                "EP_PROBE L={loops} {case}: found {found}, missing {missing}, zero {zero}, unsupported {unsupported}"
            );
        }
    }
}
/// The refusal text of [`eps_frame`] for a scaleless ε-shifted cut graph:
/// the term is zero (a massless graph without a scale, any ε-shifted powers).
pub(crate) const SCALELESS: &str = "the ε-shifted cut graph is scaleless";

/// The direct-lowering frame of an ε-shifted cut graph: `graph` with
/// `marks` (line id → eps units) on the presentation of its DAG node
/// ([`frame_on_presentation`]). `Err` names why no frame exists (missing
/// node, scaleless graph, a case not handled).
pub(crate) fn eps_frame(
    handle: &PLibraryHandle,
    graph: &PGraph,
    marks: &BTreeMap<i64, u8>,
) -> Result<crate::rustred_evaluation::p_lowering::CutFrame<'static>, String> {
    let (presentations, fates, line_map, canonical) = match find_eps_presentation(handle, graph, marks) {
        EpsLookup::Found {
            presentations,
            fates,
            line_map,
            canonical,
        } => (presentations, fates, line_map, canonical),
        EpsLookup::Zero => return Err(SCALELESS.to_owned()),
        EpsLookup::Missing(key) => {
            return Err(format!(
                "no ε-shifted family of the library for this graph (canonical key {key}; the library holds \
                 L + Σm up to its top loop count)"
            ));
        }
        EpsLookup::Unsupported(reason) => return Err(format!("ε-shifted family: {reason}")),
    };
    let presentation = handle.library.presentation(presentations[0]);
    frame_on_presentation(presentation, graph, &fates, &line_map, &canonical)
}

/// The most line-to-slot assignments [`slot_assignments`] returns (they
/// differ by automorphisms of the node; the first that admits a momentum map
/// is used).
const MAX_SLOT_ASSIGNMENTS: usize = 64;

/// The most search steps of [`slot_assignments`] (a refusal beyond it).
const MAX_SLOT_SEARCH_STEPS: usize = 1 << 22;

/// The assignments `a` of the node's canonical lines to the presentation's
/// sector slots (`a[c]` = the slot of canonical line `c`) under which every
/// line keeps its ε units and the slot momenta are conserved at every vertex
/// of `canonical` with some orientation of each line (`q` in at one external
/// vertex and out at the other). `identity_only`: the identity (`a[c] =
/// sector[c]`, the c-th sector slot) if it qualifies; otherwise every such
/// assignment in lexicographic order, at most [`MAX_SLOT_ASSIGNMENTS`]. A
/// frame exists only on such an
/// assignment: a map of the cut graph onto the slots carries its momentum
/// conservation over. The identity is not enough for an INDUCED presentation
/// (a sector of a top): canonical lines are sorted by their canonical
/// vertices, the sector slots by the top's slot order (astra-impl-9 finding
/// 12 / astra-impl-10, radial-only part: P4L_J2, P4L_LA4, P4L_J4 sectors of
/// the 1-4 and 1-5 packages have no conserving orientation in slot order).
/// `slots[s]` = (momentum over `(k_1, .., k_L, q)`, ε units) of sector slot
/// `sector[s]`.
pub(crate) fn slot_assignments(
    canonical: &PTopo,
    sector: &[usize],
    slots: &[(Vec<i64>, u8)],
    identity_only: bool,
) -> Result<Vec<Vec<usize>>, String> {
    let lines = canonical.lines.len();
    if sector.len() != lines || slots.len() != lines {
        return Err(format!(
            "the presentation's sector has {} line slots, the node {lines} lines",
            sector.len()
        ));
    }
    let width = slots.first().map_or(0, |(momentum, _)| momentum.len());
    if width == 0 || slots.iter().any(|(momentum, _)| momentum.len() != width) {
        return Err("sector slot momenta of different widths".to_owned());
    }
    let vertices = usize::from(canonical.n);
    let (s, t) = (usize::from(canonical.s), usize::from(canonical.t));
    let mut degree = vec![0usize; vertices];
    for &(u, v, _) in &canonical.lines {
        degree[usize::from(u)] += 1;
        degree[usize::from(v)] += 1;
    }
    // a complete vertex: internal 0, external ±q (the other external -it)
    let balanced = |vertex: usize, sum: &[i64], sums: &[Vec<i64>], open: &[usize]| -> bool {
        if vertex != s && vertex != t {
            return sum.iter().all(|x| *x == 0);
        }
        let q_only = sum[..width - 1].iter().all(|x| *x == 0) && sum[width - 1].abs() == 1;
        let other = if vertex == s { t } else { s };
        q_only && (open[other] > 0 || sums[other].iter().zip(sum).all(|(a, b)| *a == -*b))
    };
    struct Search<'a> {
        canonical: &'a PTopo,
        slots: &'a [(Vec<i64>, u8)],
        only: Option<&'a [usize]>,
        used: Vec<bool>,
        choice: Vec<usize>,
        sums: Vec<Vec<i64>>,
        open: Vec<usize>,
        found: Vec<Vec<usize>>,
        steps: usize,
    }
    fn walk(
        search: &mut Search<'_>,
        line: usize,
        balanced: &dyn Fn(usize, &[i64], &[Vec<i64>], &[usize]) -> bool,
    ) -> Result<(), String> {
        if search.found.len() >= MAX_SLOT_ASSIGNMENTS {
            return Ok(());
        }
        if line == search.canonical.lines.len() {
            // one entry per assignment (another orientation finds it again)
            if !search.found.contains(&search.choice) {
                search.found.push(search.choice.clone());
            }
            return Ok(());
        }
        let (u, v, units) = search.canonical.lines[line];
        let (u, v) = (usize::from(u), usize::from(v));
        let candidates: Vec<usize> = match search.only {
            Some(only) => vec![only[line]],
            None => (0..search.slots.len()).collect(),
        };
        for slot in candidates {
            if search.used[slot] || search.slots[slot].1 != units {
                continue;
            }
            // the global orientation flip is a symmetry: line 0 keeps its sign
            let signs: &[i64] = if line == 0 { &[1] } else { &[1, -1] };
            for &sign in signs {
                search.steps += 1;
                if search.steps > MAX_SLOT_SEARCH_STEPS {
                    return Err("the line-to-slot search exceeded its step bound".to_owned());
                }
                let momentum = search.slots[slot].0.clone();
                for (k, x) in momentum.iter().enumerate() {
                    search.sums[u][k] += sign * x;
                    search.sums[v][k] -= sign * x;
                }
                search.open[u] -= 1;
                search.open[v] -= 1;
                let ok = [u, v].iter().all(|&w| {
                    search.open[w] > 0 || balanced(w, &search.sums[w], &search.sums, &search.open)
                });
                if ok {
                    search.used[slot] = true;
                    search.choice.push(slot);
                    walk(search, line + 1, balanced)?;
                    search.choice.pop();
                    search.used[slot] = false;
                }
                search.open[u] += 1;
                search.open[v] += 1;
                for (k, x) in momentum.iter().enumerate() {
                    search.sums[u][k] -= sign * x;
                    search.sums[v][k] += sign * x;
                }
                if search.found.len() >= MAX_SLOT_ASSIGNMENTS {
                    return Ok(());
                }
            }
        }
        Ok(())
    }
    let identity = (0..lines).collect::<Vec<_>>();
    let mut search = Search {
        canonical,
        slots,
        only: identity_only.then_some(identity.as_slice()),
        used: vec![false; lines],
        choice: Vec::with_capacity(lines),
        sums: vec![vec![0i64; width]; vertices],
        open: degree,
        found: Vec::new(),
        steps: 0,
    };
    walk(&mut search, 0, &balanced)?;
    Ok(search.found.into_iter().map(|found| found.into_iter().map(|j| sector[j]).collect()).collect())
}

/// The direct-lowering frame of the cut graph `graph` on `presentation`, a
/// presentation of the DAG node whose canonical topology is `canonical`
/// (`fates` and `line_map` of the lookup: the normalised line of every graph
/// line and the canonical line of every normalised line). The caller's loop
/// momenta are mapped onto the presentation's `(k_1, .., k_L, q)` by the
/// integer map `T` with `T(head) = q` and `|det T| = 1` that sends every kept
/// line onto its slot up to sign (found over a basis of lines by trying every
/// sign), on the first assignment of canonical lines to sector slots
/// ([`slot_assignments`]) that admits one: the identity (the c-th sector
/// slot for canonical line c) when it does, else the first of the others
/// (they differ by the node's automorphisms, all of which give the same
/// integral).
pub(crate) fn frame_on_presentation(
    presentation: &rustred::propagator::presentation::Presentation,
    graph: &PGraph,
    fates: &[Fate],
    line_map: &[u8],
    canonical: &PTopo,
) -> Result<crate::rustred_evaluation::p_lowering::CutFrame<'static>, String> {
    use symbolica::atom::{AtomCore, AtomView};
    use symbolica::domains::rational::Rational;

    use crate::rustred_evaluation::p_data::PTop;
    use crate::rustred_evaluation::p_lowering::CutFrame;
    use crate::symbols::S;
    use rustred::propagator::presentation::Slot;

    let line_count = presentation
        .slots
        .iter()
        .take_while(|slot| matches!(slot, Slot::Line(_)))
        .count();
    let sector = sector_line_slots(presentation);
    let loops = usize::from(presentation.loops);
    if loops != graph.loops {
        return Err(format!(
            "the ε-family presentation has {loops} loops, the cut graph {}",
            graph.loops
        ));
    }
    if fates.len() != graph.lines.len() {
        return Err("a fate for every line of the cut graph".to_owned());
    }
    // the caller's basis: its loop momenta k(i) (sorted) and the head
    let mut labels = std::collections::BTreeSet::new();
    for line in &graph.lines {
        line.momentum.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == S.k
            {
                labels.insert(part.to_owned());
                return false;
            }
            true
        });
    }
    let labels = labels.into_iter().collect::<Vec<_>>();
    if labels.len() != loops {
        return Err(format!("{} loop momenta for {loops} loops", labels.len()));
    }
    let width = loops + 1;
    let vector = |momentum: &symbolica::atom::Atom| -> Result<Vec<i64>, String> {
        let mut v = vec![0i64; width];
        let expanded = momentum.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        for term in terms {
            let (scale, head) = match term {
                AtomView::Mul(product) => {
                    let factors = product.iter().collect::<Vec<_>>();
                    match factors.as_slice() {
                        [n @ AtomView::Num(_), v] | [v, n @ AtomView::Num(_)] => {
                            (i64::try_from(*n).map_err(|_| format!("a coefficient in {momentum}"))?, *v)
                        }
                        _ => return Err(format!("a nonlinear momentum {momentum}")),
                    }
                }
                other => (1, other),
            };
            let index = if head == graph.external.as_view() {
                loops
            } else {
                labels
                    .iter()
                    .position(|label| label.as_view() == head)
                    .ok_or_else(|| format!("an unknown momentum in {momentum}"))?
            };
            v[index] += scale;
        }
        Ok(v)
    };
    // the kept lines (canonical line, caller vector, power); the lines that
    // carried the head alone
    let mut kept_lines = Vec::new();
    let mut absorbed_power = 0i64;
    for (line, fate) in graph.lines.iter().zip(fates) {
        match fate.line() {
            Some(normalised) => {
                let Some(&c) = line_map.get(usize::from(normalised)) else {
                    return Err("a line beyond the canonical line map".to_owned());
                };
                if usize::from(c) >= sector.len() {
                    return Err("a line beyond the presentation's sector lines".to_owned());
                }
                kept_lines.push((usize::from(c), vector(&line.momentum)?, line.power));
            }
            None => absorbed_power += line.power,
        }
    }
    let mut sector_slots = Vec::with_capacity(sector.len());
    for &slot in &sector {
        if slot >= line_count {
            return Err("a line beyond the presentation's line slots".to_owned());
        }
        let Slot::Line(target) = &presentation.slots[slot] else {
            unreachable!("line slots come first");
        };
        if target.momentum.len() != width {
            return Err("a slot momentum of another width".to_owned());
        }
        sector_slots.push((target.momentum.clone(), target.eps_units));
    }
    let mut tried = Vec::new();
    for identity_only in [true, false] {
        for assignment in slot_assignments(canonical, &sector, &sector_slots, identity_only)? {
            if tried.contains(&assignment) {
                continue;
            }
            tried.push(assignment.clone());
            // slot powers (series-merged lines add) and the kept lines
            let mut powers = vec![0i64; line_count];
            let mut kept = Vec::with_capacity(kept_lines.len());
            for (c, caller, power) in &kept_lines {
                let slot = assignment[*c];
                powers[slot] += power;
                let Slot::Line(target) = &presentation.slots[slot] else {
                    unreachable!("line slots come first");
                };
                kept.push((caller.clone(), target.momentum.clone()));
            }
            let Some(t) = momentum_map(&kept, width)? else {
                continue;
            };
            let mut cut_momenta = ahash::AHashMap::new();
            for (i, label) in labels.iter().enumerate() {
                cut_momenta.insert(label.clone(), (0..width).map(|r| t[r][i].clone()).collect());
            }
            let mut head_vector = vec![Rational::zero(); width];
            head_vector[loops] = Rational::one();
            cut_momenta.insert(graph.external.clone(), head_vector);
            return Ok(CutFrame {
                top: PTop {
                    presentation: presentation.id,
                    line_count,
                    arity: presentation.slots.len(),
                },
                loops,
                cut_momenta,
                powers,
                head: graph.external.clone(),
                sigma: 1,
                // a line that carried the head alone is the factor 1/(q²)^n, and the
                // presentation normalises q·q = −1: (−1)^n
                factor: symbolica::atom::Atom::num(if absorbed_power % 2 == 0 { 1 } else { -1 }),
                rules: None,
                integral: format!("eps-family presentation {}", presentation.id.0),
                absorbed_power,
            });
        }
    }
    Err("no momentum map of the cut graph onto the ε-family presentation".to_owned())
}

/// The integer map `T` (rows: presentation coordinates, columns: caller
/// coordinates, both `(k_1, .., k_L, head|q)`) with `T(head) = q`, `|det T| =
/// 1` and `T(caller) = ±target` for every kept `(caller, target)`; `Ok(None)`
/// when no sign choice gives one; `Err` when the lines do not span.
fn momentum_map(
    kept: &[(Vec<i64>, Vec<i64>)],
    width: usize,
) -> Result<Option<Vec<Vec<symbolica::domains::rational::Rational>>>, String> {
    use symbolica::domains::rational::Rational;
    let as_rational = |v: &[i64]| v.iter().map(|x| Rational::from(*x)).collect::<Vec<_>>();
    // the rank of `rows` and (square input) the determinant
    let eliminate = |rows: &[Vec<Rational>]| -> (usize, Rational) {
        let mut m = rows.to_vec();
        let mut rank = 0;
        let mut det = Rational::one();
        for col in 0..width {
            if let Some(pivot) = (rank..m.len()).find(|&r| !m[r][col].is_zero()) {
                if pivot != rank {
                    m.swap(rank, pivot);
                    det = -det;
                }
                det = &det * &m[rank][col];
                for r in 0..m.len() {
                    if r != rank && !m[r][col].is_zero() {
                        let f = &m[r][col] / &m[rank][col];
                        for c in 0..width {
                            let sub = &f * &m[rank][c];
                            m[r][c] -= &sub;
                        }
                    }
                }
                rank += 1;
            } else {
                det = Rational::zero();
            }
        }
        (rank, det)
    };
    // T over the basis {head} ∪ lines; T(head) = q.
    let mut head = vec![0i64; width];
    head[width - 1] = 1;
    let mut basis = vec![(head.clone(), head.clone())];
    for (caller, target) in kept {
        let mut rows = basis.iter().map(|(c, _)| as_rational(c)).collect::<Vec<_>>();
        rows.push(as_rational(caller));
        if eliminate(&rows).0 == rows.len() {
            basis.push((caller.clone(), target.clone()));
        }
        if basis.len() == width {
            break;
        }
    }
    if basis.len() != width {
        return Err("the cut graph's lines do not span its momenta".to_owned());
    }
    // solve T · C = S for C = [basis callers], S = [± basis targets]
    let invert = |c: &[Vec<i64>]| -> Option<Vec<Vec<Rational>>> {
        // columns of C are the caller vectors: build the matrix rows
        let n = width;
        let mut a = (0..n)
            .map(|r| {
                let mut row = (0..n).map(|col| Rational::from(c[col][r])).collect::<Vec<_>>();
                row.extend((0..n).map(|k| if k == r { Rational::one() } else { Rational::zero() }));
                row
            })
            .collect::<Vec<_>>();
        for col in 0..n {
            let pivot = (col..n).find(|&r| !a[r][col].is_zero())?;
            a.swap(col, pivot);
            let p = a[col][col].clone();
            for v in a[col].iter_mut() {
                *v = &*v / &p;
            }
            for r in 0..n {
                if r != col && !a[r][col].is_zero() {
                    let f = a[r][col].clone();
                    for k in 0..2 * n {
                        let sub = &f * &a[col][k];
                        a[r][k] -= &sub;
                    }
                }
            }
        }
        Some(a.into_iter().map(|row| row[n..].to_vec()).collect())
    };
    let callers = basis.iter().map(|(c, _)| c.clone()).collect::<Vec<_>>();
    let inverse = invert(&callers).ok_or("a singular line basis")?;
    let free = width - 1; // the head's sign is fixed
    'signs: for signs in 0u32..(1 << free) {
        // T = S · C^{-1}: T[r][k] = Σ_j S[r][j] (C^{-1})[j][k]
        let target = |j: usize| -> Vec<i64> {
            let sign = if j == 0 || signs & (1 << (j - 1)) == 0 { 1 } else { -1 };
            basis[j].1.iter().map(|x| sign * x).collect()
        };
        let mut t = vec![vec![Rational::zero(); width]; width];
        for r in 0..width {
            for k in 0..width {
                let mut sum = Rational::zero();
                for (j, row) in inverse.iter().enumerate() {
                    sum += &(Rational::from(target(j)[r]) * &row[k]);
                }
                t[r][k] = sum;
            }
        }
        if t.iter().flatten().any(|x| !x.is_integer()) {
            continue;
        }
        // a change of the loop momenta of unit Jacobian only
        let (_, det) = eliminate(&t);
        if det != Rational::one() && det != -Rational::one() {
            continue;
        }
        let apply = |v: &[i64]| -> Vec<Rational> {
            (0..width)
                .map(|r| {
                    let mut sum = Rational::zero();
                    for (k, x) in v.iter().enumerate() {
                        sum += &(&t[r][k] * &Rational::from(*x));
                    }
                    sum
                })
                .collect()
        };
        for (caller, target) in kept {
            let image = apply(caller);
            let plus = as_rational(target);
            let minus = target.iter().map(|x| Rational::from(-x)).collect::<Vec<_>>();
            if image != plus && image != minus {
                continue 'signs;
            }
        }
        return Ok(Some(t));
    }
    Ok(None)
}

/// astra-impl-9 finding 12: library identity and the sector slots.
#[cfg(test)]
mod identity_tests {
    use std::sync::Arc;

    use super::{OwnedCache, sector_line_slots};

    /// The two-library reuse case (astra-impl-10 finding 9: legal address
    /// reuse is allowed once the cache has let go of the old owner). An index
    /// built for library A, A dropped, then a sequence of libraries with the
    /// same keys and other ids: at EVERY replacement the new library gets its
    /// own index (contents) and, while it lives, the same cached value
    /// (identity); a new allocation differs from the address of the owner
    /// whose WEAK reference the cache still holds (only that one: an address
    /// the cache has released may be reused).
    #[test]
    fn a_dropped_library_never_serves_its_index_to_another() {
        static CACHE: OwnedCache<Vec<(u32, u32)>, Vec<(u32, u32)>> = OwnedCache::new();
        let build = |library: &Vec<(u32, u32)>| library.clone();
        // the same keys, other local ids (as the 1-4 and 1-5 packages)
        let a = Arc::new(vec![(1, 10), (2, 20)]);
        let first = CACHE.get(&a, build);
        assert_eq!(*first, *a);
        assert!(Arc::ptr_eq(&first, &CACHE.get(&a, |_| unreachable!("rebuilt for the same library"))));
        let mut held = Arc::as_ptr(&a) as usize; // the owner whose weak reference is cached
        drop(a);
        for k in 0..64u32 {
            let b = Arc::new(vec![(1, 11 + k), (2, 21 + k)]);
            assert_ne!(Arc::as_ptr(&b) as usize, held, "the allocation of a still-referenced owner was reused");
            let index = CACHE.get(&b, build);
            assert_eq!(*index, *b, "another library got a stale index");
            assert!(
                Arc::ptr_eq(&index, &CACHE.get(&b, |_| unreachable!("rebuilt for the live library"))),
                "the live library's index is not the cached one"
            );
            held = Arc::as_ptr(&b) as usize;
        }
    }

    /// Every presentation of the loaded library: the sector line slots of an
    /// induced presentation are exactly the line slots inside its mask (the
    /// node's lines in order), of any other kind every line slot.
    #[test]
    fn sector_line_slots_follow_the_induced_mask() {
        use rustred::propagator::presentation::{PresentationKind, Slot};
        let vakint = crate::Vakint::new().unwrap();
        let handle = vakint.p_library().unwrap();
        let (mut induced, mut gapped) = (0usize, 0usize);
        for presentation in handle.library.presentations() {
            let lines = presentation
                .slots
                .iter()
                .enumerate()
                .filter(|(_, slot)| matches!(slot, Slot::Line(_)))
                .map(|(index, _)| index)
                .collect::<Vec<_>>();
            let sector = sector_line_slots(presentation);
            match presentation.kind {
                PresentationKind::Induced { mask, .. } => {
                    induced += 1;
                    let expected = lines.iter().copied().filter(|i| mask >> i & 1 == 1).collect::<Vec<_>>();
                    assert_eq!(sector, expected, "presentation {:?}", presentation.id);
                    if sector.iter().enumerate().any(|(i, slot)| i != *slot) {
                        gapped += 1;
                    }
                }
                _ => assert_eq!(sector, lines, "presentation {:?}", presentation.id),
            }
        }
        eprintln!("SECTOR induced presentations {induced}, with a gap in the sector {gapped}");
    }
}

/// astra-impl-9 finding 12 / astra-impl-10, radial-only part (R13-r12): the
/// canonical lines of a node go to the sector slots of its presentation by
/// momentum conservation and ε units, not by order.
#[cfg(test)]
mod slot_order_tests {
    use std::collections::BTreeMap;

    use rustred::propagator::topology::{Fate, PTopo};
    use symbolica::atom::Atom;
    use symbolica::function;

    use super::{eps_frame, frame_on_presentation, sector_line_slots, slot_assignments};
    use crate::p_integral::input::{PGraph, PLine};
    use crate::symbols::S;

    /// The three sectors whose slot order has no conserving orientation
    /// (presentations 214 / 5739 P4L_J2, 112 / 4980 P4L_LA4, 120 / 5017 P4L_J4
    /// of the 1-4 / 1-5 packages, library.json): the node's canonical topology,
    /// its sector slots, their momenta over `(k_1, .., k_4, q)`, and the
    /// conserving slot order the reviewer found
    /// (reviews/astra-impl-10-probes/family/sector.log).
    #[allow(clippy::type_complexity)]
    fn sectors() -> Vec<(&'static str, PTopo, Vec<usize>, Vec<Vec<i64>>, Vec<usize>)> {
        let topo = |n: u8, lines: &[(u8, u8)]| PTopo::new(n, n - 2, n - 1, lines.iter().map(|&(u, v)| (u, v, 0)));
        vec![
            (
                "P4L_J2",
                topo(5, &[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)]),
                vec![0, 1, 2, 3, 5, 7, 9, 10],
                vec![
                    vec![1, 0, 0, 0, 0],
                    vec![0, 1, 0, 0, 0],
                    vec![0, 0, 1, 0, 0],
                    vec![0, 0, 0, 1, 0],
                    vec![0, 1, 0, -1, 0],
                    vec![1, 0, 1, 1, 0],
                    vec![0, 1, 1, 0, 1],
                    vec![1, -1, 0, 1, -1],
                ],
                vec![3, 5, 1, 7, 10, 9, 0, 2],
            ),
            (
                "P4L_LA4",
                topo(6, &[(0, 2), (0, 3), (0, 5), (1, 2), (1, 3), (1, 4), (2, 3), (2, 5), (3, 4)]),
                vec![0, 1, 2, 3, 5, 6, 7, 8, 10],
                vec![
                    vec![1, 0, 0, 0, 0],
                    vec![0, 1, 0, 0, 0],
                    vec![0, 0, 1, 0, 0],
                    vec![0, 0, 0, 1, 0],
                    vec![0, 0, 1, 0, 1],
                    vec![0, 1, 1, 1, 0],
                    vec![0, 0, 1, 1, 1],
                    vec![1, 1, 1, 1, 0],
                    vec![1, 1, 1, 1, 1],
                ],
                vec![0, 6, 8, 7, 3, 5, 1, 10, 2],
            ),
            (
                "P4L_J4",
                topo(6, &[(0, 2), (0, 3), (0, 5), (1, 2), (1, 3), (1, 5), (2, 3), (2, 4), (3, 4)]),
                vec![0, 3, 4, 5, 6, 7, 8, 9, 10],
                vec![
                    vec![1, 0, 0, 0, 0],
                    vec![0, 0, 0, 1, 0],
                    vec![1, 0, 1, 0, 0],
                    vec![1, -1, 0, 0, 0],
                    vec![0, 1, 1, 0, 0],
                    vec![0, 0, 1, -1, 0],
                    vec![0, 0, 0, 1, 1],
                    vec![0, 1, 1, 0, 1],
                    vec![0, 1, 0, 1, 1],
                ],
                vec![4, 5, 6, 7, 10, 9, 0, 3, 8],
            ),
        ]
    }

    /// Independent check (every orientation): the momentum `of_line[c]` of
    /// each canonical line is conserved at every vertex of `topo`, ±q at the
    /// external pair.
    fn conserves(topo: &PTopo, of_line: &[Vec<i64>]) -> bool {
        let width = of_line[0].len();
        (0u32..1 << topo.lines.len()).any(|signs| {
            let mut sums = vec![vec![0i64; width]; usize::from(topo.n)];
            for (c, &(u, v, _)) in topo.lines.iter().enumerate() {
                let sign = if signs >> c & 1 == 0 { 1 } else { -1 };
                for (k, x) in of_line[c].iter().enumerate() {
                    sums[usize::from(u)][k] += sign * x;
                    sums[usize::from(v)][k] -= sign * x;
                }
            }
            sums.iter().enumerate().all(|(vertex, sum)| {
                let external = vertex == usize::from(topo.s) || vertex == usize::from(topo.t);
                sum[..width - 1].iter().all(|x| *x == 0) && sum[width - 1].abs() == i64::from(external)
            })
        })
    }

    /// The slot order (the old assignment) conserves nothing; the search's
    /// assignments are bijections onto the sector that conserve (checked
    /// independently), the reviewer's conserving order conserves too.
    #[test]
    fn induced_sector_slots_are_assigned_by_conservation_not_by_order() {
        for (name, topo, sector, momenta, reviewer) in sectors() {
            let slots = momenta.iter().map(|m| (m.clone(), 0u8)).collect::<Vec<_>>();
            let momentum_of = |slot: usize| momenta[sector.iter().position(|s| *s == slot).unwrap()].clone();
            assert!(!conserves(&topo, &momenta), "{name}: the slot order conserves");
            assert!(
                conserves(&topo, &reviewer.iter().map(|s| momentum_of(*s)).collect::<Vec<_>>()),
                "{name}: the reviewer's order"
            );
            assert!(slot_assignments(&topo, &sector, &slots, true).unwrap().is_empty(), "{name}: identity admitted");
            let found = slot_assignments(&topo, &sector, &slots, false).unwrap();
            assert!(!found.is_empty(), "{name}: no assignment");
            for assignment in &found {
                let mut sorted = assignment.clone();
                sorted.sort_unstable();
                assert_eq!(sorted, sector, "{name}: not a bijection onto the sector");
                let of_line = assignment.iter().map(|s| momentum_of(*s)).collect::<Vec<_>>();
                assert!(conserves(&topo, &of_line), "{name}: {assignment:?} does not conserve");
            }
            // ε units: a marked canonical line goes to the slot with its units
            let mut topo_marked = topo.clone();
            topo_marked.lines[0].2 = 1;
            let mut marked = slots.clone();
            let target = found[0][0];
            marked[sector.iter().position(|s| *s == target).unwrap()].1 = 1;
            let with_units = slot_assignments(&topo_marked, &sector, &marked, false).unwrap();
            assert!(!with_units.is_empty() && with_units.iter().all(|a| a[0] == target), "{name}: units");
            eprintln!("SLOT_ORDER {name}: {} conserving assignments, first {:?}", found.len(), found[0]);
        }
    }

    /// The canonical topology of a presentation's node from its graph key
    /// (`[1, n, colour x n, (u, v, k, units x k)...]`, the external pair of
    /// colour 1).
    fn node_topo(key: &[u8]) -> PTopo {
        assert_eq!(key[0], 1, "graph key version");
        let n = key[1];
        let colours = &key[2..2 + usize::from(n)];
        let external = (0..n).filter(|v| colours[usize::from(*v)] == 1).collect::<Vec<_>>();
        assert_eq!(external.len(), 2, "two external vertices");
        let mut lines = Vec::new();
        let mut i = 2 + usize::from(n);
        while i < key.len() {
            let (u, v, k) = (key[i], key[i + 1], usize::from(key[i + 2]));
            lines.extend(key[i + 3..i + 3 + k].iter().map(|&units| (u, v, units)));
            i += 3 + k;
        }
        PTopo::new(n, external[0], external[1], lines)
    }

    /// A routed p-integral graph of `topo` (line c = canonical line c,
    /// oriented u -> v): `k(j)` on the chords of a breadth-first tree from
    /// `s`, `p(1)` from `s` to `t` through the tree.
    fn routed(topo: &PTopo) -> PGraph {
        let n = usize::from(topo.n);
        let lines = &topo.lines;
        let loops = lines.len() + 1 - n;
        let width = loops + 1;
        // tree: parent line of each vertex
        let mut parent = vec![None::<usize>; n];
        let mut seen = vec![false; n];
        let mut queue = std::collections::VecDeque::from([usize::from(topo.s)]);
        seen[usize::from(topo.s)] = true;
        while let Some(x) = queue.pop_front() {
            for (c, &(u, v, _)) in lines.iter().enumerate() {
                let (u, v) = (usize::from(u), usize::from(v));
                let y = if u == x { v } else if v == x { u } else { continue };
                if !seen[y] {
                    seen[y] = true;
                    parent[y] = Some(c);
                    queue.push_back(y);
                }
            }
        }
        let mut flow = vec![vec![0i64; width]; lines.len()];
        // add `unit` flowing from x up to the root (the tree path), signed by
        // each line's orientation
        let up = |flow: &mut Vec<Vec<i64>>, mut x: usize, unit: usize, sign: i64| {
            while let Some(c) = parent[x] {
                let (u, v) = (usize::from(lines[c].0), usize::from(lines[c].1));
                let (from, to) = if v == x { (u, v) } else { (v, u) };
                // flow x -> from along line c
                flow[c][unit] += if from == u && to == v { -sign } else { sign };
                x = from;
            }
        };
        let tree = parent.iter().flatten().copied().collect::<Vec<_>>();
        let mut chord = 0;
        for (c, &(u, v, _)) in lines.iter().enumerate() {
            if tree.contains(&c) {
                continue;
            }
            // k(chord) from u to v on the chord, back v -> root -> u
            flow[c][chord] += 1;
            up(&mut flow, usize::from(v), chord, 1);
            up(&mut flow, usize::from(u), chord, -1);
            chord += 1;
        }
        assert_eq!(chord, loops);
        // p(1) from s (the root) to t: minus the path t -> root
        up(&mut flow, usize::from(topo.t), loops, -1);
        let external = function!(S.p, 1);
        let atom = |v: &[i64]| {
            let mut sum = Atom::Zero;
            for (j, x) in v.iter().enumerate() {
                let head = if j == loops { external.clone() } else { function!(S.k, (j + 1) as i64) };
                sum = sum + Atom::num(*x) * head;
            }
            sum
        };
        PGraph {
            lines: lines
                .iter()
                .enumerate()
                .map(|(c, &(u, v, _))| PLine {
                    id: c as i64,
                    ends: (i64::from(u), i64::from(v)),
                    momentum: atom(&flow[c]),
                    power: 1,
                })
                .collect(),
            external,
            entry: i64::from(topo.s),
            exit: i64::from(topo.t),
            loops,
        }
    }

    /// Every presentation of the loaded library (VAKINT_P_LIBRARY names a
    /// package, e.g. the 1-4 or 1-5 one; else the default library): its node's
    /// graph, routed independently, has a frame on it whose slot powers are
    /// the sector's (each line on its own slot), and the lookup of that graph
    /// (eps_frame, marks = the node's units) has a frame too. Counts the
    /// presentations whose slot order alone gives none.
    #[test]
    fn every_presentation_of_the_library_has_a_frame_on_its_own_node() {
        let vakint = crate::Vakint::new().unwrap();
        let handle = vakint.p_library().unwrap();
        let (mut checked, mut reordered) = (0usize, Vec::new());
        for presentation in handle.library.presentations() {
            let Some(node) = &presentation.node else { continue };
            let topo = node_topo(&node.graph_key);
            if topo.lines.len() + 1 < usize::from(topo.n) + 1 || usize::from(presentation.loops) != topo.lines.len() + 1 - usize::from(topo.n) {
                continue;
            }
            let graph = routed(&topo);
            let fates = (0..topo.lines.len()).map(|c| Fate::Kept(c as u8)).collect::<Vec<_>>();
            let line_map = (0..topo.lines.len() as u8).collect::<Vec<_>>();
            let frame = frame_on_presentation(presentation, &graph, &fates, &line_map, &topo)
                .unwrap_or_else(|error| panic!("presentation {}: {error}", presentation.id.0));
            let sector = sector_line_slots(presentation);
            for (slot, power) in frame.powers.iter().enumerate() {
                assert_eq!(*power, i64::from(sector.contains(&slot)), "presentation {} slot {slot}", presentation.id.0);
            }
            let slots = sector
                .iter()
                .map(|&s| match &presentation.slots[s] {
                    rustred::propagator::presentation::Slot::Line(line) => (line.momentum.clone(), line.eps_units),
                    _ => unreachable!(),
                })
                .collect::<Vec<_>>();
            if slot_assignments(&topo, &sector, &slots, true).unwrap().is_empty() {
                reordered.push(presentation.id.0);
            }
            let marks = topo
                .lines
                .iter()
                .enumerate()
                .filter(|(_, line)| line.2 > 0)
                .map(|(c, line)| (c as i64, line.2))
                .collect::<BTreeMap<_, _>>();
            eps_frame(&handle, &graph, &marks)
                .unwrap_or_else(|error| panic!("lookup of the node of presentation {}: {error}", presentation.id.0));
            checked += 1;
        }
        assert!(checked > 0, "no presentation with a node");
        eprintln!(
            "SLOT_ORDER library {}: {checked} presentations framed, {} only by a reordered assignment {reordered:?}",
            handle.library.identity(),
            reordered.len()
        );
    }
}
