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
    /// and the canonical line map.
    Found {
        presentations: Vec<PresentationId>,
        fates: Vec<Fate>,
        line_map: Vec<u8>,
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
/// `marks` (line id → eps units) on the presentation of its DAG node. The
/// caller's loop momenta are mapped onto the presentation's `(k_1, .., k_L, q)`
/// by the integer map `T` with `T(head) = q` that sends every kept line onto
/// its slot up to sign (found over a basis of lines by trying every sign;
/// unique up to the graph's automorphisms, all of which give the same
/// integral). `Err` names why no frame exists (missing node, scaleless graph,
/// a case not handled).
pub(crate) fn eps_frame(
    handle: &PLibraryHandle,
    graph: &PGraph,
    marks: &BTreeMap<i64, u8>,
) -> Result<crate::rustred_evaluation::p_lowering::CutFrame<'static>, String> {
    use symbolica::atom::{AtomCore, AtomView};
    use symbolica::domains::rational::Rational;

    use crate::rustred_evaluation::p_data::PTop;
    use crate::rustred_evaluation::p_lowering::CutFrame;
    use crate::symbols::S;
    use rustred::propagator::presentation::Slot;

    let (presentations, fates, line_map) = match find_eps_presentation(handle, graph, marks) {
        EpsLookup::Found {
            presentations,
            fates,
            line_map,
        } => (presentations, fates, line_map),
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
    // slot powers (series-merged lines add) and the kept lines
    let mut powers = vec![0i64; line_count];
    let mut absorbed_power = 0i64;
    let mut kept = Vec::new();
    for (line, fate) in graph.lines.iter().zip(&fates) {
        match fate.line() {
            Some(normalised) => {
                let Some(&slot) = sector.get(usize::from(line_map[usize::from(normalised)])) else {
                    return Err("a line beyond the presentation's sector lines".to_owned());
                };
                if slot >= line_count {
                    return Err("a line beyond the presentation's line slots".to_owned());
                }
                powers[slot] += line.power;
                let Slot::Line(target) = &presentation.slots[slot] else {
                    unreachable!("line slots come first");
                };
                kept.push((vector(&line.momentum)?, target.momentum.clone()));
            }
            None => absorbed_power += line.power,
        }
    }
    // T over the basis {head} ∪ lines; T(head) = q.
    let rank_of = |rows: &[Vec<Rational>]| -> usize {
        let mut m = rows.to_vec();
        let mut rank = 0;
        for col in 0..width {
            if let Some(pivot) = (rank..m.len()).find(|&r| !m[r][col].is_zero()) {
                m.swap(rank, pivot);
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
            }
        }
        rank
    };
    let as_rational = |v: &[i64]| v.iter().map(|x| Rational::from(*x)).collect::<Vec<_>>();
    let mut head = vec![0i64; width];
    head[loops] = 1;
    let mut basis = vec![(head.clone(), head.clone())];
    for (caller, target) in &kept {
        let mut rows = basis.iter().map(|(c, _)| as_rational(c)).collect::<Vec<_>>();
        rows.push(as_rational(caller));
        if rank_of(&rows) == rows.len() {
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
    let mut found = None;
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
        for (caller, target) in &kept {
            let image = apply(caller);
            let plus = as_rational(target);
            let minus = target.iter().map(|x| Rational::from(-x)).collect::<Vec<_>>();
            if image != plus && image != minus {
                continue 'signs;
            }
        }
        found = Some(t);
        break;
    }
    let t = found.ok_or("no momentum map of the cut graph onto the ε-family presentation")?;
    let mut cut_momenta = ahash::AHashMap::new();
    for (i, label) in labels.iter().enumerate() {
        cut_momenta.insert(label.clone(), (0..width).map(|r| t[r][i].clone()).collect());
    }
    let mut head_vector = vec![Rational::zero(); width];
    head_vector[loops] = Rational::one();
    cut_momenta.insert(graph.external.clone(), head_vector);
    Ok(CutFrame {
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
    })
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
