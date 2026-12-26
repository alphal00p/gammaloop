//! OUR OWN canonical form of networks.
//!
//! Per product: the built-in deltas are contracted (a delta with a summed label
//! is eliminated; a closed delta loop becomes a DIMENSION FACTOR, number or
//! symbol, kept apart from the `Q(i)` coefficient and the parameters; a delta
//! between two open labels is kept as a pairing, oriented on the byte-smaller
//! of its space and the dual); then the factors are ordered and their slots
//! permuted within their declared symmetric and antisymmetric subsets so that
//! the sequence of factor codes is lexicographically minimal, summed labels
//! being named in order of first appearance and open labels fixed (leg, slot).
//! Ties are searched exhaustively level by level (every tied state is
//! continued); two minimal paths of opposite sign give an exact zero. A sum is
//! canonicalised product by product, equal forms merged with their signs, zeros
//! dropped. No identity (Jacobi, completeness) is applied. Any declared tensor,
//! any number of slots, disconnected components and products without open slots
//! are handled. The hash is a sha256 over a canonical byte encoding of our own,
//! never a Symbolica print.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use sha2::{Digest, Sha256};

use super::explicit::{DimFactor, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Label, OpenLabel};
use super::schema::{Dim, Dual, IndexModel};
use super::{Head, Qi, Refusal, RefusalKind};

/// The largest number of tied states the search continues before it refuses
/// (`canon_overflow`).
pub const MAX_TIE_STATES: usize = 200_000;

/// The declared symmetry subsets of a tensor, `true` for antisymmetric.
pub type SymmetrySubsets = Vec<(Vec<usize>, bool)>;

/// What the canonical form reads of a model: slot spaces and symmetries of
/// the tensors, dimensions and duals of the spaces.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Declarations {
    /// tensor -> (slot spaces, symmetry subsets with `true` for antisymmetric).
    pub tensors: BTreeMap<String, (Vec<String>, SymmetrySubsets)>,
    /// space -> (dimension, dual).
    pub spaces: BTreeMap<String, (Dim, String)>,
}

impl Declarations {
    /// The declarations of a block.
    pub fn from_model(b: &IndexModel) -> Self {
        let tensors = b
            .tensors
            .iter()
            .map(|t| {
                let mut groups: Vec<(Vec<usize>, bool)> =
                    t.symmetric.iter().map(|s| (s.clone(), false)).collect();
                groups.extend(t.antisymmetric.iter().map(|s| (s.clone(), true)));
                (t.name.clone(), (t.slots.clone(), groups))
            })
            .collect();
        let spaces = b
            .index_spaces
            .iter()
            .map(|s| {
                let dual = match &s.dual {
                    Dual::SelfDual => s.name.clone(),
                    Dual::Space(d) => d.clone(),
                };
                (s.name.clone(), (s.dim.clone(), dual))
            })
            .collect();
        Self { tensors, spaces }
    }
}

/// A network in canonical form: terms sorted, merged, no zero term.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct CanonicalNetwork {
    /// The canonical terms.
    pub terms: Vec<ExplicitTerm>,
}

impl CanonicalNetwork {
    /// Whether the network is zero.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// The canonical byte encoding (our own; one line per term).
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = String::from("gamma5-canon/1\n");
        for t in &self.terms {
            out.push_str(&t.coef.to_text());
            out.push('|');
            for (p, k) in &t.params {
                out.push_str(&format!("{p}^{k};"));
            }
            out.push('|');
            out.push_str(&t.dims.number.to_string());
            for (s, k) in &t.dims.symbols {
                out.push_str(&format!(";{s}^{k}"));
            }
            out.push('|');
            for f in &t.factors {
                out.push_str(&f.to_string());
                out.push(';');
            }
            out.push('\n');
        }
        out.into_bytes()
    }

    /// sha256 (lower-case hex) of [`Self::to_bytes`].
    pub fn sha256(&self) -> String {
        Sha256::digest(self.to_bytes())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect()
    }

    /// The network as an [`ExplicitNetwork`].
    pub fn to_explicit(&self) -> ExplicitNetwork {
        ExplicitNetwork {
            terms: self.terms.clone(),
        }
    }
}

/// The canonical form of `net`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::canon::{Declarations, canonical};
/// use feynkit_renorm::index_model::{Dim, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Head, Label, OpenLabel, Qi};
///
/// let mut d = Declarations::default();
/// d.spaces.insert("G.A".into(), (Dim::Int(8), "G.A".into()));
/// d.tensors.insert("fG".into(), (vec!["G.A".into(); 3], vec![(vec![0, 1, 2], true)]));
/// let o = |l| Label::Open(OpenLabel { leg: l, slot: 0 });
/// let f = |a, b, c| ExplicitFactor { head: Head::Tensor("fG".into()), args: vec![a, b, c] };
/// let term = |c: i64, x| ExplicitTerm { coef: Qi::int(c), params: Default::default(), dims: Default::default(), factors: vec![x] };
/// // fG(a,b,c) + fG(b,a,c) = 0
/// let n = ExplicitNetwork { terms: vec![term(1, f(o(1), o(2), o(3))), term(1, f(o(2), o(1), o(3)))] };
/// assert!(canonical(&d, &n).unwrap().is_zero());
/// ```
pub fn canonical(decl: &Declarations, net: &ExplicitNetwork) -> Result<CanonicalNetwork, Refusal> {
    canonical_with_ties(decl, net).map(|(c, _)| c)
}

/// [`canonical`] and the largest tie set met.
pub fn canonical_with_ties(
    decl: &Declarations,
    net: &ExplicitNetwork,
) -> Result<(CanonicalNetwork, usize), Refusal> {
    canonical_impl(decl, net, &Knobs::default())
}

/// Test-only knobs: the sign dropped, the tie search cut to one path, one symmetry subset dropped.
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Knobs {
    /// Ignore the sign of antisymmetric permutations.
    pub drop_sign: bool,
    /// Continue only the first tied state.
    pub one_path: bool,
    /// Ignore the symmetry subsets of these tensors.
    pub drop_symmetry_of: BTreeSet<String>,
}

#[doc(hidden)]
pub fn canonical_impl(
    decl: &Declarations,
    net: &ExplicitNetwork,
    knobs: &Knobs,
) -> Result<(CanonicalNetwork, usize), Refusal> {
    let mut merged: Vec<ExplicitTerm> = Vec::new();
    let mut index: HashMap<(super::Monomial, DimFactor, Vec<ExplicitFactor>), usize> =
        HashMap::new();
    let mut ties = 0usize;
    for t in &net.terms {
        let (product, dims, negative, zero, tie) = canonical_product(decl, t, knobs)?;
        ties = ties.max(tie);
        if zero || t.coef.is_zero() {
            continue;
        }
        let coef = if negative {
            t.coef.neg()
        } else {
            t.coef.clone()
        };
        let dims = t
            .dims
            .mul(&dims)
            .ok_or_else(|| Refusal::new(RefusalKind::CanonOverflow, "dimension factor overflow"))?;
        let key = (t.params.clone(), dims.clone(), product.clone());
        match index.get(&key) {
            Some(&k) => merged[k].coef = merged[k].coef.add(&coef),
            None => {
                index.insert(key, merged.len());
                merged.push(ExplicitTerm {
                    coef,
                    params: t.params.clone(),
                    dims,
                    factors: product,
                });
            }
        }
    }
    merged.retain(|t| !t.coef.is_zero());
    merged.sort_by(|a, b| (&a.factors, &a.params, &a.dims).cmp(&(&b.factors, &b.params, &b.dims)));
    Ok((CanonicalNetwork { terms: merged }, ties))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum ArgCode {
    Open(OpenLabel),
    Old(u32),
    New,
}

type NodeCode = (u8, String, Vec<ArgCode>);

struct Node {
    kind: u8,
    name: String,
    args: Vec<Label>,
    perms: Vec<(Vec<usize>, bool)>,
}

fn perms_of(n: usize, groups: &[(Vec<usize>, bool)]) -> Vec<(Vec<usize>, bool)> {
    // every permutation of the slots within the subsets, with its sign on the
    // antisymmetric subsets
    let mut out: Vec<(Vec<usize>, bool)> = vec![((0..n).collect(), false)];
    for (subset, anti) in groups {
        let mut next = Vec::new();
        for (base, sign) in &out {
            for (p, odd) in permutations(subset.len()) {
                let mut q = base.clone();
                for (k, &pos) in subset.iter().enumerate() {
                    q[pos] = base[subset[p[k]]];
                }
                next.push((q, *sign ^ (*anti && odd)));
            }
        }
        out = next;
    }
    out
}

fn permutations(n: usize) -> Vec<(Vec<usize>, bool)> {
    let mut out = Vec::new();
    let mut p: Vec<usize> = (0..n).collect();
    fn rec(k: usize, p: &mut Vec<usize>, odd: bool, out: &mut Vec<(Vec<usize>, bool)>) {
        if k == p.len() {
            out.push((p.clone(), odd));
            return;
        }
        for i in k..p.len() {
            p.swap(k, i);
            rec(k + 1, p, odd ^ (i != k), out);
            p.swap(k, i);
        }
    }
    rec(0, &mut p, false, &mut out);
    out
}

/// A state of the search: the placed nodes and the names of the summed labels.
type StateKey = (Vec<bool>, BTreeMap<u32, u32>);

#[derive(Clone)]
struct State {
    placed: Vec<bool>,
    names: BTreeMap<u32, u32>,
    next: u32,
    negative: bool,
}

type Product = (Vec<ExplicitFactor>, DimFactor, bool, bool, usize);

/// Contracts the deltas of one product and finds its canonical factors.
/// Returns (factors, dimension factor, negative, zero, largest tie set).
fn canonical_product(
    decl: &Declarations,
    t: &ExplicitTerm,
    knobs: &Knobs,
) -> Result<Product, Refusal> {
    let ctx = || {
        format!(
            "product {}",
            ExplicitNetwork {
                terms: vec![t.clone()]
            }
        )
    };
    // checks: heads, arity, summed labels used twice
    let mut count: BTreeMap<u32, u32> = BTreeMap::new();
    for f in &t.factors {
        let n = match &f.head {
            Head::Tensor(name) => decl
                .tensors
                .get(name)
                .ok_or_else(|| {
                    Refusal::new(RefusalKind::UnknownTensor, format!("{}: {name}", ctx()))
                })?
                .0
                .len(),
            Head::Delta(s) => {
                if !decl.spaces.contains_key(s) {
                    return Err(Refusal::new(
                        RefusalKind::DeltaSpace,
                        format!("{}: delta[{s}]", ctx()),
                    ));
                }
                2
            }
        };
        if f.args.len() != n {
            return Err(Refusal::new(RefusalKind::Arity, format!("{}: {f}", ctx())));
        }
        for a in &f.args {
            if let Label::Summed(k) = a {
                *count.entry(*k).or_insert(0) += 1;
            }
        }
    }
    if let Some((k, c)) = count.iter().find(|(_, c)| **c != 2) {
        return Err(Refusal::new(
            RefusalKind::SummedLabelUse,
            format!("{}: summed label {k} used {c} times", ctx()),
        ));
    }
    // contract deltas
    let mut factors: Vec<ExplicitFactor> = t.factors.clone();
    let mut dims = DimFactor::default();
    while let Some(k) = factors.iter().position(|f| {
        matches!(f.head, Head::Delta(_)) && f.args.iter().any(|a| matches!(a, Label::Summed(_)))
    }) {
        let f = factors.remove(k);
        let Head::Delta(space) = &f.head else {
            unreachable!()
        };
        let (x, y) = (f.args[0], f.args[1]);
        if x == y {
            let (dim, _) = &decl.spaces[space];
            let loop_factor = match dim {
                Dim::Int(n) => DimFactor {
                    number: *n,
                    symbols: BTreeMap::new(),
                },
                Dim::Symbol(s) => DimFactor {
                    number: 1,
                    symbols: BTreeMap::from([(s.clone(), 1)]),
                },
            };
            dims = dims.mul(&loop_factor).ok_or_else(|| {
                Refusal::new(
                    RefusalKind::CanonOverflow,
                    format!("{}: dimension overflow", ctx()),
                )
            })?;
            continue;
        }
        let (s, other) = match (x, y) {
            (Label::Summed(_), _) => (x, y),
            _ => (y, x),
        };
        let mut replaced = false;
        for g in factors.iter_mut() {
            for a in g.args.iter_mut() {
                if *a == s && !replaced {
                    *a = other;
                    replaced = true;
                }
            }
        }
        if !replaced {
            return Err(Refusal::new(
                RefusalKind::SummedLabelUse,
                format!("{}: summed label of a delta without its partner", ctx()),
            ));
        }
    }
    // orient open-open deltas
    for f in factors.iter_mut() {
        if let Head::Delta(space) = &f.head {
            let dual = decl.spaces[space].1.clone();
            if dual != *space && dual.as_bytes() < space.as_bytes() {
                f.head = Head::Delta(dual);
                f.args.swap(0, 1);
            }
        }
    }
    let nodes: Vec<Node> = factors
        .iter()
        .map(|f| {
            let (kind, name, groups) = match &f.head {
                Head::Tensor(n) => {
                    let groups = if knobs.drop_symmetry_of.contains(n) {
                        Vec::new()
                    } else {
                        decl.tensors[n].1.clone()
                    };
                    (0u8, n.clone(), groups)
                }
                Head::Delta(s) => {
                    let selfdual = decl.spaces[s].1 == *s;
                    (
                        1u8,
                        s.clone(),
                        if selfdual {
                            vec![(vec![0, 1], false)]
                        } else {
                            Vec::new()
                        },
                    )
                }
            };
            Node {
                kind,
                name,
                perms: perms_of(f.args.len(), &groups),
                args: f.args.clone(),
            }
        })
        .collect();
    // level-by-level search of the minimal code sequence
    let mut frontier: Vec<State> = vec![State {
        placed: vec![false; nodes.len()],
        names: BTreeMap::new(),
        next: 1,
        negative: false,
    }];
    let mut sequence: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut largest = 1usize;
    let mut code_seq: Vec<NodeCode> = Vec::new();
    for _ in 0..nodes.len() {
        let mut best: Option<NodeCode> = None;
        let mut next: Vec<(State, usize, Vec<usize>)> = Vec::new();
        for st in &frontier {
            for (i, node) in nodes.iter().enumerate() {
                if st.placed[i] {
                    continue;
                }
                for (perm, odd) in &node.perms {
                    let mut names = st.names.clone();
                    let mut nextname = st.next;
                    let mut codes = Vec::with_capacity(perm.len());
                    for &p in perm {
                        codes.push(match node.args[p] {
                            Label::Open(o) => ArgCode::Open(o),
                            Label::Summed(s) => match names.get(&s) {
                                Some(&k) => ArgCode::Old(k),
                                None => {
                                    names.insert(s, nextname);
                                    nextname += 1;
                                    ArgCode::New
                                }
                            },
                        });
                    }
                    let code: NodeCode = (node.kind, node.name.clone(), codes);
                    let better = match &best {
                        None => true,
                        Some(b) => code < *b,
                    };
                    if better {
                        best = Some(code.clone());
                        next.clear();
                    }
                    if best.as_ref() == Some(&code) {
                        let mut placed = st.placed.clone();
                        placed[i] = true;
                        next.push((
                            State {
                                placed,
                                names,
                                next: nextname,
                                negative: st.negative ^ (*odd && !knobs.drop_sign),
                            },
                            i,
                            perm.clone(),
                        ));
                    }
                }
            }
        }
        // merge identical states; opposite signs of one state mean zero
        let mut seen: HashMap<StateKey, (usize, bool, bool)> = HashMap::new();
        let mut merged: Vec<(State, usize, Vec<usize>, bool)> = Vec::new();
        for (st, i, perm) in next {
            let key = (st.placed.clone(), st.names.clone());
            match seen.get_mut(&key) {
                Some((k, neg, _)) => {
                    if *neg != st.negative {
                        merged[*k].3 = true;
                    }
                }
                None => {
                    seen.insert(key, (merged.len(), st.negative, false));
                    merged.push((st, i, perm, false));
                }
            }
        }
        if merged.iter().any(|m| m.3) {
            // two minimal paths reach the same state with opposite signs
            return Ok((Vec::new(), dims, false, true, largest.max(merged.len())));
        }
        if knobs.one_path {
            merged.truncate(1);
        }
        largest = largest.max(merged.len());
        if merged.len() > MAX_TIE_STATES {
            return Err(Refusal::new(
                RefusalKind::CanonOverflow,
                format!("{}: more than {MAX_TIE_STATES} tied states", ctx()),
            ));
        }
        sequence.push((merged[0].1, merged[0].2.clone()));
        code_seq.push(best.expect("a node was placed"));
        frontier = merged.into_iter().map(|m| m.0).collect();
    }
    let signs: BTreeSet<bool> = frontier.iter().map(|s| s.negative).collect();
    if signs.len() > 1 {
        return Ok((Vec::new(), dims, false, true, largest));
    }
    let negative = frontier.first().is_some_and(|s| s.negative);
    // the canonical factors from the code sequence
    let mut next_name = 1u32;
    let mut out = Vec::with_capacity(code_seq.len());
    for (kind, name, codes) in code_seq {
        let args = codes
            .into_iter()
            .map(|c| match c {
                ArgCode::Open(o) => Label::Open(o),
                ArgCode::Old(k) => Label::Summed(k),
                ArgCode::New => {
                    let k = next_name;
                    next_name += 1;
                    Label::Summed(k)
                }
            })
            .collect();
        out.push(ExplicitFactor {
            head: if kind == 0 {
                Head::Tensor(name)
            } else {
                Head::Delta(name)
            },
            args,
        });
    }
    let _ = sequence;
    let _ = Qi::zero();
    Ok((out, dims, negative, false, largest))
}
