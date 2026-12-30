//! Block evaluation of f64 programs: one program is interpreted once for `LANES` points.
//!
//! The Symbolica program is brought to SSA form, factors of +-1 and +-i become tags on the operands, nested sums
//! are flattened and products used once are fused into the sum that uses them. The result is a compact stream of
//! 16-bit words for an accumulator machine whose registers and slots hold `LANES` points each.
use crate::utils::{F, FloatLike, f128};
use spenso::algebra::complex::Complex;
use symbolica::evaluate::{ExportedInstructions, Instruction, Slot as S};

pub(crate) mod double;
use double::Dd;

pub(crate) const LANES: usize = 16;
type C = Complex<F<f64>>;

/// Coefficients of a program with up to double-double precision: real and imaginary part.
pub(crate) trait Coefficient {
    fn parts(&self) -> [Dd; 2];
}
impl Coefficient for Complex<F<f64>> {
    fn parts(&self) -> [Dd; 2] {
        [Dd(self.re.0, 0.0), Dd(self.im.0, 0.0)]
    }
}
impl Coefficient for Complex<F<f128>> {
    fn parts(&self) -> [Dd; 2] {
        [&self.re, &self.im].map(|x| {
            let [h, l] = x.0.double_double_limbs().expect("the quad type is a double-double number");
            Dd(h, l)
        })
    }
}
const ONE: Dd = Dd(1.0, 0.0);
const NOTHING: Dd = Dd(0.0, 0.0);

#[repr(C, align(64))]
#[derive(Clone, Copy)]
pub(crate) struct Slot {
    re: [f64; LANES],
    im: [f64; LANES],
}
const ZERO: Slot = Slot { re: [0.0; LANES], im: [0.0; LANES] };

/// `value * i^rot`
#[derive(Clone, Copy)]
struct Ref {
    v: u32,
    rot: u8,
}
#[derive(Clone)]
enum Node {
    Input(u32),
    Const(Dd, Dd),
    Add(Vec<Ref>),
    Mul(Vec<Ref>, Dd),
    Pow(Ref, i32),
    Fun(u32, Vec<Ref>),
}
struct Ssa {
    nodes: Vec<Node>,
    real: Vec<bool>,
    outs: Vec<Ref>,
}
impl Ssa {
    fn push(&mut self, node: Node, real: bool) -> Ref {
        self.nodes.push(node);
        self.real.push(real);
        Ref { v: self.nodes.len() as u32 - 1, rot: 0 }
    }
}
fn refs(n: &Node) -> &[Ref] {
    match n {
        Node::Add(a) | Node::Mul(a, _) | Node::Fun(_, a) => a,
        Node::Pow(b, _) => std::slice::from_ref(b),
        _ => &[],
    }
}
const SQRT: u32 = 0;
const EXP: u32 = 1;
const LOG: u32 = 2;
const POWF: u32 = 7;
fn function_code(name: &str) -> Option<u32> {
    Some(match name.rsplit("::").next()? {
        "sqrt" => SQRT,
        "exp" => EXP,
        "log" => LOG,
        "sin" => 3,
        "cos" => 4,
        "abs" => 5,
        "conj" => 6,
        _ => return None,
    })
}

/// `None` for programs with branches, function bodies or unknown functions.
fn convert<T: Coefficient>(p: &ExportedInstructions<T>, real_in: &[bool]) -> Option<Ssa> {
    if !p.sub_evaluators.is_empty() {
        return None;
    }
    let undefined = Ref { v: u32::MAX, rot: 0 };
    let mut s = Ssa { nodes: vec![], real: vec![], outs: vec![] };
    let par: Vec<Ref> = (0..p.input_count).map(|i| s.push(Node::Input(i as u32), real_in[i])).collect();
    let mut cst = Vec::with_capacity(p.constants.len());
    for c in &p.constants {
        let [re, im] = c.parts();
        let abs = |x: Dd| if x.0 < 0.0 { x.neg() } else { x };
        let (mut r, rot) = if im.0 == 0.0 {
            (s.push(Node::Const(abs(re), NOTHING), true), if re.0 < 0.0 { 2 } else { 0 })
        } else if re.0 == 0.0 {
            (s.push(Node::Const(abs(im), NOTHING), true), if im.0 < 0.0 { 3 } else { 1 })
        } else {
            (s.push(Node::Const(re, im), false), 0)
        };
        r.rot = rot;
        cst.push(r);
    }
    let mut t = vec![undefined; p.temporary_count];
    let mut outs = vec![undefined; p.output_count];
    for op in &p.instructions {
        let get = |x: &S, t: &Vec<Ref>, outs: &Vec<Ref>| match x {
            S::Param(i) => par[*i],
            S::Const(i) => cst[*i],
            S::Temp(i) => t[*i],
            S::Out(i) => outs[*i],
        };
        let (o, r) = match op {
            Instruction::Add(o, a, _) => {
                let a: Vec<Ref> = a.iter().map(|x| get(x, &t, &outs)).collect();
                let real = |r: &Ref| s.real[r.v as usize];
                if a.iter().all(|r| real(r) && r.rot % 2 == 1) {
                    let b = a.iter().map(|r| Ref { v: r.v, rot: (r.rot + 3) % 4 }).collect();
                    let mut r = s.push(Node::Add(b), true);
                    r.rot = 1;
                    (o, r)
                } else {
                    let real = a.iter().all(|r| real(r) && r.rot % 2 == 0);
                    (o, s.push(Node::Add(a), real))
                }
            }
            Instruction::Mul(o, a, _) => {
                let mut rot = 0u8;
                let mut f = vec![];
                let mut scale = ONE;
                for x in a {
                    let r = get(x, &t, &outs);
                    rot = (rot + r.rot) % 4;
                    match s.nodes[r.v as usize] {
                        Node::Const(c, i) if i == NOTHING => scale = scale.mul(c),
                        _ => f.push(Ref { v: r.v, rot: 0 }),
                    }
                }
                let mut r = if f.is_empty() {
                    s.push(Node::Const(scale, NOTHING), true)
                } else if f.len() == 1 && scale == ONE {
                    f[0]
                } else {
                    let real = f.iter().all(|r| s.real[r.v as usize]);
                    s.push(Node::Mul(f, scale), real)
                };
                r.rot = (r.rot + rot) % 4;
                (o, r)
            }
            Instruction::Pow(o, b, e, _) => {
                let b = get(b, &t, &outs);
                let real = s.real[b.v as usize];
                let e = i32::try_from(*e).ok()?;
                let mut r = s.push(Node::Pow(Ref { v: b.v, rot: 0 }, e), real);
                r.rot = (b.rot as i32 * e).rem_euclid(4) as u8;
                (o, r)
            }
            Instruction::Powf(o, b, e, _) => {
                let a = vec![get(b, &t, &outs), get(e, &t, &outs)];
                let real = a.iter().all(|r| s.real[r.v as usize] && r.rot % 2 == 0);
                (o, s.push(Node::Fun(POWF, a), real))
            }
            Instruction::Fun(o, f, _) => {
                let (symbol, _, args) = &**f;
                let code = function_code(symbol.get_name())?;
                let a: Vec<Ref> = args.iter().map(|x| get(x, &t, &outs)).collect();
                let real = code != LOG && a.iter().all(|r| s.real[r.v as usize] && r.rot % 2 == 0);
                (o, s.push(Node::Fun(code, a), real))
            }
            Instruction::Assign(o, a) => (o, get(a, &t, &outs)),
            _ => return None,
        };
        match o {
            S::Temp(i) => t[*i] = r,
            S::Out(i) => outs[*i] = r,
            _ => return None,
        }
    }
    s.outs = outs;
    Some(s)
}

#[derive(Clone, Copy)]
enum Term {
    Prod(u32, u32, u8),
    Lin(u32, u8),
}
#[derive(Clone)]
struct Stmt {
    node: u32,
    terms: Vec<Term>,
}

fn statements(s: &mut Ssa) -> Vec<Stmt> {
    // products of two factors only; real scales become constants
    let old = std::mem::take(&mut s.nodes);
    let old_real = std::mem::take(&mut s.real);
    let mut map = vec![0u32; old.len()];
    for (j, node) in old.into_iter().enumerate() {
        let m = |r: &Ref| Ref { v: map[r.v as usize], rot: r.rot };
        let node = match node {
            Node::Add(a) => Node::Add(a.iter().map(m).collect()),
            Node::Mul(f, c) => {
                let mut f: Vec<Ref> = f.iter().map(m).collect();
                if c != ONE {
                    let c = s.push(Node::Const(c, NOTHING), true);
                    f.push(c);
                }
                while f.len() > 2 {
                    f.sort_by_key(|r| !s.real[r.v as usize]);
                    let (a, b) = (f.remove(0), f.remove(0));
                    let real = s.real[a.v as usize] && s.real[b.v as usize];
                    let r = s.push(Node::Mul(vec![a, b], ONE), real);
                    f.insert(0, r);
                }
                Node::Mul(f, ONE)
            }
            Node::Pow(b, e) => Node::Pow(m(&b), e),
            Node::Fun(n, a) => Node::Fun(n, a.iter().map(m).collect()),
            x => x,
        };
        map[j] = s.push(node, old_real[j]).v;
    }
    for r in &mut s.outs {
        r.v = map[r.v as usize];
    }
    let n = s.nodes.len();
    let mut uses = vec![0u32; n];
    s.nodes.iter().flat_map(refs).for_each(|r| uses[r.v as usize] += 1);
    s.outs.iter().for_each(|r| uses[r.v as usize] += 2);
    let mut absorbed = vec![false; n];
    for x in &s.nodes {
        if let Node::Add(a) = x {
            for r in a {
                let v = r.v as usize;
                absorbed[v] = uses[v] == 1 && matches!(s.nodes[v], Node::Add(_) | Node::Mul(..));
            }
        }
    }
    let mut out = vec![];
    for j in 0..n {
        if uses[j] == 0 || absorbed[j] || matches!(s.nodes[j], Node::Input(_) | Node::Const(..)) {
            continue;
        }
        let mut terms = vec![];
        if matches!(s.nodes[j], Node::Add(_) | Node::Mul(..)) {
            let mut stack = vec![(j as u32, 0u8, true)];
            while let Some((v, rot, root)) = stack.pop() {
                let open = root || absorbed[v as usize];
                match &s.nodes[v as usize] {
                    Node::Add(a) if open => {
                        stack.extend(a.iter().rev().map(|r| (r.v, (rot + r.rot) % 4, false)))
                    }
                    Node::Mul(f, _) if open => match f.as_slice() {
                        [a] => terms.push(Term::Lin(a.v, (rot + a.rot) % 4)),
                        [a, b] => terms.push(Term::Prod(a.v, b.v, (rot + a.rot + b.rot) % 4)),
                        _ => unreachable!("products were split into pairs"),
                    },
                    _ => terms.push(Term::Lin(v, rot)),
                }
            }
        }
        out.push(Stmt { node: j as u32, terms });
    }
    out
}

// Opcodes: kind << 2 | rotation, then the repetition count for sums.
const CC: u32 = 0;
const RC: u32 = 1;
const RR: u32 = 2;
/// real constant times complex or real value
const KC: u32 = 3;
const KR: u32 = 4;
const C1: u32 = 5;
const R1: u32 = 6;
const STORE: u32 = 7;
const POW: u32 = 8;
const FUN: u32 = 9;
const END: u32 = 10;

/// Order of the statements: depth first from the outputs, the operand that needs most storage first. Values are then
/// computed shortly before their use, which keeps the storage small enough for the second cache level.
fn depth_first(s: &Ssa, st: &[Stmt], operands: &impl Fn(&Stmt) -> Vec<u32>) -> Vec<Stmt> {
    let mut statement = vec![u32::MAX; s.nodes.len()];
    for (i, x) in st.iter().enumerate() {
        statement[x.node as usize] = i as u32;
    }
    let inputs: Vec<Vec<u32>> = st
        .iter()
        .map(|x| operands(x).into_iter().map(|v| statement[v as usize]).filter(|i| *i != u32::MAX).collect())
        .collect();
    // Storage of a tree by the rule of Sethi and Ullman.
    let mut need = vec![1_u32; st.len()];
    for i in 0..st.len() {
        let mut v: Vec<u32> = inputs[i].iter().map(|j| need[*j as usize]).collect();
        v.sort_unstable_by(|a, b| b.cmp(a));
        need[i] = v.iter().enumerate().map(|(k, x)| k as u32 + x).max().unwrap_or(0).max(1);
    }
    let mut order = Vec::with_capacity(st.len());
    let mut done = vec![false; st.len()];
    for root in s.outs.iter().map(|r| statement[r.v as usize]).filter(|i| *i != u32::MAX) {
        let mut stack = vec![(root, false)];
        while let Some((i, ready)) = stack.pop() {
            if ready {
                order.push(i);
            } else if !std::mem::replace(&mut done[i as usize], true) {
                stack.push((i, true));
                let mut v: Vec<u32> = inputs[i as usize].iter().copied().filter(|j| !done[*j as usize]).collect();
                // the last one on the stack comes first
                v.sort_by_key(|j| need[*j as usize]);
                stack.extend(v.into_iter().map(|j| (j, false)));
            }
        }
    }
    order.into_iter().map(|i| st[i as usize].clone()).collect()
}

/// Largest number of intermediate values that are needed at the same time.
fn storage(s: &Ssa, st: &[Stmt], operands: &impl Fn(&Stmt) -> Vec<u32>) -> usize {
    let mut last = vec![0; s.nodes.len()];
    for (i, x) in st.iter().enumerate() {
        operands(x).into_iter().for_each(|v| last[v as usize] = i);
    }
    s.outs.iter().for_each(|r| last[r.v as usize] = usize::MAX);
    let (mut live, mut largest) = (0, 0);
    for (i, x) in st.iter().enumerate() {
        let freed = operands(x)
            .into_iter()
            .filter(|v| last[*v as usize] == i && !matches!(s.nodes[*v as usize], Node::Const(..) | Node::Input(_)));
        live = live + 1 - freed.count();
        largest = largest.max(live);
    }
    largest
}

/// The immutable part, shared between threads.
pub(crate) struct BlockProgram {
    code: Vec<u16>,
    factors: Vec<f64>,
    factors_low: Vec<f64>,
    /// the coefficients rounded to the other side
    factors_moved: Vec<f64>,
    constants: Vec<(Dd, Dd)>,
    slot_count: usize,
    /// parameter, slot
    inputs: Vec<(u32, u32)>,
    /// slot, rotation | 4 for real values
    outs: Vec<(u32, u32)>,
    /// parameters that must have a vanishing imaginary part
    real_inputs: Vec<u32>,
    pub(crate) input_count: usize,
}

impl BlockProgram {
    pub(crate) fn new<T: Coefficient>(p: &ExportedInstructions<T>, real_in: &[bool]) -> Option<Self> {
        let mut s = convert(p, real_in)?;
        let mut st = statements(&mut s);
        let n = s.nodes.len();
        let operands = |x: &Stmt| -> Vec<u32> {
            let mut v: Vec<u32> = if x.terms.is_empty() {
                refs(&s.nodes[x.node as usize]).iter().map(|r| r.v).collect()
            } else {
                x.terms
                    .iter()
                    .flat_map(|t| match *t {
                        Term::Prod(a, b, _) => [a, b],
                        Term::Lin(a, _) => [a, a],
                    })
                    .collect()
            };
            v.sort_unstable();
            v.dedup();
            v
        };
        if std::env::var("GL55_BLOCK_STAT").is_ok_and(|v| v == "1") {
            let mut count = std::collections::BTreeMap::<String, usize>::new();
            let class = |v: u32| match (&s.nodes[v as usize], s.real[v as usize]) {
                (Node::Const(..), true) => "k",
                (Node::Const(..), false) => "K",
                (Node::Input(_), true) => "i",
                (Node::Input(_), false) => "I",
                (_, true) => "r",
                _ => "c",
            };
            for x in &st {
                *count.entry(format!("={}", class(x.node))).or_default() += 1;
                if x.terms.is_empty() {
                    *count.entry("other".into()).or_default() += 1;
                }
                for t in &x.terms {
                    let name = match *t {
                        Term::Prod(a, b, _) => {
                            let mut v = [class(a), class(b)];
                            v.sort_unstable();
                            v.concat()
                        }
                        Term::Lin(a, _) => format!("+{}", class(a)),
                    };
                    *count.entry(name).or_default() += 1;
                }
            }
            println!("BLOCK {} statements, {count:?}", st.len());
        }
        let other = depth_first(&s, &st, &operands);
        if storage(&s, &other, &operands) < storage(&s, &st, &operands) {
            st = other;
        }
        const UNUSED: u32 = u32::MAX;
        let mut last = vec![UNUSED; n];
        for (i, x) in st.iter().enumerate() {
            operands(x).into_iter().for_each(|v| last[v as usize] = i as u32);
        }
        // Real constants that only occur as factors are stored once for all points.
        let is_factor = |v: u32| matches!(s.nodes[v as usize], Node::Const(..)) && s.real[v as usize];
        let (mut factors, mut factors_low): (Vec<f64>, Vec<f64>) = (vec![], vec![]);
        let mut factor = vec![UNUSED; n];
        let mut stored = vec![false; n];
        for x in &st {
            if x.terms.is_empty() {
                refs(&s.nodes[x.node as usize]).iter().for_each(|r| stored[r.v as usize] = true);
            }
            for t in &x.terms {
                match *t {
                    Term::Lin(a, _) => stored[a as usize] = true,
                    Term::Prod(a, b, _) => {
                        let v = if is_factor(a) { a } else { b };
                        if !is_factor(v) {
                            continue;
                        }
                        if is_factor(a) && is_factor(b) {
                            stored[b as usize] = true;
                        }
                        if factor[v as usize] == UNUSED {
                            let Node::Const(c, _) = s.nodes[v as usize] else { unreachable!() };
                            factor[v as usize] = factors.len() as u32;
                            factors.push(c.0);
                            factors_low.push(c.1);
                        }
                    }
                }
            }
        }
        s.outs.iter().for_each(|r| stored[r.v as usize] = true);
        s.outs.iter().for_each(|r| last[r.v as usize] = UNUSED - 1);
        let mut slot = vec![UNUSED; n];
        let (mut constants, mut inputs, mut real_inputs) = (vec![], vec![], vec![]);
        let mut slot_count = 0u32;
        for j in 0..n {
            if let (true, Node::Const(a, b)) = (last[j] != UNUSED && stored[j], &s.nodes[j]) {
                slot[j] = slot_count;
                slot_count += 1;
                constants.push((*a, *b));
            }
        }
        for j in 0..n {
            if let (true, Node::Input(i)) = (last[j] != UNUSED, &s.nodes[j]) {
                slot[j] = slot_count;
                slot_count += 1;
                inputs.push((*i, slot[j]));
                if s.real[j] {
                    real_inputs.push(*i);
                }
            }
        }
        let mut free: Vec<u32> = vec![];
        let mut code: Vec<u16> = vec![];
        let short = |x: u32| x as u16;
        for (i, x) in st.iter().enumerate() {
            let j = x.node as usize;
            let mut runs: [Vec<u32>; 28] = Default::default();
            for t in &x.terms {
                match *t {
                    Term::Prod(a, b, rot) if is_factor(a) || is_factor(b) => {
                        let (k, v) = if is_factor(a) { (a, b) } else { (b, a) };
                        let kind = if s.real[v as usize] { KR } else { KC };
                        runs[(kind << 2 | rot as u32) as usize].extend([factor[k as usize], slot[v as usize]]);
                    }
                    Term::Prod(a, b, rot) => {
                        let (k, a, b) = match (s.real[a as usize], s.real[b as usize]) {
                            (true, true) => (RR, a, b),
                            (true, false) => (RC, a, b),
                            (false, true) => (RC, b, a),
                            _ => (CC, a, b),
                        };
                        runs[(k << 2 | rot as u32) as usize]
                            .extend([slot[a as usize], slot[b as usize]]);
                    }
                    Term::Lin(a, rot) => {
                        let k = if s.real[a as usize] { R1 } else { C1 };
                        runs[(k << 2 | rot as u32) as usize].push(slot[a as usize]);
                    }
                }
            }
            for (k, r) in runs.iter().enumerate().filter(|(_, r)| !r.is_empty()) {
                // The count has 16 bits, longer sums are split.
                for r in r.chunks(60_000) {
                    let count = if k < 20 { r.len() / 2 } else { r.len() };
                    code.extend([k as u16, count as u16]);
                    code.extend(r.iter().copied().map(short));
                }
            }
            let args: Vec<u32> = if x.terms.is_empty() {
                refs(&s.nodes[j])
                    .iter()
                    .flat_map(|r| {
                        [slot[r.v as usize], r.rot as u32 | (s.real[r.v as usize] as u32) << 2]
                    })
                    .collect()
            } else {
                vec![]
            };
            // Operands are read before the result is written, so their slots can be reused at once.
            for v in operands(x) {
                if last[v as usize] == i as u32
                    && !matches!(s.nodes[v as usize], Node::Const(..) | Node::Input(_))
                {
                    free.push(slot[v as usize]);
                }
            }
            let o = free.pop().unwrap_or_else(|| {
                slot_count += 1;
                slot_count - 1
            });
            slot[j] = o;
            let real = s.real[j] as u32;
            match &s.nodes[j] {
                Node::Add(_) | Node::Mul(..) => code.extend([STORE << 2 | real, o].map(short)),
                Node::Pow(_, e) => {
                    code.extend([POW << 2 | real, o, args[0]].map(short));
                    code.push(i16::try_from(*e).ok()? as u16);
                }
                Node::Fun(f, _) => {
                    code.extend([FUN << 2 | real, o, *f, args.len() as u32 / 2].map(short));
                    code.extend(args.iter().copied().map(short));
                }
                _ => unreachable!(),
            }
        }
        code.push(short(END << 2));
        if slot_count > u16::MAX as u32 || factors.len() > u16::MAX as usize {
            return None;
        }
        let outs = s
            .outs
            .iter()
            .map(|r| (slot[r.v as usize], r.rot as u32 | (s.real[r.v as usize] as u32) << 2))
            .collect();
        Some(Self {
            code,
            factors_moved: factors.iter().zip(&factors_low).map(|(h, l)| Dd(*h, *l).other_side()).collect(),
            factors,
            factors_low,
            constants,
            slot_count: slot_count as usize,
            inputs,
            outs,
            real_inputs,
            input_count: p.input_count,
        })
    }

    /// Words of code, slots, constants and used inputs.
    pub(crate) fn size(&self) -> (usize, usize, usize, usize) {
        (self.code.len(), self.slot_count, self.constants.len() + self.factors.len(), self.inputs.len())
    }

    pub(crate) fn accepts(&self, params: &[C]) -> bool {
        self.real_inputs.iter().all(|&i| params[i as usize].im.0 == 0.0)
    }

    /// Evaluate `LANES` points whose parameters are already stored lane by lane; read the results with [`Self::output`].
    ///
    /// With `moved`, every inexact coefficient is rounded to the other side. Terms with rational coefficients can cancel
    /// in the sum only up to the rounding of the coefficients; that error is a smooth function of the momenta, and only
    /// other coefficients expose it.
    pub(crate) fn evaluate_lanes<'a>(
        &self,
        moved: bool,
        slots: &mut Vec<Slot>,
        parameter: impl Fn(u32) -> (&'a [f64; LANES], &'a [f64; LANES]),
    ) {
        if slots.len() < self.slot_count {
            slots.resize(self.slot_count, ZERO);
        }
        for (s, c) in slots.iter_mut().zip(&self.constants) {
            let value = |x: Dd| if moved { x.other_side() } else { x.0 };
            *s = Slot { re: [value(c.0); LANES], im: [value(c.1); LANES] };
        }
        for &(i, s) in &self.inputs {
            let (re, im) = parameter(i);
            slots[s as usize] = Slot { re: *re, im: *im };
        }
        let factors = if moved { &self.factors_moved } else { &self.factors };
        // SAFETY: every slot index in `code` is below `slot_count`; the target features are checked.
        unsafe {
            if isa() == 2 {
                avx512::run(slots.as_mut_ptr(), self.code.as_ptr(), factors.as_ptr())
            } else if isa() == 1 {
                avx2::run(slots.as_mut_ptr(), self.code.as_ptr(), factors.as_ptr())
            } else {
                portable::run(slots.as_mut_ptr(), self.code.as_ptr(), factors.as_ptr())
            }
        }
    }

    /// Whether output `k` is real for the pattern of real parameters of this program.
    pub(crate) fn is_real(&self, k: usize) -> bool {
        let rot = self.outs[k].1;
        rot & 4 == 4 && rot & 1 == 0
    }

    /// Real or imaginary part of output `k` after [`Self::evaluate_lanes`].
    pub(crate) fn output(&self, slots: &[Slot], k: usize, imaginary: bool) -> [f64; LANES] {
        let (s, rot) = self.outs[k];
        let s = &slots[s as usize];
        std::array::from_fn(|l| {
            let z = rotate((s.re[l], if rot & 4 == 4 { 0.0 } else { s.im[l] }), rot & 3);
            if imaginary { z.1 } else { z.0 }
        })
    }

    /// Evaluate up to `LANES` points; unused lanes repeat the last point.
    pub(crate) fn evaluate(&self, slots: &mut Vec<Slot>, params: &[&[C]], mut out: impl FnMut(usize, usize, C)) {
        if slots.len() < self.slot_count {
            slots.resize(self.slot_count, ZERO);
        }
        for (s, c) in slots.iter_mut().zip(&self.constants) {
            *s = Slot { re: [c.0.0; LANES], im: [c.1.0; LANES] };
        }
        for &(i, s) in &self.inputs {
            let s = &mut slots[s as usize];
            for l in 0..LANES {
                let p = &params[l.min(params.len() - 1)][i as usize];
                s.re[l] = p.re.0;
                s.im[l] = p.im.0;
            }
        }
        // SAFETY: every slot index in `code` is below `slot_count`; the target features are checked.
        unsafe {
            if isa() == 2 {
                avx512::run(slots.as_mut_ptr(), self.code.as_ptr(), self.factors.as_ptr())
            } else if isa() == 1 {
                avx2::run(slots.as_mut_ptr(), self.code.as_ptr(), self.factors.as_ptr())
            } else {
                portable::run(slots.as_mut_ptr(), self.code.as_ptr(), self.factors.as_ptr())
            }
        }
        for (k, &(s, rot)) in self.outs.iter().enumerate() {
            let s = &slots[s as usize];
            for l in 0..params.len() {
                let (re, im) = rotate((s.re[l], if rot & 4 == 4 { 0.0 } else { s.im[l] }), rot & 3);
                out(l, k, Complex::new(F(re), F(im)));
            }
        }
    }
}

fn isa() -> u8 {
    static ISA: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *ISA.get_or_init(|| {
        let wanted = std::env::var("GL55_ISA").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
        let has = if is_x86_feature_detected!("avx512f") {
            2
        } else if is_x86_feature_detected!("avx2") {
            1
        } else {
            0
        };
        has.min(wanted)
    })
}

#[inline(always)]
fn rotate(z: (f64, f64), rot: u32) -> (f64, f64) {
    match rot {
        0 => z,
        1 => (-z.1, z.0),
        2 => (-z.0, -z.1),
        _ => (z.1, -z.0),
    }
}
fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// Watches the arguments of all reciprocals of a run in the order of execution. A small denominator is where rounding
/// errors can grow.
#[derive(Default)]
pub(crate) enum Watch {
    #[default]
    Off,
    /// keep the absolute values
    Record(Vec<[f64; LANES]>),
    /// compare with limits: next one, limits, points below any of them
    Compare(usize, std::sync::Arc<Vec<f64>>, [bool; LANES]),
}
thread_local! {
    pub(crate) static WATCH: std::cell::RefCell<Watch> = const { std::cell::RefCell::new(Watch::Off) };
}

/// Powers and functions, lane by lane. Returns the length of the instruction.
#[cold]
#[inline(never)]
unsafe fn slow(slots: *mut Slot, code: *const u16, op: u32) -> usize {
    unsafe {
        let o = *code.add(1) as usize;
        let real = op & 1 == 1;
        let mut r = ZERO;
        let len = if op >> 2 == POW {
            let a = *slots.add(*code.add(2) as usize);
            let e = *code.add(3) as i16 as i32;
            if e < 0 {
                let size = |l: usize| if real { a.re[l].abs() } else { a.re[l].hypot(a.im[l]) };
                WATCH.with_borrow_mut(|watch| match watch {
                    Watch::Off => {}
                    Watch::Record(seen) => seen.push(std::array::from_fn(size)),
                    Watch::Compare(next, limits, small) => {
                        let limit = limits.get(*next).copied().unwrap_or(f64::INFINITY);
                        *next += 1;
                        for (l, small) in small.iter_mut().enumerate() {
                            *small |= !(size(l) > limit);
                        }
                    }
                });
            }
            for l in 0..LANES {
                if real {
                    r.re[l] = if e == -1 { 1.0 / a.re[l] } else { a.re[l].powi(e) };
                    continue;
                }
                let x = (a.re[l], a.im[l]);
                let mut y = x;
                for _ in 1..e.unsigned_abs() {
                    y = cmul(y, x);
                }
                if e < 0 {
                    let n = y.0 * y.0 + y.1 * y.1;
                    y = (y.0 / n, -y.1 / n);
                }
                r.re[l] = y.0;
                r.im[l] = y.1;
            }
            4
        } else {
            let f = *code.add(2) as u32;
            let n = *code.add(3) as usize;
            for l in 0..LANES {
                let arg = |k: usize| {
                    let a = &*slots.add(*code.add(4 + 2 * k) as usize);
                    let rot = *code.add(5 + 2 * k) as u32;
                    rotate((a.re[l], if rot & 4 == 4 { 0.0 } else { a.im[l] }), rot & 3)
                };
                let x = arg(0);
                let y = match f {
                    // A negative argument gives NaN, which sends the point to the next precision level.
                    SQRT if real => (x.0.sqrt(), 0.0),
                    EXP if real => (x.0.exp(), 0.0),
                    LOG if x.1 == 0.0 && x.0 > 0.0 => (x.0.ln(), 0.0),
                    3 if real => (x.0.sin(), 0.0),
                    4 if real => (x.0.cos(), 0.0),
                    5 if real => (x.0.abs(), 0.0),
                    6 => (x.0, -x.1),
                    POWF if real => (x.0.powf(arg(1).0), 0.0),
                    _ => {
                        let z = Complex::new(F(x.0), F(x.1));
                        use symbolica::domains::float::ElementaryFunctions;
                        let y = match f {
                            SQRT => z.sqrt(),
                            EXP => z.exp(),
                            LOG => z.log(),
                            3 => z.sin(),
                            4 => z.cos(),
                            5 => z.norm(),
                            _ => {
                                let e = arg(1);
                                z.powf(&Complex::new(F(e.0), F(e.1)))
                            }
                        };
                        (y.re.0, y.im.0)
                    }
                };
                r.re[l] = y.0;
                r.im[l] = y.1;
            }
            4 + 2 * n
        };
        *slots.add(o) = r;
        len
    }
}

/// The interpreter loop for one instruction set. `$ld` ... are macros or functions on vectors of `LANES` numbers.
macro_rules! interpreter {
    ($feature:literal, $ld:ident, $st:ident, $set:ident, $zero:ident, $add:ident, $sub:ident, $mul:ident) => {
        #[target_feature(enable = $feature)]
        pub(super) unsafe fn run(slots: *mut Slot, code: *const u16, factors: *const f64) {
            unsafe {
                let mut pc = code;
                let (mut x, mut y) = ($zero(), $zero());
                macro_rules! pairs {
                    ($n:ident, $a:ident, $b:ident, $body:block) => {{
                        let mut p = pc.add(2);
                        let e = p.add(2 * $n);
                        while p != e {
                            let $a = slots.add(*p as usize) as *const f64;
                            let $b = slots.add(*p.add(1) as usize) as *const f64;
                            $body
                            p = p.add(2);
                        }
                        pc = e;
                    }};
                }
                macro_rules! scaled {
                    ($n:ident, $k:ident, $b:ident, $body:block) => {{
                        let mut p = pc.add(2);
                        let e = p.add(2 * $n);
                        while p != e {
                            let $k = $set(*factors.add(*p as usize));
                            let $b = slots.add(*p.add(1) as usize) as *const f64;
                            $body
                            p = p.add(2);
                        }
                        pc = e;
                    }};
                }
                macro_rules! singles {
                    ($n:ident, $a:ident, $body:block) => {{
                        let mut p = pc.add(2);
                        let e = p.add($n);
                        while p != e {
                            let $a = slots.add(*p as usize) as *const f64;
                            $body
                            p = p.add(1);
                        }
                        pc = e;
                    }};
                }
                // complex product: real part, imaginary part
                macro_rules! product {
                    ($a:ident, $b:ident) => {{
                        let (r, i) = ($ld($a), $ld($a.add(LANES)));
                        let (s, j) = ($ld($b), $ld($b.add(LANES)));
                        ($sub($mul(r, s), $mul(i, j)), $add($mul(r, j), $mul(i, s)))
                    }};
                }
                loop {
                    let w = *pc as u32;
                    let n = *pc.add(1) as usize;
                    match w {
                        0 => pairs!(n, a, b, { let p = product!(a, b); x = $add(x, p.0); y = $add(y, p.1); }),
                        1 => pairs!(n, a, b, { let p = product!(a, b); x = $sub(x, p.1); y = $add(y, p.0); }),
                        2 => pairs!(n, a, b, { let p = product!(a, b); x = $sub(x, p.0); y = $sub(y, p.1); }),
                        3 => pairs!(n, a, b, { let p = product!(a, b); x = $add(x, p.1); y = $sub(y, p.0); }),
                        4 => pairs!(n, a, b, { let r = $ld(a); x = $add(x, $mul(r, $ld(b))); y = $add(y, $mul(r, $ld(b.add(LANES)))); }),
                        5 => pairs!(n, a, b, { let r = $ld(a); x = $sub(x, $mul(r, $ld(b.add(LANES)))); y = $add(y, $mul(r, $ld(b))); }),
                        6 => pairs!(n, a, b, { let r = $ld(a); x = $sub(x, $mul(r, $ld(b))); y = $sub(y, $mul(r, $ld(b.add(LANES)))); }),
                        7 => pairs!(n, a, b, { let r = $ld(a); x = $add(x, $mul(r, $ld(b.add(LANES)))); y = $sub(y, $mul(r, $ld(b))); }),
                        8 => pairs!(n, a, b, { x = $add(x, $mul($ld(a), $ld(b))); }),
                        9 => pairs!(n, a, b, { y = $add(y, $mul($ld(a), $ld(b))); }),
                        10 => pairs!(n, a, b, { x = $sub(x, $mul($ld(a), $ld(b))); }),
                        11 => pairs!(n, a, b, { y = $sub(y, $mul($ld(a), $ld(b))); }),
                        12 => scaled!(n, r, b, { x = $add(x, $mul(r, $ld(b))); y = $add(y, $mul(r, $ld(b.add(LANES)))); }),
                        13 => scaled!(n, r, b, { x = $sub(x, $mul(r, $ld(b.add(LANES)))); y = $add(y, $mul(r, $ld(b))); }),
                        14 => scaled!(n, r, b, { x = $sub(x, $mul(r, $ld(b))); y = $sub(y, $mul(r, $ld(b.add(LANES)))); }),
                        15 => scaled!(n, r, b, { x = $add(x, $mul(r, $ld(b.add(LANES)))); y = $sub(y, $mul(r, $ld(b))); }),
                        16 => scaled!(n, r, b, { x = $add(x, $mul(r, $ld(b))); }),
                        17 => scaled!(n, r, b, { y = $add(y, $mul(r, $ld(b))); }),
                        18 => scaled!(n, r, b, { x = $sub(x, $mul(r, $ld(b))); }),
                        19 => scaled!(n, r, b, { y = $sub(y, $mul(r, $ld(b))); }),
                        20 => singles!(n, a, { x = $add(x, $ld(a)); y = $add(y, $ld(a.add(LANES))); }),
                        21 => singles!(n, a, { x = $sub(x, $ld(a.add(LANES))); y = $add(y, $ld(a)); }),
                        22 => singles!(n, a, { x = $sub(x, $ld(a)); y = $sub(y, $ld(a.add(LANES))); }),
                        23 => singles!(n, a, { x = $add(x, $ld(a.add(LANES))); y = $sub(y, $ld(a)); }),
                        24 => singles!(n, a, { x = $add(x, $ld(a)); }),
                        25 => singles!(n, a, { y = $add(y, $ld(a)); }),
                        26 => singles!(n, a, { x = $sub(x, $ld(a)); }),
                        27 => singles!(n, a, { y = $sub(y, $ld(a)); }),
                        28 => {
                            let o = slots.add(*pc.add(1) as usize) as *mut f64;
                            $st(o, x);
                            $st(o.add(LANES), y);
                            x = $zero();
                            y = $zero();
                            pc = pc.add(2);
                        }
                        29 => {
                            let o = slots.add(*pc.add(1) as usize) as *mut f64;
                            $st(o, x);
                            x = $zero();
                            y = $zero();
                            pc = pc.add(2);
                        }
                        40.. => return,
                        op => pc = pc.add(slow(slots, pc, op)),
                    }
                }
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use std::arch::x86_64::*;
    type V = (__m512d, __m512d);
    #[inline]
    #[target_feature(enable = "avx512f")]
    unsafe fn ld(p: *const f64) -> V {
        unsafe { (_mm512_load_pd(p.add(0)), _mm512_load_pd(p.add(8))) }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    unsafe fn st(p: *mut f64, x: V) {
        unsafe {
            _mm512_store_pd(p.add(0), x.0); _mm512_store_pd(p.add(8), x.1);
        }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    fn zero() -> V {
        (_mm512_setzero_pd(), _mm512_setzero_pd())
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    fn add(a: V, b: V) -> V {
        (_mm512_add_pd(a.0, b.0), _mm512_add_pd(a.1, b.1))
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    fn sub(a: V, b: V) -> V {
        (_mm512_sub_pd(a.0, b.0), _mm512_sub_pd(a.1, b.1))
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    fn mul(a: V, b: V) -> V {
        (_mm512_mul_pd(a.0, b.0), _mm512_mul_pd(a.1, b.1))
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    fn set(x: f64) -> V {
        let v = _mm512_set1_pd(x);
        (v, v)
    }
    interpreter!("avx512f", ld, st, set, zero, add, sub, mul);
}
#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::*;
    use std::arch::x86_64::*;
    type V = (__m256d, __m256d, __m256d, __m256d);
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn ld(p: *const f64) -> V {
        unsafe { (_mm256_load_pd(p.add(0)), _mm256_load_pd(p.add(4)), _mm256_load_pd(p.add(8)), _mm256_load_pd(p.add(12))) }
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn st(p: *mut f64, x: V) {
        unsafe {
            _mm256_store_pd(p.add(0), x.0); _mm256_store_pd(p.add(4), x.1); _mm256_store_pd(p.add(8), x.2); _mm256_store_pd(p.add(12), x.3);
        }
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    fn zero() -> V {
        (_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd())
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    fn add(a: V, b: V) -> V {
        (_mm256_add_pd(a.0, b.0), _mm256_add_pd(a.1, b.1), _mm256_add_pd(a.2, b.2), _mm256_add_pd(a.3, b.3))
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    fn sub(a: V, b: V) -> V {
        (_mm256_sub_pd(a.0, b.0), _mm256_sub_pd(a.1, b.1), _mm256_sub_pd(a.2, b.2), _mm256_sub_pd(a.3, b.3))
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    fn mul(a: V, b: V) -> V {
        (_mm256_mul_pd(a.0, b.0), _mm256_mul_pd(a.1, b.1), _mm256_mul_pd(a.2, b.2), _mm256_mul_pd(a.3, b.3))
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    fn set(x: f64) -> V {
        let v = _mm256_set1_pd(x);
        (v, v, v, v)
    }
    interpreter!("avx2", ld, st, set, zero, add, sub, mul);
}
mod portable {
    use super::*;
    type V = [f64; LANES];
    #[inline(always)]
    unsafe fn ld(p: *const f64) -> V {
        unsafe { *(p as *const V) }
    }
    #[inline(always)]
    unsafe fn st(p: *mut f64, x: V) {
        unsafe { *(p as *mut V) = x }
    }
    #[inline(always)]
    fn zero() -> V {
        [0.0; LANES]
    }
    #[inline(always)]
    fn add(a: V, b: V) -> V {
        std::array::from_fn(|l| a[l] + b[l])
    }
    #[inline(always)]
    fn sub(a: V, b: V) -> V {
        std::array::from_fn(|l| a[l] - b[l])
    }
    #[inline(always)]
    fn mul(a: V, b: V) -> V {
        std::array::from_fn(|l| a[l] * b[l])
    }
    #[inline(always)]
    fn set(x: f64) -> V {
        [x; LANES]
    }
    interpreter!("sse2", ld, st, set, zero, add, sub, mul);
}
