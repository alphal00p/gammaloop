//! Compiled tapes and the machine that runs them for `LANES` points at once.
use crate::integrands::process::evaluators::block::double::{Dd, WIDE_ZERO, Wide, WideSlot};
use crate::integrands::process::evaluators::block::{BlockProgram, LANES, Slot};
use crate::utils::{F, FloatLike, QuadFloat, f128};
use crate::utils::rec::{Guard, Op, Tape};
use spenso::algebra::complex::Complex;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};
use symbolica::domains::float::DoubleFloat;
use symbolica::evaluate::{EvaluatorScratch, ExpressionEvaluator};

pub(crate) type Lanes = [f64; LANES];
#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Cell(Lanes);
type Eager = ExpressionEvaluator<Complex<F<f64>>>;
type Precise = ExpressionEvaluator<Complex<F<f128>>>;

#[derive(Clone, Copy)]
struct Ins {
    op: Op,
    d: u32,
    a: u32,
    b: u32,
    c: u32,
}
enum Step {
    Code(u32, u32),
    Root(Box<Root>),
    Call(Box<Call>),
}
struct Root {
    variable: u32,
    guess: u32,
    value: u32,
    slope: u32,
    out: u32,
    first: u32,
    last: u32,
    /// number of the root in the order of execution
    index: usize,
}
struct Call {
    program: Arc<Eager>,
    precise: Arc<Precise>,
    block: Option<Arc<BlockProgram>>,
    inputs: Vec<(u32, u32)>,
    /// output of the program, imaginary part?, slot
    outputs: Vec<(u32, bool, u32)>,
    size: usize,
}
struct Check {
    a: u32,
    b: u32,
    ordering: Option<Ordering>,
}

/// One tape ready for repeated evaluation. Immutable and shared between threads.
pub(crate) struct Compiled {
    code: Vec<Ins>,
    steps: Vec<Step>,
    slots: usize,
    constants: Vec<(u32, f64)>,
    /// number of the input, slot
    inputs: Vec<(u32, u32)>,
    checks: Vec<Check>,
    out: u32,
    /// slots of further results
    parts: Vec<u32>,
    pub(crate) input_count: usize,
    roots: usize,
    pub(crate) origins: Vec<String>,
}

/// Block programs by address of their source and pattern of real parameters, shared by all tapes.
fn block_program(program: &Arc<Precise>, real: Vec<bool>) -> Option<Arc<BlockProgram>> {
    type Key = (usize, Vec<bool>);
    static KNOWN: OnceLock<Mutex<HashMap<Key, (Arc<Precise>, Option<Arc<BlockProgram>>)>>> = OnceLock::new();
    let mut known = KNOWN.get_or_init(Default::default).lock().unwrap();
    known
        .entry((Arc::as_ptr(program) as usize, real))
        .or_insert_with_key(|(_, real)| {
            // The source is kept as well, so that its address stays unique.
            (program.clone(), BlockProgram::new(&program.export_instructions(), real).map(Arc::new))
        })
        .1
        .clone()
}

/// Operands of an elementary operation; `None` for the other nodes.
fn operands(tape: &Tape, i: u32) -> [Option<u32>; 3] {
    let node = tape.nodes[i as usize];
    match node.op {
        Op::Add | Op::Sub | Op::Mul | Op::Div | Op::Atan2 | Op::Powf => [Some(node.a), Some(node.b), None],
        Op::Select => tape.selects[node.a as usize].map(Some),
        Op::Input | Op::Const | Op::Output | Op::Root | Op::RootVariable => [None; 3],
        _ => [Some(node.a), None, None],
    }
}

/// Nodes and calls which `start` depends on.
pub(crate) fn dependencies(tape: &Tape, mut stack: Vec<u32>) -> (Vec<bool>, Vec<bool>) {
    let mut needed = vec![false; tape.nodes.len()];
    let mut calls = vec![false; tape.calls.len()];
    while let Some(i) = stack.pop() {
        if std::mem::replace(&mut needed[i as usize], true) {
            continue;
        }
        let node = tape.nodes[i as usize];
        match node.op {
            Op::Output => {
                if !std::mem::replace(&mut calls[node.a as usize], true) {
                    stack.extend(tape.calls[node.a as usize].inputs.iter().flat_map(|x| [x.0, x.1]));
                }
            }
            Op::Root => {
                let r = &tape.roots[node.a as usize];
                stack.extend([r.guess, r.value, r.slope, r.variable]);
            }
            _ => stack.extend(operands(tape, i).into_iter().flatten()),
        }
    }
    (needed, calls)
}

impl Compiled {
    /// Program for the node `out` and the nodes `parts`, see [`Machine::parts`].
    pub(crate) fn new(tape: &Tape, out: u32, parts: &[u32]) -> Self {
        let n = tape.nodes.len();
        let is_zero = |i: u32| {
            let node = tape.nodes[i as usize];
            node.op == Op::Const && tape.constants[node.a as usize] == 0.0
        };
        // Everything the result or a comparison depends on.
        let guarded = tape.guards.iter().flat_map(|g| [g.a, g.b]);
        let results = || std::iter::once(out).chain(parts.iter().copied());
        let (needed, _) = dependencies(tape, results().chain(guarded).collect());
        // Order of execution. The body of a root search is kept together at the place of its solution.
        let mut body_of = vec![u32::MAX; n];
        for (k, r) in tape.roots.iter().enumerate() {
            let mut inside = vec![r.variable];
            body_of[r.variable as usize] = k as u32;
            for i in r.first..r.last {
                if operands(tape, i).into_iter().flatten().any(|x| inside.contains(&x)) {
                    inside.push(i);
                    body_of[i as usize] = k as u32;
                }
            }
        }
        enum Item {
            Node(u32),
            Root(u32, u32),
            Call(u32),
        }
        let mut order = Vec::new();
        let mut call_done = vec![false; tape.calls.len()];
        for i in 0..n as u32 {
            if !needed[i as usize] || body_of[i as usize] != u32::MAX {
                continue;
            }
            match tape.nodes[i as usize].op {
                Op::Input | Op::Const | Op::RootVariable => {}
                Op::Output => {
                    let c = tape.nodes[i as usize].a;
                    if !std::mem::replace(&mut call_done[c as usize], true) {
                        order.push(Item::Call(c));
                    }
                }
                Op::Root => order.push(Item::Root(tape.nodes[i as usize].a, i)),
                _ => order.push(Item::Node(i)),
            }
        }
        let body = |k: u32| -> Vec<u32> {
            let r = &tape.roots[k as usize];
            (r.first..r.last).filter(|&i| needed[i as usize] && body_of[i as usize] == k).collect()
        };
        let operands = |i: u32| operands(tape, i);
        // Last use of every node, as position in `order`.
        const FOREVER: usize = usize::MAX;
        let mut last = vec![0_usize; n];
        for (t, item) in order.iter().enumerate() {
            let mut touch = |i: u32| last[i as usize] = last[i as usize].max(t);
            match item {
                Item::Node(i) => operands(*i).into_iter().flatten().for_each(&mut touch),
                Item::Root(k, _) => {
                    let r = &tape.roots[*k as usize];
                    [r.guess, r.value, r.slope, r.variable].into_iter().for_each(&mut touch);
                    for i in body(*k) {
                        touch(i);
                        operands(i).into_iter().flatten().for_each(&mut touch);
                    }
                }
                Item::Call(c) => {
                    tape.calls[*c as usize].inputs.iter().flat_map(|x| [x.0, x.1]).for_each(&mut touch)
                }
            }
        }
        results().for_each(|i| last[i as usize] = FOREVER);
        for g in &tape.guards {
            last[g.a as usize] = FOREVER;
            last[g.b as usize] = FOREVER;
        }
        // Constants and inputs have fixed slots; the others reuse free ones.
        let mut slot = vec![u32::MAX; n];
        let mut slots = 0_u32;
        let (mut constants, mut inputs) = (Vec::new(), Vec::new());
        for i in 0..n {
            let node = tape.nodes[i];
            if needed[i] && matches!(node.op, Op::Const | Op::Input) {
                slot[i] = slots;
                if node.op == Op::Const {
                    constants.push((slots, tape.constants[node.a as usize]));
                } else {
                    inputs.push((node.a, slots));
                }
                slots += 1;
            }
        }
        let fixed = |i: u32| matches!(tape.nodes[i as usize].op, Op::Const | Op::Input);
        let mut free: Vec<u32> = Vec::new();
        let mut expiring: Vec<Vec<u32>> = vec![Vec::new(); order.len() + 1];
        let mut take = |i: u32, t: usize, slot: &mut Vec<u32>, free: &mut Vec<u32>, expiring: &mut Vec<Vec<u32>>| {
            slot[i as usize] = free.pop().unwrap_or_else(|| {
                slots += 1;
                slots - 1
            });
            let end = last[i as usize];
            if end != FOREVER {
                expiring[end.max(t)].push(i);
            }
        };
        let (mut code, mut steps): (Vec<Ins>, Vec<Step>) = (Vec::new(), Vec::new());
        let mut segment = 0;
        let mut roots = 0;
        let emit = |i: u32, slot: &[u32], code: &mut Vec<Ins>| {
            let node = tape.nodes[i as usize];
            let [a, b, c] = operands(i).map(|x| x.map_or(0, |x| slot[x as usize]));
            code.push(Ins { op: node.op, d: slot[i as usize], a, b, c });
        };
        for (t, item) in order.iter().enumerate() {
            match item {
                Item::Node(i) => {
                    take(*i, t, &mut slot, &mut free, &mut expiring);
                    emit(*i, &slot, &mut code);
                }
                Item::Root(k, node) => {
                    if code.len() > segment {
                        steps.push(Step::Code(segment as u32, code.len() as u32));
                    }
                    let r = &tape.roots[*k as usize];
                    take(r.variable, t, &mut slot, &mut free, &mut expiring);
                    let first = code.len() as u32;
                    for i in body(*k) {
                        take(i, t, &mut slot, &mut free, &mut expiring);
                        emit(i, &slot, &mut code);
                    }
                    let last = code.len() as u32;
                    take(*node, t, &mut slot, &mut free, &mut expiring);
                    let s = |i: u32| slot[i as usize];
                    roots += 1;
                    steps.push(Step::Root(Box::new(Root {
                        index: roots - 1,
                        variable: s(r.variable),
                        guess: s(r.guess),
                        value: s(r.value),
                        slope: s(r.slope),
                        out: s(*node),
                        first,
                        last,
                    })));
                    segment = code.len();
                }
                Item::Call(c) => {
                    if code.len() > segment {
                        steps.push(Step::Code(segment as u32, code.len() as u32));
                        segment = code.len();
                    }
                    let call = &tape.calls[*c as usize];
                    let real = call.inputs.iter().map(|x| is_zero(x.1)).collect();
                    let inputs = call.inputs.iter().map(|x| (slot[x.0 as usize], slot[x.1 as usize])).collect();
                    let mut outputs = Vec::new();
                    for i in 0..n as u32 {
                        let node = tape.nodes[i as usize];
                        if node.op == Op::Output && node.a == *c && needed[i as usize] {
                            take(i, t, &mut slot, &mut free, &mut expiring);
                            outputs.push((node.b & !(1 << 31), node.b >> 31 == 1, slot[i as usize]));
                        }
                    }
                    steps.push(Step::Call(Box::new(Call {
                        program: call.program.clone(),
                        precise: call.precise.clone(),
                        block: block_program(&call.precise, real),
                        inputs,
                        outputs,
                        size: call.outputs,
                    })));
                }
            }
            for i in std::mem::take(&mut expiring[t]) {
                if !fixed(i) {
                    free.push(slot[i as usize]);
                }
            }
        }
        if code.len() > segment {
            steps.push(Step::Code(segment as u32, code.len() as u32));
        }
        let checks = tape
            .guards
            .iter()
            .map(|&Guard { a, b, ordering }| Check { a: slot[a as usize], b: slot[b as usize], ordering })
            .collect();
        Self {
            code,
            steps,
            slots: slots as usize,
            constants,
            inputs,
            checks,
            out: slot[out as usize],
            parts: parts.iter().map(|i| slot[*i as usize]).collect(),
            input_count: tape.input_count,
            roots,
            origins: tape.guard_origins.clone(),
        }
    }

    pub(crate) fn describe(&self) -> String {
        let calls = self.steps.iter().filter(|s| matches!(s, Step::Call(_))).count();
        let scalar = self.steps.iter().filter(|s| matches!(s, Step::Call(c) if c.block.is_none())).count();
        let mut sizes: Vec<_> = self
            .steps
            .iter()
            .filter_map(|s| if let Step::Call(c) = s { c.block.as_ref().map(|b| b.size()) } else { None })
            .collect();
        sizes.sort_by_key(|x| std::cmp::Reverse(x.0));
        sizes.truncate(6);
        format!("{} operations, {} calls ({scalar} point by point), {} slots, {} comparisons; largest programs (words, slots, constants, inputs) {sizes:?}", self.code.len(), calls, self.slots, self.checks.len())
    }
}

/// Scratch space of one thread.
#[derive(Default)]
pub(crate) struct Machine {
    cells: Vec<Cell>,
    block: Vec<Slot>,
    eager: HashMap<usize, EvaluatorScratch<Complex<F<f64>>>>,
    parameters: Vec<Complex<F<f64>>>,
    results: Vec<Complex<F<f64>>>,
    /// solutions of the radial searches of the last binary64 run
    solutions: Vec<Lanes>,
    wide: Vec<Wide>,
    wide_block: Vec<WideSlot>,
    precise: HashMap<usize, EvaluatorScratch<Complex<F<f128>>>>,
    pub(crate) program_time: std::time::Duration,
    /// comparisons of the last call with another outcome, as (number, lane)
    pub(crate) failed_checks: Vec<(usize, usize)>,
}

#[target_feature(enable = "avx512f")]
unsafe fn run_code(cells: *mut Cell, code: &[Ins]) {
    for ins in code {
        // SAFETY: all slots were assigned below the allocated number of cells.
        let (a, b, d) = unsafe { (&*cells.add(ins.a as usize), &*cells.add(ins.b as usize), &mut *cells.add(ins.d as usize)) };
        let (a, b) = (a.0, b.0);
        let map = |f: fn(f64) -> f64| -> Lanes { std::array::from_fn(|l| f(a[l])) };
        d.0 = match ins.op {
            Op::Add => std::array::from_fn(|l| a[l] + b[l]),
            Op::Sub => std::array::from_fn(|l| a[l] - b[l]),
            Op::Mul => std::array::from_fn(|l| a[l] * b[l]),
            Op::Div => std::array::from_fn(|l| a[l] / b[l]),
            Op::Neg => std::array::from_fn(|l| -a[l]),
            Op::Sqrt => std::array::from_fn(|l| a[l].sqrt()),
            Op::Abs => std::array::from_fn(|l| a[l].abs()),
            Op::Exp => map(f64::exp),
            Op::Log => map(f64::ln),
            Op::Sin => map(f64::sin),
            Op::Cos => map(f64::cos),
            Op::Tan => map(f64::tan),
            Op::Asin => map(f64::asin),
            Op::Acos => map(f64::acos),
            Op::Sinh => map(f64::sinh),
            Op::Cosh => map(f64::cosh),
            Op::Tanh => map(f64::tanh),
            Op::Floor => map(f64::floor),
            Op::Select => {
                // SAFETY: as above.
                let c = unsafe { &*cells.add(ins.c as usize) }.0;
                std::array::from_fn(|l| if a[l] > 0.0 { b[l] } else { c[l] })
            }
            Op::Atan2 => std::array::from_fn(|l| a[l].atan2(b[l])),
            Op::Powf => std::array::from_fn(|l| a[l].powf(b[l])),
            Op::Input | Op::Const | Op::Root | Op::RootVariable | Op::Output => a,
        };
    }
}

impl Machine {
    /// The further results of the last binary64 run for one point.
    pub(crate) fn parts<'a>(&'a self, program: &'a Compiled, lane: usize) -> impl Iterator<Item = f64> + 'a {
        program.parts.iter().map(move |slot| self.cells[*slot as usize].0[lane])
    }
    /// The further results of the last double-double run for one point.
    pub(crate) fn precise_parts<'a>(&'a self, program: &'a Compiled, lane: usize) -> impl Iterator<Item = Dd> + 'a {
        program.parts.iter().map(move |slot| self.wide[*slot as usize].lane(lane))
    }

    /// Largest root residual that is accepted, relative to nothing: the energies are in GeV.
    const RESIDUAL: f64 = 1.0e-11;

    /// Evaluate up to `LANES` points. The result is NaN for a point which needs the standard evaluation.
    /// `moved` rounds the coefficients of the programs to the other side, see [`BlockProgram::evaluate_lanes`].
    pub(crate) fn run(&mut self, program: &Compiled, points: &[&[f64]], moved: bool) -> Lanes {
        if self.cells.len() < program.slots {
            self.cells.resize(program.slots, Cell([0.0; LANES]));
        }
        for &(slot, value) in &program.constants {
            self.cells[slot as usize].0 = [value; LANES];
        }
        for &(input, slot) in &program.inputs {
            self.cells[slot as usize].0 =
                std::array::from_fn(|l| points[l.min(points.len() - 1)][input as usize]);
        }
        let mut bad = [false; LANES];
        self.solutions.resize(program.roots.max(self.solutions.len()), [0.0; LANES]);
        for step in &program.steps {
            match step {
                // SAFETY: the binary runs on machines with AVX-512 (checked by the caller), see `run_code`.
                Step::Code(first, last) => unsafe {
                    run_code(self.cells.as_mut_ptr(), &program.code[*first as usize..*last as usize])
                },
                Step::Root(root) => self.solve(program, root, &mut bad, moved),
                Step::Call(call) => self.call(call, points.len(), moved),
            }
        }
        self.failed_checks.clear();
        for (i, check) in program.checks.iter().enumerate() {
            let (a, b) = (&self.cells[check.a as usize].0, &self.cells[check.b as usize].0);
            for l in 0..LANES {
                if a[l].partial_cmp(&b[l]) != check.ordering {
                    bad[l] = true;
                    self.failed_checks.push((i, l));
                }
            }
        }
        let out = self.cells[program.out as usize].0;
        std::array::from_fn(|l| if bad[l] { f64::NAN } else { out[l] })
    }

    /// The convex function of a counterterm ray or a cut has one positive root. Double the guess until it lies outside,
    /// then Newton steps approach the root from outside.
    ///
    /// A root is exact to rounding only, and the energies on a cut then add up to the total energy with an error of zero
    /// or one rounding step. Large terms that cancel by energy conservation leave this error times a large number, which
    /// two copies can share. With `moved` the root is three rounding steps off, so that they never do.
    fn solve(&mut self, program: &Compiled, root: &Root, bad: &mut [bool; LANES], moved: bool) {
        let body = &program.code[root.first as usize..root.last as usize];
        let mut x = self.cells[root.guess as usize].0;
        let mut outside = [false; LANES];
        let mut done = [false; LANES];
        for _ in 0..200 {
            self.cells[root.variable as usize].0 = x;
            // SAFETY: as above.
            unsafe { run_code(self.cells.as_mut_ptr(), body) };
            let (f, g) = (self.cells[root.value as usize].0, self.cells[root.slope as usize].0);
            for l in 0..LANES {
                if done[l] {
                    continue;
                }
                if !f[l].is_finite() || !g[l].is_finite() || !(x[l] > 0.0) {
                    bad[l] = true;
                    done[l] = true;
                } else if f[l] <= 0.0 && !outside[l] {
                    x[l] *= 2.0;
                } else {
                    outside[l] = true;
                    let next = x[l] - f[l] / g[l];
                    // One more step after the residual is at rounding level costs nothing and settles the last bit.
                    done[l] = f[l].abs() < Self::RESIDUAL || next == x[l];
                    x[l] = next;
                }
            }
            if done == [true; LANES] {
                break;
            }
        }
        for l in 0..LANES {
            bad[l] |= !done[l];
        }
        self.solutions[root.index] = x;
        if moved {
            x.iter_mut().for_each(|x| *x *= 1.0 + 3.0 * f64::EPSILON);
        }
        self.cells[root.out as usize].0 = x;
    }

    fn call(&mut self, call: &Call, points: usize, moved: bool) {
        let started = std::time::Instant::now();
        if let Some(block) = &call.block {
            let cells = &self.cells;
            block.evaluate_lanes(moved, &mut self.block, |i| {
                let (re, im) = call.inputs[i as usize];
                (&cells[re as usize].0, &cells[im as usize].0)
            });
            for &(output, imaginary, slot) in &call.outputs {
                self.cells[slot as usize].0 = block.output(&self.block, output as usize, imaginary);
            }
        } else {
            let scratch = self.eager.entry(Arc::as_ptr(&call.program) as usize).or_insert_with(EvaluatorScratch::new);
            for l in 0..points {
                self.parameters.clear();
                self.parameters.extend(
                    call.inputs
                        .iter()
                        .map(|&(re, im)| Complex::new(F(self.cells[re as usize].0[l]), F(self.cells[im as usize].0[l]))),
                );
                self.results.clear();
                self.results.resize(call.size, Complex::new(F(0.0), F(0.0)));
                call.program.evaluate_with(scratch, &self.parameters, &mut self.results);
                for &(output, imaginary, slot) in &call.outputs {
                    let z = &self.results[output as usize];
                    self.cells[slot as usize].0[l] = if imaginary { z.im.0 } else { z.re.0 };
                }
            }
            for l in points..LANES {
                for &(_, _, slot) in &call.outputs {
                    self.cells[slot as usize].0[l] = self.cells[slot as usize].0[points - 1];
                }
            }
        }
        self.program_time += started.elapsed();
    }

    /// The same evaluation in double-double arithmetic, after a binary64 run for the same points, whose radial solutions
    /// are the starting points. NaN for a point which needs the standard evaluation.
    pub(crate) fn run_precise(&mut self, program: &Compiled, points: &[&[f64]]) -> Lanes {
        self.run(program, points, false);
        if self.wide.len() < program.slots {
            self.wide.resize(program.slots, WIDE_ZERO);
        }
        for &(slot, value) in &program.constants {
            self.wide[slot as usize] = Wide::splat(Dd(value, 0.0));
        }
        for &(input, slot) in &program.inputs {
            self.wide[slot as usize] =
                Wide { h: std::array::from_fn(|l| points[l.min(points.len() - 1)][input as usize]), l: [0.0; LANES] };
        }
        let mut bad = [false; LANES];
        for step in &program.steps {
            match step {
                Step::Code(first, last) => run_wide(&mut self.wide, &program.code[*first as usize..*last as usize]),
                Step::Root(root) => {
                    let body = &program.code[root.first as usize..root.last as usize];
                    let mut x = Wide { h: self.solutions[root.index], l: [0.0; LANES] };
                    for _ in 0..3 {
                        self.wide[root.variable as usize] = x;
                        run_wide(&mut self.wide, body);
                        let (f, g) = (self.wide[root.value as usize], self.wide[root.slope as usize]);
                        x = x.zip(&f.zip(&g, Dd::div), Dd::sub);
                    }
                    self.wide[root.out as usize] = x;
                }
                Step::Call(call) => {
                    self.call_precise(call, points.len());
                    static SHOWN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
                    let inputs = call.inputs.iter().all(|x| self.finite(x.0) && self.finite(x.1));
                    if inputs && call.outputs.iter().any(|x| !self.finite(x.2)) && SHOWN.fetch_add(1, std::sync::atomic::Ordering::Relaxed) < 3 {
                        println!("PRECISE program without value, {}", call.block.as_ref().map_or("native".into(), |b| b.functions()));
                    }
                }
            }
        }
        for check in &program.checks {
            let (a, b) = (&self.wide[check.a as usize], &self.wide[check.b as usize]);
            for (l, bad) in bad.iter_mut().enumerate() {
                let difference = a.lane(l).sub(b.lane(l));
                *bad |= difference.0.partial_cmp(&0.0) != check.ordering;
            }
        }
        let out = self.wide[program.out as usize].h;
        static SHOWN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        if (bad[0] || !out[0].is_finite()) && SHOWN.fetch_add(1, std::sync::atomic::Ordering::Relaxed) < 3 {
            let mut functions = std::collections::BTreeSet::new();
            program.code.iter().for_each(|i| {
                functions.insert(format!("{:?}", i.op));
            });
            println!("PRECISE bad {} value {:e}, operations {functions:?}", bad[0], out[0]);
        }
        std::array::from_fn(|l| if bad[l] { f64::NAN } else { out[l] })
    }

    /// Where binary64 and double-double arithmetic part for one point (diagnostics). Both start from the same inputs.
    pub(crate) fn compare(&mut self, program: &Compiled, point: &[f64]) -> String {
        let mut out = String::new();
        self.run_precise(program, &[point]);
        for &(slot, value) in &program.constants {
            self.cells[slot as usize].0 = [value; LANES];
            self.wide[slot as usize] = Wide::splat(Dd(value, 0.0));
        }
        for &(input, slot) in &program.inputs {
            self.cells[slot as usize].0 = [point[input as usize]; LANES];
            self.wide[slot as usize] = Wide::splat(Dd(point[input as usize], 0.0));
        }
        let mut bad = [false; LANES];
        let mut shown = 0;
        let mut report = |name: String, a: f64, b: f64| {
            let relative = (a - b).abs() / b.abs().max(1e-300);
            if relative > 1e-6 && shown < 60 {
                shown += 1;
                out += &format!("\n   {name}: {a:.6e} instead of {b:.6e}, relative {relative:.1e}");
            }
        };
        for (s, step) in program.steps.iter().enumerate() {
            match step {
                Step::Code(first, last) => {
                    for i in *first as usize..*last as usize {
                        let ins = program.code[i];
                        // SAFETY: as in `run`.
                        unsafe { run_code(self.cells.as_mut_ptr(), &program.code[i..i + 1]) };
                        let (x, y) = (self.cells[ins.a as usize].0[0], self.cells[ins.b as usize].0[0]);
                        run_wide(&mut self.wide, &program.code[i..i + 1]);
                        let (a, b) = (self.cells[ins.d as usize].0[0], self.wide[ins.d as usize].h[0]);
                        report(format!("step {s} {:?} of {x:.3e} {y:.3e}", ins.op), a, b);
                    }
                }
                Step::Root(root) => {
                    self.solve(program, root, &mut bad, false);
                    let body = &program.code[root.first as usize..root.last as usize];
                    let mut x = Wide { h: self.solutions[root.index], l: [0.0; LANES] };
                    for _ in 0..3 {
                        self.wide[root.variable as usize] = x;
                        run_wide(&mut self.wide, body);
                        let (f, g) = (self.wide[root.value as usize], self.wide[root.slope as usize]);
                        x = x.zip(&f.zip(&g, Dd::div), Dd::sub);
                    }
                    self.wide[root.out as usize] = x;
                    let (a, b) = (self.cells[root.out as usize].0[0], x.h[0]);
                    report(format!("step {s} root {}, error in units of 1e-16: {:.1}", root.index, 1e16 * (a - b).abs() / b.abs()), a, b * (1.0 + 2e-6 * ((a - b).abs() > 1e-14 * b.abs()) as u8 as f64));
                }
                Step::Call(call) => {
                    self.call(call, 1, false);
                    self.call_precise(call, 1);
                    for &(output, imaginary, slot) in &call.outputs {
                        let (a, b) = (self.cells[slot as usize].0[0], self.wide[slot as usize].h[0]);
                        report(format!("step {s} program with {} inputs, output {output}{}", call.inputs.len(), if imaginary { " (im)" } else { "" }), a, b);
                    }
                }
            }
        }
        out + format!("\n   result {:.6e} instead of {:.6e}", self.cells[program.out as usize].0[0], self.wide[program.out as usize].h[0]).as_str()
    }

    fn finite(&self, slot: u32) -> bool {
        self.wide[slot as usize].h[0].is_finite() && self.wide[slot as usize].l[0].is_finite()
    }

    fn call_precise(&mut self, call: &Call, points: usize) {
        if let Some(block) = &call.block {
            let cells = &self.wide;
            block.evaluate_wide(&mut self.wide_block, |i| {
                let (re, im) = call.inputs[i as usize];
                (&cells[re as usize], &cells[im as usize])
            });
            for &(output, imaginary, slot) in &call.outputs {
                self.wide[slot as usize] = block.output_wide(&self.wide_block, output as usize, imaginary);
            }
            return;
        }
        let scratch = self.precise.entry(Arc::as_ptr(&call.precise) as usize).or_insert_with(EvaluatorScratch::new);
        let number = |x: Dd| F(QuadFloat::from(DoubleFloat::from_compensated_sum(x.0, x.1)));
        for l in 0..points {
            let parameters: Vec<Complex<F<f128>>> = call
                .inputs
                .iter()
                .map(|&(re, im)| Complex::new(number(self.wide[re as usize].lane(l)), number(self.wide[im as usize].lane(l))))
                .collect();
            let mut results = vec![Complex::new(number(Dd(0.0, 0.0)), number(Dd(0.0, 0.0))); call.size];
            call.precise.evaluate_with(scratch, &parameters, &mut results);
            for &(output, imaginary, slot) in &call.outputs {
                let z = &results[output as usize];
                let [h, low] = if imaginary { &z.im } else { &z.re }.0.double_double_limbs().unwrap_or([f64::NAN; 2]);
                self.wide[slot as usize].set(l, Dd(h, low));
            }
        }
        for l in points..LANES {
            for &(_, _, slot) in &call.outputs {
                let x = self.wide[slot as usize].lane(points - 1);
                self.wide[slot as usize].set(l, x);
            }
        }
    }
}

fn run_wide(cells: &mut [Wide], code: &[Ins]) {
    #[target_feature(enable = "avx512f,fma")]
    unsafe fn fast(cells: &mut [Wide], code: &[Ins]) {
        run_wide_code(cells, code);
    }
    if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("fma") {
        // SAFETY: the features are checked.
        unsafe { fast(cells, code) }
    } else {
        run_wide_code(cells, code)
    }
}

#[inline(always)]
fn run_wide_code(cells: &mut [Wide], code: &[Ins]) {
    for ins in code {
        let (a, b) = (cells[ins.a as usize], cells[ins.b as usize]);
        cells[ins.d as usize] = match ins.op {
            Op::Add => a.zip(&b, Dd::add),
            Op::Sub => a.zip(&b, Dd::sub),
            Op::Mul => a.zip(&b, Dd::mul),
            Op::Div => a.zip(&b, Dd::div),
            Op::Neg => a.map(Dd::neg),
            Op::Sqrt => a.map(Dd::sqrt),
            Op::Abs => a.map(|x| if x.0 < 0.0 { x.neg() } else { x }),
            Op::Exp => a.map(Dd::exp),
            Op::Log => a.map(Dd::ln),
            Op::Select => {
                let c = cells[ins.c as usize];
                let mut out = WIDE_ZERO;
                for l in 0..LANES {
                    out.set(l, if a.h[l] > 0.0 { b.lane(l) } else { c.lane(l) });
                }
                out
            }
            Op::Input | Op::Const | Op::Root | Op::RootVariable | Op::Output => a,
            // Not needed so far: the standard evaluation takes over.
            _ => Wide::splat(Dd(f64::NAN, f64::NAN)),
        };
    }
}
