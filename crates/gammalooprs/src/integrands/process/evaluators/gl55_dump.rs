//! Scratch experiment (session gammaloop-55): write every f64 program and the calls made to it to disk.
//! GL55_DUMP=<dir> switches it on, GL55_DUMP_CALLS limits the number of recorded calls.
use super::GenericEvaluator;
use crate::utils::F;
use spenso::algebra::complex::Complex;
use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::sync::{Mutex, OnceLock};
use symbolica::evaluate::{ExportedInstructions, Instruction, Slot};

struct Dump {
    dir: String,
    ids: HashMap<usize, u32>,
    calls: BufWriter<std::fs::File>,
    count: usize,
    limit: usize,
}

static DUMP: OnceLock<Option<Mutex<Dump>>> = OnceLock::new();

fn dump() -> Option<&'static Mutex<Dump>> {
    DUMP.get_or_init(|| {
        let dir = std::env::var("GL55_DUMP").ok()?;
        std::fs::create_dir_all(&dir).ok()?;
        let calls = BufWriter::with_capacity(1 << 22, std::fs::File::create(format!("{dir}/calls.bin")).ok()?);
        let limit = std::env::var("GL55_DUMP_CALLS").ok().and_then(|v| v.parse().ok()).unwrap_or(20000);
        Some(Mutex::new(Dump { dir, ids: HashMap::new(), calls, count: 0, limit }))
    })
    .as_ref()
}

fn put(out: &mut Vec<u8>, v: u32) {
    out.extend_from_slice(&v.to_le_bytes());
}

fn slot(s: &Slot) -> u32 {
    match s {
        Slot::Param(i) => *i as u32,
        Slot::Const(i) => 1 << 30 | *i as u32,
        Slot::Temp(i) => 2 << 30 | *i as u32,
        Slot::Out(i) => 3 << 30 | *i as u32,
    }
}

/// Layout (u32 words): input, output, temporaries, constants, sub-evaluators, instructions; constants as f64 pairs;
/// instructions; then the sub-evaluators in the same layout.
fn write_program(out: &mut Vec<u8>, p: &ExportedInstructions<Complex<F<f64>>>) {
    for v in [p.input_count, p.output_count, p.temporary_count, p.constants.len(), p.sub_evaluators.len(), p.instructions.len()] {
        put(out, v as u32);
    }
    for c in &p.constants {
        out.extend_from_slice(&c.re.0.to_le_bytes());
        out.extend_from_slice(&c.im.0.to_le_bytes());
    }
    for i in &p.instructions {
        match i {
            Instruction::Add(o, a, n) | Instruction::Mul(o, a, n) => {
                put(out, if matches!(i, Instruction::Add(..)) { 0 } else { 1 });
                put(out, slot(o));
                put(out, a.len() as u32);
                put(out, *n as u32);
                a.iter().for_each(|s| put(out, slot(s)));
            }
            Instruction::Pow(o, b, e, _) => {
                put(out, 2);
                put(out, slot(o));
                put(out, slot(b));
                put(out, *e as i32 as u32);
            }
            Instruction::Powf(o, b, e, _) => {
                put(out, 3);
                put(out, slot(o));
                put(out, slot(b));
                put(out, slot(e));
            }
            Instruction::Fun(o, f, _) => {
                let (symbol, tags, args) = &**f;
                let sub = p.sub_evaluators.iter().position(|s| s.symbol == *symbol && s.tags == *tags);
                put(out, 4);
                put(out, slot(o));
                put(out, sub.map_or(u32::MAX, |s| s as u32));
                put(out, args.len() as u32);
                args.iter().for_each(|s| put(out, slot(s)));
                let name = symbol.get_name().as_bytes();
                put(out, name.len() as u32);
                out.extend_from_slice(name);
            }
            Instruction::Assign(o, v) => {
                put(out, 5);
                put(out, slot(o));
                put(out, slot(v));
            }
            Instruction::IfElse(c, l) => {
                put(out, 6);
                put(out, slot(c));
                put(out, *l as u32);
            }
            Instruction::Goto(l) => {
                put(out, 7);
                put(out, *l as u32);
            }
            Instruction::Label(l) => {
                put(out, 8);
                put(out, *l as u32);
            }
            Instruction::Join(o, c, a, b) => {
                put(out, 9);
                for s in [o, c, a, b] {
                    put(out, slot(s));
                }
            }
        }
    }
    for s in &p.sub_evaluators {
        write_program(out, &s.instructions);
    }
}

/// Record a call: program id, number of parameters, number of outputs, seconds, parameters, outputs.
pub(super) fn record(evaluator: &GenericEvaluator, params: &[Complex<F<f64>>], result: &[Complex<F<f64>>], seconds: f64) {
    let Some(dump) = dump() else { return };
    let mut d = dump.lock().unwrap();
    if d.count >= d.limit {
        return;
    }
    d.count += 1;
    let key = evaluator as *const GenericEvaluator as usize;
    let next = d.ids.len() as u32;
    let id = *d.ids.entry(key).or_insert(next);
    if id == next {
        let mut out = Vec::new();
        write_program(&mut out, &evaluator.f64_eager.export_instructions());
        std::fs::write(format!("{}/prog_{id}.bin", d.dir), out).unwrap();
    }
    let mut out = Vec::with_capacity(20 + 16 * (params.len() + result.len()));
    put(&mut out, id);
    put(&mut out, params.len() as u32);
    put(&mut out, result.len() as u32);
    out.extend_from_slice(&seconds.to_le_bytes());
    for c in params.iter().chain(result) {
        out.extend_from_slice(&c.re.0.to_le_bytes());
        out.extend_from_slice(&c.im.0.to_le_bytes());
    }
    d.calls.write_all(&out).unwrap();
    if d.count == d.limit || d.count % 256 == 0 {
        d.calls.flush().unwrap();
    }
}

/// Mark the start of a point (one stability-level evaluation of one sample).
pub(crate) fn mark(kind: u32) {
    let Some(dump) = dump() else { return };
    let mut d = dump.lock().unwrap();
    if d.count >= d.limit {
        return;
    }
    let mut out = Vec::new();
    put(&mut out, u32::MAX);
    put(&mut out, kind);
    put(&mut out, 0);
    out.extend_from_slice(&0f64.to_le_bytes());
    d.calls.write_all(&out).unwrap();
}
