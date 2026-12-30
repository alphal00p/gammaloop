//! Programs shared between clones of an evaluator: clones keep one copy of the instructions and get their own stack.
use super::block::BlockProgram;
use crate::utils::F;
use spenso::algebra::complex::Complex;
use std::sync::{Arc, Mutex};
use symbolica::evaluate::{EvaluatorScratch, ExpressionEvaluator};

pub struct SharedProgram<T> {
    program: Arc<ExpressionEvaluator<T>>,
    scratch: Option<EvaluatorScratch<T>>,
}
impl<T> From<ExpressionEvaluator<T>> for SharedProgram<T> {
    fn from(program: ExpressionEvaluator<T>) -> Self {
        Self { program: Arc::new(program), scratch: None }
    }
}
impl<T> Clone for SharedProgram<T> {
    fn clone(&self) -> Self {
        Self { program: self.program.clone(), scratch: None }
    }
}
impl<T: std::fmt::Debug> std::fmt::Debug for SharedProgram<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.program.fmt(f)
    }
}
impl<T> std::ops::Deref for SharedProgram<T> {
    type Target = ExpressionEvaluator<T>;
    fn deref(&self) -> &Self::Target {
        &self.program
    }
}
impl<T> SharedProgram<T> {
    pub(crate) fn program(&self) -> Arc<ExpressionEvaluator<T>> {
        self.program.clone()
    }
}
impl<T: symbolica::domains::float::ElementaryFunctions> SharedProgram<T> {
    pub fn evaluate(&mut self, params: &[T], out: &mut [T]) {
        self.program.evaluate_with(self.scratch.get_or_insert_with(EvaluatorScratch::new), params, out)
    }
    pub fn evaluate_single(&mut self, params: &[T]) -> T {
        let mut out = T::new_zero();
        self.evaluate(params, std::slice::from_mut(&mut out));
        out
    }
}
impl<T> bincode::Encode for SharedProgram<T>
where
    ExpressionEvaluator<T>: bincode::Encode,
{
    fn encode<E: bincode::enc::Encoder>(&self, encoder: &mut E) -> Result<(), bincode::error::EncodeError> {
        self.program.as_ref().encode(encoder)
    }
}
impl<Context, T> bincode::Decode<Context> for SharedProgram<T>
where
    ExpressionEvaluator<T>: bincode::Decode<Context>,
{
    fn decode<D: bincode::de::Decoder<Context = Context>>(decoder: &mut D) -> Result<Self, bincode::error::DecodeError> {
        Ok(ExpressionEvaluator::<T>::decode(decoder)?.into())
    }
}

/// Block form of one f64 program, built at the first call from the parameters that turn out to be real.
#[derive(Clone, Default)]
pub struct BlockCell(Arc<Mutex<BlockState>>, Option<Arc<BlockProgram>>, bool);
#[derive(Default)]
struct BlockState {
    complex: Vec<bool>,
    program: Option<Arc<BlockProgram>>,
    unsupported: bool,
}
impl std::fmt::Debug for BlockCell {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("BlockCell")
    }
}
impl bincode::Encode for BlockCell {
    fn encode<E: bincode::enc::Encoder>(&self, _: &mut E) -> Result<(), bincode::error::EncodeError> {
        Ok(())
    }
}
impl<Context> bincode::Decode<Context> for BlockCell {
    fn decode<D: bincode::de::Decoder<Context = Context>>(_: &mut D) -> Result<Self, bincode::error::DecodeError> {
        Ok(Self::default())
    }
}
impl BlockCell {
    pub(crate) fn get(
        &mut self,
        program: &ExpressionEvaluator<Complex<F<f64>>>,
        params: &[Complex<F<f64>>],
    ) -> Option<Arc<BlockProgram>> {
        if self.2 {
            return None;
        }
        if let Some(block) = &self.1
            && block.accepts(params)
        {
            return self.1.clone();
        }
        let mut state = self.0.lock().unwrap();
        if state.unsupported {
            self.2 = true;
            return None;
        }
        if let Some(block) = &state.program
            && block.accepts(params)
        {
            self.1 = Some(block.clone());
            return self.1.clone();
        }
        state.complex.resize(params.len(), false);
        for (c, p) in state.complex.iter_mut().zip(params) {
            *c |= p.im.0 != 0.0;
        }
        let real: Vec<bool> = state.complex.iter().map(|c| !c).collect();
        let started = std::time::Instant::now();
        let instructions = program.export_instructions();
        state.program = (instructions.instructions.len() > 200)
            .then(|| BlockProgram::new(&instructions, &real).map(Arc::new))
            .flatten();
        state.unsupported = state.program.is_none();
        use super::fibers::report;
        report::add(&report::BUILD_NS, started.elapsed().as_nanos() as u64);
        self.1 = state.program.clone();
        self.1.clone()
    }
}
