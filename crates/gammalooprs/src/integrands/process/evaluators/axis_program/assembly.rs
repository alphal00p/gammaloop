//! GNU assembler source of the functions which evaluate an
//! [`AxisProgram`](super::AxisProgram).
//!
//! The straight-line code of a large program reaches gigabytes of text. It is
//! therefore written to a stream as it is generated, and assembled without a
//! pass through a C++ compiler. Each program becomes a hidden function
//! `{name}_body(scratch, inputs, outputs)`, which a small C++ wrapper calls
//! after it has prepared the memory. Library functions are reached through
//! hidden C++ trampolines, compiled with the flags of the wrapper.
//!
//! The body follows the System V AMD64 calling convention. It keeps the base
//! addresses of its memory in registers, each offset by [`BIAS`] bytes:
//! scratch memory and constants in the callee-saved `rbx` and `rbp`, inputs
//! and outputs in `rsi` and `rdi`, which it restores from `r12` and `r13`
//! after each library call. No base register needs a REX prefix, which keeps
//! the instructions short.

use std::collections::BTreeSet;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::io::{Error as IoError, Write};

use itertools::Itertools;
use thiserror::Error;

use super::Function;

/// Offset of each base address, which centres the range of one-byte
/// displacements.
pub(super) const BIAS: isize = 128;

/// Whether the target assembles and links the generated code: x86-64 with ELF
/// objects and the System V calling convention, as on Linux and the BSDs. The
/// assembly uses ELF directives and relocations, such as `.type`, `.hidden` and
/// `@PLT`, which neither Mach-O nor COFF assemblers accept, and Windows passes
/// arguments in other registers.
pub(crate) const HAS_ELF_SYSV_X64: bool = cfg!(all(
    target_arch = "x86_64",
    any(
        target_os = "linux",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd"
    )
));

/// C++ headers of the wrappers of the generated functions.
pub(in crate::integrands::process::evaluators) const CPP_PRELUDE: &str =
    "#include <cmath>\n#include <complex>\n#include <cstddef>\n#include <cstdint>\n";

/// Callee-saved registers which the body saves: the two bases and the copies of
/// the other two.
const SAVED: [&str; 4] = ["%rbx", "%rbp", "%r12", "%r13"];

/// Why a program has no native code.
#[derive(Debug, Error)]
pub(in crate::integrands::process::evaluators) enum ExportError {
    /// The generator does not suit the program, which then stays in the
    /// arithmetic of Symbolica.
    #[error("{0}")]
    Unsuitable(String),
    #[error("cannot write the assembly of an evaluator")]
    Io(#[from] IoError),
}

/// The C++ entry point of a function whose body is written as assembly.
#[derive(Clone, Debug)]
pub(in crate::integrands::process::evaluators) struct EntryPoint {
    /// Source of the entry point, with the declaration of the body and the
    /// trampolines of the library functions which it calls.
    pub(in crate::integrands::process::evaluators) cpp: String,
    /// Instructions of the body.
    pub(in crate::integrands::process::evaluators) instructions: usize,
}

/// Fail unless every displacement into `count` values of `bytes` each fits into
/// the 32 bits which an x86-64 address encodes.
pub(super) fn check_displacements(
    count: usize,
    bytes: usize,
    memory: &str,
) -> Result<(), ExportError> {
    count
        .checked_mul(bytes)
        .and_then(|extent| i32::try_from(extent).ok())
        .map(|_| ())
        .ok_or_else(|| {
            ExportError::Unsuitable(format!(
                "{memory} of {count} values exceeds 32-bit displacements"
            ))
        })
}

/// Memory which a generated function addresses relative to a base register.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Base {
    Scratch,
    Constants,
    Inputs,
    Outputs,
}

impl Base {
    /// The register which holds the base address, offset by [`BIAS`] bytes.
    pub(super) fn register(self) -> &'static str {
        match self {
            Self::Scratch => "%rbx",
            Self::Constants => "%rbp",
            Self::Inputs => "%rsi",
            Self::Outputs => "%rdi",
        }
    }
}

/// A memory operand, `displacement` bytes from its biased base register.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Address {
    base: Base,
    displacement: isize,
}

impl Address {
    /// The address `offset` bytes into the memory of `base`.
    pub(super) fn new(base: Base, offset: usize) -> Self {
        Self {
            base,
            displacement: offset as isize - BIAS,
        }
    }

    /// The address `bytes` further on.
    pub(super) fn after(self, bytes: usize) -> Self {
        Self {
            displacement: self.displacement + bytes as isize,
            ..self
        }
    }
}

impl Display for Address {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{}({})", self.displacement, self.base.register())
    }
}

/// The body of one function, written to a stream as it is generated. A
/// failed write is remembered, and reported when the body is finished.
pub(super) struct Assembly<'a> {
    out: &'a mut dyn Write,
    error: Option<IoError>,
    /// Name of the entry point which calls the body.
    function_name: &'a str,
    instructions: usize,
    functions: BTreeSet<Function>,
}

impl<'a> Assembly<'a> {
    /// Begin the body of the entry point `function_name`: save the registers
    /// which it uses and load the base addresses.
    pub(super) fn begin(out: &'a mut dyn Write, function_name: &'a str) -> Self {
        let mut assembly = Self {
            out,
            error: None,
            function_name,
            instructions: 0,
            functions: BTreeSet::new(),
        };
        let body = assembly.body_name();
        assembly.write(format_args!(
            "\t.text\n\t.p2align 4\n\t.globl {body}\n\t.hidden {body}\n\t.type {body}, @function\n{body}:\n\t.cfi_startproc\n"
        ));
        for (index, register) in SAVED.into_iter().enumerate() {
            let offset = 8 * (index + 2);
            assembly.instruction(format_args!("pushq {register}"));
            assembly.write(format_args!(
                "\t.cfi_def_cfa_offset {offset}\n\t.cfi_offset {register}, -{offset}\n"
            ));
        }
        // Calls require a stack aligned to 16 bytes, which the return address
        // and the saved registers leave misaligned by eight.
        assembly.instruction("subq $8, %rsp");
        assembly.write(format_args!(
            "\t.cfi_def_cfa_offset {}\n",
            8 * (SAVED.len() + 2)
        ));
        let [scratch, constants, inputs, outputs] =
            [Base::Scratch, Base::Constants, Base::Inputs, Base::Outputs].map(Base::register);
        let [_, _, input_copy, output_copy] = SAVED;
        // `rdi` holds the scratch memory until it receives the outputs.
        assembly.instruction(format_args!("leaq {BIAS}(%rdi), {scratch}"));
        assembly.instruction(format_args!("leaq {BIAS}(%rsi), {inputs}"));
        assembly.instruction(format_args!("leaq {BIAS}(%rdx), {outputs}"));
        assembly.instruction(format_args!(
            "leaq {}+{BIAS}(%rip), {constants}",
            assembly.constants_label()
        ));
        assembly.instruction(format_args!("movq {inputs}, {input_copy}"));
        assembly.instruction(format_args!("movq {outputs}, {output_copy}"));
        assembly
    }

    /// Name of the body of the entry point `function_name`.
    fn body_name(&self) -> String {
        format!("{}_body", self.function_name)
    }

    fn constants_label(&self) -> String {
        format!(".L{}_constants", self.function_name)
    }

    /// Number of instructions written so far.
    pub(super) fn instructions(&self) -> usize {
        self.instructions
    }

    pub(super) fn instruction(&mut self, instruction: impl Display) {
        self.write(format_args!("\t{instruction}\n"));
        self.instructions += 1;
    }

    fn write(&mut self, text: impl Display) {
        if self.error.is_none()
            && let Err(error) = write!(self.out, "{text}")
        {
            self.error = Some(error);
        }
    }

    /// Call `function` with its arguments in `xmm0` and `xmm1`. The result is
    /// in `xmm0`; every other caller-saved register may be overwritten, and the
    /// bases of the inputs and outputs are restored.
    pub(super) fn call(&mut self, function: Function) {
        self.functions.insert(function);
        let [_, _, input_copy, output_copy] = SAVED;
        let function_name = self.function_name;
        self.instruction(format_args!("call {function_name}_{}@PLT", function.name()));
        self.instruction(format_args!(
            "movq {input_copy}, {}",
            Base::Inputs.register()
        ));
        self.instruction(format_args!(
            "movq {output_copy}, {}",
            Base::Outputs.register()
        ));
    }

    /// Abandon the body because of `error`. A failed write is reported
    /// instead, since the stream then holds an incomplete body whatever else
    /// went wrong.
    pub(super) fn abandon(self, error: ExportError) -> ExportError {
        self.error.map_or(error, ExportError::Io)
    }

    /// Return from the body, which is followed by its `constants`, aligned to
    /// `alignment` bytes, a power of two. Returns the C++ declarations of the
    /// body and of the trampolines which it calls.
    pub(super) fn finish(
        mut self,
        constants: &[u64],
        alignment: usize,
    ) -> Result<String, ExportError> {
        debug_assert!(
            alignment.is_power_of_two(),
            "constants are aligned to a power of two, not {alignment}"
        );
        let body = self.body_name();
        self.instruction(format_args!("addq $8, %rsp"));
        self.write(format_args!(
            "\t.cfi_def_cfa_offset {}\n",
            8 * (SAVED.len() + 1)
        ));
        for (index, register) in SAVED.into_iter().enumerate().rev() {
            self.instruction(format_args!("popq {register}"));
            self.write(format_args!("\t.cfi_def_cfa_offset {}\n", 8 * (index + 1)));
        }
        self.instruction("ret");
        self.write(format_args!(
            "\t.cfi_endproc\n\t.size {body}, .-{body}\n\t.section .rodata\n\t.p2align {}\n{}:\n",
            alignment.trailing_zeros(),
            self.constants_label()
        ));
        for chunk in &constants.iter().chunks(4) {
            let chunk = chunk.map(|bits| format!("{bits:#x}")).join(", ");
            self.write(format_args!("\t.quad {chunk}\n"));
        }
        // The library keeps a stack which is not executable.
        self.write("\t.section .note.GNU-stack,\"\",@progbits\n");
        if let Some(error) = self.error {
            return Err(error.into());
        }

        let trampolines = self
            .functions
            .iter()
            .map(|function| {
                let name = function.name();
                let (parameters, arguments) = if *function == Function::Pow {
                    ("double x, double y", "x, y")
                } else {
                    ("double x", "x")
                };
                // Compiled with the flags of the wrapper, as the function was when
                // the program was C++. Each call evaluates one point, so it stays as
                // precise as in the scalar program.
                format!(
                    "extern \"C\" __attribute__((visibility(\"hidden\"))) double {}_{name}({parameters}) {{ return std::{name}({arguments}); }}\n",
                    self.function_name
                )
            })
            .join("");
        Ok(format!(
            "{trampolines}extern \"C\" __attribute__((visibility(\"hidden\"))) void {body}(double *scratch, const void *inputs, void *outputs);\n"
        ))
    }
}
