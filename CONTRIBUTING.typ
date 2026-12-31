= Contributing

These guidelines are shared by human contributors and coding agents. They cover
the project workflow, the engineering style we want, and the subsystem-specific
constraints that are easy to miss during refactors.

== Core Engineering Principles

These rules are intentionally broad and should shape most code changes.

- Prefer one semantic boundary per concept. Before adding a trait, helper, mode,
  or adapter, look for the existing abstraction that already owns the behavior
  and extend that instead. Before adding helpers, structs, or methods, search
  similar use cases; ask maintainers only if ownership or duplication remains
  unclear after that search.
- Collapse duplicate abstractions aggressively. If two names describe the same
  responsibility, merge them and update call sites rather than keeping
  compatibility shims.
- Prefer methods, trait methods, or impl-associated functions over bare free
  functions. A helper should live on the type or trait whose invariant it uses.
- Do not preserve internal API compatibility unless explicitly requested.
  Breaking internal Rust/Python APIs is acceptable when it removes duplication
  or clarifies ownership.
- Avoid compatibility fallbacks and "old path plus new path" designs. Pick the
  clearer model and migrate usages.
- Keep changes minimal but complete: remove obsolete code paths, imports, docs,
  and call sites in the same change. Preserve useful comments and rationale
  when moving code; remove demonstrably obsolete comments with the behavior
  they describe, and ask if their relevance is unclear.
- Prefer concise, idiomatic code and remove duplication. Review the diff for
  readability before finishing; line counts are not a quality target.
- Prefer concrete return types over sentinel-style APIs. Avoid `Option` where
  `None` means "nothing happened" if the caller always needs a usable result.
- Make transformations explicit and idempotent. If recursive rewriting is
  involved, include a fixed-point check or another clear loop guard.
- Avoid relying on fragile errors for control flow when a direct predicate or
  structural check would express the intent better.
- Do not add broad helper layers just to avoid touching call sites. Update the
  call sites when the API should change.


== Investigation Discipline

- Before fixing a suspected bug, find the existing code path that should own the
  behavior.
- When asked to identify failure modes, do not patch yet; report the concrete
  failing cases and where they enter the code.
- When asked for a plan, do not make code changes until the plan is accepted.
- If a requested change looks like only a rename, stop and check whether there
  is a deeper design change implied.
- Ignore unrelated untracked local artifacts by default (editor swap files,
  scratch docs, local example edits, profiling outputs, etc.) unless the task
  clearly requires them.

=== Discrepancy Triage
<discrepancy-triage>
Before investigating an implementation mismatch at a low level, first
perform a bird\'s-eye comparison of the two complete pipelines. This
step is mandatory: it prevents a difference in a shallow representation
boundary from being debugged as a problem in shared algebra or physics.

+ Write down the inputs, requested modes, and ordered processing stages
  for both routes. Mark every stage as shared or different, and identify
  the last shared boundary and the first boundary that can produce
  different state.
+ Record the smallest result matrix that distinguishes the routes.
  Toggle one independent feature at a time, such as empty versus
  nonempty UV forest, local versus integrated counterterms, threshold
  subtraction, cut, residue order, LMB channel, orientation, evaluator
  mode, and numeric precision.
+ Apply logical exclusions before proposing causes. A mechanism shared
  by two routes cannot explain a difference between them unless the
  inputs reaching that mechanism have already diverged. An independently
  validated downstream engine is not a candidate until its two actual
  inputs are shown to differ or an identical-input A/B test fails.
+ Inspect the representation at the first differing boundary before
  tracing deeper code. Prefer durable artifacts such as
  `save standalone --json`, UV forest exports, generation reports, and
  structured debug logs. Compare branch counts, keys, maps, selectors,
  and factorized coefficients before comparing only final floating-point
  totals.
+ Reduce the mismatch hierarchically: total, graph, forest, cut, residue
  order, LMB, orientation, then individual term. Stop as soon as the
  first unequal pair is found and make that pair the reproducer.
+ For selector-local versus explicit-sum representations, compare
  `sum(selector * body)` with `sum(body)` directly. Evaluate the
  complete selector truth table and prove that each explicit branch is
  selected exactly once. Do not investigate contour, residue,
  reconstruction, or numerator machinery until this shallow
  partition-of-unity comparison passes.

Diagnostic normalization must preserve the factorization of graph
numerators, including test-only copies. Denominator-only algebra and
finite tensor-component contraction are distinct from distributing a
graph numerator. Each progress report for a discrepancy should state:
what is shared, what first differs, what has been excluded, the smallest
current reproducer, and the single next comparison that will reduce it.

==== Projected local-4D UV reconstruction stop rule
<projected-local-4d-uv-reconstruction-stop-rule>
For a projected local-4D UV-to-CFF mismatch, reconstruction must be
certified #emph[before] investigating CFF recursion, contour signs, or
residue aggregation. This is a mandatory correctness boundary, not an
optional diagnostic:

+ Retain raw post-Taylor sectors in the compatible hard sub-LMB,
  including original edge owners and provenance roles for subsequent
  outer Taylor operations. Build canonical algebra only in a separate
  projection view.
+ Resolve denominator classes by exact signed routing, mass, full
  polynomial (including its prescription), and component domain. Keep
  physical source occurrences as a separate incidence witness. Construct
  the UV skeleton from that witness; derivatives may add serial copies
  of retained lines. Contract equivalent channels only with a certified
  serial-path or pure-cycle incidence. Nonadjacent equivalent channels
  retain their original incidence; do not infer a graph from a signature
  matrix.
+ Completed hard provenance roles zero and one may transfer to a
  certified denominator class and use occurrences of that class,
  including original numerator factors. Preserve the literal
  odd-momentum sign independently of denominator evenness. A hard
  carrier without an unambiguous surviving pole class stays a fixed
  affine carrier; physical-source and soft provenance keep their
  existing meanings. New soft factors retain explicit provenance until
  outer-CFF assembly; only those factors may use an exactly certified
  off-shell routing through active cograph edges, including every fixed
  external shift.
+ Apply the exact immutable production assignment plan, including the
  signed hard/raw/parsed conversion `H = h R`, `P = r R`, and
  `H^0 = h r P^0`.
+ Substitute the source post-Taylor numerator and the reconstructed
  UV-EMR numerator into one neutral set of formal loop four-momenta (and
  the same fixed external data) and require their exact symbolic
  difference to vanish.
+ Independently require equality of denominator momentum, mass,
  multiplicity, and component domain, using `D(Q) = D(-Q)` only on the
  denominator side.

Only after both exact certificates pass may a discrepancy be attributed
to generalized-CFF input normalization, CFF generation, component
composition, or residue aggregation. The common LMB is only a coordinate
chart for this proof; it never supplies EMR ownership or CFF rank
capacity. Correctness of the EMR rewrite precedes dispatch optimization.
Production compares at most three certified proposals by their actual
native generated source-map row count, before surface conversion or
cut/host selection. Rank orders the proposals and breaks count ties; it
is not a substitute for that count or a proof of global optimality. The
selected payload and its exact assignment must stay together. Graph
numerators remain factorized, including diagnostic copies. Establish the
identity with factor-preserving rewrites and exact cancellation;
evaluations at explicit coordinates provide additional checks, not a
general symbolic proof. The worked GL04 `1zs/T2` certificate is
maintained in
#link("docs/architecture/exact-powered-denominator-cff-lifting.typ#worked-live-reproducer-gl04-temporal-square-1zst2")[`docs/architecture/exact-powered-denominator-cff-lifting.typ`];.

== Debug Logging Pattern

- Prefer `debug_tags!` plus the log filter environment variables over ad hoc
  debug files, one-off `println!`, or custom dump env vars. This keeps
  investigative output routable to display and JSONL log sinks with the same
  filtering syntax.
- Add semantic tags that describe the pipeline and subsystem, for example:
  ```rust
  debug_tags!(#uv, #integrated, #vakint, #trace;
      stage = "to_vakint_integrand_after_den_to_prop",
      reduced = %reduced_label,
      display.preview = %expr.log_print(Some(120)),
      file.expr = %expr.to_plain_string(),
      "Vakint trace"
  );
  ```
- Use a `stage` field for fine-grained ordering within a code path. Use
  concise display fields for terminal output and `file.*` fields for large or
  exact payloads. `file.*` fields are hidden from the display sink and written
  as structured JSONL logfile fields with the routing prefix stripped
  (`file.expr` is stored as `expr`).
- To capture a focused test trace to file while keeping stderr quiet, explicitly
  select Cargo so the test inherits the logging environment and local log path:
  ```bash
  GL_DISPLAY_FILTER=off \
  GL_LOGFILE_FILTER='[{#uv,#integrated,#vakint,#trace}]=debug' \
  GL_TEST_LOG_DIR=/tmp/gammaloop-test-logs \
  just profile=dev backend=cargo test gammalooprs --test test_renormalization \
    --nocapture finite_part_ghost_3loop_developed
  ```
- Use `GL_ALL_LOG_FILTER` only when display and logfile should receive the same
  filter. Otherwise prefer `GL_DISPLAY_FILTER` and `GL_LOGFILE_FILTER` so large
  `file.*` payloads can be kept out of terminal output.

== Code Quality Baseline

=== Rust
<rust-style>

==== Scope And Authority

This document defines GammaLoop's mandatory, self-contained Rust policy for
agents and human contributors. The
#link("https://google.github.io/styleguide/rustguide.html")[Google Rust Style Guide]
and #link("https://rust-lang.github.io/api-guidelines/")[Rust API Guidelines]
are source material for this policy; their rules and future updates are adopted
only through explicit changes to this document. Read this policy and applicable
local guidance before editing Rust.

Apply the policy to new and substantially modified code. Existing violations
are not precedents for new code. Keep unrelated cleanup outside the task; a
small edit does not require rewriting its surrounding module.

State exceptions alongside the affected rule, with their scope and rationale.
Numerical precision, mathematical notation, generated code, and interoperability
may need specific allowances; none is a blanket exemption. Explain any departure
outside the documented allowances in the change's review or handoff, identifying
the affected rule and why the departure is necessary.

Enforce mechanical requirements through formatting checks and selected Clippy
lints. Review the final diff against the design rules as well: passing automated
checks does not establish compliance with the whole policy. Report the relevant
validation performed and any checks that could not be completed.

==== Crates And Modules

- Prefer small, cohesive crates with narrow dependencies. When adding a coherent
  capability or substantially restructuring a subsystem, actively consider
  extracting a focused crate instead of growing an already broad crate. Use
  ownership, reuse, and dependency boundaries to guide the split. Reducing
  recompilation, enabling parallel compilation, and improving reuse of unchanged
  Nix build outputs are explicit design goals; crate boundaries and build-source
  filtering must support those goals. Existing large crates are not a target
  size for new code.
- Use conventional Cargo layout with nested modules. Prefer `foo/mod.rs` for
  modules with child files, keeping those files together under `foo/`. Leaf
  modules may use `foo.rs`. Avoid unrelated layout-only renames when extending
  an existing module tree.
- Keep parent modules focused on declarations and re-exports. Put substantial
  algorithms in child modules. Small shared types and coordination code may
  live in the parent when they connect its children.
- Keep implementation modules private. Use `pub(crate)` for items that need
  access elsewhere in the crate, and make modules public only when callers need
  that organization. Prefer explicit re-exports of the public items callers
  need over exposing implementation structure.

==== Imports And Paths

- Put imports at module scope, including trait imports. Do not place `use`
  statements inside functions or other local blocks. Imports for a test module
  belong at that module's scope.
- Use explicit imports. `use symbolica::prelude::*;` is allowed. Test modules
  may also use `use super::*;`. Other dependency preludes do not inherit the
  Symbolica exception. Import enum variants explicitly if they are needed as
  unqualified names; other glob imports are not allowed.
- Each `use` statement imports items from one source module. Group names from
  that module, as in `use std::fmt::{Debug, Display};`, and use separate
  statements for different modules instead of nested import trees.
- Outside the macro-hygiene exception below, always import referenced items and
  use their imported names instead of fully or partially qualified module or
  crate paths. Names already in scope through a language prelude or an allowed
  glob need no additional import. Resolve name collisions with import aliases,
  such as `use std::io::Error as IoError;`,
  rather than using `io::Error` or `std::io::Error` at the point of use.
- In ordinary code, the only exception to module-path qualification is calling
  a free function from another module: import its module and call
  `module::function(...)`. For example, use `mem::take(...)` after
  `use std::mem;`, rather than writing
  `std::mem::take(...)` or importing `take` directly. Alias the imported module
  if its name collides with another import.
- Use ordinary method-call syntax. Associated items on an imported type or
  `Self`, such as `Type::new()` or `Self::Item`, are distinct from module or
  crate qualification and remain valid.

==== Formatting

- Format Rust with the repository's pinned stable `rustfmt`, available through
  the Nix development environment. Use `just fmt` and the standard formatting
  with a 100-column target. Follow the formatter's output.
- Allow `#[rustfmt::skip]` only for meaningful mathematical alignment, such as
  matrices or tables, or for generated code. Keep the exemption narrowly scoped
  and explain its reason alongside the attribute or in the generator.
- Use lowercase hexadecimal digits in numeric literals. Write invisible
  characters in literals using explicit escapes, such as `\u{200d}` for a
  zero-width joiner, so their presence is visible in source.
- Keep formatting compatible with the pinned stable toolchain. Rules that its
  formatter cannot enforce, including import grouping where unsupported, remain
  review requirements. Do not require nightly-only formatting options.

==== Ownership And Borrowing

- Make ownership intentional. Prefer uniquely owned values and borrowing. Move
  values when transferring ownership; borrow when a function only needs
  temporary access.
- Prefer borrowing over cloning. First consider whether borrowing or changing
  the data flow avoids a copy. Clone when an independent value is required, or
  when borrowing would make the design substantially harder to maintain. The
  simplicity exception requires measurements showing that the cloning cost is
  acceptable for the relevant workload. Use representative benchmarks or
  profiles and record the workload and result in the review or handoff; an
  assumption that the copy is cheap is not sufficient. Check the actual cloning
  cost, especially for symbolic expressions, tensors, and evaluation loops.
- Use `Rc` and `Arc` for deliberate shared ownership when multiple owners need
  the same data and borrowing would be awkward. Cloning a reference-counted
  handle is expected and does not copy its underlying data, but still has a
  runtime cost. Apply the same measured-performance condition when choosing
  shared ownership for simplicity.

==== Function Inputs And Outputs

- Accept flexible borrowed inputs when only their contents matter: prefer
  `&str`, `&[T]`, `&T`, and `Option<&T>` over references to their owning
  containers.
- When iteration is the contract, reusable library APIs should accept
  `impl IntoIterator`. Use slices when indexing, contiguous storage, or a
  simpler internal interface matters.
- Return iterators when results naturally stream. Return a collection when
  the implementation already builds one, callers need indexing, or producing
  an owned collection is the operation's purpose.
- Use `impl Into<T>` selectively where a public API benefits from accepting
  several input types. Prefer concrete inputs internally; weigh call-site
  convenience against compilation cost, code size, and inference complexity.
- Use named enums for ambiguous boolean flags. A clear boolean operation such
  as `set_enabled(bool)` remains appropriate. Prefer a configuration object or
  a small builder on the owning type for several independent options. Named
  constructors are sufficient when there are only a few modes.

==== Errors And Diagnostics

- Use `Option` for meaningful absence. Use `Result` when callers need to
  understand why an operation failed. Avoid `None` as an ambiguous signal that
  nothing happened.
- Return errors for expected failures, including invalid user input,
  unsupported operations, I/O failures, and anticipated numerical failures.
  Propagate them with useful context.
- Use `thiserror` for typed errors in reusable Rust components, including their
  public APIs. Expose the distinctions callers need to handle failures.
- Use `eyre` results and contextual reports in application orchestration, such
  as CLI commands and Python-facing workflows. This boundary depends on the
  component's responsibility, not whether its crate name contains "api".
  Reusable library APIs still use typed errors.
- Preserve underlying errors as sources when adding context. Convert errors
  explicitly to CLI diagnostics or Python exceptions at the presentation
  boundary, preserving distinctions callers need to act on. Do not flatten
  structured errors into message strings while propagating them internally.
- At an operation boundary where an internal failure can be contained and the
  operation cleanly abandoned, prefer returning an explicit internal-error
  report. Identify it as a bug and preserve the context needed to investigate.
  Retain panics for broken internal invariants; never continue using potentially
  invalid state or turn an internal failure into a successful fallback result.
- Prefer pattern matching when it proves a value is present. When a panic is
  justified by an invariant, use `expect` with an explanation of that invariant
  and give assertions useful failure context. Tests may use straightforward
  assertions and `unwrap`.
- Use `catch_unwind` only at explicit outer boundaries for cleanup and reporting.
  The affected operation must fail; catching a panic does not establish that
  its state is safe to reuse. Do not use panic catching as ordinary error
  handling or resume work with potentially invalid state.

==== Type Design

- Use newtypes for distinct meanings or invariants, such as index domains,
  units, or validated values that could otherwise be confused. Reuse existing
  domain types and typed indices first.
- Use type aliases for readability when semantic identity stays the same.
  An alias does not establish a distinct type or enforce a new invariant.
- Prefer named fields for multi-field data. Single-field newtypes and small,
  obvious local tuples remain appropriate. Avoid APIs that make callers
  remember the meanings of tuple positions.
- Keep fields private when construction or mutation requires validation.
  Plain data containers may expose fields. Avoid getters and setters that add
  no useful contract.
- Keep mode and strategy enums private unless callers need to inspect or match
  on them.

==== Traits And Dispatch

- Prefer inherent methods for behavior belonging to one type. Introduce traits
  for meaningful generic contracts, interchangeable implementations, or
  extension methods, rather than merely organizing code.
- Implement standard traits such as `From`, `TryFrom`, `FromStr`, and `Iterator`
  when their contracts fit. Preserve GammaLoop's precision-aware semantics
  when choosing conversions.
- Eagerly implement applicable common traits for the types a crate defines,
  following the adopted
  #link("https://rust-lang.github.io/api-guidelines/interoperability.html#c-common-traits")[C-COMMON-TRAITS]
  guidance. Consider `Copy`, `Clone`, `Eq`, `PartialEq`, `Ord`, `PartialOrd`,
  `Hash`, `Debug`, `Display`, and `Default` before a current caller needs them:
  downstream crates often cannot add these implementations themselves.
  Applicability must respect the numerical and standard-trait contracts below.
  Prefer derives when they produce the correct behavior, and avoid unnecessary
  generic bounds.
- Prefer generics for reusable libraries and performance-sensitive kernels.
  Use `dyn Trait` for runtime-selected implementations or when reducing
  compilation cost and code size justifies it. Measure performance-driven
  tradeoffs.
- Use extension traits deliberately and name them `SomethingExt`. For types
  owned within the workspace, prefer adding functionality to the owning type.
- Keep shared behavior behind the primary trait method when a type implements a
  trait. Put mode selection in the implementing type's configuration rather
  than exposing parallel helper methods that bypass the trait.

==== Standard Trait Contracts

- Keep approximate comparisons in `ApproxEq` or explicitly named tolerance
  checks. `PartialEq` must respect symmetry and transitivity; implement `Eq`
  only when reflexivity also holds.
- Implement `Ord` only with a defined total ordering consistent with equality
  and `PartialOrd`. Numerical wrappers must define their NaN and signed-zero
  handling explicitly. Do not silently treat incomparable values as equal.
- Keep hashing consistent with equality: equal keys must hash identically.
  Review custom equality and hashing together, particularly for numerical
  values and cache keys.
- Use `Copy` for small, inexpensive value types, and `Clone` when duplication
  has meaningful semantics. Implementing either trait does not remove the
  performance requirements on copying. Do not add `Copy` bounds to
  precision-generic APIs merely because fixed-precision backends support them;
  arbitrary-precision values may own storage and have different cloning costs.
- Implement `Default` only for a valid, unambiguous default. Configuration
  objects should support it when sensible. If construction requires a precision
  or model context, use a context-aware constructor instead of inventing a
  default. Keep settings defaults aligned with serialization and default
  suppression as required by the settings policy below.

==== Concurrency

- Reuse existing parallel infrastructure. Prefer the established Rayon pools
  for numerical work and respect the configured core budget. Avoid creating
  threads or independent pools inside frequently called operations.
- Prefer worker-owned state and share immutable data where appropriate. Keep
  shared mutation and lock durations small. Avoid holding locks across
  callbacks, blocking I/O, or expensive computation.
- Treat poisoned locks as failures. Do not discard the poisoning error and
  continue computing with potentially invalid state.
- Give background workers an explicit lifecycle: define ownership,
  shutdown/cancellation, and error propagation. Join workers or otherwise
  ensure their completion is accounted for.
- Make reproducibility requirements explicit. Parallel changes must preserve
  the promised random-stream assignment and numerical reproducibility.
  Validate changes to reduction order against those requirements, alongside
  performance.

==== Macros And Code Generation

- Prefer ordinary functions, types, and traits when they express the
  abstraction clearly.
- Use `macro_rules!` for useful structural repetition, such as repeated
  numerical implementations.
- Introduce procedural macros only when their capabilities justify the
  complexity. Established derives such as Serde and `thiserror` remain normal
  tools.
- Keep generated code reproducible. Change its generator or source inputs;
  inspect representative expansions and test meaningful transformation
  behavior.
- Macro expansion templates may use qualified paths required for hygiene,
  such as `$crate::LogMessage`, so an expansion resolves the intended definition
  independently of the caller's imports. This exception is limited to the
  generated expansion; ordinary implementation code and macro call sites still
  follow the import rules above.

==== Naming

- Use standard Rust casing: `snake_case` for functions, methods, variables, and
  modules; `UpperCamelCase` for types, traits, and enum variants; and
  `SCREAMING_SNAKE_CASE` for constants and statics. Name operations for their
  semantic result. Avoid `*_for_<caller>` names unless the result has a
  caller-specific invariant.
- Established mathematical notation and domain abbreviations such as CFF, UV,
  and LMB are appropriate where their meaning is clear. Explain them at public
  boundaries.
- Use `as_` for cheap views, `to_` for conversions that preserve the source, and
  `into_` for consuming conversions.
- Use `new` and `try_new` for ordinary constructors, and meaningful names for
  alternatives. Add an explicit constructor alongside `From` only when it
  materially improves discoverability.
- Receiver-based construction such as `from_usize(&self, ...)` and constant
  methods such as `PI()` are allowed where they preserve the active numerical
  context. Document the reason for associated lint exemptions.
- Keep generic and lifetime names concise but informative. Single letters are
  appropriate for conventional mathematics and simple relationships; use
  descriptive names when several roles would otherwise be hard to distinguish.

==== Rust Documentation

- Document public API behavior and non-obvious internal invariants. Numerical
  API contracts should explain relevant units, conventions, precision
  assumptions, and data shapes. Avoid comments that merely repeat names.
- Include `Errors`, `Panics`, and `Safety` sections where applicable. Unsafe
  APIs must state what callers must guarantee.
- Cover every public API item with an example exercising its functionality,
  following the adopted
  #link("https://rust-lang.github.io/api-guidelines/documentation.html#c-example")[C-EXAMPLE]
  guidance. This includes public modules, traits, structs, enums, functions,
  methods, macros, and type definitions. A link to a relevant example on another
  item can provide that coverage without duplication. Apply the requirement
  within reason: examples should show useful behavior or why an API is needed,
  rather than mechanically illustrating basic Rust syntax. Prefer runnable
  examples and doctests where practical, and demonstrate normal error
  propagation with `?`.
- Keep Rust API documentation beside the code in `///` and `//!` comments using
  Rustdoc Markdown. Standalone manuals, architecture notes, and contributor
  guidance remain Typst. Use ordinary comments for implementation rationale.

==== Unsafe Code And Toolchain

- Expect unsafe code to be rare. GammaLoop's numerical algorithms and
  application logic should normally use safe Rust. Introduce `unsafe` only for
  a concrete need in low-level operations or FFI, or when representative
  benchmarks justify an optimization that safe alternatives cannot adequately
  provide. Explain why the safe alternatives are insufficient.
- Keep unsafe operations small and behind an abstraction that enforces their
  requirements. Separate them from numerical algorithms and application logic
  where practical.
- Each unsafe block or implementation needs a `SAFETY:` comment explaining why
  its obligations hold. Unsafe APIs must document caller obligations.
- Validate relevant invariants with targeted tests and, where applicable,
  Miri or sanitizers. These checks supplement the safety argument; passing
  tests does not establish soundness.
- Keep production code on the pinned stable toolchain, avoiding nightly-only
  language and library features. Specialized validation tools may use a
  separate toolchain without changing production requirements.

==== API Conventions And Initialization

- Use predictable accessors: `foo()`, `foo_mut()`, `set_foo()`, `take_foo()`, and
  `replace_foo()` according to their behavior. Provide expected companions such
  as `is_empty()` with `len()`.
- Overload operators only for meaningful mathematical or logical operations.
  Document conventions where the meaning could be ambiguous.
- Use `#[must_use]` when ignoring an output is probably a mistake, including
  pure transformations and lazy computations. Avoid redundant annotations
  when the return type already provides the warning.
- Make `const fn` a deliberate API choice for meaningful compile-time
  evaluation. Account for callers when changing that capability.
- Use `#[non_exhaustive]` selectively at external compatibility boundaries.
  Do not apply it mechanically to internal types; GammaLoop's internal APIs
  remain freely refactorable.
- Treat dependencies' `#[doc(hidden)]` items as private.
- Keep initialization explicit or controlled on first use; avoid hidden
  execution before `main`. Symbolica's managed global state, thread-local
  workspaces, and library-symbol registration are an explicit allowance.
  Use its module-scope `initialize!` mechanism when symbols must be registered
  as the global state initializes, before expressions use them. Preserve
  initializer dependencies and the existing initializer-aware lazy wrappers
  that prevent re-entry and lock-order problems. Retain the `StateMap` context
  needed to translate imported identifiers into the current state. This
  allowance covers Symbolica integration, not unrelated application startup
  work in registration callbacks.

==== Implementation Readability

- Make inferred types understandable. Add annotations where `.parse()`,
  `.into()`, or complex expressions obscure the result type. Prefer annotating
  a binding when that reads better than a turbofish.
- Choose loops or iterator chains for clarity. Keep concise transformations as
  chains; use loops for complicated control flow or side effects. Name long
  pipelines before consuming them.
- Make matching intentional. Handle variants explicitly when each needs
  consideration. Use `if let` or a deliberate wildcard when other variants are
  irrelevant; do not silently swallow newly added cases.
- Use `format!` and `write!` for interpolation and multi-part text assembly.
  Reuse buffers where allocation cost matters.
- Prefer explicit function composition over function nesting: when a value
  crosses a semantic boundary, bind it or use `From`/`TryFrom` so the
  conversion is visible at the call site.

==== Clippy And Validation

- Run checks appropriate to the affected code. Use `just check` for quick
  feedback when useful; it is not a prerequisite for every build or test run.
- Follow Clippy diligently. Run the repository's Clippy checks for relevant
  Rust changes with the pinned toolchain and configured lint set. Address
  warnings in new and substantially modified code before finishing. Report
  unrelated existing warnings and any checks that could not be completed.
- Apply suggestions with attention to semantics, numerical precision, and
  measured performance. Review automated fixes; a lint suggestion does not
  override the contracts in this guide.
- A lint exemption needs a concrete reason, such as an intentional numerical
  convention or a false positive. Name the specific lint, use the smallest
  applicable scope, and document the reason. Do not add broad suppressions or
  weaken lint settings merely to make checks pass.

=== Python
<python-style>

- Use the Ruff formatter.
- Use the native wheel commands under
  #link("#native-python")[Native Python packaging] for PyO3 development.

=== Tests

- Never weaken tests merely to make failures disappear. Fix routine fixture
  mistakes and straightforward obsolete expectations without asking,
  preserving the test's validation purpose. Ask before non-trivial or deep
  expectation changes unless they are already authorized, including changes
  required by an explicitly requested behavior change.
- During development, run checks relevant to the change. Before final review,
  prepare and upload the selected CI artifacts; NixCI runs the full suite.
- Without Nix, install `cargo-nextest` 0.9.137 or newer. The repository
  configuration enforces this minimum; update an existing installation with
  `cargo nextest self update`.
- Rust integration tests live in `tests/` with shared fixtures in
  `tests/resources/`.
- Use `just test CRATE [NEXTEST_ARGS...]` for one crate or a comma-separated
  crate list, for example `just test spenso`,
  `just test idenso,feynkit-graph,feynkit-generator`, or
  `just test gammaloop-integration-tests --test test_runs` (additional
  `-p CRATE` flags are also accepted). Prefer one multi-crate invocation over
  back-to-back per-crate runs so Cargo plans and executes the selected suites in
  one pass. Compilation uses the shared build profile (default `ci-optim`);
  `--cargo-profile` selects a Cargo profile and `--profile` selects a Nextest
  runtime profile.
- With `backend=nix`, tests reuse per-crate CI archives selected and validated
  by the Nix workspace graph. Explicit features outside the cached contexts
  are rejected before building. Runtime filters do not invalidate Nix archives.
  Nix builds or substitutes archives and a runner, then the runner executes
  tests as the invoking user outside the builder on every invocation. Building
  a runner alone does not run tests or establish a passing result.
- Cargo uses one Nextest invocation with `--workspace` or repeated `-p`
  selections, normal Cargo feature flags and `--lib` / `--test` selectors.
  Default features apply unless explicitly changed. Generated Nix contexts do not
  constrain Cargo selection. One invocation avoids repeated compilation across
  per-package contexts and produces one JUnit report for the selected tests.
  Python API tests are opt-in through `just test-python-api`, which explicitly
  enables `python-api-tests` and uses the prepared Nix runner in auto mode
  when Nix is available. Cargo requires the prepared Python environment
  described under #link("#api-python-interop")[API / Python Interop].
- `just test-all` and `just test-ci` retain whole-workspace selection.
  `just test-cargo CRATE` or `just backend=cargo test CRATE` explicitly selects
  Cargo; `just test-nix CRATE` and `just test-nix-all` remain Nix-only commands.
- A per-crate runner can also be invoked directly, with a local report directory:
  ```bash
  nix run .#test-linnest -- target/test-reports/linnest -E 'test(layout)'
  ```
  The general form is `nix run .#test-CRATE -- REPORT_DIR NEXTEST_ARGS...`.
  `nix build .#test-CRATE` prepares that executable; reports are produced only
  when it runs. With `backend=nix`, `just test` prints its fresh directory under
  `target/test-reports/`.
- After changing CI feature contexts, run `just ci-update`.
  `just development-check` runs shell-command, wheel and publication regressions;
  `just test-nix-runner`
  exercises real Nix archives, runtime selection and reuse. The separate host
  command `just test-dyndrv` exercises real dyndrv local patches, workspace edits
  and store reuse; it cannot run inside a nested Nix build sandbox.
- Pass emulated libtest arguments after `--`, for example
  `just test_gammaloop -- --skip TEST_NAME`.
- Put targeted unit tests next to the implementation they exercise.
- Use broader integration tests only for cross-module behavior.
- Add tests for edge cases that motivated the change, especially when collapsing
  duplicated logic.
- Numerator oracles must retain physical locality: edge factors depend only on
  their edge momentum, and vertex factors only on incident momenta. Non-local
  algebraic diagnostics do not certify UV subtraction or graph reconstruction.

=== Performance Benchmarks
<performance-benchmarks>

Every performance-based change, whether to generation, evaluator builds, runtime or
memory use, must add representative benchmark coverage in both places:

- *CI gate:* add a case to `benchmarks/performance/suite.toml`, with any minimal
  card or graph fixture it needs under `benchmarks/performance/`, and update the
  suite expectations in `.github/scripts/test_run_performance.py`. The case must
  exercise the changed path, gate the metric the change improves, and run in the
  fast lane; the slow lane does not run in CI.
- *Gammabench:* add the corresponding representative benchmark to
  #link("https://github.com/alphal00p/gammabench")[`alphal00p/gammabench`], then
  set `benchmarks/performance/gammabench.rev` to the complete commit ID of a
  revision that contains it.

One-off local timings do not replace either benchmark. See
#link("docs/architecture/ci.typ")[CI maintenance and measurements] for the suite
format, measurement procedure and gate policy.

=== Docs

- Documentation should explain conventions and algorithmic intent, not restate
  function names. Avoid tautological docs like "apply the convention"; say what
  the convention does.
- Keep docs synchronized with API refactors; remove references to deleted
  traits, functions, and modes.

==== Documentation Source Format

- Typst (`.typ`) is the canonical source format for standalone authored
  repository documentation, including contributor guidance, manuals,
  architecture notes, investigations, plans, and changelogs. Never add a new
  Markdown/HTML prose source or a parallel copy.
- Files named exactly `AGENTS.md` and `README.md` are the only Markdown
  compatibility exceptions: agent tooling discovers the former, while GitHub,
  Cargo, and package indexes discover the latter. Keep those files concise and
  link them to the canonical Typst documentation.
- Rustdoc comments embedded in Rust source use Markdown as required by
  Rustdoc; the standalone-document format rule does not apply to them.
- Do not add a separately maintained `README.typ`; the compatibility README is
  its own deliberately small source. This applies in every directory. Changing
  extension spelling or case (`.MD`, `.mdx`, `.HTML`, `.TYP`, and similar) does
  not create another exception; canonical Typst sources use lowercase `.typ`.
- Existing Markdown and HTML prose is legacy migration debt, not precedent for
  new files. Any change to its authored content must migrate the canonical
  source to Typst and update every registry and link in the same change instead
  of retaining both formats.
- Build outputs may use a downstream-required format, but generated output is
  not a second source and must not be checked in as hand-maintained prose.
- Architecture docs live in `docs/architecture/` and are classified by
  `docs/developers.toml`. New entries must point directly to `.typ` sources.
  Each source begins with exactly one `= Title`, matching its registry title;
  the builder supplies the page-level heading and verifies that contract.
- `docs/legacy-prose.toml` records that the pre-policy prose migration is
  complete. Its inventory must remain empty; the documentation check rejects
  additions and parallel editable copies.

==== Typst Graph Debugging

When debugging Linnest layout output from Typst, expose the graph records through
Typst metadata and inspect them with `typst query`. The metadata element must be
wrapped in markup, because Typst labels can only be attached in markup mode.

```typst
[#metadata(graph.nodes(g)) <linnest-tree-nodes>]
[#metadata(graph.edges(g)) <linnest-tree-edges>]
```

Then query the values from the same root used for compilation:

```bash
typst query --root crates crates/linnest/typst/examples/tree.typ '<linnest-tree-nodes>' --field value --pretty
typst query --root crates crates/linnest/typst/examples/tree.typ '<linnest-tree-edges>' --field value --pretty
```

This is useful for checking generated `pos`, `label-pos`, `layout-width`,
`layout-height`, `label-width`, and `label-height` values without inferring them
from the rendered PDF.

== Repository Map

- `crates/feynkit/` and `crates/feynkit-*/` hold the standalone model, graph,
  generation, CFF, kinematics, tensor-reduction, UFO, and Python-binding toolkits.
- `crates/gammalooprs/src/` holds GammaLoop-specific runtime, evaluation, and
  application integration code.
- `crates/gammaloop-api/` is the workspace member for the Rust API and Python
  bindings (`crates/gammaloop-api/src` and
  `crates/gammaloop-api/python/gammaloop`).
- `tests/` contains the integration-test crate and shared fixtures.
- `examples/` includes command cards and notebooks for end-to-end runs.
- `bin/` contains the process-tree memory watchdog used by guarded test runs.
  The repository-root `gammaloop` script launches the CLI.
- `assets/` stores schemas/data and model files (`assets/models/`).
- Rust benches live under `crates/gammalooprs/benches/`.

== Common Commands
<development-commands>

Run native tests, builds, checks, Clippy, Rustdoc, CLI commands and PyO3 packaging
through the root Just recipes. With `backend=auto`, a Linux non-root caller with
Nix, `jq`, and a configured dyndrv system store uses Hybrid for builds, Nextest
tests and listings, checks, Clippy, and runs. Other commands use Nix when
available or Cargo/Maturin otherwise. Explicit backend choices take priority.
The shell dispatcher prints the selected backend and shares the Cargo argument
construction between Cargo and dyndrv. Failures propagate from the selected
backend. The `ci-checks*` and `ci-upload*` recipes select the Nix CI workflow
directly.
`just backend=cargo COMMAND` uses host Cargo/Maturin tools when Cargo is on
`PATH`. With Nix available and Cargo absent, the dispatcher loads the pinned
native environment automatically.

The shared profile in `.config/build-profile` is `ci-optim`, matching CI.
CLI, crate builds, checks, tests and Python wheels all use it by default.
Select a different profile consistently with `just profile=dev COMMAND` or
`just profile=release COMMAND`; `GAMMALOOP_BUILD_PROFILE` provides the same
override for direct script invocations and nested commands. Explicit
`--profile PROFILE` on builds/wheels, `--cargo-profile PROFILE` on tests and
`--release` override that default. Nextest's `--profile` remains its runtime
policy selection. Extension-module linking and Python embedding retain their
distinct required features; unifying profiles does not combine those modes.

The Nix shell backend snapshots tracked file paths using JJ or Git and copies their
live contents, including uncommitted edits. Ignored build output and virtual
environments do not enter this Nix source snapshot; `target/` and `.venv/` are
excluded explicitly. Add new files to version control before relying on them
as build inputs. Temporary snapshots remain alive while commands use them and
are removed afterward.

Automatic dispatch covers these native commands. Browser/Pyodide packaging,
the separate Tydenso WASM workspace, benchmarks, and specialized documentation
exporters, catalogs and Vakint generators retain their existing workflows,
including raw Cargo commands. `just fmt` and `just clean` operate locally on
sources and build output with the selected or bootstrap-provided tooling;
they do not request Nix workspace artifact builds.

From the feature workspace root, run pinned native tools with
`./scripts/with_dev_env.sh just COMMAND`, for example
`./scripts/with_dev_env.sh just backend=cargo test linnet`. The launcher evaluates
`flake.lock` and small Nix definitions directly. A warm launch reads an owned,
GC-rooted environment from `/common/build-cache/$(id -un)/gammaloop-dev-env` when
available, or from the user's cache directory. A change to the platform, lockfile
or bootstrap selects a new entry and prunes stale sibling entries older than two
weeks. For the complete interactive toolset and workflows that
need its documentation tools or packaged renderer data, use `nix develop`.
Where the parent has an allowed shared `.envrc`, prefix the command with
`direnv exec ..` in noninteractive shells. Licensed runtime commands preserve a
nonempty exported `SYMBOLICA_LICENSE`, then use `SYMBOLICA_LICENSE_SIGNED` if
available, then read `${XDG_CONFIG_HOME:-$HOME/.config}/symbolica/license`.
Resolve the license before changing the runtime home directory. Keep its value
out of logs, version control, Nix evaluation and derivation attributes.

Nix runners execute licensed Nextest tests, doctests and documentation as the
invoking user in private source, home, cache and temporary directories. They set
`GAMMALOOP_WORKSPACE_ROOT`, `NEXTEST_WORKSPACE_ROOT` and `INSTA_WORKSPACE_ROOT`
for that invocation so fixture and snapshot lookup uses the relocated source.
Keep these relocation overrides out of persistent shell or direnv configuration:
direct stub generators also honor them, so stale values can redirect source
lookup. Runtime fixture helpers use these roots instead of assuming a compiled-in
builder path still exists. Compiled inputs remain reusable, while each runtime
invocation performs its own work and writes results to the requested local
directory.

- Build or test a selected crate (builds default to `ci-optim`):
  ```bash
  just build spenso
  just test linnest -E 'test(layout)'
  just build-cargo spenso --profile dev
  ```
- Build Rust CLI with the shared profile:
  ```bash
  just build-cli
  ```
- Build Rust CLI with stable Python ABI:
  ```bash
  just build-cli-abi
  ```
- Build and install Python API bindings into an existing virtual environment:
  ```bash
  just build-api
  ```
- Build and install Python API bindings with stable ABI:
  ```bash
  just build-api-abi
  ```
- Format and lint:
  ```bash
  just fmt
  just clippy
  ```
- Check, build Rustdoc, or run the CLI through the same command entry point:
  ```bash
  just check
  just doc
  just run --help
  ```
- If you run into a macOS linking issue complaining about a missing `__emul...`
  symbol, try building with `EXTRA_MACOS_LIBS_FOR_GNU_GCC=T`; see
  #link("crates/gammaloop-api/build.rs")[`crates/gammaloop-api/build.rs`]
  for the impact of this setting.

The root `justfile` keeps build and lint commands. Test, NixCI and drawing recipes
are imported from `just/tests.just`, `just/ci.just` and `just/drawing.just`; run all
commands from the repository as before. Use `just --list` to see them.

`just build CRATE [CARGO_ARGS...]` accepts profile, feature and target selectors.
The ordinary `build-cli` variants use the shared profile, `ufo-import`
and optional `abi3`; explicitly named release commands select `release`.
`build-cli-no-pyo3` disables Python embedding.
Nix-built binaries are atomically copied into `target/PROFILE/`
(`target/debug/` for `dev`) with fresh modification times. Keep their per-binary
GC roots in `target/nix/bin/PROFILE/BINARY` while using those executables: copied
wrappers and native libraries can still refer to the Nix store. Installing a
different binary retains the roots of previously installed binaries.
The UFO-enabled Nix CLI uses the pinned Python 3.13 runtime and renderer data;
Python wheels use the interpreter selected for packaging.
`./gammaloop` selects the newest available `release`, `perf`, `dev-optim` or
`ci-optim` binary, falling back to `debug` only when none is available. Select a
profile explicitly with
`--release`, `--perf`, `--dev-optim`, `--ci-optim` or `--debug`.

=== cargo-dyndrv development
<dyndrv-development>

`backend=dyndrv` selects the worker revision pinned in `flake.lock`
(`github:lcnbr/cargo-dyndrv`). GammaLoop supplies the compiler
environment, runtime-variable policy, and wheel export hook. The bootstrap reads
`flake.lock` directly to obtain its tools and lockfile vendor input.

```bash
just backend=dyndrv build-cli
just backend=dyndrv test linnet
just backend=dyndrv check
just backend=dyndrv clippy
just backend=dyndrv run --help
just dyndrv-promote
```

Hybrid mounts the live workspace and uses native Cargo fingerprints and
incremental state. The compiler wrapper delivers eligible store hits into
Cargo's output directories. Misses compile locally, and eligible misses queue
for `just dyndrv-promote`, which publishes canonical sandboxed results for
later builds. A crate that depends on an unverifiable or locally compiled
artifact stays local. Native library search inputs can also require local
compilation.

Hybrid uses Cargo's existing build-directory template. On `itphlies`, the
physical intermediates stay in `/common/build-cache`. With the login
`{workspace-path-hash}` template, the packaged worker accepts `--target-dir`
for final outputs. CLI binaries and Nextest reports use the normal Cargo
target layout and honor `CARGO_TARGET_DIR` and `--target-dir`. Without the
template, the worker keeps them in its state directory. Hybrid's local linker
can read the external build directory. Promoted results run in a Nix sandbox. Use
`just backend=dyndrv clean` to discard the Hybrid build directory before
measuring cold compiler reuse. It preserves the shared incremental baseline, so
also set `CARGO_DYNDRV_SHARED_INCREMENTAL=0` or `CARGO_INCREMENTAL=0` for cold
incremental measurements. Cargo owns the final files in an external target
directory.

The audited worker is available via `CARGO_DYNDRV_MODE=nix` with explicit
`backend=dyndrv`. Rustdoc export and Python wheel packaging use that mode for
their export hooks. The source staging, session records, and launchers described
below apply to the audited worker.
Rustdoc executes as the invoking user and exports HTML to `target/doc/`.
Open the exported HTML on the host. Export merges the Cargo doc tree, so
obsolete pages can remain until the documentation output is cleaned.

Hybrid expects the Cargo workspace root and relative path dependencies within
that workspace. The audited worker discovers external path dependencies and
local patches, including external workspaces and their inherited settings. Change ordinary Cargo manifests
or Cargo configuration to point at a local Symbolica checkout; no flake source
list needs updating. Commands use `--locked`: update `Cargo.lock` through the
normal Cargo workflow first when a patch or workspace change requires it. Each
local source root must belong to JJ or Git. Staging copies live selected files,
including dirty files and new nonignored modules, preserves unchanged content's
timestamps, rewrites Cargo paths and prunes deleted files. Build output,
virtual environments and credentials are excluded. Source symlinks must resolve
within the declared, selected source trees.

`just backend=dyndrv check` bypasses only the CI-specific immutable Symbolica
source pin guard so local forks can be checked while retaining native
workspace-hack feature assertions; `backend=auto` and ordinary backends run the
complete guard. Automatic selection also requires `CI` and `GITHUB_ACTIONS` to
be unset so CI callers remain on Nix.

This backend requires Linux, a non-root user and enabled unprivileged user/mount
namespaces. A Clan-managed `/etc/cargo-dyndrv/store.json` selects the shared system
Nix daemon and store. The Clan `cargo-dyndrv-store` role enables content-addressed
derivations and creates the administrator-owned `/build/cargo-dyndrv` mount point.
Clients use equal logical source paths across UIDs, with private physical stages,
targets and incremental working state. Ordinary users remain untrusted Nix users;
the integration does not add them to `trusted-users`.

Without that configuration, it uses a same-user private daemon and store.
`CARGO_DYNDRV_STORE=private` explicitly selects this isolated mode;
`CARGO_DYNDRV_STORE=system` selects the system daemon, which requires the Clan
configuration to be active. `CARGO_DYNDRV_STORE_CONFIG` selects another
configuration file. GammaLoop defaults state to
`/common/build-cache/$USER/cargo-dyndrv` when the per-user build cache is writable,
and uses `${XDG_STATE_HOME:-$HOME/.local/state}/cargo-dyndrv` elsewhere. Set
`CARGO_DYNDRV_STATE` to select another private state directory. Paths under
`/shared` resolve to the default per-user build cache on hosts that provide it.
The worker requires owned directories with mode `0700`, outside the Cargo
source roots. An explicit store or mode override to `private` or `nix`,
respectively, disables automatic Hybrid selection.
Use the `CARGO_DYNDRV_*` settings above for store selection and worker state;
legacy `GAMMALOOP_DYNDRV_*` settings do not configure those policies. Existing
state is not migrated or removed automatically.
Audited targets remain isolated by workspace and build policy while compiler
outputs can be shared in the selected store. Changing the toolchain, bootstrap metadata
or worker code starts a separate target. A new target can still reuse unchanged
immutable compiler outputs.
Licenses remain runtime inputs and are omitted from compiler requests.

Cargo's profiles and `CARGO_INCREMENTAL` select incremental compilation.
The audited worker owns and retains each compiler's incremental
state alongside its output. Failed builds retain incremental backing too, so
collection cannot silently invalidate a Cargo-fresh dependency or cache.
`CARGO_INCREMENTAL=0` explicitly disables it. Hybrid shares a per-user
incremental baseline between worktrees by default when Cargo's build directory is
external; otherwise it reports that sharing is disabled and keeps private state.
Set `CARGO_DYNDRV_SHARED_INCREMENTAL=0` to opt out.

The diagnostic `CARGO_DYNDRV_OBSERVE_INCREMENTAL=1` records actual object reuse;
its additional hashing and held descriptors are excluded from normal performance
claims.

Compiler requests retain their complete owning source root, compiler dependencies
and their source roots, declared generated inputs and additional roots referenced
by compiler arguments or forwarded environment values. Dependency source roots
remain available to procedural macros that read their own assets during downstream
expansion. An external local Symbolica checkout therefore
does not depend on unrelated edits in the GammaLoop checkout. Crates within one
local source root still share that root's invalidation. Reads across source roots
must declare the additional path through compiler arguments or environment;
implicit reads of unrelated roots are outside this source contract. Files within
each retained root are kept whole, including inputs read by procedural macros.
`NIX_BUILD_TOP` describes the builder directory, not an additional source root;
its value remains part of the compiler environment and request identity.

Vendored registry/Git packages have individual read-only mounts at stable logical
paths. Cargo's lockfile-specific directory index remains available to the session,
but each compiler request captures only its selected package trees. Adding an
unused locked dependency no longer changes an existing package's source path or
compiler inputs. Changes to selected source bytes, versions or features still
invalidate the corresponding requests.

Compiler tools and native libraries have a separate environment and closure from
session tools such as JJ, UV, Maturin and Nextest. Updating session tools alone
does not change compiler inputs. The full bootstrap and vendor closure remain
retained for command execution and launchers. Toolchain, feature, effective
compiler environment and incremental state differences can still prevent sharing;
no end-to-end speedup is promised.

For Python, use `just backend=dyndrv python-wheel gammaloop` or
`just backend=dyndrv python-develop community`. Maturin runs as the caller through
the same compiler bridge. The selected interpreter must be standard CPython for
the build machine; the bootstrap selects its matching interpreter package from
the pinned nixpkgs. Wheels retain native runtime libraries and declared rendering
resources through independent host-store roots
at `target/wheels/.nix-WHEELNAME` and, for installs, the environment's
`.nix-python/DISTRIBUTION`. Keep those roots while using the wheels. Workspace
clean does not remove them. These are native Linux development wheels that depend
on Nix-store libraries, with the same installation options as other backends.
RPATH repair applies only to the finished wheel, preserving dependency compiler
flags. Maturin's PyO3 environment and a different interpreter's compiler environment
can still prevent reuse with ordinary Rust builds or another Python version;
reuse across Cargo and Maturin requires matching compiler inputs.

Audited build and run commands install launchers at the ordinary `target/PROFILE/BINARY`
paths, so `./gammaloop` remains available after a CLI build. A launcher enters the
same source/store namespace, preserves caller arguments and working directory,
and holds the workspace lock while running. Keep its private state, retained
executable and store roots while using it; the launcher is not a portable binary.
The policy's `bootstrap-root` also retains its launcher tools in the host store.

Each audited command prints its durable session path. State retains
`workspaces/WORKSPACE/POLICY/sessions/`, `last-run.json`, staged sources and targets,
compiler receipts and the daemon log for reuse and diagnosis. Nextest reports
are also copied to the invoking workspace's `target/test-reports/dyndrv/`.
`CARGO_DYNDRV_MODE=nix just backend=dyndrv clean` removes the audited target, owned launchers
and compiler GC roots while preserving session evidence and other backends'
replacement executables. `just dyndrv-gc` collects unreferenced
private-store products; `just dyndrv-stop` stops the private daemon without
deleting state. Both refuse to act while a worker command uses the daemon.
In system-store mode these commands refuse to stop or collect the shared daemon;
the Clan/NixOS services own its lifecycle and collection policy. Workspace clean
only releases that workspace's roots and targets. Newly imported compiler inputs,
metadata and outputs receive roots before delivery, keeping them valid during
concurrent system garbage collection.
Clean targets before collecting outputs no longer needed. Preserve sessions
required for review before removing their state. `just test-dyndrv` runs the host
integration test with the pinned bootstrap Python. It retains validation
artifacts in the per-workspace `gammaloop-dyndrv-validation` directory in the
shared build cache where available, or under `${XDG_STATE_HOME:-$HOME/.local/state}`
when that path resolves outside `/shared` and the workspace checkout.
`--directory` selects another location outside `/shared` and the checkout.

Additional host qualification recipes are `just test-dyndrv-incremental`,
`just test-dyndrv-invalidation`, `just test-dyndrv-extensions` and
`just test-dyndrv-system`. They cover incremental recovery, compiler-input
invalidation, Rustdoc/wheel export and shared-store behavior. These are commands
to run against the candidate under review; historical donor results do not
establish that this FeynKit revision passes them.

An audited command leaves an `in-progress.json` marker until its compiler backing
is retained. After a hard kill or interrupted retention, run
`CARGO_DYNDRV_MODE=nix just backend=dyndrv clean` before reusing that target. Live Cargo children keep the workspace lock and daemon
lease even if their worker dies, so collection waits for those children to exit.

=== Native Python packaging
<native-python>

`just python-wheel gammaloop|community` builds a wheel;
`just python-develop gammaloop|community` also installs it. Both accept
`--profile PROFILE`, `--release`, `--python INTERPRETER` and `--out DIRECTORY`
(default `target/wheels`). Both distributions use the shared build profile,
defaulting to `ci-optim`. GammaLoop also accepts `--abi3`.
For example, after creating or activating an environment:

```bash
just python-wheel gammaloop --abi3 --out target/wheels
just profile=dev python-develop gammaloop
just profile=release build-cli
just python-develop community --python .venv/bin/python
```

Installation selects `--python` when supplied, otherwise `VIRTUAL_ENV`,
`CONDA_PREFIX`, or the repository's existing `.venv`. The interpreter must
belong to a virtual environment or match the active Conda prefix; system
installation is rejected. Nix wheels require standard CPython supported by the
pinned Nix packages. `build-api`, `build-api-abi`, `build-api-release` and
`build-api-abi-release` retain their profiles and ABI choices; their `-wheel`
variants build without installing.

All three backends build and install wheels, so rerun the command after Python
source changes as well as native changes. These commands do not make an editable
installation. Manual `maturin develop` remains available when an editable
workflow is deliberately needed; select its manifest, features and environment
explicitly.

The `gammaloop` target builds the existing `gammaloop._gammaloop` extension
with its extension-module linking features. The `community` target builds the
combined `symbolica` distribution in `examples/notebooks/symbolica-host`,
containing FeynKit, Spenso and Linnet. That host has no GammaLoop feature;
GammaLoop remains a separate extension. These targets retain their existing
package interfaces.
Use separate environments for the two distributions where their Symbolica
versions differ; do not pass objects between independently compiled kernels.
uv forces reinstallation only of the requested distribution; dependency
resolution can still install or replace other packages. Use `--no-deps` only
when the target environment already provides compatible dependencies. Provision
optional UFO-loader dependencies for workflows that use them.

Nix wheels depend on native libraries in the Nix store. Keep the retained
`ENV/.nix-python/DISTRIBUTION` root for installed wheels and the output directory's
`.nix-WHEEL_FILENAME` root for exported wheels while they are in use.
Here `DISTRIBUTION` is `gammaloop` or `symbolica`. Copying the wheel alone does
not make it portable. The packaged initializer defaults `SYMBOLICA_DATA_DIRECTORY`
to the retained renderer data, preserving an explicitly set value. User licensing
is still required for library use.

== CI Readiness
<ci-readiness>

The `final-review` label identifies PRs ready for final review. Merging requires
an open, non-draft PR with this label, explicit top-level `enable = true` in
`nix-ci.nix`, and successful required CI checks. Draft and unlabeled PRs are
valid work in progress; their readiness gate intentionally fails to block merging.

During implementation, agents set `enable = false` unless explicitly instructed
otherwise. Human contributors may enable CI earlier. Read-only investigations
do not change the toggle. Keep `enable = true` on `main`.

Before requesting final review:

+ For performance-based changes, add the required CI gate and gammabench
  coverage described under #link(<performance-benchmarks>)[Performance Benchmarks].
+ Set top-level `enable = true` in `nix-ci.nix`.
+ On `itphlies`, reuse/download matching cache outputs through Nix substitution.
  Run static checks and prepare/upload the selected runtime producers against
  the final code when credentials are available, following the cache workflow
  below. Runtime tests run in NixCI after the push.
+ Push the prepared code, mark the PR non-draft, then apply `final-review`.

When returning to development, remove `final-review` and commit
`enable = false`. The label gates merging; the committed toggle controls NixCI
work independently, and changing either does not cancel already-running NixCI
jobs. Full GitHub Actions build workflows run automatically on pushes to `main`, not
on PRs, merge groups, or feature-branch pushes. Existing manual runs, schedules,
and release-tag publishing remain available. The lightweight NixCI readiness
check still runs on PR and merge-group events because it is required to merge.
After configuration validation, it runs a paired performance comparison for
relevant changes on same-repository final-review PRs and merge-group commits.
Documentation-only PR changes skip that comparison. The separate main-push
workflow records fresh gammabench measurements for every merge. See #link("docs/architecture/ci.typ")[CI maintenance and
measurements] for the workload, coverage limits and trigger policy.

Edit only the top-level toggle manually: `just ci-update` preserves it while
regenerating the scheduling configuration. Missing or nonboolean toggles and
other generated-content drift fail validation. `dependency-discovery.enable`
is independent and must not be used to disable CI. Local checks and uploads
remain available with NixCI disabled.

== NixCI Cache
<nixci-cache>

See #link("docs/architecture/ci.typ")[CI maintenance and measurements] for the build design, measured
results, branch migration and `just ci-report` usage.

Before final review, contributors and agents must run the selected static checks
locally and upload compiled runtime producers when cache credentials are available.
NixCI runs the selected runtime suite after the push.
Ordinary development pushes require checks relevant to the change, not the full
suite and upload cycle.
Work from the repository root; enter `nix develop` if you need the pinned Just
and build tools. Stage newly added files first so the Git-backed flake sees them.

`just check` performs compilation checking through the selected backend; it does
not run tests. For the selected CI suite without uploading:

```sh
just ci-checks
```

This runs the selected Rust and Python tests, Clippy, doctests, formatting,
workspace/CI graph checks, and the full documentation publication check. The
documentation check validates generated inputs, renders latest and snapshot
sites, checks their HTML, and exercises publication behavior. Licensed checks,
including documentation, load a license at runtime as described in
#link("#development-commands")[Common Commands]. Every licensed runtime
invocation executes, even when its runner and compiled inputs are cached.
`nix flake check` builds the public unlicensed checks, including the CLI,
standalone Rustdoc, persistent Typst renderer and WASM checks. It does not run
the licensed suite; use `just ci-checks` for that.

The separate `gammaloop-nextest-browser` runtime check runs real Chromium/widget
tests with pinned Nix browser and Python dependencies, plus native fixture
producers. Run it explicitly with
`nix run .#nix-ci-check-gammaloop-nextest-browser -- target/test-reports/browser`.
The ordinary Spynso suite includes paging even without AnyWidget; its live-widget
case skips when the optional package is absent. See
#link("docs/architecture/ci.typ")[the CI inventory] for browser coverage and inputs.
Browser runners reject Nextest stress options before launching their native tests.

`just test-nix-all`, `just doctest-nix` and the documentation step in
`just ci-checks` run the executable packages `nix-ci-check-gammaloop-nextest`,
`nix-ci-check-gammaloop-doctest` and `nix-ci-check-alphal00p-docs`, respectively.
Their default local report paths are printed on invocation. To render pages
directly, give the documentation executable an absent or empty output directory:

```sh
nix run .#alphal00p-docs-pages -- target/docs-pages
nix run .#alphal00p-docs-snapshot-fixture -- target/docs-snapshot
```

These packages retain cacheable compiled inputs; rendered pages are produced
locally each time the executable runs. Building either package only prepares
its runner.

On `itphlies`, run the following before pushing CI-enabled work, including
updates to a PR already in final review. The host's Nix daemon is configured to
download from the NixCI cache using its signing key and machine credentials.
Leave substitution enabled: the Nix builds in this command automatically reuse
local outputs or download matching cached outputs, build/check what is missing,
then upload the static-check outputs, runtime launchers and producer closures.
There is no need to download the entire cache or force rebuilds. Completing this locally
before the push minimizes work left for NixCI.

Use the same command on other hosts for the final-review pre-push workflow when
cache credentials are available:

```sh
just ci-checks-and-upload
```

For a non-colocated JJ workspace, set `GAMMALOOP_CI_FLAKE_REF` to the exact
Git-backed flake URI of the final commit when invoking this command. This keeps
documentation source links tied to that revision and excludes ignored build
artifacts from its source. Leave the variable unset for the normal local flake.

This runs static checks and compiles runtime producers without running Rust or
Python tests, doctests or the documentation publication suite. Use `just ci-checks`
explicitly when you also want to run that suite locally.
Wait for the command to succeed and print `CI upload completed` before pushing.
Run it against the final code you intend to push; rerun it if that code changes.
If you lack upload credentials, run checks relevant to the change and mention
in your handoff or PR that the artifacts were not uploaded. NixCI builds any
missing artifacts before running its tests.

After changing dependencies or features, run `cargo hakari generate` and
`cargo hakari verify` in `nix develop`. Commit the updated workspace-hack manifest
and lockfile. After changing workspace manifests or test groups, run
`just ci-update` before the checks and commit the regenerated
`nix/ci-workspace-graph.json`, `nix/dyndrv-ci-graph.json`, and `nix-ci.nix`
with the change.

Put your NixCI token in `~/.netrc`, or point `NIXCI_NETRC` at an existing file:

```sh
export NIXCI_NETRC=/path/to/existing/netrc
```

On Clan-managed hosts, use the configured `NIXCI_NETRC`; a fresh login may be
needed after upload access is enabled. Keep tokens and license values outside
Git. See #link("https://nix-ci.com/documentation/nix-ci-cache")[the NixCI cache documentation].
Uploads run as your user and need no additional Nix privileges. Entering the dev
shell enables no upload hook. Bare Cargo builds do not populate this cache.
An untrusted daemon may warn that it ignores `netrc-file`; the upload client
still uses that file to authenticate with the destination cache.

The upload command realizes `configuration.onlyBuild` from `nix/ci.nix` for the
current system and publishes the selected outputs and their runtime closures.
These jobs include static checks, lightweight runtime launchers, scheduling
barriers and producers that retain test binaries and compiler artifacts.
Runtime results are local execution outputs and are not uploaded as Nix check
results. Existing matching build outputs are published too. The command does
not select packaging, WASM, dev shells or unrelated repositories.
Required shared dependencies can still be part of the uploaded closures.

Inspect publication coverage before uploading:

```sh
just ci-upload-preview
just ci-upload-preview local
just ci-upload-preview github
```

The optional scope is `local`, `github` or `both` (the default). The preview
lists comparable selected attributes and output paths as realized or missing, plus the
deduplicated closure path count and raw NAR bytes for realized roots. Missing
roots make that measurement partial. It also reports selected CI producers
outside GitHub's realized closure; omissions are confirmed against the full
GitHub closure only when every GitHub root is realized.
The tracked-source preview has a different flake identity from raw `.#`
publication: revision, NAR hash and modification metadata can differ, and raw
directory filters can include untracked files. The documentation runner embeds
source metadata, so `publication.sourceRevisionDependent` lists it separately as
not comparable across source identities. It is excluded from comparable-root
realization counts and closure measurements. Reported bytes are a comparable-root
subtotal; the entire local upload size remains unknown when roots are excluded,
even when comparable coverage is complete. This does not change upload selection.

Inspection uses offline evaluation with import-from-derivation disabled and
local store queries. It never builds or downloads selected artifact outputs,
uploads, or executes tests. The existing `develop.sh` launcher may bootstrap
pinned shell and Python inspection tools before inspection.

GitHub Actions uses a separate compact four-root producer publication with an
8 GiB raw NAR closure limit. It intentionally omits many intermediate archives:
self-contained merged archives do not retain references to all their inputs.
Publishing that closure therefore does not publish every producer selected by
the local command. Request-specific development builds and Python wheels are
also outside the default local upload selection.

The optional `ci-compiler-state` package is not ordinarily uploaded. When
refreshing `ci-cache-base`, publish the compatible baseline once after its
revision is publishable; do not add every revision's compiler state to ordinary
per-commit uploads. See #link("docs/architecture/ci.typ")[the CI guide] for the
baseline workflow.

Static checks and artifact preparation share one timed build phase; upload time
is reported separately.
An upload failure returns a nonzero status; fix the reported problem and rerun
`just ci-checks-and-upload`. Prepared outputs remain cached, so retrying does not
require recompiling matching inputs. Use plain `just ci-checks` for local
benchmarks without publishing. Remote reuse also requires matching outputs: a macOS build,
for example, does not replace a Linux build.

NixCI starts each selected runtime launcher even when that launcher is cached.
The launcher executes its tests as the invoking user and propagates their exit
status. Uploading compiled producers and runners prepares execution inputs;
only successful runtime execution establishes that the selected suite passed.

The flake retains NixCI's substituter and signing-key settings for downloads.
On a shared daemon, an administrator must configure the cache's trust and access
credentials for substitution; enabling user uploads does not configure downloads.

== CI Completion
<ci-completion>

Prefer completion notifications over an agent repeatedly polling local checks,
cache transfers, or remote CI. When the execution environment supports it, run
long commands with captured logs and an exit-status notification, and resume
only on completion, failure, or required input. Local checks and uploads must
still succeed before the dependent push; background execution is not evidence
of success.

After a push, record the commit and CI run or PR URL, then yield instead of
actively tracking unchanged status unless explicitly asked to monitor. Use an
available event-driven completion wake-up to resume the agent. Verify that the
notification is actually registered; if no such mechanism is available, state
that limitation in the handoff instead of promising an automatic follow-up.
A scheduled monitor still polls; do not substitute it for a completion event
without making that distinction explicit. On resuming, verify that the result
belongs to the intended commit before reporting success or investigating failure.

== Version Control Workflow

=== Agent Workspaces
<agent-workspaces>

Agents perform task edits, builds, tests, and experiments in a dedicated feature
workspace beside `main`. Keep `main`'s checked-out files read-only for
implementation; inspection and workspace creation are allowed. Creating a
workspace may update shared version-control metadata.

- Resolve the directory containing `main` before setup. From that directory,
  the destination is `<feature-name>/`; from `main`, it is
  `../<feature-name>`. Keep this location fixed when changing command directories.
- Read `main/AGENTS.md` and `main/CONTRIBUTING.typ` before setup. After creating or
  resuming the feature workspace, explicitly read its `AGENTS.md`,
  `CONTRIBUTING.typ`, and applicable local guidance before implementation. Do not
  assume changing command directories automatically reloads instructions.
- Choose descriptive workspace and branch names without an agent prefix. Only
  use `codex/` when explicitly requested. If the destination belongs to another
  task or contributor, choose a distinct name; never overwrite or adopt it.
- Resume an existing workspace only when it belongs to the same task and its
  current state is understood. Continue there when a chat already starts in that
  task's feature workspace; do not create nested or duplicate workspaces.
- For a new task, select the intended committed base without resetting, moving,
  or absorbing existing user changes. Prefer Jujutsu when `.jj` metadata is
  present. From `main`, create a described working-copy change with:
  ```bash
  jj workspace add --name <feature-name> -r <base-revision> \
    -m "<plan>" ../<feature-name>
  ```
  For a Git-only checkout, use a sibling Git worktree with a descriptive branch.
- Run task commands with the feature workspace as their explicit working
  directory. Give delegated agents the workspace path and applicable guidance;
  independent tasks need their own workspaces.
- When a chat starts in the parent directory, its `AGENTS.md` supplies setup
  guidance. Keep this rule in the repository's `AGENTS.md` too, because chats
  started inside a workspace may not discover instructions above its repository
  root. Instruction files do not grant filesystem permissions: obtain the
  required write access before creating or editing a feature workspace.

=== Ongoing Agent Cleanup
<agent-cleanup>

Clean up as work progresses, after each experiment or implementation step,
rather than leaving all cleanup until the final handoff.

- Remove temporary files, generated scratch outputs, and abandoned experimental
  edits you created once they are no longer needed. Keep scratch artifacts in a
  task-owned location so their ownership is clear.
- Review the diff regularly. Remove superseded code, unused imports, and obsolete
  call sites introduced by the task while preserving useful comments and tests.
- Stop local background processes you started when they are no longer needed.
  Keep active checks and uploads running when their results are still required.
- Delete only resources known to belong to your task. Preserve other
  contributors' files and changes, shared build caches, reproducible states,
  required logs, and artifacts still needed for debugging, CI, or review. Leave
  resources with uncertain ownership alone; avoid broad cleanup commands.
- Before removing your workspace, preserve the final changes under a durable
  named reference, such as a Jujutsu bookmark or Git branch, and retain required
  CI commit/run identities and logs. Remove it only when no unfinished work,
  active process, review, or continuation still needs it. Use the version-control
  tool to unregister the workspace or worktree before removing its directory.
- At handoff, report the workspace path, preserved change or reference, and any
  task-owned artifacts or processes intentionally retained with their purpose.

=== jj

- If the repo is colocated with jj metadata, prefer `jj` over `git`.
- Start new tasks with `jj new` and immediately
  `jj describe -m "<plan>"`.
- Use `jj log --no-pager` and `jj diff --no-pager` to avoid paging.
- Check the current change before editing; if the working copy has changes but
  no description, run `jj diff` then `jj describe -m "<description>"`.
- Update the current change description with `jj describe -m "<description>"`
  as the plan evolves.
- Use `jj diff` to see changed files.
- Reference: #link("https://jj-vcs.github.io/jj/prerelease/cli-reference/")[Jujutsu CLI reference].

=== Commits And PRs

- Use descriptive branch names without agent prefixes, for example
  `ci-final-review-readiness`. Only use `codex/` when explicitly requested.
- Commit messages are short and descriptive, typically lowercase without scopes
  (for example, `remove edge quotes`).
- For user-requested changes, describe the requested intent and resulting
  behavior; do not automatically copy the full user prompt.
- If there is already a commit, prefer making a new one.
- PRs should include a clear summary, test command(s) run, and any example
  command card used to validate behavior.
- PRs with performance-based changes must identify the CI gate case and the
  gammabench benchmark required by
  #link(<performance-benchmarks>)[Performance Benchmarks].
- If changes touch CLI state, mention `gammaloop_state/` impacts or migration
  steps.

=== Releases
<releases>

- #link("docs/architecture/releasing.typ")[Releasing workspace software]
  describes the release pull request, the crates.io, PyPI, GitHub and Zenodo
  workflow, and its one-time setup.
  #link("docs/architecture/software-citation.typ")[Software citation and Zenodo archives]
  describes the citable families and citation files.
- `PUBLISH_CRATES` in `.github/workflows/release.yml` lists every public crate
  in dependency order. A new crate either joins that list or sets
  `publish = false` and joins the private set of the release validator and
  `release-plz.toml`. Give every internal dependency a `version` next to its
  `path`. Add the crate to its Zenodo family in `.zenodo/records.json`.
- `PACKAGES` in `.github/scripts/typst_packages.py` describes every Typst
  package: its source, version manifest, plugins, releasing crates and mirror.
  Change a package version through its Cargo manifest and run
  `typst_packages.py sync-versions`. Then recompile the package's `manual.pdf`
  with the command that `typst_packages.py validate` prints.

== Internal API Policy

- API stability is currently a non-goal for internal development: prioritize
  maintainability and structure over preserving external-facing module paths.
- Breaking Rust/Python API changes are acceptable when they simplify
  architecture; document major moves in the change description.
- Backward compatibility with old on-disk GammaLoop states is also currently a
  non-goal: it is acceptable to rename/remove legacy state files, layouts, and
  loaders when that simplifies the implementation.
- Do not keep compatibility fallbacks for old state formats/names unless the
  task explicitly asks for migration support.
- Do not hesitate to modify existing functions when that produces a cleaner and
  more concise design than preserving compatibility or leaving old code
  untouched.

== Project-Specific Notes

The following sections are narrower invariants. They are not general style
preferences; they protect behavior that has been easy to regress.

=== Numeric Precision
<numeric-precision>

- In generic or arbitrary-precision code, do not introduce constants or
  intermediate values through `from_f64`, `std::f64::consts::*`, or other lossy
  `f64` routes unless that exact location is an explicit `f64` boundary by
  design, such as persisted settings that are already `f64` or
  histogram/output accumulation that is intentionally `f64`.
- `f64` values originating from user-supplied settings are an allowed boundary:
  converting those setting values into `F<T>` with `from_f64` is acceptable. Do
  not extend that exception to internally generated constants or intermediate
  values.
- When working with `F<T>` or other precision-generic numeric code, build
  constants from an in-scope representative value of the correct type using
  helpers such as `.zero()`, `.one()`, `.epsilon()`, `.PI()`, `.TAU()`,
  `.from_usize()`, `.from_isize()`, etc., so the active precision is preserved
  exactly.
- If a needed constant or operation cannot be expressed without a dubious
  precision-losing conversion, stop and ask for clarification instead of
  guessing.
- Do not explicitly bring `symbolica::domains::float::FloatLike` into scope in
  GammaLoop code. Prefer the GammaLoop wrappers in `crate::utils`, and if
  `F<T>` is missing an operation needed for precision-safe generic code, add or
  use a helper there instead. If it genuinely looks unavoidable to use
  Symbolica's trait directly, stop and ask first.
- Floating-point underflow in exponentially suppressed tails may round to
  zero, including when this makes stability comparisons trivially pass. Apply
  routine underflow-to-zero corrections and update their test expectations
  without asking again. Preserve meaningful contributions by combining
  numerical factors before rounding; overflow and invalid numerical operations
  remain separate issues.
- For stability of an averaged component, its mean absolute fully weighted
  probe value may establish underflow below binary64's smallest normal value.
  Keep this bound separate for each component and observable; never borrow an
  imaginary component's scale to accept a meaningful real discrepancy.

=== Settings Serialization

- The settings serialization model relies on the `SHOWDEFAULTS` escape hatch in
  `gammalooprs::utils::serde_utils` when writing persisted state defaults and
  when building completion catalogs from serialized settings.
- When adding or changing settings fields, verify that `Default::default()` and
  the corresponding `skip_serializing_if` helper stay aligned.
- Custom helpers must route through `show_defaults_helper(...)` or
  `IsDefault::is_default`; otherwise the field will disappear from saved
  `global_settings.toml` / `default_runtime_settings.toml` and from completion.

=== State And CLI

- Treat saved-state detection as manifest-based only. Empty folders or folders
  containing only transient runtime artifacts such as `logs/` are scratch state,
  not legacy state, and must be treated as blank state.
- Do not introduce writes into the state folder outside explicit `save state` /
  `quit -o`, except for logfile tracing when that logger is actually enabled.
- Honor `--read-only-state` consistently. When it is enabled, do not write into
  the state folder and prefer cwd-based fallbacks for transient artifacts that
  would otherwise default into the state.
- The run-card field is `command_blocks` with singular `command`, not
  `commands_blocks`. No compatibility alias is kept.
- Integration workspace resume must restore the exact state at the end of the
  last completed iteration. The authoritative resume data lives in the
  workspace manifest/internal state plus per-slot settings and internal
  observable checkpoints, not in user-facing `integration_result.json`.
- Treat workspace snapshots as completed-iteration checkpoints only: do not
  persist partial-iteration state, and keep user-facing latest snapshots plus
  optional `_iter_0001` history separate from the internal resume state.
- CLI runs create a `gammaloop_state/` directory by default; keep it out of
  commits unless intentionally sharing a reproducible state.
- Use `./gammaloop -s <state_dir>` for isolated experiments.

=== Differential LU / Event Processing

- The GammaLoop current-architecture record registered in
  `docs/developers.toml` is the implemented summary for the differential LU
  stack. Keep it synchronized when changing selectors, observables, event
  grouping, or sample-evaluation output.
- Event grouping semantics are by graph-group, not just by graph: if multiple
  LU graphs share the same `group_id`, all accepted cuts from all of those
  graphs belong in the same retained `EventGroup`.
- Histogram error propagation is based on Monte Carlo samples, not on individual
  observable entries. Treat the full retained event-group list from one
  evaluation as one statistical sample for each histogram.
- Histogram accumulation is sparse. Do not explicitly zero-fill untouched bins.
  The sparse state is:
  - histogram-level `sample_count`;
  - per-bin raw stats `entry_count`, `sum_weights`, `sum_weights_squared`,
    `mitigated_fill_count`;
  - mergeable centered means and second/co-moments as the authoritative
    uncertainty state, with omitted zero draws accounted for lazily;
  - underflow and overflow as full bins with the same raw-stat structure.
  Preserve raw sums for reporting, but never reconstruct variance by subtracting
  nearly equal raw moments. Recorded integral moments retain their own first
  moments rather than reconstructing them with a different bin summation order.
- Histogram snapshots are intentionally raw-stat snapshots, not presentation-only
  views. They must remain mergeable and reconstructible back into live histogram
  state. Rust-side helpers already exist for `merge(...)`, `merge_in_place(...)`,
  `rebin(...)`, and reconstruction into accumulator state.
- Sample-evaluation results retain the full event-group list when observables
  are configured, without applying the outer sampler weight or accumulating
  statistics. `general.generate_events` additionally requests diagnostic events
  when no observables are configured. Selectors may force temporary events.
  Accumulate each sample explicitly with its complete outer coefficient; a zero
  coefficient still advances the sample count.
- `general.store_additional_weights_in_event` controls whether
  `additional_weights` are stored on events. The map is a `BTreeMap` keyed by
  lightweight identifiers such as `Original`,
  `ThresholdCounterterm { subset_index }`, and `FullMultiplicativeFactor`.

=== API / Python Interop
<api-python-interop>

- `gammaloop-api` defaults to `cli`, which owns the executable, interactive
  editor, and shell completion generators. Python packaging disables default
  features; reusable state loading and command sessions remain available.
- `ufo-import` enables Python embedding for UFO model imports; JSON model
  imports remain available without it.
- `python` enables the Python API and implies `ufo-import`. `python-stubs`
  adds stub metadata and implies `python`.
- `extension-module` enables importable-extension linking and implies `python`.
  Keep this mode separate from CLI and Rust test builds that embed Python.
- `abi3` selects the stable Python ABI without activating Python support.
  Use `ufo-import,abi3` for a compatible embedding CLI or
  `extension-module,abi3` for a distribution extension. Stable-ABI builds may
  have more overhead than version-specific builds.
- The Rust API has precise endpoints `evaluate_sample_precise` and
  `evaluate_samples_precise`; the Python API intentionally stays `f64`-only.
- Python API end-to-end tests are subprocess-based and assume the contributor
  already built/installed the Python extension in the selected environment for
  Cargo runs (`just python-develop gammaloop` or `just build-api`). Nix test
  runners use their prepared Python runtime. Do not try to embed Python into
  the Rust test binary for these tests.
- The top-level `.venv` in the repo is a reasonable default development
  environment for running the Python API examples/tests after building the
  extension there.
- If the extension module environment is an issue when compiling the Python API,
  try `build-api-abi`.

=== Symbolica Integration
<symbolica-integration>

Symbolica symbol definitions are process-global, shared by every crate and Python
session in a process, and part of the serialized data model.

==== Symbols

- Treat a symbol's tags, attributes and user data as part of its identity.
  Canonical strings spell out its tags (`ns::{tag,…}::name`), and state exports
  (including `Expression.save`) carry tags and user data. Parsing or importing a
  symbol whose registered definition differs fails with "redefined with new
  attributes". Changing any of them is a serialization change: regenerate the
  affected fixtures deliberately and say so in the change description.
- Reserve tags for semantics that must survive serialization and that patterns
  or predicates match, such as `spenso::index`, `spenso::tensor`,
  `spenso::rank1` and `spenso::dummy-index`. Never add tags or user data only to
  change presentation.
- Define each symbol once, through its owning constructor or `initialize!`
  registration, and reuse that constructor everywhere, including tests.
  Redeclaring a name with different tags or attributes makes behavior depend on
  which code path registered it first in the process.
- Normalization callbacks (`norm = …`) must preserve a tensor's free indices.
  They may reorder arguments according to the symbol's symmetry, change signs and
  coefficients, rename internal dummy indices, or return zero; they must never
  add, remove, rename or re-represent a free index. Idenso relies on this contract
  to carry admitted metadata without re-reading payloads.
- Tensor interfaces are authoritative after admission. Built-in identities,
  scalar algebra, routing and projections must retain or explicitly transform
  that metadata; they must not call checked admission on their own outputs.
  Carry subexpression interfaces with their owning tensors through decomposition
  and recomposition. New tensor constructors derive their interfaces from their
  typed inputs. Full interface inference belongs at raw-input and unknown user
  transformation boundaries, including user-supplied replacement expressions.
  Independent re-inference is permitted in debug assertions, and its results
  must never supply production metadata. Operations allocating or renaming dummy
  indices must keep live private bindings and producer owners consistent without
  re-inferring the free interface. Without a retained raw-port fact, admitted
  parsing and regional lookup read direct non-self-loop tensor constructors from
  their written arguments, while retained facts take precedence for declared
  orders and self-loops.

==== Notation and display

- Keep notation in code. Renderers resolve a symbol's display from its print
  callback, then its notation registered in `symbolica-notation`, then its escaped
  name. Register notation in the symbol's owning constructor; print callbacks and
  registered notation are never serialized with the symbol.
- Notation is process-local. It travels only through explicit, validated
  `spenso.notation` portable attachments; plain symbol strings and state exports
  never carry it.
- Treat imported data as untrusted. Never copy text from symbols, attachments or
  payloads into HTML, MathML, SVG, JavaScript, Typst or LaTeX source without
  escaping it or validating it against an allowlist; imported text overrides
  render literally.
- Python display objects follow Symbolica's display contract: `_repr_mimebundle_`
  always returns `text/plain` plus static `text/html` or `image/svg+xml`, which
  survive saved notebooks and nbconvert, and adds the live widget only when
  `anywidget` imports. A missing optional package is never a display error.
  `to_html()` and `to_svg()` return complete output with default arguments;
  browser measurement and optional compilers are explicit opt-ins.

==== Kernel pin

- Symbolica, Numerica and Graphica resolve to one Symbolica commit in the root,
  Tydenso and notebook-host lockfiles, and the notebook-host lock stays a subset
  of the root lock; `just check-symbolica-feature-isolation` enforces both. Keep
  the uv source on the same branch. Update them in one change, then rerun that
  check, the Clippy gate and the GammaLoop tests: a kernel update affects every
  crate.

=== Symbolica Community Extensions
<community-extensions>

- Symbolica Community links FeynKit's Python bindings (`feynkit-py`, `spynso3`,
  `linnet-render-py`) into `symbolica.community`; for example,
  `hepkit.FeynmanDiagram` is `feynkit_py::PyFeynmanDiagram`. Extensions build
  against a locked `feynkit` revision, so treat these types and their
  registration modules as an external compatibility boundary.
- To build an extension on these types, or to add an extension point to a
  FeynKit-owned class, follow
  #link("https://github.com/symbolica-dev/symbolica-community/blob/cad32c8f589c8a29531414f94b3fbe58020e0308/docs/writing-extensions.md")[Writing a Symbolica Community extension].

=== Environment And Build Quirks

- The `gammaloop` CLI activates its crate-bound application (OEM) license with
  `symbolica::set_application_key!` before calling the reusable API.
  `NO_SYMBOLICA_OEM_LICENSE` is read there via `option_env!`, so
  opting out requires setting it when compiling the binary, not at runtime.
  Rust/Python libraries and their tests do not activate this OEM license; use a
  user license through `SYMBOLICA_LICENSE` for those entry points.
