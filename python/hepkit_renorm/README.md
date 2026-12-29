# hepkit_renorm

Algebraic renormalisation of gauge theories with a non-anticommuting gamma5 (BMHV scheme, sterile partners,
finite Slavnov-Taylor-restoring counterterms), built on the Symbolica / HepKIT Python API. Input: a declarative
model specification (gauge group, matter, classical four-dimensional Lagrangian, gauge fixing, regularisation).
Target output: a JSON model with the renormalised theory. Physics reference: the report *One-loop renormalisation
of the Standard Model with a non-anticommuting gamma5* (sections 02_method, 03_setup, 03b_operator_bases).

Status (milestones MS0 and MS1): specification, groups, local functionals, the regularised classical action,
BRST / Slavnov-Taylor (`brst`), Feynman rules (`rules`), exact fingerprints (`fingerprint`) and exact linear
algebra (`linalg`). Gates V1 (tree-level Feynman rules) and V2 (Slavnov-Taylor identities of `S_0`) pass, also in
the independent review tests `tests/test_independent_*.py`. Pure Python; no Rust change is needed.

## Layout

```
python/hepkit_renorm/
  pyproject.toml              package metadata, pytest and ruff settings
  hepkit_renorm/
    exact.py                  prime fields GF(p), square roots, rational reconstruction, exact linear algebra
    tensors.py                index labels, tensor heads, BMHV simplifier, conjugation, canonical relabelling
    groups.py                 SU(N) x U(1): explicit generators, structure constants, invariants, invariant tensors
    fields.py                 field registry (statistics, quantum numbers, slots, conjugation)
    spec.py                   model specification -> validated Model with derived field content
    functional.py             monomials, densities, local functionals, derivations, vertex functions
    action.py                 regularised classical action from a Model
    brst.py                   BRST operator, gauge fermion, S_0, Slavnov-Taylor operator, b_d, b, Delta_1
    rules.py                  vertex rules, rule sets, propagators
    fingerprint.py            exact plane-wave evaluation of functionals in D = 4, 6, 8 over GF(p)
    linalg.py                 exact rank / kernel / solve, rational reconstruction (CRT), interpolation
    graphs.py                 graph records (input of the loop back-ends): routing, Wick sign, power counting
    loops.py                  loop back-end interface and the one-loop back-end: N0, N1 (Laurent data) on samples
    store.py                  order store: functionals per loop order and role (tree, breaking, ct_singular,
                              ct_finite), Laurent coefficients in eps
    output.py                 model writer: order store -> HepKIT JSON (v1 with annotations, or the native
                              FeynKit model format version 2) and the reverse map to package fields,
                              components and vertex functions
    diagrams.py               graphs of a leg class from the store's rule sets (any loop order, counterterm and
                              breaking insertions): enumeration, canonical keys, symmetry factors, graph records
    hepkit_graphs.py          the generator route: HepKIT on the written model, mapped back to multiplet-level graphs
                              (format version 2: no workarounds, the generator's Wick signs and slot assignments)
    class_results.py          per-class local results (summed Laurent data of all graphs on fingerprint samples),
                              physical samples, on-disk per-graph cache
    parametric.py             parameter gradings (derived), parametric fingerprints, graded polynomial
                              reconstruction of exact results in the couplings
    matching.py               class data -> singular counterterm (singular basis, renormalisation constants,
                              evanescent part), pole identity, X_l in N, b X = 0, anomaly analysis, bookkeeping-B
                              remainder
    st_solve.py               b DeltaS^(l) = -X_l with model-independent normalisation conditions (N1)-(N4),
                              existence conditions, automatic fallback (N4'), uniqueness as a rank statement
    orders.py                 the order-l step (steps 5-9) and the store entries it leaves for order l + 1;
                              the renormalised model file
    loopdata.py               loop data for the algebraic steps: classes from the graphs, resolved in the
                              parameters, batched and cached; their local form on operator bases
    driver.py                 the order loop from a specification to the renormalised model, with the run report
    __main__.py               command line: python -m hepkit_renorm SPEC
    models/sm_one_family.toml the one-family Standard Model of the report
    flavour.py                flavour (generations > 1): words and structures in the flavour matrices,
                              flavour-blind evaluation, spurion rotations, the field-renormalisation convention
    flavour_checks.py         run checks with flavour: spurion covariance, reduction on diagonal matrices to the
                              one-generation result
    models/sm.toml            the full Standard Model: three families, complex Yukawa matrices
    models/toy_flavour.toml   a U(1) toy with two generations and two Yukawa matrices (fast test bed)
  tests/                      pytest suite; tests/data holds frozen golden data (see tests/data/README.md);
                              test_independent_*.py + independent_support.py: the independent reviews of MS0/MS1
                              and of MS2-MS7 (own evaluator: Weyl representation, own generators, 62-bit prime;
                              test_independent_v5_v8_run.py: the end-to-end run against the report, slow;
                              test_independent_robustness.py: leg order, wrong signs, an anomalous content);
                              test_review_fixes.py: the fixes of the MS2-MS7 review;
                              test_native_v2.py + written_model_support.py: format version 2, the generator route,
                              independent readers of written files and lowered numerators (stage B)
```

## Running the tests

```
cd python/hepkit_renorm
SYMBOLICA_LICENSE=... python -m pytest   # wheel of this branch: 540 passed, 175 skipped (slow); 13-16 min
```

With the PyPI HepKIT wheel the tests that need a reader of the model format version 2 or the symbolic counterterm
extraction are skipped with a message (509 passed, 206 skipped).

The runner is pytest (installed into the venv with `uv pip install --python <venv>/bin/python pytest`; the
repository's own dev group also uses pytest). `SYMBOLICA_LICENSE` is read from the environment only (pass it
inline, never write it to a file). The tests also run in Symbolica's unlicensed mode, which is limited to one
Symbolica process per user: with other Symbolica processes running, an unlicensed run aborts at import. A test
marked `requires_licence` is skipped with a message when the variable is absent. Tests never read files outside this directory. Lint: `uvx ruff check hepkit_renorm tests`.
Long end-to-end tests are marked `slow` and skipped by default; run them with `--runslow` (e.g.
`python -m pytest --runslow tests/test_sm_gates.py`). The whole suite with `--runslow` takes about 66 min on a loaded
host with `HEPKIT_RENORM_PROCESSES=96` and a warm per-graph cache `HEPKIT_RENORM_CACHE=<dir outside the repository>`
(`test_class_results.py::test_all_classes`, which never uses a cache, takes 29 min of it).

## Quick reference (merged state of stages A to D)

| task | command (from `python/hepkit_renorm`, licence inline) | wheel |
|---|---|---|
| one-family SM, renormalised model | `python -m hepkit_renorm sm_one_family -o OUT -j 48 [--schema v2]` (section "Running the one-family Standard Model") | any (PyPI is enough) |
| full SM, three families and CKM | `python -m hepkit_renorm sm -o OUT -j 56 --mass-basis [--reference ONE_FAMILY_RUN] [--schema v2]` (section "Running the full Standard Model") | any (PyPI is enough) |
| default tests | `python -m pytest` | PyPI: the version-2 reader tests skip; a wheel of this branch runs them |
| read a version-2 file, generate diagrams from it, symbolic counterterm extraction | `tests/test_native_v2.py`, `tests/test_extraction.py`, section "Model files in format version 2" | a wheel built from this branch (`nix develop -c just python-develop community --python <venv>/bin/python`) |
| regenerate the generated models | `python models/generated/regenerate.py WORK` | any |

The loop back-end of the runs is the package's Python implementation (`loops.py`); the driver needs no HepKIT
feature beyond the PyPI wheel. The generated renormalised models (format version 2) are in `models/generated/`
(section "Generated models"); they need a HepKIT built from this branch to be read with their meaning.

## User guide: from a model specification to the renormalised model

### What it does

`python -m hepkit_renorm SPEC` (or `hepkit_renorm.driver.renormalise(SPEC, RunOptions(...))`) renormalises a gauge
theory at one loop in the BMHV scheme with finite Slavnov-Taylor-restoring counterterms, starting from the
classical four-dimensional Lagrangian in the unbroken phase, and writes the renormalised model as a HepKIT JSON file.
Everything between the specification and the file is derived: sterile partners, gauge fixing, ghosts, BRST
sources and transformations, `Delta_1 = s S_0`, the classes of Green's functions, the operator bases, the action of
`b`, the diagrams with their signs and symmetry factors, the loop integrals, the normalisation conditions. The
steps are those of the report's recipe (02_method sec:m-algorithm) at `l = 1`; the order loop and the order store are
those of every order (sec:m-beyond).

### Input

A specification file in TOML (format: the `spec` module docstring; example: `hepkit_renorm/models/sm_one_family.toml`):
gauge factors (`SU(N)` or `U(1)` with a coupling), chiral fermion multiplets with their representations and
hypercharges, scalar multiplets, parameters, the scalar potential, the Yukawa terms, the gauge fixing (linear
covariant; the run uses Feynman gauge) and the regularisation choices. A built-in name (`sm_one_family`, `sm`,
`toy_flavour`) also works. `generations = N_f` and `flavour = true` parameters make Yukawa matrices (section "Running
the full Standard Model").

### Running the one-family Standard Model

```
cd python/hepkit_renorm
SYMBOLICA_LICENSE=... python -m hepkit_renorm sm_one_family \
    -o /path/outside/the/repository/run_sm -j 128
```

Options: `-l/--order` (1 to 4; an order is refused before any computation when the loop back-end does not reach it,
section "The order loop"), `--target T`, `--bookkeeping B|A`, `--classes all|FILE`, `--start-store FILE`,
`--resume`, `--coefficient-parameters`, `--fit-dimensions D[,D...]`, `--fit-check-dimension D` (section "The order
loop"), `-j/--processes`
(forked workers for the graphs), `--cache DIR` (per-graph cache, default
`<output>/graph_cache`; a rerun with a warm cache evaluates no graph), `--no-cache`, `--normalisation full|minimal`,
`--fermion-kinetic` (the representative with fermion kinetic restoring counterterms), `--no-fallback`,
`--no-pole-identity` (skips the most expensive loop pass, the check of the ghost-number-1 poles in `D = 6`),
`--cohomology`, `--schema v1|v2`, `--seed`, `--name`, `--loop-backend python|gammaloop`, `--gammaloop BINARY`
(section "Loop back-ends"), `-q`. Exit status 0: finished and every check passed; 1: a check failed; 2: stopped with an
error (anomaly, data outside a basis, a refused class, a class selection without a class a step needs, an
undetermined constant) or options refused before any computation; 3: stopped on purpose at the end of the scope of the
class selection (partial results).

### The order loop (targets, orders above one, class selections, manifest)

`driver` module docstring (sections "Orders l >= 2", "Class selection", "Manifest, resume, start store",
"Refusals") has the details; physics: `GENERAL_BOOKKEEPING` (bookkeeping B\*, Revision 2.3).

- `--target T` (default the order): the bookkeeping-B\* remainders of every order `l < T` are written to the depth
  `T - l` (`E<l>`, `hatDelta<l>` with keys `(n, 0)`, `n <= T - l`; the auxiliary `deltaS<l>_eta`, `Lambda<l>`; the
  classes of each remainder recorded in the store; after writing them the store is checked insertable at the next
  order and C10 is run, on the classes a B\* entry records: two legs or more, no antighost or auxiliary leg; a class
  of the graph enumeration outside them, such as the ghost tadpole `(gh_X,)`, is listed and must carry no B\* part),
  and the insertion model of the next order is written beside the renormalised one (`<name>_bstar_insertions.json`;
  every hatted remainder written with `Hat` slots, never as full minus barred). Example, the order-1 remainders of
  the one-family SM for the order-2 insertion model: `python -m hepkit_renorm sm_one_family --schema v2 --target 2
  -o OUT` (with the back-end `python`; `gammaloop` is refused at a target above the order, section "Loop back-ends").
  With `T > 1` or an order `>= 2` the models are written in the internal-parameter form (default; switch
  with `--no-coefficient-parameters`).
- Orders `l >= 2` need a loop back-end whose capabilities reach `l` loops (none of the two that the command line offers
  does: section "Loop back-ends"; bookkeeping A only with exact finite parts) and an explicit class selection:
  `--classes all` or a JSON file `{"order": 2, "ghost_number_0": "all" | [[fields]],
  "ghost_number_1": ..., "through": "all" | "poles" | "readouts", "reason": ..., "excluded": {...}}`. A class
  missing from the selection is missing: a step that needs it stops the loop by `IncompleteClassSelection`; a class
  whose graph the back-end refuses has no sum (`ClassRefused`), never a zero. The first two-loop SM run selects
  ALL classes with the scope `"all"` (decision D12 / OD-5: a class over its watchdog is listed with its reason, never
  dropped; after a `ClassRefused` the run is repeated with that class in `excluded` and a scope that does not need
  it, cheap with the per-graph cache). `"through": "poles"` (an option) stops after `deltaS^(l)` (every
  ghost-number-0 class with a graph selected) and the pole identity on the selected ghost-number-1 classes;
  `"readouts"` after the per-class readouts; both end with status `partial` (exit 3), the later steps recorded as not
  run with the selection's reason. `--no-pole-identity` is refused at orders `>= 2`.
- The order-`l >= 2` graphs insert the vertex entries of the lower orders of the one store the loop holds
  (`DeltaS<L>`, `E<L>`, `hatDelta<L>`): a non-zero one without its vertex family is refused (`InsertionMissing`),
  and the report and the manifest count, per class, the graphs with a vertex of each inserted entry
  (`graphs_with_inserted_vertices`). Before the back-end of the order is built the driver writes the insertion model
  of the order in format version 2 (`<name>_order<l>_insertions.json`, path and sha256 in the manifest) and hands the
  written model to the factory (`options.insertion_model`, a `driver.InsertionModel`): the one source of the order's
  inserted vertices.
- A check that fails without raising stops the run before the next order and before the insertion model is written
  (`ChecksFailed`); a store carries the failed checks of its orders, and a later run refuses to insert them.
  A store written at a target above its orders records, per order, its failed checks (an empty list: none) and its
  C10 result; a start store without them is refused at the next order (`ChecksNotRecorded`) unless `--insert-unchecked`
  says so; a non-zero remainder entry without a recorded class is refused like an unverified one.
- The vertex families of an order `>= 2` come from one source, the run's `families` option or the store with the
  insertion model's written forms (the remainders in `src_A~`, with their antighost vertices); the driver's class
  computer and the back-end (`options.families`) get the same list. `excluded` classes of a selection are checked
  (known, not also selected, with a reason). `--gammaloop-wall-limits FILE` (`RunOptions.gammaloop_wall_limits`):
  per-class wall limits of the back-end `gammaloop`, keyed by the model's classes in their leg order (anything else is
  refused).
- `--fit-dimensions D[,D...]`: the fingerprint dimensions of the remainder fits and of the order-`l >= 2` fits
  (default `6,8,10`, `matching.FIT_DIMENSIONS`; every fit is verified on independent samples in them and in
  `--fit-check-dimension D`, default two above the highest, which is NEVER one of the fit dimensions: a part of the
  data that vanishes only there, such as `-(D - 6) X` in `D = 6`, would be fitted away unseen, so that combination
  is refused). `--no-fit-verification`: the fits only, every remainder class recorded "fitted, not verified".
  `6` alone separates every hatted structure of a one-family SM class; the one-loop back-end evaluates a
  ghost-number-1 graph in `D = 8` many times slower than in `D = 6` (the chiral-QED tests fit in `D = 6` without
  verification and insert those stores with `insert_unverified`).
- Rule 1 of GB 2.9 (Revision 2.5; step `rule1`, at every order whose fits use these options): the set of fit and
  verification dimensions must decide, per class, terms with `h` hatted open-index objects and `t` hatted
  contractions (`driver.rule1_decides`: every rank `k <= h`, `D = 4` never counted for a hatted term; `(6, 8, 10)`
  decides `h <= 5 / 3 / 1` at `t = 0 / 1 / 2`, `(6, 8, 10, 12)` `7 / 5 / 3`). The class data reach the fits as numbers,
  so `(h, t)` is the bound of the class (`driver.rule1_bound`: `h = I + omega`, `t = omega // 2`, `I` the Lorentz
  indices of the legs, `omega` the superficial degree). Verified fits with an insufficient set are refused before
  any loop computation (`RuleOneRefused`, naming the classes and the smallest deciding set `6, 8, ...`; a one-leg
  class is exempt and recorded); unverified fits record the set as not deciding. An order inserts a class only with
  its rule-1 record (decided, when verified).
- Fit records: the store (its block `driver_record`, part of the store schema: `OrderStore.driver_record`, read and
  written by `OrderStore.from_json` / `to_json`; `driver.load_store`) and the manifest record, per
  remainder class of `E<l>`, `hatDelta<l>`, the fit dimensions, the verification dimension and the status
  `verified`, `fitted, not verified` or `exact (tree side, no loop fit)`. An order `>= 2` inserts only verified or
  exact classes; a class fitted but not verified, or a store without the block, is refused before any computation
  (`UnverifiedRemainders`) unless `--insert-unverified` says so (recorded as a check and in the manifest). A
  two-stage production (fits in `D = 6` first, the verification in `D = 8` class by class afterwards) records
  `verified` with its dimension per class when the verification has passed.
- Zero-by-structure records of `E<L>` (C10 (a'), `RunOptions.structural`, Python API only) are checked before any
  computation (ghost-number-0 classes of the model's list, an order below the target); the driver runs no C12 (no
  back-end hands it per-graph child records yet), and the manifest says that the records' witness is the caller's.
- `run_manifest.json` (written after every step): the run (model, order, target, back-end name, per order its
  identity and capabilities, the selection, the start store), what finished, what was refused and why, the steps not
  run. `--resume` continues the run of the manifest in `--output` (graph values from the cache); `--start-store`
  starts from the store of an earlier run: a store of a lower target has all its orders recomputed at the new target
  (so `--order` is at least its highest order) and the old entries are checked equal on their keys (C11); a store of
  the run's target is continued at its first missing order; a store of a HIGHER target is refused at the start (its
  remainders reach that target's depth: run with `--target` equal to it).
- Tests: `tests/test_driver_orders.py` (refusals; chiral QED at targets 2 and 3: remainders, C10, C11, the insertion
  model, the stored and written forms; the order-2 step of chiral QED on a zero-valued stand-in back-end, which
  checks the wiring of every order-2 step, not physics; the report's two-loop toy at order 2 through the loop on
  recorded data).

### Loop back-ends

The graphs are evaluated by the loop back-end that `--loop-backend` (`RunOptions.loop_backend`) names:

| name | back-end | state |
|---|---|---|
| `python` (default) | `loops.OneLoopBackend`, the package's own one-loop back-end | registered |
| `gammaloop` | GammaLoop's UV forest through the command-line binary given by `--gammaloop BINARY` (`RunOptions.gammaloop`) | order 1 with target 1, by the direct method; registered by the module `hepkit_renorm.gammaloop_backend` |

The back-end `gammaloop` runs the binary with the Lorentz scheme `bmhv_direct`, option `A`: the poles with their hatted
parts and, for a class of ghost number one, the finite breaking as a constant projected to four dimensions. That is what
the one-loop run reads: chiral QED gives the same tree model, renormalised model, store and order data as with `python`
(the report and the manifest name the back-end, so they differ). Refused by name before any computation: an order above
1 (the class sums of the direct method take more than the records of the graphs from two loops on) and a target above 1
(the remainders are made of the hatted parts of the constant). A graph that the binary refuses, or whose constant it
does not certify, leaves its class without a sum, never with a zero. Records of the binary's older method, Lorentz
scheme `bmhv`, are not read. In Python calls the finite part of this back-end is there in `D = 4` only (section
"loops").

A back-end the command line does not offer (the recorded data of a test, for instance) is added under a name of its
own with `driver.add_loop_backend(name, factory)`, never under `python` or `gammaloop`; a factory declares its
back-ends' capabilities as its attribute `capabilities`, so that an order it does not reach, and a target above the
order without the hatted parts of the finite part (`Capabilities.hatted_constant`, which has no default), is refused
before any computation; a factory without the declaration is taken to reach one loop
(`driver.UNDECLARED_MAX_ORDER`): an order `>= 2` with it is refused up front, naming the back-end.
From order 2 on the driver makes ONE format-2
`output.insertion_model` call per order and hands it to the factory as `options.insertion_model`, a
`driver.InsertionModel` (the `WrittenModel` the writer returned, the absolute path of the file it was written to, its
sha256; path and sha256 also in the manifest): the back-end generates the order's graphs from that model, which holds
every inserted vertex family (checked by the driver) with the writer's antighost vertices, and never writes a second
one from the store. The model is written in a form the back-end declares it reads (`insertion_model_forms` on its
`Capabilities` or its factory: `"coupling"`, `"coefficient_parameters"`; the form handed is in the manifest); a
back-end that declares none is refused at orders `>= 2` before any computation.

A name works once a factory is registered under it (`driver.LOOP_BACKENDS`, `driver.register_loop_backend(name,
factory)`, `factory(model, store, order, options) -> LoopBackend`, called once per order with the store of the lower
orders). The driver registers `python` itself; the module of another name (`driver.LOOP_BACKEND_MODULES`) calls
`register_loop_backend` at import time, and the driver imports it the first time the name is asked for, when the
module exists, so neither the command line nor the caller imports it. `--gammaloop` with a back-end other than `gammaloop` is refused as well. `--loop-backend python` writes the
same files as no option; the step `graphs` of `run_report.json` names the back-end and its `cache_id` (the identity
in the per-graph cache keys, so values of two back-ends never mix). Gate commands (stage E, from the package
directory):

```
python -m pytest -q tests/test_loop_backend_options.py        # options, refusals, python = default byte for byte
python -m hepkit_renorm sm_one_family --schema v2 -j 16 -q -o OUT_A --no-cache
python -m hepkit_renorm sm_one_family --schema v2 -j 16 -q -o OUT_B --no-cache --loop-backend python
# OUT_A and OUT_B: equal sm_one_family_{tree,renormalised,store,order_data}.json
```

Cost (one-family SM, 128 worker processes on a shared, fully loaded host, no cache): about 25 min, of which the
pole identity (ghost-number-1 poles in `D = 6`) takes 17 min, `P N1` in `D = 4` (both embeddings of `i` and the
confirmation at a second prime) 5 min and the ghost-number-0 poles 1 min; with a warm cache the run takes a few
minutes (the algebra). `run_report.json` records every step's time. The per-graph cache of the SM takes about
50 MB.

### Running the full Standard Model (three families, general complex Yukawa matrices, CKM)

```
cd python/hepkit_renorm
SYMBOLICA_LICENSE=... python -m hepkit_renorm sm -o /path/outside/the/repository/run_sm -j 56 \
    --mass-basis --reference /path/to/a/finished/run_sm_one_family
```

`sm` is `hepkit_renorm/models/sm.toml`: `generations = 3` and `y_u, y_d, y_e = { flavour = true, real = false }`
(general complex `3 x 3` matrices); everything else is the content of `sm_one_family.toml`, which is `sm.toml` with
`generations = 1` and real Yukawa couplings. Flavour stays symbolic in every step (graphs, bases and the algebra are
those of the multiplets; a graph or a basis element carries a word in the matrices): the components appear only in
the written model files. `--reference DIR` (optional) names the output directory of a finished one-generation run
of the same specification (`python -m hepkit_renorm sm_one_family -o DIR`, or stage A's run): the run then checks
`S_0`, `Delta_1`, every entry of order 1 and `X_1` on diagonal matrices against it. `--mass-basis` (optional) also
writes the models in the mass basis. Both are refused (exit status 2, nothing computed) for a model without
flavour matrices.

Conventions (binding; `stageD/DESIGN.md` secs. 1, 3, 11):

- **Index order**: `L` contains `-y_u(i,j) Qbar_i Htilde P_R U_j - y_d(i,j) Qbar_i H P_R D_j - y_e(i,j) Lbar_i H P_R E_j
  + h.c.`, `Htilde_a = eps_ab H^*_b`, `eps_12 = +1`: the first index of a Yukawa matrix is the doublet (`fermion_bar`,
  the row multiplet), the second the singlet (`fermion`, the column multiplet), `fbar y f` is a matrix product.
- **Flavour tensors in the results**: `{structure: coefficient}`; `[W]_(0,0)` is the word `W` between the flavour
  index of the `fbar`-like leg and that of the `f`-like leg (`Qbar (y_u y_u^dag) Q`, `Qbar (y_d y_d^dag y_u) U`),
  `Tr(W)` a trace, `"1"` the identity. `y^dag` is the formal conjugate (independent of `y` in the calculation).
- **Renormalisation constants**: `f_0 = Z_f^(1/2) f`, `fbar_0 = fbar Z_f^(1/2)` with `delta Z_f` an `N_f x N_f`
  **hermitian** matrix (the antihermitian part, a unitary field rotation equivalent to a Yukawa direction, is set to
  zero: `flavour.FIELD_RENORMALISATION = "hermitian"`, the one switch); `y_0 = mu^eps (y + delta y)` with `delta y` a
  complex matrix polynomial; scalar parameters get trace terms. `beta_y = 2 l delta y^(l)`, `gamma_f = -l delta
  Z_f^(l)` as matrices (`matching.beta_functions`, `anomalous_dimensions`).
- **Components in the written model** (general matrices): external real parameters `Re_y_u_i_j`, `Im_y_u_i_j` (LHA
  blocks `Y_U`, `IMY_U`, code `[i, j]`, 1-based, first index the doublet), internal `y_u_i_j = Re + i Im`; the
  conjugate entries are `complexconjugate(y_u_i_j)`. Particles: the field name, its group components, then `_g` for
  the generation (`Q1_2_3`, `U_3~`), PDG codes sequential from 9000001; the metadata block `flavour` records the
  matrices, the index convention, the field-renormalisation convention and the mass-basis restriction (in format
  version 2 this block is `extensions.hepkit_renorm.flavour`, and the format's own `flavour` block lists the
  families and the matrices with their entries as parameter names; in the mass basis a diagonal matrix lists its
  eigenvalues, `y_d` gets internal entries `y_d_i_j = CKM_i_j y_d_j`).
- **Mass basis** (`--mass-basis`; an output restriction, never an assumption of the calculation; derived from the
  specification by `output.mass_basis`): `y_u = diag(y_u_1, y_u_2, y_u_3)`, `y_e = diag(y_e_1, ...)`, `y_d = V
  diag(y_d_1, y_d_2, y_d_3)` with `V` the CKM matrix acting on the doublet index. With `<H> = (0, v/sqrt2)` the down
  mass eigenstates are `d'_L = V^dag d_L` and the charged current is `ubar_L gamma^mu V d'_L W^+_mu`: `V` is the CKM
  matrix in the standard convention, written in the PDG parametrisation: external `CKM_s12`, `CKM_s23`, `CKM_s13`,
  `CKM_delta` (block `CKM`), internal `CKM_cij = (1 - CKM_sij^2)^(1/2)`, `CKM_phase = exp(i CKM_delta)`, `CKM_i_j`
  (`V_ud = c12 c13`, `V_us = s12 c13`, `V_ub = s13 e^(-i delta)`, ...); eigenvalues `y_u_k` etc. (block `Y_U`, code
  `[k, k]`). Couplings are not simplified with unitarity: some contain CKM entries that cancel numerically
  (`Tr(y_d y_d^dag) = sum_ij |V_ij|^2 y_d_j^2`).

What the outputs contain (three families): the same files as for one family. `sm_renormalised.json`
(4.4 MB, 2876 vertex rules, 1342 couplings) holds `S_0`, `Delta_1`, `deltaS1`, `DeltaS1`, `bd_deltaS1`, `bd_DeltaS1` per flavour component
with general complex matrices; `sm_renormalised_mass_basis.json` (3.4 MB, 2414 vertex rules) the same in the mass basis;
`sm_summary.txt` the constants, beta functions and anomalous dimensions as matrices, the evanescent coefficients and
the 59 non-zero restoring coefficients with their flavour structures. A readable account of the result in the
report's notation: `SCRATCHPAD/automation/stageD/run_sm/RESULTS.md`.

Cost (three families, 56 worker processes, shared host, final code): about 1 h without a cache (3648 s: bases
5 min, poles with the singular matching 5 min, pole identity 5 min, breaking with its loop pass and the breaking
analysis 30 min, restoring counterterm 11 min; the graph evaluations themselves about 11 min of worker time) and
35 min with a warm cache (2122 s; the single-process algebra: bases, matching, solving). The algebra is sensitive to
memory pressure on the host: the same cold run took 3 h 43 min while the host was swapping. The per-graph cache takes
about 53 MB (the loops cost what one family costs: one flavour-blind piece per graph). One family: 18 min cold with
48 workers, 5 min warm with 8. The three-family outputs are reproducible byte for byte between runs (cold, warm and
an independent earlier run).

### Outputs (in the output directory)

| file | content |
|---|---|
| `<name>_tree.json` | tree-level regularised model (HepKIT JSON, Feynman gauge): `S_0` with ghosts and sources, `Delta_1` (order `DELTA`) |
| `<name>_renormalised.json` | the renormalised model: `S_0`, `Delta_1`, `deltaS1` (MS-bar poles, invariant and evanescent; orders `CT = 1`, `CTPOLE`), `DeltaS1` (finite restoring counterterm; `CT = 1`, `CTFIN`), `bd_deltaS1`, `bd_DeltaS1` (breaking insertions for order 2). Encoding: `output` module docstring; the reverse map to package fields is embedded under `hepkit_renorm.reverse_map` (v1) or `extensions.hepkit_renorm.reverse_map` (`--schema v2`, with the operator coefficients) |
| `<name>_store.json` | the order store (exact; `OrderStore.from_json(model, text)`), the input of the next order |
| `<name>_order_data.json` | per order the matched loop data as exact local functionals: `C` (`deltaS^(l) = (1/(16 pi^2))^l C/eps`) and `X_l` |
| `run_report.json`, `run_report.txt` | the run report (below) |
| `<name>_summary.txt` | the results alone, readable: constants, beta functions, anomalous dimensions (flavour tensors as sums over their structures), evanescent coefficients and non-zero `r_alpha` with the operators they multiply, existence conditions |
| `<name>_tree_mass_basis.json`, `<name>_renormalised_mass_basis.json` | with `--mass-basis` (models with flavour matrices): the same models with the matrices in the mass-basis parametrisation (below) |

### Reading the run report

`run_report.txt` is a summary; `run_report.json` holds everything:

- `status` (`done` or `failed` with `error`), `all_checks_passed`;
- `steps`: one entry per step (`action`, `tree_model`, `classes`, `bases`, `graphs`, `poles`, `pole_identity`,
  `breaking`, `restoring`, `store`, `flavour_checks` (models with flavour matrices only), `model`) with its order
  `l`, wall time in seconds and what it computed (counts, loop evaluations, cache hits);
- `checks`: every check with `passed` and the numbers behind it: `ST(S_0) = Delta_1`; `Delta_1` evanescent; the models
  load in HepKIT; `Q` and `N` complete; the poles lie in the span of the singular basis (exact fit on every class,
  coefficients polynomials on their graded supports, reconstruction confirmed at a further prime); the
  four-dimensional limit of `deltaS` is `b`-closed and spanned by the field and parameter directions; the pole identity
  on every ghost-number-1 class; `P N1` lies in the span of `N`; `b X = 0`; no anomaly; the restoring counterterm is
  unique and the normalisation conditions were applied without relaxation; the gauge anomaly tensor `D^abc` vanishes;
  with flavour matrices also the spurion covariance of every entry of order `l` and of `X_l`, and with `--reference`
  the reduction on diagonal matrices to the one-generation run (section "Running the full Standard Model");
- `results["<l>"]`: `constants` (`Z[<field>]` = `delta Z`, `d[<parameter>]` = `delta p`, units
  `(1/(16 pi^2))^l / eps`; bare `Phi_0 = Z^(1/2) Phi`, `p_0 = mu^(w_p eps)(p + delta p)`), `beta` (`beta_p = 2 l delta
  p^(l)`, units `(1/(16 pi^2))^l`), `gamma` (`gamma_Phi = -l delta Z_Phi^(l)`), `evanescent` (coefficients of the
  evanescent operators, with whether `b_d` annihilates them; `evanescent_operators` gives their origin),
  `singular_coefficients` (the singular counterterm on the generated singular basis), `breaking` (`X_l` on the
  generated basis `N`, anomaly components), `restoring` (non-zero `r_alpha` on the generated basis `Q`), `existence`
  (the existence conditions with the classes in which each can be tested), `normalisation` (the conditions with their
  applied and relaxed equations), `graphs_per_class`, `loop_statistics`. For a model with flavour matrices (or
  complex parameters) `constants`, `beta` and `gamma` are flavour tensors `{name: {structure: coefficient}}`
  (`"1"` the trivial structure, `"[y_u y_u^dag]_(0,0)"` a word from the start leg to the end leg, `"Tr(y_d y_d^dag)"`
  a trace); `restoring_operators` gives the operators of the non-zero `r_alpha`.

Names of basis elements are generated (`Q<k>[class]`, `N<k>[class]`, `E<k>[class]`) and deterministic; they are not
the report's names. Comparisons with the report go by functionals (fingerprints), see `tests/driver_golden.py`.

### What is supported

- One loop (`l = 1`), any gauge group that is a product of `SU(N)` and `U(1)` factors, chiral fermions and scalars
  as in the specification format, any number of generations with general complex Yukawa matrices (flavour symbolic
  throughout, components only in the written model); Feynman gauge; MS-bar; BMHV with sterile partners; the report's
  normalisation conditions (N1)-(N4) stated for any model, with the automatic fallback (N4').
- Exact results: every decision over `GF(p)` at random points with rational reconstruction; symbolic coefficients in
  all free parameters.
- Anomalies are detected and reported (the run stops at the restoring counterterm with `AnomalyError`).

### What is not supported (yet)

- A loop back-end for `L >= 2` loops in this package (the order loop runs orders up to 4 and refuses an order by
  the back-end's capabilities: `OneLoopBackend` and the back-end on GammaLoop's forest reach one loop); orders above 4
  (`driver.missing_for_order(5)`).
- Gauges other than Feynman gauge in the graphs; four-fermion vertices; different numbers of generations per
  multiplet, flavoured scalars, flavour vectors (a matrix between a flavoured and an unflavoured fermion); neutral
  chiral fermions at one generation (their fermion-number-violating classes, e.g. `L L` of `toy_flavour` with
  `generations = 1`, are not representable by the bases: `IncompleteBasisError`); a full run of a complex scalar
  Yukawa coupling at one generation was not exercised (unit-tested only).
- The default output is v1 (`--schema v1`), readable by every HepKIT; `--schema v2` writes the native format
  version 2, which needs a HepKIT built from this branch (section "Model files in format version 2").

## Model files in format version 2

### What v2 means

`--schema v2` (`WriterOptions(schema="v2")`) writes the native FeynKit model file format version 2, specified in
`docs/products/feynkit/content/model-format.typ` and validated by a version-2 reader: `schema_version: 2`; ghosts,
antighosts and BRST sources with their true ghost number and statistics (no commuting-ghost encoding; sources are
declared `field_kind: "brst_source"` with `propagating: false`, which the generator keeps on external legs); `loop_order`, `role`, `operator` and `grassmann_order` (the odd legs in the
package leg order of `i V`) on every vertex rule; `laurent` blocks of the counterterm couplings; `Bar(i)` / `Hat(i)`
index wrappers (the four `Epsilon` indices barred); the `regularization` block (`eps`, the tag `eta`, the symbols
`d`, `dh`, `mu`); `gauge_groups`, particle `representations`, `multiplet` and `y_charge` (FeynKit's `Q = T3 + Y/2`);
one `operators` record per store entry with its definition; and, in `extensions.hepkit_renorm` (preserved by the
reader), the reverse map, the conventions, the `eps` powers and the coefficients of the counterterm entries (the
renormalisation constants of `deltaS^(l)` in units of `(1/(16 pi^2))^l / eps`, the `r_alpha` of `DeltaS^(l)`). The
Higgs doublet declares `mass_squared: m2` (its propagator is `i / (k^2 - m2)`; FeynKit takes line masses from the
particle, never from the denominator, and checks the two agree). With several generations the format's `flavour`
block lists the matrices with their entries as parameter names (the writer's flavour metadata is in
`extensions.hepkit_renorm.flavour`). Version-2 files and multi-generation files print sums and products in a
canonical order, so their bytes do not depend on what the process did before (output module docstring, "Printing
order"). The default stays v1, which every HepKIT reads; the one-family v1 files are those of stage A except for the
colour convention below.

Colour: the readers of this repository read UFO `T(a, i, jb)` as `(T^a)_(i jb)` (row the quark leg), while the
package's generators have the antiquark leg as row; the writer therefore writes the package's `f(a, b, c)` as
`f(a, c, b)` (transposed generators obey `[T^a, T^b] = -i f T^c`; `d` unchanged). Through the generator, Idenso and
the extraction the non-abelian over the abelian one-loop quark-gluon vertex graph is then the textbook `-27`
(`tests/test_extraction.py::test_quark_gluon_vertex_ratio`). The one-family v1 files are stage A's with exactly this
substitution (10 occurrences in the tree file, 50 in the renormalised file; `tests/data/stage_a_one_family_outputs.json`).

### Which HepKIT

Reading version 2 needs a HepKIT built from this branch (Community wheel: `nix develop -c just python-develop
community --python <venv>/bin/python`). Older
HepKIT releases (the PyPI wheel) load a version-2 file without validation, drop the new fields and treat `Bar`/`Hat`
as unknown functions, so its numerators are wrong without an error (and the Higgs is massless). The tests that need
a version-2 reader (`tests/test_native_v2.py`, `tests/test_extraction.py`, the version-2 round trips of
`tests/test_output_flavour.py`) are skipped with a message on such a wheel.

### Generating diagrams from the written model

No workaround is needed (no vertex bound, no vetoes, no order tricks): selection by the declared loop orders and
roles, Wick signs from the declared statistics and Grassmann orders, the automatic vertex bound of the generator.

```python
from symbolica.community import hepkit as hk
from hepkit_renorm import builtin_model
from hepkit_renorm.output import WrittenModel

text = open("models/generated/sm_one_family_bmhv.json").read()
model = hk.Model.from_json(text)
common = dict(lorentz_spaces="split", self_energy=None, tadpoles=None, zero_snails=None, progress=None)
# gluon self-energy at total loop order 1: the one-loop graphs and the counterterm vertices deltaS1_G_G, DeltaS1_G_G
gg = model.process(["G"], ["G"]).generate_diagrams(loops=(0, 1), total_loop_order=1, **common)
# a ghost-number-1 class: exactly one breaking insertion, the Wick sign in the order (gh_G, Q1, Q1~) of the legs
ins = model.process(["gh_G", "Q1"], ["Q1"]).generate_diagrams(
    loops=1, total_loop_order=1, role_counts={"breaking": 1}, grassmann_signs="wick", grassmann_leg_order=[0, 1, 2],
    **common)
# back to the package: particles and vertices -> fields, components, store entries
written = WrittenModel.from_json(text, builtin_model("sm_one_family"))
```

`lorentz_spaces="split"` is needed as soon as a hatted structure is generated (breaking vertices, evanescent
counterterms); its numerators carry `mink(d)`, `mink(4)`, `mink(dh)` and the embeddings `PiBar` / `PiHat` and are the
faithful representation, but evaluating them needs a BMHV Dirac algebra, which FeynKit does not have yet; the
package evaluates graphs with its own loop back-end. `hepkit_graphs.generated_keys` maps the generated diagrams
back to the package's graphs and records (signs, slot assignments). Checked in `tests/test_native_v2.py`: every
vertex group of the renormalised file equals `i V` of the order store, every split-mode vertex numerator equals it
on explicit components, the generator's signs and symmetry factors equal the package's on all 253 classes of ghost
number 0 and 1, and the loop poles plus the counterterm vertices of the written file cancel at ghost number 0.

Index labels of generated numerators (HepKIT of the `p_integral` line): the generator stores numerators with
Idenso's reversibly encoded index labels. The string `vertex.numerator` (and `edge.numerator`) is decoded and reads
`gammalooprs::hedge(..)` / `gammalooprs::vertex(..)`; the tensor `vertex.numerator_expression()` keeps the encoded
labels (`idenso::cooked_<hash>`) and has no Python decoder. Code that reads index labels uses the string
(`Expression.parse(vertex.numerator)`, as `tests/written_model_support.py` does); the tensor is fine where only the
algebra matters. The Rust counterterm extraction decodes the labels itself.

### Generated models

`models/generated/` (next to the package, not installed with it) holds the renormalised models in format version 2,
written by the driver with `--schema v2`:

| file | content | size |
|---|---|---|
| `sm_one_family_bmhv.json` | one-family Standard Model (`sm_one_family`) | 1.26 MB, 912 vertex rules |
| `sm_bmhv.json` | three families, general complex Yukawa matrices (`sm`) | 4.47 MB, 2876 vertex rules |
| `sm_bmhv_mass_basis.json` | three families in the mass basis (diagonal `y_u`, `y_e`, `y_d = V diag`, CKM in the PDG parametrisation) | 3.52 MB, 2414 vertex rules |

Regenerate them with `models/generated/regenerate.py` (its docstring: about 20 min cold for one family, 1.5 h for
three; a rerun with the same work directory is warm):

```
cd python/hepkit_renorm
SYMBOLICA_LICENSE=... python models/generated/regenerate.py /path/outside/the/repository/work -j 56
```

Checks: `tests/test_generated_models.py` loads every file in a version-2 HepKIT (validation, canonical round trip,
loop orders kept apart, the Higgs `mass_squared`, the flavour block; default suite, skipped on the PyPI wheel) and,
slow, compares the three-family files with the writer's output from the stored order store
(`tests/data/sm_store.json.gz`); `tests/test_native_v2.py::test_shipped_model_is_current` (slow) does the same for the
one-family file. The files of the integration came from runs whose checks all passed (16 of 16 for one family, 30 of
30 for three families) and whose order stores are byte-identical to stage A's and stage D's.

Counterterms of different loop orders stay separate entries: a vertex rule has one leg set, one role and one
`loop_order`; every store entry is one operator per role and loop order (`S0`, `Delta1`, `deltaS1`, `DeltaS1`,
`bd_deltaS1`, `bd_DeltaS1`, and at order `l` the entries of order `l`); every coupling of an entry of order `l >= 1`
has its own Laurent block. Nothing merges orders into one coupling, so the generator selects them individually
(`total_loop_order`, `role_counts`); the order-2 and order-3 entries will be further operators of the same kind. They are not in `assets/models/json`: GammaLoop embeds that directory in its binaries
and lists every model there as built in, and it cannot use these (hatted counterterm rules, split Lorentz spaces,
Laurent couplings without numerical values).

## Conventions (report 03_setup, 03b; binding)

1. `d = 4 - 2 eps`, metric `diag(+,-,-,-,...)`; every index explicit; a label occurring twice is contracted.
2. `gbar`/`ghat` are the 4- and (d-4)-dimensional metrics; `gammabar`/`gammahat` the split gammas;
   `{gammabar, gamma5} = 0`, `[gammahat, gamma5] = 0`; `ghat(mu,mu) = d - 4` (tree level: no eta tag).
3. `eps^{0123} = +1` (Idenso's symbol is `-i` times it: convert at the boundary).
4. `D_mu = d_mu - i g_r T^a A^a_mu`; `cal(T)^a = g_r T^a`, `fg^{abc} = g_r f^{abc}`; `Tr(T^a T^b) = delta/2`.
5. Grassmann order = order of occurrences; derivations act from the left; left/right derivatives as in eq:ST.
6. Vertex function `V` = coefficient of `theta_1..theta_n` in `Y[sum theta_k e_k e^{-i p_k x}]`, momenta incoming,
   `d_mu -> -i p_mu`; Feynman rule `i V`; exchanging two odd legs flips the sign.
7. Hermitian conjugation reverses the occurrences; `gh` real, `agh^dag = -agh`, the source of a real field is
   imaginary, `Psi^dag -> Psibar` with the Dirac adjoint on coefficients.
8. Fields: `F` (gauge field of factor F), `gh_F`, `agh_F`, `b_F`, fermion `f`/`fbar` (Dirac field incl. the
   sterile partner), scalar `phi`/`phidag`, source of X `src_X` (= X* of eq:Phistar).
9. Slots of dimension one are dropped (U(1) adjoint, singlets, one generation).
10. Exact arithmetic only: Symbolica rationals and `i` symbolically; group tensors over GF(p).

## Public API

Import paths are `hepkit_renorm.<module>`; the names re-exported by `hepkit_renorm` are marked (top).

### spec

- `builtin_model(name) -> Model` (top): load `models/<name>.toml` (e.g. `"sm_one_family"`).
- `load_model(path) -> Model` (top), `model_from_dict(doc) -> Model` (top): TOML format in the `spec` module
  docstring and in `models/sm_one_family.toml`. Unknown keys, unsupported options, non-invariant Yukawa or
  potential terms raise.
- `Model` (top), a dataclass with
  - `name`, `generations`, `factors: dict[str, GaugeFactor]` (ordered), `fermions: dict[str, FermionMultiplet]`,
    `scalars: dict[str, ScalarMultiplet]`, `parameters: dict[str, Parameter]`, `potential: tuple[PotentialTerm]`,
    `yukawas: tuple[YukawaTerm]`, `gauge_fixing: GaugeFixing` (`.kind == "linear_covariant"`, `.xi` an
    Expression), `regularisation: Regularisation`, `fields: FieldTable` (derived);
  - `param(name) -> Expression`: symbol of a parameter or coupling (real unless declared complex);
    `coupling(factor) -> Expression`; `flavour_tensor(name, i, j)`: `y(i, j)` or the plain symbol without
    flavour slots;
  - `simplifier(expand_projectors=True) -> tensors.Simplifier` with the model's dimensions;
    `group_evaluator(field) -> groups.GroupEvaluator`; `slot_labels(field_name) -> tuple[Expression]` (fresh);
  - `yukawa_structure(y) -> (projector, [(factor, "delta" | "epsf", [(field_position, slot), (..)])])`;
  - `multiplet_generators(multiplet, field, couplings=None) -> ndarray[a, i, j]` (combined adjoint index over
    all factors, the report's 12 values for the SM); `group_invariants(field) -> {"S": {(f, r): expr},
    "C": {f: expr}, "C_ad": {r: expr}}` (tab:invariants); `anomaly_tensor(field) -> ndarray[a, b, c]`
    (eq:Dabc, unit couplings, times generations);
  - `rigid_defects(density, field) -> list[Monomial]`: monomials that are not rigidly invariant (empty list:
    invariant; the test is monomial by monomial, which is sufficient);
  - `vanishes_modulo_group(expr, open_labels, field) -> bool`: zero test of a simplified expression (e.g. a
    vertex function) after explicit evaluation of its group tensors, terms collected by their non-group part;
    decides Lie-algebra identities such as `[T^a, T^b] = i f^{abc} T^c` that the simplifier does not apply
    (needed for `s S_0`: its physical four-point parts cancel only by the Lie algebra).
- Data classes: `FermionMultiplet(name, chirality, reps, flavoured=True)`, `ScalarMultiplet(name, complex, reps,
  flavoured=False)`, `Parameter(name, real=True, flavour=False)`, `PotentialTerm(coupling, bilinears,
  factor=1)`, `YukawaTerm(coupling, fermion_bar, scalar, fermion)`, `GaugeFixing(kind, xi)`, `Regularisation`.

### fields

- `FieldTable`: ordered immutable mapping `name -> FieldInfo`; `order(name)` (canonical occurrence order),
  `odd(name)`.
- `FieldInfo(name, kind, odd, ghost_number, dimension, slots, charges, conjugate, conj_sign, factor, multiplet,
  chirality, source_of, source)`; `kind` in `gauge, ghost, antighost, auxiliary, fermion, fermion_bar, scalar,
  scalar_conj, source`; `is_source`; `lorentz_slots()`.
- `Slot(space, factor=None, rep=None)`: `rep` in `"F"`, `"Fbar"`, `"A"` for group slots (already conjugated for
  conjugate fields and sources); U(1) charges are in `FieldInfo.charges`.
- Slot order of a field: Lorentz, spinor, group slots in factor order, flavour. Statistics, ghost number and
  dimension of the sources follow from their field (opposite statistics, `-1 - gh`, `3 - dim`).

### tensors

- Label constructors: `lor(n)`, `spin(n)`, `adj(factor_symbol(F), n)`, `fund(factor_symbol(F), n)`, `flav(n)`;
  `Space(kind, factor, dim)` with `.label(n)`, `.key`; `LORENTZ`, `SPINOR`, `FLAVOUR(n)`, `adjoint_space`,
  `fundamental_space`; `fresh(space) -> label` (process-wide, deterministic, numbers >= 10^6).
- Heads (Symbolica symbols, also in `HEADS`): `g, gbar, ghat, eps, p, sp, spbar, sphat, gamma, gammabar, gammahat,
  gamma5, PL, PR, delta, T, f, dsym, epsf, d`; `I` is the imaginary unit. Meaning in the module docstring.
- `Simplifier(group_dims, n_flavours, expand_projectors=True)`; `__call__(expr) -> expr`: expanded, rewritten to
  fixpoint, dummies relabelled canonically. Canonical mode: projectors as `(1 -/+ gamma5)/2`, full gammas split,
  `gamma5` moved right, free full metrics and `sp` split into barred + hatted parts. Gamma matrices are not
  reordered among themselves: general equality needs exact numerical fingerprints.
- `conjugate(expr)`: complex conjugate with the Dirac adjoint of spinor heads; `absorb(expr)`: absorb `g` and
  `delta`; `canonical_relabel(term, keep=())`, `canonical_form(expr, keep=())`; `labels_in(term)`,
  `free_labels(term)`, `label_space(label)`, `rename(expr, pairs)`, `contains_head(expr, head)`,
  `is_evanescent(term)` (contains `ghat`, `gammahat` or `sphat`).

### groups

- `GaugeFactor(name, group, coupling)`: `group` is `"SU(N)"` or `"U(1)"`; `abelian`, `n`, `dim_adjoint`,
  `rep_dim(rep)`, `adjoint_space()`, `rep_space(rep)`. Representations: `"1"`, `"F"`, `"Fbar"`, `"A"`, or a
  `Fraction` charge for U(1); `conjugate_rep(factor, rep)`.
- Explicit tensors over a `PrimeField`: `su_generators(n, field)` (generalised Gell-Mann / 2, Gell-Mann order),
  `su_structure_constants`, `su_d_tensor`, `rep_generators(factor, rep, field)`, `product_generators(factors,
  reps, field, couplings=None)`.
- Invariants: `dynkin_index(factor, rep, field)`, `casimir_value(factor, rep, field)` (Fractions, exact);
  `invariant_tensors(factor, reps, field) -> list[ndarray]` (null space of `sum_k T^a_(k)`, dense, for products of
  up to a few thousand components).
- Symbolic builders: `generator_expr(factor, rep, a, i, j)` (`T(a,i,j)`, `-T(a,j,i)`, `-i f(a,i,j)` or the
  charge), `structure_expr(factor, a, b, c)`.
- `GroupEvaluator(factors, field, n_flavours)`: `evaluate(term, open_labels, values=None) -> ndarray` for a
  product term of group heads, numbers and symbols (values for the symbols); `number(expr)`;
  `complex_rational(num) -> (re, im)`.

### exact

- `PrimeField(p)`: `field(x)` image of an int/Fraction, `inv`, `sqrt` (smaller root, fixes the embedding of
  `Q(i, sqrt n)`), `i`, `reconstruct(x) -> Fraction`, `array`, `zeros`, `reduce`, `einsum`, `matmul`, `is_zero`,
  `row_reduce`, `rank`, `nullspace`. Elements are Python ints, arrays are `numpy` object arrays.
- `default_field()` (31-bit prime with `sqrt` of -1, 2, 3, 5, 6, 7, 10), `second_field()` (independent prime,
  for confirming reconstructions), `find_prime(start, squares)`, `is_prime`.

### functional

- `Occurrence(field, slots=(), derivatives=())` (top): `d_{derivatives} field[slots]`.
- `Monomial(coefficient, occurrences)` (top): ordered Grassmann product; `fields()`, `separated()`.
- `Density(fields, expr=0)` (top), immutable, canonical, possibly with free labels:
  - constructors `Density.monomial(fields, coefficient, *occurrences)`, `Density.from_monomials(fields, monos)`;
  - views `monomials()`, iteration, `len`, `is_zero()`, `==` (exact canonical equality), `free_labels()`,
    `parity()`, `field_content() -> Counter`;
  - algebra `+`, `-`, unary `-`, `scale(c)`, `*` (graded product, left factor first, equal free labels
    contract), `total_derivative(mu)`, `rename(pairs)`, `map_coefficients(fn)`, `apply(derivation)`,
    `conjugate()`, `simplify(simplifier)`;
  - BMHV: `split_lorentz(simplifier)`, `physical(simplifier)` (P), `evanescent(simplifier)` (E = 1 - P),
    `four_dimensional_limit(simplifier)` (P, then d -> 4).
- `LocalFunctional(fields, expr=0)` (top): a `Density` without free labels, meaning `int d^d x`;
  `LocalFunctional.integrate(density)`, `density()`;
  `functional_derivative(field, labels, side="left" | "right") -> Density` (free `labels` in the slots of the
  field); `integrate_by_parts(field)`; `vertex_function(legs, simplifier=None, momentum_conservation=True) ->
  Expression` (the single code path for V: Feynman rules, counterterm rules and basis vertex functions);
  `leg_classes()`, `vertex_functions(simplifier) -> {class: V}`, `vanishes(simplifier)` (zero up to integration by
  parts). The product of two local functionals is not defined (multiply densities).
- `Leg(field, labels, momentum)` (top), `standard_legs(fields, names) -> list[Leg]` (top): deterministic labels
  `space.label(10000 + 10 k + j)`, momenta `1..n`.
- `Derivation(parity, images)` (top), `FieldImage(labels, density)` (top): a graded left derivation defined by its
  images on fields (missing fields are annihilated, images are checked for parity); `derivation(density)`;
  commutes with partial derivatives.
- `field_symbol(name)`: the symbol naming a field in the canonical expression
  `sum coeff * occ(pos, field, slots..) * dv(pos, mu)` held in `Density.expr`.

### action

- `classical_action(model) -> LocalFunctional` (top): `int (L_gauge + L_fermion + L_scalar - V + L_Yuk)` in the
  BMHV regularisation (eq:Lgauge, eq:Lferm, eq:LHiggs, eq:LYuk); `classical_sectors(model) -> {"gauge",
  "fermion", "scalar", "potential", "yukawa"}` (top).
- Building blocks: `covariant_derivative(model, field, mu, labels) -> Density` (top) for any field, including
  `(D_mu omega)^a` on ghosts; `field_strength(model, factor, mu, nu, a) -> Density` (top); `gauge_kinetic`,
  `fermion_terms`, `scalar_kinetic`, `potential`, `yukawa_terms`.

### store

- `Role` (`tree`, `breaking`, `ct_singular`, `ct_finite`); `StoreEntry(name, loop_order, role, laurent={k: LocalFunctional},
  description)`: the functional `sum_k eps^k C_k` (coefficients eps-free, may contain `d` and `EVANESCENT_TAG`);
  `powers`, `coefficient(k)`, `leg_classes()`, `to_dict()` / `from_dict(fields, doc)`.
- `OrderStore(fields)`: `add(entry)`, `entry(name)`, `entries(max_loop_order=None, roles=None)`, `loop_orders()`,
  `tree_action()` (sum of the tree entries, the quadratic form of the propagators), `to_json()` /
  `from_json(model, text)` (exact round trip). `tree_store(model, brst=None)`: entries `S0` and `Delta1`.

### output

- `write_model(model, store, options=WriterOptions()) -> WrittenModel`; `tree_model(model, options=None, brst=None)`:
  the tree-level regularised model (`S_0` with gauge fixing, ghosts and sources; `Delta_1` with order `DELTA`) in
  Feynman gauge. Encoding conventions (components for non-native groups, commuting ghost encoding and markers
  `bmhv::bar`/`bmhv::hat` in v1, coupling orders, v1 annotations and `v2_overrides`, the native fields of format
  version 2) in the module docstring.
- `WriterOptions(schema="v1" | "v2", name, native_colour="auto", substitutions={"xi": 1}, max_loop_order, orders=
  OrderNames(), regulator="eps", tag="eta", symbols, dimensions=(6, 8, 4), samples, seed, dimension="d",
  hat_dimension="dh", scale="mu", operators={})`; `OrderNames` (defaults `G<factor>`, `YUK`, `POT`, `DELTA`, `SRC`,
  `CT`, `CTPOLE`, `CTFIN`). Format version 2 only: `dimension`, `hat_dimension`, `scale` are the symbols of the
  `regularization` block; `operators` maps store entries to their `definition` and further coefficient data
  (written to `extensions.hepkit_renorm.operators`; the driver passes the renormalisation constants and the
  `r_alpha`).
- `WrittenModel`: `data` (JSON document), `reverse_map`, `json_string()`, `write(path)`, `load()` (HepKIT model),
  `package_rule(vertex, power=0)` (the package `VertexRule` behind a written vertex, legs in its order);
  `WrittenModel.from_json(text, model)` reads a written file back (v1 or version 2, also HepKIT's canonical JSON of
  it) with its embedded reverse map (empty store).
- `ReverseMap`: `particles` (`ParticleRecord`: field, `{slot: component}`, antiname, pdg), `vertices`
  (`VertexRecord`: store entry, loop order, role, package leg class, components per leg, orders, Laurent powers,
  evanescent), `propagators`, `parameters` (UFO name -> package kind and reference), `orders`; `particle(name)`,
  `vertex(name)`, `symbol(model, ufo_name)`, `to_dict()` / `from_dict()` (also embedded in the JSON under
  `hepkit_renorm.reverse_map` in v1, `extensions.hepkit_renorm.reverse_map` in format version 2),
  `ReverseMap.from_document(data)` (either place). `component_samples(fingerprinter, fields, components, n)`: fingerprint samples with
  the component slots fixed (evaluates a package vertex function at the components of a written vertex).

### graphs

- `GraphRecord(legs, vertices, propagators, symmetry_factor=1, name="", tags=())`: one graph of `Gamma_{legs}`
  (value with Feynman rules `i V`, propagators, symmetry factor and Wick sign); `legs` are the class legs
  (`standard_legs`, Grassmann order, incoming momenta). Derived: `loops`, `routing()` (propagator momenta from momentum
  conservation, loop momenta `p(LOOP_MOMENTUM + l)` on the chords), `leg_momentum(v, j)`, `grassmann_sign(table)`
  (global Wick rule, module docstring), `superficial_degree(table)`, `is_one_particle_irreducible()`, `attachment(end)`.
- `GraphVertex(legs, value, ends, outgoing=frozenset(), dimension=4, order=0, origin="")`, `GraphVertex.from_rule(rule,
  ends, dimension=..)`: any vertex function in the package vocabulary (S_0, Delta_1 with `dimension=5`, counterterms);
  `ends[j]` is `ExternalEnd(leg)` or `PropagatorEnd(propagator, side)` (side 0: the `X` end, momentum flows in).
- `GraphPropagator(fields, labels, numerator, denominators)`: `numerator / prod (k^2 - m^2)^n`, `k = p(0, mu)`;
  `GraphPropagator.from_rule(rules.Propagator, {xi: 1})` splits a rule (Feynman gauge by substitution);
  `split_denominators(value)`.

### loops

- `OneLoopBackend()`: `supports(graph)`, `prepare(graph, model) -> PreparedGraph` (symbolic, dimension-independent),
  `evaluate(prepared, fingerprinter, samples) -> Laurent`. `local_uv(graph, model, fp, samples)`; `evaluate_graphs(
  prepared_list, fp, {leg fields: Samples}, processes=N)` (forked workers, identical results).
- `Laurent(loops, field, n, coefficients)`: `T G = (i/(16 pi^2))^L sum c[r, k] eta^r / eps^k`, `c[r, k]` as values on
  the samples (contracted with the polarisations like `Fingerprinter.evaluate`, any `D`); `N0 = c[0,1]`, `N1 =
  c[1,1]`; pole operators `K()`, `Kf()`, `Ke()` (sec:m-K); `+`, `scale`. The poles are there in any `D`. The finite part
  (`r >= k`: `c[1,1]`) that the back-end `gammaloop` reads from records is there in `D = 4` only and at ghost number one
  only: elsewhere the data come without it, `finite_missing` says why, and reading it raises `BookkeepingError`. Compare
  `sum_G N0` with the fingerprint of `-16 pi^2 eps V_{delta S}` and `P N1` (D = 4) of the ghost-number-one graphs with
  `X_1`.
- `LoopBackend` (Protocol) for later l-loop back-ends; `divergent_subgraphs(graph, table)` (forest elements);
  `embed_samples(samples, fp, fp_larger)`.
- Method (module docstring): massless Taylor expansion to the superficial degree (logarithmic terms only), tensor
  reduction by pairings of loop-momentum slots, dense Lorentz-Dirac tensors per factor part with separate group
  tensors, exact network contraction; the tag `eta` from the polynomial dependence on the internal hatted dimension,
  obtained by evaluating with internal indices in `D_ext + m` dimensions (odd ones included) and solving the
  Vandermonde system. Validated against the toolkit (`tests/data/loops_toolkit_golden.json`) and the class results
  g0_VV, g1_cV, g1_cFF, g1_cVVV_cVVVV (`tests/test_loops.py`, about 20 s).

### diagrams

- `VertexFamily(name, rules, dimension=4, loop_order=0, power=0, insertion=False)`: the rules of one Laurent
  coefficient of one store entry; `store_families(model, store, order)` (entries of loop order `< order`; tree:
  `tree_rules`, other roles: all classes, two-point ones included; dimension `4 + g dim s`; role `breaking` is an
  insertion); `graph_propagators(model, store, substitutions=None)` (`{(X, Y): GraphPropagator}`, Feynman gauge).
- `enumerate_graphs(model, legs, families, propagators, *, order=1, insertions=0, min_loops=1, loops=None,
  one_particle_irreducible=True) -> Enumeration`: connected (1PI) graphs with `L + sum_v L_v = order`, exactly
  `insertions` insertion vertices; legs in the given (Grassmann) order. `Enumeration.topologies` (kept),
  `.vanishing` (odd automorphism), `.records(model, propagators)`.
- `Topology(legs, vertices, externals, lines, key, symmetry_factor, loops, order, power)`, `.describe(families)`;
  `record(topology, families, model, propagators) -> GraphRecord`; `topology_key(vertices, externals, lines)`
  (canonical key, equal iff isomorphic); `automorphisms(topology)`; `line_keys(propagators)` (one orientation per
  line), `line_fields(a, b, keys)`.

### hepkit_graphs

- `generated_keys(written, model, fields, families, propagators, *, loops=1, order=None, insertions=0,
  tuples=None) -> {key: [Generated(particles, lines, symmetry_factor, sign, topology, determined)]}`: HepKIT's one- or
  l-loop 1PI diagrams on all component tuples (`component_tuples(written, fields)`) mapped to multiplet-level keys
  through the reverse map. `generation_options(written, model, fields, *, loops, order, insertions)` (always
  `threads=1`: one generator thread per call, whatever the number of worker processes): on a v1 file
  the workarounds of the generation scout (vertex bound from Euler, exact DELTA/SRC/CT orders, no internal sources);
  on a file in format version 2 only the declared semantics (`total_loop_order`, `role_counts`, split Lorentz
  spaces, the Wick sign in the class leg order), and every component diagram carries the generator's Wick sign and
  its multiplet-level `Topology` with the generator's slot assignment (`diagrams.record` of it is the package's
  graph record of exactly that diagram).

### class_results

- `ClassComputer(model, store, order=1, *, backend=None, cache=None, processes=1, families=None,
  propagators=None)`: `enumerate(fields)`, `records(fields)`, `samples(fp, fields, n, salt=0, physical=False)`,
  `compute(fields, fp, samples) -> ClassResult`; insertions = ghost number of the class (0 or 1).
- `ClassResult(fields, ghost_number, order, samples, fingerprinter, graphs, vanishing, seconds, cached)`:
  `laurent` (sum; `by_loops()` at `l > 1`), `N0`, `N1`, `compare(values, r=0, k=1)`; `N1`, and `compare` with `r >= k`,
  raise `BookkeepingError` where the data say that their finite part is missing (records of `gammaloop`: outside
  `D = 4`, or ghost number zero); `GraphResult(name, symmetry_factor, sign, power, laurent)`.
- `physical_samples(fp, samples)` (`Pphys` on the fermion legs); `ResultCache(directory)` (per-graph JSON files keyed
  by SHA-256 of the graph record, back-end, prime, dimension, `i` embedding, parameter values and samples).
- Gates (`tests/test_class_results.py`): V5 (pole, D = 6, full spinors: `V_G`, `V_{b_d G}`) and V6 (`P N1`, D = 4:
  `V_{X_1}`) for every class of ghost number 0 and 1 against the reference engines (`--runslow`; a selection covering
  every sector by default).

### parametric

- `ParameterSpace(model, action, fixed=None)`: free parameters (`names`, `symbols`), fixed ones (rational values,
  e.g. `{"xi": 1}` or every parameter for a computation at one point), the derived gradings `weights` (every
  monomial of `S_0` with `n` legs has weight `n - 2`) and `dimensions`; `expand(F) -> {exponents: F_e}`,
  `grade(F) -> (grade, excess)`, `support(weight, dimension)`, `values(point)`, `random_points`, `expression(poly)`.
- `ParametricMatrix(field, shape, terms)`: `at(point)`, `hstack`, `vstack`, `rows`, `columns`, `scale`,
  `from_values`; `parametric_rows(fp, space, functionals, blocks)`: fingerprints as polynomials in the parameters.
- `reconstruct(make_evaluator, supports, space, complex_values=False)`: exact polynomials from evaluations at random
  points over several primes (CRT, confirmed by one more prime). `Polynomial` = `{exponents: Fraction | (re, im)}`.

### matching

- Class data (units of `class_results`): `ClassData` protocol (`values(quantity, fields, fp, samples)`), quantities
  `POLE` (`N0`) and `BREAKING` (`P N1`); `FunctionalData(brst, counterterm=C, breaking=X, counterterm_variation=None)`
  (golden data or symbolic results; also parametric), `CombinedData(default, {class: provider})`.
- `OrderContext(model, order=1, brst=None, fixed=None (Feynman gauge), Q=None, N=None, singular=None, seed=0)`: bases
  (built on first use), fingerprinters per prime, sample blocks, supports.
- `match_singular(ctx, data, dimensions=(6,)) -> SingularResult`: `coefficients` on the singular basis,
  `four_dimensional`, `constants` (`Z[<multiplet or factor>]` = `delta Z`, `d[<parameter>]` = `delta p`; report
  convention, without `1/(16 pi^2 eps)`), `relative(p)`, `evanescent` (`{name: (poly, b_d-closed)}`),
  `closure_rank`, `functional()`. `field_directions(model, action)`, `parameter_directions(model, action)`.
- `pole_identity(ctx, singular, data) -> PoleIdentity(classes, failed, ...)`, `.holds`.
- `match_breaking(ctx, data, cohomology=False, reconstruct_coordinates=False) -> BreakingResult` (`coordinates`,
  `closed`, `anomaly: AnomalyReport(complement, coefficients, image_rank, cohomology)`, `.anomalous`).
- `match_remainder(ctx, data, restoring_functional, classes) -> RemainderResult` (eq:m-LP, bookkeeping B);
  `evanescent_basis(ctx, classes)`.

### st_solve

- `standard_normalisation(model, mode="full" | "minimal", fallback=True, fermion_kinetic=False) -> Normalisation`:
  (N1) no pure-matter classes, (N2) longitudinal two-point gauge terms, (N3) no `rhotilde.d omega` and no
  structure-constant part of `(rhotilde, A, omega)`, (N4) no abelian ghost; `fermion_kinetic` keeps the fermion
  kinetic terms (N1k: no gauge vertex of the first factor of each multiplet).
- Conditions: `ClassCondition(name, description, predicate)`, `ElementCondition(name, description, names)`,
  `ProjectedCondition`, `transverse_two_point(model, factor)`, `antisymmetric_vertex(model, factor)`.
- `solve_restoring(ctx, data, normalisation=None, basis=None) -> RestoringResult`: `coefficients`, `functional()`,
  `nonzero()`, `unique`, `unknowns`, `allowed`, `rank_allowed`, `rank_all`, `kernel`, `existence` (`[(direction,
  classes in which it can be tested)]`), `existence_total`, `conditions` (`ConditionReport`: applied, relaxed,
  dropped). Raises `AnomalyError` (with the `AnomalyReport`) or `ExistenceError` (fallback off).

### orders

- `run_order(ctx, poles, breaking, normalisation=None) -> OrderResult(order, singular, restoring, breaking, poles,
  remainder)`; `order_entries(result)` / `update_store(store, result)`: `deltaS<l>` (`ct_singular`, `eps^-1`),
  `DeltaS<l>` (`ct_finite`), `bd_deltaS<l>`, `bd_DeltaS<l>` (`breaking`, bookkeeping A), `hatDelta<l>` (`breaking`,
  bookkeeping B, with a remainder), loop factor `(1/(16 pi^2))^l` written out; `prune(model, F)` (drop vanishing
  classes); `counterterm_model(model, store)` (the renormalised model file, Feynman gauge).
- Store entries carry `bookkeeping` (`""`, `"A"`, `"B"`); `OrderStore.entries(..., bookkeeping=...)` filters.
- Gates: `tests/test_sm_gates.py` (V7, V8 on the report's golden data, `--runslow`, about 10 min),
  `tests/test_sm_pipeline.py` (pipeline data through the same interface at a rational point, `--runslow`); fast
  toy-model tests `test_parametric.py`, `test_matching.py`, `test_st_solve.py`, `test_orders.py`.

### loopdata

- `ResolvedLoopData(computer, space, processes=1, cache=None, seed=0)`: the `ClassData` protocol from the graphs of a
  `ClassComputer` (order 1): `values(quantity, fields, fp, samples)` at the point of `fp`, `parametric(...)` as a
  polynomial in the free parameters (each graph evaluated at as many points as its derived support has monomials:
  `graph_support(graph, space, omega)`), `prefetch([Request])` (all graphs, points and classes in one pool of
  forked workers, per-graph cache), `graphs(fields)`, `stats` (`LoopStatistics`).
- `RequestRecorder` / `recorded(consumer, space)`: dry run of a consumer of class data (its requests, answered with
  zeros), so that they can be evaluated in one batch.
- `localise(ctx, data, quantity, elements, classes, *, dimension, physical=False, complex_values=False, salt=51)
  -> LocalForm`: the data as a local functional on the elements, coefficients exact polynomials on their graded
  supports, reconstructed at one prime (both embeddings of `i` if complex) and confirmed at a further prime
  (`MatchingError` with the failing classes outside the span). `LocalForm.functional(ctx)`, `.nonzero()`.
- `backend.evaluate_jobs([(prepared, fingerprinter, samples)], processes=N)` (re-exported by `loops`): the batch
  evaluator behind `evaluate_graphs`; `parametric.interpolate_outputs` (one prime of `reconstruct`);
  `linalg.reconstruct_all`.

### driver

- `renormalise(spec, RunOptions(...)) -> RunResult(model, brst, store, orders, contexts, written, report,
  loop_data, manifest, readouts)`; `run_from_store(model, store, options, *, brst=None)` (the loop from an order store,
  without the steps of order 0: a toy whose vertices are store entries); `RunOptions(output, order=1, cache=None,
  processes, normalisation="full", fermion_kinetic=False, fallback=True, pole_identity=True, cohomology=False,
  schema="v1", seed=0, name=None, mass_basis=False, reference=None, loop_backend="python", gammaloop=None, log=None,
  target=None, bookkeeping="B", classes=None, coefficient_parameters=None, start_store=None, resume=False,
  structural=(), fixed=None, basis=None, lp_check=True, families=None, fit_dimensions=None, fit_check_dimension=None)`; the order loop:
  `MAX_ORDER`, `LOOP_WORDS`,
  `MANIFEST`, `ClassSelection`, `OrderSelection`, `load_selection(spec, orders)`, `check_capabilities(name,
  capabilities, order, bookkeeping)`, `forest_classes(model, computer)`, `check_coverage(store, model, brst, *,
  forest, tree, trees, structural)`, errors `BackendCapabilityError` (an `OrderNotSupported`), `ManifestMismatch` (a
  `RunOptionsError`), `IncompleteClassSelection`, `ClassRefused` (section "The order loop"); loop back-ends:
  `LOOP_BACKEND_NAMES`, `LOOP_BACKENDS`, `LOOP_BACKEND_MODULES`, `register_loop_backend(name, factory)`,
  `ADDED_LOOP_BACKENDS`, `add_loop_backend(name, factory)`, `loop_backend_factory(options)`, `LoopBackendFactory`
  (section "Loop back-ends"); `RunReport` (`steps`, `checks`, `results`, `outputs`, `status`, `passed`, `to_dict()`,
  `text()`, `summary()`); `Check`, `Step`; `missing_for_order(l)`, `OrderNotSupported`; `RunOptionsError` (options
  that cannot apply to the model, raised before any computation); `ReferenceRun.load(directory, model)` (a finished
  one-generation run of the same specification); `flavour_checks(model, store, order, breaking, reference=None, *,
  seed=0, dimensions=(4, 6)) -> (checks, summary)`; `resolve_model(spec)` (model, `.toml` file or built-in name);
  `ORDER_DATA`. Command line: `python -m hepkit_renorm --help` (`--mass-basis`, `--reference DIR`, `--loop-backend`,
  `--gammaloop`, `--target`, `--bookkeeping`, `--classes`, `--start-store`, `--resume`, `--coefficient-parameters`,
  `--fit-dimensions`, `--fit-check-dimension`).
- `flavour_checks` (module): `covariance(model, functional, *, dimension=4, samples=3, seed=3) -> FlavourCheck`,
  `diagonal_reduction(model, reference, functional, reference_functional, scalars, families, *, bosonic="sum" |
  "flavour", dimension=4, ...) -> FlavourCheck(classes, nonzero, failed, passed)`, `reference_mismatch(model,
  reference)`, `diagonal_values`, `embedded_samples`, `checked_classes`.
- Gates: `tests/test_driver.py` (chiral QED end to end, fast; `--runslow`: its pole identity and an anomalous model),
  `tests/test_driver_sm.py` (the one-family SM from its specification compared with the report coefficient by
  coefficient through `tests/driver_golden.py`, `--runslow`); `tests/test_flavour_checks.py` (the flavour run checks
  on the golden three-family run against stage A, default) and `tests/test_driver_flavour.py` (report formatting and
  refused options, default; `--runslow`: the toy end to end, the three-family SM end to end with the literature beta
  functions, the golden constants and store, the flavour structures and the mass basis; `HEPKIT_RENORM_SM3_RUN`
  checks a finished run instead of running); `tests/test_loop_backend_options.py` (the loop-back-end options and
  their refusals; chiral QED with `--loop-backend python` equal to the default byte for byte; a back-end registered
  under `gammaloop` is the one the driver builds and names); `tests/test_driver_orders.py` (the order loop: section
  "The order loop").

## Interfaces for the next modules

- `brst` builds `L_gf + L_ext = s(gauge fermion)` (eq:gf-exact), the BRST derivation `s` (`Derivation(1, ...)`
  with images built from `covariant_derivative`, `generator_expr`, `structure_expr` and the slot reps of
  `FieldInfo`), the Slavnov-Taylor operator (products of `functional_derivative`s over the pairs
  `(src_X, X)`), `b_d`, and `Delta_1 = s S_0`. `S_0 = classical_action(model) + L_gf + L_ghost + L_ext`. The
  gauge-fixing parameter is `model.gauge_fixing.xi`; the ghost sector fields and sources are already in
  `model.fields`.
- `rules` wraps `LocalFunctional.vertex_function` (Feynman rule `i V`), inverts the quadratic part for the
  propagators and writes HepKIT JSON; the readable form uses `model.simplifier(expand_projectors=False)`.
- `fingerprint` evaluates coefficients exactly: the group part with `GroupEvaluator`, Lorentz and Dirac heads
  with explicit components in d = 4 and d > 4 (to be added there), over `exact.PrimeField`.

## Design decisions

- Coefficients are Symbolica expressions over the package's own head vocabulary, not spenso/Idenso tensors:
  Idenso's tensor inference rejects metrics between 4- and (d-4)-dimensional slots and Python accepts only
  single-symbol dimensions (scout notes on the algebra), while the functional layer needs explicit
  bar/hat projectors and exact Grassmann bookkeeping. The writer translates to UFO/spenso structures.
- Group tensors are explicit over a prime field: an orthonormal basis of su(3) has no rational form (the trace
  form on the Cartan part has discriminant 3 modulo squares), and SU(N) needs sqrt(2k(k+1)) for every k < N. In
  GF(p) with the required roots every identity is exact; rational invariants are reconstructed.
- Grassmann order lives in the ordered occurrence list, outside Symbolica's commutative product; a density is
  stored as one canonical Symbolica expression, so equal monomials merge and equality is exact.

## Stage D: flavour (generations > 1, complex and matrix parameters)

Design note (binding for the stage D modules): `SCRATCHPAD/automation/stageD/DESIGN.md`. Foundations (step 1):

- **spec**: `generations = N_f`; fermions are flavoured by default, scalars not; `Parameter(real, flavour)`. With
  `N_f > 1` a `flavour = true` parameter is an `N_f x N_f` matrix `FlavourMatrix(name, row, column)` read off its
  Yukawa terms: `L` contains `-y(i, j) fbar_i phi P f_j + h.c.`, first index on `fermion_bar` (row), second on
  `fermion` (column); for the SM the doublet index first. `Model.flavour_matrices`, `is_matrix(name)`,
  `flavoured_multiplets()`, `scalar_multiplet(name)`. Validation: matrices only in Yukawa terms between flavoured
  fermions with an unflavoured scalar, typed once; a Yukawa between flavoured fermions needs a matrix. Built-in
  `builtin_model("sm")` (three families) and `builtin_model("toy_flavour")` (two generations).
- **flavour** (new): `Letter = (matrix, dagger)`, `Word`, `dagger(word)`, `Structure(chains, traces)` (`degree`,
  `conjugate()`, `str`), `FlavourAlgebra(model)` (`source`/`target` of a letter, `words(start, end, degree)`,
  `traces(degree)`, `structures(starts, ends, degree, max_traces)`, `expression(structure, start_labels,
  end_labels)`, `structure(flavour_factor, start_labels, end_labels) -> (Structure, identity loops)`),
  `split_flavour(expr)` (terms as flavour factor x flavour-free rest), `flavour_role(model, field)` (`"start"` like
  `fbar`, `"end"` like `f`), `FIELD_RENORMALISATION = "hermitian"` and `field_renormalisation_words`, the
  flavour-blind path `flavour_blind(fp, samples)`, `structure_values(...)`, `factorised_evaluation(fp, expr,
  samples)` (equals `fp.evaluate`), and `rotated_samples(fp, samples, {multiplet: A})` (spurion covariance).
- **fingerprint**: flavour matrices and their conjugates are per-sample random data (`Samples.parameters`, keys
  `fp.matrix_key(name, conjugate)`, values `fp.matrix_values(name, conjugate, samples)`; fixed when given in
  `values`); polarisations of flavoured legs are products `rest x phi` (`Samples.flavours`, `Samples.factor(j, p)`);
  `explicit_samples(..., parameters=None, flavours=())`. Derived samples must keep these fields
  (`dataclasses.replace`). Nothing changes with one generation.
- **parametric**: a complex scalar parameter is two variables (`y`, `conj:y`); flavour matrices are not variables
  but enter the gradings (`matrices`, `matrix_weights`, `matrix_dimensions`; `grade` counts their heads);
  `ParameterSpace.conjugate(poly)`.
- **tensors**: Kronecker deltas are absorbed into `conj(y(i, j))`.
- Gates (`tests/test_flavour_gates.py`, three generations, about 30 s): V1 rules, S_0 hermitian, V2 (ST(S_0) =
  Delta_1, Delta_1 evanescent, b^2 = 0), anomaly tensor = N_f x one family, spurion covariance, one generation of
  `sm.toml` = `sm_one_family`. Unit tests: `tests/test_flavour.py`.
- Not yet flavour-aware (later stage D steps, see the design note): operator bases and the action of `b`, the loop
  back-end and class results, matching and the solver, the writer, the driver.

### Stage D writer (step 2c): `output` with flavour

The model writer handles several generations, flavour matrices and complex parameters (module docstring of
`output`, section *Flavour*); flavour is enumerated only here.

- Particles per flavour component: the generation is the last label, `_g` (1-based): `Q1_2` (SU(2) component 1,
  generation 2), `Q1_2~`, `U_3`, `src_Qbar2_1`; the reverse map records it as `{slot: component}` like a group slot.
  The broken-phase names and PDG codes of `assets/models/json/sm/sm.json` do not apply to the unbroken BMHV fields.
- Parameters: complex scalar `p`: externals `Re_p`, `Im_p`, internal `p`, `conj(p)` written `complexconjugate(p)`;
  matrix `y`: externals `Re_y_i_j`, `Im_y_i_j` (blocks `Y_U`, `IMY_U`, code `[i, j]`), internal `y_i_j`, couplings
  in `y_i_j` and `complexconjugate(y_i_j)`; reverse-map kinds `matrix_entry`, `matrix_entry_real`,
  `matrix_entry_imaginary`, `parameter_real`, `parameter_imaginary`; `ReverseMap.matrix_entry(ufo_name) -> (matrix,
  i, j)`. Top-level `flavour` block (v2 metadata): generations, multiplets, matrices with row/column multiplets,
  index convention, `field_renormalisation`, `mass_basis`.
- Vertex rules per tuple of flavour components; flavoured counterterm entries (words, traces, identity loops,
  Laurent coefficients, evanescent tag) through the same path.
- Mass basis (optional output restriction): `mass_basis(model, unitary="CKM") -> MassBasis(diagonal, mixed)` derived
  from the Yukawa terms (SM: `y_u`, `y_e` diagonal, `y_d = V diag` with `V` the CKM matrix on the doublet index,
  convention `ubar_L gamma V d'_L W^+`); `WriterOptions(mass_basis=...)` writes the standard parametrisation
  (`CKM_s12`, `CKM_s23`, `CKM_s13`, `CKM_delta`, internals `CKM_c..`, `CKM_phase`, `CKM_i_j`) and the eigenvalues
  `y_u_1, ...`, and drops vanishing couplings and vertices.
- Gates: `tests/test_output_flavour.py` (about 45 s): toy and three-family tree models load in HepKIT and every
  rule equals the package's rule at its components (random matrices, transposition detected); complex scalars;
  a synthetic flavoured counterterm store (values, orders, Laurent, round trip); mass basis (derivation, CKM
  unitarity at a rational point, restricted = general with the parametrisation substituted); one generation:
  the stage A tree and renormalised files are byte-identical (fresh process, stored store in `tests/data`).
- Sizes: three-family tree model 454 rules, 0.62 MB, HepKIT load 0.01 s (mass basis: 406 rules, 0.55 MB).

### Stage D bases (step 2a): `classes`, `bases`, `baction` with flavour

Flavour stays symbolic in the bases: every flavour-free candidate is multiplied by the admissible flavour
structures of its class (module docstring of `bases`, section *Flavour*); with one generation nothing changes
(names, bases, b-table and kernel analysis are those of stage A, `tests/data/stage_a_one_family_bases.json`).

- **classes**: `flavour_multiplets(model, fields) -> (starts, ends)`; `flavour_admissible(model, fields)` (classes
  without any spurion structure, e.g. a Majorana-type `f f`, are dropped); `structure_counts` and
  `LegClass.structures` count per flavour structure (identical flavoured legs raise `NotImplementedError`).
- **bases**: `FlavourStructures(model, order=1, fingerprinter=None)` with `by_degree(fields, grade) -> {degree:
  [Structure]}` (independent structures, weight `<= 2 order - grade`, at most `order` traces; `fields = ()`: traces
  only), `count`, `weight`, `grade`, `expression`, `attach(monomial, structure)`. `operator_basis(...,
  order=1)`, `counterterm_basis`, `breaking_basis` and `singular_basis` use it; `BasisElement.flavour` (the
  structure, `None` without flavour) and the name suffix `{structure}` (degree > 0), e.g.
  `Q57[Q Qbar]{[y_u y_u^dag]_(0,0)}`; `OperatorBasis.order`. The selection uses the tensor product (reduce with one
  reference structure, then multiply by all) with an exact fallback, and certifies completeness against
  `structure_counts x number of structures`. `flavour_factorised_matrix` / `flavour_factorised_values`: fingerprints
  with traces as numbers per sample (exactly `fp.matrix`, much faster); `OperatorBasis.matrix` is cached.
- **baction**: `b_closure` rows scale with the structures; `spurion_charges(model, order=1)` (global symmetries as
  polynomial charge matrices, e.g. `y_e y_e^dag` on the lepton doublet; `global_symmetries` is its order-0 part);
  `charge_deformation` accepts charge matrices (`Charges`); `yukawa_direction(model, action, name, structure,
  phase=False)` (`delta y = T` or `i T`, also for a complex scalar with `structure=None`); `invariant_directions`
  adds the Yukawa-matrix directions, the trace copies of the coupling directions and the spurion charges.
- **brst** (minimal fix): the sign of a source pair with `s X = 0` (a neutral field) is read off the gauge fermion
  (`BRST._source_sign`); before, the neutral `L` of the toy had the wrong sign and the gauged fermion number was not
  closed. No change for the Standard Model (all its fields with `s X = 0` are abelian ghosts).
- Gates: `tests/test_bases_flavour.py` (toy, about 1 min: complete bases 126 / 175, kernel 57 = hand count,
  spanned by the derived directions, spurion covariance, b b = 0) and `tests/test_bases_flavour_sm.py` (slow: three
  families |Q| = 571, |N| = 2892, rank 450, kernel 121 = hand count, 13 spurion charges, covariance; one family
  identical to stage A). Three families: Q 8 s, N 3.5 min, b-table 5 min on the loaded host.

### Stage D loops (step 2b): `graphs`, `diagrams`, `loops`, `class_results`, `loopdata` with flavour

Graphs stay multiplet level (the three-family graphs are the one-family graphs, 655 + 2218); a graph's flavour
dependence is a word in the flavour matrices read off its vertices, and only flavour-blind graphs are evaluated, so
the loop cost is that of one family (module docstrings of `graphs`, section *Flavour*, and `class_results`).

- **graphs**: `flavour_pieces(graph, model) -> [FlavourPiece(structure, identity_loops, graph)]`: the vertex values and
  propagator numerators split into flavour factor x rest (`flavour.split_flavour`), the flavour factors contracted
  along the lines into a `flavour.Structure` on the external flavour labels (chains from the `fbar`-like to the
  `f`-like legs in the order of the line, traces of closed fermion loops) and `N_f^identity_loops` (closed loops
  without matrices); `graph` is the flavour-blind record (rests, no flavour labels). One piece per graph at one loop;
  a graph without flavour slots is its own piece (`NO_FLAVOUR`, unchanged object).
- **class_results**: `FlavourContraction(fp, samples)`: `blind` (flavour-blind samples, no matrices; the samples
  themselves without flavour), `values(structure, loops)`, `apply(structure, loops, laurent)`; `ClassComputer.pieces(
  fields)`; `compute` evaluates the pieces on the blind samples and contracts them: `ClassResult.laurent`, `N0`,
  `N1` are the data on the samples (flavour vectors and matrices included), `ClassResult.by_structure() -> {Structure:
  Laurent}` the flavour-blind sums; `GraphResult` gains `structure`, `identity_loops`, `blind` (one per piece).
  Cache keys: blind graph and blind samples (no matrices; matrices fixed in `values` enter conservatively); with one
  generation they are the stage A keys (frozen in `tests/test_flavour_loops.py`; a one-family driver run on a copy of
  the stage A cache evaluates no graph and writes byte-identical files). `samples_digest` includes per-sample
  matrices if the samples carry any. `physical_samples` keeps the flavour data.
- **loopdata**: `ResolvedLoopData` resolves and caches per flavour piece (supports of the flavour-blind graphs: the
  scalar support of a piece of structure degree `k` has weight `n - k`), contracts on the request's samples (`values`,
  `parametric` unchanged for the matching); `pieces(fields)`, `structures(fields, fp, samples, resolved=True) ->
  {Structure: {exponents: Laurent}}`. `graphs(fields)` returns the records per graph and the prepared graphs and
  supports per piece (the same lists at one loop).
- **loops**: `embed_samples` keeps the flavour data; a per-sample flavour matrix reaching the back-end raises
  `ValueError`; matrices fixed in the fingerprinter's `values` are contracted like group tensors (the brute-force
  reference: every flavour component summed).
- **diagrams**, **hepkit_graphs**: unchanged (the enumeration does not depend on the generations; the generator
  route needs the writer's flavour components, not tested here).
- Gates: `tests/test_flavour_loops.py` (about 1 min by default; `--runslow`: every toy class and every Standard-Model
  sector): one generation (single pieces, stage A cache keys), enumeration = one family, flavour pieces = brute force
  (pole D = 6, `P N1` D = 4, random complex matrices), diagonal matrices = sum over families of the one-family graphs,
  spurion covariance, resolved data (values, parametric, by structure, supports).

### Stage D solve (step 3): `matching`, `st_solve`, `orders` with flavour

The algebraic end of the recipe for flavoured models: renormalisation constants as flavour tensors, the breaking and
the restoring counterterm with the flavour-covariant normalisation (module docstrings of `matching`, section
*Directions*, and `st_solve`; design note `SCRATCHPAD/automation/stageD/DESIGN.md` sec. 18).

- **matching**: `field_directions(model, action, order=1)`: per flavoured multiplet `f` one direction `O_f[M]` per
  hermitian matrix `M = (W + W^dag)/2` or `i (W - W^dag)/2` over the independent structures `W` from `f` to `f`
  (`bases.FlavourStructures`; `Z_f` hermitian, `flavour.FIELD_RENORMALISATION`), every other multiplet with its trace
  copies; `parameter_directions(model, action, order=1)`: scalar parameters with their trace copies, per flavour
  matrix and structure `T` the two real directions `T . dS_0/dy + h.c.` and `i T . dS_0/dy + h.c.`
  (`baction.yukawa_direction`), complex scalar parameters (one generation) `y dS_0/dy + h.c.`, `i y dS_0/dy + h.c.`.
  `Direction` gains `constant` (`"Z[Q]"`, `"d[y_u]"`), `structure`, `part` (`+1`, `-1`). Names: the stage A name plus
  `{W}` / `{i W}` for a structure of degree > 0 (unchanged with one generation).
- `SingularResult.matrices() -> {constant: {str(W): polynomial}}` (`constant_matrices(directions, constants)`): `delta
  Z_f` hermitian, `delta y = sum_W c_W W` complex, `delta p` with trace copies; keys `"1"` for the trivial structure,
  coefficients `(re, im)` where the imaginary part is non-zero. `beta_functions(singular)` (`2 l delta p`) and
  `anomalous_dimensions(singular)` (`-l delta Z`) in the same form.
- `OrderContext`: the bases of the order (`order=` passed to `counterterm_basis`, `breaking_basis`), `flavour`
  (`FlavourStructures`), `n_structures(leg_class)` (Lorentz/group structures x independent flavour structures: the row
  counts of every solve), `directions()` (cached), `complex_parameters` and `reconstruct(...)`: complex
  reconstruction (both embeddings of `i`) for a model with complex or matrix parameters, a coefficient real
  (`Fraction`) where its imaginary part vanishes; one generation with real parameters takes the stage A path.
- **parametric**: `parametric_rows` evaluates classes without flavour legs with `bases.flavour_factorised_values`
  (trace factors per sample; exactly `fp.functional`, unchanged without flavour).
- **st_solve**: the conditions are class predicates (every flavour structure of a class is removed); the projected
  conditions (N2, N3) keep the samples' flavour matrices. `ConditionReport.fixed`: the closed directions a condition
  removes after the ones before it, `RestoringResult.closed` (kernel of `b` on the basis): uniqueness as a rank
  statement `sum(fixed) + kernel == closed`.
- **orders**: unchanged (the store entries are symbolic in the matrices).
- Gates: `tests/test_solve_flavour.py` (toy, default, about 30 s: directions hermitian, b-closed, independent; constants
  as flavour tensors; `b X = 0`; restoring counterterm unique with the 57 closed directions removed as 45 / 3 / 3 / 6 by
  N1 / N2 / N3 / N4, every spurion charge removed by N4; spurion covariance of `deltaS`, `X_1`, `DeltaS`; the
  literature reference verified at one family against the report; the diagonal-reduction helper on `S_0`) and
  `tests/test_solve_flavour_sm.py` (slow, three families: literature beta functions of the gauge couplings, of `y_u,
  y_d, y_e`, `lambda`, `m2`; 121 closed directions removed as 76 / 12 / 20 / 13; covariance; `DeltaS` on diagonal
  matrices = sum over the families of the report's `DeltaS1`). The literature reference (`tests/literature_rge.py`)
  evaluates the general one-loop formulas of Luo, Wang and Xiao (hep-ph/0211440) on explicit Weyl and real-scalar
  components with the dictionary derived from the specification's Lagrangian (their Yukawa tensor is built from
  `conj(y)`).

### Stage D driver (step 4): `driver`, `__main__`, `flavour_checks`

The order loop for flavoured models (design note sec. 19; user guide section "Running the full Standard Model").

- **driver**: "Q and N complete" counts `OrderContext.n_structures`; constants, beta functions and anomalous
  dimensions as flavour tensors (`SingularResult.matrices()`, `matching.beta_functions`, `anomalous_dimensions`);
  `RunOptions.mass_basis` (`--mass-basis`: the mass-basis tree and renormalised models), `RunOptions.reference`
  (`--reference DIR`: a finished one-generation run of the same specification, `ReferenceRun`, read when the checks
  use it); a step `flavour_checks` after `store` for models with flavour matrices (`flavour_checks(...)`); a gauge
  anomaly tensor check for every model; `RunReport.summary()` and `<name>_summary.txt`; `RunOptionsError` for options
  that cannot apply (exit status 2, nothing computed). One generation: unchanged steps and byte-identical files.
- **flavour_checks**: `covariance` (spurion covariance, random `GL(N_f)` per flavoured multiplet) and
  `diagonal_reduction` (diagonal matrices against the one-generation result: classes with flavoured legs per family
  and zero between families; classes without flavoured legs as the full family sum, `bosonic="sum"`, or in their
  flavour-dependent part, `bosonic="flavour"`); `reference_mismatch`.
- Gates: `tests/test_flavour_checks.py` (default: covariance with a negative control, the reductions of `DeltaS^(1)`
  and `deltaS^(1)` on the golden three-family run against stage A, the reference validation, the driver's flavour
  checks of order 1) and `tests/test_driver_flavour.py` (default: report formatting, refused options; `--runslow`:
  the toy end to end; the three-family SM end to end or `HEPKIT_RENORM_SM3_RUN=<finished run>`: every run check, the
  literature beta functions, the golden constants and store, the restoring structures, the mass basis).
- Result of `python -m hepkit_renorm sm --mass-basis --reference <run_sm_one_family>`: 30 of 30 checks; the account
  of the three-family result in the report's notation is `SCRATCHPAD/automation/stageD/run_sm/RESULTS.md`.

### Stage D review (step 5): independent tests of the three-family result

- `tests/independent_flavour.py`: the flavour layer of the independent evaluator of the stage A reviews
  (`tests/independent_support.py`): flavour labels of dimension `N_f`, explicit matrices for `y(a, b)` and independent
  ones for `conj(y(a, b))`, an own parser of printed structures, own spurion rotations. It uses none of
  `flavour`, `flavour_checks` or the fingerprints.
- `tests/test_independent_flavour.py` (golden three-family data from `tests/data`, or `HEPKIT_RENORM_SM3_RUN`):
  constants and beta functions as `3 x 3` matrices against Luo-Xiao (hep-ph/0207271) and the one-family constants;
  `deltaS^(1)` and `DeltaS^(1)` on every class in explicit flavour components against rules derived from the
  literature and stage A's one-family rules (calibrated at `N_f = 1` on stage A's store); `--runslow`:
  `V_X + V_(b DeltaS) = 0`, covariance and a permutation of the generations, hermiticity, the `b_d` images, and the
  written models (general and mass basis with an exactly unitary CKM matrix, `HEPKIT_RENORM_SM3_RUN` with
  `--mass-basis`) against the store with an own UFO reader.
- `tests/test_independent_flavour_robustness.py` (`--runslow`): flipped flavour pieces of `X_1` (the blind
  directions of the consistency checks per flavour structure, and the diagonal reduction that catches them in the
  Standard Model), a relabelling of the matrices, an anomalous two-generation content, and an `SU(2) x U(1)` toy with
  a charged second scalar and four matrices end to end.
- Report: `SCRATCHPAD/automation/stageD/review_report.md`.
