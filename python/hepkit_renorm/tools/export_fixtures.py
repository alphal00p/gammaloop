"""Export language-neutral fixtures of the frozen Python oracle for the Rust crate ``feynkit-renorm``.

One command, run from a checkout whose package code equals the oracle commit::

    python python/hepkit_renorm/tools/export_fixtures.py --oracle 85a68ac6a

It writes ``crates/feynkit-renorm/tests/fixtures/`` and ``provenance.json`` there. Nothing in the files is typed in:
every number is computed by the package at export time, or is a copy of a file the package already commits
(``golden/``), with its sha256. The exported samples are explicit integers of ``GF(p)``, so a reader needs no random
generator: the Python samples are drawn with numpy, but only the drawn numbers are exported.

What is exported (``--only`` selects tasks; see ``TASKS``):

* ``specs``: the specifications (TOML) of the shipped models (verbatim) and of the anomalous test models (the one-family
  Standard Model without one fermion multiplet);
* ``fields``: the field table, gauge factors and parameters of every shipped model and of one anomalous test model;
* ``anomaly``: the anomaly tensor per fermion multiplet and per combination of gauge factors, and the sum over the
  multiplets, for the shipped models (the sum vanishes) and the anomalous test models (it does not);
* ``classes``: the leg classes of ghost number 0, 1, 2 with their structure counts (and split counts for 0 and 1);
* ``bases``: the basis elements of the one-family Standard Model (all-order ``B_0`` and ``B_1``, the counterterm basis
  ``Q`` and the breaking basis ``N``) and the counterterm basis of the flavoured toy, as canonical strings, with their
  values on exported explicit samples (``samples``); the oracle's stable names and digests are carried with them;
* ``functionals``: every Laurent coefficient of the frozen stores (``golden/``) evaluated on explicit samples, on every
  class it lives in (antighost and auxiliary legs included);
* ``evaluator``: functionals made to exercise the paths of an evaluator that no basis element reaches (traces, ``dsym``,
  ``gamma5``, conjugate parameters, powers of tensors, ``delta`` of Lorentz labels), and the functionals of ``orders``
  with their values;
* ``btable``: the table ``b Q = B N`` of the one-family basis as exact rationals, at unit couplings and at two random
  rational points of all parameters, and the images ``b Q`` themselves (canonical strings and values);
* ``golden``: verbatim copies of the committed golden data that later packages of the port use as oracles;
* ``orders``: synthetic inputs and expected outputs of the order-``l`` tests (matching per pole order, writer);
* ``runs``: results and checks of complete runs of the oracle. A run takes hours and is made beforehand, with
  ``--make-run MODEL=DIR`` (which writes ``oracle_run.json`` into ``DIR``: commit, package trees, environment and the
  sha256 of every file); ``--run MODEL=DIR`` refuses a directory whose manifest does not name the oracle commit, whose
  files are not those of the manifest, or whose results are not those of the oracle (:func:`check_run`).

The export is split into independent tasks (``TASKS``), run in parallel worker processes (``--jobs``); the result does
not depend on their number. ``--only`` runs some of them (a partial export writes no ``provenance.json``).

``samples`` format: per leg class (key: field names joined by one space) ``legs`` (field names in order),
``momenta[sample][leg][component]`` (contravariant, conserved), ``polarisations[leg]`` (``shape`` and flat ``data`` in
row-major order, first axis the sample) and ``parameters`` (per-sample flavour matrices, empty without flavour). All
numbers are elements of ``GF(p)`` as plain integers; the imaginary unit is the image ``i`` given in the same file.
Dimensions and samples per class: :data:`DIMENSIONS` (the three-family model: ``D = 4, 6`` only).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.metadata
import itertools
import json
import os
import subprocess
import sys
import tomllib
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
PACKAGE = HERE.parents[1]
REPO = HERE.parents[3]
FIXTURES = REPO / "crates" / "feynkit-renorm" / "tests" / "fixtures"
DATA = PACKAGE / "tests" / "data"
TESTS = PACKAGE / "tests"

sys.path.insert(0, str(PACKAGE))
sys.path.insert(0, str(TESTS))

MODELS = ("sm_one_family", "sm", "toy_flavour")
# Anomalous test models: the one-family Standard Model without one fermion multiplet (:func:`spec_without`).
REMOVED = ("Q", "U", "D", "L", "E")
# Samples per class in every dimension; the three-family model has the first two only (its D = 8, 10 samples would
# weigh twice the rest, and the flavour layer does not see the dimension).
DIMENSIONS = {4: 2, 6: 2, 8: 1, 10: 1}
DIMENSIONS_OF = {"sm": {4: 2, 6: 2}}
# The dimensions of the signatures (the name map) and of the reverse check.
SIGNATURE_DIMENSIONS = (4, 6)
SEED, SALT = 0, 4242
# Golden files of the package that the port uses as oracles; copied verbatim (binary), with the sha256 in provenance.
GOLDEN = (
    "st_engine_golden.json",
    "st_btable_unit.json",
    "report_classes.json",
    "enumeration_counts.json",
    "stage_a_one_family_bases.json",
    "all_order_manifest_sm_one_family.json",
    "class_results_golden.json",
    "loops_toolkit_golden.json",
    "final_counterterms.json",
    "sm_solve_golden.json",
    "tag_alpha_changes.json",
    "sm_unbroken_bmhv.json",
    "sm_unbroken_bmhv_rules_digest.json",
    "stage_a_one_family_outputs.json",
    "sm_one_family_store.json.gz",
    "sm_store.json.gz",
    "sm_one_family_order_data.json.gz",
    "sm_order_data.json.gz",
    "toy_flavour_order_data.json.gz",
)
NAME_KEYS = ("name", "digest", "class", "sterile", "form", "degree", "kind", "hermiticity", "flavour_legs")
GENERATED = ("sm_one_family_bmhv.json",)
STORES = ("sm_one_family_store.json.gz", "sm_store.json.gz")
ORDER_DATA = ("sm_one_family_order_data.json.gz", "sm_order_data.json.gz", "toy_flavour_order_data.json.gz")
MODEL_OF = {
    "sm_one_family_store.json.gz": "sm_one_family",
    "sm_store.json.gz": "sm",
    "sm_one_family_order_data.json.gz": "sm_one_family",
    "sm_order_data.json.gz": "sm",
    "toy_flavour_order_data.json.gz": "toy_flavour",
}


# ---------------------------------------------------------------------------------------------- provenance
def git(*args: str) -> str:
    return subprocess.run(("git", "-C", str(REPO), *args), check=True, capture_output=True, text=True).stdout.strip()


PACKAGE_PATHS = tuple(f"python/hepkit_renorm/{d}" for d in ("hepkit_renorm", "tests", "models"))
"""The paths that make the oracle: the package, its tests and data, its models."""


def check_oracle(ref: str) -> str:
    """The commit of ``ref``; refuses unless the package code, its tests and its models equal that commit (tracked
    and untracked files), so that what is exported is what the commit computes."""
    found = subprocess.run(
        ("git", "-C", str(REPO), "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"),
        capture_output=True,
        text=True,
    )
    if found.returncode:
        raise SystemExit(f"{ref} is not a commit of this repository: refusing to export")
    commit = found.stdout.strip()
    if git("diff", "--stat", commit, "--", *PACKAGE_PATHS):
        raise SystemExit(f"the package differs from the oracle {ref} = {commit}: refusing to export")
    stray = git("ls-files", "--others", "--exclude-standard", "--", *PACKAGE_PATHS)
    if stray:
        raise SystemExit(f"untracked files next to the oracle's: {stray.split()}: refusing to export")
    return commit


def package_trees(commit: str) -> dict[str, str]:
    """The git tree of every path of :data:`PACKAGE_PATHS` at a commit."""
    return {path: git("rev-parse", f"{commit}:{path}") for path in PACKAGE_PATHS}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def environment() -> dict[str, object]:
    """What computes: the versions, and the sha256 of the compiled Symbolica module(s) (a version number does not
    identify a wheel that was built from a checkout)."""
    modules = {}
    for file in importlib.metadata.files("symbolica") or []:
        if file.name.endswith((".so", ".pyd", ".dylib")):
            modules[str(file)] = sha256_file(Path(file.locate()))
    return {
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "symbolica": importlib.metadata.version("symbolica"),
        "symbolica_modules_sha256": dict(sorted(modules.items())),
    }


# ---------------------------------------------------------------------------------------------- runs of the oracle
RUN_MANIFEST = "oracle_run.json"


def run_manifest(model: str, directory: Path, commit: str, made_by: str, command: str) -> dict:
    """The manifest of a complete run of the oracle: what it was made from, and the sha256 of every file it wrote."""
    return {
        "model": model,
        "oracle_commit": commit,
        "package_trees": package_trees(commit),
        "made_by": made_by,
        "command": command,
        "environment": environment(),
        "files": {p.name: sha256_file(p) for p in sorted(directory.iterdir()) if p.name != RUN_MANIFEST},
    }


def make_run(model: str, directory: Path, oracle: str, processes: int) -> None:
    """A complete cold run of the oracle (``python -m hepkit_renorm``) into a new directory, with its manifest. The
    package must equal the oracle before and after the run."""
    commit = check_oracle(oracle)
    if directory.exists() and any(directory.iterdir()):
        raise SystemExit(f"{directory} is not empty: refusing to run into it")
    directory.mkdir(parents=True, exist_ok=True)
    options = [model, "--schema", "v2", "-j", str(processes), "-q", "--no-cache", "-o"]
    command = [sys.executable, "-m", "hepkit_renorm", *options, str(directory.resolve())]
    run = subprocess.run(command, cwd=PACKAGE, env={**os.environ, "PYTHONPATH": str(PACKAGE)})
    if run.returncode:
        raise SystemExit(f"the run of {model} failed with status {run.returncode}: no manifest written")
    if check_oracle(oracle) != commit:
        raise SystemExit(f"{oracle} moved during the run: no manifest written")
    text = " ".join(["python", "-m", "hepkit_renorm", *options, "<directory>"])
    manifest = run_manifest(model, directory, commit, "export_fixtures.py --make-run", text)
    (directory / RUN_MANIFEST).write_text(json.dumps(manifest, indent=1) + "\n")
    print(f"{directory / RUN_MANIFEST}: {len(manifest['files'])} files at {commit}", flush=True)


def check_run(ctx: Context, model: str, directory: Path, commit: str) -> dict:
    """The manifest of a run; refuses unless the run is one of the oracle:

    * the manifest names the oracle commit, its package trees and the Symbolica module of this export;
    * the files are exactly those of the manifest;
    * the run is complete: status ``done`` and every check passed;
    * the renormalised model is, byte for byte, the model committed at the oracle commit; every Laurent coefficient of
      the store and every functional of the order data equals the one of the frozen files (as a value: the certified
      zero test of the difference). At least one of the three must exist for the model."""
    from hepkit_renorm.functional import LocalFunctional
    from symbolica import Expression

    def refuse(why: str) -> None:
        raise SystemExit(f"{directory}: {why}: refusing to export this run")

    path = directory / RUN_MANIFEST
    if not path.is_file():
        refuse(f"no {RUN_MANIFEST}, so nothing says which commit made it (make runs with --make-run)")
    manifest = json.loads(path.read_text())
    for key, want in (("model", model), ("oracle_commit", commit), ("package_trees", package_trees(commit))):
        if manifest.get(key) != want:
            refuse(f"{key} is {manifest.get(key)!r}, the oracle's is {want!r}")
    modules = "symbolica_modules_sha256"
    if manifest["environment"][modules] != environment()[modules]:
        refuse("made with another Symbolica module than this export")
    files = {p.name: sha256_file(p) for p in sorted(directory.iterdir()) if p.name != RUN_MANIFEST}
    if files != manifest["files"]:
        refuse("the files are not those of the manifest")
    report = json.loads((directory / "run_report.json").read_text())
    if (report["model"], report["status"], report["all_checks_passed"]) != (model, "done", True):
        refuse(f"not a complete run of {model} with every check passed")
    compared = 0
    generated = f"{commit}:python/hepkit_renorm/models/generated/{model}_bmhv.json"
    committed = subprocess.run(("git", "-C", str(REPO), "show", generated), capture_output=True)
    if committed.returncode == 0:
        compared += 1
        if (directory / f"{model}_renormalised.json").read_bytes() != committed.stdout:
            refuse("the renormalised model is not the one committed at the oracle commit")

    def same(where: str, found: str, want: str) -> None:
        functionals = [LocalFunctional(ctx.model(model).fields, Expression.parse(x)) for x in (found, want)]
        if found != want and not equal_functionals(ctx.model(model), *functionals):
            refuse(f"{where} is not the one of the frozen data")

    def document(text: str) -> list[tuple[str, str]]:
        """The expressions of a store or of order data, with where they stand."""
        data = json.loads(text)
        if "entries" in data:
            return [(f"{e['name']} {key}", x) for e in data["entries"] for key, x in e["laurent"].items()]
        return [(f"order {n} {key}", o[key]) for n, o in enumerate(data["orders"]) for key in ("C", "X")]

    for files_, written in ((STORES, "store"), (ORDER_DATA, "order_data")):
        for file in (f for f in files_ if MODEL_OF[f] == model):
            compared += 1
            want = document(gzip.decompress((DATA / file).read_bytes()).decode())
            found = document((directory / f"{model}_{written}.json").read_text())
            if [n for n, _ in found] != [n for n, _ in want]:
                refuse(f"the {written} does not have the entries of {file}")
            for (where, x), (_, y) in zip(found, want):
                same(f"{written} {where}", x, y)
    if not compared:
        refuse("the oracle has no frozen data to compare with")
    return manifest


def equal_functionals(model, a, b) -> bool:
    """Equality of two functionals as values (canonical difference, then the package's certified zero test, at two
    values of ``pi``, for which the fingerprints have none)."""
    from hepkit_renorm.fingerprint import is_zero
    from hepkit_renorm.functional import LocalFunctional

    difference = LocalFunctional.integrate(a - b)
    return difference.is_zero() or all(is_zero(model, without_pi(difference, pi)) for pi in (PI_VALUE, PI_VALUE + 4))


class Writer:
    """Writes the fixtures and collects one provenance record per file. Bytes depend on the content only."""

    def __init__(self, out: Path) -> None:
        self.out = out
        self.files: dict[str, dict] = {}

    def _put(self, name: str, raw: bytes, content: bytes, what: str, source: dict) -> None:
        path = self.out / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        self.files[name] = {
            "sha256": hashlib.sha256(raw).hexdigest(),
            "content_sha256": hashlib.sha256(content).hexdigest(),
            "bytes": len(raw),
            "what": what,
            **source,
        }

    def json(self, name: str, document: object, what: str, section: str, origin: str = "computed") -> None:
        content = (json.dumps(document, ensure_ascii=True, separators=(",", ":"), sort_keys=False) + "\n").encode()
        raw = gzip.compress(content, compresslevel=9, mtime=0) if name.endswith(".gz") else content
        self._put(name, raw, content, what, {"section": section, "origin": origin})
        print(f"  {name}: {len(raw)} bytes", flush=True)

    def text(self, name: str, text: str, what: str, section: str) -> None:
        content = text.encode()
        self._put(name, content, content, what, {"section": section, "origin": "computed"})

    def copy(self, name: str, path: Path, what: str, section: str = "golden") -> None:
        raw = path.read_bytes()
        content = gzip.decompress(raw) if name.endswith(".gz") else raw
        origin = str(path.relative_to(REPO))
        self._put(name, raw, content, what, {"section": section, "origin": f"verbatim copy of {origin}"})


# ---------------------------------------------------------------------------------------------- fields and classes
def plain(x: object) -> object:
    """JSON form of the values that occur in field tables (fractions as ``"n/d"`` strings)."""
    if isinstance(x, Fraction):
        return str(x)
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return x


def fields_document(model) -> dict:
    from hepkit_renorm.exact import default_field
    from hepkit_renorm.groups import casimir_value, dynkin_index
    from hepkit_renorm.spec import parameter_dimensions

    field = default_field()
    fields = [
        {
            "name": fi.name,
            "kind": fi.kind,
            "odd": fi.odd,
            "ghost_number": fi.ghost_number,
            "dimension": plain(Fraction(fi.dimension)),
            "slots": [
                {
                    "space": s.space.kind,
                    "space_factor": s.space.factor,
                    "space_dim": s.space.dim,
                    "factor": s.factor,
                    "rep": s.rep,
                }
                for s in fi.slots
            ],
            "charges": plain(dict(fi.charges)),
            "conjugate": fi.conjugate,
            "conj_sign": fi.conj_sign,
            "factor": fi.factor,
            "multiplet": fi.multiplet,
            "chirality": fi.chirality,
            "source_of": fi.source_of,
            "source": fi.source,
        }
        for fi in (model.fields[n] for n in model.fields)
    ]
    factors = {}
    for name, f in model.factors.items():
        reps = ["F", "A"] if not f.abelian else []
        factors[name] = {
            "group": f.group,
            "coupling": f.coupling,
            "abelian": f.abelian,
            "n": f.n,
            "dim_adjoint": f.dim_adjoint,
            "dynkin_index": {r: plain(dynkin_index(f, r, field)) for r in reps},
            "casimir": {r: plain(casimir_value(f, r, field)) for r in reps},
        }
    return {
        "model": model.name,
        "generations": model.generations,
        "fields": fields,
        "factors": factors,
        "parameters": {n: {"real": p.real, "flavour": p.flavour} for n, p in model.parameters.items()},
        "parameter_dimensions": plain(parameter_dimensions(model)),
        "flavour_matrices": {n: {"row": m.row, "column": m.column} for n, m in model.flavour_matrices.items()},
        "fermions": {
            n: {"chirality": m.chirality, "reps": plain(dict(m.reps)), "flavoured": m.flavoured}
            for n, m in model.fermions.items()
        },
        "scalars": {
            n: {"complex": m.complex, "reps": plain(dict(m.reps)), "flavoured": m.flavoured}
            for n, m in model.scalars.items()
        },
        "anomaly_tensor": [int(x) for x in np.asarray(model.anomaly_tensor(field)).ravel()],
        "anomaly_shape": list(np.asarray(model.anomaly_tensor(field)).shape),
        "prime": field.p,
    }


def classes_document(model) -> dict:
    from math import floor

    from hepkit_renorm.bases import FlavourStructures
    from hepkit_renorm.classes import allowed_dimensions, leg_classes, split_structure_counts

    flavour = FlavourStructures(model, 1)
    out = {}
    for g in (0, 1, 2):
        rows = []
        for c in leg_classes(model, g):
            row = {
                "fields": list(c.fields),
                "dimension": plain(c.dimension),
                "bound": plain(c.bound),
                "structures": list(c.structures),
                "flavour_multiplicity": flavour.count(c.fields, 2 - len(c.fields)),
                "signature": c.signature,
                "sector": c.sector,
            }
            # the character counter of the split needs the one-generation form: not exported with flavour
            if g < 2 and model.generations == 1:
                degree = floor(c.bound - c.dimension)
                row["split"] = [list(x) for x in split_structure_counts(model, c.fields, degree)]
            rows.append(row)
        out[str(g)] = rows
    return {
        "model": model.name,
        "classes": out,
        "flavour_multiplicity": "number of flavour structures of the class at loop order 1 (1 without flavour)",
        "totals": {
            g: {
                "classes": len(r),
                "structures": sum(sum(x["structures"]) for x in r),
                "structures_with_flavour": sum(sum(x["structures"]) * x["flavour_multiplicity"] for x in r),
            }
            for g, r in out.items()
        },
        "allowed_dimensions": {str(g): sorted(plain(d) for d in allowed_dimensions(model, g)) for g in (0, 1)},
    }


# ---------------------------------------------------------------------------------------------- specifications, anomaly
def spec_path(name: str) -> Path:
    return PACKAGE / "hepkit_renorm" / "models" / f"{name}.toml"


def spec_without(multiplet: str) -> str:
    """The one-family specification without one fermion multiplet, its Yukawa terms and their parameters: lines of the
    shipped file are dropped (comments too), only the name changes. Checked against the parsed shipped file."""
    text = spec_path("sm_one_family").read_text()
    document = tomllib.loads(text)
    dropped = [y["coupling"] for y in document["yukawa"] if multiplet in (y["fermion_bar"], y["fermion"])]
    paragraphs = []
    for paragraph in text.split("\n\n"):
        lines = [x for x in paragraph.splitlines() if x and not x.startswith("#")]
        if lines and lines[0] == "[[yukawa]]" and any(f'coupling = "{c}"' in lines for c in dropped):
            continue
        kept = [x for x in lines if x.split("=")[0].strip() not in (multiplet, *dropped)]
        if kept:
            paragraphs.append("\n".join(kept))
    out = "\n\n".join(paragraphs) + "\n"
    out = out.replace('name = "sm_one_family"', f'name = "sm_one_family_without_{multiplet}"')
    want = {**document, "name": f"sm_one_family_without_{multiplet}"}
    want["fermions"] = {k: v for k, v in document["fermions"].items() if k != multiplet}
    want["parameters"] = {k: v for k, v in document["parameters"].items() if k not in dropped}
    want["yukawa"] = [y for y in document["yukawa"] if y["coupling"] not in dropped]
    if tomllib.loads(out) != want:
        raise SystemExit(f"the specification without {multiplet} is not the shipped one without its lines")
    return f"# The one-family Standard Model without {multiplet}: an anomalous model, for tests only.\n{out}"


def spec_complex() -> str:
    """The one-family specification with complex Yukawa couplings (scalars with conjugates)."""
    text = spec_path("sm_one_family").read_text()
    out = text.replace('name = "sm_one_family"', 'name = "sm_one_family_complex"')
    out = out.replace("{ flavour = true }", "{ flavour = true, real = false }")
    before, after = (tomllib.loads(x)["parameters"] for x in (text, out))
    changed = [n for n in before if before[n] != after[n]]
    if changed != ["y_u", "y_d", "y_e"] or any(after[n].get("real") is not False for n in changed):
        raise SystemExit("the specification with complex Yukawa couplings is not the shipped one with them complex")
    return out


def export_specs(w: Writer, ctx) -> None:
    for name in MODELS:
        w.copy(f"specs/{name}.toml", spec_path(name), f"specification of {name}", "specs")
    for multiplet in REMOVED:
        name = f"sm_one_family_without_{multiplet}"
        w.text(f"specs/{name}.toml", spec_without(multiplet), f"specification of {name} (anomalous)", "specs")
    what = "specification of the one-family model with complex Yukawa couplings (the model of evaluator/paths)"
    w.text("specs/sm_one_family_complex.toml", spec_complex(), what, "specs")


def anomaly_document(model) -> dict:
    """The anomaly tensor of a model, per fermion multiplet and summed, with its coefficients per combination of gauge
    factors. The tensors are those of the package (:meth:`Model.anomaly_tensor`, of the model with one multiplet only);
    the coefficients are read off them and every entry of every block is checked against its coefficient, over two
    primes."""
    import copy

    from hepkit_renorm.exact import default_field, second_field
    from hepkit_renorm.groups import su_d_tensor

    factors = list(model.factors.values())
    offsets, size = {}, 0
    for f in factors:
        offsets[f.name] = size
        size += f.dim_adjoint

    def alone(name: str):
        one = copy.copy(model)
        one.fermions = {name: model.fermions[name]}
        return one

    def invariant(combination, field) -> np.ndarray | None:
        """The invariant tensor of a combination of factors (``None``: there is none), axes in its order."""
        shape = tuple(f.dim_adjoint for f in combination)
        charged = [f for f in combination if not f.abelian]
        if not charged:
            return np.ones(shape, dtype=object)
        if len(charged) == 2 and charged[0].name == charged[1].name:
            return np.eye(charged[0].dim_adjoint, dtype=object).reshape(shape)
        if len(charged) == 3 and len({f.name for f in charged}) == 1:
            return np.asarray(su_d_tensor(charged[0].n, field), dtype=object)
        return None

    def coefficients(tensor: np.ndarray, field) -> dict[str, str]:
        out = {}
        p = field.p
        for combination in itertools.combinations_with_replacement(factors, 3):
            blocks = [
                tensor[tuple(slice(offsets[f.name], offsets[f.name] + f.dim_adjoint) for f in order)].transpose(
                    tuple(int(x) for x in np.argsort(position))
                )
                for position, order in (
                    (pos, [combination[k] for k in pos]) for pos in itertools.permutations(range(3))
                )
            ]
            basis = invariant(combination, field)
            value = Fraction(0)
            if basis is not None and np.any(basis % p):
                at = tuple(int(x[0]) for x in np.nonzero(basis % p))
                value = field.reconstruct(int(blocks[0][at]) * field.inv(int(basis[at])) % p)
            want = (0 if basis is None else basis) * field(value) % p
            for block in blocks:  # D is totally symmetric: every order of the factors gives the same block
                if np.any((block - want) % p):
                    raise SystemExit(f"{model.name}: the block {[f.name for f in combination]} is not invariant")
            out[" ".join(f.name for f in combination)] = str(value)
        return out

    def record(tensors: list[np.ndarray], fields) -> dict:
        found = [coefficients(t, f) for t, f in zip(tensors, fields)]
        if found[0] != found[1]:
            raise SystemExit(f"{model.name}: the coefficients differ over two primes")
        entries = [[*(int(x) for x in at), int(tensors[0][tuple(at)])] for at in np.argwhere(tensors[0] % fields[0].p)]
        return {"coefficients": found[0], "tensor": entries}

    fields = (default_field(), second_field())
    multiplets = {}
    total = [f.zeros((size,) * 3) for f in fields]
    for name, fermion in model.fermions.items():
        tensors = [np.asarray(alone(name).anomaly_tensor(f), dtype=object) % f.p for f in fields]
        total = [(t + x) % f.p for t, x, f in zip(total, tensors, fields)]
        multiplets[name] = {
            "chirality": fermion.chirality,
            "copies": model.generations if fermion.flavoured else 1,
            "reps": plain(dict(model._full_reps(name))),
            **record(tensors, fields),
        }
    for t, f in zip(total, fields):
        if np.any((t - np.asarray(model.anomaly_tensor(f), dtype=object)) % f.p):
            raise SystemExit(f"{model.name}: the multiplets do not add up to the anomaly tensor")
    return {
        "model": model.name,
        "generations": model.generations,
        "prime": fields[0].p,
        "i": fields[0].i,
        "definition": "D^{abc} = sum over the left-handed multiplets of Tr(T^a {T^b, T^c}) - the same over the "
        "right-handed ones, at unit couplings, summed over generations; a, b, c run over the factors in the order of "
        "'adjoint'. Per multiplet the sign of the chirality and the number of copies are included.",
        "coefficients": "D restricted to a combination of factors is the coefficient times the invariant tensor of the "
        "combination: d^{abc} = 2 Tr(T^a {T^b, T^c}) (fundamental; identically zero for SU(2)) for one non-abelian "
        "factor three times, delta^{ab} for a non-abelian factor twice and an abelian one, 1 for abelian factors only; "
        "the other combinations have no invariant tensor, their blocks are zero.",
        "tensor": "non-zero entries [a, b, c, value], value in GF(prime) (the images of i and of the square roots are "
        "those of the samples)",
        "adjoint": [
            {"factor": f.name, "group": f.group, "offset": offsets[f.name], "dimension": f.dim_adjoint} for f in factors
        ],
        "size": size,
        "multiplets": multiplets,
        "sum": record(total, fields),
        "vanishes": not any(np.any(t % f.p) for t, f in zip(total, fields)),
    }


def export_anomaly(w: Writer, ctx) -> None:
    for name in (*MODELS, *(f"sm_one_family_without_{m}" for m in REMOVED)):
        doc = {"spec": f"specs/{name}.toml", **anomaly_document(ctx.model(name))}
        if doc["vanishes"] != (name in MODELS):
            raise SystemExit(f"{name}: the anomaly tensor {'vanishes' if doc['vanishes'] else 'does not vanish'}")
        w.json(f"anomaly/{name}.json", doc, f"anomaly tensor of {name} per multiplet, and the sum", "anomaly")


# ---------------------------------------------------------------------------------------------- samples and values
def array(a: np.ndarray) -> dict:
    a = np.asarray(a)
    return {"shape": list(a.shape), "data": [int(x) for x in a.ravel()]}


PI_VALUE = 13
"""The number that stands for ``pi`` in the values (the loop factors of the stores contain it; the fingerprint engine
has no value for it). A value of a functional that contains ``pi`` is exact at ``pi = PI_VALUE``."""


def without_pi(f, value: int = PI_VALUE):
    """The functional with ``pi`` replaced by a number (the functional itself when it has none)."""
    from symbolica import Expression

    if Expression.PI not in f.expr.get_all_symbols():
        return f
    return f.map_coefficients(lambda c: c.replace(Expression.PI, Expression.num(value)))


class Evaluation:
    """Explicit samples of the leg classes of one model, and the values of functionals on them."""

    def __init__(self, model, dimensions=None) -> None:
        from hepkit_renorm.fingerprint import Fingerprinter

        self.model = model
        self.dimensions = dict(dimensions or DIMENSIONS_OF.get(model.name, DIMENSIONS))
        self.fps = {D: Fingerprinter(model, dimension=D, seed=SEED) for D in self.dimensions}
        self.used: dict[int, dict[tuple[str, ...], object]] = {D: {} for D in self.dimensions}

    def samples(self, D: int, cls: tuple[str, ...]):
        if cls not in self.used[D]:
            self.used[D][cls] = self.fps[D].samples(cls, self.dimensions[D], salt=SALT)
        return self.used[D][cls]

    def values(self, functional, classes, dimensions=None) -> dict[str, dict[str, list[int]]]:
        out = {}
        functional = without_pi(functional)
        for cls in classes:
            key = " ".join(cls)
            out[key] = {
                str(D): [int(x) for x in fp.functional(functional, self.samples(D, tuple(cls)))]
                for D, fp in self.fps.items()
                if dimensions is None or D in dimensions
            }
        return out

    def document(self) -> dict:
        from hepkit_renorm import tensors as tn
        from hepkit_renorm.groups import su_d_tensor, su_generators, su_structure_constants

        fields = self.model.fields
        order = fields.order
        out = {}
        for D, fp in self.fps.items():
            scalars = {}
            for key, v in fp.values.items():
                if isinstance(v, np.ndarray):
                    raise SystemExit(f"fixed flavour matrix {key} in the parameter values: not supported")
                scalars[key] = int(v)
            scalars["symbolica::𝜋"] = PI_VALUE
            classes = {}
            for cls in sorted(self.used[D], key=lambda c: (len(c), [order(x) for x in c])):
                s = self.samples(D, cls)
                classes[" ".join(cls)] = {
                    "legs": list(cls),
                    "labels": [[x.to_canonical_string() for x in leg.labels] for leg in s.legs],
                    "momenta": array(np.stack([s.momenta[leg.momentum] for leg in s.legs], axis=1)),
                    "polarisations": [array(p) for p in s.polarisations],
                    "parameters": {k: array(v) for k, v in s.parameters.items()},
                }
            groups = {}
            for name, fac in self.model.factors.items():
                if not fac.abelian:
                    groups[name] = {
                        "n": fac.n,
                        "dim_adjoint": fac.dim_adjoint,
                        "generators": array(su_generators(fac.n, fp.field).astype(np.int64)),
                        "structure_constants": array(su_structure_constants(fac.n, fp.field).astype(np.int64)),
                        "d_tensor": array(su_d_tensor(fac.n, fp.field).astype(np.int64)),
                    }
            out[str(D)] = {
                "dimension": D,
                "prime": fp.field.p,
                "i": fp.field.i,
                "scalars": scalars,
                "groups": groups,
                "classes": classes,
            }
        return {
            "model": self.model.name,
            "generations": self.model.generations,
            "seed": SEED,
            "salt": SALT,
            "samples_per_class": {str(D): n for D, n in self.dimensions.items()},
            "slots": {
                n: [s.space.kind + (f":{s.space.factor}" if s.space.factor else "") for s in fields[n].slots]
                for n in fields
            },
            "odd": {n: bool(fields[n].odd) for n in fields},
            "conventions": "eps^{0123} = +1, metric diag(+,-,...), contravariant components; " + tn.NS,
            "dimensions": out,
        }


def functional_text(f) -> str:
    return f.expr.to_canonical_string()


def external(model, f) -> list[tuple[str, ...]]:
    from hepkit_renorm.bases import external_classes

    return external_classes(model, f)


# ---------------------------------------------------------------------------------------------- sections
def export_fields(w: Writer, ctx) -> None:
    for name in (*MODELS, "sm_one_family_without_E"):
        w.json(f"fields/{name}.json", fields_document(ctx.model(name)), f"field table of {name}", "fields")


def export_classes(w: Writer, ctx) -> None:
    for name in MODELS:
        doc = classes_document(ctx.model(name))
        print("   ", name, doc["totals"], flush=True)
        w.json(f"classes/{name}.json.gz", doc, f"leg classes of {name} with structure counts", "classes")


def signature(values: dict[str, dict[str, list[int]]]) -> str:
    """The language-neutral signature of a functional: the sha256 of its exact values on the exported samples in the
    dimensions :data:`SIGNATURE_DIMENSIONS`, on the classes without antighost and auxiliary legs, one line
    ``class|D|sample|value`` per value, classes sorted as strings, dimensions and samples ascending. Two
    elements of one basis are the same iff their signatures agree (checked: distinct elements of one class and form
    have distinct signatures), so a reader in any language can find an element's oracle name without any random
    generator (py_inventory Q4)."""
    lines = []
    for cls in sorted(values):
        for D in map(str, SIGNATURE_DIMENSIONS):
            lines += [f"{cls}|{D}|{k}|{v}\n" for k, v in enumerate(values[cls][D])]
    return hashlib.sha256("".join(lines).encode()).hexdigest()


def element_record(ev: Evaluation, model, e, extra: dict) -> dict:
    """``values``: on the classes that the package's fingerprints compare; ``antighost_values``: on the classes with
    antighost or auxiliary legs (they follow from the shifted gauge sources)."""
    compared = external(model, e.functional)
    return {
        **extra,
        "classes": [list(c) for c in e.classes],
        "density": functional_text(e.functional),
        "values": ev.values(e.functional, compared),
        "antighost_values": ev.values(e.functional, [c for c in e.functional.leg_classes() if c not in compared]),
    }


def export_all_order(w: Writer, ctx, ghost_number: int) -> None:
    from hepkit_renorm.bases import all_order_basis

    model = ctx.model("sm_one_family")
    ev = ctx.evaluation("sm_one_family")
    basis = all_order_basis(model, ghost_number)
    manifest = basis.manifest()
    records = []
    for e, r in zip(basis.elements, manifest["elements"]):
        assert e.name == r["name"]
        records.append(element_record(ev, model, e, {k: v for k, v in r.items() if k != "density"}))
    w.json(
        f"bases/sm_one_family_all_order_g{ghost_number}.json.gz",
        {
            "model": model.name,
            "ghost_number": ghost_number,
            "manifest_hash": manifest["hash"],
            "dimensions": list(basis.dimensions),
            "elements": records,
        },
        f"all-order basis B_{ghost_number} of sm_one_family: stable names, digests, canonical strings, values",
        "bases",
    )
    names = [{**{k: r[k] for k in NAME_KEYS}, "signature": signature(r["values"])} for r in records]
    if len({n["signature"] for n in names}) != len(names):
        groups: dict[str, list[str]] = {}
        for n in names:
            groups.setdefault(n["signature"], []).append(n["name"])
        raise SystemExit(f"equal signatures: {[g for g in groups.values() if len(g) > 1]}")
    w.json(
        f"names/sm_one_family_g{ghost_number}.json",
        {"model": model.name, "ghost_number": ghost_number, "manifest_hash": manifest["hash"], "names": names},
        f"name map of B_{ghost_number} of sm_one_family: stable name -> signature (exact fingerprint on the exported "
        "samples), with the class, form, degree and digest that the name is built from",
        "names",
    )


def export_operator_basis(w: Writer, ctx, model_name: str, label: str) -> None:
    from hepkit_renorm.bases import breaking_basis, counterterm_basis

    model = ctx.model(model_name)
    ev = ctx.evaluation(model_name)
    basis = {"counterterm_Q": counterterm_basis, "breaking_N": breaking_basis}[label](model)
    records = [
        element_record(
            ev,
            model,
            e,
            {"name": e.name, "class": list(e.leg_class), "degree": e.degree, "kind": e.kind, "origin": e.origin},
        )
        for e in basis.elements
    ]
    w.json(
        f"bases/{model_name}_{label}.json.gz",
        {"model": model.name, "ghost_number": basis.ghost_number, "elements": records},
        f"{label} basis of {model_name}: names, canonical strings, values",
        "bases",
    )


def export_functionals(w: Writer, ctx, file: str) -> None:
    """Every Laurent coefficient of a frozen store, on every class it lives in (antighost and auxiliary legs included;
    gauge sources enter as they are written)."""
    name = MODEL_OF[file]
    ev = ctx.evaluation(name)
    store = ctx.store(file)
    records = []
    for entry in store._entries.values():
        for key, f in entry.laurent.items():
            records.append(
                {
                    "entry": entry.name,
                    "key": [int(x) for x in key],
                    "classes": [list(c) for c in f.leg_classes()],
                    "values": ev.values(f, f.leg_classes()),
                }
            )
    w.json(
        f"functionals/{file.removesuffix('.json.gz')}.json.gz",
        {"store": f"golden/{file}", "model": name, "coefficients": records},
        f"values of every Laurent coefficient of {file} on every class",
        "functionals",
    )


def functional_strings(document: object, pointer: str = "") -> list[tuple[str, str]]:
    """Every functional of a JSON document (a canonical string with field occurrences) with its JSON pointer."""
    if isinstance(document, str):
        return [(pointer, document)] if "hepkit_renorm::{}::occ(" in document else []
    items = (
        document.items() if isinstance(document, dict) else enumerate(document) if isinstance(document, list) else ()
    )
    out = []
    for key, value in items:
        step = str(key).replace("~", "~0").replace("/", "~1")
        out += functional_strings(value, f"{pointer}/{step}")
    return out


def export_string_values(w: Writer, ctx, name: str, model_of) -> None:
    """The values of every functional of the exported document ``orders/<name>.json.gz``; ``model_of(pointer)`` is the
    model of a functional."""
    from hepkit_renorm.functional import LocalFunctional
    from symbolica import Expression

    document = json.loads(gzip.decompress((w.out / f"orders/{name}.json.gz").read_bytes()))
    records = []
    for pointer, text in functional_strings(document):
        model = ctx.model(model_of(pointer))
        f = LocalFunctional(model.fields, Expression.parse(text), _canonical=True)
        values = ctx.evaluation(model.name).values(f, f.leg_classes())
        records.append({"pointer": pointer, "model": model.name, "values": values})
    w.json(
        f"evaluator/{name}.json.gz",
        {"document": f"orders/{name}.json.gz", "functionals": records},
        f"values of every functional of orders/{name}.json.gz on every class it lives in",
        "evaluator",
    )


def export_evaluator(w: Writer, ctx) -> None:
    """Functionals that exercise the paths of an evaluator which no other exported functional reaches, on the one-family
    Standard Model with complex Yukawa couplings. Where the algebra gives the value in another way, the second
    functional (``equals``) is exported beside it: the two have the same values by an identity, not by the code."""
    from hepkit_renorm import tensors as tn
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.functional import Density, LocalFunctional, Occurrence

    model = ctx.model("sm_one_family_complex")
    ev = ctx.evaluation(model.name)
    lor, spin = tn.LORENTZ.label, tn.SPINOR.label
    adj = model.factors["G"].adjoint_space().label
    fund = model.factors["G"].rep_space("F").label

    def B(k: int) -> Occurrence:
        return Occurrence("B", (lor(k),))

    def G(a: int, k: int, *derivatives: int) -> Occurrence:
        return Occurrence("G", (lor(k), adj(a)), tuple(lor(x) for x in derivatives))

    def functional(*terms) -> LocalFunctional:
        total = Density(model.fields)
        for coefficient, *occurrences in terms:
            total = total + Density.monomial(model.fields, coefficient, *occurrences)
        return LocalFunctional.integrate(total)

    gamma, gamma5, T = tn.gamma, tn.gamma5, tn.T
    two, three = (G(1, 1), G(1, 2)), (G(1, 1), G(2, 2), G(3, 2, 1))
    fermions = (Occurrence("Ebar", (spin(1),)), Occurrence("E", (spin(2),)))
    trace = gamma(lor(1), spin(1), spin(2)) * gamma(lor(2), spin(2), spin(1))
    chain = [gamma(lor(k), spin(k), spin(k + 1)) for k in (1, 2, 3, 4)]
    chiral = chain[0] * chain[1] * chain[2] * chain[3] * gamma5(spin(5), spin(1))
    axial = (B(1), G(1, 2), G(1, 4, 3))
    epsilon = tn.eps(lor(1), lor(2), lor(3), lor(4))
    d_abc = tn.dsym(adj(1), adj(2), adj(3))
    traces = [
        2 * T(adj(1), fund(1), fund(2)) * T(adj(a), fund(2), fund(3)) * T(adj(b), fund(3), fund(1))
        for a, b in ((2, 3), (3, 2))
    ]
    f2, eps2, gbar2 = (
        tn.f(adj(1), adj(2), adj(3)) ** 2,
        epsilon**2,
        tn.gbar(lor(1), lor(2)) ** 2,
    )
    y = model.param("y_u")
    higgs = (Occurrence("Hdag", (model.factors["W"].rep_space("F").label(1),)),) + (
        Occurrence("H", (model.factors["W"].rep_space("F").label(1),)),
    )
    square = (B(5), B(5))
    cases = [
        (
            "trace",
            "closed spinor cycle",
            functional((trace, *two)),
            "4 g",
            functional((4 * tn.g(lor(1), lor(2)), *two)),
        ),
        (
            "trace_gamma5",
            "closed spinor cycle with gamma5",
            functional((chiral, *axial)),
            "-4 i eps",
            functional((-4 * tn.I * epsilon, *axial)),
        ),
        (
            "dsym",
            "the symmetric tensor d^{abc}",
            functional((d_abc, *three)),
            "2 Tr(T^a {T^b, T^c})",
            functional(*((t, *three) for t in traces)),
        ),
        (
            "gamma5",
            "gamma5 in an open chain",
            functional((gamma5(spin(1), spin(2)), *fermions)),
            "PR - PL",
            functional((tn.PR(spin(1), spin(2)), *fermions), (-tn.PL(spin(1), spin(2)), *fermions)),
        ),
        ("conjugate_scalar", "the conjugate of a complex scalar parameter", functional((y.conj(), *higgs)), None, None),
        ("scalar", "the same parameter itself (another number)", functional((y, *higgs)), None, None),
        ("power_f", "a squared tensor: f^{abc} f^{abc}", functional((f2, *square)), "24", functional((24, *square))),
        ("power_eps", "a squared tensor: eps eps", functional((eps2, *square)), "-24", functional((-24, *square))),
        ("power_gbar", "a squared tensor: gbar gbar", functional((gbar2, *square)), "4", functional((4, *square))),
        (
            "delta_lorentz",
            "delta of Lorentz labels: the unit matrix on contravariant components, as the oracle evaluates it. It is not "
            "Lorentz covariant, and no functional of the oracle contains it (its identities are written with g)",
            functional((tn.delta(lor(1), lor(2)), *two)),
            None,
            None,
        ),
    ]
    action = BRST(model).action
    yukawa = [
        c
        for c in action.leg_classes()
        if {"H", "Hdag"} & set(c) and len(c) == 3 and {"Qbar", "Lbar", "Q", "L"} & set(c)
    ]
    records = []
    for name, what, f, identity, other in cases:
        record = {"name": name, "what": what, "density": functional_text(f), "values": ev.values(f, f.leg_classes())}
        if other is not None:
            values = ev.values(other, other.leg_classes())
            if values != record["values"]:
                raise SystemExit(f"{name}: the identity {identity} does not hold on the samples")
            record["equals"] = {"what": identity, "density": functional_text(other)}
        if not all(any(v) for by in record["values"].values() for v in by.values()):
            raise SystemExit(f"{name}: a vanishing value")
        records.append(record)
    records.append(
        {
            "name": "yukawa",
            "what": "the classical action on its Yukawa classes (conjugate couplings in a functional of the package)",
            "density": functional_text(action),
            "values": ev.values(action, yukawa),
        }
    )
    reversed_legs = ("agh_G", "gh_G", "G")
    if reversed_legs[::-1] not in action.leg_classes():
        raise SystemExit("the classical action has no class with a gluon, a ghost and an antighost")
    records.append(
        {
            "name": "antighost_order",
            "what": "the classical action on a class with its legs against the order of the fields (the Grassmann sign "
            "of an antighost: on the classes in order it never shows)",
            "density": functional_text(action),
            "values": ev.values(action, [reversed_legs]),
        }
    )
    w.json(
        "evaluator/paths.json.gz",
        {"model": model.name, "functionals": records},
        "functionals that exercise the paths of an evaluator (traces, dsym, gamma5, conjugates, powers, delta)",
        "evaluator",
    )


def random_point(model, number: int) -> dict[str, Fraction]:
    """The random rational value of every coupling and parameter of a model at the point ``number`` (deterministic;
    distinct absolute values, none of them 0 or 1)."""
    import random

    stream = random.Random(f"b table point {number}")
    out: dict[str, Fraction] = {}
    for name in [f.coupling for f in model.factors.values()] + list(model.parameters):
        while True:
            value = Fraction(stream.choice((-1, 1)) * stream.randint(1, 19), stream.randint(1, 7))
            if abs(value) != 1 and abs(value) not in {abs(x) for x in out.values()}:
                break
        out[name] = value
    return out


def export_btable(w: Writer, ctx, point: int) -> None:
    """The table ``b Q = B N`` at unit couplings (``point = 0``) or at a random rational point; with the former the
    images ``b Q`` themselves."""
    from hepkit_renorm.baction import b_table
    from hepkit_renorm.bases import breaking_basis, counterterm_basis

    model = ctx.model("sm_one_family")
    q, n = counterterm_basis(model), breaking_basis(model)
    table = b_table(q, n)
    if any(not p.real for p in model.parameters.values()):
        raise SystemExit("complex parameters: the table needs values of their conjugates")
    names = [f.coupling for f in model.factors.values()] + list(model.parameters)
    values = random_point(model, point) if point else dict.fromkeys(names, Fraction(1))
    re, im = table.rational(values)
    rows = {}
    for a, e in enumerate(q.elements):
        entries = {}
        for b, t in enumerate(n.elements):
            if re[a, b] or im[a, b]:
                entries[t.name] = [str(re[a, b]), str(im[a, b])]
        rows[e.name] = entries
    label = f"random_{point}" if point else "unit"
    w.json(
        f"btable/sm_one_family_{label}.json.gz",
        {
            "model": "sm_one_family",
            "parameters": plain(values),
            "symbols": {name: model.param(name).get_name() for name in values},
            "source": [e.name for e in q.elements],
            "target": [t.name for t in n.elements],
            "rank": table.rank,
            "kernel_dimension": int(table.kernel.shape[0]),
            "rows": rows,
        },
        f"b Q_alpha = sum B N_beta of the one-family bases at {'a random rational point' if point else 'unit couplings'} "
        "(exact rationals, [re, im])",
        "btable",
    )
    if point:
        return
    ev = ctx.evaluation("sm_one_family")
    images = [
        {
            "name": e.name,
            "density": functional_text(f),
            "values": ev.values(f, external(model, f), SIGNATURE_DIMENSIONS),
        }
        for e, f in zip(q.elements, table.images)
    ]
    w.json(
        "btable/sm_one_family_images.json.gz",
        {"model": "sm_one_family", "images": images},
        "the images b Q_alpha of the one-family counterterm basis (couplings as symbols): canonical strings, values at "
        "the parameter values of the samples",
        "btable",
    )


def export_btable_sm(w: Writer, ctx) -> None:
    """The three-family table: rank and kernel of ``b`` on the counterterm basis (the numbers of P4's gate); the
    entries depend on the flavour matrices of the samples and are not exported."""
    from hepkit_renorm.baction import b_table
    from hepkit_renorm.bases import breaking_basis, counterterm_basis

    model = ctx.model("sm")
    q, n = counterterm_basis(model), breaking_basis(model)
    table = b_table(q, n)
    w.json(
        "btable/sm_rank.json",
        {
            "model": "sm",
            "source": len(q),
            "target": len(n),
            "rank": table.rank,
            "kernel_dimension": int(table.kernel.shape[0]),
        },
        "rank and kernel of b on the three-family bases",
        "btable",
    )


def export_golden(w: Writer, ctx) -> None:
    for name in GOLDEN:
        w.copy(f"golden/{name}", DATA / name, "frozen golden data of the package (see tests/data/README.md)")
    for name in GENERATED:
        path = PACKAGE / "models" / "generated" / name
        content = path.read_bytes()
        w._put(
            f"golden/{name}.gz",
            gzip.compress(content, compresslevel=9, mtime=0),
            content,
            "the committed generated model (format version 2)",
            {"section": "golden", "origin": f"gzip of {path.relative_to(REPO)}"},
        )


class Context:
    """Models, stores and evaluations, each built once."""

    def __init__(self) -> None:
        self._models: dict[str, object] = {}
        self._evaluations: dict[str, Evaluation] = {}

    def model(self, name: str):
        from hepkit_renorm import builtin_model, model_from_dict

        if name not in self._models:
            _, _, removed = name.partition("_without_")
            if removed:
                document = tomllib.loads(spec_without(removed))
            elif name == "sm_one_family_complex":
                document = tomllib.loads(spec_complex())
            elif name in ("chiral_qed", "two_u1"):
                import test_matching_orders as t

                document = tomllib.loads(t.CHIRAL_QED) if name == "chiral_qed" else t.two_u1(("X", "Y"))
            else:
                document = None
            self._models[name] = builtin_model(name) if document is None else model_from_dict(document)
        return self._models[name]

    def evaluation(self, name: str) -> Evaluation:
        if name not in self._evaluations:
            self._evaluations[name] = Evaluation(self.model(name))
        return self._evaluations[name]

    def store(self, file: str):
        from hepkit_renorm.store import OrderStore

        text = gzip.decompress((DATA / file).read_bytes()).decode()
        return OrderStore.from_json(self.model(MODEL_OF[file]), text)


# ---------------------------------------------------------------------------------------------- order-l synthetic data
def coefficients_json(coefficients) -> dict:
    """Polynomial coefficients ``{name: {exponents: rational or Gaussian rational}}`` as JSON (``"n/d"`` strings,
    ``[re, im]`` for complex values, exponents joined by commas)."""
    out = {}
    for name, poly in coefficients.items():
        out[name] = {
            ",".join(str(e) for e in exps): [str(c[0]), str(c[1])] if isinstance(c, tuple) else str(c)
            for exps, c in poly.items()
        }
    return out


def export_orders(w: Writer, ctx) -> None:
    """Synthetic inputs and expected outputs of the order-``l`` matching tests (``tests/test_matching_orders.py``):
    chiral QED at order 2, and the writer's synthetic order-2 store (``tests/test_output_orders.py``)."""
    import test_matching_orders as t
    from hepkit_renorm import model_from_dict
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.laurent import Readout
    from hepkit_renorm.matching import FunctionalData, OrderContext, combine, match_local, match_singular
    from hepkit_renorm.quadratic import laurent_bilinear

    qed = model_from_dict(tomllib.loads(t.CHIRAL_QED))
    brst = BRST(qed)
    c1, c2 = OrderContext(qed, 1, brst=brst), OrderContext(qed, 2, brst=brst)
    b0 = c2.all_order(0)
    coeffs = {1: t.random_coefficients(c2, b0.elements, 1), 2: t.random_coefficients(c2, b0.elements, 2)}
    one = t.random_coefficients(c1, b0.elements, 3)
    finite = t.random_coefficients(c1, [e for e in b0.elements if e.four_dimensional], 4)
    series = {-1: combine(c1, b0.elements, one), 0: combine(c1, b0.elements, finite)}
    sq = laurent_bilinear(brst, series, series)
    quadratic = {-e: f for e, f in sq.items() if e < 0}
    C = {j: combine(c2, b0.elements, coeffs[j]) for j in (1, 2)}
    res = match_singular(c2, FunctionalData(brst, counterterm=C, quadratic=quadratic, order=2))
    basis1 = c2.all_order(1).restrict(t.GHOST_ONE_CLASSES)
    keys = {rk: t.random_coefficients(c2, basis1.elements, 10 + n, complex_values=True) for n, rk in enumerate(t.KEYS)}
    funcs = {rk: combine(c2, basis1.elements, c) for rk, c in keys.items()}
    data1 = t.key_data(2, funcs)
    local = {rk: match_local(c2, data1, Readout.kf(*rk), basis1, classes=t.GHOST_ONE_CLASSES) for rk in t.KEYS}
    doc = {
        "what": "synthetic order-2 data on chiral QED and the exact result of the package's matching (test_matching_orders.py)",
        "model_toml": t.CHIRAL_QED,
        "parameter_symbols": [str(s) for s in c2.space.symbols],
        "ghost0_basis": [
            {"name": e.name, "digest": e.digest, "density": functional_text(e.functional)} for e in b0.elements
        ],
        "input_counterterms": {str(j): functional_text(C[j]) for j in (1, 2)},
        "input_coefficients": {str(j): coefficients_json(coeffs[j]) for j in (1, 2)},
        "one_loop_coefficients": {"pole": coefficients_json(one), "finite": coefficients_json(finite)},
        "quadratic_pieces": {str(j): functional_text(f) for j, f in sorted(quadratic.items())},
        "result_coefficients": {str(j): coefficients_json(t.nonzero(res.poles[j].coefficients)) for j in (1, 2)},
        "ghost1_classes": [list(c) for c in t.GHOST_ONE_CLASSES],
        "ghost1_basis": [
            {
                "name": e.name,
                "digest": e.digest,
                "class": list(e.leg_class),
                "sterile": list(e.sterile),
                "form": e.form,
                "density": functional_text(e.functional),
            }
            for e in basis1.elements
        ],
        "ghost1_keys": {
            ",".join(str(x) for x in rk): {
                "input_coefficients": coefficients_json(t.nonzero(keys[rk])),
                "input_functional": functional_text(funcs[rk]),
                "result_coefficients": coefficients_json(t.nonzero(local[rk].coefficients)),
                "result_functional": functional_text(local[rk].functional()),
            }
            for rk in t.KEYS
        },
    }
    assert doc["result_coefficients"] == {str(j): coefficients_json(t.nonzero(coeffs[j])) for j in (1, 2)}
    w.json(
        "orders/matching_chiral_qed.json.gz", doc, "order-2 matching on chiral QED: inputs and exact results", "orders"
    )
    export_string_values(w, ctx, "matching_chiral_qed", lambda pointer: "chiral_qed")

    import test_output_orders as o
    from hepkit_renorm.output import insertion_model, write_model

    sm = ctx.model("sm_one_family")
    one_family = ctx.store("sm_one_family_store.json.gz")
    store = o.order_two_store(sm, one_family)
    doc = {
        "what": "the synthetic order-2 store of test_output_orders.py (target 3) as the package's JSON, and the files "
        "the package writes from it (physical and insertion model, couplings with and without internal parameters)",
        "store": json.loads(store.to_json()),
        "files": {},
    }
    bases = {0: o.all_order_basis(sm, 0, classes=o.G0), 1: o.all_order_basis(sm, 1, classes=o.G1)}
    for parameters in (False, True):
        opt = o.options(sm, bases, parameters)
        for label, write in (("physical", write_model), ("insertion", insertion_model)):
            written = write(sm, store, opt)
            doc["files"][f"{label}_{'parameters' if parameters else 'couplings'}"] = written.data
    w.json("orders/writer_order2.json.gz", doc, "synthetic order-2 store and the four files written from it", "orders")
    export_string_values(w, ctx, "writer_order2", lambda pointer: "sm_one_family")


def export_runs(w: Writer, ctx, run_dirs, commit: str) -> None:
    """The report of a complete run of the oracle (:func:`make_run`): status, checks, results without the run cost, the
    sha256 of the files it wrote and where it comes from. The run directories are outside the repository (runs of an
    hour): only what is compared is exported, and only of a run that :func:`check_run` accepts."""
    for label, directory in run_dirs.items():
        path = Path(directory)
        manifest = check_run(ctx, label, path, commit)
        report = json.loads((path / "run_report.json").read_text())
        results = dict(report["results"])
        results.pop("loop_statistics", None)
        doc = {
            "model": label,
            "oracle_commit": manifest["oracle_commit"],
            "package_trees": manifest["package_trees"],
            "made_by": manifest["made_by"],
            "command": manifest["command"],
            "environment": manifest["environment"],
            "run_report_sha256": manifest["files"]["run_report.json"],
            "written_files_sha256": {n: h for n, h in manifest["files"].items() if n.startswith(f"{label}_")},
            "status": report["status"],
            "all_checks_passed": report["all_checks_passed"],
            "checks": report["checks"],
            "results": results,
        }
        w.json(
            f"runs/{label}.json.gz",
            doc,
            f"results and checks of the oracle's run of {label}",
            "runs",
            f"run of the oracle at {manifest['oracle_commit']}, {manifest['made_by']}; run_report.json "
            f"{manifest['files']['run_report.json']}",
        )


def basis_records() -> dict[tuple[str, int], dict]:
    """The exported records of the one-family all-order bases, keyed by (name, ghost number)."""
    out = {}
    for g in (0, 1):
        doc = json.loads(gzip.decompress((FIXTURES / f"bases/sm_one_family_all_order_g{g}.json.gz").read_bytes()))
        out.update({(e["name"], g): e for e in doc["elements"]})
    return out


def export_orders_more(w: Writer, ctx) -> None:
    """Further synthetic order-``l`` inputs with exact results: the transcendental channel at order 3, a simple pole
    with a non-invariant component, the restoring solve (orders 1 and 2) on two abelian factors
    (``tests/test_matching_orders.py``), and the one-family renormalised model in the internal-parameter form
    (``tests/test_output_parameters.py``)."""
    import test_matching_orders as t
    from hepkit_renorm import Density, LocalFunctional, model_from_dict
    from hepkit_renorm.bases import all_order_basis
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.laurent import Readout
    from hepkit_renorm.matching import FunctionalData, OrderContext, combine, match_local, match_singular
    from hepkit_renorm.orders import feynman_gauge
    from hepkit_renorm.output import WriterOptions, write_model
    from hepkit_renorm.st_solve import solve_restoring, standard_normalisation

    qed = model_from_dict(tomllib.loads(t.CHIRAL_QED))
    brst = BRST(qed)
    c2, c3 = OrderContext(qed, 2, brst=brst), OrderContext(qed, 3, brst=brst)

    # the transcendental channel (test_zeta3_is_a_channel_from_three_loops)
    b3 = c3.all_order(0)
    rational = t.random_coefficients(c3, b3.elements, 21)
    zeta = t.random_coefficients(c3, b3.elements, 22, density=0.4)
    F, Z = combine(c3, b3.elements, rational), combine(c3, b3.elements, zeta)
    m = match_local(c3, t.key_data(3, {(0, 1): F}, {"zeta3": {(0, 1): Z}}), Readout.kf(0, 1), b3)
    channel = {
        "order": 3,
        "key": "0,1",
        "input_functional": functional_text(F),
        "input_zeta3": functional_text(Z),
        "result_coefficients": coefficients_json(t.nonzero(m.coefficients)),
        "result_zeta3": coefficients_json(t.nonzero(m.transcendental["zeta3"])),
    }
    assert t.nonzero(m.coefficients) == t.nonzero(rational) and t.nonzero(m.transcendental["zeta3"]) == t.nonzero(zeta)

    # an invariant simple pole plus a non-invariant component (test_noninvariant_four_dimensional_pole)
    b0, e, simp = c2.all_order(0), qed.param("e"), qed.simplifier()
    coeff = {"Z[X]": Fraction(3), "Z[P]": Fraction(-2, 3), "Z[N]": Fraction(5, 4), "Z[gh_X]": Fraction(1, 7)}
    rel = {"d[e]": Fraction(-7, 6)}
    total = Density(qed.fields)
    for d in c2.directions():
        if d.name in coeff:
            f = d.functional
            if d.name in ("Z[P]", "Z[N]"):
                f = LocalFunctional.integrate(f.physical(simp))
            total = total + f.scale(t.q(coeff[d.name] / 2) * e**4)
        elif d.name in rel:
            total = total + d.functional.scale(t.q(rel[d.name]) * e**5)
    total = total + b0[b0.names.index("X_X_X_X_b1")].functional.scale(t.q(Fraction(5, 11)) * e**6)
    C1 = LocalFunctional.integrate(total)
    split = match_singular(
        c2,
        FunctionalData(brst, counterterm={1: C1}, order=2),
        pole_order=1,
        noninvariant_elements=["X_X_X_X_b1"],
    )
    noninvariant = {
        "order": 2,
        "input_functional": functional_text(C1),
        "input_constants": {k: str(v) for k, v in {**coeff, **rel}.items()},
        "noninvariant_elements": ["X_X_X_X_b1"],
        "result_noninvariant": coefficients_json(split.noninvariant),
        "result_constants": {k: c2.space.expression(v).to_canonical_string() for k, v in split.constants.items()},
    }

    # the restoring solve b DeltaS = -X on two abelian factors, orders 1 and 2
    restoring = {}
    for order in (1, 2):
        spec = t.two_u1(("X", "Y"))
        model = model_from_dict(spec)
        brst2, octx, X = t._breaking_target(model, order)
        sol = solve_restoring(
            octx,
            FunctionalData(brst2, breaking=X, order=order),
            standard_normalisation(model, fermion_kinetic=True),
        )
        restoring[str(order)] = {
            "model": spec,
            "input_breaking": functional_text(X),
            "unique": bool(sol.unique),
            "result_functional": functional_text(sol.functional()),
        }
    w.json(
        "orders/matching_more.json.gz",
        {
            "what": "further synthetic order-l data with the exact results of the package",
            "chiral_qed_toml": t.CHIRAL_QED,
            "parameter_symbols": [str(x) for x in c2.space.symbols],
            "transcendental_channel": channel,
            "noninvariant_pole": noninvariant,
            "restoring": restoring,
        },
        "zeta3 channel, non-invariant pole, restoring solve: inputs and exact results",
        "orders",
    )
    export_string_values(
        w, ctx, "matching_more", lambda pointer: "two_u1" if pointer.startswith("/restoring/") else "chiral_qed"
    )

    sm = ctx.model("sm_one_family")
    written = write_model(
        sm,
        ctx.store("sm_one_family_store.json.gz"),
        WriterOptions(
            schema="v2",
            substitutions=feynman_gauge(sm),
            coefficient_parameters=True,
            bases={0: all_order_basis(sm, 0)},
        ),
    )
    w.json(
        "orders/writer_parameters_one_family.json.gz",
        written.data,
        "the one-family renormalised model in the internal-parameter form",
        "orders",
    )


def check_rust(path: Path) -> None:
    """The other direction of the comparison: what Rust wrote (``tests/harness.rs`` of ``feynkit-renorm``, the
    directory ``path``) is read by the package.

    * ``vertices.json``: vertex functions in the vocabulary of Idenso/Spenso (``tests/harness/map.rs``), read by the
      package's own reader (``tests/extraction_support.py``, ``to_package``) and compared with the values of the
      oracle on the exported samples (``bases/*.json.gz``);
    * ``own_samples.json``: samples drawn by Rust with the values Rust found for the oracle's functionals on them;
      the package evaluates the same functionals on the same samples."""
    check_vertices(path / "vertices.json")
    check_samples(path / "own_samples.json")
    check_format2(path / "sm_one_family_bmhv.json")


def check_format2(path: Path) -> None:
    """The generated one-family model (format version 2), read and rewritten by the Rust types: every vertex group of
    the rewritten file against ``i V`` of the frozen store, with the package's independent reader (the check of
    ``test_native_v2.py``), and the file itself against the original as values."""
    import written_model_support as wms
    from hepkit_renorm.output import ReverseMap, WrittenModel
    from hepkit_renorm.store import OrderStore

    text = path.read_text()
    original = (PACKAGE / "models" / "generated" / "sm_one_family_bmhv.json").read_text()
    sm = Context().model("sm_one_family")
    store = OrderStore.from_json(sm, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())
    rewritten, before = WrittenModel.from_json(text, sm), WrittenModel.from_json(original, sm)
    if set(before.data) - set(rewritten.data):
        raise SystemExit(f"the rewritten file lacks keys of the original: {set(before.data) - set(rewritten.data)}")
    counts, failures = wms.vertex_group_check(sm, store, rewritten.data, ReverseMap.from_document(rewritten.data))
    groups = {k.split(":")[0]: v for k, v in counts.items() if k.endswith(":groups")}
    comparisons = sum(v for k, v in counts.items() if k.endswith(":comparisons"))
    nonzero = sum(v for k, v in counts.items() if k.endswith(":nonzero"))
    print(
        f"format 2: {groups} vertex groups, {comparisons} comparisons ({nonzero} non-zero), {len(failures)} failures",
        flush=True,
    )
    if failures:
        print("  ", failures[:5])
        raise SystemExit(1)


def check_samples(path: Path) -> None:
    from symbolica import Expression

    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.functional import LocalFunctional

    document = json.loads(path.read_text())
    records = basis_records()
    model = Context().model(document["model"])
    fps = {D: Fingerprinter(model, dimension=D, seed=SEED) for D in SIGNATURE_DIMENSIONS}
    functionals: dict[tuple[str, int], object] = {}
    compared, nonzero, failures = 0, 0, []
    for record in document["records"]:
        key = (record["name"], record["ghost_number"])
        if key not in functionals:
            functionals[key] = LocalFunctional(model.fields, Expression.parse(records[key]["density"]), _canonical=True)
        fp = fps[record["dimension"]]
        p = fp.field.p
        cls = tuple(record["class"].split(" "))
        momenta = (
            np.array(record["momenta"], dtype=object)
            .reshape((len(record["values"]), len(cls), record["dimension"]))
            .astype(np.int64)
        )
        polarisations = [
            np.array(a["data"], dtype=object).reshape((len(record["values"]), *a["shape"][1:])).astype(np.int64)
            for a in record["polarisations"]
        ]
        samples = fp.explicit_samples(cls, momenta, polarisations)
        found = np.asarray(fp.functional(functionals[key], samples)) % p
        want = np.asarray(record["values"], dtype=np.int64) % p
        compared += len(want)
        nonzero += int(np.count_nonzero(want))
        if not np.array_equal(found, want):
            failures.append((record["name"], record["class"], record["dimension"], found.tolist(), want.tolist()))
    print(
        f"{len(functionals)} functionals on samples drawn by Rust: {compared} values compared ({nonzero} non-zero), "
        f"{len(failures)} differences",
        flush=True,
    )
    for f in failures[:10]:
        print("  ", f)
    if failures:
        raise SystemExit(1)


def check_vertices(path: Path) -> None:
    import extraction_support as es
    import written_model_support as wms
    from hepkit_renorm.fingerprint import Fingerprinter
    from symbolica import Expression

    if os.environ.get("EPSFLIP"):
        raise SystemExit("EPSFLIP is set: the reader's sign switch is on")
    document = json.loads(path.read_text())
    model = Context().model(document["model"])
    expected = {key: e["values"] for key, e in basis_records().items()}
    fps = {D: Fingerprinter(model, dimension=D, seed=SEED) for D in SIGNATURE_DIMENSIONS}
    couplings = {str(n): model.param(n) for n in list(model.parameters) + [f.coupling for f in model.factors.values()]}
    compared, nonzero = 0, 0
    failures = []
    by_class: dict[str, int] = {}
    for record in document["vertices"]:
        cls = tuple(record["class"].split(" "))
        values = expected[(record["name"], record["ghost_number"])][record["class"]]
        for D, fp in fps.items():
            legs = fp.legs(cls)
            labels = wms.leg_labels(model, legs, "G")
            diagram_legs = es.DiagramLegs(
                {k: k for k in range(1, len(cls) + 1)}, {k: (k, 1) for k in range(1, len(cls) + 1)}
            )
            expr = Expression.parse(record["expression"])
            package = es.to_package(expr, labels, diagram_legs, couplings)
            found = fp.evaluate(package, fp.samples(cls, DIMENSIONS[D], salt=SALT))
            want = np.asarray(values[str(D)], dtype=np.int64)
            compared += len(want)
            nonzero += int(np.count_nonzero(want))
            if not np.array_equal(np.asarray(found) % fp.field.p, want % fp.field.p):
                failures.append((record["name"], record["class"], D, [int(x) for x in found], [int(x) for x in want]))
        by_class[record["class"]] = by_class.get(record["class"], 0) + 1
    print(
        f"{len(document['vertices'])} vertex functions on {len(by_class)} classes: {compared} values compared "
        f"({nonzero} non-zero), {len(failures)} differences",
        flush=True,
    )
    for f in failures[:10]:
        print("  ", f)
    if failures:
        raise SystemExit(1)


TASKS = {
    "bases_g1": lambda w, ctx: export_all_order(w, ctx, 1),
    "bases_sm_q": lambda w, ctx: export_operator_basis(w, ctx, "sm", "counterterm_Q"),
    "orders_more": export_orders_more,
    "orders": export_orders,
    "bases_g0": lambda w, ctx: export_all_order(w, ctx, 0),
    "btable": lambda w, ctx: export_btable(w, ctx, 0),
    "btable_1": lambda w, ctx: export_btable(w, ctx, 1),
    "btable_2": lambda w, ctx: export_btable(w, ctx, 2),
    "evaluator": export_evaluator,
    "bases_n": lambda w, ctx: export_operator_basis(w, ctx, "sm_one_family", "breaking_N"),
    "bases_q": lambda w, ctx: export_operator_basis(w, ctx, "sm_one_family", "counterterm_Q"),
    "bases_toy": lambda w, ctx: export_operator_basis(w, ctx, "toy_flavour", "counterterm_Q"),
    "functionals_sm": lambda w, ctx: export_functionals(w, ctx, "sm_store.json.gz"),
    "functionals_one": lambda w, ctx: export_functionals(w, ctx, "sm_one_family_store.json.gz"),
    "classes": export_classes,
    "fields": export_fields,
    "specs": export_specs,
    "anomaly": export_anomaly,
    "golden": export_golden,
}
"""Independent export tasks (the slow ones first)."""

SLOW_TASKS = {
    "bases_sm_n": lambda w, ctx: export_operator_basis(w, ctx, "sm", "breaking_N"),
    "btable_sm": export_btable_sm,
}
"""Tasks on the three-family breaking basis: not in the default export (more than two hours of one core each on
2026-12-01, not finished); run with ``--slow``."""


def run_task(name: str, out: str) -> tuple[str, dict, dict]:
    """One task in a worker process: its file records and the classes its values use (``{model: {D: classes}}``)."""
    w = Writer(Path(out))
    ctx = Context()
    {**TASKS, **SLOW_TASKS}[name](w, ctx)
    used = {m: {D: sorted(map(list, c)) for D, c in ev.used.items()} for m, ev in ctx._evaluations.items()}
    return name, w.files, used


def write_samples(w: Writer, used) -> None:
    """The explicit samples that the values of ``bases`` and ``functionals`` were computed on (one file per model, all
    dimensions, only the classes used by the values)."""
    ctx = Context()
    for name, by_dimension in sorted(used.items()):
        ev = ctx.evaluation(name)
        for D, classes in by_dimension.items():
            for cls in classes:
                ev.samples(D, tuple(cls))
        if any(ev.used[D] for D in ev.fps):
            w.json(f"samples/{name}.json.gz", ev.document(), f"explicit samples of {name}", "samples")


def main() -> None:
    import concurrent.futures
    import multiprocessing

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--oracle", default="85a68ac6a", help="tag or commit of the frozen Python oracle")
    parser.add_argument("--out", type=Path, default=FIXTURES, help="output directory (default: the crate's fixtures)")
    parser.add_argument("--only", help="comma-separated tasks; a partial export writes no provenance.json")
    parser.add_argument("--slow", action="store_true", help="also the tasks on the three-family breaking basis")
    parser.add_argument("--jobs", type=int, default=8, help="worker processes (default 8)")
    parser.add_argument(
        "--run",
        action="append",
        default=[],
        metavar="MODEL=DIR",
        help="directory of a complete run of the oracle made with --make-run (its results and checks are exported)",
    )
    parser.add_argument("--make-run", metavar="MODEL=DIR", help="only make a complete cold run of the oracle in DIR")
    parser.add_argument("--check-rust", type=Path, metavar="DIR", help="only compare what Rust wrote into DIR")
    args = parser.parse_args()
    if args.check_rust:
        check_rust(args.check_rust)
        return
    if args.make_run:
        model, directory = args.make_run.split("=", 1)
        make_run(model, Path(directory), args.oracle, args.jobs)
        return

    commit = check_oracle(args.oracle)
    known = {**TASKS, **SLOW_TASKS}
    names = args.only.split(",") if args.only else list(known if args.slow else TASKS)
    unknown = [n for n in names if n not in known]
    if unknown:
        raise SystemExit(f"unknown tasks {unknown}; known: {sorted(known)}")
    runs = dict(r.split("=", 1) for r in args.run)
    w = Writer(args.out)
    export_runs(w, Context(), runs, commit)  # first: a run that is refused costs nothing
    used: dict[str, dict[int, set[tuple[str, ...]]]] = {}
    with concurrent.futures.ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs = {pool.submit(run_task, n, str(args.out)): n for n in names}
        for job in concurrent.futures.as_completed(jobs):
            name, files, classes = job.result()
            print(f"task {name} done: {len(files)} files", flush=True)
            w.files.update(files)
            for model, by_dimension in classes.items():
                for D, found in by_dimension.items():
                    used.setdefault(model, {}).setdefault(int(D), set()).update(tuple(c) for c in found)
    write_samples(w, {m: {D: sorted(c) for D, c in by.items()} for m, by in used.items()})
    if args.only:
        print(f"partial export of {names}: no provenance.json", flush=True)
        return
    stale = sorted(
        str(p.relative_to(args.out)) for p in args.out.rglob("*") if p.is_file() and p.name != "provenance.json"
    )
    stale = [n for n in stale if n not in w.files]
    if stale:
        raise SystemExit(f"files that this export did not write: {stale}: no provenance.json written, remove them")
    command = "python python/hepkit_renorm/tools/export_fixtures.py --oracle " + args.oracle
    provenance = {
        "oracle": args.oracle,
        "oracle_commit": commit,
        "package_trees": package_trees(commit),
        "command": command
        + (" --slow" if args.slow else "")
        + "".join(f" --run {m}=<run directory of the oracle>" for m in runs),
        "tool_sha256": sha256_file(HERE),
        "environment": environment(),
        "tasks": names,
        "files": dict(sorted(w.files.items())),
    }
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=1) + "\n")
    print(f"{len(w.files)} files", flush=True)


if __name__ == "__main__":
    main()
