"""Run checks of results with flavour matrices (DESIGN.md secs. 12-13, the flavour part of the validation ladder V9),
generic in the model: nothing here knows the Standard Model.

* :func:`covariance`: spurion covariance of a local functional. Its fingerprints on samples transformed by random
  invertible matrices ``A_f`` of every flavoured multiplet (``GL(N_f)``, the complexification of ``U(N_f)``; the
  per-sample flavour matrices transformed as spurions, :func:`~hepkit_renorm.flavour.rotated_samples`) equal the
  fingerprints on the original samples, class by class. Every functional of the recipe (``S_0``, ``Delta_1``,
  ``deltaS^(l)``, ``X_l``, ``DeltaS^(l)``, their ``b_d`` images) is covariant.
* :func:`diagonal_reduction`: a functional ``F_N`` of the model with ``N_f`` generations on diagonal flavour matrices
  ``y = diag(y^(1), ..., y^(N_f))`` against the same functional ``F_1`` of the one-generation model of the same
  specification (same fields up to the flavour slot; every flavour matrix a scalar parameter of the same name).
  A one-generation sample becomes an ``N_f``-generation sample by attaching the flavour basis vector ``e_k`` to every
  flavoured leg (``e_start`` on legs that transform like ``fbar``, ``e_end`` on legs like ``f``,
  :func:`~hepkit_renorm.flavour.flavour_role`). Then

  - classes with flavoured legs, all legs on family ``k``: ``F_N = F_1`` at the parameters of family ``k`` (an open
    fermion line stays in its family); with ``e_start != e_end``: ``F_N = 0`` (diagonal matrices do not mix
    families);
  - classes without flavoured legs (closed fermion loops sum over the families): with ``bosonic = "sum"``,
    ``F_N = sum_k F_1(y^(k))``, which holds when every contribution to these classes comes from a closed fermion loop
    (the one-loop breaking ``X_1`` and the restoring counterterm ``DeltaS^(1)``, whose graphs all carry a
    ``Delta_1`` insertion on a fermion line); with ``bosonic = "flavour"``, only the part that depends on the flavour
    matrices is compared, ``F_N(diag) - F_N(0) = sum_k (F_1(y^(k)) - F_1(0))``, which holds for every one-loop
    functional (the flavour-free part of a closed fermion loop scales with ``N_f`` and bosonic loops do not, so the
    flavour-free part is not a family sum).

  The flavour matrices are fixed to the diagonal values in the fingerprinter (real values, conjugates equal), every
  other parameter to the given scalar values. With one non-zero family this is the statement "the result of one
  family"; with ``N_f`` different families it tests that nothing couples different families.

Both checks are exact fingerprints over ``GF(p)``; classes that contain an auxiliary field or an antighost (gauge
fixing, flavour free, not represented by plane-wave samples of the functionals checked) are skipped.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

from .fingerprint import Fingerprinter
from .flavour import flavour_role, rotated_samples
from .functional import LocalFunctional
from .spec import Model

__all__ = [
    "FlavourCheck",
    "checked_classes",
    "covariance",
    "diagonal_reduction",
    "diagonal_values",
    "embedded_samples",
    "reference_mismatch",
]


@dataclass
class FlavourCheck:
    """The outcome of a flavour check: ``classes`` tested, ``nonzero`` of them non-zero, the ``failed`` classes."""

    classes: int
    nonzero: int
    failed: list[tuple[str, ...]] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return not self.failed


def checked_classes(model: Model, functionals: Iterable[LocalFunctional]) -> list[tuple[str, ...]]:
    """The leg classes of the functionals, sorted, without classes containing an auxiliary field or an antighost."""
    classes: set[tuple[str, ...]] = set()
    for f in functionals:
        classes.update(tuple(c) for c in f.leg_classes())
    return sorted(c for c in classes if not any(model.fields[n].kind in ("auxiliary", "antighost") for n in c))


def covariance(
    model: Model, functional: LocalFunctional, *, dimension: int = 4, samples: int = 3, seed: int = 3, salt: int = 5
) -> FlavourCheck:
    """Spurion covariance of ``functional`` (module docstring): one random invertible ``(N_f, N_f)`` matrix per
    flavoured multiplet, ``samples`` samples per class in dimension ``dimension``."""
    fp = Fingerprinter(model, dimension=dimension, seed=seed)
    p = fp.field.p
    rng = np.random.default_rng(seed)
    rotations = {m: rng.integers(1, p, size=(model.generations,) * 2) for m in model.flavoured_multiplets()}
    out = FlavourCheck(0, 0)
    for cls in checked_classes(model, [functional]):
        smp = fp.samples(list(cls), samples, salt=salt)
        a = fp.functional(functional, smp) % p
        b = fp.functional(functional, rotated_samples(fp, smp, rotations)) % p
        out.classes += 1
        out.nonzero += bool(np.any(a))
        if not np.array_equal(a, b):
            out.failed.append(cls)
    return out


def reference_mismatch(model: Model, reference: Model) -> list[str]:
    """Why ``reference`` is not the one-generation model of the specification of ``model`` (empty if it is): one
    generation, the same fields, gauge factors and parameters, every flavour matrix a scalar parameter."""
    out = []
    if reference.generations != 1:
        out.append(f"the reference has {reference.generations} generations")
    if set(reference.fields) != set(model.fields):
        out.append(f"fields differ: {sorted(set(reference.fields) ^ set(model.fields))}")
    if set(reference.factors) != set(model.factors):
        out.append("gauge factors differ")
    if set(reference.parameters) != set(model.parameters):
        out.append(f"parameters differ: {sorted(set(reference.parameters) ^ set(model.parameters))}")
    out += [f"{y} is a matrix of the reference" for y in model.flavour_matrices if reference.is_matrix(y)]
    return out


def diagonal_values(
    model: Model, scalars: Mapping[str, int], families: Sequence[Mapping[str, int]]
) -> dict[str, object]:
    """Fingerprinter values of the ``N_f``-generation model: ``scalars``, and every flavour matrix (and its conjugate)
    diagonal with entries ``families[k][name]``."""
    out: dict[str, object] = dict(scalars)
    for name in model.flavour_matrices:
        m = np.diag([int(f[name]) for f in families]).astype(np.int64)
        out[name] = m
        if not model.parameters[name].real:
            out[f"conj:{name}"] = m
    return out


def _family_values(reference: Model, scalars: Mapping[str, int], family: Mapping[str, int]) -> dict[str, object]:
    out: dict[str, object] = {**scalars, **family}
    for name, value in family.items():
        if not reference.parameters[name].real:
            out[f"conj:{name}"] = value
    return out


def embedded_samples(fp: Fingerprinter, samples, start: int, end: int):
    """The ``N_f``-generation samples (fingerprinter ``fp``) of one-generation ``samples``: ``e_start`` on the
    flavoured legs like ``fbar``, ``e_end`` on those like ``f`` (module docstring); no per-sample matrices (the
    fingerprinter fixes them)."""
    model = fp.model
    nf, p = model.generations, fp.field.p
    legs = [leg.field for leg in samples.legs]
    moms = np.stack([samples.momenta[leg.momentum] for leg in samples.legs], axis=1)
    pols, flavours = [], []
    for name, pol in zip(legs, samples.polarisations):
        role = flavour_role(model, name)
        if role is None:
            pols.append(pol)
            flavours.append(None)
            continue
        e = np.zeros(nf, dtype=np.int64)
        e[start if role == "start" else end] = 1
        pols.append((np.asarray(pol, dtype=object)[..., None] * e) % p)
        flavours.append(np.broadcast_to(e, (samples.n, nf)).copy())
    return fp.explicit_samples(legs, moms, pols, {}, flavours)


def diagonal_reduction(
    model: Model,
    reference: Model,
    functional: LocalFunctional,
    reference_functional: LocalFunctional,
    scalars: Mapping[str, int],
    families: Sequence[Mapping[str, int]],
    *,
    bosonic: str = "sum",
    dimension: int = 4,
    samples: int = 2,
    seed: int = 0,
    salt: int = 9,
) -> FlavourCheck:
    """``functional`` of ``model`` on diagonal flavour matrices against ``reference_functional`` of the
    one-generation ``reference`` (module docstring). ``scalars``: values of every non-matrix parameter (both
    models); ``families``: ``N_f`` mappings ``{matrix: value}``; ``bosonic``: ``"sum"`` or ``"flavour"`` (classes
    without flavoured legs)."""
    if bosonic not in ("sum", "flavour"):
        raise ValueError("bosonic is 'sum' or 'flavour'")
    if len(families) != model.generations:
        raise ValueError(f"{model.generations} families needed")
    zero = [{k: 0 for k in fam} for fam in families]
    fpn = Fingerprinter(model, dimension=dimension, seed=seed, values=diagonal_values(model, scalars, families))
    fpn0 = Fingerprinter(model, dimension=dimension, seed=seed, values=diagonal_values(model, scalars, zero))
    fp1 = [
        Fingerprinter(reference, dimension=dimension, seed=seed, values=_family_values(reference, scalars, fam))
        for fam in families
    ]
    fp10 = Fingerprinter(reference, dimension=dimension, seed=seed, values=_family_values(reference, scalars, zero[0]))
    p = fpn.field.p
    out = FlavourCheck(0, 0)
    for cls in checked_classes(model, [functional, reference_functional]):
        flavoured = any(flavour_role(model, n) for n in cls)
        smp = fp1[0].samples(list(cls), samples, salt=salt)
        ok, nonzero = True, False
        if flavoured:
            for k in range(len(families)):
                got = fpn.functional(functional, embedded_samples(fpn, smp, k, k)) % p
                want = fp1[k].functional(reference_functional, smp) % p
                mixed = fpn.functional(functional, embedded_samples(fpn, smp, k, (k + 1) % len(families))) % p
                ok &= np.array_equal(got, want) and not np.any(mixed)
                nonzero |= bool(np.any(got))
        else:
            embedded = embedded_samples(fpn, smp, 0, 0)
            got = fpn.functional(functional, embedded).astype(object)
            want = sum(fp.functional(reference_functional, smp).astype(object) for fp in fp1)
            if bosonic == "flavour":
                got = got - fpn0.functional(functional, embedded_samples(fpn0, smp, 0, 0)).astype(object)
                want = want - len(families) * fp10.functional(reference_functional, smp).astype(object)
            ok = np.array_equal(np.asarray(got % p), np.asarray(want % p))
            nonzero = bool(np.any(np.asarray(got % p)))
        out.classes += 1
        out.nonzero += nonzero
        if not ok:
            out.failed.append(cls)
    return out
