"""Reduction of a flavoured result to the one-family one on diagonal flavour matrices (DESIGN sec. 13, 'diagonal
Yukawas = sum of families'), by fingerprints.

The model with ``N_f`` families and the one-family model have the same fields with the same slots except the
flavour slot (last). A sample of the one-family model becomes a sample of the flavoured model by attaching the
flavour basis vector ``e_k`` to every flavoured leg (``e_start`` on legs that transform like ``fbar``, ``e_end`` on
legs like ``f``); the flavour matrices are fixed to diagonal values in the flavoured fingerprinter. Then

* with all legs on family ``k``: ``F_Nf`` equals ``F_1`` at the couplings of family ``k`` on classes with flavoured
  legs, and the sum over the families of ``F_1`` on classes without flavoured legs (closed fermion loops), provided
  ``F`` is a sum of per-family contributions (true for the one-loop breaking and the restoring counterterm, whose
  bosonic classes come from closed fermion loops only);
* with ``e_start != e_end``: zero (diagonal matrices do not mix families).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import flavour_role


def embedded_samples(fp1: Fingerprinter, fp3: Fingerprinter, samples, start: int, end: int):
    """The flavoured samples of one-family ``samples`` with ``e_start`` / ``e_end`` on the flavoured legs."""
    model = fp3.model
    nf, p = model.generations, fp3.field.p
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
    return fp3.explicit_samples(legs, moms, pols, {}, flavours)


def diagonal_values(model3, scalars: Mapping[str, int], families: Sequence[Mapping[str, int]]) -> dict[str, object]:
    """Fingerprinter values of the flavoured model: the scalars, and every flavour matrix (and its conjugate)
    diagonal with entry ``families[k][name]`` (real)."""
    out: dict[str, object] = dict(scalars)
    for name in model3.flavour_matrices:
        m = np.diag([int(f[name]) for f in families]).astype(np.int64)
        out[name] = m
        if not model3.parameters[name].real:
            out[f"conj:{name}"] = m
    return out


def compare(
    model1,
    model3,
    f1,
    f3,
    classes,
    scalars: Mapping[str, int],
    families: Sequence[Mapping[str, int]],
    *,
    samples: int = 2,
    salt: int = 9,
) -> list[tuple[str, ...]]:
    """The classes where ``f3`` on diagonal matrices differs from the family sum of ``f1`` (module docstring),
    tested with all legs on each family and with mixed families (expected zero)."""
    fp3 = Fingerprinter(model3, values=diagonal_values(model3, scalars, families))
    fp1s = [Fingerprinter(model1, values={**scalars, **fam}) for fam in families]
    p = fp3.field.p
    bad = []
    for cls in classes:
        flavoured = [flavour_role(model3, n) for n in cls]
        s1 = fp1s[0].samples(list(cls), samples, salt=salt)
        ok = True
        for k in range(len(families)):
            got = fp3.functional(f3, embedded_samples(fp1s[0], fp3, s1, k, k)) % p
            if any(flavoured):
                want = fp1s[k].functional(f1, s1) % p
            else:
                want = sum(fp.functional(f1, s1).astype(object) for fp in fp1s) % p
            ok &= np.array_equal(np.asarray(got, dtype=object), np.asarray(want, dtype=object))
            if any(flavoured):
                mixed = fp3.functional(f3, embedded_samples(fp1s[0], fp3, s1, k, (k + 1) % len(families))) % p
                ok &= not np.any(mixed)
        if not ok:
            bad.append(tuple(cls))
    return bad
