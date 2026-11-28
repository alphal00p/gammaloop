"""Flavour: matrix-valued parameters, flavour structures (words in the matrices) and spurion covariance.

With ``generations = N_f > 1`` every flavoured multiplet ``f`` has a flavour slot and the flavour matrices of the
specification (:class:`~hepkit_renorm.spec.FlavourMatrix`) are ``N_f x N_f`` matrices ``y`` with a *row* multiplet
(first index, the barred fermion of its Yukawa terms) and a *column* multiplet (second index). Flavour stays
symbolic everywhere except in fingerprints (where the matrices are random sample data,
:mod:`hepkit_renorm.fingerprint`) and in the model writer (components): this module is the vocabulary of that
symbolic flavour layer. Nothing in it is specific to the Standard Model.

Letters, words, structures
--------------------------
* A *letter* is ``(y, False)`` (the matrix ``y``, a map from the flavour space of ``y.column`` to that of ``y.row``)
  or ``(y, True)`` (``y^dagger``, from ``row`` to ``column``). In an expression, the letter ``y`` between the labels
  ``(a, b)`` is ``y(a, b)`` and ``y^dagger`` between ``(a, b)`` is ``conj(y(b, a))``.
* A *word* is a tuple of letters that can be multiplied as matrices: ``W = L_1 L_2 ... L_k`` from the space of
  ``start`` (rows of ``L_1``) to the space of ``end`` (columns of ``L_k``). The empty word is the identity
  (``delta``) of one space. Its conjugate is ``W^dagger = L_k^dagger ... L_1^dagger``.
* A *trace* is a cyclic class of closed words (``start == end``), represented by its smallest rotation.
* A :class:`Structure` is a flavour tensor with open indices: a product of *chains* ``(i, W, j)`` (the word ``W``
  between the ``i``-th *start* label and the ``j``-th *end* label) and of traces. Start labels are the flavour
  labels of legs that transform like ``fbar`` (``fermion_bar``, ``scalar_conj``, the source of a field ``f``); end
  labels those of legs that transform like ``f`` (``fermion``, ``scalar``, the source of ``fbar``)
  (:func:`flavour_role`). Every polynomial tensor that is covariant under the spurion transformations below is a
  linear combination of structures (first fundamental theorem of invariant theory for ``GL(N_f)``).
* The *degree* of a structure is its number of letters. A closed flavour cycle requires a closed fermion line, so
  at loop order ``l`` a counterterm or breaking structure has at most ``l`` traces; its degree is bounded by the
  loop-weight grading (:class:`hepkit_renorm.parametric.ParameterSpace`, a flavour matrix has the weight of its
  Yukawa coupling).

The flavour part of a monomial or vertex function factorises: every coefficient term is ``(product of flavour
matrices, their conjugates and flavour deltas) x (flavour-free rest)`` (:func:`split_flavour`), and the flavour part
is a :class:`Structure` (:meth:`FlavourAlgebra.structure`) times ``N_f`` per closed identity loop.

Spurion covariance
------------------
For invertible ``A_f`` (one per flavoured multiplet; ``U(N_f)`` and its complexification ``GL(N_f)``, under which
the matrices and their formal conjugates transform independently): ``f -> A_f f``, ``fbar -> fbar A_f^{-1}``,
sources inversely to their fields, ``y -> A_row y A_column^{-1}`` and ``y^dagger -> A_column y^dagger A_row^{-1}``
(``conj(y) -> A_row^{-T} conj(y) A_column^T``). ``S_0``, ``Delta_1`` and every functional built from them by the
recipe are invariant (:func:`rotated_samples` transforms the fingerprint data accordingly).

Field-renormalisation convention
--------------------------------
:data:`FIELD_RENORMALISATION`: the field-renormalisation matrix ``Z_f`` of every flavoured multiplet is hermitian
(its antihermitian part is set to zero). An antihermitian ``Z_f`` is a unitary rotation of ``f``: it leaves the
kinetic and gauge terms invariant and shifts the Yukawa matrices, so it is not an independent direction of the
counterterm; without the convention the decomposition of a counterterm into field and parameter renormalisations
would not be unique. :func:`field_renormalisation_words` gives the flavour structures of ``Z_f`` (hermitian
combinations of the words from ``f`` to ``f``).
"""

from __future__ import annotations

import itertools
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property

import numpy as np
from symbolica import AtomType, Expression

from . import tensors as tn
from .spec import Model

__all__ = [
    "FIELD_RENORMALISATION",
    "FlavourAlgebra",
    "Letter",
    "Structure",
    "Word",
    "dagger",
    "factorised_evaluation",
    "field_renormalisation_words",
    "flavour_blind",
    "flavour_role",
    "rotated_samples",
    "split_flavour",
    "structure_values",
]

FIELD_RENORMALISATION = "hermitian"
"""The one place of the convention for flavoured field renormalisations: ``Z_f`` hermitian (module docstring)."""

Letter = tuple[str, bool]
"""``(matrix name, dagger)``."""

Word = tuple[Letter, ...]
_CONJ = "symbolica::conj"


def dagger(word: Word) -> Word:
    """``W^dagger``: reversed, every letter conjugated."""
    return tuple((name, not dg) for name, dg in reversed(word))


def _canonical_trace(word: Word) -> Word:
    return min(word[k:] + word[:k] for k in range(len(word)))


@dataclass(frozen=True, order=True)
class Structure:
    """A flavour tensor (module docstring): ``chains`` ``((i, W, j), ...)`` sorted by ``i``, every start and end
    label used once; ``traces`` canonical and sorted."""

    chains: tuple[tuple[int, Word, int], ...]
    traces: tuple[Word, ...] = ()

    @property
    def degree(self) -> int:
        return sum(len(w) for _, w, _ in self.chains) + sum(len(t) for t in self.traces)

    def conjugate(self) -> Structure:
        """The structure of the hermitian conjugate tensor: chain ``(i, W, j)`` becomes ``(j, W^dagger, i)`` with
        the roles of start and end labels exchanged (the conjugate of ``fbar_i T_ij f_j`` is
        ``fbar_j (T^dagger)_ji f_i``), traces ``Tr W -> Tr W^dagger``."""
        return Structure(
            tuple(sorted((j, dagger(w), i) for i, w, j in self.chains)),
            tuple(sorted(_canonical_trace(dagger(t)) for t in self.traces)),
        )

    def __str__(self) -> str:
        def word(w: Word) -> str:
            return " ".join(n + ("^dag" if dg else "") for n, dg in w) or "1"

        parts = [f"[{word(w)}]_({i},{j})" for i, w, j in self.chains] + [f"Tr({word(t)})" for t in self.traces]
        return " ".join(parts) or "1"


def flavour_role(model: Model, field: str) -> str | None:
    """``"start"`` for a field with a flavour slot that transforms like ``fbar`` (``fbar``, ``phi^dagger``, the
    source of ``f``), ``"end"`` for one that transforms like ``f``, ``None`` without a flavour slot."""
    info = model.fields[field]
    if not info.slots or info.slots[-1].space.kind != "flavour":
        return None
    kind = model.fields[info.source_of].kind if info.is_source else info.kind
    like_f = kind in ("fermion", "scalar")
    if info.is_source:
        like_f = not like_f
    return "end" if like_f else "start"


def split_flavour(expr: Expression) -> list[tuple[Expression, Expression]]:
    """The terms of an expanded expression as ``(flavour factor, rest)``: the flavour factor is the product of the
    flavour-matrix heads ``y(..)``, their conjugates ``conj(y(..))`` and the flavour Kronecker deltas of a term;
    terms with equal flavour factors are collected (the rest summed), in a deterministic order."""
    groups: dict[str, list[Expression]] = {}
    for term in list(expr) if expr.get_type() == AtomType.Add else [expr]:
        if term.get_type() == AtomType.Num and term.to_canonical_string() == "0":
            continue
        flav, rest = Expression.num(1), Expression.num(1)
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if _is_flavour_factor(fa):
                flav = flav * fa
            else:
                rest = rest * fa
        groups.setdefault(flav.to_canonical_string(), [flav, Expression.num(0)])[1] += rest
    return [(f, r) for f, r in (groups[k] for k in sorted(groups))]


def _is_flavour_factor(fa: Expression) -> bool:
    base = next(iter(fa)) if fa.get_type() == AtomType.Pow else fa
    if base.get_type() != AtomType.Fn:
        return False
    if base.get_name() == _CONJ:
        base = next(iter(base))
        if base.get_type() != AtomType.Fn:
            return False
    labels = tn.labels_in(base)
    return bool(labels) and all(tn.label_space(lab) == "flavour" for lab in labels)


class FlavourAlgebra:
    """The flavour matrices of a model as typed maps between the flavour spaces of its multiplets: enumeration of
    words, traces and structures, and the translation between structures and expressions (module docstring)."""

    def __init__(self, model: Model) -> None:
        self.model = model
        self.matrices = dict(model.flavour_matrices)
        self.multiplets = model.flavoured_multiplets()

    # ------------------------------------------------------------------ typing
    def source(self, letter: Letter) -> str:
        """The multiplet of the row index of a letter (where a word starting with it starts)."""
        m = self.matrices[letter[0]]
        return m.column if letter[1] else m.row

    def target(self, letter: Letter) -> str:
        """The multiplet of the column index of a letter."""
        m = self.matrices[letter[0]]
        return m.row if letter[1] else m.column

    @cached_property
    def letters(self) -> tuple[Letter, ...]:
        return tuple((n, dg) for n in self.matrices for dg in (False, True))

    def valid(self, word: Word, start: str, end: str) -> bool:
        """True if ``word`` is a product of matrices from the space of ``start`` to that of ``end``."""
        cur = start
        for letter in word:
            if self.source(letter) != cur:
                return False
            cur = self.target(letter)
        return cur == end

    # ------------------------------------------------------------------ enumeration
    def words(self, start: str, end: str, degree: int) -> list[Word]:
        """All words with ``degree`` letters from ``start`` to ``end`` (the empty word only if ``start == end``)."""
        out: list[Word] = []

        def rec(cur: str, word: Word) -> None:
            if len(word) == degree:
                if cur == end:
                    out.append(word)
                return
            for letter in self.letters:
                if self.source(letter) == cur:
                    rec(self.target(letter), word + (letter,))

        rec(start, ())
        return out

    def traces(self, degree: int) -> list[Word]:
        """The traces of closed words with ``degree >= 1`` letters (canonical rotations, sorted)."""
        found = {_canonical_trace(w) for m in self.multiplets for w in self.words(m, m, degree)} if degree else set()
        return sorted(found)

    def structures(self, starts: Sequence[str], ends: Sequence[str], degree: int, max_traces: int) -> list[Structure]:
        """Every structure of total ``degree`` with the given start and end multiplets (one per flavour label, in
        label order) and at most ``max_traces`` traces: all pairings of starts with ends, all distributions of the
        degree over the chains and the traces. Sorted, without repetitions."""
        if len(starts) != len(ends):
            return []
        out: set[Structure] = set()
        n = len(starts)
        for perm in itertools.permutations(range(n)):
            for n_tr in range(max_traces + 1):
                for parts in _compositions(degree, n + n_tr, n):
                    chain_opts = [self.words(starts[i], ends[perm[i]], parts[i]) for i in range(n)]
                    trace_opts = [self.traces(d) for d in parts[n:]]
                    for chains in itertools.product(*chain_opts):
                        for trs in itertools.product(*trace_opts):
                            out.add(Structure(tuple((i, chains[i], perm[i]) for i in range(n)), tuple(sorted(trs))))
        return sorted(out)

    # ------------------------------------------------------------------ expressions
    def expression(self, structure: Structure, starts: Sequence[Expression], ends: Sequence[Expression]) -> Expression:
        """The tensor of a structure with the given open flavour labels (fresh internal labels)."""
        out = Expression.num(1)
        for i, word, j in structure.chains:
            out = out * self._chain(word, starts[i], ends[j])
        for word in structure.traces:
            a = tn.fresh(tn.FLAVOUR(self.model.generations))
            out = out * self._chain(word, a, a)
        return out

    def _chain(self, word: Word, a: Expression, b: Expression) -> Expression:
        if not word:
            return tn.delta(a, b)
        labels = [a] + [tn.fresh(tn.FLAVOUR(self.model.generations)) for _ in word[1:]] + [b]
        out = Expression.num(1)
        for k, (name, dg) in enumerate(word):
            y = self.model.param(name)
            out = out * (y(labels[k + 1], labels[k]).conj() if dg else y(labels[k], labels[k + 1]))
        return out

    def structure(
        self, flavour: Expression, starts: Sequence[Expression], ends: Sequence[Expression]
    ) -> tuple[Structure, int]:
        """The structure of a flavour factor (a product of flavour matrices, conjugates and flavour deltas, e.g. from
        :func:`split_flavour`) with the given open labels, and the number of closed identity loops (each a factor
        ``N_f``). Raises ``ValueError`` if the factor is not a product of chains and traces."""
        names = {self.model.param(n).get_name(): n for n in self.matrices}
        parent: dict[str, str] = {}

        def find(x: str) -> str:
            while parent.setdefault(x, x) != x:
                x = parent[x]
            return x

        edges: list[tuple[str, str, Letter]] = []
        counts: dict[str, int] = {}
        for fa in _factors(flavour):
            conj = fa.get_name() == _CONJ
            head = next(iter(fa)) if conj else fa
            labels = [x.to_canonical_string() for x in head]
            for lab in labels:
                counts[lab] = counts.get(lab, 0) + 1
                find(lab)
            if head.get_name() == tn.delta.get_name():
                parent[find(labels[0])] = find(labels[1])
            elif head.get_name() in names:
                letter = (names[head.get_name()], conj)
                row, col = labels
                edges.append((col, row, letter) if conj else (row, col, letter))
            else:
                raise ValueError(f"{fa} is not a flavour factor")
        start_keys = [x.to_canonical_string() for x in starts]
        end_keys = [x.to_canonical_string() for x in ends]
        for lab in start_keys + end_keys:
            counts[lab] = counts.get(lab, 0) + 1
            find(lab)
        bad = [k for k, c in counts.items() if c != 2]
        if bad:
            raise ValueError(f"flavour labels {bad} are not contracted exactly once")
        valence: dict[str, int] = {}
        for lab in counts:
            valence[find(lab)] = valence.get(find(lab), 0)
        for lab in start_keys + end_keys:
            valence[find(lab)] += 1
        out_edge: dict[str, tuple[str, Letter]] = {}
        for a, b, letter in edges:
            ra, rb = find(a), find(b)
            valence[ra] += 1
            valence[rb] += 1
            if ra in out_edge:
                raise ValueError("a flavour index with two outgoing matrices")
            out_edge[ra] = (rb, letter)
        if any(v not in (0, 2) for v in valence.values()):
            raise ValueError("the flavour factor is not a product of chains and traces")
        end_of = {find(k): j for j, k in enumerate(end_keys)}
        chains, used = [], set()
        for i, key in enumerate(start_keys):
            cur, word = find(key), []
            used.add(cur)
            while cur not in end_of:
                if cur not in out_edge:
                    raise ValueError(f"the chain from start label {i} does not reach an end label")
                cur, letter = out_edge[cur]
                word.append(letter)
                used.add(cur)
            chains.append((i, self._typed(tuple(word), closed=False), end_of[cur]))
        traces, loops = [], 0
        for root in sorted(set(valence) - used):
            if root in used:
                continue
            if valence[root] == 0:
                loops += 1  # delta(a, a) or a closed delta loop: N_f
                used.add(root)
                continue
            cur, word = root, []
            while True:
                used.add(cur)
                cur, letter = out_edge[cur]
                word.append(letter)
                if cur == root:
                    break
            traces.append(_canonical_trace(self._typed(tuple(word), closed=True)))
        return Structure(tuple(sorted(chains)), tuple(sorted(traces))), loops

    def _typed(self, word: Word, closed: bool) -> Word:
        for x, y in itertools.pairwise(word + (word[:1] if closed else ())):
            if self.target(x) != self.source(y):
                raise ValueError(f"ill-typed flavour word {word}")
        return word


def _factors(expr: Expression) -> Iterator[Expression]:
    for fa in list(expr) if expr.get_type() == AtomType.Mul else [expr]:
        if fa.get_type() == AtomType.Num:
            if fa.to_canonical_string() != "1":
                raise ValueError(f"a flavour factor has no numerical factor: {fa}")
            continue
        if fa.get_type() == AtomType.Pow:
            base, ex = list(fa)
            yield from [base] * int(ex.to_canonical_string())
        else:
            yield fa


def _compositions(total: int, parts: int, free: int) -> Iterator[tuple[int, ...]]:
    """Tuples of ``parts`` non-negative integers summing to ``total``; entries after the first ``free`` are >= 1
    (trace degrees)."""
    if parts == 0:
        if total == 0:
            yield ()
        return
    lo = 0 if free > 0 else 1
    for k in range(lo, total + 1):
        for rest in _compositions(total - k, parts - 1, free - 1):
            yield (k,) + rest


def field_renormalisation_words(
    algebra: FlavourAlgebra, multiplet: str, degree: int, max_traces: int
) -> list[tuple[Structure, int]]:
    """The flavour structures of the field-renormalisation matrix ``Z_f`` of degree ``degree``
    (:data:`FIELD_RENORMALISATION`): pairs ``(structure, kind)`` with ``kind = +1`` for ``(W + W^dagger)/2`` and
    ``kind = -1`` for ``i (W - W^dagger)/2`` (both hermitian matrices); a structure equal to its conjugate appears once,
    with ``+1``. One start and one end label (``fbar_i (Z_f)_ij f_j``)."""
    out: list[tuple[Structure, int]] = []
    seen: set[Structure] = set()
    for st in algebra.structures([multiplet], [multiplet], degree, max_traces):
        if st in seen:
            continue
        conj = st.conjugate()
        seen.update({st, conj})
        out.append((st, 1))
        if conj != st:
            out.append((st, -1))
    return out


def flavour_blind(fp, samples):
    """The samples without their flavour slots: legs without the flavour label, polarisations the ``rest`` of the
    flavour products (:meth:`~hepkit_renorm.fingerprint.Samples.factor`), and the flavour vectors of the legs
    (``None`` for a leg without a flavour slot). An expression without flavour labels (the ``rest`` of
    :func:`split_flavour`) is evaluated on them with :meth:`~hepkit_renorm.fingerprint.Fingerprinter.evaluate`."""
    from dataclasses import replace

    from .functional import Leg

    legs, pols, phis = [], [], []
    for j, (leg, pol) in enumerate(zip(samples.legs, samples.polarisations)):
        if flavour_role(fp.model, leg.field) is None:
            legs.append(leg)
            pols.append(pol)
            phis.append(None)
            continue
        rest, phi = samples.factor(j, fp.field.p)
        legs.append(Leg(leg.field, leg.labels[:-1], leg.momentum))
        pols.append(rest)
        phis.append(phi)
    return replace(samples, legs=tuple(legs), polarisations=tuple(pols), flavours=()), phis


def structure_values(
    algebra: FlavourAlgebra, fp, structure: Structure, samples, starts: Sequence[np.ndarray], ends: Sequence[np.ndarray]
) -> np.ndarray:
    """Values ``(n,)`` of a structure on the samples, contracted with the flavour vectors ``starts[i]`` and
    ``ends[j]`` (``(n, N_f)`` each, in the order of the structure's labels): ``prod_chains phi_i^T W phi_j x
    prod_traces Tr W`` with the per-sample matrices (the letter ``y^dagger`` is the transpose of the values of
    ``conj(y)``)."""
    p = fp.field.p
    n = samples.n
    mats: dict[Letter, np.ndarray] = {}

    def letter(lt: Letter) -> np.ndarray:
        if lt not in mats:
            v = np.asarray(fp.matrix_values(lt[0], lt[1], samples), dtype=object)
            mats[lt] = np.transpose(v, (0, 2, 1)) if lt[1] else v
        return mats[lt]

    def product(word: Word) -> np.ndarray:
        out = np.broadcast_to(np.eye(algebra.model.generations, dtype=object), (n,) + (algebra.model.generations,) * 2)
        for lt in word:
            out = np.einsum("nij,njk->nik", out, letter(lt)) % p
        return out

    total = np.ones(n, dtype=object)
    for i, word, j in structure.chains:
        w = product(word)
        total = (
            total
            * np.einsum("ni,nij,nj->n", np.asarray(starts[i], dtype=object), w, np.asarray(ends[j], dtype=object))
            % p
        )
    for word in structure.traces:
        total = total * np.einsum("nii->n", product(word)) % p
    return (total % p).astype(np.int64)


def factorised_evaluation(fp, expr: Expression, samples) -> np.ndarray:
    """The fingerprint of an expression in the labels of ``samples.legs`` evaluated with flavour factored out: each
    flavour factor of :func:`split_flavour` as a :class:`Structure` on the flavour vectors and matrices
    (:func:`structure_values`, ``N_f`` per closed identity loop), times the flavour-blind value of its rest
    (:func:`flavour_blind`). Equal to ``fp.evaluate(expr, samples)``; the reference for flavour-blind back-ends."""
    algebra = FlavourAlgebra(fp.model)
    blind, phis = flavour_blind(fp, samples)
    roles = [flavour_role(fp.model, leg.field) for leg in samples.legs]
    start_legs = [k for k, r in enumerate(roles) if r == "start"]
    end_legs = [k for k, r in enumerate(roles) if r == "end"]
    starts = [samples.legs[k].labels[-1] for k in start_legs]
    ends = [samples.legs[k].labels[-1] for k in end_legs]
    p = fp.field.p
    total = np.zeros(samples.n, dtype=np.int64)
    for flav, rest in split_flavour(expr.expand()):
        st, loops = algebra.structure(flav, starts, ends)
        fl = structure_values(algebra, fp, st, samples, [phis[k] for k in start_legs], [phis[k] for k in end_legs])
        scale = pow(fp.model.generations, loops, p)
        value = fp.evaluate(rest, blind).astype(object) * fl.astype(object) % p * scale % p
        total = ((total + value) % p).astype(np.int64)
    return total


def rotated_samples(fp, samples, rotations: Mapping[str, np.ndarray]):
    """Samples transformed by the spurion rotations ``A_f`` (module docstring; ``rotations[f]`` an invertible
    ``(N_f, N_f)`` matrix over the field, identity for absent multiplets): polarisations of legs like ``f`` become
    ``A_f e``, of legs like ``fbar`` ``A_f^{-T} e`` (flavour slot), and the per-sample flavour matrices transform as
    spurions. For a covariant functional ``F`` the fingerprint on the rotated samples equals the one on the original
    samples. Matrices fixed by the fingerprinter's ``values`` cannot be rotated (raises)."""
    from dataclasses import replace

    model, field = fp.model, fp.field
    p = field.p
    eye = np.eye(model.generations, dtype=object)
    rot = {f: np.asarray(a, dtype=object) % p for f, a in rotations.items()}
    inv = {f: _inverse(a, field) for f, a in rot.items()}
    pols, flavours = [], []
    for j, (leg, pol) in enumerate(zip(samples.legs, samples.polarisations)):
        role = flavour_role(model, leg.field)
        phi = samples.flavours[j] if j < len(samples.flavours) else None
        if role is None:
            pols.append(pol)
            flavours.append(phi)
            continue
        f = model.fields[leg.field].multiplet
        a = rot.get(f, eye) if role == "end" else inv.get(f, eye).T
        new = np.tensordot(np.asarray(pol, dtype=object), a.T, axes=([pol.ndim - 1], [0])) % p
        pols.append(new.astype(np.int64))
        flavours.append(None if phi is None else (np.asarray(phi, dtype=object) @ a.T % p).astype(np.int64))
    params = {}
    for name, m in model.flavour_matrices.items():
        for conj in (False, True) if not model.parameters[name].real else (False,):
            key = fp.matrix_key(name, conj)
            if key not in fp.per_sample_matrices:
                raise ValueError(f"the flavour matrix {key} is fixed by values and cannot be rotated")
            v = np.asarray(fp.matrix_values(name, conj, samples), dtype=object)
            if conj:
                new = np.einsum("ij,njk,kl->nil", inv.get(m.row, eye).T, v, rot.get(m.column, eye).T)
            else:
                new = np.einsum("ij,njk,kl->nil", rot.get(m.row, eye), v, inv.get(m.column, eye))
            params[key] = (new % p).astype(np.int64)
    return replace(
        samples, polarisations=tuple(pols), parameters=params, flavours=tuple(flavours) if samples.flavours else ()
    )


def _inverse(a: np.ndarray, field) -> np.ndarray:
    from . import linalg

    n = a.shape[0]
    sol = linalg.solve(
        linalg.as_field_matrix(a, field),
        linalg.as_field_matrix(np.eye(n, dtype=object), field),
        field,
        require_unique=True,
    )
    return np.asarray(sol, dtype=object)
