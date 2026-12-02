"""Test support: the one resolver of the internal parameters of a written model file.

A model written with ``WriterOptions.coefficient_parameters`` (and, in general, any written model) has internal
parameters whose ``expression`` refers to other parameters: the coefficient parameters ``C<l>__<alpha>__<key>...``
refer to the external parameters, to named constants and to flavour invariants ``F__...``, which refer to the
entries of the flavour matrices, which refer to their real and imaginary parts. Every test that reads the couplings of
a written file resolves them here, by topological substitution of the definitions of the file itself (never through
the writer's code paths):

* :func:`internal_records` and :func:`dependencies`: the internal parameters and the names each expression uses;
  :func:`dependency_order` orders them so that every parameter comes after the ones it uses, and refuses an undeclared
  name, a regularisation symbol (``eps``, ``eta``, ``d``, ``dh``, ``mu``) inside a parameter, and a cycle;
* :func:`resolve`: the value of every parameter as a package expression, from values of the external parameters
  (package symbols or exact numbers) and of the named constants; ``cc__<name>`` is the complex conjugate (exact: the
  external parameters are real, the complex numbers are conjugated exactly); internal overrides replace a definition
  (the parameter card's internal overrides);
* :func:`ufo_value`: one UFO expression string (a coupling, a Laurent term) in the resolved values;
  ``complexconjugate(...)`` of any sub-expression is read exactly.

UFO strings are parsed with :func:`written_model_support.parse_ufo` (identifiers prefixed; ``1𝑖`` is ``I``, ``𝜋``
is ``pi``).
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping

from symbolica import AtomType, Expression
from written_model_support import parse_ufo

from hepkit_renorm import tensors as tn
from hepkit_renorm.groups import complex_rational

REGULARISATION_KEYS = ("epsilon", "evanescent_tag", "dimension", "hat_dimension", "renormalization_scale")
"""Keys of the ``regularization`` block whose values are symbols that no parameter may contain."""

_PREFIX = "ufoR_"
_IDENT = re.compile(r"(?<![\w:])([A-Za-z_]\w*)(?=\s*(\()?)")
_FUNCTIONS = {"complexconjugate"}
_BUILTINS = {"pi", "I"}


def internal_records(doc: Mapping) -> dict[str, dict]:
    """The internal parameters of a written document (``ZERO`` excluded), by name, in file order."""
    return {p["name"]: p for p in doc["parameters"] if p["nature"] == "internal" and p["name"] != "ZERO"}


def names_in(text: str) -> set[str]:
    """The identifiers of a UFO expression that are not functions (``complexconjugate``) or builtins."""
    out = set()
    for m in _IDENT.finditer(text):
        name, call = m.group(1), m.group(2)
        if call and name in _FUNCTIONS:
            continue
        if name in _BUILTINS:
            continue
        out.add(name)
    return out


def regularisation_symbols(doc: Mapping) -> set[str]:
    reg = doc.get("regularization", {})
    return {reg[k] for k in REGULARISATION_KEYS if reg.get(k)}


def dependencies(doc: Mapping) -> dict[str, set[str]]:
    """Internal parameter -> the parameter names its expression uses (empty for a value without expression)."""
    return {
        name: names_in(rec["expression"]) if rec.get("expression") else set()
        for name, rec in internal_records(doc).items()
    }


def dependency_order(doc: Mapping) -> list[str]:
    """The internal parameters, each after every parameter it uses. Raises ``ValueError`` for a name that is not a
    parameter of the file, for a regularisation symbol inside a parameter, and for a cycle (naming the parameters)."""
    declared = {p["name"] for p in doc["parameters"]}
    forbidden = regularisation_symbols(doc)
    deps = dependencies(doc)
    for name, used in deps.items():
        bad = used & forbidden
        if bad:
            raise ValueError(f"parameter {name} contains the regularisation symbols {sorted(bad)}")
        unknown = used - declared
        if unknown:
            raise ValueError(f"parameter {name} uses undeclared names {sorted(unknown)}")
    order: list[str] = []
    done: set[str] = {p["name"] for p in doc["parameters"]} - set(deps)
    pending = dict(deps)
    while pending:
        ready = [n for n, used in pending.items() if used <= done]
        if not ready:
            raise ValueError(f"cyclic parameter definitions among {sorted(pending)[:10]}")
        for n in ready:
            order.append(n)
            done.add(n)
            del pending[n]
    return order


def conjugate(expr: Expression, conjugates: Mapping[str, Expression] | None = None) -> Expression:
    """The exact complex conjugate of an expression of real symbols and exact complex numbers; ``conjugates`` maps
    the Symbolica names of symbols that are not real to their conjugates."""
    t = expr.get_type()
    if t == AtomType.Num:
        re_, im = complex_rational(expr)
        return Expression.num(re_.numerator) / re_.denominator - tn.I * Expression.num(im.numerator) / im.denominator
    if t == AtomType.Var:
        if conjugates and expr.get_name() in conjugates:
            return conjugates[expr.get_name()]
        return expr
    if t == AtomType.Add:
        return sum((conjugate(a, conjugates) for a in expr), Expression.num(0))
    if t == AtomType.Mul:
        out = Expression.num(1)
        for a in expr:
            out = out * conjugate(a, conjugates)
        return out
    if t == AtomType.Pow:
        base, ex = list(expr)
        return conjugate(base, conjugates) ** ex
    raise ValueError(f"cannot conjugate {expr}")


def ufo_value(text: str, values: Mapping[str, Expression]) -> Expression:
    """A UFO expression string as a package expression: every identifier from ``values`` (``pi`` and ``I`` built
    in), ``complexconjugate(x)`` the exact conjugate of ``x``."""

    def conv(e: Expression) -> Expression:
        t = e.get_type()
        if t == AtomType.Num:
            return e
        if t == AtomType.Var:
            name = e.get_name().split("::")[-1][len(_PREFIX) :]
            if name == "I":
                return tn.I
            if name == "pi":
                return Expression.PI
            return values[name]
        if t == AtomType.Fn:
            name = e.get_name().split("::")[-1][len(_PREFIX) :]
            if name != "complexconjugate":
                raise ValueError(f"unexpected function {name} in {text}")
            (arg,) = list(e)
            return conjugate(conv(arg).expand())
        if t == AtomType.Pow:
            base, ex = list(e)
            return conv(base) ** conv(ex)
        if t in (AtomType.Add, AtomType.Mul):
            out = Expression.num(0 if t == AtomType.Add else 1)
            for a in e:
                out = out + conv(a) if t == AtomType.Add else out * conv(a)
            return out
        raise ValueError(f"unexpected {e} in {text}")

    return conv(parse_ufo(text))


def resolve(
    doc: Mapping,
    externals: Mapping[str, Expression],
    *,
    overrides: Mapping[str, Expression] | None = None,
    constants: Mapping[str, Expression] | None = None,
) -> dict[str, Expression]:
    """Every parameter of a written document as a package expression (with ``cc__<name>`` its conjugate):
    ``externals`` gives the external parameters (real: package symbols or exact numbers), ``constants`` the internal
    parameters with a value and no expression (named constants; default: a value from the file is refused, a test
    must name it), ``overrides`` replaces the definition of internal parameters. The others are substituted in
    :func:`dependency_order`."""
    overrides = dict(overrides or {})
    values: dict[str, Expression] = {}
    for name, value in externals.items():
        values[name] = value
        values[f"cc__{name}"] = conjugate(value.expand())
    records = internal_records(doc)
    for name in dependency_order(doc):
        rec = records[name]
        if name in overrides:
            value = overrides[name]
        elif rec.get("expression") is None:
            if constants is None or name not in constants:
                raise KeyError(f"the internal parameter {name} has a value and no expression: pass it in constants")
            value = constants[name]
        else:
            value = ufo_value(rec["expression"], values)
        value = value.expand()
        values[name] = value
        values[f"cc__{name}"] = conjugate(value)
    return values


def symbols_of_texts(texts: Iterable[str]) -> set[str]:
    """The identifiers used by UFO expression strings (functions and builtins excluded)."""
    out: set[str] = set()
    for t in texts:
        out |= names_in(t)
    return out
