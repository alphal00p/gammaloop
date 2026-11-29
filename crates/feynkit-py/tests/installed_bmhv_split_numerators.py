"""Split vertex numerators through Idenso's BMHV scheme, with the installed HepKIT module.

Every vertex rule of the version-2 example model and of the shipped renormalised
one-family model (``python/hepkit_renorm/models/generated``) is generated as a
single-vertex tree with split Lorentz spaces; its numerator, which carries the
embedding tensors ``spenso::PiBar`` / ``spenso::PiHat`` for barred and hatted leg
indices, is simplified with ``gamma_scheme="bmhv"``. Every spinor word of the result
must be canonical (barred gammas, hatted gammas, at most one gamma5 or projector, no
full gamma in a word that needs the scheme, no unevaluated trace), and the result
must be a fixed point of the scheme.

Run from the repository root against an environment with the Community host
installed: ``python crates/feynkit-py/tests/installed_bmhv_split_numerators.py``.
"""

import json
import re
import time
from pathlib import Path

from symbolica import S
from symbolica.community import hepkit as hep

ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "crates/feynkit-model/tests/fixtures/schema_v2_example.json"
SHIPPED = ROOT / "python/hepkit_renorm/models/generated/sm_one_family_bmhv.json"
NO_FILTERS = {
    "self_energy": None,
    "tadpoles": None,
    "zero_snails": None,
    "progress": None,
}


def plain(expression) -> str:
    """The canonical string without symbol attributes."""
    return re.sub(r"::\{[^}]*\}::", "::", expression.to_canonical_string())


def arguments(text: str, start: int) -> tuple[list[str], int]:
    """The top-level arguments of the call whose opening parenthesis is at ``start``."""
    depth, current, out = 0, [], []
    for position in range(start, len(text)):
        char = text[position]
        if char == "(":
            depth += 1
            if depth == 1:
                continue
        elif char == ")":
            depth -= 1
            if depth == 0:
                out.append("".join(current))
                return out, position
        elif char == "," and depth == 1:
            out.append("".join(current))
            current = []
            continue
        current.append(char)
    raise ValueError(f"unbalanced call in {text}")


def rank(factor: str, full: str, hat: str) -> int:
    """0 barred, 1 hatted, 2 full gamma, 3 gamma5 or projector."""
    if factor.startswith(("spenso::gamma5(", "spenso::projp(", "spenso::projm(")):
        return 3
    assert factor.startswith("spenso::gamma("), factor
    slot = arguments(factor, factor.index("("))[0][2]
    if f"mink({hat}" in slot:
        return 1
    if f"mink({full}" in slot:
        return 2
    assert "mink(4" in slot, factor
    return 0


def assert_canonical(text: str, full: str, hat: str) -> None:
    assert "spenso::trace(spenso::bis(" not in text, (
        text
    )  # colour traces (d-symbols) may stay
    for match in re.finditer(r"spenso::chain\(", text):
        factors = arguments(text, match.end() - 1)[0]
        if not factors[0].startswith("spenso::bis("):
            continue  # a colour chain
        ranks = [rank(factor, full, hat) for factor in factors[2:]]
        if 3 in ranks or any(r < 2 for r in ranks):
            assert 2 not in ranks, text
            assert ranks == sorted(ranks), text
            assert ranks.count(3) <= 1, text


def check_model(path: Path, sample: int | None = None) -> dict[str, int]:
    definition = json.loads(path.read_text())
    model = hep.Model.from_json(path.read_text())
    regularization = definition["regularization"]
    full, hat = (
        f"UFO::{regularization['dimension']}",
        f"UFO::{regularization['hat_dimension']}",
    )
    bmhv = {
        "gamma_scheme": "bmhv",
        "bmhv_dimension": S(full),
        "bmhv_hat_dimension": S(hat),
        "epsilon": True,
    }
    particles = {p["name"]: p for p in definition["particles"]}
    groups = {}
    for rule in definition["vertex_rules"]:
        groups.setdefault(
            (
                tuple(rule["particles"]),
                rule.get("loop_order", 0),
                rule.get("role", "tree"),
            ),
            [],
        ).append(rule["name"])
    keys = sorted(groups)[:sample] if sample is not None else sorted(groups)
    counts = {"groups": 0, "vertices": 0, "embedded": 0, "hatted": 0}
    for names, loop_order, role in keys:
        incoming = [n for n in names if particles[n]["pdg_code"] > 0]
        outgoing = [
            particles[n]["antiname"] for n in names if particles[n]["pdg_code"] < 0
        ]
        diagrams = model.process(incoming, outgoing).generate_diagrams(
            loops=0,
            max_vertices=1,
            total_loop_order=loop_order,
            lorentz_spaces="split",
            role_counts={"breaking": (1, 1) if role == "breaking" else (0, 0)},
            **NO_FILTERS,
        )
        counts["groups"] += 1
        for diagram in diagrams:
            if (
                len(diagram.vertices) != 1
                or diagram.vertices[0].interaction
                not in groups[(names, loop_order, role)]
            ):
                continue
            numerator = diagram.vertices[0].numerator_expression()
            text = plain(numerator)
            counts["embedded"] += "spenso::PiBar(" in text or "spenso::PiHat(" in text
            counts["hatted"] += f"mink({hat}" in text
            simplified = numerator.simplify_algebra(**bmhv)
            assert_canonical(plain(simplified), full, hat)
            assert simplified.simplify_algebra(**bmhv) == simplified, plain(simplified)
            counts["vertices"] += 1
    return counts


start = time.perf_counter()
example = check_model(EXAMPLE)
assert (
    example["vertices"] == example["groups"] == 7
    and example["embedded"] > 0
    and example["hatted"] > 0
), example
shipped = check_model(SHIPPED)
assert (
    shipped["vertices"] > 600 and shipped["embedded"] > 0 and shipped["hatted"] > 0
), shipped
print(f"example {example}, shipped {shipped}, {time.perf_counter() - start:.1f} s")
print("installed BMHV split-numerator checks passed")
