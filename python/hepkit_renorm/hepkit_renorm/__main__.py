"""Command line: ``python -m hepkit_renorm SPEC [options]`` runs :func:`hepkit_renorm.driver.renormalise`.

``SPEC`` is a specification file (``.toml``) or the name of a built-in specification (``sm_one_family``: the
Standard Model with one family, the report; ``sm``: three families with general complex Yukawa matrices;
``toy_flavour``: a two-generation U(1) toy). The outputs (tree-level and renormalised model files, the order store,
the order data, ``run_report.json`` / ``run_report.txt`` and ``<name>_summary.txt``; with ``--mass-basis`` also the
models in the mass basis; with ``--target`` above the order the insertion model of the next order and the run
manifest) are written to ``--output``. The exit status is 0 when the run finished and every check passed, 1 when a
check failed, 2 when the run stopped with an error (the report and ``run_manifest.json`` say where: also a refused
class, a class selection that lacks a class a step needs, an undetermined constant) or the options were refused
before any computation (a loop back-end named by ``--loop-backend`` that is not registered, ``--gammaloop`` with a
back-end other than ``gammaloop``, an order the loop back-end does not reach, an order ``>= 2`` without
``--classes``, ``--resume`` in a directory of another run), 3 when the run stopped on purpose at the end of the scope
of its class selection (``"through": "readouts"``; partial results).

The order loop (:mod:`hepkit_renorm.driver`, module docstring): ``--order l`` and ``--target T`` (default ``l``;
``T > l`` writes the bookkeeping-B* remainders to the depth ``T - l`` and the insertion model), ``--bookkeeping``,
``--classes`` (the class selection of every order ``>= 2``: ``all`` or a JSON file), ``--start-store`` (an order store
of an earlier run), ``--resume`` (continue the run of the manifest in ``--output``), ``--coefficient-parameters``,
``--fit-dimensions``, ``--fit-check-dimension`` (the fingerprint dimensions of the remainder fits and of their
verification, never one of the fit dimensions; recorded in the manifest and, per class, in the store),
``--no-fit-verification`` (fits only: the store records them "fitted, not verified") and ``--insert-unverified``
(insert such remainders all the same; recorded).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

from .driver import MAX_ORDER, LOOP_BACKEND_NAMES, OrderNotSupported, RunOptions, RunOptionsError, renormalise


def _dimensions(text: str) -> tuple[int, ...]:
    """``--fit-dimensions``: comma-separated fingerprint dimensions, each an integer >= 5 (above the four
    dimensions of the physical subspace), none twice."""
    try:
        dims = tuple(int(x) for x in text.split(","))
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"comma-separated integers, got {text!r}") from exc
    if not dims or any(d < 5 for d in dims) or len(set(dims)) != len(dims):
        raise argparse.ArgumentTypeError(f"distinct dimensions >= 5, got {text!r}")
    return dims


def _dimension(text: str) -> int:
    """``--fit-check-dimension``: one fingerprint dimension, an integer >= 5."""
    try:
        d = int(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"an integer, got {text!r}") from exc
    if d < 5:
        raise argparse.ArgumentTypeError(f"a dimension >= 5, got {text!r}")
    return d


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m hepkit_renorm", description=__doc__.split("\n\n")[0])
    ap.add_argument("spec", help="specification file (.toml) or built-in model name (e.g. sm_one_family)")
    ap.add_argument("-o", "--output", default="renormalised", help="output directory (default: ./renormalised)")
    ap.add_argument(
        "-l",
        "--order",
        type=int,
        default=1,
        help=f"loop order of the run (default 1; at most {MAX_ORDER}; an order >= 2 needs a loop back-end whose "
        "capabilities reach it and --classes)",
    )
    ap.add_argument(
        "--target",
        type=int,
        default=None,
        help="target order T >= --order (default: the order): the B* remainders of every order l < T are written to "
        "the depth T - l, and the insertion model of the next order",
    )
    ap.add_argument(
        "--bookkeeping",
        choices=("B", "A"),
        default="B",
        help="B (the bookkeeping B*, default) or A (needs a back-end with exact finite parts at orders >= 2)",
    )
    ap.add_argument(
        "--classes",
        default=None,
        metavar="all|FILE",
        help="class selection of every order >= 2: 'all' or a JSON file (hepkit_renorm.driver, 'Class selection'); "
        "required for such orders",
    )
    ap.add_argument(
        "--fit-dimensions",
        type=_dimensions,
        default=None,
        metavar="D[,D...]",
        help="fingerprint dimensions of the remainder fits and of the order-l >= 2 fits (default: those of "
        "hepkit_renorm.matching.FIT_DIMENSIONS, 6,8,10; each fit is verified two dimensions above them)",
    )
    ap.add_argument(
        "--fit-check-dimension",
        type=_dimension,
        default=None,
        metavar="D",
        help="the dimension in which those fits are verified on independent samples, besides their own (default: two "
        "above the highest fit dimension; never one of the fit dimensions: a part that vanishes only there would go "
        "unseen; the one-loop back-end is many times slower in D = 8 than in D = 6)",
    )
    ap.add_argument(
        "--no-fit-verification",
        action="store_true",
        help="make the fits in --fit-dimensions only and verify none of them: the store records every remainder class "
        "as 'fitted, not verified', which the next order refuses to insert without --insert-unverified",
    )
    ap.add_argument(
        "--insert-unverified",
        action="store_true",
        help="insert remainders whose fits are recorded 'fitted, not verified' or not recorded at all (recorded in the "
        "manifest and the run report; never for a production result)",
    )
    ap.add_argument(
        "--insert-unchecked",
        action="store_true",
        help="insert a start store that does not record the failed checks and the C10 result of its orders (recorded "
        "in the manifest; a store written by this driver records both)",
    )
    ap.add_argument(
        "--gammaloop-wall-limits",
        default=None,
        metavar="FILE",
        help="JSON object {class: seconds}, a class its field names separated by blanks in the leg order of the "
        "model's class list: per-class wall limits of the loop back-end gammaloop (an unknown class is refused)",
    )
    ap.add_argument("--start-store", default=None, metavar="FILE", help="start from the order store of an earlier run")
    ap.add_argument(
        "--resume",
        action="store_true",
        help="continue the run whose manifest is in --output (the same run; the graph values come from the cache)",
    )
    ap.add_argument(
        "--coefficient-parameters",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="write the models in the internal-parameter form (default: on when --target > 1 or --order >= 2)",
    )
    ap.add_argument(
        "-j",
        "--processes",
        type=int,
        default=os.cpu_count() or 1,
        help="worker processes for the graph evaluation (default: all cores)",
    )
    ap.add_argument("--cache", default=None, help="per-graph cache directory (default: <output>/graph_cache)")
    ap.add_argument("--no-cache", action="store_true", help="do not cache graph values")
    ap.add_argument(
        "--normalisation",
        choices=("full", "minimal"),
        default="full",
        help="normalisation conditions of the restoring counterterm (default: full)",
    )
    ap.add_argument(
        "--fermion-kinetic", action="store_true", help="representative with fermion kinetic restoring counterterms"
    )
    ap.add_argument("--no-fallback", action="store_true", help="do not relax a normalisation condition")
    ap.add_argument(
        "--no-pole-identity",
        action="store_true",
        help="skip the check of the ghost-number-1 poles (the most expensive loop pass; order 1 only: refused at "
        "orders >= 2, where nothing else asserts the pole identity)",
    )
    ap.add_argument("--cohomology", action="store_true", help="also compute the cohomology dimension of b (slow)")
    ap.add_argument("--schema", choices=("v1", "v2"), default="v1", help="schema of the written models")
    ap.add_argument("--seed", type=int, default=0, help="seed of every random choice (default 0)")
    ap.add_argument("--name", default=None, help="base name of the output files (default: the model name)")
    ap.add_argument(
        "--mass-basis",
        action="store_true",
        help="also write the models with the flavour matrices in the mass basis (e.g. y_u, y_e diagonal, "
        "y_d = V_CKM diag; models with flavour matrices only)",
    )
    ap.add_argument(
        "--reference",
        default=None,
        help="output directory of a finished run of the same specification with one generation: check "
        "the results on diagonal flavour matrices against it (models with flavour matrices only)",
    )
    ap.add_argument(
        "--loop-backend",
        choices=LOOP_BACKEND_NAMES,
        default="python",
        help="loop back-end of the graph evaluation (default: python, the package's one-loop back-end; "
        "gammaloop: GammaLoop's UV forest by the direct method, order 1 with target 1; refused while no module "
        "registers a back-end under that name)",
    )
    ap.add_argument(
        "--gammaloop",
        default=None,
        metavar="BINARY",
        help="GammaLoop command-line binary of the loop back-end gammaloop",
    )
    ap.add_argument("-q", "--quiet", action="store_true", help="no progress lines")
    args = ap.parse_args(argv)
    start = time.time()

    def log(text: str) -> None:
        print(f"[{time.time() - start:8.1f} s] {text}", flush=True)

    opts = RunOptions(
        output=args.output,
        order=args.order,
        cache=False if args.no_cache else args.cache,
        processes=args.processes,
        normalisation=args.normalisation,
        fermion_kinetic=args.fermion_kinetic,
        fallback=not args.no_fallback,
        pole_identity=not args.no_pole_identity,
        cohomology=args.cohomology,
        schema=args.schema,
        seed=args.seed,
        name=args.name,
        mass_basis=args.mass_basis,
        reference=args.reference,
        loop_backend=args.loop_backend,
        gammaloop=args.gammaloop,
        log=None if args.quiet else log,
        target=args.target,
        bookkeeping=args.bookkeeping,
        classes=args.classes,
        coefficient_parameters=args.coefficient_parameters,
        start_store=args.start_store,
        resume=args.resume,
        fit_dimensions=args.fit_dimensions,
        fit_check_dimension=args.fit_check_dimension,
        fit_verification=not args.no_fit_verification,
        insert_unverified=args.insert_unverified,
        insert_unchecked=args.insert_unchecked,
        gammaloop_wall_limits=None
        if args.gammaloop_wall_limits is None
        else json.loads(open(args.gammaloop_wall_limits).read()),
    )
    try:
        result = renormalise(args.spec, opts)
    except (OrderNotSupported, RunOptionsError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:  # noqa: BLE001 -- any failure: the report is written, say where it is
        print(f"error: {type(exc).__name__}: {exc}\nsee {os.path.join(args.output, 'run_report.txt')}", file=sys.stderr)
        return 2
    print(result.report.text())
    if result.report.status == "partial":
        return 3
    return 0 if result.report.passed else 1


if __name__ == "__main__":
    sys.exit(main())
