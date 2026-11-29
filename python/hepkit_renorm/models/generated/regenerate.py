"""Regenerate the renormalised models of this directory (FeynKit model format version 2).

    cd python/hepkit_renorm
    SYMBOLICA_LICENSE=... python models/generated/regenerate.py WORK [-j 56] [--only sm_one_family|sm]

``WORK`` (outside the repository, for example under ``/common/build-cache``) receives the run directories
``WORK/sm_one_family`` and ``WORK/sm`` with their per-graph caches; a rerun with the same ``WORK`` is warm. The
one-family run takes about 20 min cold on 48 workers, the three-family run (general and mass basis) about 1.5 h cold
on 56 workers. The files copied here:

* ``sm_one_family_bmhv.json``: ``python -m hepkit_renorm sm_one_family --schema v2``, the renormalised one-family
  model;
* ``sm_bmhv.json``, ``sm_bmhv_mass_basis.json``: ``python -m hepkit_renorm sm --schema v2 --mass-basis``, the
  renormalised three-family model with general complex Yukawa matrices and its mass-basis restriction (CKM).

Every run checks its results (the run report lists the checks); the script stops if a run fails.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from hepkit_renorm.driver import RunOptions, renormalise

HERE = Path(__file__).resolve().parent
FILES = {
    "sm_one_family": {"sm_one_family_renormalised.json": "sm_one_family_bmhv.json"},
    "sm": {"sm_renormalised.json": "sm_bmhv.json", "sm_renormalised_mass_basis.json": "sm_bmhv_mass_basis.json"},
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("work", type=Path, help="work directory (runs and caches)")
    parser.add_argument("-j", "--processes", type=int, default=48)
    parser.add_argument("--only", choices=sorted(FILES), action="append", help="regenerate only these models")
    args = parser.parse_args()
    for spec in args.only or list(FILES):
        out = args.work / spec
        options = RunOptions(output=out, cache=out / "graph_cache", processes=args.processes, schema="v2",
                             mass_basis=spec == "sm")
        result = renormalise(spec, options)
        if not result.report.passed:
            raise SystemExit(f"the run of {spec} failed; see {out}/run_report.txt")
        for produced, shipped in FILES[spec].items():
            shutil.copyfile(out / produced, HERE / shipped)
            print(f"{HERE / shipped} <- {out / produced}")


if __name__ == "__main__":
    main()
