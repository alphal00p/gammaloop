"""Write the frozen order-2 insertion model of the one-family Standard Model: the provenance of
`sm_one_family_bmhv_bstar_insertions.json` (test support of `crates/gammalooprs/tests/uv_bmhv_sm_slice.rs`).

The Python writer of the package at commit 85a68ac6a, `output.insertion_model`, applied to the order
store of its one-family one-loop run (target order 1). Usage:

    PYTHONPATH=python/hepkit_renorm python write_insertion_model.py <store.json> <out.json>

Prints the sha256 of the input store and of the written file, and the vertex-rule count per operator.
"""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

from hepkit_renorm import builtin_model
from hepkit_renorm.matching import feynman_gauge
from hepkit_renorm.output import WriterOptions, insertion_model
from hepkit_renorm.store import OrderStore


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    store_path, out = Path(sys.argv[1]), Path(sys.argv[2])
    model = builtin_model("sm_one_family")
    store = OrderStore.from_json(model, store_path.read_text())
    options = WriterOptions(schema="v2", substitutions=feynman_gauge(model))
    written = insertion_model(model, store, options)
    path = written.write(out)
    loaded = written.load()
    data = json.loads(Path(path).read_text())
    ops = Counter(
        (v.get("operator", ""), v.get("role"), v.get("loop_order"))
        for v in data["vertex_rules"]
    )
    print(
        json.dumps(
            {
                "store": str(store_path),
                "store_sha256": sha256(store_path),
                "written": str(path),
                "written_sha256": sha256(Path(path)),
                "name": data.get("name"),
                "vertex_rules": len(data["vertex_rules"]),
                "loaded_vertex_rules": len(loaded.vertex_rules),
                "by_operator": {
                    f"{k[0]}|{k[1]}|{k[2]}": n for k, n in sorted(ops.items())
                },
                "store_entries": [e.name for e in store],
            },
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
