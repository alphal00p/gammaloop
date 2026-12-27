"""Find a model, read parameter labels and retain the requested UFO source metadata."""

import json
import os
from fractions import Fraction
from pathlib import Path

from ufo_model_loader.common import DATA_PATH


def quantum_token(particle, field):
    value = particle.get(field)
    if isinstance(value, str):
        # The upstream JSON-file importer accepts Python's exact fraction strings.
        try:
            value = str(Fraction(value))
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(
                f"invalid model JSON field '{field}' for particle '{particle['name']}': {exc}"
            ) from exc
    return json.dumps(value)


def resolve_model_path(input_model_path):
    """Return the path to hand to the loader and, for a model file, its text."""
    # Match the loader's lookup order and its choice between a file and a UFO directory.
    path = input_model_path
    if not os.path.isabs(path):
        path = os.path.abspath(path)
        if not os.path.exists(path):
            path = os.path.abspath(os.path.join(DATA_PATH, "models", input_model_path))
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    if not path.upper().endswith(".JSON"):
        return path, None
    with open(path, encoding="utf-8") as source:
        return path, source.read()


def model_metadata(model_path, json_text):
    if json_text is not None:
        definition = json.loads(json_text)
        return (
            [
                (
                    parameter["name"],
                    (
                        parameter.get("texname"),
                        parameter.get("typstname"),
                        parameter.get("mathmlname"),
                    ),
                )
                for parameter in definition["parameters"]
            ],
            None,
            {
                particle["name"]: tuple(
                    quantum_token(particle, field)
                    for field in ("charge", "y_charge", "y_charge_right")
                )
                for particle in definition["particles"]
            },
        )

    from ufo_model_loader.raw import imported_ufo_module

    # The loader isolates same-name UFO imports. Retain this source module so
    # metadata never comes from a different module restored in sys.modules.
    # Context cleanup runs before the Rust caller registers symbolic printers.
    with imported_ufo_module(Path(model_path)) as model:
        return (
            [
                (
                    parameter.name,
                    (
                        getattr(parameter, "texname", None),
                        getattr(parameter, "typstname", None),
                        getattr(parameter, "mathmlname", None),
                    ),
                )
                for parameter in [
                    *model.all_parameters,
                    *getattr(model, "all_CTparameters", ()),
                ]
            ],
            model,
            None,
        )
