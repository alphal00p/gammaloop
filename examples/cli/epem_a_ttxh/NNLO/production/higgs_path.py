"""Scaling of the loop momenta with a fixed Higgs momentum, for distributions in this momentum.

In the usual evaluation all loop momenta of a point scale about zero until the energies of a cut add up
to the energy of the collision. Every cut then has its own Higgs momentum, and large contributions
that cancel between two cuts can end up in different bins. Here the scaling leaves the Higgs momentum
p unchanged. It starts where the massless lines are at rest and the tops have -p/2 each; this point
lies inside the energy surfaces of all cuts. All cuts of a point have the same Higgs momentum, and
the complete weight of the point fills one bin.

Close to the largest Higgs momentum, LARGEST, the tops have almost no relative momentum. The energies
then hardly change along this path, and the derivatives of cuts with a repeated propagator become
large with both signs. Above the momentum LIMIT the path therefore starts from the configuration with the Higgs
momentum LIMIT, and all momenta scale, also that of the Higgs boson. It stays above LIMIT and keeps its
direction: the sum over all momenta above LIMIT is exact, but it cannot be divided further.

GL362, GL558 and GL654 have no such common starting point: two different gluons are cut together with
the Higgs boson, and one of them always carries momentum.
"""

import json
import os
import re

import numpy as np

TOP, HIGGS, ENERGY = 173.0, 125.0, 600.0
LARGEST = (
    ((ENERGY**2 + HIGGS**2 - 4 * TOP**2) / (2 * ENERGY)) ** 2 - HIGGS**2
) ** 0.5  # Higgs momentum when the tops are at rest in their common frame
LIMIT = 160.0
AXES = [
    {"quantity": "momentum", "low": 0.0, "high": 180.0, "bins": 144},
    {"quantity": "transverse", "low": 0.0, "high": 180.0, "bins": 144},
    {"quantity": "momentum_p2", "low": 0.0, "high": 180.0, "bins": 144},
    {"quantity": "cosine", "low": -1.0, "high": 1.0, "bins": 40},
]
FIRST = np.cumsum([0] + [axis["bins"] + 2 for axis in AXES])  # first cell of every axis


def cells_of(momenta, limit=None):
    """Cells of AXES and additional factors for Higgs momenta [..., 3].

    With `limit`, the momenta are those of a path with this limit. A point above it fills the cell of |p|
    that begins at the limit, and the last cell of the transverse momentum.
    """
    transverse = np.hypot(momenta[..., 0], momenta[..., 1])
    size = np.hypot(transverse, momenta[..., 2])
    cosine = momenta[..., 2] / np.maximum(size, 1e-300)
    if limit is not None:
        above = size > limit
        size = np.where(above, limit * (1 + 1e-9), size)
        transverse = np.where(above, np.inf, transverse)
    values = {
        "momentum": (size, 1.0),
        "transverse": (transverse, 1.0),
        "momentum_p2": (size, 1.5 * cosine**2 - 0.5),
        "cosine": (cosine, 1.0),
    }
    for first, axis in zip(FIRST, AXES):
        value, factor = values[axis["quantity"]]
        cell = (value - axis["low"]) / (axis["high"] - axis["low"]) * axis["bins"]
        cell = np.clip(np.floor(cell) + 1, 0, axis["bins"] + 1).astype(int)
        yield first + cell, factor


def start_of_path(data):
    """Higgs line and loop momenta at the start of the path in units of p.

    `data` is the content of a sampler file, whose basis is used. The start is None where the cuts
    have no common one.
    """
    signatures, masses = np.array(data["S"], float), np.array(data["m"])
    index = {edge: line for line, edge in enumerate(data["edges"])}
    (higgs,) = np.flatnonzero(np.abs(masses - HIGGS) < 1)
    rows, shares = [signatures[higgs]], [1.0]
    for cut in data["cuts"]:
        for edge, sign in zip(cut["edges"][1:], cut["sign"]):
            rows.append(sign * signatures[index[edge]])
            shares.append(-0.5 if masses[index[edge]] > 0 else 0.0)
    rows, shares = np.array(rows), np.array(shares)
    # Loops that no cut fixes: massless lines at rest as far as possible.
    massless = signatures[masses == 0]
    system = np.vstack([1e6 * rows, massless, 1e-3 * np.eye(4)])
    wanted = np.concatenate([1e6 * shares, np.zeros(len(massless) + 4)])
    start = np.round(12 * np.linalg.lstsq(system, wanted, rcond=None)[0]) / 12
    return int(higgs), start if np.abs(rows @ start - shares).max() < 1e-9 else None


def split_name(sampler):
    """Parts of the names `first_higgs`, `second_higgs140`, `first_higgs170from160`, else None.

    These are the name of the ordinary sampler, the limit, and the smallest Higgs momentum.
    """
    match = re.fullmatch(r"(.*)_higgs(\d*)(?:from(\d+))?", str(sampler))
    return match and (match[1], float(match[2] or LIMIT), float(match[3] or 0))


def first_coordinate(momentum, count):
    """First coordinate of the flat phase space of a cut with `count` lines, which fixes |p|.

    See cut_coordinates in sampler.rs. It decreases from one at p = 0 to zero at LARGEST.
    """
    energy = np.hypot(np.minimum(momentum, LARGEST), HIGGS)
    mass = np.sqrt(ENERGY**2 + HIGGS**2 - 2 * ENERGY * energy)
    x = np.clip((mass - 2 * TOP) / (ENERGY - HIGGS - 2 * TOP), 0, 1)
    return 1 - (1 - x ** (1.5 * (count - 2))) ** 1.5


def restrict(data, lowest):
    """Draw only points with |p| > lowest, more of them where the tops are slow."""
    for number, item in enumerate(data["channels"]):
        if data["weights"][number] == 0:
            continue
        count = len(data["cuts"][item["cut"]]["lines"])
        end = first_coordinate(lowest, count)
        a1, b1, a2, b2 = item.get("window") or [0.0, 1.0, 0.0, 1.0]
        if a1 >= end:
            data["weights"][number] = 0.0
            continue
        # The fitted cells divide the window. Their sum up to the new end is the part of the draws
        # of this channel with |p| > lowest.
        grid = np.array(item.get("grid") or np.ones(96)).reshape(12, 8)
        part = (min(b1, end) - a1) / (b1 - a1)
        border = np.append(0, np.cumsum(grid.mean(1)) / grid.mean(1).sum())
        data["weights"][number] *= np.interp(part, np.arange(13) / 12, border)
        centers = part * (np.arange(12) + 0.5) / 12
        grid = grid[np.minimum((centers * 12).astype(int), 11)]
        item["window"] = [a1, float(min(b1, end)), a2, b2]
        # Cuts with three lines: the correction goes like 1/v^2 with the velocity v of the tops.
        if count == 3:
            position = (np.arange(12) + 0.5) / 12
            grid = grid * (1 + 0.5 * position[:, None] ** (-2 / 3))
        item["grid"] = (grid / grid.mean()).ravel().tolist()


def fixed_higgs(source, limit=LIMIT, lowest=0.0):
    """Sampler file for this path, made from an ordinary one and kept in a folder next to it."""
    name = f"{source.parent.name}_higgs{limit:g}"
    if lowest > 0:
        name += f"from{lowest:g}"
    target = source.parent.with_name(name) / source.name
    if target.exists() and target.stat().st_mtime >= source.stat().st_mtime:
        return target
    data = json.loads(source.read_text())
    line, start = start_of_path(data)
    if start is None:
        raise ValueError(f"{source.stem}: no common start for a fixed Higgs momentum")
    data["flow"] = {"line": line, "center": start.tolist(), "limit": limit}
    # Spherical channels scale about zero and get no draws.
    weights = np.array(data["weights"])
    weights[[item["type"] == "LMBChannel" for item in data["channels"]]] = 0
    data["weights"] = weights.tolist()
    if lowest > 0:
        restrict(data, lowest)
    weights = np.array(data["weights"])
    data["weights"] = (weights / weights.sum()).tolist()
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_suffix(f".{os.getpid()}")
    partial.write_text(json.dumps(data))
    os.replace(partial, target)
    return target


def switch(data):
    """Value of GL_LU_FLOW for a sampler file: Higgs line, start (both in the basis of the state), limit."""
    line = np.array(data["S"][data["flow"]["line"]], float)
    start = np.array(data["flow"]["center"], float)
    if data["routing"] is not None:
        routing = np.array(data["routing"], float)
        line, start = line @ np.linalg.inv(routing), routing @ start
    rows = [np.round(row, 12) + 0.0 for row in (line, start)] + [
        [data["flow"]["limit"]]
    ]
    return ";".join(",".join(repr(float(x)) for x in row) for row in rows)
