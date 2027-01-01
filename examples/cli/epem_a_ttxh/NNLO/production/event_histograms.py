"""Histograms from the events of GammaLoop's ordinary evaluation, for any process.

With GL_BATCH_EVENTS the batch evaluation (`run_batch` in crates/gammaloop-api/src/commands/inspect.rs) writes the events of
all cuts of every point. `fill` puts them into the cells and splines of an observable as replay/observables.rs
does, and observables.matrix makes the bins. check_top_pairs.py shows the use.
"""

import json

import numpy as np


def scaled(momenta, pdgs, particles, variable):
    """Variable of the sum of some momenta [point, particle, 4], and its first two Taylor coefficients.

    The coefficients are those for a common scaling of all spatial momenta. None without such a particle.
    """
    chosen = [number for number, pdg in enumerate(pdgs) if pdg in particles]
    if not chosen:
        return None
    p = momenta[:, chosen]
    energy, square = p[..., 0], (p[..., 1:] ** 2).sum(-1)
    first, second = (
        square / energy,
        0.5 * square * (1 - square / energy**2) / energy,
    )
    e = np.stack([energy, first, second]).sum(-1)
    x, y, z = p[..., 1:].sum(1).T
    transverse, size, zero = np.hypot(x, y), np.sqrt(x**2 + y**2 + z**2), 0 * x
    if variable == "energy":
        return e.T
    if variable == "momentum":
        return np.stack([size, size, zero], 1)
    if variable == "transverse":
        return np.stack([transverse, transverse, zero], 1)
    if variable == "cosine":
        return np.stack([z / size, zero, zero], 1)
    if variable == "mass":
        mass = np.sqrt(e[0] ** 2 - size**2)
        first = (e[0] * e[1] - size**2) / mass
        second = (e[1] ** 2 + 2 * e[0] * e[2] - size**2 - first**2) / (2 * mass)
        return np.stack([mass, first, second], 1)
    raise ValueError(variable)


def splines(s):
    """The four cubic B-splines on an interval with their first two derivatives: [spline, derivative, point]."""
    r = 1 - s
    return [
        [r**3 / 6, -(r**2) / 2, r],
        [(4 + s**2 * (3 * s - 6)) / 6, s * (1.5 * s - 2), 3 * s - 2],
        [(1 + 3 * s * (1 + s * r)) / 6, 0.5 + s * (1 - 1.5 * s), 1 - 3 * s],
        [s**3 / 6, s**2 / 2, s],
    ]


def shares(values, weights, distance):
    """The sum of every group of events in proportion to the sizes of their weights: arrays [point, event]."""
    order = np.argsort(values, 1)
    gaps = np.diff(np.take_along_axis(values, order, 1), axis=1) >= distance
    group = np.zeros(values.shape, int)
    np.put_along_axis(group, order[:, 1:], np.cumsum(gaps, 1), 1)
    rows = np.arange(len(values))[:, None]
    total, size = np.zeros((2, *values.shape))
    np.add.at(total, (rows, group), weights)
    np.add.at(size, (rows, group), np.abs(weights))
    ratio = total / np.where(size > 0, size, 1)
    return np.abs(weights) * ratio[rows, group]


def fill(definition, layout, numbers):
    """Sums [point, sum] of one observable, see observables.py, for points with the same particles in their cuts.

    `layout` and `numbers` [point, number] come from the file of GL_BATCH_EVENTS.
    """
    cells, grid = definition["cells"], definition["splines"]
    width = (grid["high"] - grid["low"]) / grid["intervals"]
    rows = np.arange(len(numbers))
    result = np.zeros((len(numbers), cells["intervals"] + 2 + grid["intervals"] + 3))
    for particles in definition["particles"]:
        found = []
        for event in layout:
            first, last = event["momenta"], event["weight"]
            momenta = numbers[:, first:last].reshape(len(numbers), -1, 4)
            x = scaled(momenta, event["pdgs"], particles, definition["variable"])
            if x is not None:
                orders = range(last, last + event["orders"] + 1)
                found.append((x, [numbers[:, order] for order in orders]))
        part = 1 / len(definition["particles"])
        values = np.stack([x[:, 0] for x, _ in found], 1)
        weights = np.stack([w[0] for _, w in found], 1) * part
        margin = 1e-9 * (grid["high"] - grid["low"])
        inside = (values >= grid["low"] - margin) & (values <= grid["high"] + margin)
        sharp = shares(values, weights, definition["distance"])
        sharp = np.where(inside, sharp, weights)
        for number, (x, w) in enumerate(found):
            place = (x[:, 0] - cells["low"]) / (cells["high"] - cells["low"])
            cell = np.floor(place * cells["intervals"]).astype(int) + 1
            cell = np.clip(cell, 0, cells["intervals"] + 1)
            np.add.at(result, (rows, cell), sharp[:, number])
            place = (x[:, 0] - grid["low"]) / width
            first = np.clip(np.floor(place), 0, grid["intervals"] - 1).astype(int)
            one, two = x[:, 1] / width, x[:, 2] / width
            for shift, (b0, b1, b2) in enumerate(splines(place - first)):
                value = (weights - sharp)[:, number] * b0
                if len(w) > 1:
                    value = value + part * w[1] * b1 * one
                if len(w) > 2:
                    value = value + part * w[2] * (b1 * two + b2 * one**2 / 2)
                column = cells["intervals"] + 2 + first + shift
                good = inside[:, number]
                np.add.at(result, (rows[good], column[good]), value[good])
    return result


def read(path):
    """Groups of points with the same particles in their cuts: [(points, layout, numbers)]."""
    groups = {}
    with open(path) as lines:
        for line in lines:
            point, events = json.loads(line)
            key = json.dumps(events["layout"])
            groups.setdefault(key, []).append((point, events["numbers"]))
    return [
        (
            np.array([row[0] for row in rows]),
            json.loads(key),
            np.array([row[1] for row in rows]),
        )
        for key, rows in groups.items()
    ]
