"""Histograms of observables: where their numbers are and how bins follow from them.

observables.json defines the observables:

- `particles`: the outgoing particles whose momenta are added, or several such sets for the average over them, for example top and antitop,
  because GammaLoop evaluates only one of two charge conjugate graphs;
- `variable` of the sum: `energy`, `momentum`, `transverse`, `mass`, `cosine`, `rapidity`;
- `cells` with sharp edges, `splines` over all possible values, and the `distance` below which events of a point form a group;
- `bins`: edges, and the unit of the smooth edges (see `local_steps`) for which the program adds up squares;
- `fit`: what is known about the distribution (see `fitted_steps`).

For every task a run has the sums of the cells, with underflow and overflow, those of the splines, and then the sum and the
sum of squares of every bin. See `replay/observables.rs`.
"""

import functools

import numpy as np


def cardinal(x):
    """Cubic B-spline with the knots 0, 1, 2, 3, 4."""
    x = np.where(x > 2, 4 - x, x)
    return np.where(x < 0, 0, np.where(x < 1, x**3, 4 - 3 * (2 - x) ** 2 * x) / 6)


def above(x):
    """Integral of this spline from x to infinity."""
    x = np.clip(x, 0, 4)
    near = np.minimum(x, 4 - x)
    a, b = np.minimum(near, 1), np.maximum(near, 1) - 1
    part = a**4 / 24 + b / 6 + b**2 / 4 + b**3 / 6 - b**4 / 8
    return np.where(x <= 2, 1 - part, part)


def slopes(s):
    """Second derivatives of the four splines on an interval, in the order of their numbers."""
    return np.stack([1 - s, 3 * s - 2, 1 - 3 * s, s], -1)


def local_steps(definition, edges, units):
    """Smooth steps at the edges as sums of the splines: an array [edge, spline].

    `units` is the number of units d between the ends of the splines. A step is the integral from the edge X to infinity
    of sum_j (5 B_j(y) - B_(j-1)(y) - B_(j+1)(y)) B_j(x) / (3 d), with splines B_j of width 4 d. It is 0 for x < X - 5 d and
    1 for x > X + 5 d. A bin with such edges is exact for a distribution that is a cubic polynomial in this range.
    """
    grid = definition["splines"]
    low, high, intervals = (grid[key] for key in ("low", "high", "intervals"))
    if intervals % units:
        raise ValueError(f"the number of units must divide {intervals}")
    join = intervals // units
    position = (np.array(edges, float) - low) / (high - low) * units
    numbers = np.arange(-4, units + 8)  # unit k covers k - 3 ... k + 1
    place = position[:, None] - numbers + 3
    values = (5 * above(place) - above(place - 1) - above(place + 1)) / 3
    # a wide spline is a sum of narrow ones
    parts = functools.reduce(np.convolve, [np.ones(join)] * 4) / join**3
    result = np.zeros((len(values), intervals + 3))
    for column, number in zip(values.T, numbers):
        for shift, part in enumerate(parts):
            narrow = join * (number - 3) + 3 + shift
            if 0 <= narrow < intervals + 3:
                result[:, narrow] += part * column
    result[position <= 0], result[position >= units] = 1, 0
    return result


def fitted_steps(definition, edges, window=None):
    """Smooth steps for a distribution with known behaviour at its ends: an array [edge, spline].

    Within `window` around the edge a step is the smoothest sum of splines that gives the exact content above the edge for the
    distributions f(x) x^k with k = 0 ... 3. Here f is x^a w^b, with the distance x to the lower end and w^2 = 1 - x / range, and `ends` = [a, b]
    holds the powers of the phase space. With `threshold` the distribution may be larger than the phase space by 1/w^2 and 1/w at the
    upper end, like the one of slow tops: f is divided by w^2, and where the window reaches the end, the third power is replaced by
    f w and f w x. Nothing else is assumed, and the window may be as wide as the whole range. These steps are for all weights
    together, see `matrix`.
    """
    grid, fit = definition["splines"], definition["fit"]
    size, intervals = grid["high"] - grid["low"], grid["intervals"]
    width, window = size / intervals, window or fit["window"]
    a, b = fit["ends"]
    threshold = fit.get("threshold", False)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    number = np.arange(intervals + 3)
    left, right = (number - 3) * width, (number + 1) * width  # of the splines
    rows = []
    for edge in np.array(edges, float) - grid["low"]:
        if edge <= 0 or edge >= size:
            rows.append(np.full(intervals + 3, float(edge <= 0)))
            continue
        first, last = max(edge - window, 0), min(edge + window, size)
        # splines that reach beyond the window are on one side of the edge
        known = (left < first - 1e-9) & (first > 0) | (right > last + 1e-9) & (
            last < size
        )
        step = np.where(known & ((left + right) / 2 > edge), 1.0, 0.0)
        # quadrature on every interval, with a square root at the upper end
        knots = np.unique(np.append(np.arange(intervals + 1) * width, edge))
        s = (nodes + 1) / 2
        x = knots[:-1, None] + np.diff(knots)[:, None] * s
        measure = np.diff(knots)[:, None] * weights / 2
        x[-1] = size - (size - knots[-2]) * s**2
        measure[-1] = (size - knots[-2]) * s * weights
        x, measure = x.ravel(), measure.ravel()
        values = cardinal(x[:, None] / width - number + 3)
        interval = np.minimum((x / width).astype(int), intervals - 1)
        bend = np.zeros_like(values)
        columns = interval[:, None] + np.arange(4)
        np.put_along_axis(bend, columns, slopes(x / width - interval), 1)
        root = np.sqrt(1 - x / size)
        shape = (x / size) ** a * root**b
        shape = shape / root**2 if threshold else shape
        powers = [shape * ((x - edge) / window) ** k for k in range(4)]
        if threshold and last == size:
            powers[3:] = [shape * root * ((x - edge) / window) ** k for k in range(2)]
        near = np.abs(x - edge) < window
        powers = np.stack(
            [f / np.sqrt(measure[near] @ f[near] ** 2) for f in powers], 1
        )
        contents = (values * measure[:, None]).T @ powers
        wanted = (measure * (x > edge)) @ powers - step[known] @ contents[known]
        rough = (bend * measure[:, None]).T @ bend
        rough /= np.abs(rough).max()
        free = ~known
        if free.sum() < powers.shape[1]:
            raise ValueError(f"the window is too small for the splines at {edge}")
        system = np.zeros((free.sum() + powers.shape[1],) * 2)
        system[: free.sum(), : free.sum()] = rough[np.ix_(free, free)]
        system[: free.sum(), free.sum() :] = contents[free]
        system[free.sum() :, : free.sum()] = contents[free].T
        right_side = np.append(-rough[np.ix_(free, known)] @ step[known], wanted)
        step[free] = np.linalg.lstsq(system, right_side, rcond=1e-13)[0][: free.sum()]
        rows.append(step)
    return np.array(rows)


def matrix(definition, edges, steps, everything=False):
    """Bins as linear functions of the sums of one observable: an array [bin, sum].

    `steps` are the smooth edges for the rest of the weights. The bounded part of the weights gets sharp edges, or with
    `everything` the same smooth ones. The rest alone is not distributed like the cross section, so `fitted_steps` need `everything`.
    """
    cells, grid = definition["cells"], definition["splines"]
    number, width = (
        cells["intervals"],
        (cells["high"] - cells["low"]) / cells["intervals"],
    )
    if everything:
        centres = cells["low"] + width * (np.arange(number + 2) - 0.5)
        place = np.clip((centres - grid["low"]) / (grid["high"] - grid["low"]), 0, 1)
        splines = np.arange(grid["intervals"] + 3)
        above_edge = steps @ cardinal(place * grid["intervals"] - splines[:, None] + 3)
    else:
        cell = np.round((np.array(edges) - cells["low"]) / width)
        if np.abs(cells["low"] + cell * width - edges).max() > 1e-6 * width:
            raise ValueError(f"the edges must be multiples of {width:g}")
        above_edge = (np.arange(number + 2) > cell[:, None]).astype(float)
    rows = np.hstack([above_edge, steps])
    return rows[:-1] - rows[1:]


def count(definition):
    """Number of sums: cells with underflow and overflow, splines."""
    return definition["cells"]["intervals"] + definition["splines"]["intervals"] + 5


def default_bins(definition):
    """Bins for which the program adds up squares: an array [bin, sum]."""
    edges, units = definition["bins"]["edges"], definition["bins"]["units"]
    return matrix(definition, edges, local_steps(definition, edges, units))


def for_program(definitions):
    """The definitions in the form of `Observable` in replay/observables.rs."""
    return [
        {**item, "bins": default_bins(item).tolist()} for item in definitions.values()
    ]


def positions(definitions):
    """{name: (first sum, first bin, end)} in the numbers of a task."""
    found, first = {}, 0
    for name, definition in definitions.items():
        bins = first + count(definition)
        end = bins + 2 * (len(definition["bins"]["edges"]) - 1)
        found[name] = (first, bins, end)
        first = end
    return found
