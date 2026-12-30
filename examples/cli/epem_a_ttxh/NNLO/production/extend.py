"""Channels for the two causes of rare large samples; used by fit.py --extend.

1. The counterterm of one threshold lands next to another threshold which almost touches it and
   which the start point does not contain. `ConeT` aims rays at the closest point.
2. Points extremely close to a start point with soft gluons. Copies of the ray and double channels
   with `near` draw the distance uniformly in its logarithm.
"""

import itertools

FITTED = ("grid", "radial", "angular", "window")


def plain(channel):
    """A channel without fitted densities."""
    return {key: value for key, value in channel.items() if key not in FITTED}


def cones(sampler):
    """Rays at the closest point of two thresholds of a one-loop space, for each of the two."""
    groups, seen, new = sampler["groups"], set(), []
    for channel, name in zip(sampler["channels"], sampler["names"]):
        if channel["type"] != "TouchT" or groups[channel["group"]]["k"] != 1:
            continue
        thresholds = groups[channel["group"]]["thresholds"]
        spectator = channel.get("spectator")
        for pair in itertools.combinations(sorted(channel["set"]), 2):
            for threshold in pair:
                key = (channel["group"], pair, threshold, spectator)
                if key in seen:
                    continue
                seen.add(key)
                lines = ["|".join(",".join(map(str, thresholds[j][1])) for j in pair)]
                lines.append(",".join(map(str, thresholds[threshold][1])))
                cut = name.split(")")[0].split("(")[1]
                label = f"cone({cut}) {lines[0]} on {lines[1]}"
                if spectator is not None:
                    label += f" with {sampler['edges'][spectator]}"
                aimed = {
                    **plain(channel),
                    "type": "ConeT",
                    "set": list(pair),
                    "T": threshold,
                }
                new.append((aimed, label))
    return new


def extend(sampler, cone_share=0.10, near_share=0.05):
    """Add the channels to a sampler in place; the shares are those of the start weights."""
    channels, names, weights = sampler["channels"], sampler["names"], sampler["weights"]
    for channel in channels:
        if len(channel.get("radial") or []) == 2:  # files of the first version
            channel["radial"].append([1.0] * 16)
    aimed = cones(sampler)
    new = [(channel, name, cone_share / len(aimed)) for channel, name in aimed]
    rays = [
        (channel, name, weight)
        for channel, name, weight in zip(channels, names, weights)
        if channel["type"] in ("RayT", "Double") and weight > 0
    ]
    total = sum(
        weight
        for channel, weight in zip(channels, weights)
        if channel["type"] in ("RayT", "Double")
    )
    for channel, name, weight in rays:
        # In a two-loop space another threshold can sit exactly at the boundary of its existence
        # next to the start point; the copies failed the normalisation test there.
        if channel["type"] == "RayT" and sampler["groups"][channel["group"]]["k"] == 2:
            share = 0.0
        else:
            share = near_share * (0.5 * weight / total + 0.5 / len(rays))
        new.append(({**plain(channel), "near": True}, f"near {name}", share))
    rest = 1 - sum(share for _, _, share in new)
    sampler["weights"] = [weight * rest for weight in weights] + [
        share for _, _, share in new
    ]
    sampler["names"] = names + [name for _, name, _ in new]
    sampler["channels"] = channels + [channel for channel, _, _ in new]
