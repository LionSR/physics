"""Checks behind the text: the conversion of the doping, its possible errors, a varying doping, the published calculations against each other, the
sum of the correlation over the distances, and the mean spins of the tensor network."""
from collections import Counter
from itertools import product

import numpy as np

from common import read
from compare import (CLOUDS, DISTANCES, FIDELITY, FIDELITY_ERR, LARGE, NAMES, RADII, SMALL, STARTS, WHOLE, average, cloud_rows, doping_of,
                     equation_of_state, excess, expansion, measured, network, network_points, published, sign, simulation, warm)

DISKS = {radius: [(x, y) for x in range(-5, 6) for y in range(-5, 6) if x * x + y * y <= radius**2] for radius in RADII}   # sites of disks around a site
LARGEST = [(x, y) for x in range(-5, 7) for y in range(-5, 7) if (3 * x - 1) ** 2 + (3 * y - 1) ** 2 <= 15**2]   # disk around the point (1/3, 1/3), which has the published distances
NEIGHBOURS = {1: 4, 2: 4, 4: 4, 5: 8}   # sites of the infinite lattice at each squared distance


def conversion():
    """Largest difference between the published dopings and the conversion used here, for the smallest region and for the other two."""
    rows = [r for r in read("measured.csv") if r["d2"] == 1]
    deviation = {r: max(abs(doping_of(row["singlon"]) - row["doping"]) for row in rows if row["region"] == r) for r in RADII}
    return deviation[3], max(deviation[4], deviation[5])


def camera(region=3, temperature=0.0):
    """Mean excess if the camera reads all sites correctly, and if its error is twice as large as stated."""
    return {f: [average(*excess(measured(region, d2, f), temperature, d2))[0] for d2 in DISTANCES] for f in (FIDELITY - FIDELITY_ERR, FIDELITY + FIDELITY_ERR)}


def camera_error(region):
    """Change of the mean excess of the cold clouds by the uncertainty of the camera, at the four distances."""
    low, high = camera(region).values()
    return np.subtract(high, low) / 2


def warm_camera_error(temperature=0.264):
    """The same for the warmer atoms. The conversion to the doping is that of the approximate ground state."""
    singlon, doping = equation_of_state()
    share = np.interp(warm(temperature, 1)[0], doping[::-1], singlon[::-1]) * FIDELITY
    low, high = (np.interp(share / f, singlon, doping) for f in (FIDELITY - FIDELITY_ERR, FIDELITY + FIDELITY_ERR))
    return [np.mean(np.subtract(*(simulation("CP-AFQMC", temperature, d2, x) for x in (low, high)))) / 2 for d2 in DISTANCES]


def shift(region, d2, temperature=0.0):
    """Common shift of all dopings that removes the mean excess, and the shifts that leave plus or minus one standard error of it."""
    doping, value, *_ = measured(region, d2)
    grid = np.linspace(-0.08, 0.03, 441)
    left = [np.mean(value - simulation("CP-AFQMC", temperature, d2, np.maximum(doping + s, 0))) for s in grid]
    error = average(*excess(measured(region, d2), temperature, d2))[1]
    return tuple(np.interp((0, -error, error), left, grid))


def variation():
    """Variance of the share of sites with one atom from image to image that does not shrink with the size of the region, with its error."""
    constant = []
    for k in range(len(CLOUDS)):
        rows = [cloud_rows(region, 1)[k] for region in RADII]
        constant.append(np.polyfit([1 / len(DISKS[r]) for r in RADII], [r["shots"] * r["singlon_err"] ** 2 for r in rows], 1)[1])
    return average(constant, np.zeros(len(constant)))


def possible_spread():
    """Standard deviation of the share of sites with one atom between images if this variance is one standard error above zero."""
    constant, error = variation()
    return np.sqrt(max(constant, 0) + error)


def doping_width(spread):
    """Standard deviation of the doping that belongs to one of the share of sites with one atom."""
    singlon, doping = equation_of_state()
    return spread * (doping[0] - doping[-1]) / (singlon[-1] - singlon[0])


def varying_doping(spread, region=3, temperature=0.0):
    """Mean change of the approximate correlations if the share of sites with one atom varies with this standard deviation between images."""
    singlon, doping = equation_of_state()
    nodes, weights = np.polynomial.hermite_e.hermegauss(41)
    weights = weights / weights.sum()
    grid = np.linspace(-0.2, 0.45, 1301)   # signed doping, the model is symmetric around half filling
    width = doping_width(spread)

    def smeared(y):
        return np.array([np.sum(weights * np.interp(np.abs(x + width * nodes), doping[::-1], y)) for x in grid[grid >= 0]])

    share, start = smeared(singlon[::-1]), grid[grid >= 0]
    changes = []
    for d2 in DISTANCES:
        x, y, *_ = published("CP-AFQMC", temperature, d2)
        values = smeared(np.interp(doping[::-1], x, y))
        target = np.interp(measured(region, d2)[0], doping[::-1], singlon[::-1])
        center = np.interp(-target, -share, start)   # mean doping that gives the measured share
        changes.append(np.mean(np.interp(center, start, values) - simulation("CP-AFQMC", temperature, d2, measured(region, d2)[0])))
    return changes


def exact_points(d2):
    """The exact simulation at T = 0.25t for the dopings of the average and the next one, in the format of `measured`."""
    return published("DQMC", 0.25, d2)[:, 2:7]


def half_filling():
    """The exact simulation at T = 0.25t at its lowest doping minus the approximate one at half filling, with the error of the difference."""
    pairs = [(published("DQMC", 0.25, d2)[:, 0], published("CP-AFQMC", 0.25, d2)[:, 0]) for d2 in DISTANCES]
    return pairs[0][0][0], [(x[1] - y[1], np.hypot(x[2], y[2])) for x, y in pairs]


def against_series(points, d2):
    """Points in the format of `measured` minus the series expansion at T = 0.1t, joined by straight lines, for the dopings that it covers."""
    x, y, error, doping_err = expansion(0.1, d2)
    slopes = np.gradient(y, x)
    doping, value, own, own_doping = points[:, (points[0] > x[0] - 0.005) & (points[0] < x[-1])]
    series, noise, steps = (np.interp(doping, x, v) for v in (y, np.hypot(error, slopes * doping_err), slopes))
    return value - series, np.sqrt(own**2 + noise**2 + (steps * own_doping) ** 2)


def sums():
    """Contributions to the sum of the correlation over all distances with alternating sign: label, temperature, doping, site itself with the distances
    1 and √2, the distances 2 and √5, and the published sum over all distances. Each has its error, or is None."""
    singlon, doping = equation_of_state()

    def part(values, group):
        value, error = (np.array([values[d2][k] for d2 in group]) for k in (0, 1))
        count = np.array([NEIGHBOURS[d2] for d2 in group])
        return value @ count, np.sqrt((error**2) @ count**2)

    def row(label, temperature, x, share, values, total=None):
        near, error = part(values, (1, 2))
        return label, temperature, x, (share + near, error), part(values, (4, 5)) if 4 in values else None, total

    x = expansion(0.1, 1)[0][0]
    share = np.interp(x, doping[::-1], singlon[::-1])
    total = next((r["value"], r["error"]) for r in read("structure_factor.csv") if (r["T"], r["qx"]) == (0.1, "pi"))
    yield row("Series expansion", 0.1, x, share, {d2: expansion(0.1, d2)[1:3, 0] for d2 in (1, 2)}, total)
    yield row("Approximate simulation", 0.1, x, share, {d2: [simulation("CP-AFQMC", 0.1, d2, np.array([x]), column)[0] for column in (1, 2)] for d2 in DISTANCES})
    for k in (2, 3):   # the clouds with the most similar dopings
        yield row("Experiment, disk with radius 3", "0 to 0.1", measured(3, 1)[0][k], cloud_rows(3, 1)[k]["singlon"] / FIDELITY, {d2: measured(3, d2)[1:3, k] for d2 in DISTANCES})


def sum_at_higher_temperature(doping):
    """The site itself and the four shortest distances in the exact simulation at T = 0.25t, for a comparison with the sum over all distances."""
    singlon, dopings = equation_of_state()
    correlations = [simulation("DQMC", 0.25, d2, np.array([doping]))[0] for d2 in DISTANCES]
    return np.interp(doping, dopings[::-1], singlon[::-1]) + np.dot([NEIGHBOURS[d2] for d2 in DISTANCES], correlations)


def largest_disk(name, low=0, high=100):
    """Correlations of a cloud in the largest disk for squared distances above `low` and up to `high`: number of pairs of sites, value with the sign of
    Fig. 1, error."""
    pairs = Counter((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for a in LARGEST for b in LARGEST)
    rows = [r for r in read("measured.csv") if (r["region"], r["dataset"]) == (5, name)]
    assert {0, *(r["d2"] for r in rows)} == set(pairs), "the disk does not have the published distances"
    return np.array([(pairs[r["d2"]], sign(r["d2"]) * r["value"], r["error"]) for r in rows if low < r["d2"] <= high]).T


def weighted_sum(weights, values, errors):
    """The sum, and its error if those of different distances are independent, and if they are fully correlated."""
    errors = weights * errors
    return weights @ values, np.sqrt(errors @ errors), errors.sum()


def alternating_disk():
    """Mean square of the alternating magnetization of the largest disk divided by its number of sites, for the six clouds, with both errors."""
    for k, name in enumerate(CLOUDS):
        pairs, values, errors = largest_disk(name)
        total, low, high = weighted_sum(pairs / len(LARGEST), values, errors)
        yield cloud_rows(5, 1)[k]["singlon"] / FIDELITY + total, low, high


def long_distances():
    """For the six clouds and the distances from √8 to 7 sites and beyond 7 sites in the largest disk: mean over the pairs of sites with both errors,
    number of distances with a negative value, number of distances."""
    for name in CLOUDS:
        parts = [largest_disk(name, 5, 49), largest_disk(name, 49)]
        yield [(*weighted_sum(pairs / pairs.sum(), values, errors), (values < 0).sum(), len(values)) for pairs, values, errors in parts]


def against_limit():
    """The largest published value of the structure factor at T = 0.1t with its error, and how far the cloud with a doping of 11.8% lies above it, in units of
    the combined error: with the larger and the smaller error of the cloud, and the same if the doping of the limit has the error of the point at T = 0.15t."""
    limit, error = max((r["value"], r["error"]) for r in read("structure_factor.csv") if r["T"] == 0.1)
    value, low, high = list(alternating_disk())[2]
    doping_err = limit * (np.exp(-disk_slope() * expansion(0.15, 2)[3, 0]) - 1)
    return limit, error, doping_err, [(value - limit) / np.sqrt(e**2 + error**2 + extra**2) for extra in (0, doping_err) for e in (high, low)]


def disk_slope():
    """Change of the logarithm of the alternating magnetization of the largest disk with the doping, from a straight line through the six clouds."""
    return np.polyfit(measured(5, 1)[0], [np.log(value) for value, *_ in alternating_disk()], 1)[0]


def varying_disk(spread):
    """Factor by which such a variation raises the alternating magnetization of the largest disk, if this falls exponentially with the doping."""
    return np.exp((disk_slope() * doping_width(spread)) ** 2 / 2)


def mean_spins(states):
    """Share of the correlation that is the product of the two mean spins, for a list of states and the four distances."""
    static = {(r["state"], r["d2"]): sign(r["d2"]) * r["value"] for r in read("peps.csv") if (r["region"], r["observable"]) == ("interior", "spin_static")}
    return np.array([[static[s["state"], d2] / s["spin"][d2][0] for d2 in DISTANCES] for s in states])


def subtracted(state):
    """Excess of a state if the product of the mean spins is subtracted from its correlation."""
    return [excess(network_points([state], d2), 0, d2)[0][0] - share * state["spin"][d2][0] for d2, share in zip(DISTANCES, mean_spins([state])[0], strict=True)]


def positions():
    """Change of the excess if every position relative to the regular stripes counts equally in the average, by state."""
    changes = {}
    for state in network(region="weighted"):
        plain, = network(state=state["state"])
        changes[state["state"]] = [np.diff([excess(network_points([s], d2), 0, d2)[0][0] for s in (plain, state)])[0] for d2 in DISTANCES]
    return changes


def colder(points, d2):
    """Mean excess of the cold atoms minus that of the warmer atoms at T = 0.332t, divided by its error. At √5 the warmer atoms have no published error."""
    value, error = average(*excess(points(d2), 0, d2))
    warmer, noise = average(*excess(warm(0.332, d2), 0.332, d2))
    return (value - warmer) / np.hypot(error, np.nan_to_num(noise))


def growth_of_the_series():
    """Excess of the series expansion at √2 and a doping of about 10%, T = 0.15t minus T = 0.25t, divided by its error."""
    (cold, cold_err), (hot, hot_err) = ((x[0][0], x[1][0]) for x in (excess(expansion(t, 2), t, 2) for t in (0.15, 0.25)))
    return (cold - hot) / np.hypot(cold_err, hot_err)


def edge_pairs(d2):
    """Pairs that touch the edge of 8 x 8 sites, for the three states of WHOLE: their number, the number of all pairs, their correlation with its error, which
    follows from the averages over all sites and over the inner 6 x 6 sites, the doping of the edge sites, and the approximate simulation at this doping."""
    pairs, inside = (sum((x - u) ** 2 + (y - v) ** 2 == d2 for x, y, u, v in product(range(size), repeat=4)) // 2 for size in (8, 6))
    for label in WHOLE:
        every, inner = (network(region=region, state=label)[0] for region in ("all", "interior"))
        (value, error), (inner_value, inner_error) = every["spin"][d2], inner["spin"][d2]
        doping = (every["sites"] * every["doping"] - inner["sites"] * inner["doping"]) / (every["sites"] - inner["sites"])
        yield (pairs - inside, pairs, (pairs * value - inside * inner_value) / (pairs - inside), np.hypot(pairs * error, inside * inner_error) / (pairs - inside),
               doping, simulation("CP-AFQMC", 0, d2, np.array([doping]))[0])


def lower_doping(d2):
    """Difference of the excess between full and half-filled stripes, for 224 atoms on 16 x 16 sites, and the share of it that comes from the doping of the
    inner region, which is lower for half-filled stripes."""
    states = [*network(start="full stripes", n_up=112, **LARGE), *network(start="half-filled stripes", **LARGE)]
    first, second = (excess(network_points([s], d2), 0, d2)[0][0] for s in states)
    reference = simulation("CP-AFQMC", 0, d2, np.array([s["doping"] for s in states]))
    return first - second, (reference[1] - reference[0]) / (first - second)


def ground_state():
    """The approximate ground state at half filling, 12 x 12 sites without an edge, minus the exact one with an edge, and the error."""
    pairs = [(published("CP-AFQMC", 0, d2)[:, 0], next(r for r in read("half_filling.csv") if r["d2"] == d2)) for d2 in DISTANCES]
    return [(x[1] - abs(r["value"]), np.hypot(x[2], r["error"])) for x, r in pairs]


def main():
    def show(values):
        return ", ".join(f"{NAMES[d2]}: {v:+.4f}" for d2, v in zip(DISTANCES, values, strict=True))

    def with_errors(results):
        return ", ".join(f"{NAMES[d2]}: {v:+.4f}({e:.4f})" for d2, (v, e) in zip(DISTANCES, results, strict=True))

    print("dopings against the published ones, radius 3 and radii 4 and 5: %.5f, %.5f" % conversion())
    for fidelity, values in camera().items():
        print(f"mean excess with a fidelity of {fidelity:.3f}:", show(values))
    for label, points, temperature, error in (("radius 3", lambda d2: measured(3, d2), 0, camera_error(3)), ("radius 5", lambda d2: measured(5, d2), 0, camera_error(5)),
                                              ("warmer atoms", lambda d2: warm(0.264, d2), 0.264, warm_camera_error())):
        means = [average(*excess(points(d2), temperature, d2)) for d2 in DISTANCES]
        print(f"uncertainty of the camera, {label}:", show(error), "; mean excess divided by its error without and with it:",
              ", ".join(f"{NAMES[d2]}: {v / e:.1f}, {v / np.hypot(e, c):.1f}" for d2, (v, e), c in zip(DISTANCES, means, error, strict=True)))
    for region in RADII:
        print(f"shift of the doping that removes the excess, radius {region}:", "; ".join(f"{NAMES[d2]}: %.3f (%.3f to %.3f)" % shift(region, d2) for d2 in DISTANCES))
    constant, error = variation()
    print(f"variance between images that does not depend on the region: {constant:.5f}({error:.5f}), possible standard deviation {possible_spread():.3f}")
    print("change of the approximate correlations for such a variation, one standard error above zero:", show(varying_doping(possible_spread())))
    doping, results = half_filling()
    print(f"exact simulation at T = 0.25t and a doping of {doping:.4f} minus approximate simulation at half filling:", with_errors(results))
    print("approximate ground state at half filling, no edge, minus the exact one with an edge:", with_errors(ground_state()))
    print("four clouds with the highest dopings, mean excess:", with_errors([average(*excess(measured(3, d2)[:, 2:], 0, d2)) for d2 in DISTANCES]))
    print("exact simulation at T = 0.25t, mean excess with the next doping:", with_errors([average(*excess(exact_points(d2), 0.25, d2)) for d2 in DISTANCES]))
    for temperature in (0.264, 0.332):
        print(f"warmer atoms, T = {temperature}t, minus exact simulation:", with_errors([average(*excess(warm(temperature, d2), temperature, d2, "DQMC")) for d2 in DISTANCES]))
    print("exact simulation at T = 0.25t, site itself and distances up to √5:", ", ".join(f"doping {x}: {sum_at_higher_temperature(x):.2f}" for x in (0.1, 0.176)))
    for label, points in (("smallest", lambda d2: measured(3, d2)), ("largest", lambda d2: measured(5, d2))):
        print(f"excess of the cold atoms, {label} disk, minus that at T = 0.332t, divided by its error:", ", ".join(f"{NAMES[d2]}: {colder(points, d2):.1f}" for d2 in DISTANCES))
    print("excess of the series at √2 and a doping of about 10%%, T = 0.15t minus T = 0.25t, divided by its error: %.1f" % growth_of_the_series())
    limit, limit_err, doping_err, distances = against_limit()
    print(f"limit from the series {limit:.2f}({limit_err:.2f}), error from its doping {doping_err:.2f}; distance of the cloud with 11.8% in units of the error:", ", ".join(f"{x:.1f}" for x in distances))
    print(f"factor by which a varying doping raises the alternating magnetization: {varying_disk(possible_spread()):.2f}")
    for label, states in (*((start, network(start=start, **LARGE)) for start in STARTS), ("full stripes, optimized, 8 × 8 sites", network(**SMALL)),
                          ("no holes", network(start="no holes", lattice="12x12", D=16))):
        shares = mean_spins(states)[:, 1:]
        print(f"share of the mean spins in the correlation at √2, 2 and √5, {label}: {shares.min():.2f} to {shares.max():.2f}")
    for d2 in (4, 5):
        print(f"excess of full minus half-filled stripes at the distance {NAMES[d2]}: %.4f, share of it from the lower doping: %.2f" % lower_doping(d2))
    print("excess of full stripes with 224 atoms if the product of the mean spins is subtracted:", show(subtracted(*network(start="full stripes", n_up=112, **LARGE))))
    for d2 in DISTANCES[:2]:
        texts = [", ".join(f"{v:+.4f}({e:.4f})" for v, e in zip(*pair, strict=True)) for pair in
                      (excess(expansion(0.25, d2), 0.25, d2, "DQMC"), against_series(measured(3, d2), d2))]
        print(f"distance {NAMES[d2]}: series expansion minus exact simulation at T = 0.25t: {texts[0]}; clouds minus series expansion at T = 0.1t: {texts[1]}")
        for state in network(start="full stripes"):
            print(f"  {state['state']} minus series expansion: %+.4f(%.4f)" % tuple(x[0] for x in against_series(network_points([state], d2), d2)))
    for d2 in DISTANCES:
        print(f"pairs at the edge of 8 × 8 sites, distance {NAMES[d2]}:",
              "; ".join(f"{value:+.3f}({error:.3f}), approximate simulation at the doping {x:.3f} of the edge sites {s:+.3f}" for *_, value, error, x, s in edge_pairs(d2)))
    for name, values in positions().items():
        print(f"change of the excess of {name} with equal weight for every position relative to the stripes:", show(values))


if __name__ == "__main__":
    main()
