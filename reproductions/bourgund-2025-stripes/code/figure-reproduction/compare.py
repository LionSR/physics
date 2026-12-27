"""Measured, published and calculated correlations of the coupled chains, and data/comparison.csv from the other tables.

Distances are (along the chains, across them). A hole correlation is g(d) - 1 minus the offset that the authors subtract. The tensor network is compared without
the outermost sites of its lattice, and as images like those of the experiment, in which atoms are missing and which are sorted by the number of empty sites.
"""
import itertools
from functools import cache
from math import comb

import numpy as np

from common import GENERATED, read, write

THEORIES = tuple(itertools.product(("exchange", "hopping"), (2.5, 3.0)))          # model and inverse temperature in units of 1/t_x
CUTS = (*((dx, 0) for dx in range(1, 7)), *((0, dy) for dy in range(1, 7)))          # distances of Fig. 2b
AGAINST_DOPING = (0, 1), (1, 1), (0, 2), (0, 3)          # distances of Fig. 2c
DOPING = 0.18          # of Figs. 2a and 2b
COVERED = 0.15          # above this doping all four calculations give a value
SPIN_DOPINGS = 0.175, 0.245          # range of the mean spin correlations
FAR, DISPLACED = range(2, 7), range(7)          # distances across the chains, and displacements along them, for the mean over far chains
SITES, SIMULATED = 8, AGAINST_DOPING[:3]          # length of the chains in the published simulation, distances in Fig. 2d
CLOUD = 109          # sites of the cloud
LOSS, DOUBLES = 0.042, 0.023          # chance that an atom is missing in an image (arXiv:2203.10027), doubly occupied sites per site (Fig. S4a)
PLACES = {"At random": {}, "Like the holes": dict(doubles=0.0), "Half of the virtual hops visible": dict(visible=0.5),          # of the empty sites that belong to
          "All virtual hops visible": dict(visible=1.0)}          # doubly occupied ones. The published mean density excludes the last case.
OUTSIDE = 0.25          # no prediction if a larger part of the images of a group has a density of holes below or above the calculated ones
REPULSION = "0,2 over low", "0,2 over low undivided"          # two ways to count the correlation of two higher chains, see code/src/preparation_table.py


@cache
def measured(figure, d, quantity="holes", kind="measured"):
    """Doping, value and error, sorted by the doping. The published simulation has no errors."""
    name = "published_tables.csv" if figure.startswith("2") else "published_figures.csv"
    rows = [r for r in read(name) if (str(r["figure"]).removesuffix(".0"), r["quantity"], r["kind"], (r["dx"], r["dy"])) == (figure, quantity, kind, d)]
    return np.array(sorted((r["doping"], r["value"], r["error"]) for r in rows)).T


def far_chains(displacements):
    """Mean of the published map at the doping 18% (Fig. 2a) over the distances FAR across the chains and the given displacements along them. The map has no errors. For
    the same position along the chains they are in Fig. 2b. For displaced holes the error comes from the scatter of all displaced values around the mean of each
    displacement."""
    chart = {(r["dx"], r["dy"]): r["value"] for r in read("published_tables.csv") if r["figure"] == "2a"}
    values = np.array([[chart[dx, dy] for dy in FAR] for dx in DISPLACED])
    if tuple(displacements) == (0,):
        return values[0].mean(), sum(measured("2b", (0, dy))[2, 0] ** 2 for dy in FAR) ** 0.5 / len(FAR)
    scatter = values[1:].var(1, ddof=1).mean() ** 0.5
    return values[list(displacements)].mean(), scatter / (len(FAR) * len(displacements)) ** 0.5


def column(d, spins=False):
    return ("spin " if spins else "") + f"{d[0]},{d[1]}"


# --- the images --------------------------------------------------------------------------------------------------------------------------------------------------

@cache
def images_taken():
    """Number of images with N empty sites, for N from 0 to CLOUD (Fig. S5a)."""
    out = np.zeros(CLOUD + 1)
    for r in read("published_figures.csv"):
        if r["quantity"] == "images":
            out[round(r["doping"] * CLOUD)] = r["value"]
    return out


def binomial(n, p):
    return np.array([comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(n + 1)])


@cache
def hole_numbers(loss=LOSS, doubles=DOUBLES):
    """Chance that an image with N empty sites has H holes, [H, N].

    Every atom is lost with the chance `loss`, and every site is doubly occupied with the chance `doubles`, which leaves another site empty. The number of holes has
    a normal distribution, whose mean and variance follow from the published numbers of images. An image that has lost many atoms by chance has a large N. The
    share of the holes among the empty sites is therefore smaller at large N than for the same number of missing atoms in every image.
    """
    n, share = np.arange(CLOUD + 1), images_taken() / images_taken().sum()
    mean = share @ n
    variance = share @ (n - mean) ** 2
    holes = (mean - CLOUD * (loss + doubles)) / (1 - loss)
    spread = (variance - (CLOUD - holes) * loss * (1 - loss) - CLOUD * doubles * (1 - doubles)) / (1 - loss) ** 2
    both = np.zeros((CLOUD + 1, CLOUD + 1))
    for H in n:
        others = np.convolve(binomial(CLOUD - H, loss), binomial(CLOUD, doubles))
        both[H, H:] = np.exp(-((H - holes) ** 2) / (2 * spread)) * others[: CLOUD + 1 - H]
    return both / both.sum(0)


def kinds(doping, loss=LOSS, doubles=DOUBLES, by_number=True):
    """The images with a doping: number of empty sites, number of holes, share of the atoms that is missing, and the chance of these numbers. Between two numbers
    of empty sites the result is linear. by_number=False: the same share of the atoms is missing in all images, which is wrong for sorted images."""
    N = doping * CLOUD
    if by_number:
        found = [(n, H, w * chance) for n, w in ((int(N), 1 - N % 1), (int(N) + 1, N % 1)) for H, chance in enumerate(hole_numbers(loss, doubles)[:, n]) if w * chance > 1e-9]
    else:
        found = [(N, (N - CLOUD * (loss + doubles)) / (1 - loss), 1.0)]
    N, H, chance = np.array(found).T
    return N, H, (N - H) / (CLOUD - H), chance


@cache
def network(model, beta, margin=1, D=16, image="perfect", chi=None):
    """The states of the tensor network with 12 x 12 sites, sorted by the density of the holes. chi: states per bond that the contraction keeps, 2 D if not given."""
    wanted = (model, beta, margin, D, chi or 2 * D, image)
    return sorted((r for r in read("tensor_network.csv") if (r["model"], r["beta"], r["margin"], r["D"], r["chi"], r["image"]) == wanted), key=lambda r: r["doping"])


@cache
def virtual_pairs(name, model, beta):
    """Dopings of the images, and the change of a correlation if the empty sites of the doubly occupied sites are not at random places but those of the virtual pairs.
    Mean over the small lattices with three and with four chains, for three chains over both positions of the higher chains."""
    rows = [r for r in read("virtual_pairs.csv") if (r["model"], r["beta"], r["image"]) == (model, beta, "virtual pairs") and not np.isnan(r[f"{name} change"])]
    dopings, lattices = sorted({r["doping"] for r in rows}), sorted({r["lattice"] for r in rows})
    return dopings, [np.mean([np.mean([r[f"{name} change"] for r in rows if (r["lattice"], r["doping"]) == (lattice, x)]) for lattice in lattices]) for x in dopings]


def predictions(dopings, name, model, beta, margin=1, change=(), loss=LOSS, doubles=DOUBLES, by_number=True, visible=0.0, outside=OUTSIDE):
    """Calculated correlation in the images with the given dopings, and the covariance of its sampling errors.

    If the holes sit at the sites with the chance h and a share a of the atoms is missing at random, a correlation of the holes appears in the image with the factor
    ((1 - a) h / n)^2, where n is the share of the empty sites. A spin correlation is divided by the variance of the visible spins and loses one factor 1 - a, and
    also the spins of the doubly occupied sites. In between the states of the network the correlations are linear in the density of the holes, and below the
    lowest density they are constant. change: ((column, factor), ...) to add to the correlation. visible: share of the virtual hops across the chains that the images show.
    The other empty sites that belong to doubly occupied ones are at random places.
    """
    states = network(model, beta, margin)
    density, value, error = (np.array([r[c] for r in states]) for c in ("doping", name, f"{name} error"))
    value = value + sum(factor * np.array([r[c] for r in states]) for c, factor in change)
    rows = []
    for doping in dopings:
        N, H, missing, chance = kinds(doping, loss, doubles, by_number)
        h = H / CLOUD
        pairs = doubles / (loss * (1 - h) + doubles) if doubles else 0          # share of the missing atoms that sit on doubly occupied sites
        seen = chance * (1 - missing * (1 + pairs) if name.startswith("spin") else ((1 - missing) * H / N) ** 2)
        known = chance[(density[0] - 0.002 <= h) & (h <= density[-1])].sum() >= 1 - outside
        rows.append(np.array([np.interp(h, density, one) for one in np.eye(len(states))]) @ seen if known else np.full(len(states), np.nan))
    rows = np.array(rows)
    return rows @ value + (visible * np.interp(dopings, *virtual_pairs(name, model, beta)) if visible else 0), rows * error**2 @ rows.T


def at(doping, name, model, beta, **options):
    """Calculated value and its sampling error at one doping. nan outside the calculated range."""
    value, covariance = predictions([doping], name, model, beta, **options)
    return float(value[0]), float(covariance[0, 0]) ** 0.5


def overlap(dopings):
    """Correlation of the errors of the groups in Fig. 2c. A group has three neighbouring numbers of empty sites, and the next group shares one of them."""
    n, middle = images_taken(), np.rint(np.asarray(dopings) * CLOUD).astype(int)
    common = np.array([[n[max(a, b) - 1 : min(a, b) + 2].sum() for b in middle] for a in middle])
    return common / np.sqrt(np.outer(common.diagonal(), common.diagonal()))


def mean_of(values, covariance):
    """Mean with weights from the errors, and its error from the whole covariance."""
    w = 1 / covariance.diagonal()
    return (w @ values) / w.sum(), (w @ covariance @ w) ** 0.5 / w.sum()


def slope_of(x, values, covariance):
    """Slope of a straight line with weights from the errors, and its error from the whole covariance."""
    w = 1 / covariance.diagonal()
    u = w * (x - (w @ x) / w.sum())
    return (u @ values) / (u @ x), (u @ covariance @ u) ** 0.5 / (u @ x)


# --- experiment and tensor network --------------------------------------------------------------------------------------------------------------------------------

def points():
    """All measured hole correlations of Figs. 2b and 2c: figure, doping, distance, value, error, and whether the point counts in the score.

    Fig. 2b repeats three distances of Fig. 2c for overlapping images. They count once, and only the dopings that all calculations cover.
    """
    for d in CUTS:
        for doping, value, error in measured("2b", d).T:
            yield "2b", doping, d, value, error, d not in AGAINST_DOPING
    for d in AGAINST_DOPING:
        for doping, value, error in measured("2c", d).T:
            yield "2c", doping, d, value, error, doping > COVERED


def score(model, beta, **options):
    """Number of points, number within the combined error, mean absolute and mean difference, prediction minus measurement."""
    r = []
    for _, doping, d, value, error, counts in points():
        if counts:
            prediction, sampling = at(doping, column(d), model, beta, **options)
            r.append((prediction - value, np.hypot(error, sampling)))
    r = np.array(r)
    return len(r), int((abs(r[:, 0]) <= r[:, 1]).sum()), abs(r[:, 0]).mean(), r[:, 0].mean()


def differences(d, model, beta, covered=COVERED, **options):
    """Prediction minus measurement for the dopings of Fig. 2c above `covered`, and the covariance of the errors. A lower limit than COVERED takes all dopings above it
    for which the states give a value."""
    doping, value, error = measured("2c", d)[:, measured("2c", d)[0] > covered]
    prediction, covariance = predictions(doping, column(d), model, beta, **options)
    known = ~np.isnan(prediction) | (covered >= COVERED)
    return doping[known], (prediction - value)[known], (covariance + overlap(doping) * np.outer(error, error))[np.ix_(known, known)]


def difference(d, model, beta, **options):
    """Mean difference between prediction and measurement, and its error."""
    return mean_of(*differences(d, model, beta, **options)[1:])


def mean_spins(model=None, beta=None):
    """Mean spin correlation of neighbours along and across the chains over the measured dopings of SPIN_DOPINGS, measured or calculated."""
    out = []
    for d in ((1, 0), (0, 1)):
        x = measured("S2", d, "spins")
        x = x[:, (SPIN_DOPINGS[0] < x[0]) & (x[0] < SPIN_DOPINGS[1])]
        out.append((x[1] if model is None else predictions(x[0], column(d, spins=True), model, beta)[0]).mean())
    return tuple(out)


# --- the published simulation and the walls of its lattice --------------------------------------------------------------------------------------------------------

@cache
def free_holes(holes, temperature):
    """Density of free holes on an open chain with a fixed number of them. Two holes cannot be at the same site."""
    energy, orbital = np.linalg.eigh(-(np.eye(SITES, k=1) + np.eye(SITES, k=-1)))
    sets = [list(c) for c in itertools.combinations(range(SITES), holes)]
    e = np.array([energy[c].sum() for c in sets])
    w = np.exp(-(e - e.min()) / temperature)
    return w @ np.array([(orbital[:, c] ** 2).sum(1) for c in sets]) / w.sum()


def walls(holes, temperature, dx):
    """Value that independent chains get if <h_i h_j> is divided by the square of the mean density, as in the published simulation."""
    n = free_holes(round(SITES * holes), temperature)
    return (n[dx:] * n[: SITES - dx]).mean() / n.mean() ** 2 - 1


def simulation(d, holes=0.125, temperature=None, density=None, doubles=DOUBLES):
    """The published simulation, evaluated like the experiment: doping of the images with this mean number of holes, published value, the value with the local densities
    of the two sites instead of the mean one, and the same in the images. temperature: from Fig. S11c instead of Fig. 2d, which has T = 0.41 t_x. density: along the
    chain, that of free holes if not given."""
    if temperature is None:
        x = measured("2d", d, kind="simulation")
        value = x[1, abs(x[0] - holes).argmin()]
    else:
        value, = (r["value"] for r in read("published_figures.csv") if (r["figure"], r["doping"], r["dx"], r["dy"], r["T/tx"]) == ("S11c", holes, *d, temperature))
    n = free_holes(round(SITES * holes), temperature or 0.41) if density is None else density
    first, second = n[d[0]:], n[: SITES - d[0]]
    product = (first * second).mean()
    local = (1 + value) * holes**2 / product - 1
    numbers = np.flatnonzero(images_taken())
    N = np.interp(holes * CLOUD, np.arange(CLOUD + 1) @ hole_numbers(LOSS, doubles)[:, numbers], numbers, right=np.nan)
    a = (N / CLOUD - holes) / (1 - holes)          # share of the atoms that is missing in these images
    seen = a**2 + a * (1 - a) * (first + second).mean() + (1 - a) ** 2 * product
    return N / CLOUD, value, local, (1 - a) ** 2 * product * local / seen


def between_groups(d, doping):
    """Measured value and error at a doping between two groups of images of Fig. 2c, by linear interpolation. nan outside."""
    x = measured("2c", d)
    k = np.searchsorted(x[0], doping)
    if not 0 < k < len(x[0]):
        return np.nan, np.nan
    two = x[:, k - 1 : k + 1]
    w = np.array([two[0, 1] - doping, doping - two[0, 0]]) / np.ptp(two[0])
    return w @ two[1], ((w * two[2]) @ overlap(two[0]) @ (w * two[2])) ** 0.5


# --- the simulated preparation -----------------------------------------------------------------------------------------------------------------------------------

@cache
def preparation(option="", value=np.nan):
    """{(lattice, start): {time or "thermal": row}} for the published ramp or a variant of it."""
    out = {}
    for r in read("preparation.csv"):
        if (str(r["option"]).removesuffix("nan"), np.nan_to_num(r["value"])) == (option, np.nan_to_num(value)):
            out.setdefault((r["lattice"], r["start"]), {})[r["time"]] = r
    return out


def wide_runs():
    """The published ramp on the lattices with at least four sites along the chains, for both temperatures of the start."""
    return {key: run for key, run in preparation().items() if int(key[0][0]) >= 4}


def formed(run, name, time):
    """Part of the thermal correlation that exists at a time after the end of the ramp."""
    return run[time][name] / run["thermal"][name]


def spin_ratio(row):
    return row["spin 1,0"] / row["spin 0,1"]


def comparison():
    """One row for every measured hole correlation and calculation, and for the published simulation, which has one doping in the range of the measured ones."""
    head = ("theory", "T/tx", "figure", "doping", "dx", "dy", "measured", "error", "prediction", "total_error", "residual", "finding", "in_score")
    for model, beta in THEORIES:
        for figure, doping, d, value, error, counts in points():
            prediction, sampling = at(doping, column(d), model, beta)
            total = np.hypot(error, sampling)
            finding = "no prediction" if np.isnan(prediction) else "within" if abs(prediction - value) <= total else "outside"
            row = model, f"{1 / beta:.2f}", figure, doping, *d, value, error, prediction, total, prediction - value, finding, "yes" if counts else "no"
            yield dict(zip(head, row, strict=True))
    for d in SIMULATED:
        doping, _, _, prediction = simulation(d)
        value, error = between_groups(d, doping)
        yield dict(zip(head, ("published simulation", "0.41", "2c", doping, *d, value, error, prediction, error, prediction - value,
                              "within" if abs(prediction - value) <= error else "outside", "no"), strict=True))


if __name__ == "__main__":
    write(GENERATED / "comparison.csv", list(comparison()))
    print("wrote generated/comparison.csv")
