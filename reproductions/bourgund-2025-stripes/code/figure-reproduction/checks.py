"""The checks behind the text, as rows of the tables in supplementary/checks.md. Prints all of them."""
import sys
from functools import cache

import numpy as np

from common import ROOT, read
from compare import (AGAINST_DOPING, CLOUD, COVERED, DOPING, DOUBLES, LOSS, PLACES, REPULSION, SIMULATED, THEORIES, at, between_groups, binomial, column, difference,
                     differences, far_chains, formed, free_holes, hole_numbers, images_taken, mean_of, mean_spins, measured, network, overlap, predictions, preparation,
                     score, simulation, slope_of, spin_ratio, virtual_pairs, walls, wide_runs)

sys.path.insert(0, str(ROOT / "code/src"))
from lattice import OFFSET, RAMP, U, couplings  # noqa: E402

NEAR = (0, 1), (1, 1), (0, 2), (0, 3), (1, 0), (2, 0), (3, 0)
LATE = 5.0          # ms after the ramp, from here on the mean over the stored times


def signed(value, digits=3):
    return f"{value:+.{digits}f}".replace("-", "−")


def pm(value, error, digits=3):
    """Value with the error of its last digits in brackets."""
    return f"{signed(value, digits)}({error * 10**digits:.0f})"


def label(model, beta):
    return {"exchange": "Exchange only", "hopping": "Exchange and hopping"}[model] + f" | {1 / beta:.2f}"


def table(*cells):
    return "| " + " | ".join(cells) + " |"


# --- the image ---------------------------------------------------------------------------------------------------------------------------------------------------

def simulated():
    """Table 1 of the report: the published simulation with one hole in every chain of 8 sites, evaluated like the experiment."""
    for d, name in zip(SIMULATED, ("Neighbouring chains", "On the diagonal", "Two chains apart"), strict=True):
        doping, published, local, image = simulation(d)
        yield table(name, *(signed(v) for v in (published, local, image)), pm(*between_groups(d, doping)))


def placed_simulation(d, places):
    """The published simulation in the image for one place of the empty sites that belong to doubly occupied ones: doping, value, measured value and its error."""
    image = PLACES[places]
    doping, *_, value = simulation(d, doubles=image.get("doubles", DOUBLES))
    return doping, value + image.get("visible", 0) * np.interp(doping, *virtual_pairs(column(d), "exchange", 2.5)), *between_groups(d, doping)


def simulated_places():
    """The published simulation with one hole in every chain, next to the measured values, for all places of the empty sites that belong to doubly occupied ones."""
    for name in PLACES:
        rows = [placed_simulation(d, name) for d in SIMULATED]
        yield table(name, f"{100 * rows[0][0]:.1f}%", *(cell for _, value, *found in rows for cell in (signed(value), pm(*found))))


def one_hole_density():
    """Density for one hole in every chain, read from Fig. S10 as a mean over the four chains and both directions along them."""
    chains = np.array([[r["value"] for r in read("published_figures.csv") if r["figure"] == "S10" and r["dy"] == y] for y in range(4)])
    return (chains + chains[:, ::-1]).mean(0) / 2


def densities():
    """Table 1 with the density of free holes and with the one read from Fig. S10, for the half of a chain, and the correlations in the image."""
    for name, n in (("Free holes", free_holes(1, 0.41)), ("Read from Fig. S10", one_hole_density())):
        yield table(name, *(f"{v:.3f}" for v in n[:4]), *(signed(simulation(d, density=n)[3]) for d in SIMULATED))


def simulated_temperatures():
    """The published simulation with one hole in every chain at other temperatures, evaluated like the experiment."""
    for T in (0.25, 0.3, 0.35, 0.41, 0.5):
        yield table(f"{T:.2f}", *(signed(simulation(d, temperature=T)[3]) for d in ((0, 1), (0, 2))))


def images():
    """The correlations of the model with the hopping at T = 0.40 t_x and the doping 18%, with one property of the images added in every row."""
    steps = {"No atom missing": dict(loss=0.0, doubles=0.0), "4.2% of the atoms lost": dict(doubles=0.0, by_number=False),
             "Also 2.3% doubly occupied sites": dict(by_number=False), "Also sorted by the number of empty sites": {}}
    for name, image in steps.items():
        yield table(name, *(pm(*at(DOPING, column(d), "hopping", 2.5, **image)) for d in ((1, 0), (2, 0), (0, 1), (1, 1), (0, 2))))
    yield table("Measured", *(pm(*measured_at(d)) for d in ((1, 0), (2, 0), (0, 1), (1, 1), (0, 2))))


def mixture(N, doubles=DOUBLES):
    """Mean number of holes behind N empty sites, share of the empty sites that are not holes, and the factor that is left of a correlation."""
    holes = hole_numbers(LOSS, doubles)[:, N] @ np.arange(CLOUD + 1)
    missing = (N - holes) / (CLOUD - holes)
    return holes, 1 - holes / N, ((1 - missing) * holes / N) ** 2


def groups():
    """What the groups of images contain, for the same share of missing atoms in all images and with the sorting by the number of empty sites."""
    for doping in measured("2c", (0, 1))[0]:
        N = round(doping * CLOUD)
        holes, others, factor = mixture(N)
        same = (N - CLOUD * (LOSS + DOUBLES)) / (1 - LOSS)
        missing = (N - same) / (CLOUD - same)
        yield table(f"{100 * doping:.1f}%", f"{100 * holes / CLOUD:.1f}%", f"{100 * others:.0f}%", f"{factor:.2f}",
                    f"{100 * (1 - same / N):.0f}%", f"{((1 - missing) * same / N) ** 2:.2f}")


def measured_slope(d):
    """Change of a measured correlation per 10 percentage points of doping for the six groups of images, and its error."""
    doping, values, error = measured("2c", d)[:, measured("2c", d)[0] > COVERED]
    return tuple(0.1 * v for v in slope_of(doping, values, overlap(doping) * np.outer(error, error)))


def slope(d, model, beta, **options):
    """The same for the calculation, and for prediction minus measurement with its error."""
    doping, values, covariance = differences(d, model, beta, **options)
    calculated = slope_of(doping, predictions(doping, column(d), model, beta, **options)[0], covariance)[0]
    return tuple(0.1 * v for v in (calculated, *slope_of(doping, values, covariance)))


def trend():
    """Change of the correlations per 10 percentage points of doping: measured, calculated without and with the sorting of the images, prediction minus measurement."""
    yield table("Measured | ", *(cell for d in ((0, 1), (1, 1)) for cell in ("", pm(*measured_slope(d)), "")))
    for model, beta in THEORIES:
        cells = []
        for d in ((0, 1), (1, 1)):
            calculated, *rest = slope(d, model, beta)
            cells += [signed(slope(d, model, beta, by_number=False)[0]), signed(calculated), pm(*rest)]
        yield table(label(model, beta), *cells)


@cache
def fit(model, beta):
    """Share of doubly occupied sites for which the calculation gives the measured correlation of neighbours in a chain at the doping 18%, the share of the empty sites that
    are then not holes, and the mean differences of Table S1."""
    low, high = DOUBLES, 0.1
    while high - low > 1e-5:
        share = (low + high) / 2
        low, high = (share, high) if at(DOPING, "1,0", model, beta, doubles=share)[0] < measured_at((1, 0))[0] else (low, share)
    return share, mixture(round(DOPING * CLOUD), share)[1], [difference(d, model, beta, doubles=share, outside=0.4) for d in AGAINST_DOPING]


def fitted():
    """The mean differences of Table S1 if the share of doubly occupied sites comes from the measured repulsion along the chains."""
    for model, beta in THEORIES:
        share, others, values = fit(model, beta)
        yield table(label(model, beta), f"{100 * share:.1f}%", f"{100 * others:.0f}%", *(pm(*v) for v in values))


def measured_at(d):
    """The measured value at the doping 18%. Fig. 2b has no diagonal, so there it is the bin of Fig. 2c at 17.4%."""
    if d == (1, 1):
        x = measured("2c", d)
        return x[1:, abs(x[0] - DOPING).argmin()]
    return measured("2b", d)[1:, 0]


def scores():
    """Table S1 of supplementary/details.md."""
    for model, beta in THEORIES:
        _, within, absolute, mean = score(model, beta)
        yield table(label(model, beta), f"{within}", f"{absolute:.3f}", signed(mean), *(pm(*difference(d, model, beta)) for d in AGAINST_DOPING))


def places(names=tuple(PLACES), betas=(2.5, 3.0)):
    """The mean differences of Table S1 and the correlation of neighbours in a chain at the doping 18%, for all places of the empty sites of doubly occupied sites."""
    for name in names:
        image = PLACES[name]
        for model, beta in THEORIES:
            if beta in betas:
                yield table(name, label(model, beta), *(pm(*difference(d, model, beta, **image)) for d in AGAINST_DOPING), signed(at(DOPING, "1,0", model, beta, **image)[0]))


def report_places():
    """Table 2 of the report: the same for the first three places at T = 0.40 t_x, without the column of the temperature."""
    for line in places(tuple(PLACES)[:3], (2.5,)):
        yield line.replace("| 0.40 |", "|", 1)


def visible_pairs():
    """Change of the correlations on small lattices at the doping 18% if all virtual pairs are visible in the image, instead of empty sites at random places."""
    for r in read("virtual_pairs.csv"):
        if (r["doping"], r["beta"], r["image"]) == (DOPING, 2.5, "virtual pairs"):
            chains = {"4 x 3": ("higher", "lower")[int(r["high"])] + " outer chains", "3 x 4": "one higher and one lower outer chain"}[r["lattice"]]
            changes = [r[f"{column(d)} change"] for d in NEAR]
            yield table(label(r["model"], 2.5), r["lattice"].replace("x", "×"), chains, f"{100 * r['doubles']:.1f}%", *("" if np.isnan(v) else signed(v) for v in changes))


BONDS = {"4 x 3": 2 / 3, "3 x 4": 3 / 4, "3 x 3": 2 / 3}          # bonds across the chains per site. A large lattice has one.


def large_share(doping, beta):
    """Lowest and highest share of doubly occupied sites that the visible virtual hops give for one bond across the chains per site."""
    shares = [r["doubles"] / BONDS[r["lattice"]] for r in read("virtual_pairs.csv") if (r["doping"], r["beta"], r["image"]) == (doping, beta, "virtual pairs")]
    return min(shares), max(shares)


def doubly_occupied():
    """Share of doubly occupied sites in a large lattice, if all virtual hops across the chains are visible, for four dopings of the images."""
    for beta in BETAS:
        yield table(f"{1 / beta:.2f}", *("{:.1f}% to {:.1f}%".format(*(100 * v for v in large_share(doping, beta))) for doping in (0.15, 0.18, 0.21, 0.25)))


def upward():
    """Share of the virtual hops across the chains that lead to a higher chain, from the energies."""
    return (U - OFFSET) ** 2 / ((U - OFFSET) ** 2 + (U + OFFSET) ** 2)


def moved_atoms(share):
    """Difference between the mean numbers of atoms per site in the lower and in the higher chains of the images, if virtual hops put two atoms on this share of the sites.
    A hop changes the numbers in both kinds of chains by one, and each kind has half of the sites."""
    return 4 * share * (1 - 2 * upward()) * (1 - LOSS)


def alternation(axis="y"):
    """Difference between the mean numbers of atoms on even and on odd rows of the published map, next to a smooth profile of second order, and its error from leaving out
    one row at a time. A row is a chain for "y". For "x" it goes across the chains, where no difference is expected."""
    rows = read("published_density.csv")
    x, y, row, atoms = (np.array([r[c] for r in rows]) for c in ("x", "y", axis, "atoms"))
    columns = np.stack([(-1.0) ** row / 2, *(x**a * y**b for a in range(3) for b in range(3 - a))], 1)
    fit = lambda use: np.linalg.lstsq(columns[use], atoms[use])[0][0]
    without = np.array([fit(row != k) for k in np.unique(row)])
    return fit(row == row), ((len(without) - 1) * without.var()) ** 0.5


def visible_test():
    """The virtual pairs of virtual_pairs.py against the complete Hubbard model, 3 x 3 sites at T = 0.40 t_x, mean over the positions of the higher chains."""
    columns = "0,1", "0,2", "1,1", "1,0", "2,0"
    pairs = [r for r in read("virtual_pairs.csv") if (r["image"], r["model"], r["beta"]) == ("virtual pairs, no atom lost", "hopping", 2.5)]
    whole = lambda name: [r for r in read("complete_model.csv") if (r["lattice"], r["beta"], r["model"]) == ("3 x 3", 2.5, name)]
    for name, rows in (("Complete model, virtual pairs hidden", whole("complete")), ("Complete model, virtual pairs visible", whole("complete, virtual pairs visible")),
                       ("Terms used here, virtual pairs visible", pairs)):
        yield table(name, *(signed(np.mean([r[c] for r in rows])) for c in columns))


def low_dopings():
    """The mean differences of Table S1 over all dopings for which the states give a value, also below 15%."""
    for model, beta in THEORIES:
        found = [differences(d, model, beta, covered=0) for d in AGAINST_DOPING]
        yield table(label(model, beta), f"{100 * found[0][0][0]:.1f}%", *(pm(*mean_of(*f[1:])) for f in found))


def cloud_pairs():
    """Number of pairs of sites two chains apart in a round cloud with the number of sites of the experiment."""
    cloud = {(x, y) for x in range(-6, 7) for y in range(-6, 7) if x**2 + y**2 < 35}
    assert len(cloud) == CLOUD
    return sum((x, y + 2) in cloud for x, y in cloud)


def rare_pairs(model="exchange", beta=2.5):
    """Number of images for one pair of empty sites two chains apart, if such additional pairs are the whole difference to the experiment, at the mean of the dopings."""
    doping = measured("2c", (0, 2))[0]
    return 1 / (-difference((0, 2), model, beta)[0] * doping[doping > COVERED].mean() ** 2 * cloud_pairs())


def doubles():
    """The calculated correlations at T = 0.40 t_x and the doping 18% for the limits of the published share of doubly occupied sites, and without them."""
    for share in (0.019, 0.023, 0.027, 0.0):
        for model in ("exchange", "hopping"):
            yield table(f"{100 * share:.1f}%" if share else "none", label(model, 2.5), *(signed(at(DOPING, column(d), model, 2.5, doubles=share)[0]) for d in NEAR))


def evaluation(test):
    """Mean change of the correlations over the states of the report and its error from the scatter, {distance: (change, error)}, if the images are evaluated in another
    way. "sorted": only images with three neighbouring numbers of empty sites. "ratios": the mean of the ratios over the pairs, as in the paper, instead of the ratio of
    the sums."""
    rows = [r for r in read("evaluation.csv") if r["beta"] < 3.4 and (r["D"], r["chi"]) == (16, 32)]
    names = [c for c in rows[0] if c.startswith(test)]
    changes = np.array([[r[c] for c in names] for r in rows])
    return {c.removeprefix(f"{test} "): (m, s) for c, m, s in zip(names, changes.mean(0), changes.std(0, ddof=1) / len(rows) ** 0.5, strict=True)}


def published_offset(extra=0.0):
    """Largest difference between the published offset and the formula of the authors for groups of three neighbouring numbers of empty sites with the published numbers
    of images. extra: if the holes were more than the empty sites of the label, by this share of the sites."""
    images, out = images_taken(), []
    for r in read("published_figures.csv"):
        if r["quantity"] == "offset":
            N = round(r["doping"] * CLOUD) + np.arange(-1, 2)
            w = images[N] / images[N].sum()
            n = w @ N + extra * CLOUD
            variance = w @ (N - w @ N) ** 2 + extra * CLOUD * (1 - extra)
            out.append((variance - n * (1 - n / CLOUD)) / n**2 - r["value"])
    return max(out, key=abs)


def histogram():
    """Mean and variance of the number of empty sites in the published images, and mean and variance of the number of missing atoms among them."""
    n, share = np.arange(CLOUD + 1), images_taken() / images_taken().sum()
    both = hole_numbers() * share          # joint chance of H and N
    others = np.array([[max(N - H, 0) for N in n] for H in n])
    mean = share @ n, (both * others).sum()
    return mean[0], share @ (n - mean[0]) ** 2, mean[1], (both * (others - mean[1]) ** 2).sum()


def published_distribution():
    """Largest difference between the published distribution of the empty sites and the one that follows from a normal distribution of the holes."""
    n, share = np.arange(CLOUD + 1), images_taken() / images_taken().sum()
    mean, variance, *_ = histogram()
    holes = (mean - CLOUD * (LOSS + DOUBLES)) / (1 - LOSS)
    spread = (variance - (CLOUD - holes) * LOSS * (1 - LOSS) - CLOUD * DOUBLES * (1 - DOUBLES)) / (1 - LOSS) ** 2
    normal = np.exp(-((n - holes) ** 2) / (2 * spread))
    total = sum(w * np.convolve(np.eye(CLOUD + 1)[H], np.convolve(binomial(CLOUD - H, LOSS), binomial(CLOUD, DOUBLES)))[: CLOUD + 1] for H, w in enumerate(normal / normal.sum()))
    return abs(total - share).max()


def scaling():
    """Largest differences, across and along the chains, between the correlations with the same share of missing atoms in all images, calculated directly from the samples
    of the tensor network by code/src/images.py, and the factor of compare.py applied to the perfect images."""
    out = {True: [], False: []}
    for model, beta in THEORIES:
        for direct, perfect in zip(network(model, beta, image="missing atoms"), network(model, beta), strict=True):
            assert direct["mu"] == perfect["mu"]
            h, n = perfect["doping"], direct["doping"]
            for d in NEAR:
                out[d[1] > 0].append(abs(direct[column(d)] - ((n - LOSS - DOUBLES / (1 - h)) / n) ** 2 * perfect[column(d)]))
    return max(out[True]), max(out[False])


GROUPED = (0,), (1, 2), (3, 4, 5, 6)          # displacements along the chains


def aligned():
    """Mean correlation of holes two to six chains apart at the doping 18%: at the same position along the chains, and displaced by one or two or by three to six sites.
    For the calculations the largest sampling error of a single displacement is given."""
    yield table("Measured | ", *(pm(*far_chains(moved)) for moved in GROUPED))
    for model, beta in THEORIES:
        values = [np.array([at(DOPING, f"far {dx}", model, beta) for dx in moved]) for moved in GROUPED]
        yield table(label(model, beta), *(pm(v[:, 0].mean(), v[:, 1].max()) for v in values))


def far_apart():
    """The published values at the doping 18% for all distances across the chains, at the same position along them, and the exchange only at T = 0.40 t_x."""
    yield table("Measured", *(pm(*measured("2b", (0, dy))[1:, 0]) for dy in range(1, 7)))
    yield table("Exchange only, $T=0.40t_x$", *(pm(*at(DOPING, column((0, dy)), "exchange", 2.5)) for dy in range(1, 7)))


def regions():
    """The correlations at the doping 18% for regions of 100, 64 and 36 sites, with the offset subtracted and without the subtraction."""
    for model, beta in (("exchange", 2.5), ("hopping", 3.0)):
        for margin in (1, 2, 3):
            offset = at(DOPING, "offset", model, beta, margin=margin)[0]
            values = [at(DOPING, column(d), model, beta, margin=margin)[0] for d in NEAR]
            yield table(label(model, beta), str((12 - 2 * margin) ** 2), signed(offset), *(signed(v) for v in values))
            yield table(label(model, beta), f"{(12 - 2 * margin) ** 2}, not subtracted", "", *(signed(v + offset) for v in values))


# --- the network and its Hamiltonian ----------------------------------------------------------------------------------------------------------------------------

def network_error(model, D):
    """Network minus exact solution on 4 x 4 sites, mean over two temperatures and two dopings, for perfect images: {distance: (difference, error)}."""
    exact = {(r["model"], r["beta"], r["mu"]): r for r in read("exact_4x4.csv")}
    rows = [(r, exact[model, r["beta"], r["mu"]]) for r in read("network_4x4.csv") if (r["model"], r["D"]) == (model, D)]
    assert len(rows) == 4
    out = {}
    for d in NEAR:
        c = column(d)
        out[d] = np.mean([a[c] - b[c] for a, b in rows]), np.sqrt(sum(a[f"{c} error"] ** 2 + b[f"{c} error"] ** 2 for a, b in rows)) / len(rows)
    return out


def single_states(D=16):
    """Largest difference of a single state on 4 x 4 sites from the exact solution across the chains, and the largest error of these differences."""
    exact = {(r["model"], r["beta"], r["mu"]): r for r in read("exact_4x4.csv")}
    pairs = [(r, exact[r["model"], r["beta"], r["mu"]], column(d)) for r in read("network_4x4.csv") if r["D"] == D for d in AGAINST_DOPING]
    return max(abs(a[c] - b[c]) for a, b, c in pairs), max(np.hypot(a[f"{c} error"], b[f"{c} error"]) for a, b, c in pairs)


def small_test(mu=1.05):
    """The states on 4 x 4 sites with few holes: their densities, and the root mean squares of the change from D = 16 to D = 24 across the chains and of its error."""
    states = {(r["model"], r["beta"], r["D"]): r for r in read("network_4x4.csv") if r["mu"] == mu}
    pairs = [(r, states[m, b, 16], column(d)) for (m, b, D), r in states.items() if D == 24 for d in AGAINST_DOPING]
    size = lambda values: np.sqrt(np.mean(np.square(values)))
    return [r["doping"] for r in states.values()], size([a[c] - b[c] for a, b, c in pairs]), size([np.hypot(a[f"{c} error"], b[f"{c} error"]) for a, b, c in pairs])


def small_network():
    """Network minus exact solution on 4 x 4 sites for two bond dimensions, perfect images."""
    for model in ("exchange", "hopping"):
        for D in (16, 24):
            yield table(label(model, 1).split(" | ")[0], str(D), *(pm(*network_error(model, D)[d]) for d in NEAR))


def energies(model, D):
    """Energy per site on 4 x 4 sites, exact and in the network: rows of (1 / T, holes, part along the chains, part across them), each energy as (exact, network, error).
    The network has doubly occupied sites along the chains and the exact solution their second order. The part across the chains needs the exchange only."""
    exact = {(r["beta"], r["mu"]): r for r in read("exact_4x4.csv") if r["model"] == model}
    moving = {(r["beta"], r["mu"]): r for r in read("network_energy.csv") if (r["model"], r["D"]) == (model, D)}
    for r in read("network_4x4.csv"):
        if (r["model"], r["D"]) == (model, D):
            e, m = (t[r["beta"], r["mu"]] for t in (exact, moving))
            along = m["hopping energy"] + 27 * r["doubles"], np.hypot(m["hopping energy error"], 27 * r["doubles error"])
            across = (r["energy across"], r["energy across error"]) if model == "exchange" else (np.nan, np.nan)
            yield r["beta"], e["doping"], (e["energy along"], *along), (e["energy"] - e["energy along"], *across)


def small_energies():
    """The energies for both bond dimensions."""
    for model in ("exchange", "hopping"):
        for (beta, holes, along, across), (*_, more, further) in zip(energies(model, 16), energies(model, 24), strict=True):
            cells = [signed(along[0]), pm(*along[1:]), pm(*more[1:])]
            cells += [signed(across[0]), pm(*across[1:]), pm(*further[1:])] if model == "exchange" else ["", "", ""]
            yield table(label(model, beta), f"{100 * holes:.0f}%", *cells)


TESTS = {("exchange", 24, 48): "$D=24$", ("hopping", 24, 48): "$D=24$",
         ("exchange", 16, 64): "64 states in the contraction", ("hopping", 16, 64): "64 states in the contraction"}
BETAS = 2.5, 3.0


def more_states(model, beta, D, chi, d):
    """Change of a correlation in the perfect images of 12 x 12 sites against D = 16 with 32 states in the contraction, and its error."""
    row, = (r for r in read("other_states.csv") if (r["model"], r["beta"], r["D"], r["chi"]) == (model, beta, D, chi))
    return row[column(d)], row[f"{column(d)} error"]


def tested_states(D, chi):
    """Model and inverse temperature of the states with these numbers."""
    return [(model, beta) for model in ("exchange", "hopping") for beta in BETAS if network(model, beta, D=D, chi=chi)]


def wide_network():
    """12 x 12 sites with more states per bond or in the contraction, minus the states of the report, perfect images."""
    for (model, D, chi), name in TESTS.items():
        for _, beta in (s for s in tested_states(D, chi) if s[0] == model):
            yield table(name, label(model, beta), *(pm(*more_states(model, beta, D, chi, d)) for d in (*NEAR, (0, 4))))


def typical_change(D, chi):
    """Root mean square of the changes in this table, of their sampling errors, and what is left without them."""
    size, noise = np.sqrt(np.mean([np.square(more_states(m, b, D, chi, d)) for m, b in tested_states(D, chi) for d in (*NEAR, (0, 4))], axis=0))
    return size, noise, np.sqrt(max(size**2 - noise**2, 0))


def bond_error():
    """The same without the sampling errors in the images, for the mean over the six dopings of Table S1: the changes shrink like every correlation."""
    dopings = measured("2c", (0, 1))[0]
    return typical_change(24, 48)[2] * np.mean([mixture(round(x * CLOUD))[2] for x in dopings[dopings > COVERED]])


def mean_strength():
    """Lowest and highest mean strength in Hz of the hopping over two chains between two higher chains with an atom in between, with the share of singlets in the states of
    the model with the hopping."""
    triplet, singlet = (next(r["hopping_Hz"] for r in read("two_chain_hopping.csv") if (r["chains"], r["site in between"]) == ("higher", s)) for s in ("triplet", "singlet"))
    values = [triplet + r["singlets"] * (singlet - triplet) for r in read("evaluation.csv") if (r["model"], r["D"], r["chi"]) == ("hopping", 16, 32)]
    return min(values), max(values)


def hoppings():
    """Strength of the hopping over two chains in Hz, from the exact solution of three sites across the chains."""
    names = {"along the chains": "Hopping along a chain", "simple expression": "Estimate $t_y^2/\\Delta$", "higher": "Two higher chains", "lower": "Two lower chains"}
    between = {"none": "", "neglected": "not considered", "empty": "empty", "triplet": "atom in a triplet with the moving one", "singlet": "atom in a singlet with the moving one"}
    for r in read("two_chain_hopping.csv"):
        direct = r["with direct hopping_Hz"]
        yield table(names[r["chains"]], between[r["site in between"]], f"{r['hopping_Hz']:.0f}", "" if np.isnan(direct) else f"{direct:.0f}")


def complete_model(lattice="3 x 3", beta=2.5):
    """The Hamiltonians without doubly occupied sites against the complete Hubbard model, mean over the positions of the higher chains."""
    names = {"complete": "Complete Hubbard model", "exact terms": "Terms used here", "second order": "Second order", "exchange": "Exchange only"}
    for name, text in names.items():
        rows = [r for r in read("complete_model.csv") if (r["lattice"], r["beta"], r["model"]) == (lattice, beta, name)]
        yield table(text, *(signed(np.mean([r[c] for r in rows])) for c in ("0,1", "0,2", "1,1", "1,0", "2,0")))


def colder():
    """The model with the exchange only at the doping 18% and three temperatures."""
    for beta in (2.5, 3.0, 3.5):
        yield table(f"{1 / beta:.2f}", *(pm(*at(DOPING, column(d), "exchange", beta)) for d in NEAR))


# --- the published simulation -----------------------------------------------------------------------------------------------------------------------------------

def free_hole_test():
    """Largest differences between the published simulation and free holes: density, map at two chains, and the curves two chains apart above and below T = 0.4."""
    rows = [r for r in read("published_figures.csv") if r["kind"] == "simulation"]
    density = max(abs(r["value"] - free_holes(2, 0.41)[int(r["dx"])]) for r in rows if r["quantity"] == "density" and r["figure"] == "S11a")
    difference = lambda r: r["value"] - walls(r["doping"], r["T/tx"], int(r["dx"]))
    chart = max(abs(difference(r)) for r in rows if r["figure"] == "S11b" and r["dy"] == 2)
    curves = {(r["doping"], r["T/tx"]): difference(r) for r in rows if r["figure"] == "S11c" and r["dy"] == 2}
    return density, chart, max(abs(v) for (_, T), v in curves.items() if T > 0.4), {k: v for k, v in curves.items() if k[1] < 0.4}


# --- the preparation --------------------------------------------------------------------------------------------------------------------------------------------

def exchange(ty, U=U, offset=OFFSET):
    """Exchange of the spins of two chains in second order, and the exact one of two sites from the energy of the singlet."""
    singlet = np.array([[0, 2**0.5 * ty, 2**0.5 * ty], [2**0.5 * ty, U - offset, 0], [2**0.5 * ty, 0, U + offset]])
    return 2 * ty**2 * (1 / (U - offset) + 1 / (U + offset)), -np.linalg.eigvalsh(singlet)[0]


def coupled_time(step=0.05):
    """Integral over the ramp of the exchange relative to its final value, in ms."""
    return step * sum(growing_exchange(t) for t in np.arange(step / 2, RAMP, step))


def growing_exchange(before):
    """Second-order exchange at a time in ms before the end of the ramp, relative to its final value."""
    return (couplings(RAMP - before)[1] / couplings(RAMP)[1]) ** 2


def later(run, value):
    """Mean over the stored times from LATE on."""
    return np.mean([value(t) for t in run if t != "thermal" and t >= LATE])


def percent(values):
    return ", ".join(f"{100 * v:.0f}" for v in values)


def stages():
    """The published ramp on all lattices: the parts formed at its end, 2 ms later and later on, and the ratio of the spin correlations."""
    for (lattice, start), run in sorted(preparation().items(), key=lambda r: (r[0][0][-1], r[0])):
        part = lambda name, t: formed(run, name, t)
        cells = [percent([part("0,1", 0)]), *(percent([part(name, t) for name in REPULSION]) for t in (0, 2))]
        cells += [percent([later(run, lambda t, n=name: part(n, t)) for name in REPULSION])]
        ratios = [spin_ratio(run[0]), spin_ratio(run[2]), later(run, lambda t: spin_ratio(run[t])), spin_ratio(run["thermal"])]
        yield table(lattice.replace("x", "×"), f"{start:.2f}", f"{run['thermal']['T/tx']:.2f}", *cells, *(f"{v:.2f}" for v in ratios))


def variants():
    """Changes of the ramp or of the Hamiltonian at the end of the ramp, start 0.15, on 3 x 3 and 4 x 3 sites."""
    names = {("", 0.0): "Published ramp", ("slower", 4.0): "Four times slower", ("direct", 1.0): "Direct hopping", ("tilt", 50.0): "Tilt 50 Hz",
             ("tilt", 100.0): "Tilt 100 Hz", ("tilt", 200.0): "Tilt 200 Hz"}
    for (option, value), name in names.items():
        for (lattice, start), run in preparation(option, value or np.nan).items():
            if start == 0.15 and lattice in ("3 x 3", "4 x 3"):
                yield table(name, lattice.replace("x", "×"), signed(run[0]["0,1"]), *(signed(run[0][n]) for n in REPULSION), *(signed(run["thermal"][n]) for n in REPULSION),
                            percent([formed(run, n, 0) for n in REPULSION]), f"{spin_ratio(run[0]):.2f}")


def freezing():
    """The complete Hubbard model with the freezing of the lattice next to the Hamiltonian without doubly occupied sites at the end of the ramp."""
    columns = "0,1", "1,1", *REPULSION, "spin 1,0", "spin 0,1"
    for r in read("freezing.csv"):
        if r["stage"] != "start":
            doubles = f"{100 * r['doubles']:.1f}%" if r["model"] == "complete" else ""
            yield table(r["lattice"].replace("x", "×"), "included" if doubles else "left out", r["stage"].capitalize(), doubles, *(signed(r[c]) for c in columns))


def other_exchange():
    """Thermal states on 4 x 3 sites for other values of J_y, which change the hopping over two chains by the same factor."""
    rows = [r for r in read("small_lattices.csv") if r["lattice"] == "4 x 3" and r["T/tx"] in (0.4, 0.33)]
    for r in sorted(rows, key=lambda r: (-r["T/tx"], r["Jy/tx"])):
        yield table(f"{r['Jy/tx']:.2f}", f"{r['T/tx']:.2f}", *(signed(r[c]) for c in ("0,1", "0,2 over low undivided", "spin 1,0", "spin 0,1")), f"{spin_ratio(r):.2f}")


def frozen_parts(name):
    """What a linear and an exponential freezing leave of a correlation at the end of the ramp, 3 x 3 sites, complete model after the freezing against the one without
    doubly occupied sites before it."""
    rows = [r for r in read("freezing.csv") if r["lattice"] == "3 x 3" and r["model"] == "complete" and r["stage"].startswith("frozen")]
    return [r[name] / preparation()["3 x 3", 0.15][0][name] for r in rows]


def small_exchange(name, exchange, T):
    """Thermal correlation on 4 x 3 sites for another J_y in units of the one with J_y = 0.6 t_x."""
    value = {f"{r['Jy/tx']:.2f}": r[name] for r in read("small_lattices.csv") if r["lattice"] == "4 x 3" and r["T/tx"] == T}
    return value[exchange] / value["0.61"]


def all_parts():
    """All parts of the attraction and of the repulsion that exist at the end of the ramp, for the lattices and both starts, and all parts that the freezing leaves of them."""
    runs = wide_runs().values()
    return (([formed(r, "0,1", 0) for r in runs], [formed(r, name, 0) for r in runs for name in REPULSION]),
            (frozen_parts("0,1"), [v for name in REPULSION for v in frozen_parts(name)]))


def ranges():
    """{assumption: ((lowest, highest part of the attraction), (lowest, highest part of the repulsion))}"""
    end, frozen = (tuple((min(v), max(v)) for v in values) for values in all_parts())
    return {"Part formed at the end of the ramp": end, "The same after the freezing": tuple((a[0] * b[0], a[1] * b[1]) for a, b in zip(end, frozen, strict=True))}


def parts(T):
    """{assumption: (part of the attraction between neighbouring chains, part of the repulsion between two higher chains)} relative to the thermal state."""
    end, frozen = (tuple(np.mean(v) for v in values) for values in all_parts())
    exchange = lambda J: tuple(small_exchange(name, J, T) for name in ("0,1", REPULSION[1]))
    return {"Thermal state": (1, 1), "Part formed at the end of the ramp": end, "The same after the freezing": tuple(a * b for a, b in zip(end, frozen, strict=True)),
            "$J_y=0.40t_x$": exchange("0.40"), "$J_y=0.79t_x$": exchange("0.79"), "No repulsion": (1, 0)}


def partly(d, part):
    """The change of the correlation if only this part of it exists, for the option `change` of predictions. Two chains apart it applies to the higher chains, which are
    half of the pairs."""
    name, weight = (column(d), 1.0) if d == (0, 1) else (REPULSION[0], 0.5)
    return name, (part - 1) * weight


def changed(d, model, beta, part, **image):
    """Mean difference to the experiment as in Table S1, if only this part of the calculated correlation exists."""
    return difference(d, model, beta, change=[partly(d, part)], **image)


def kinds_of_pairs():
    """The model with the hopping two chains apart, mean over the six dopings: two higher chains, two lower chains, and their difference, for the thermal state and if only
    the part of the repulsion exists that is left at the end of the ramp after the freezing, with the range of this part."""
    doping = measured("2c", (0, 2))[0][measured("2c", (0, 2))[0] > COVERED]
    for beta, T in ((2.5, 0.4), (3.0, 0.33)):
        higher, lower = (predictions(doping, name, "hopping", beta)[0].mean() for name in ("0,2 over low", "0,2 over high"))
        left = [signed(part * higher - lower) for part in (parts(T)["The same after the freezing"][1], *ranges()["The same after the freezing"][1])]
        yield table(f"{T:.2f}", *(signed(v) for v in (higher, lower, higher - lower)), "{} ({} to {})".format(*left))


def error_of_kinds():
    """Expected error of the difference between the two kinds of pairs with the published images, if each kind has half of the pairs: twice the error of the mean."""
    return 2 * difference((0, 2), "hopping", 2.5)[1]


def adjusted():
    """Table S2 of supplementary/details.md: one assumption changed at a time in the model with the hopping."""
    for name in parts(0.4):
        cells = [f"{100 * parts(0.4)[name][k]:.0f}%" + ("" if name not in ranges() else " ({:.0f} to {:.0f})".format(*(100 * v for v in ranges()[name][k]))) for k in (0, 1)]
        yield table(name, *cells, *(pm(*changed(d, "hopping", beta, parts(T)[name][k])) for k, d in enumerate(((0, 1), (0, 2))) for beta, T in ((2.5, 0.4), (3.0, 0.33))))


def together():
    """Two chains apart, the mean difference to the experiment if half of the virtual hops are visible and only this part of the calculated correlations exists."""
    for name in ("Part formed at the end of the ramp", "The same after the freezing"):
        yield table(name, *(pm(*changed((0, 2), "hopping", beta, parts(T)[name][1], visible=0.5)) for beta, T in ((2.5, 0.4), (3.0, 0.33))))


def single_lattices(model, beta):
    """The change of the correlation of neighbouring chains by half of the virtual hops, as a mean over the six dopings of Table 2, for every small lattice alone."""
    six, _, covariance = differences((0, 1), model, beta)
    rows = [r for r in read("virtual_pairs.csv") if (r["model"], r["beta"], r["image"]) == (model, beta, "virtual pairs")]
    for key in sorted({(r["lattice"], r["high"]) for r in rows}):
        doping, change = zip(*sorted((r["doping"], r["0,1 change"]) for r in rows if (r["lattice"], r["high"]) == key), strict=True)
        yield 0.5 * np.average(np.interp(six, doping, change), weights=1 / covariance.diagonal())


def spins():
    """Mean spin correlations of neighbours between the dopings 18% and 24%."""
    rows = [("Measured | ", mean_spins()), *((label(m, b), mean_spins(m, b)) for m, b in THEORIES)]
    for name, (along, across) in rows:
        yield table(name, signed(along), signed(across), f"{along / across:.2f}")


TABLES = (simulated, simulated_places, densities, simulated_temperatures, scores, report_places, places, visible_pairs, visible_test, doubly_occupied, low_dopings,
          far_apart, aligned, adjusted, kinds_of_pairs, images, groups, trend, doubles, fitted, regions, small_network, small_energies, wide_network, hoppings,
          complete_model, colder, stages, variants, freezing, together, other_exchange, spins)


if __name__ == "__main__":
    for function in TABLES:
        print(f"\n{function.__name__}: {' '.join(function.__doc__.split())}")
        print(*function(), sep="\n")
    for test in ("sorted", "ratios"):
        print(f"\n{test}:", ", ".join(f"{c} {m:+.4f}({s:.4f})" for c, (m, s) in evaluation(test).items()))
    print(f"published offset minus formula: at most {published_offset():+.5f}; with 2.3% more holes {published_offset(DOUBLES):+.4f}")
    print("empty sites: difference of the distributions %.4f, mean %.2f, variance %.2f; missing atoms: mean %.2f, variance %.2f" % (published_distribution(), *histogram()))
    print("exchange before the end of the ramp:", ", ".join(f"{t} ms {growing_exchange(t):.3f}" for t in (2, 6, 10)), f"sum over the ramp {coupled_time():.2f} ms")
    print("difference between neighbouring chains in the published density: %.4f(%.4f), along the chains: %.4f(%.4f)" % (*alternation(), *alternation("x")))
    print("expected if all virtual hops are visible:", ", ".join(f"{moved_atoms(v):.4f}" for v in (*large_share(DOPING, 2.5), *large_share(DOPING, 3.0), DOUBLES)))
    print(f"expected error of the difference between the two kinds of pairs: {error_of_kinds():.4f}")
    print("direct images against the factor: at most %.4f across and %.4f along the chains" % scaling())
    print(f"one additional pair of empty sites two chains apart in every {rare_pairs():.0f} images would be the difference to the exchange only at T = 0.40 t_x")
    print("mean strength of the hopping between higher chains: %.1f to %.1f Hz" % mean_strength())
    print("changes with D = 24, their errors, and without them: %.4f %.4f %.4f; in the images %.4f" % (*typical_change(24, 48), bond_error()))
    density, chart, curves, cold = free_hole_test()
    print(f"free holes: density {density:.4f}, map {chart:.4f}, curves above T = 0.4 {curves:.4f}, below", {k: round(v, 3) for k, v in cold.items()})
    print("published simulation: doping of the images, published, local densities, image:", [tuple(round(float(v), 4) for v in simulation(d)) for d in SIMULATED])
    print("densities of the holes in the states:", {(m, b): tuple(round(float(network(m, b)[k]["doping"]), 3) for k in (0, -1)) for m, b in THEORIES}, "points above", COVERED)
