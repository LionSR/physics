"""Quantities derived from the tables, shared by the figure, the table and the claim check."""
import numpy as np

from common import read, value

NEAR = ("square bond", "diamond bond", "across")  # the three correlations next to the dopant
CLUSTERS = {"pinned": 1, "cross": 5, "square": 9, "diamond": 13}  # sites on which the hole can move
TEMPERATURES = (0.5, 0.3333, 0.25)  # in units of t


def experiment(panel, theory):
    """Doping, measured value and error, prediction and its error of one panel of the experiment, sorted by doping."""
    rows = sorted((r for r in read("comparison.csv", theory=theory) if r["observable"].startswith(panel)), key=lambda r: r["doping"])
    return (np.array([r[k] if r[k] != "" else np.nan for r in rows]) for k in ("doping", "value", "err_lo", "prediction", "mc_se"))


def no_doublon_factor(T):
    """Ratio of the nearest-neighbour correlation without and with virtual doublons, exact on twelve sites at half filling."""
    return value(read("no_doublons.csv"), "ratio", T=T, observable="C2(1)")


def superposition_ratio(T, state="single exchanges"):
    """Nearest-neighbour correlation of the superposition over the reference: {sites: (ratio, error)}."""
    rows = read("half_filling.csv", T=T, state=state, observable="C2(1)")
    return {int(r["sites"]): (r["value"] / r["reference"], abs(r["value"] / r["reference"]) * np.hypot(r["error"] / r["value"], r["reference_error"] / r["reference"])) for r in rows}


def window_ratio(T, weights="exact", window="3x3"):
    """The same for spins sampled from additive windows, which contain no doublons."""
    out, factor = {}, no_doublon_factor(T)
    for r in read("windows.csv", T=T, weights=weights, window=window, observable="C2(1)"):
        full = read("half_filling.csv", T=T, state="single exchanges", observable="C2(1)", sites=r["sites"])[0]
        reference = full["reference"] * factor
        out[int(r["sites"])] = (r["value"] / reference, abs(r["value"] / reference) * np.hypot(r["error"] / r["value"], full["reference_error"] / full["reference"]))
    return out


def limited_deviation(sites, tprime, T, limits):
    """Mean deviation next to the dopant over the mean size of the three correlations, for a limited number of hops and exchanges."""
    rows = read("truncated.csv", sites=sites, tprime=tprime, T=T)
    return np.sum([abs(value(rows, "deviation", limits=limits, observable=o)) for o in NEAR]) / np.sum([abs(value(rows, limits="all", observable=o)) for o in NEAR])


def exact_near(tprime, T, sites=20, boundary="mean"):
    """Exact correlations next to the dopant and their errors, on the `periodic` torus or as the `mean` over periodic and antiperiodic boundaries."""
    rows = read("boundaries.csv", sites=sites, tprime=tprime, T=T, boundary=boundary)
    return [np.array([value(rows, c, observable=o) for o in NEAR]) for c in ("value", "error")]


def local_near(tprime, T, sites, cluster="diamond"):
    """The same from weights that are local everywhere."""
    rows = read("local_weights.csv", sites=sites, tprime=tprime, T=T, cluster=cluster)
    return [np.array([value(rows, c, observable=o) for o in NEAR]) for c in ("value", "error")]


def cluster_near(tprime, T, sites, cluster="diamond"):
    """The same from the exact weight of the spins on the whole lattice with the hole at rest and one factor for its motion in the cluster."""
    rows = read("clusters.csv", sites=sites, tprime=tprime, T=T, weights=cluster)
    return [np.array([value(rows, observable=o) for o in NEAR])]


def deviation(calculation, sites, tprime, T, cluster="diamond", boundary="mean"):
    """Mean deviation of `local_near` or `cluster_near` from the exact correlations, relative to their mean size."""
    exact = exact_near(tprime, T, sites, boundary)[0]
    return np.mean(np.abs(calculation(tprime, T, sites, cluster)[0] - exact)) / np.mean(np.abs(exact))


def model_deviation(tprime, T, column="exact"):
    """The same measure for the second-order model against the Hubbard model at U = 11.2t, one hole on 12 sites.

    `column` is `exact` or, for the states of the Hubbard model without doublons, `exact_without_doublons`.
    """
    hubbard = read("dopants_twelve_sites.csv", electrons=11, tprime=tprime, U=11.2, T=T)
    model = read("clusters.csv", sites=12, tprime=tprime, T=T, weights="exact")
    near = np.array([value(hubbard, column, observable=f"hole: {o}") for o in NEAR])
    return np.abs([value(model, observable=o) for o in NEAR] - near).sum() / np.abs(near).sum()
