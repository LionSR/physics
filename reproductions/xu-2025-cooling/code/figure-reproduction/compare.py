"""Compare the measured spin correlations with the theories. The other scripts in this folder import this one.

usage: compare.py

Calculates data/comparison.csv from the averaged spin samples in data/spin.csv and data/thermometer.csv and writes it to
generated/. NumPy is enough. supplementary/virtual_hops.md derives the formulas.
"""
import numpy as np

from common import GENERATED, read, write

U, T0 = 8.3, 0.046  # interaction and temperature of the experiment, in units of the hopping t
TEMPERATURES = (0.046, 0.1, 0.15, 0.25)  # temperatures at which spin.csv has all displacements
THEORIES = {"heisenberg": "Heisenberg model, spins only", "dressed": "Heisenberg model with virtual hops", "hubbard": "Hubbard model, exact simulation (published)"}
Y, X = np.indices((21, 21)) - 10  # displacements between two sites
D2 = X**2 + Y**2
SIGN = 1 - 2 * (D2 % 2)  # +1 for two sites of the same sublattice, -1 for opposite sublattices
MOMENT = D2 <= 36  # the 113 displacements of the squared staggered moment


def spins(temperature):
    """Correlations of the Heisenberg model for every displacement up to ten sites, and zero beyond."""
    table = {(r["dx"], r["dy"]): r["C"] for r in read("spin.csv") if r["T"] == temperature}
    c = np.zeros(D2.shape)
    for i, j in np.argwhere(D2 <= 100):
        a, b = abs(X[i, j]), abs(Y[i, j])
        c[i, j] = table[max(a, b), min(a, b)]
    return c


def virtual_hops(c, u=U):
    """Correlations in an image that catches the virtual hops, to second order in t/U. Valid up to nine sites."""
    w = 1 / u**2
    neighbours = np.zeros_like(c)
    neighbours[1:] += c[:-1]
    neighbours[:-1] += c[1:]
    neighbours[:, 1:] += c[:, :-1]
    neighbours[:, :-1] += c[:, 1:]
    out = c + 2 * w * (neighbours - 4 * c)
    bond = D2 == 1
    out[bond] -= w * (1 + c[bond])
    out[D2 == 0] += 4 * w * (1 + c[bond].mean())
    return out


def moments(row, u=U):
    """Squared staggered moment without and with virtual hops, from a row of thermometer.csv."""
    m = row["moment"]
    return m, m + 8 / u**2 * (row["shifted"] - m + (1 + row["nearest"]) / 113)


def staggered(c, squares):
    """Mean correlation at each squared distance, positive for antiferromagnetic order."""
    return np.array([(SIGN * c)[D2 == d2].mean() for d2 in squares])


def source(series):
    return [r for r in read("source.csv") if r["series"] == series]


def measured():
    """Squared distances, correlations and error bars of Fig. 3d."""
    return np.transpose([(r["d2"], r["value"], r["err_lo"]) for r in source("radial")])


def published(temperature, panel="3d", u=8, sites=144, boundary="open"):
    """A published simulation of the Hubbard model as {squared distance: correlation}."""
    setting = panel, temperature, u, sites, boundary
    return {r["d2"]: r["value"] for r in read("published_simulations.csv") if tuple(r[k] for k in ("panel", "T", "U", "sites", "boundary")) == setting}


def published_moment(temperature):
    """The published moment at U/t = 8.3, which gives the temperature of the experiment."""
    return np.interp(temperature, *np.transpose([(r["x"], r["value"]) for r in source("calibration")]))


def simulation(temperature=T0):
    """The published simulation between T = 0 and T/t = 0.1. The correlations follow the temperature dependence of the published moment."""
    cold, warm = published(0), published(0.1)
    cooled = published_moment(0)
    weight = (cooled - published_moment(temperature)) / (cooled - published_moment(0.1))
    return {d2: (1 - weight) * cold[d2] + weight * warm[d2] for d2 in cold}


def predictions(squares, temperature=T0):
    """Staggered correlations of all theories at the given squared distances. Not published: nan."""
    c, exact = spins(temperature), simulation(temperature) if temperature <= 0.1 else published(temperature)
    return {"heisenberg": staggered(c, squares), "dressed": staggered(virtual_hops(c), squares), "hubbard": np.array([exact.get(d2, np.nan) for d2 in squares])}


def score(prediction, value, error):
    """Number of distances, number within the error bars, mean absolute and mean signed difference."""
    known = np.isfinite(prediction)
    difference = (prediction - value)[known]
    return len(difference), int((np.abs(difference) <= error[known]).sum()), np.abs(difference).mean(), difference.mean()


def resolved():
    """True if the numerical errors of every prediction in comparison.csv are smaller than the error bar of the measurement."""
    d2, _, error = measured()
    width = dict(zip(d2, error))
    errors = read("errors.csv")
    largest = {r["d2"]: 0 for r in errors}
    for r in errors:
        if r["T"] == T0:
            largest[r["d2"]] = max(largest[r["d2"]], *(abs(r[k]) for k in ("mc_se", "shift", "direct", "size")))
    scan, limit = read("thermometer.csv"), source("moment")[0]["err_lo"]
    steady = all(r[f"{t}_rhat"] <= 1.05 and r[f"{t}_share"] < 0.8 and max(abs(r[f"{t}_{k}"]) for k in ("se", "shift", "direct")) <= limit
                 for r in scan for t in ("heisenberg", "dressed"))
    return steady and all(largest[k] <= width[k] for k in width)


def comparison():
    """One row for every measured distance and for the moment, for the two theories that are calculated here."""
    d2, _, _ = measured()
    theories = predictions(d2)
    statistical = {(r["theory"], r["d2"]): r["mc_se"] for r in read("errors.csv") if r["T"] == T0}
    cold = next(r for r in read("thermometer.csv") if r["T"] == T0)
    for k, theory in enumerate(("heisenberg", "dressed")):
        for r, prediction in zip(source("radial"), theories[theory]):
            inside = r["value"] - r["err_lo"] <= prediction <= r["value"] + r["err_hi"]
            yield dict(theory=theory, observable="d · Staggered correlation", **{c: r[c] for c in ("value", "err_lo", "err_hi", "x", "d2", "cell")}, panel="3d",
                       x_label="Distance (sites)", prediction=prediction, sign=(-1.0) ** r["d2"], mc_se=statistical[theory, r["d2"]],
                       finding="within" if inside else "outside", reason="")
        r = source("moment")[0]
        yield dict(theory=theory, observable="f · Squared moment (calibration)", **{c: r[c] for c in ("value", "err_lo", "err_hi", "x", "cell")}, d2="", panel="3f",
                   x_label="T/t", prediction=moments(cold)[k], sign=1.0, mc_se=cold[f"{theory}_se"], finding="inconclusive", reason="temperature_calibration")


def table():
    """The rows in the format of data/comparison.csv, with all digits."""
    for r in comparison():
        row = dict(task="xu-cold-spin", theory=r["theory"], id=f"xu25-{r['panel']}-{r['cell']}", observable=r["observable"], value=r["value"], err_lo=r["err_lo"],
                   err_hi=r["err_hi"], prediction=r["prediction"], residual=r["prediction"] - r["value"], raw_value=r["value"] * r["sign"],
                   raw_prediction=r["prediction"] * r["sign"], mc_se=r["mc_se"], finding=r["finding"], reason=r["reason"], x=r["x"], x_label=r["x_label"], d2=r["d2"],
                   T=T0, panel=r["panel"], cell=r["cell"])
        yield {k: repr(float(v)) if isinstance(v, float) else v for k, v in row.items()}


def largest_difference(rows, stored):
    """Largest difference between two tables. Every text must be the same."""
    worst = 0.0
    for new, old in zip(rows, stored, strict=True):
        assert list(new) == list(old), "the columns differ"
        for key, text in old.items():
            if isinstance(text, float) and np.isfinite(text):
                worst = max(worst, abs(float(new[key]) - text))
            else:
                assert new[key] == ("" if isinstance(text, float) else text), (key, new[key], text)
    return worst


if __name__ == "__main__":
    assert resolved(), "a numerical error exceeds the error bar of the measurement"
    rows = list(table())
    write(GENERATED / "comparison.csv", rows)
    print(f"{len(rows)} rows, largest difference from data/comparison.csv: {largest_difference(rows, read('comparison.csv')):.1e}")
