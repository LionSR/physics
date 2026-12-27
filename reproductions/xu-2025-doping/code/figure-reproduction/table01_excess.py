"""Tables 1 and 2 of the report, and the tables of supplementary/checks.md for the exact simulation, the series expansion and the tensor network."""
import numpy as np

import checks
from common import GENERATED, read
from compare import (DISTANCES, FIDELITY, LARGE, NAMES, SMALL, STARTS, WHOLE, average, comparison, excess, expansion, half_filled, inside, measured, network,
                     network_points, published, sign, warm)

KIND = {"simple_update": "evolution only", "optimized": "optimized"}   # names of the preparation in the tables


def printed(value, error, digits=3):
    """A value with the error of its last digits in brackets, if it has one."""
    return (f"{value:+.{digits}f}" + (f"({error * 10**digits:.0f})" if np.isfinite(error) else "")).replace("-", "−")


def excesses():
    """Label, temperature, dopings and the mean excess with its error at the four distances, or None where nothing was published."""
    def row(label, temperature, points, reference, distances=DISTANCES):
        doping = 100 * points(distances[0])[0]
        dopings = f"{min(doping):.0f} to {max(doping):.0f}%" if len(doping) > 1 else f"{doping[0]:.0f}%"
        return label, temperature, dopings, [average(*excess(points(d2), reference, d2)) if d2 in distances else None for d2 in DISTANCES]

    yield row("Experiment, disk with radius 3", "0 to 0.1", lambda d2: measured(3, d2), 0)
    yield row("Experiment, disk with radius 5", "0 to 0.1", lambda d2: measured(5, d2), 0)
    yield row("Series expansion", "0.1", lambda d2: expansion(0.1, d2), 0.1, (1, 2))
    yield row("Series expansion", "0.15", lambda d2: expansion(0.15, d2), 0.15, (2,))
    for start in STARTS:
        yield row(f"Tensor network, {start}", "0", lambda d2, states=network(start=start, **LARGE): network_points(states, d2), 0)
    yield row("Tensor network, full stripes, optimized, 8 × 8 sites", "0", lambda d2: network_points(network(**SMALL), d2), 0)
    yield row("Experiment, warmer atoms", "0.264(4)", lambda d2: warm(0.264, d2), 0.264)
    yield row("Series expansion", "0.25", lambda d2: inside(expansion(0.25, d2)), 0.25, (1, 2))
    yield row("Exact simulation", "0.25", lambda d2: inside(published("DQMC", 0.25, d2)), 0.25)
    yield row("Experiment, warmer atoms", "0.332(7)", lambda d2: warm(0.332, d2), 0.332)
    yield row("Exact simulation", "0.33", lambda d2: inside(published("DQMC", 0.33, d2)), 0.33)


def scores():
    """Temperature, distances, number of values, number within the error, mean absolute difference and mean difference."""
    rows = list(comparison())
    for temperature in (0.0, 0.1):
        for name, group in (("1", (1,)), ("√2, 2, √5", (2, 4, 5))):
            chosen = [r for r in rows if r["T"] == temperature and r["d2"] in group]
            residual = np.array([r["residual"] for r in chosen])
            yield temperature, name, len(chosen), sum(r["finding"] == "within" for r in chosen), np.abs(residual).mean(), residual.mean()


def lines():
    """The rows of Tables 1 and 2 in Markdown."""
    for label, temperature, dopings, results in excesses():
        yield f"| {label} | {temperature} | {dopings} | " + " | ".join(printed(*r) if r else "" for r in results) + " |"
    for temperature, name, total, within, size, mean in scores():
        yield f"| {temperature:g} | {name} | {total} | {within} | {size:.3f} | {mean:+.3f} |".replace("-", "−")


def stripes():
    """Start, squared distance, share of the pairs that a stripe separates, and the correlations of the pairs on the same and on opposite sides."""
    rows = read("stripe_pairs.csv")
    for state in {r["state"]: None for r in rows}:
        start = next(s["start"] for s in network(state=state))
        for d2 in DISTANCES[1:]:
            pairs = {r["side"]: r for r in rows if (r["state"], r["d2"]) == (state, d2)}
            yield start, d2, pairs["opposite"]["share"], *((sign(d2) * pairs[side]["value"], pairs[side]["err"]) for side in ("same", "opposite"))


def state_cells(state):
    """Printed excess of one state over the approximate simulation of the ground state at the four distances."""
    return " | ".join(printed(value[0], error[0]) for value, error in (excess(network_points([state], d2), 0, d2) for d2 in DISTANCES))


def regions():
    """The rows of the three regions of the average on 8 x 8 sites in supplementary/checks.md."""
    for region, name in (("all", "all 64 sites"), ("interior", "inner 6 × 6"), ("center", "inner 4 × 4")):
        for label in WHOLE:
            state, = network(region=region, state=label)
            yield f"| {name} | {KIND[state['preparation']]} | {state['D']:.0f} | {100 * state['doping']:.1f}% | {state_cells(state)} |"


def single(points, temperature, distances=DISTANCES):
    """Doping and printed excess over the approximate simulation at the same temperature, for every published doping."""
    columns = [[printed(*x) for x in zip(*excess(points(d2), temperature, d2), strict=True)] for d2 in distances]
    for doping, *results in zip(points(distances[0])[0], *columns, strict=True):
        yield f"{100 * doping:.1f}% | " + " | ".join(results) + " |"


def series():
    """The rows of the series expansion in supplementary/checks.md."""
    for temperature in (0.1, 0.15, 0.25):
        for row in single(lambda d2, t=temperature: expansion(t, d2), temperature, (2,) if temperature == 0.15 else (1, 2)):
            yield f"| {temperature} | " + (row.replace(" | ", " |  | ", 1) if temperature == 0.15 else row)


def sums():
    """The rows of the sum over the distances in supplementary/checks.md."""
    for label, temperature, doping, near, far, total in checks.sums():
        yield f"| {label} | {temperature} | {100 * doping:.1f}% | " + " | ".join("" if x is None else f"{x[0]:.2f}({100 * x[1]:.0f})" for x in (near, far, total)) + " |"


def shifts():
    """The rows of the shift of the doping and of the camera in supplementary/checks.md."""
    for region in (3, 4, 5):
        cells = [[f"{v:.3f}".replace("-", "−") for v in checks.shift(region, d2)] for d2 in DISTANCES]
        yield f"| {region} | " + " | ".join(f"{value} ({low} to {high})" for value, low, high in cells) + " |"
    (low, first), (high, last) = checks.camera().items()
    nominal = [average(*excess(measured(3, d2), 0, d2))[0] for d2 in DISTANCES]
    for fidelity, values in ((low, first), (FIDELITY, nominal), (high, last)):
        yield f"| {fidelity:.3f} | " + " | ".join(printed(v, np.nan) for v in values) + " |"


def disks():
    """The rows of the largest disk in supplementary/checks.md."""
    for doping, parts, (value, low, high) in zip(measured(5, 1)[0], checks.long_distances(), checks.alternating_disk(), strict=True):
        cells = [f"{printed(mean, np.nan)}({1000 * small:.0f} to {1000 * large:.0f}) | {negative} of {number}" for mean, small, large, negative, number in parts]
        yield f"| {100 * doping:.1f}% | " + " | ".join(cells) + f" | {value:.1f}({10 * low:.0f} to {10 * high:.0f}) |"


def supplement():
    """The rows of the tables of supplementary/checks.md in Markdown."""
    yield from shifts()
    yield from ("| " + row for row in single(checks.exact_points, 0.25))
    yield from series()
    yield from sums()
    yield from disks()
    for start in STARTS:
        for state in network(start=start):
            energy = printed(state["energy_per_site"], state["energy_err"], 4) if np.isfinite(state["energy_per_site"]) else ""
            atoms = state["n_up"] + state["n_down"]
            yield f"| {start} | {state['lattice'].replace('x', ' × ')} | {atoms:.0f} | {KIND[state['preparation']]} | {state['D']:.0f} | {100 * state['doping']:.1f}% | {energy} | {state_cells(state)} |"
    yield from regions()
    for start, d2, share, same, opposite in stripes():
        yield f"| {start} | {NAMES[d2]} | {100 * share:.0f}% | {printed(*same)} | {printed(*opposite)} |"
    for region, name in (("interior", "inner sites"), ("all", "all sites")):
        for state in network(region=region, start="no holes", lattice="12x12"):
            results = [printed(*half_filled(state, d2)) if d2 in state["spin"] else "" for d2 in (1, 2, 4, 5, 8, 9)]
            yield f"| {name} | {state['D']:.0f} | " + " | ".join(results) + " |"


if __name__ == "__main__":
    text = "\n".join((*lines(), "", *supplement()))
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "tables.md").write_text(text + "\n", encoding="utf-8")
    print(text)
