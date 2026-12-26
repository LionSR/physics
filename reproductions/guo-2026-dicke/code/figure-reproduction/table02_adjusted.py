"""Table 2: deviations of both measurements from the four models with the printed inputs, and from individual couplings with adjusted inputs."""
import numpy as np

from common import GENERATED, read
from compare import FIRST, MODELS, SECOND, deviation, fitted, in_error_bars, traces

ADJUSTED = {"constants": "constants", "fluctuations": "constants and fluctuations", "spread": "constants and differences", "both": "all of these"}
"""Fits of the table and what they adjust. All of them use the printed mean phases of three groups."""


def average(trace, starts):
    """Mean deviation of the mean spin in error bars, and of the total spin, over both initial states of a measurement. `trace` gives the curve for each of them."""
    return np.mean([(in_error_bars(trace(a), a), deviation(trace(a), a)[3]) for a in starts], axis=0)


def values():
    """Name, number of adjusted inputs, and the averages for the first and for the second measurement."""
    calculated, curves = traces(FIRST) | traces(SECOND), fitted()
    for model, name in MODELS.items():
        inputs = "printed" if model == "individual" else "exact"
        yield name, 0, *(average(lambda a: calculated[model, inputs, a], starts) for starts in (FIRST, SECOND))
    count = {r["fit"]: int(r["fitted_inputs"]) for r in read("fits.csv")}
    for fit, name in ADJUSTED.items():
        yield f"{MODELS['individual']}, adjusted: {name}", count[fit], *(average(lambda a: curves[1, fit, a], starts) for starts in (FIRST, SECOND))


def lines():
    """The rows of the table in Markdown."""
    for name, count, *parts in values():
        yield f"| {name} | {count} | " + " | ".join(f"{spin:.1f} | {total:.2f}" for spin, total in parts) + " |"


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table02_adjusted.md").write_text(text + "\n", encoding="utf-8")
    print(text)
