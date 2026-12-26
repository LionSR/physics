"""Table 1: distance of the points with all steps of error mitigation from both theories."""
import sys

import numpy as np

from common import FULL, GENERATED, ROOT, read

sys.path.insert(0, str(ROOT / "code/src"))
from model import Model  # noqa: E402
from run import GRID  # noqa: E402

COUPLINGS = {0.737: float(GRID[3]), 1.14: float(GRID[4])}
PANELS = {"2b": r"$\rho$, $g=1.14$", "2d": r"$\rho$, $g=0.737$", "4a": r"$p_{\mathrm{mes}}$, $g=1.14$",
          "4b": r"$p_{\mathrm{bar}}$, $g=1.14$", "4c": r"$\langle H_B\rangle$, $g=1.14$"}


def predict(model, row):
    """Value of the ground state of the model for a row of measured.csv or published_exact.csv."""
    state = model.ground(COUPLINGS[row["coupling"]], row["m"])
    state["baryons"] = (state["density"] - state["mesons"]) / 2
    return state[row["quantity"]]


def scores():
    """For every panel the number of points, and for both theories the number within the error bar and the mean absolute deviation."""
    models = {n: Model(int(n)) for n in (1.0, FULL)}
    table = {}
    for panel in PANELS:
        rows = [r for r in read("measured.csv") if (r["figure"], r["stage"]) == (panel, "REM+ODR+PS")]
        error = np.array([r["error"] for r in rows])
        table[panel] = [len(rows)]
        for model in models.values():
            deviation = np.array([abs(predict(model, r) - r["value"]) for r in rows])
            table[panel] += [int((deviation <= error).sum()), float(deviation.mean())]
    return table


def lines():
    """Rows of the table in the report."""
    return [f"| {p}, {name} | {n} | {a} | {x:.3f} | {b} | {y:.3f} |" for (p, name), (n, a, x, b, y) in zip(PANELS.items(), scores().values())]


if __name__ == "__main__":
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_scores.md").write_text("\n".join(lines()) + "\n", encoding="utf-8")
    print("\n".join(lines()))
