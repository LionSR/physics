"""Table 1: mean absolute deviation of every model from the experiment, and chi-square, for both initial states."""
import numpy as np

from common import GENERATED
from compare import chi_square, deviation, errors, traces

CASES = (("equal", "printed"), ("two", "printed"), ("three", "printed"), ("individual", "printed"), ("three", "curves"), ("individual", "curves"))
"""Columns of the table. The last two have the inputs of the published curves."""
QUANTITIES = (r"$\langle\sigma^x\rangle$", r"$\langle\sigma^y\rangle$", r"$\langle\sigma^z\rangle$", "Total spin")


def lines():
    """The rows of the table in Markdown."""
    calculated = traces()
    for a in "xy":
        parts = [deviation(calculated[*case, a], a) for case in CASES]
        for k, quantity in enumerate(QUANTITIES):
            error = f"{np.median(errors()[a][:, k]):.3f}" if k < 3 else "not released"
            yield f"| $-{a}$ | {quantity} | {error} | " + " | ".join(f"{part[k]:.3f}" for part in parts) + " |"
        yield f"| $-{a}$ | $\\chi^2$ | | " + " | ".join(f"{chi_square(calculated[*case, a], a):.0f}" for case in CASES) + " |"


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_deviations.md").write_text(text + "\n", encoding="utf-8")
    print(text)
