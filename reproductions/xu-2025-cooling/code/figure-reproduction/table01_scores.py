"""Table 1: agreement of the theories with the measured correlations, at the published temperature and at the one that spins only would give."""
import numpy as np

from common import GENERATED
from compare import T0, THEORIES, measured, predictions, score

OWN = 0.15  # temperature at which the theory with spins only has the measured moment (Fig. 2a)
ROWS = (("heisenberg", T0, ""), ("dressed", T0, ""), ("hubbard", T0, ""), ("heisenberg", OWN, ", at its own temperature"))


def scores(theory, temperature):
    """Scores at all measured distances and at the 26 distances of the published simulation. None where a theory has no prediction."""
    d2, value, error = measured()
    y = predictions(d2, temperature)
    common = np.isfinite(y["hubbard"])
    every = score(y[theory], value, error) if np.isfinite(y[theory]).all() else None
    return every, score(y[theory][common], value[common], error[common])


def lines():
    """The rows of the table in Markdown."""
    for theory, temperature, note in ROWS:
        cells = []
        for result in scores(theory, temperature):
            cells += ["–", "–", "–"] if result is None else [f"{result[1]}", f"{result[2]:.3f}", f"{result[3]:+.3f}".replace("-", "−")]
        yield f"| {THEORIES[theory]}{note} | {temperature:g} | " + " | ".join(cells) + " |"


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_scores.md").write_text(text + "\n", encoding="utf-8")
    print(text)
