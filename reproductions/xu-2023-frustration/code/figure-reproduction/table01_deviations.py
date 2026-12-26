"""Table 1: size of the measured correlations, and mean absolute deviation of both theories, for every bond and every map."""
import numpy as np

from common import GENERATED, read
from compare import MAPS, THEORIES
from fig01_bonds import BONDS


def groups():
    """The rows of `comparison.csv` behind every line of the table, for each theory.

    The maps are scored without the central site and without the axial neighbours, which set the temperature of the experiment.
    """
    rows = read("comparison.csv")
    out = {f"{title}, five lattices": [r for r in rows if r["panel"] == "b" and (r["dx"], r["dy"]) == d] for d, title in BONDS.items()}
    left_out = ((0, 0), (1, 0), (0, 1))
    out |= {f"Map at $t'/t={tp:.2f}$": [r for r in rows if (r["panel"], r["tp"]) == ("a", tp) and (r["dx"], r["dy"]) not in left_out] for tp in MAPS}
    return {name: {t: [r for r in part if r["theory"] == t] for t in THEORIES} for name, part in out.items()}


def deviations():
    """Number of values, median error bar, mean size, and for each theory the mean absolute deviation and the number within the error bar."""
    out = {}
    for name, part in groups().items():
        value, error = (np.array([r[k] for r in part[THEORIES[0]]]) for k in ("value", "err_lo"))
        scores = [x for t in THEORIES for x in (np.mean([abs(r["residual"]) for r in part[t]]), sum(r["finding"] == "within" for r in part[t]))]
        out[name] = (len(value), np.median(error), np.mean(abs(value)), *scores)
    return out


def lines():
    """The rows of the table in Markdown."""
    for name, (points, error, size, fixed, fixed_within, averaged, averaged_within) in deviations().items():
        yield (f"| {name} | {points} | {error:.4f} | {size:.4f} | {fixed:.4f} | {fixed_within} | {averaged:.4f} | {averaged_within} |")


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_deviations.md").write_text(text + "\n", encoding="utf-8")
    print(text)
