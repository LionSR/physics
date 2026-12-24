"""Table 1: mean absolute deviation of every theory from the experiment, for each correlation function."""
import numpy as np

from common import GENERATED, read
from compare import PANELS


def deviations():
    """Points, median error bar and mean absolute deviations of the Monte Carlo, the mixture and the cylinder, for each panel."""
    rows = read("comparison.csv")
    out = {}
    for panel in PANELS:
        signed, unsigned = ([r for r in rows if r["observable"].startswith(panel) and r["theory"] == t] for t in ("signed", "unsigned"))
        out[panel] = (len(signed), np.median([r["err_lo"] for r in signed]),
                      *(np.mean([abs(r["residual"]) for r in part]) for part in (signed, unsigned)),
                      np.mean([abs(r["cylinder"] - r["value"]) for r in signed]))
    return out


def lines():
    """The rows of the table in Markdown."""
    for panel, (points, error, signed, unsigned, cylinder) in deviations().items():
        digits = 3 if panel == "3F" else 4
        cells = ["sets T" if np.isnan(x) else f"{x:.{digits}f}" for x in (error, signed, unsigned, cylinder)]
        yield f"| {panel} | {PANELS[panel][0]} | {points} | " + " | ".join(cells) + " |"


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_deviations.md").write_text(text + "\n", encoding="utf-8")
    print(text)
