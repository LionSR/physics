"""Fig. 2: hole minus doublon at equal distance from half filling, measured and in three theories."""
import numpy as np

from common import BLUE, INK, plt, read, save
from compare import asymmetry
from fig01_theories import LABELS, SKETCHES, THEORIES, sketch


def main():
    rows, mixture = read("asymmetry.csv"), asymmetry(read("comparison.csv"), "unsigned")
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 3.9), sharex=True, layout="constrained")
    for ax, name in zip(axes.flat, dict.fromkeys(r["observable"] for r in rows)):
        here = [r for r in rows if r["observable"] == name]
        x = [(r["doublon_doping"] - r["hole_doping"]) / 2 for r in here]
        value, value_err, y, y_err, cylinder = (np.array([r[k] for r in here]) for k in ("value", "value_err", "prediction", "prediction_err", "cylinder"))
        curves = {"signed": y, "unsigned": [r["prediction"] for r in mixture if r["observable"] == name], "cylinder": cylinder}
        handles = [ax.errorbar(x, value, yerr=value_err, fmt="o", mfc="white", color=INK, elinewidth=0.8, zorder=4)]
        handles += [ax.plot(x, curves[t], color=BLUE if t == "signed" else INK, **style)[0] for t, (_, style) in THEORIES.items()]
        ax.fill_between(x, y - y_err, y + y_err, color=BLUE, alpha=0.25, lw=0)
        ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        ax.set_title(name.replace(" · ", "  "))
        ax.set(ylabel=r"$\Delta$" + LABELS[name[:2]], xlim=(0, 0.31))
        dopants, spins, _ = SKETCHES[name[:2]]
        sketch(ax, dopants, spins, {"3D": "lower left", "3E": "upper right"}.get(name[:2], "lower right"))
    for ax in axes[1]:
        ax.set_xlabel(r"Distance from half filling $|\delta|$")
    fig.legend(handles, ["Experiment", *(label for label, _ in THEORIES.values())], loc="outside upper left", ncols=4, columnspacing=1.6)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
