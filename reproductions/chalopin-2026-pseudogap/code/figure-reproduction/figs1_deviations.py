"""Fig. S1: difference between calculation and experiment for all 119 data sets, both distances and all four theories."""
from checks import values
from common import INK, plt, save
from compare import THEORIES
from fig01_temperature import STYLES
from fig03_bound import CLASSES
from table01_deviations import PAIRS

RANGES = (-0.065, 0.085), (-0.065, 0.085), (-0.07, 0.46), (-0.07, 0.46)
"""Vertical range of every column."""
SMALL = dict(ms=3, mew=0.7, elinewidth=0.6)


def main():
    v = values()
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.1), sharex=True, layout="constrained")
    for row, (d, pair) in zip(axes, PAIRS.items()):
        for ax, theory, span in zip(row, STYLES, RANGES):
            lowest = 0.0
            for limit, style, _ in CLASSES:
                here = (v["distance"] == d) & (abs(v["delta"]) >= lowest) & (abs(v["delta"]) < limit)
                ax.errorbar(v["T"][here], (-1) ** d * (v[theory] - v["value"])[here], yerr=v["err_lo"][here], color=STYLES[theory]["color"], **style, **SMALL)
                lowest = limit
            ax.axhline(0, color="0.6", lw=0.6, zorder=0)
            ax.set_ylim(span)
        for ax in row[1::2]:
            ax.tick_params(labelleft=False)
        row[0].set_ylabel(f"{pair},\ncalculated − measured")
    for ax, theory in zip(axes[0], STYLES):
        ax.set_title(THEORIES[theory].replace(" ", "\n", 1))
    for ax in axes[1]:
        ax.set_xlabel("Temperature $T/t$")
    handles = [axes[0, 0].errorbar([], [], yerr=[], color=INK, **style, **SMALL) for _, style, _ in CLASSES]
    fig.legend(handles, [name for *_, name in CLASSES], loc="outside upper left", ncols=3)
    save(fig, "figs1")


if __name__ == "__main__":
    main()
