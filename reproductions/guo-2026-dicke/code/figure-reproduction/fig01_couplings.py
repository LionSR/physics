"""Fig. 1: couplings of the 60 ions, on the crystal and ordered by size, with the values that the models use."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from common import GRAY, plt, read, save
from compare import MODELS, PRINTED
from style import COLOR, LINE

CENTER, SCALE = (647.5, 243.5), 6.03
"""Pixel of the origin and pixels per micrometre, from the ticks of Fig. 7(a) of the paper."""


def main():
    ions = read("calibration60.csv")
    x, y, g, reading = (np.array([r[k] for r in ions]) for k in ("x_px", "y_px", "g_khz", "window_sensitivity_khz"))
    colors = LinearSegmentedColormap.from_list("coupling", ["#E9DDEE", COLOR["individual"], "#2E0F38"])
    fig, (top, low) = plt.subplots(2, 1, figsize=(7.2, 4.1), height_ratios=(1, 2.7), layout="constrained")

    dots = top.scatter((x - CENTER[0]) / SCALE, (CENTER[1] - y) / SCALE, c=g, cmap=colors, vmin=0, vmax=0.35, s=34, edgecolors=GRAY, linewidths=0.4)
    top.set(aspect="equal", xlim=(-78, 78), ylim=(-11, 11), yticks=[-5, 0, 5], xlabel="Position along the crystal (µm)", ylabel="µm")
    top.set_title("a  The 60 ions of the crystal")
    fig.colorbar(dots, ax=top, label="Coupling (kHz)", ticks=[0, 0.1, 0.2, 0.3], shrink=0.95, aspect=9, pad=0.01).outline.set_linewidth(0.4)

    order, number = np.argsort(g), np.arange(1, 61)
    low.errorbar(number, g[order], yerr=reading[order], fmt="none", ecolor=GRAY, elinewidth=0.7)
    low.scatter(number, g[order], c=g[order], cmap=colors, vmin=0, vmax=0.35, s=22, edgecolors=GRAY, linewidths=0.4, zorder=3)
    for model, couplings in PRINTED.items():
        edges = np.linspace(0.5, 60.5, len(couplings) + 1)
        low.plot(np.repeat(edges, 2)[1:-1], np.repeat(sorted(couplings), 2), color=COLOR[model], **LINE[model])
    for model, place in {"equal": (1, 0.169), "two": (31.3, 0.236), "three": (41.3, 0.266), "individual": (52.5, 0.325)}.items():
        low.text(*place, MODELS[model], color=COLOR[model], ha="right" if model == "individual" else "left")
    low.set(xlim=(0, 61), ylim=(0, 0.37), xticks=[1, 15, 30, 45, 60], xlabel="Ion, in the order of the couplings", ylabel=r"Coupling $g/2\pi$ (kHz)")
    low.set_title("b  Values used by the models")
    save(fig, "fig1")


if __name__ == "__main__":
    main()
