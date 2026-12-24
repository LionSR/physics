"""Fig. 3: nearest-neighbour correlation at three temperatures, and the temperature that it gives for every setting."""
import numpy as np

from common import BLUE, GOLD, INK, RUST, plt, read, save
from compare import SIDES, fits_of, read_points

ISOTHERMS = {0.25: BLUE, 0.35: GOLD, 0.5: RUST}


def columns(rows, *names):
    rows = sorted(rows, key=lambda r: r["doping"])
    return (np.array([r[k] for r in rows]) for k in names)


def main():
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
    for side, fit in fits_of(read_points(), "C2 1,0").items():
        x = SIDES[side] * np.linspace(0, 0.31, 63)
        for T, color in ISOTHERMS.items():
            left.plot(x, fit(x, T)[0], color=color, lw=1.4)
    published = [r for r in read("tensor_network.csv") if r["panel"] == "S7A"]
    for (T, color), height in zip(ISOTHERMS.items(), (0.05, 0.14, 0.23)):
        x, y = columns((r for r in published if r["T"] == T), "doping", "value")
        left.plot(x, y, color=color, lw=0.9, ls=(0, (4, 2)))
        left.annotate(f"T/t = {T:g}", (0.02, height), xycoords="axes fraction", color=color)
    measured = read("measured.csv")
    x, y, error = columns((r for r in measured if r["panel"] == "2A"), "doping", "value", "value_err")
    left.errorbar(x, y, yerr=error, fmt="o", mfc="white", color=INK, elinewidth=0.7, zorder=4)
    left.set(xlabel=r"Doping $\delta$", ylabel=r"$C^{(2)}(1)$", xlim=(-0.32, 0.33), title="Nearest neighbours")
    x, T, error = columns(read("temperatures.csv"), "doping", "T", "T_err")
    right.errorbar(x, T, yerr=error, fmt="o", color=BLUE, elinewidth=0.7, label="8 × 8 torus, this work")
    x, T, error = columns((r for r in measured if r["panel"] == "S7B"), "doping", "value", "value_err")
    right.errorbar(x, T, yerr=error, fmt="s", mfc="white", color=INK, elinewidth=0.7, zorder=1, label="16 × 4 cylinder (published)")
    right.set(xlabel=r"Doping $\delta$", ylabel="Temperature T/t", xlim=(-0.32, 0.33), ylim=(0.18, 0.52), title="Temperature of the experiment")
    right.legend(loc="upper center")
    save(fig, "fig3")


if __name__ == "__main__":
    main()
