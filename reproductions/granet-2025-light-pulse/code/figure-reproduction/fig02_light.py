"""Fig. 2: pair correlation after the pulse for single displacements, with the field along the diagonal and along one axis."""
from common import GRAY, INK, plt, read, save
from fig01_time import RAW, SERIES

DISPLACEMENTS = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)]
GROUPS = {0.5: "nearest\nneighbours", 2.5: "diagonal\nneighbours", 4.5: "two sites\nalong an axis"}
STEPS = {"light-2": 2, "dark-2": 2, "light-12": 12, "horizontal-2": 2, "horizontal-12": 12}  # end of the pulse


def correlations():
    """Pair correlation after the pulse, by circuit and displacement: mean of the two clusters and their difference."""
    values = {}
    for r in read("displacements.csv"):
        if r["boundaries"] == "all" and r["step"] == STEPS[r["circuit"]]:
            values.setdefault((r["circuit"], (int(r["x"]), int(r["y"]))), []).append(r["value"])
    return {key: (sum(v) / 2, abs(v[0] - v[1])) for key, v in values.items() if len(v) == 2}


def measured():
    """Raw values and errors after the diagonal pulse by displacement, and after the horizontal pulse by direction."""
    pairs = {(int(r["x"]), int(r["y"])): (r["value"], r["error"]) for r in read("pair_map.csv") if r["stage"] == "pulse"}
    bonds = {r["observable"]: (r["value"], r["error"]) for r in read("measured.csv") if r["stage"] == "horizontal"}
    return pairs, bonds


def main():
    calculated, (pairs, bonds) = correlations(), measured()
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True, layout="constrained", width_ratios=(3, 1.25))
    columns = {left: [(pairs[r], r, "light") for r in DISPLACEMENTS],
               right: [(bonds["bond_x"], (1, 0), "horizontal"), (bonds["bond_y"], (0, 1), "horizontal")]}
    for ax, entries in columns.items():
        ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        for x, (point, r, field) in enumerate(entries):
            ax.errorbar(x - 0.27, point[0], yerr=point[1], **RAW)
            for k, (circuit, (_, style)) in enumerate(SERIES.items()):
                value, spread = calculated[circuit.replace("light", field), r]
                ax.errorbar(x - 0.09 + 0.18 * k, value, yerr=spread / 2, fmt=style["marker"], ms=5.5, mew=0, color=style["color"], elinewidth=1)
    left.set_title("a  Field along the diagonal")
    right.set_title("b  Field along $x$")
    left.set(xlim=(-0.6, 5.6), ylabel=r"Pair correlation $P(x,y)$")
    notes = {(1, 1): "\nalong field", (1, -1): "\nacross field"}
    left.set_xticks(range(6), [f"({x}, {y})".replace("-", "−") + notes.get((x, y), "") for x, y in DISPLACEMENTS])
    right.set(xlim=(-0.6, 1.6))
    right.set_xticks(range(2), ["(1, 0)\nalong field", "(0, 1)\nacross field"])
    for x, text in GROUPS.items():
        left.text(x, 0.102, text, ha="center", va="top", color=INK)
    for x in (1.5, 3.5):
        left.axvline(x, color="0.88", lw=0.6, zorder=0)
    for x, (dx, dy) in enumerate(DISPLACEMENTS):
        left.text(x, -0.062, "−" if (dx + dy) % 2 else "+", ha="center", va="center", color=GRAY, fontsize=10)
    left.text(-0.55, -0.0545, "sign in η pairing:", color=GRAY, va="center")
    left.set_ylim(-0.069, 0.106)
    handles = [left.errorbar([], [], yerr=[], **RAW)]
    handles += [left.plot([], [], ls="", marker=s["marker"], ms=5.5, mew=0, color=s["color"])[0] for _, s in SERIES.values()]
    fig.legend(handles, ["Device, raw", *(label for label, _ in SERIES.values())], loc="outside upper left", ncols=4, columnspacing=1.6)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
