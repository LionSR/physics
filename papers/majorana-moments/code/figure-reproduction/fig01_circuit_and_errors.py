"""Fig. 1: circuit, double occupancy and range of the correlations against the interaction phase, and errors of the simulations."""
import numpy as np
from common import BLUE, GRAY, GRID, INK, ORANGE, PROCESSOR, plt, read, save, value
from matplotlib.patches import Rectangle

fig = plt.figure(figsize=(7.05, 1.66))
panels = [fig.add_axes((x, y, w, h)) for x, y, w, h in ((0.012, 0.08, 0.235, 0.79), (0.312, 0.2, 0.175, 0.6), (0.555, 0.2, 0.165, 0.67), (0.8, 0.2, 0.19, 0.67))]
for x, letter in zip((0.004, 0.26, 0.505, 0.747), "abcd"):
    fig.text(x, 0.935, f"({letter})", fontsize=8.5)

# (a) six sites, three steps: columns are layers, vertical bars are hops
ax = panels[0]
ax.set_axis_off()
ax.set(xlim=(-1.1, 9.6), ylim=(6.15, -1.35))
for j in range(6):
    ax.plot((-0.45, 9.4), (j, j), color=GRID, lw=0.6, zorder=0)
    ax.text(-0.75, j, (r"$\downarrow$", r"$\uparrow$")[j % 2], ha="center", va="center", fontsize=8, color=INK)
for left, bond, color, name in ((1.2, 0, "#f3e3a4", "E"), (4.1, 3, "#c5dcf5", "O")):
    ax.add_patch(Rectangle((left, bond - 0.09), 3.5, 1.18, facecolor=color, edgecolor="none", zorder=0.5))
    for x in (left + 0.3, left + 3.2):
        ax.text(x, bond + 0.5, f"${name}$", ha="center", va="center", fontsize=7.5, color=INK)


def layer(x, kind):
    for j in range(5):
        up = (j % 2 == 0) == (kind == "A")
        ax.add_patch(Rectangle((x - 0.13, j + 0.1), 0.26, 0.8, facecolor=INK if up else "white", edgecolor=INK, lw=0.7, zorder=3))
    ax.text(x, 5.72, f"${kind}$", ha="center", va="center", fontsize=7.5)


def interaction(x):
    ax.plot([x] * 6, range(6), "o", color=GRAY, ms=3.4, zorder=3)
    ax.text(x, 5.72, r"$K_\varphi$", ha="center", va="center", fontsize=7.5)


for x, kind in ((0.4, "A"), (2.6, "B"), (3.3, "B"), (5.5, "A"), (6.2, "A"), (8.4, "B")):
    layer(x, kind)
for x in (1.5, 4.4, 7.3):
    interaction(x)
for left, right, label in ((0.1, 2.9, "step 1"), (3.0, 5.8, "step 2"), (5.9, 8.7, "step 3")):
    ax.annotate("", (left, -0.62), (right, -0.62), arrowprops={"arrowstyle": "|-|,widthA=0.15,widthB=0.15", "lw": 0.6, "color": GRAY, "shrinkA": 0, "shrinkB": 0})
    ax.text((left + right) / 2, -1.02, label, ha="center", va="center", fontsize=6.5, color=GRAY)

# (b) double occupancy after 30 steps
ax = panels[1]
rows = read("correlations.csv", step=30.0)
curve = sorted((r["phase"], r["double_occupancy"]) for r in rows if r["source"] == "moments 384")
phase, density = np.array(curve).T
low = phase <= np.pi / 2 + 1e-3
ax.plot(phase[low] / np.pi, density[low], color=BLUE)
ax.plot(1 - phase[low] / np.pi, density[low], color=BLUE, ls=(0, (3, 1.6)))
high = ~low
ax.plot(phase[high][::3] / np.pi, density[high][::3], "o", ms=3, mfc="white", mec=BLUE, mew=0.8)
free = value(rows, "double_occupancy", source="exact", phase=0.0)
ax.axhline(free, color=GRAY, lw=0.7, ls=(0, (1, 1.5)), zorder=0)
ax.text(0.5, free + 0.006, "no interaction", ha="center", fontsize=6.5, color=GRAY)
ax.plot(0.4 / np.pi, value(rows, "double_occupancy", source="processor"), "D", ms=3.2, color=INK)
ax.text(0.24, 0.213, "processor", fontsize=6.5, va="center", color=INK)
ax.set(xlim=(0, 1), ylim=(0, 0.28), xlabel=r"phase $\varphi=|U|\Delta t$", ylabel="double occupancy", xticks=(0, 0.5, 1))
ax.set_xticklabels(("0", r"$\pi/2$", r"$\pi$"))
top = ax.secondary_xaxis("top", functions=(lambda x: x * np.pi / 0.2, lambda u: u * 0.2 / np.pi))
top.set_xticks((0, 4, 8, 12))
top.tick_params(labelsize=6.5, pad=1.5)
top.set_xlabel(r"$|U|/J$ in the experiment", fontsize=6.5, labelpad=2)

# (c) range of the correlations after 30 steps
ax = panels[2]
curve = sorted((r["phase"], r["range"]) for r in rows if r["source"] == "transverse" and r["phase"] < 1.58)
phase, distance = np.array(curve).T
ax.plot(phase / np.pi, distance, "-", color=INK, lw=1)
ax.plot(phase / np.pi, distance, "o", color=INK, ms=2.8)
ax.axhline(14, color=ORANGE, lw=0.8, ls=(0, (3, 1.6)), zorder=0)
ax.text(0.5, 13.5, "width of a window", color=ORANGE, fontsize=6.5, ha="right", va="top")
ax.set(xlim=(-0.012, 0.512), ylim=(0, 16.5), ylabel="range (sites)", yticks=(0, 5, 10, 15))

# (d) error against the phase
ax = panels[3]
errors = read("errors.csv", sites=60.0)
for method, size, color, marker in (("moments", 96, BLUE, "o"), ("cores", 14, ORANGE, "s")):
    chosen = sorted((r["phase"], r["occupations"], r["pairs"]) for r in errors if r["method"] == method and r["size"] == size and r["phase"] < 1.58)
    x, one, two = np.array(chosen).T
    for y, face, style in ((one, color, "-"), (two, "white", (0, (3, 1.6)))):
        ax.plot(x / np.pi, 1e3 * y, color=color, marker=marker, ms=3.1, mfc=face, mew=0.8, ls=style, lw=1)
for column, face in (("occupations", INK), ("pairs", "white")):
    ax.plot(0.4 / np.pi, 1e3 * value(errors, column, method=PROCESSOR), "D", ms=3.2, mfc=face, mec=INK, mew=0.8, zorder=4)
ax.set(yscale="log", xlim=(-0.012, 0.512), ylim=(0.5, 60), ylabel=r"error ($10^{-3}$)")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:g}")
ax.text(0.075, 30, "windows", color=ORANGE, fontsize=6.5)
ax.text(0.51, 10.4, "moments", color=BLUE, fontsize=6.5, ha="right")
ax.text(0.115, 15, "processor", color=INK, fontsize=6.5)
for ax in panels[2:]:
    ax.set(xlabel=r"phase $\varphi=|U|\Delta t$", xticks=(0, 0.25, 0.5))
    ax.set_xticklabels(("0", r"$\pi/4$", r"$\pi/2$"))
save(fig, "fig1")
