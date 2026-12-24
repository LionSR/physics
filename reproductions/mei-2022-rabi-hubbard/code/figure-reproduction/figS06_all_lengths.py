"""Figure S6: scaled correlations of the central ions for all chain lengths in one panel, and the two versions of the points for 14 ions."""
import matplotlib.pyplot as plt

from common import GOLD, GRAY, INK, PLUM, RUST, TEAL, save
from theories import LINES, MEASURED, band, table

SIZES = {2: (GRAY, "v"), 6: (GOLD, "s"), 10: (RUST, "o"), 14: (TEAL, "D"), 16: (PLUM, "^")}


def main():
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained")
    for n, (colour, marker) in SIZES.items():
        left.plot(*table("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center_scaled", n_sites=n, trap_shift_khz=0), color=colour, lw=1.1)
        left.errorbar(*table("measured.csv", "g_over_gc", "value", "error", figure="2f", n_ions=n), **{**MEASURED, "color": colour, "marker": marker, "ms": 3.4}, label=f"{n} ions")
    left.axvline(1.03, color=GRAY, lw=0.6, ls=":")
    left.set(xlim=(0.13, 1.45), ylim=(-0.03, 1.3), xlabel=r"coupling $g/g_c$", ylabel=r"scaled correlation $N^{1/4}C$", title="a   points: experiment, lines: variational state")
    left.legend(loc="upper left")
    band(right, *(table("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center_scaled", n_sites=14, trap_shift_khz=s) for s in (0, -0.3, 0.3)), color=RUST)
    right.plot(*table("published_ground_states.csv", "g_over_gc", "C_scaled", figure="2f", n_ions=14), **LINES["published"], label="published DMRG")
    right.plot(*table("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center_scaled", n_sites=14, trap_shift_khz=0), **LINES["variational"], label="variational state")
    for figure, face, name in (("2f", INK, "experiment, Fig. 2(f)"), ("S6d", "white", "experiment, Fig. S6(d)")):
        right.errorbar(*table("measured.csv", "g_over_gc", "value", "error", figure=figure, n_ions=14), **{**MEASURED, "mfc": face, "mew": 0.7}, label=name)
    right.set(xlim=(0.4, 1.25), ylim=(-0.03, 1.3), xlabel=r"coupling $g/g_c$", title="b   14 ions")
    right.legend(loc="upper left")
    save(fig, "figS6")


if __name__ == "__main__":
    main()
