"""Figure 4: how the limit on the number of phonons per ion changes the ground state and the evolution."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from common import GRAY, INK, PLUM, TEAL, save
from compare import variational_ten_ions
from theories import LINES, table

SHADES = {6: "#9CC3DC", 8: "#4F93BD", 10: "#0E4C74"}


def ground_state(ax):
    """Correlation of the central ions for 30 ions at 1.6 times the critical coupling of the mean field and for ten ions at 6 kHz."""
    line = table("published_ground_states.csv", "g_over_gc", "C", figure="S5d", n_ions=30)
    chains = [
        (PLUM, "s", 0.805, "30 ions, $g=1.6\\,g_c$", table("phonon_cutoff.csv", "cutoff", "correlation", chain="uniform", pair="center", max_bond=30, seed=1),
         table("qpt_uniform_scaling.csv", "energy", "C_center", n_sites=30, g_over_gc=1.6)[1][0], line[1][np.argmin(abs(line[0] - 1.6))]),
        (TEAL, "o", 0.665, "10 ions, 6 kHz", table("dmrg_ten_ions.csv", "cutoff", "correlation", g_khz=6, pair=1, max_bond=30),
         variational_ten_ions(1)[1][1][-1], table("published_ground_states.csv", "g_khz", "C", figure="2a", curve="nominal")[1][-1]),
    ]
    for colour, marker, height, name, dmrg, variational, published in chains:
        ax.plot(*dmrg, color=colour, marker=marker, lw=1.1, ms=4)
        ax.axhline(variational, color=colour, lw=1.1, ls=(0, (1, 1.2)))
        ax.plot(10, published, "x", color=INK, ms=7, mew=1.3)
        ax.text(41, height, name, color=colour, ha="right", va="top")
    ax.set(xlim=(8, 42), ylim=(0.45, 0.9), xlabel="largest number of phonons per ion", ylabel="correlation of the central ions", title="a   ground states")
    ax.legend(handles=[Line2D([], [], color=INK, ls="none", marker="x", ms=6, label="published DMRG"), Line2D([], [], color=GRAY, marker="o", ms=4, lw=1.1, label="our DMRG"),
                       Line2D([], [], color=GRAY, lw=1.1, ls=(0, (1, 1.2)), label="variational, no limit")], loc="lower right", handlelength=1.6)


def evolution(ax, column, published):
    """Four ions at 6 kHz: the limits 6, 8 and 10, a basis of collective modes, and the published curve."""
    for limit, colour in SHADES.items():
        t, v = table("exact_dynamics_n4_cutoff_s8.csv", "t_us", column, mode_basis="local", g_khz=6, n_cut=limit)
        ax.plot(t[t <= 400], v[t <= 400], color=colour, lw=1.0, label=f"at most {limit}")
    ax.plot(*table("exact_dynamics_n4_larger_basis.csv", "t_us", column, trap_shift_khz=0), color=INK, lw=1.4, label="many phonons")
    ax.plot(*table("published_dynamics.csv", "t_us", published, figure="3d-g", g_khz=6), **LINES["published"], label="published")
    ax.set(xlim=(0, 400), xlabel="time (µs)")


def main():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), layout="constrained")
    ground_state(axes[0])
    evolution(axes[1], "n_loc_mid", "n_loc_mid")
    axes[1].set(ylim=(0, 2.9), ylabel="number of phonons", title="b   second of four ions, 6 kHz")
    axes[1].legend(loc="upper left", ncols=2, columnspacing=1, handlelength=1.6)
    evolution(axes[2], "sz_mid", "sz_mid")
    axes[2].set(ylim=(-0.3, 1.05), ylabel=r"$\langle\sigma_z\rangle$", title="c   spin of the same ion")
    save(fig, "fig4")


if __name__ == "__main__":
    main()
