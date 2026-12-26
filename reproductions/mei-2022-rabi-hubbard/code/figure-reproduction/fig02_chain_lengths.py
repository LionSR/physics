"""Figure 2: correlation of the two central ions against the coupling for chains of 2 to 16 ions."""
import matplotlib.pyplot as plt

from common import BLUE, RUST, save
from compare import ramp_up
from theories import LINES, MEASURED, band, handles, table


def main():
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.5), layout="constrained")
    for ax, letter, n in zip(axes.flat, "abcde", (2, 6, 10, 14, 16)):
        if n == 2:
            band(ax, *(table("two_ions.csv", "g_over_gc", c) for c in ("C", "C_minus", "C_plus")), color=BLUE)
            ax.plot(*table("two_ions.csv", "g_over_gc", "C"), **LINES["exact"])
            ax.plot(*ramp_up(0), **LINES["ramp"])
        else:
            band(ax, *(table("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center", n_sites=n, trap_shift_khz=s) for s in (0, -0.3, 0.3)), color=RUST)
        if n == 10:
            g, c, critical = table("dmrg_ten_ions.csv", "g_khz", "correlation", "gc_mf_khz", pair=1, cutoff=24, max_bond=30, seed=1)
            ax.plot(g / critical, c, **LINES["dmrg"])
        ratio, c = table("published_ground_states.csv", "g_over_gc", "C", figure="2f", n_ions=n)
        ax.plot(ratio, c, **LINES["published"])
        ax.plot(*table("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center", n_sites=n, trap_shift_khz=0), **LINES["variational"])
        ratio, c, error = table("measured.csv", "g_over_gc", "value", "error", figure="2f", n_ions=n) / [[1], [n**0.25], [n**0.25]]
        ax.errorbar(ratio, c, error, **MEASURED)
        ax.set(xlim=(0.13, 1.5), ylim=(-0.03, 0.9), title=f"{letter}   {n} ions", xlabel=r"coupling $g/g_c$")
    for ax in axes[:, 0]:
        ax.set_ylabel("correlation of the central ions")
    axes[1, 2].axis("off")
    axes[1, 2].legend(handles=handles("exact", "ramp", "dmrg", "published", "variational", band=RUST, drift="trap frequency shifted\nby up to 0.3 kHz", exact="exact (two ions)",
                                      ramp="exact evolution along\nthe ramp (two ions)", dmrg="DMRG, at most 24 phonons\nper ion (ten ions)",
                                      variational="variational state,\nno limit on phonons"), loc="center", labelspacing=0.75)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
