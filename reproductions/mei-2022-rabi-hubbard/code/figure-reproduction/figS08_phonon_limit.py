"""Figure S8: spins of four ions at 6 kHz for three limits on the number of phonons, as published and as calculated here."""
import matplotlib.pyplot as plt

from common import INK, save
from fig04_phonons import SHADES
from theories import MEASURED, table


def main():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.5), layout="constrained", sharex=True, sharey=True)
    for k, (column, panel, ion) in enumerate((("sz_edge", "3d", "first ion"), ("sz_mid", "3e", "second ion"))):
        published, ours = axes[k]
        for ax in axes[k]:
            ax.errorbar(*table("measured.csv", "t_us", "value", "error", figure=panel, g_khz=6), **{**MEASURED, "ms": 2.6}, label="experiment (Mei et al.)")
        for limit, colour in SHADES.items():
            published.plot(*table("published_dynamics.csv", "t_us", column, figure="S8", cutoff=limit), color=colour, lw=1.1, label=f"at most {limit} phonons per ion")
            ours.plot(*table("exact_dynamics_n4_cutoff_s8.csv", "t_us", column, mode_basis="local", g_khz=6, n_cut=limit), color=colour, lw=1.1)
        many, = ours.plot(*table("exact_dynamics_n4_larger_basis.csv", "t_us", column, trap_shift_khz=0), color=INK, lw=1.3)
        published.set(title=f"{'ac'[k]}   published Fig. S8, {ion}", ylabel=r"$\langle\sigma_z\rangle$", ylim=(-0.35, 1.05), xlim=(0, 500))
        ours.set_title(f"{'bd'[k]}   our calculation, {ion}")
    for ax in axes[1]:
        ax.set_xlabel("time (µs)")
    lines, names = axes[0, 0].get_legend_handles_labels()
    fig.legend([*lines, many], [*names, "many phonons (right only)"], loc="outside upper left", ncols=3)
    save(fig, "figS8")


if __name__ == "__main__":
    main()
