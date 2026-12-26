"""Figure 3: magnetization of single ions after the coupling is switched on, for 2, 4 and 16 ions."""
import matplotlib.pyplot as plt

from common import BLUE, GRAY, save
from theories import LINES, MEASURED, band, handles, table

PANELS = {"3a": (2, "sz_edge", 2, 7, "2 ions, first ion"), "3d": (4, "sz_edge", 1, 6, "4 ions, first ion"), "3e": (4, "sz_mid", 1, 6, "4 ions, second ion"),
          "3h": (16, "sz_edge", 1, 6, "16 ions, first ion"), "3i": (16, "sz_mid", 1, 6, "16 ions, eighth ion")}


def curves(n, column, g):
    """Every calculation for one ion and one coupling."""
    if n < 16:
        yield "published", table("published_dynamics.csv", "t_us", column, figure="3a-c" if n == 2 else "3d-g", g_khz=g)
        yield "exact", table("exact_dynamics_n4_larger_basis.csv", "t_us", column, trap_shift_khz=0) if (n, g) == (4, 6) else table(f"exact_dynamics_n{n}.csv", "t_us", column, g_khz=g)
    yield "variational", table(f"td_ngsmps_n{n}.csv", "t_us", column, g_khz=g)
    if n > 2:
        yield "harmonic", table("hp_dynamics_n4_n16.csv", "t_us", column, g_khz=g, n_sites=n)


def main():
    fig, axes = plt.subplot_mosaic([["3a", "3a"], ["3d", "3e"], ["3h", "3i"]], figsize=(7.2, 6.6), layout="constrained")
    for letter, (panel, (n, column, weak, strong, ion)) in zip("abcde", PANELS.items()):
        ax = axes[panel]
        ax.axhline(0, color=GRAY, lw=0.4)
        if n == 2:
            band(ax, *(table("two_ions_evolution.csv", "t_us", "sz", run="switched on", trap_shift_khz=s) for s in (0, -0.3, 0.3)), color=BLUE)
        if n == 4:
            band(ax, *(table("exact_dynamics_n4_larger_basis.csv", "t_us", column, trap_shift_khz=s) for s in (0, -0.3, 0.3)), color=BLUE)
        for g in (weak, strong):
            for theory, curve in curves(n, column, g):
                ax.plot(*curve, **LINES[theory])
            t, z, error = table("measured.csv", "t_us", "value", "error", figure=panel, g_khz=g)
            ax.errorbar(t, z, error, **{**MEASURED, "ms": 2.2 if n == 2 else 3, "elinewidth": 0.5}, **({"mfc": "white", "mew": 0.6} if g == weak else {}))
        ax.set(xlim=(-3, 403), ylim=(-1.05, 1.08), yticks=(-1, -0.5, 0, 0.5, 1), title=f"{letter}   {ion}, {weak} kHz (open) and {strong} kHz (filled)")
        ax.set_ylabel(r"$\langle\sigma_z\rangle$")
    for panel in ("3h", "3i"):
        axes[panel].set_xlabel("time (µs)")
    fig.legend(handles=handles("exact", "published", "variational", "harmonic", band=BLUE, exact="exact evolution", published="published exact evolution"), loc="outside upper left", ncols=3, columnspacing=1.6)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
