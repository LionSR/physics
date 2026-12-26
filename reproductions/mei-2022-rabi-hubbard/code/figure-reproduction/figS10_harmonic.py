"""Figure S10: exact evolution of four ions against the harmonic approximation."""
import matplotlib.pyplot as plt

from common import BLUE, RUST, save
from theories import table


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), layout="constrained")
    for ax, letter, g, end, low in zip(axes, "ab", (1, 6), (400, 100), (0.9, -1.6)):
        for column, colour, ion in (("sz_edge", BLUE, "first ion"), ("sz_mid", RUST, "second ion")):
            ax.plot(*table("exact_dynamics_n4.csv", "t_us", column, g_khz=g), color=colour, lw=1.3, label=f"{ion}, exact")
            ax.plot(*table("hp_dynamics_n4_n16.csv", "t_us", column, g_khz=g, n_sites=4), color=colour, lw=1.1, ls=(0, (5, 1.5, 1, 1.5)), label=f"{ion}, harmonic")
        ax.set(xlim=(0, end), ylim=(low, 1.003 if g == 1 else 1.1), xlabel="time (µs)", ylabel=r"$\langle\sigma_z\rangle$", title=f"{letter}   {g} kHz")
    axes[1].legend(loc="lower right")
    save(fig, "figS10")


if __name__ == "__main__":
    main()
