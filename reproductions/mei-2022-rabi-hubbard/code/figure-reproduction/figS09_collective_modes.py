"""Figure S9: phonons in the four collective vibrations of four ions at 6 kHz."""
import matplotlib.pyplot as plt

from common import BLUE, GOLD, INK, PLUM, RUST, save
from theories import table

PUBLISHED = ((101, 5.9), (195, 1.15), (299, 7.8), (393, 2.6))  # extrema of the largest curve of Fig. S9, read by eye from a bitmap


def main():
    fig, ax = plt.subplots(figsize=(5.0, 2.9), layout="constrained")
    for k, colour in enumerate((GOLD, BLUE, PLUM, RUST)):
        ax.plot(*table("exact_dynamics_n4_larger_basis.csv", "t_us", f"n_col_{k}", trap_shift_khz=0), color=colour, lw=1.3, label=f"vibration {k + 1}")
        ax.plot(*table("td_ngsmps_n4.csv", "t_us", f"n_col_{k}", g_khz=6), color=colour, lw=1.1, ls=(0, (1, 1.2)))
    ax.plot(*zip(*PUBLISHED), "x", color=INK, ms=6, mew=1.2, label="published, vibration 2, by eye")
    ax.set(xlim=(0, 405), ylim=(0, 9.6), xlabel="time (µs)", ylabel="number of phonons")
    ax.legend(loc="upper left", ncols=3, columnspacing=1.2)
    save(fig, "figS9")


if __name__ == "__main__":
    main()
