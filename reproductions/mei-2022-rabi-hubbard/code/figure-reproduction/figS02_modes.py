"""Figure S2: frequencies of the vibrations of six ions, measured and calculated."""
import matplotlib.pyplot as plt
import numpy as np

from common import BLUE, GRAY, INK, RUST, save
from theories import table


def main():
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained", width_ratios=(1.7, 1))
    index, second, first = table("mode_calibration_s2.csv", "mode_idx", "s2_freq_2nd_mhz", "s2_freq_1st_mhz")
    left.vlines(second, 0, 7.6, color=BLUE, lw=1.1, zorder=0, label="our calculation, second order")
    left.plot(*table("mode_spectrum.csv", "frequency_mhz", "count", kind="spectrum"), "o-", color=INK, ms=2.2, lw=0.6, label="experiment (Mei et al.)")
    left.set(xlabel="frequency (MHz)", ylabel="count", ylim=(0, 9), title="a   spectrum of six ions")
    left.legend(loc="upper center", ncols=2)
    published = table("mode_spectrum.csv", "frequency_mhz", "frequency_mhz", kind="calculated")[0]
    right.axhline(0, color=GRAY, lw=0.5)
    right.plot(index + 1, 1e3 * (first - published), "s", color=RUST, ms=4, label="first order")
    right.plot(index + 1, 1e3 * (second - published), "o", color=BLUE, ms=4, label="second order")
    right.set(xlabel="vibration", ylabel="difference from published (kHz)", ylim=(-0.2, 0.95), xticks=np.arange(1, 7), title="b   our calculations")
    right.legend(loc="upper center", ncols=2)
    save(fig, "figS2")


if __name__ == "__main__":
    main()
