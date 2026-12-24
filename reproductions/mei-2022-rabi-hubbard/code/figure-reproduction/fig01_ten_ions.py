"""Figure 1: spin correlation of five pairs in a chain of ten ions against the coupling, and its decay with the distance."""
import matplotlib.pyplot as plt

from common import TEAL, read, save
from compare import at, dmrg_ten_ions, variational_ten_ions
from theories import LINES, MEASURED, band, handles, table

PANELS = {"2a": (1, "5 and 6"), "2b": (2, "4 and 6"), "2c": (3, "4 and 7"), "2d": (4, "3 and 7"), "2e": (5, "3 and 8")}
STRONGEST = 5.6015  # kHz, the largest measured coupling


def curves(panel, d):
    """The three calculations for one pair."""
    return {"dmrg": dmrg_ten_ions(d),
            "published": table("published_ground_states.csv", "g_khz", "C", figure=panel, curve="nominal"), "variational": variational_ten_ions(d)[1]}


def main():
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.8), layout="constrained")
    for ax, (panel, (d, ions)) in zip(axes.flat, PANELS.items()):
        band(ax, *variational_ten_ions(d), color=TEAL)
        for theory, curve in curves(panel, d).items():
            ax.plot(*curve, **LINES[theory])
        g, c, error = table("measured.csv", "g_khz", "value", "error", figure=panel)
        ax.errorbar(g, c, error, **MEASURED)
        ax.set(xlim=(2.3, 6.05), ylim=(-0.02, 0.8), title=f"{panel[1]}   ions {ions}")
        ax.set_xlabel(r"coupling $g/2\pi$ (kHz)")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"correlation $C_{ij}$")
    ax, distance = axes[1, 2], [d for d, _ in PANELS.values()]
    band(ax, *((distance, [at(variational_ten_ions(d)[k], STRONGEST) for d in distance]) for k in range(3)), color=TEAL)
    for theory in ("dmrg", "published", "variational"):
        ax.plot(distance, [at(curves(panel, d)[theory], STRONGEST) for panel, (d, _) in PANELS.items()], **LINES[theory])
    points = [r for r in read("measured.csv") if r["figure"] in PANELS and r["g_khz"] == STRONGEST]
    ax.errorbar(distance, [r["value"] for r in points], [r["error"] for r in points], **MEASURED)
    ax.set(yscale="log", ylim=(0.03, 0.9), yticks=[0.03, 0.1, 0.3], yticklabels=["0.03", "0.1", "0.3"], xticks=distance, xlabel="distance $j-i$", title=f"f   all pairs at {STRONGEST:.1f} kHz")
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    fig.legend(handles=handles("dmrg", "published", "variational", band=TEAL), loc="outside upper left", ncols=2, columnspacing=1.6)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
