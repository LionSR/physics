"""Fig. 3: structure factor on a line through momentum space for the lattices closest to the square and to the triangular one."""
from common import GRAY, INK, plt, save
from compare import CUTS, THEORIES, Z, structure_factors
from fig01_bonds import LABELS, STYLES


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.75), layout="constrained")
    for ax, tp in zip(axes, CUTS):
        (value, error, low, high), theories = structure_factors()[tp]
        ax.fill_between(Z, low, high, color=GRAY, alpha=0.45, lw=0.8, label="Exact simulation (published)")
        for theory in THEORIES:
            mean, width = theories[theory]
            style = {k: v for k, v in STYLES[theory].items() if k in ("color", "lw", "ls")}
            ax.fill_between(Z, mean - width, mean + width, color=style["color"], alpha=0.25, lw=0)
            ax.plot(Z, mean, label=LABELS[theory], **style)
        ax.errorbar(Z, value, yerr=error, fmt="o", ms=3.4, mfc="white", color=INK, elinewidth=0.8, zorder=4, clip_on=False, label="Experiment")
        ax.set(xlim=(0, 1), ylim=(0, None), xticks=(0, 1 / 3, 0.5, 2 / 3, 1), xticklabels=(r"$\Gamma$", "K", "M", "K$'$", r"$\Gamma$"),
               title=f"$t'/t$ = {tp:.2f}")
        for z in (1 / 3, 0.5, 2 / 3):
            ax.axvline(z, color="0.88", lw=0.5, zorder=0)
    axes[0].set_ylabel(r"Structure factor $S(\mathbf{q})$")
    fig.supxlabel("Momentum", fontsize=8)
    handles, labels = axes[0].get_legend_handles_labels()
    order = [labels.index(name) for name in ("Experiment", *(LABELS[t] for t in THEORIES), "Exact simulation (published)")]
    fig.legend([handles[k] for k in order], [labels[k] for k in order], loc="outside upper left", ncols=2, columnspacing=1.6)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
