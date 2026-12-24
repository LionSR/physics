"""Fig. 3: the two calculations with the Heisenberg model and the published simulations of the Hubbard model at the same temperature and interaction."""
import numpy as np

from common import TEAL, plt, save
from compare import THEORIES, published, spins, staggered, virtual_hops
from fig01_correlations import LINES

T, U = 0.1, 8  # the setting of the published simulations with different boundaries


def curves():
    """Squared distances and correlations of the two calculations and of the simulation with periodic and open boundaries on 16 x 16 sites."""
    simulations = {name: published(T, "ED7a", U, 256, name) for name in ("periodic", "open")}
    d2 = np.array([k for k in simulations["open"] if k <= 81])
    c = spins(T)
    return d2, {"heisenberg": staggered(c, d2), "dressed": staggered(virtual_hops(c, U), d2),
                **{name: np.array([simulation[k] for k in d2]) for name, simulation in simulations.items()}}


def main():
    d2, y = curves()
    d = np.sqrt(d2)
    hubbard = {k: v for k, v in LINES["hubbard"].items() if k in ("lw", "marker", "ms", "ls")}
    styles = {"heisenberg": (THEORIES["heisenberg"], LINES["heisenberg"]), "dressed": (THEORIES["dressed"], LINES["dressed"]),
              "periodic": ("Hubbard model, exact, periodic boundaries", dict(hubbard, color=TEAL, mfc="white", mec=TEAL, mew=0.7, ms=2.8)),
              "open": ("Hubbard model, exact, open boundaries", dict(hubbard, color=TEAL, mfc=TEAL, mew=0))}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), layout="constrained")
    for ax, scale in zip(axes, (np.ones(len(d)), y["heisenberg"])):
        ax.fill_between(d, y["open"] / scale, y["periodic"] / scale, color=TEAL, alpha=0.12, lw=0)
        for key, (label, style) in styles.items():
            ax.plot(d, y[key] / scale, label=label, **style)
        ax.set(xlabel="Distance (sites)", xlim=(0.6, 9.3))
    axes[0].set(ylabel="Spin correlation, alternating sign", ylim=(0, 0.47))
    axes[1].set(ylabel="Relative to spins only", ylim=(0.55, 1.03))
    axes[0].set_title("a")
    axes[1].set_title("b")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper left", ncols=2, columnspacing=2.5)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
