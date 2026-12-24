"""Fig. 3: total spin against time, and the spins of the two halves of the crystal in the model with two groups."""
from common import plt, read, save
from compare import MODELS, TIMES, measured, phase_range, select, traces
from style import BAND, COLOR, EXPERIMENT, LINE


def main():
    calculated, experiment = traces(), measured()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.7), sharex=True, sharey="row", layout="constrained")
    for column, a in enumerate("xy"):
        top, low = axes[:, column]
        band = top.fill_between(TIMES, *phase_range(calculated, a, 3), color=COLOR["individual"], **BAND)
        lines = [top.plot(TIMES, calculated[m, "printed", a][:, 3], color=COLOR[m], **LINE[m])[0] for m in ("equal", "two", "three")]
        points = top.errorbar(TIMES, experiment[a][:, 3], **EXPERIMENT)
        top.set_title(f"Spins start along $-{a}$")
        strong, weak = select(read("explicit.csv"), ("z_1", "z_2"), inputs="printed", groups=2, initial=a).T
        low.plot(TIMES, strong, color=COLOR["two"], lw=1.3)
        low.plot(TIMES, weak, color=COLOR["two"], lw=1.3, ls=(0, (1, 1.2)))
        low.errorbar(TIMES, experiment[a][:, 2], **EXPERIMENT)
        low.axhline(0, color="0.8", lw=0.5, zorder=0)
        low.set(xlabel="Evolution time (ms)", xlim=(-0.08, 4.08), xticks=range(5))
    axes[0, 0].set(ylabel=r"Total spin $\langle S^2\rangle/930$", ylim=(0, 1.05))
    axes[1, 0].set_ylabel(r"$\langle\sigma^z\rangle$")
    for ax, strong, weak in ((axes[1, 0], (2.35, -0.86), (3.3, 0.22)), (axes[1, 1], (2.55, -0.68), (3.5, 0.22))):
        ax.text(*weak, "weakly coupled half", color=COLOR["two"], ha="right")
        ax.text(*strong, "strongly coupled half", color=COLOR["two"])
    fig.legend([points, *lines, band], ["Experiment", *(MODELS[m] for m in ("equal", "two", "three", "individual"))],
               loc="outside upper left", ncols=5, columnspacing=1.4)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
