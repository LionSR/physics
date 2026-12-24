"""Fig. 2: mean spin of the 60 ions against time for both initial states, measured and in all models."""
from common import plt, save
from compare import MODELS, TIMES, errors, measured, phase_range, traces
from style import BAND, COLOR, EXPERIMENT, LINE, PUBLISHED

COMPONENTS = {"x": r"$\langle\sigma^x\rangle$", "y": r"$\langle\sigma^y\rangle$", "z": r"$\langle\sigma^z\rangle$"}


def main():
    calculated, experiment, error = traces(), measured(), errors()
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.6), sharex=True, sharey="row", layout="constrained")
    for column, a in enumerate("xy"):
        for k, (ax, label) in enumerate(zip(axes[:, column], COMPONENTS.values())):
            ax.fill_between(TIMES, *phase_range(calculated, a, k), color=COLOR["individual"], **BAND)
            for model in ("equal", "two", "three"):
                ax.plot(TIMES, calculated[model, "printed", a][:, k], color=COLOR[model], **LINE[model])
            ax.plot(TIMES, calculated["three", "published", a][:, k], color=COLOR["three"], **PUBLISHED)
            ax.errorbar(TIMES, experiment[a][:, k], yerr=error[a][:, k], **EXPERIMENT)
            ax.axhline(0, color="0.8", lw=0.5, zorder=0)
            if column == 0:
                ax.set_ylabel(label)
        axes[0, column].set_title(f"Spins start along $-{a}$")
        axes[2, column].set(xlabel="Evolution time (ms)", xlim=(-0.08, 4.08), xticks=range(5))
    first = axes[0, 0]
    handles = [first.errorbar([], [], yerr=[], **EXPERIMENT)]
    handles += [first.plot([], [], color=COLOR[m], **LINE[m])[0] for m in ("equal", "two", "three")]
    handles += [first.fill_between([], [], color=COLOR["individual"], **BAND), first.plot([], [], color=COLOR["three"], **PUBLISHED)[0]]
    names = ["Experiment", *(MODELS[m] for m in ("equal", "two", "three", "individual")), "Three groups, published curve"]
    order = (0, 3, 1, 4, 2, 5)  # the legend fills its columns from top to bottom
    fig.legend([handles[k] for k in order], [names[k] for k in order], loc="outside upper left", ncols=3, columnspacing=2.5)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
