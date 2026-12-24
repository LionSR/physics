"""Fig. 4: second measurement, for spins that start along +x and +y, with the printed inputs and with adjusted ones."""
from common import INK, RUST, plt, save
from compare import SECOND, START, TIMES, errors, fitted, measured, phase_range, traces
from style import BAND, COLOR, EXPERIMENT, LABELS

FITS = {"constants": ("Three inputs adjusted", dict(color=RUST, lw=1.2, ls=(0, (4, 1.5)))), "both": ("Seven inputs adjusted", dict(color=INK, lw=1.2, ls=(0, (1, 1.2))))}


def main():
    calculated, curves, experiment, error = traces(SECOND), fitted(), measured(SECOND), errors(SECOND)
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.9), sharex=True, layout="constrained")
    for row, a in zip(axes, SECOND):
        for k, ax in enumerate(row):
            band = ax.fill_between(TIMES, *phase_range(calculated, a, k), color=COLOR["individual"], **BAND)
            lines = [ax.plot(TIMES, curves[1, fit, a][:, k], **line)[0] for fit, (_, line) in FITS.items()]
            points = ax.errorbar(TIMES, experiment[a][:, k], yerr=error[a][:, k] if k < 3 else None, **EXPERIMENT)
            ax.set(xlim=(-0.1, 4.1), xticks=range(5), ylim=(0, 1.05) if k == 3 else (-1.08, 1.08))
            if k < 3:
                ax.axhline(0, color="0.8", lw=0.5, zorder=0)
            if a == SECOND[0]:
                ax.set_title(LABELS[k])
            else:
                ax.set_xlabel("Time (ms)")
        row[0].set_ylabel(f"Start along ${START[a]}$")
    fig.legend([points, band, *lines], ["Experiment", "Individual couplings, printed inputs", *(name for name, _ in FITS.values())], loc="outside upper left", ncols=4, columnspacing=1.4)
    save(fig, "fig4")


if __name__ == "__main__":
    main()
