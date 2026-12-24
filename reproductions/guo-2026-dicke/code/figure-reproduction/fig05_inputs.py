"""Fig. 5: the published curves of three groups, and our calculation with the printed inputs and with corrected ones."""
from common import plt, save
from compare import TIMES, errors, measured, traces
from style import COLOR, EXPERIMENT, LABELS


def main():
    calculated, experiment, error = traces(), measured(), errors()
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.9), sharex=True, layout="constrained")
    for row, a in zip(axes, "xy"):
        for k, ax in enumerate(row):
            old = ax.plot(TIMES, calculated["three", "exact", a][:, k], color=COLOR["three"], lw=1.2)[0]
            new = ax.plot(TIMES, calculated["three", "curves", a][:, k], color=COLOR["three"], lw=1.2, ls=(0, (1, 1.2)))[0]
            published = ax.plot(TIMES, calculated["three", "published", a][:, k], "s", color=COLOR["three"], ms=4, mfc="none", mew=0.7)[0]
            points = ax.errorbar(TIMES, experiment[a][:, k], yerr=error[a][:, k] if k < 3 else None, **EXPERIMENT)
            ax.set(xlim=(-0.1, 4.1), xticks=range(5))
            if a == "x":
                ax.set_title(LABELS[k])
            else:
                ax.set_xlabel("Time (ms)")
        row[0].set_ylabel(f"Start along $-{a}$")
    fig.legend([points, published, old, new], ["Experiment", "Published curve, three groups", "Printed inputs", "85 Hz, opposite phases"],
               loc="outside upper left", ncols=4, columnspacing=1.4)
    save(fig, "fig5")


if __name__ == "__main__":
    main()
