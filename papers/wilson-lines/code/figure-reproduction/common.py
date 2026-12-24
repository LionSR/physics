"""Plot style, output folder and table printing for the scripts in this folder."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from hdlines.paths import GENERATED  # noqa: E402

INK, BLUE, RUST, GRAY = "#202C35", "#176597", "#B54D22", "#68747C"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.55,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "axes.edgecolor": INK,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "legend.frameon": False,
        "legend.fontsize": 7.6,
        "pdf.fonttype": 42,
    }
)


def label(axis, x, y, text, color=INK, **options):
    axis.text(x, y, text, fontsize=7.6, color=color, **options)


def panel(letter, title):
    """Title of a panel with its letter in bold."""
    return rf"$\mathbf{{{letter}}}$  {title}"


def save(figure, name):
    """Write a PDF without a time stamp, and a PNG preview, into generated/."""
    GENERATED.mkdir(parents=True, exist_ok=True)
    figure.tight_layout(w_pad=1.1)
    figure.savefig(GENERATED / f"{name}.pdf", bbox_inches="tight", pad_inches=0.1, metadata={"CreationDate": None})
    figure.savefig(GENERATED / f"{name}.png", bbox_inches="tight", pad_inches=0.1, dpi=200)
    print(f"wrote {GENERATED / name}.pdf and .png")


def with_spread(value):
    """A number with one decimal. A pair is printed as value(error or spread)."""
    return f"{value[0]:.1f}({value[1]:.1f})" if isinstance(value, tuple) else f"{value:.1f}"


def print_table(name, header, rows):
    """Print a table and write it to generated/ as text."""
    widths = [max(len(str(r[k])) for r in [header, *rows]) for k in range(len(header))]
    text = "\n".join(
        "  ".join(
            str(c).ljust(w) if k == 0 else str(c).rjust(w) for k, (c, w) in enumerate(zip(r, widths, strict=True))
        )
        for r in [header, *rows]
    )
    GENERATED.mkdir(parents=True, exist_ok=True)
    (GENERATED / f"{name}.txt").write_text(text + "\n")
    print(text)
