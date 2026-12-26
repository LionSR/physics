"""Fig. 1: a scheme of the chains, and of the hopping over two chains with its size from data/two_chain_hopping.csv."""
from common import GRAY, INK, RUST, TEAL, plt, read, save

SHIFT, REPULSION = 0.65, 1.0          # offset and repulsion in units of U
HIGHER, LOWER = "Two higher chains", "Two lower chains"
SPIN = {1: "\u2191", -1: "\u2193"}


def size(chains, between):
    return next(r["hopping_Hz"] for r in read("two_chain_hopping.csv") if (r["chains"], r["site in between"]) == (chains, between))


def atom(ax, x, y, spin, r=0.3):
    """An atom with its spin, or an empty site if spin is 0. The size is in points, so that atoms are round in every panel."""
    ax.plot(x, y, "o", ms=28 * r, mfc="white", mec=INK if spin else GRAY, mew=0.9 if spin else 0.7, ls="none", zorder=3)
    if spin:
        ax.text(x, y - 0.01, SPIN[spin], ha="center", va="center", fontsize=25 * r, zorder=4)


def arrow(ax, start, end, color=INK, style="-|>", bend=0.0, width=1.1):
    ax.annotate("", end, start, arrowprops=dict(arrowstyle=style, color=color, lw=width, shrinkA=0, shrinkB=0, mutation_scale=8, connectionstyle=f"arc3,rad={bend}"), zorder=5)


def lattice(ax):
    """Five chains from above. A line of holes crosses three of them."""
    holes = {(5, 1), (5, 2), (5, 3), (1, 4), (3, 0)}
    for y in range(5):
        ax.axhspan(y - 0.5, y + 0.5, color=TEAL if y % 2 else RUST, alpha=0.13, lw=0)
        ax.text(8.15, y, "lower" if y % 2 else "higher", va="center")
        for x in range(8):
            atom(ax, x, y, 0 if (x, y) in holes else (1 if (x + y) % 2 else -1), r=0.36)
    arrow(ax, (0.36, 4.0), (0.76, 4.0))
    ax.text(0.5, 4.62, "$t_x$", ha="center", va="bottom")
    ax.plot((7, 7), (0, 1), color=INK, lw=3, zorder=2)
    ax.text(7.12, 0.5, "$J_y$", va="center")
    ax.set(xlim=(-0.55, 9.8), ylim=(-0.55, 5.1), xticks=(), yticks=())
    ax.set_title("a  Chains with alternating potential")


def height(ax, x, low, high, name, side):
    arrow(ax, (x, low), (x, high), GRAY, style="<|-|>", width=0.7)
    ax.text(x + 0.07 * side, (low + high) / 2, name, ha="left" if side > 0 else "right", va="center")


def levels(ax, name, outer, middle, hopping, color):
    """Three sites across the chains. The second atom on the middle site needs the energy U, so the moving atom has to climb to the dashed level."""
    top, low, high = middle + REPULSION, min(outer, middle), max(outer, middle)
    side = 1 if middle < outer else -1
    for x, e in ((0, outer), (1, middle), (2, outer)):
        ax.plot((x - 0.3, x + 0.3), (e, e), color=INK, lw=1.6, solid_capstyle="butt")
    ax.plot((0.7, 1.3), (top, top), color=INK, lw=1.0, ls=(0, (3, 2)))
    ax.plot((1 + 0.3 * side, 1 + 1.3 * side), (middle, middle), color=GRAY, lw=0.6, ls=(0, (1, 2)))
    height(ax, 2.0 if side > 0 else -0.2, low, high, r"$\Delta$", side)
    height(ax, 1.2, middle, top, "$U$", 1)
    atom(ax, 0, outer + 0.16, 1)
    atom(ax, 1, middle + 0.16, -1)
    atom(ax, 2, outer + 0.16, 0)
    arrow(ax, (0.2, outer + 0.2), (0.74, top + 0.03), color, bend=-0.15)
    arrow(ax, (1.26, top + 0.03), (1.8, outer + 0.2), color, bend=-0.15)
    ax.text(1, -0.28, f"{hopping:.0f} Hz", ha="center", va="top", fontsize=10, color=INK)
    ax.set(xlim=(-0.45, 2.45), ylim=(-0.55, 1.95), xticks=(), yticks=())
    ax.set_title(name)


def main():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained", width_ratios=(2.1, 1, 1))
    lattice(a)
    levels(b, f"b  {HIGHER}", SHIFT, 0.0, size("higher", "singlet"), RUST)
    levels(c, f"c  {LOWER}", 0.0, SHIFT, size("lower", "singlet"), TEAL)
    for ax in (a, b, c):
        ax.spines[:].set_visible(False)
    save(fig, "fig1")



if __name__ == "__main__":
    main()
