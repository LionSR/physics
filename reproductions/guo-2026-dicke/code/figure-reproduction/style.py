"""Colors, line styles and labels shared by the figures."""
from common import BLUE, GOLD, INK, PLUM, TEAL

LABELS = (r"$\langle\sigma^x\rangle$", r"$\langle\sigma^y\rangle$", r"$\langle\sigma^z\rangle$", r"Total spin $\langle S^2\rangle/930$")
"""Titles of the four columns of a trace."""
COLOR = {"equal": GOLD, "two": TEAL, "three": BLUE, "individual": PLUM}
LINE = {"equal": dict(lw=1.3, ls=(0, (6, 1.5, 1, 1.5))), "two": dict(lw=1.3, ls=(0, (4, 1.5))), "three": dict(lw=1.3, ls="-")}
BAND = dict(alpha=0.35, lw=0.8)
"""Individual couplings: the range between the assumptions about the phases."""
PUBLISHED = dict(lw=1.0, ls=(0, (1, 1.3)))
EXPERIMENT = dict(fmt="o", ms=3, color=INK, mfc="white", elinewidth=0.7, zorder=5)
