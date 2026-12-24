"""Table I: times and errors at the phase of the experiment. The last two rows are the errors of the reference, given in the caption."""
from common import OUTPUT, PROCESSOR, error, seconds

ROWS = (  # name, time in seconds, errors of occupations and pairs in units of 0.001
    ("Processor", "265", error(PROCESSOR)),  # the authors of arXiv:2605.04025 state this time
    ("  with symmetries", "", error(PROCESSOR + ", projected")),
    ("Windows of 14 sites", f"{seconds('cores', 14):.1f}", error("cores", 14)),
    ("Moments, same symmetries", f"{seconds('moments', 96):.1f}", error("moments", 96)),
    ("  16 sites, exact reference", "", error("moments", 96, sites=16)),
    ("Reference, phase 0", "", error("transverse", 448, 0.0)),
    ("Reference, phase pi", "", error("transverse", 448, 3.1416)),
)

lines = [f"{'':<28}{'Time (s)':>10}{'Occup.':>8}{'Pairs':>7}"]
lines += [f"{name:<28}{time:>10}{occupations:>8.1f}{pairs:>7.1f}" for name, time, (occupations, pairs) in ROWS]
OUTPUT.mkdir(exist_ok=True)
(OUTPUT / "table01.txt").write_text("\n".join(lines) + "\n")
print(*lines, sep="\n")
