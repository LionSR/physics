"""Table 1: staggered sum of the pair correlation at the four measured times, on the device and in the three calculated circuits."""
from math import floor, log10

from common import GENERATED
from compare import THEORIES, TIMES, predict, tables


def short(value, error):
    """A value with the error of its last digits in parentheses, two digits long."""
    digits = 1 - floor(log10(error))
    return f"{value:.{digits}f}({error * 10**digits:.0f})".replace("-", "\N{MINUS SIGN}")


def lines():
    """The rows of the table in Markdown."""
    measured, circuits = tables()
    for stage, time in TIMES.items():
        cells = [short(*measured[stage, name]) for name in ("staggered", "staggered_mitigated")]
        cells += [f"{predict(circuits, circuit, time, 'staggered')[0]:.3f}" for circuit in THEORIES.values()]
        yield f"| {time:g} | " + " | ".join(cells) + " |"


def show(text, name):
    """Print the table and write it to generated/."""
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / name).write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    show("\n".join(lines()), "table01_values.md")
