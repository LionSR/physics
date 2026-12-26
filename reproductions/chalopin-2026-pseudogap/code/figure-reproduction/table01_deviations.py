"""Table 1: mean deviations of the four calculations from the exact result on twelve sites and from the experiment."""
from checks import scores, values
from common import GENERATED
from compare import THEORIES

PAIRS = {1: "Nearest neighbours", 2: "Diagonal neighbours"}


def deviations():
    """Scores of the staggered correlation against the exact result and the experiment, for every pair of sites and theory."""
    v = values()
    for d, name in PAIRS.items():
        here, sign = v["distance"] == d, (-1) ** d
        for theory in THEORIES:
            yield name, theory, *(scores(sign * v[theory][here], sign * v[k][here], v["err_lo"][here]) for k in ("ed", "value"))


def lines():
    """The rows of the table in Markdown. Mean signed differences are in parentheses."""
    for name, theory, *both in deviations():
        exact, measured = (f"{size:.4f} (" + f"{shift:+.4f}".replace("-", "−") + ")" for size, shift, _ in both)
        yield f"| {name} | {THEORIES[theory]} | {'0' if theory == 'ed' else exact} | {measured} | {both[1][2]} |"


if __name__ == "__main__":
    text = "\n".join(lines())
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_deviations.md").write_text(text + "\n", encoding="utf-8")
    print(text)
