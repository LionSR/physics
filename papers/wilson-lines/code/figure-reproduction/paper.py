"""Reads printed numbers from the main text and the supplement and compares them with computed ones."""

import re

from hdlines.paths import ROOT

NUMBER = r"([-+]?\d+(?:\.\d+)?(?:\(\d+(?:\.\d+)?\))?)"
SPACES = re.compile(r"\s+")


def text(name):
    """main.tex or supplement.tex without comments, thin spaces in numbers and line breaks."""
    source = (ROOT / "paper" / f"{name}.tex").read_text()
    source = re.sub(r"(?<!\\)%.*", "", source).replace(r"\,", "")
    return SPACES.sub(" ", source)


def parse(printed):
    """'48(1)' -> (48, 1, 0): value, error and number of decimals. '5.1(3.1)' -> (5.1, 3.1, 1)."""
    value, _, error = printed.rstrip(")").partition("(")
    decimals = len(value.partition(".")[2])
    if not error:
        return float(value), None, decimals
    return float(value), float(error) if "." in error else float(error) * 10.0**-decimals, decimals


def agrees(printed, computed):
    """The computed number rounds to the printed one, and so does its error if one is printed."""
    value, error, decimals = parse(printed)
    computed_value, computed_error = computed if isinstance(computed, tuple) else (computed, None)
    half = 0.5000001 * 10.0**-decimals
    if abs(computed_value - value) > half:
        return False
    return error is None or (computed_error is not None and abs(computed_error - error) <= half)


class Report:
    """Collects the comparisons and prints them."""

    def __init__(self):
        self.text = " ".join(text(name) for name in ("main", "supplement"))
        self.rows, self.section = [], ""

    def numbers(self, sentence, *computed):
        """`sentence` is a piece of the paper with {} in place of every number. All its occurrences are compared."""
        pattern = re.escape(SPACES.sub(" ", sentence)).replace(re.escape("{}"), NUMBER)
        found = list(re.finditer(pattern, self.text))
        if not found:
            self.add("not found in the paper: " + sentence, "", "", False)
        for match in found:
            for printed, value in zip(match.groups(), computed, strict=True):
                self.add(sentence, printed, value, agrees(printed, value))

    def statement(self, sentence, value, low, high):
        """A claim in words. The computed value has to lie between two limits."""
        there = SPACES.sub(" ", sentence) in self.text
        self.add(
            sentence if there else "not found in the paper: " + sentence,
            f"{low:g} to {high:g}",
            value,
            there and low <= value <= high,
        )

    def table(self, label, row, computed):
        """One row of a LaTeX table: every number of the row in order."""
        body = self.text.split(rf"\label{{{label}}}")[1].split(r"\end{tabular}")[0]
        block, _, name = row.rpartition(" | ")
        if block:
            body = body.split(block)[1]
        cells = body.split(name + " &")[1].split(r"\\")[0].replace("$", "")
        printed = [n for cell in cells.split("&") for n in re.findall(NUMBER, cell)]
        if len(printed) != len(computed):
            self.add(f"{label}, {row}: {len(printed)} printed, {len(computed)} computed numbers", "", "", False)
            return
        for number, value in zip(printed, computed, strict=True):
            self.add(f"{label}, {row}", number, value, agrees(number, value))

    def add(self, sentence, printed, value, fine):
        self.rows.append((self.section, sentence, printed, value, fine))

    def show(self):
        def number(value):
            if isinstance(value, tuple):
                return f"{value[0]:.4g}({value[1]:.2g})"
            return value if isinstance(value, str) else f"{value:.4g}"

        section = None
        for name, sentence, printed, value, fine in self.rows:
            if name != section:
                print(f"\n{name}")
                section = name
            short = sentence if len(sentence) < 76 else "..." + sentence[-73:]
            print(f"  {'pass' if fine else 'FAIL'}  paper {printed:>13}  computed {number(value):>18}   {short}")
        failed = sum(not row[-1] for row in self.rows)
        print(f"\n{len(self.rows) - failed} of {len(self.rows)} comparisons pass")
        return failed == 0
