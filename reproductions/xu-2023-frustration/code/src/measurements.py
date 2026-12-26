"""Extract the measured spin correlations from "Source Data Fig. 2" of the journal article.

The source table has two header lines. Each of its first four blocks is a map of 17 x 17 displacements with value and error, and a
later block has the three bond averages of Fig. 2b. The hopping diagonal of the source is (1,-1). A displacement (i, j) becomes
(-j, i), so that the hopping diagonal is (1,1), as in the paper and in all calculations here.
"""
import argparse
import csv
from hashlib import sha256
from pathlib import Path

CHECKSUM = "835da921c6e78fbcb517be7994e0badbdc0e20bb82056866279027a90bd7a337"
MAPS = {0.0265: 8, 0.57: 3, 0.75: 3, 0.97: 5}
"""Diagonal hopping t'/t of the four maps in the order of the source, and the largest component of a displacement that is kept."""
BONDS = ((1, 0), (1, 1), (2, 1))


def extract(text):
    """Rows of `data/measurements.csv`. Row and column numbers count from one and include the two header lines."""
    source = [(row, line + [""] * (61 - len(line))) for row, line in enumerate(csv.reader(text.splitlines()), 1)][2:]
    out = []
    for block, (tp, window) in enumerate(MAPS.items()):
        first = 5 * block
        cells = [(row, *map(float, line[first:first + 4])) for row, line in source if line[first]]
        table = {(-int(j), int(i)): (row, value, error) for row, i, j, value, error in cells}
        if set(table) != {(x, y) for x in range(-8, 9) for y in range(-8, 9)}:
            raise ValueError("Expected a complete map of 17 x 17 displacements.")
        for (x, y), (row, value, error) in table.items():
            opposite, *same = table[-x, -y]
            if same != [value, error]:
                raise ValueError(f"The two directions of a bond differ in rows {row} and {opposite}.")
            shown = max(abs(x), abs(y), abs(x - y)) <= 3
            if (x > 0 or (x == 0 and y >= 0)) and (shown or (window > 3 and max(abs(x), abs(y)) <= window)):
                out.append(dict(panel="a", tp=tp, dx=x, dy=y, row=row, inverse_row=opposite, column=first + 3, value=value, error=error))
    for row, line in source:
        if any(line[54:61]):
            *numbers, tp = map(float, line[54:61])
            for k, (x, y) in enumerate(BONDS):
                value, error = numbers[2 * k:2 * k + 2]
                out.append(dict(panel="b", tp=tp, dx=x, dy=y, row=row, inverse_row="", column=55 + 2 * k, value=value, error=error))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path, help="CSV file of the journal")
    parser.add_argument("output", type=Path, help="table to write, for example data/measurements.csv")
    options = parser.parse_args()
    content = options.source.read_bytes()
    if sha256(content).hexdigest() != CHECKSUM:
        raise SystemExit("The file is not the version of Source Data Fig. 2 that was used here.")
    rows = extract(content.decode("utf-8"))
    with open(options.output, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print(f"wrote {len(rows)} rows to {options.output}")


if __name__ == "__main__":
    main()
