"""Take the measured spin correlations from the data release of the experiment, and check the published fit.

usage: measurements.py <folder with rectifiedSpinCorrelations.csv and rectifiedSpinCorrelations_QMC.csv>

`data/README.md` has the addresses of the two files. The program compares their
checksums with version 1.0 of the release and writes `generated/measurements.csv`.
It contains the five shortest distances of all 119 data sets and all distances up
to sqrt(53) of the eight data sets in Fig. 2a of the paper. `data/published_fit.csv`
is the second file without a change.
"""
import csv
import sys
from hashlib import sha256
from pathlib import Path

from common import DATA, GENERATED, ROOT

MEASURED = "rectifiedSpinCorrelations.csv", "6ac0ad8d810f260feeadc61a7a9af13ea5958b319a7ff49d63e1d9017ee063a9"
FITTED = "rectifiedSpinCorrelations_QMC.csv", "352c89a6cf9f095b6f8a257d075c3ce3135975886efc65deb007c240b04bce87"
FIRST_LINES = 706, 1366, 2334, 4226, 1454, 2466, 3522, 2554
"""First line in the released file, counted with the header, of every data set in Fig. 2a, from the coldest panel to the warmest."""
SHORT = {1: "c10", 2: "c11", 4: "c20", 5: "c21", 8: "c2"}


def released(folder, name, digest):
    content = (folder / name).read_bytes()
    if sha256(content).hexdigest() != digest:
        raise ValueError(f"{name} is not the file of version 1.0 of the release.")
    return content


def extract(text):
    """Rows of `measurements.csv`. The release has the staggered correlation, the table also the one with its sign."""
    first, out = {}, []
    for line, r in enumerate(csv.DictReader(text.splitlines()), start=2):
        r = {k: float(v) for k, v in r.items()}
        d2 = round(r["dist"] ** 2)
        if abs(d2**0.5 - r["dist"]) > 5e-5:
            raise ValueError(f"The distance in line {line} does not belong to two lattice sites.")
        start = first.setdefault((r["T"], r["delta"]), line)
        if d2 in SHORT or (start in FIRST_LINES and d2 <= 53):
            out.append({"id": f"chalopin-2-0-{SHORT.get(d2, 'c2')}-{line}", "row": line, **{k: r[k] for k in ("T", "err_T", "delta", "err_delta", "dist")},
                        "d2": d2, "ssFlip": r["ssFlip"], "value": (-1) ** d2 * r["ssFlip"], "err_ssFlip": r["err_ssFlip"]})
    if len(first) != 119 or sum(r["d2"] in SHORT for r in out) != 5 * 119:
        raise ValueError("Expected 119 data sets with five short distances each.")
    return out


def main(folder):
    rows = extract(released(folder, *MEASURED).decode())
    GENERATED.mkdir(exist_ok=True)
    path = GENERATED / "measurements.csv"
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print(f"wrote {path.relative_to(ROOT)} with {len(rows)} correlations")
    for content, name in ((path.read_bytes(), "measurements.csv"), (released(folder, *FITTED), "published_fit.csv")):
        print(f"data/{name}:", "identical" if content == (DATA / name).read_bytes() else "DIFFERENT")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
