"""Compare recalculated tables with those in data/ and print the largest difference of each.

usage: compare_tables.py <folder with the new tables> [--tolerance 1e-6]

Ends with an error if a value differs by more than the tolerance, relative to its size for values above one. Two older tables of the
exact evolution lack columns that the programs write now, so columns that exist only in the new table are named and not compared.
"""
import argparse
import csv
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[2] / "data"


def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def difference(new, old):
    """Difference of two cells, relative for values above one. Text must be identical."""
    try:
        a, b = float(new or "nan"), float(old or "nan")
    except ValueError:
        return 0.0 if new == old else float("inf")
    if a != a or b != b:
        return 0.0 if a != a and b != b else float("inf")
    return abs(a - b) / max(1.0, abs(b))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path, help="folder with the new tables")
    parser.add_argument("--tolerance", type=float, default=1e-6)
    args = parser.parse_args()
    tables = sorted(args.folder.glob("*.csv"))
    good = bool(tables)
    if not tables:
        print("no tables in", args.folder)
    for path in tables:
        new, old = read(path), read(DATA / path.name)
        if len(new) != len(old) or not set(old[0]) <= set(new[0]):
            print(f"{path.name}: rows or columns are missing")
            good = False
            continue
        worst, column = max((difference(a[k], b[k]), k) for a, b in zip(new, old) for k in b)
        more = sorted(set(new[0]) - set(old[0]))
        found = f"largest difference {worst:.1e} in {column}" if worst else "no difference"
        print(f"{path.name}: {len(new)} rows, {found}" + (f", new columns {', '.join(more)}" if more else ""))
        good &= worst <= args.tolerance
    return not good


if __name__ == "__main__":
    sys.exit(main())
