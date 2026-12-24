"""Shared parts of the scripts in this folder.

Every script recomputes one or more tables of `data/`. Without options it recomputes a few
entries and compares them with the shipped table, mostly within two minutes (see code/README.md). With `--all` it
recomputes the whole table. The result is written to `code/regenerate/generated/`; the
shipped tables are never overwritten.
"""

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from hdlines import tables  # noqa: E402

GENERATED = Path(__file__).parent / "generated"


def options(description):
    parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--all", action="store_true", help="recompute the whole table instead of a few entries")
    parser.add_argument("--workers", type=int, default=4, help="number of processes (default 4)")
    return parser.parse_args()


def parallel(function, jobs, workers):
    """Results of `function` for all jobs, in order."""
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(function, jobs))


def flat(lists):
    return [row for rows in lists for row in rows]


def compare(name, rows, keys, tolerances, digits=6, keep=False):
    """Write the new rows and compare them with the shipped table.

    With `keep` the other rows of an earlier run stay in the written table. A table that is made in
    two runs, for example with `--all` and with `--state-vectors`, is then complete after the second.

    `tolerances` maps a column to the largest allowed difference. A tolerance may be a
    function of the shipped row, for example three times its statistical error.
    """
    file = GENERATED / name
    earlier = tables.read(str(file)) if keep and file.exists() else []
    tables.write(file, rows, digits)
    new = {tuple(r[k] for k in keys): r for r in tables.read(str(file))}
    earlier = [r for r in earlier if tuple(r[k] for k in keys) not in new]
    if earlier:
        tables.write(file, [*new.values(), *earlier], digits)
    if not (tables.DATA / name).exists():
        print(f"{name}: there is no shipped table to compare with")
        return False
    shipped = {tuple(r[k] for k in keys): r for r in tables.read(name)}
    fine = True
    for column, tolerance in tolerances.items():
        ratio, largest, compared = 0.0, 0.0, 0
        for key, row in new.items():
            old = shipped.get(key)
            if old is None or old[column] is None or row[column] is None:
                continue
            limit = tolerance(old) if callable(tolerance) else tolerance
            difference = abs(row[column] - old[column])
            largest, ratio, compared = max(largest, difference), max(ratio, difference / limit), compared + 1
        fine &= ratio <= 1 and compared > 0
        print(
            f"{name}: {column}, {compared} of {len(rows)} new entries compared, largest difference {largest:.2g}, "
            f"{'within' if ratio <= 1 else 'OUTSIDE'} the tolerance (ratio {ratio:.2f})"
        )
    return fine


def agrees_with_exact(deviations):
    """Whether samples at U = 0 have the exact local values. `deviations` are rms values in standard errors."""
    print(f"samples at U = 0 against exact local values: rms deviation at most {max(deviations):.2f} standard errors")
    return max(deviations) < 1.5


class Clock:
    def __init__(self):
        self.start = time.time()

    def __str__(self):
        return f"{time.time() - self.start:.0f} s"


def finish(fine, clock):
    print(f"{'agreement' if fine else 'DISAGREEMENT'} with the shipped data, {clock}")
    sys.exit(0 if fine else 1)


def rms(values):
    return float(np.sqrt(np.mean(np.square(values))))
