"""Numbers of doublons and holons on the 28 sites of the trapped-ion experiment: published values.

Writes trapped_ion_doublons.csv. Series:
  raw                   plain averages of the measured strings
  mitigated             the same after the mitigation with free fermions and smoothing in time. The published curve
                        is the mean of the two columns, because the ideal circuit has as many holons as doublons
  majorana_propagation  classical simulation of the same Trotter circuit, released for doublons only
  tensor_network        TDVP in continuous time with bond dimension 2048
  exact_continuous      free fermions in continuous time, only at U = 0
The errors are the released statistical errors of the measured values.

Needs the downloaded files, see download.py. The default run makes the whole table.
"""

import numpy as np

from common import Clock, compare, finish, options
from hdlines import zenodo
from trapped_ion import TIMES

SERIES = {
    "raw": ("raw", "Raw"),
    "mitigated": ("mitigated", "Mitigated"),
    "majorana_propagation": ("exact", "Majorana Propagation"),
    "tensor_network": ("TDVP", "TDVP chi=2048"),
    "exact_continuous": ("exact", "Exact"),
}


def released(U):
    """Rows of the table at one interaction."""
    file, rows = zenodo.path("56_qubits", "fermionic_dynamics", f"U_{U}", "exp_vals.h5"), {}
    tables = {key: zenodo.table(file, key) for key in {key for key, _ in SERIES.values()}}
    empty = dict.fromkeys(("doublons", "doublons_error", "holons", "holons_error"))
    for series, (key, method) in SERIES.items():
        c, measured = tables[key], series in ("raw", "mitigated")
        for column in ("doublons", "holons"):
            for k in np.flatnonzero((c["obs_type"] == f"{column[:-1]}_sum") & (c["method"] == method)):
                time = round(float(c["ev_time"][k]), 2)
                if time in TIMES:
                    row = rows.setdefault((series, time), dict(U=U, time=time, series=series) | empty)
                    row[column] = float(c["obs_val"][k])
                    row[f"{column}_error"] = float(c["obs_err"][k]) if measured else None
    return list(rows.values())


def main():
    options(__doc__)
    clock, rows = Clock(), [row for U in (0, 4) for row in released(U)]
    tolerances = {"doublons": 1e-6, "holons": 1e-6}
    finish(compare("trapped_ion_doublons.csv", rows, ("U", "time", "series"), tolerances), clock)


if __name__ == "__main__":
    main()
