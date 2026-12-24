"""Tables data/truncated.csv and data/clusters.csv from the raw outputs of truncated.py and weights.py.

usage: tables.py truncated <raw folder> <out.csv>                     files s<sites>_<t'>_<spins down>_<part>.npz
       tables.py clusters <raw weights> <out.csv>                     files t<sites>_<t'>_<mode>_<spins down>_<part>.npz, c_<shape>_<t'>.npz

The one-hole sectors with d and N-1-d spins down have the same weights, so the sum over d < (N-1)/2 is enough.
"""
import csv
import glob
import sys

import numpy as np

from hole import BETAS, CLUSTERS, NAMES, Torus, connected, hole_states, observables


def truncated(folder, out):
    rows = []
    for sites in (12, 16):
        for tprime in ("0.14", "-0.14"):
            sectors = [[np.load(f) for f in sorted(glob.glob(f"{folder}/s{sites}_{tprime}_{down}_*.npz"))] for down in range(sites // 2)]
            assert all(sectors), (sites, tprime)
            low, values, reach = min(float(files[0]["low"]) for files in sectors), {}, {}
            for case in [key[2:] for key in sectors[0][0].files if key.startswith("z ")]:
                Z, A = 0.0, 0.0
                for files in sectors:
                    g = np.exp(-BETAS * (float(files[0]["low"]) - low)) / float(files[0]["share"])
                    Z, A = Z + g * sum(x[f"z {case}"].ravel() for x in files), A + g[:, None] * sum(x[f"a {case}"].reshape(len(BETAS), -1) for x in files)
                values[case] = np.array([connected(x) for x in A / Z[:, None]])
                reach[case] = np.mean([float(x[f"size {case}"]) for x in sectors[-1]])  # states per initial state in the largest sector
            for case, value in values.items():
                for b, beta in enumerate(BETAS):
                    for k, name in enumerate(NAMES):
                        rows.append(dict(sites=sites, tprime=tprime, T=round(1 / beta, 4), limits=case, reach=round(reach[case], 1), observable=name,
                                         value=round(value[b, k], 5), deviation=round(value[b, k] - values["all"][b, k], 5)))
    write(out, rows)


def spin_weights(folder, sites, tprime, mode):
    """log w [state, beta] for all spin states with the hole at site 0. The code of a state has bit i set for spin up at site i."""
    table, flipped = np.full((1 << sites, len(BETAS)), np.nan), (1 << sites) - 2
    for f in glob.glob(f"{folder}/t{sites}_{tprime}_{mode}_*.npz"):
        x = np.load(f)
        table[x["codes"]] = table[flipped ^ x["codes"]] = x["log_w"]
    return table[::2]


def clusters(weights, out, sizes=(12, 16, 20)):
    rows = []
    for sites in sizes:
        torus = Torus(sites)
        codes, down, up = hole_states(sites)
        O = observables(torus, down, up)

        def average(log_w):
            p = np.exp(log_w - log_w.max())
            return connected(O @ (p / p.sum()))

        for tprime in ("0.14", "-0.14"):
            cases = {"pinned": spin_weights(weights, sites, tprime, "pinned")}
            for shape, positions in CLUSTERS.items():
                table = np.load(f"{weights}/c_{shape}_{tprime}.npz")
                own = sum(((codes >> torus.site(r)) & 1) << i for i, r in enumerate(positions))
                cases[shape] = cases["pinned"] + (table["mobile"] - table["pinned"])[own]
            if sites < 20:
                cases["exact"] = spin_weights(weights, sites, tprime, "mobile")
            assert not any(np.isnan(w).any() for w in cases.values()), (sites, tprime)
            for case, w in cases.items():
                for b, beta in enumerate(BETAS):
                    for k, value in enumerate(average(w[:, b])):
                        rows.append(dict(sites=sites, tprime=tprime, T=round(1 / beta, 4), weights=case, observable=NAMES[k], value=round(value, 5)))
    write(out, rows)


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    {"truncated": truncated, "clusters": clusters}[sys.argv[1]](*sys.argv[2:])
