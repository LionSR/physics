"""Crossings of the scaled correlations of the uniform chains (Fig. S5), and the checks of these chains.

usage: uniform_crossings.py

Reads qpt_uniform_scaling.csv and qpt_uniform_bond_check.csv. Writes qpt_uniform_crossings.csv and qpt_uniform_summary.json.
"""
import csv
import json

import numpy as np

from common import GENERATED, read


def lowest(rows, *keys):
    """At every chain length and coupling the state with the lower energy, for each value of `keys`."""
    best = {}
    for r in rows:
        k = (r["n_sites"], r["g_over_gc"], *(r[key] for key in keys))
        if k not in best or r["energy"] < best[k]["energy"]:
            best[k] = r
    return sorted(best.values(), key=lambda r: (r["n_sites"], r["g_over_gc"]))


def curve(rows, n, key="C_center_scaled", low=0, high=9):
    """Couplings and values of one chain."""
    return np.array([(r["g_over_gc"], r[key]) for r in rows if r["n_sites"] == n and low <= r["g_over_gc"] <= high]).T


def crossing(small, large):
    """First coupling at which the logarithm of the longer chain overtakes that of the shorter one, by linear interpolation."""
    g, y = small[0], np.log(small[1]) - np.log(large[1])
    hits = np.flatnonzero((y[:-1] >= 0) & (y[1:] <= 0))
    if not hits.size:
        return float("nan")
    i = hits[0]
    return float(g[i] - y[i] * (g[i + 1] - g[i]) / (y[i + 1] - y[i]))


def crossings(rows):
    """Crossings of consecutive chains from six ions on, between 0.995 and 1.065 times the critical coupling of the mean field."""
    sizes = sorted({r["n_sites"] for r in rows if r["n_sites"] >= 6})
    return [{"n_small": int(a), "n_large": int(b),
             **{key: crossing(*(curve(rows, n, f"{key}_scaled", 0.995, 1.065) for n in (a, b))) for key in ("C_center", "C_half")}} for a, b in zip(sizes, sizes[1:])]


def projected_lower_from(rows):
    """For every chain the smallest coupling at which the projected state is lower by more than 1e-9 of the energy."""
    energy = {(int(r["n_sites"]), r["g_over_gc"], r["branch"]): r["energy"] for r in rows}
    onset = {}
    for (n, g, branch), e in sorted(energy.items()):
        if branch == "proj" and e < energy[n, g, "z2_sym"] - 1e-9 * abs(energy[n, g, "z2_sym"]):
            onset.setdefault(str(n), g)
    return onset


def summary(rows, check, cross):
    center = {(r["max_bond"], r["seed"], r["g_over_gc"]): r["C_center_scaled"] for r in lowest(check, "max_bond", "seed")}
    largest = max(bond for bond, _, _ in center)
    change = {name: max(abs(c / center[24, 42, g] - 1) for (bond, seed, g), c in center.items() if chosen(bond, seed))
              for name, chosen in (("bond", lambda bond, seed: bond == largest), ("seed", lambda bond, seed: seed == 7))}
    every = [*rows, *check]
    return {
        "largest_ions": int(max(r["n_sites"] for r in rows)),
        "crossing_center": round(cross[-1]["C_center"], 4),
        "crossing_half": round(cross[-1]["C_half"], 4),
        "crossing_center_spread": round(float(np.ptp([r["C_center"] for r in cross if r["n_small"] >= 8])), 4),
        "bond_check_max_bond": int(largest),
        "bond_check_center_rel": float(f"{change['bond']:.2g}"),
        "seed_check_center_rel": float(f"{change['seed']:.2g}"),
        "projected_lower_from": projected_lower_from(rows),
        "max_iterations": int(max(r["iterations"] for r in every)),
        "unconverged_points": sum(not r["converged"] for r in every),
    }


def main():
    rows, check = read("qpt_uniform_scaling.csv"), read("qpt_uniform_bond_check.csv")
    cross = crossings(lowest(rows))
    GENERATED.mkdir(exist_ok=True)
    with open(GENERATED / "qpt_uniform_crossings.csv", "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, cross[0])
        out.writeheader()
        out.writerows(cross)
    (GENERATED / "qpt_uniform_summary.json").write_text(json.dumps(summary(rows, check, cross), indent=2) + "\n", encoding="utf-8")
    print("wrote qpt_uniform_crossings.csv and qpt_uniform_summary.json")


if __name__ == "__main__":
    main()
