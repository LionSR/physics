"""Print the numbers of the supplementary files that follow directly from the tables.

usage: checks.py

The script tests the chains, asks what the agreement in Table 1 means, and takes the structure factor apart. The comparison with an
Ising magnet is in `ising_magnet.py`.
"""
import numpy as np

from common import read
from compare import CUTS, HEXAGON, MAPS, PATH, THEORIES, Z, calculated, measured_map, orbit, structure_factors, transform, visible
from fig01_bonds import BONDS, bond_averages
from table01_deviations import groups

NAMES = dict(zip(THEORIES, ("fixed axis", "averaged")))
POINTS = {"Gamma": 0.0, "M": 0.5}
THRESHOLD = 0.66
"""Measured values below this fraction of their error bar do not enter the published structure factor. We inferred this rule."""


def with_error(value, error, sign="+"):
    """Number with the error of the last digits in parentheses."""
    digits = 4 if error < 0.01 else 3 if error < 0.1 else 2
    return f"{value:{sign}.{digits}f}({error * 10**digits:.0f})"


def bond_table():
    """Rows of the table of bond averages in `supplementary/panels.md`."""
    rows = {t: bond_averages(t) for t in THEORIES}
    lines = []
    for bond in BONDS:
        for k, r in enumerate(rows[THEORIES[0]][bond]):
            theories = [with_error(rows[t][bond][k]["prediction"], rows[t][bond][k]["mc_se"]) for t in THEORIES]
            lines.append(" | ".join((f"| ({bond[0]},{bond[1]})", f"{r['tp']:.4g}", with_error(r["value"], r["err_lo"]), *theories)) + " |")
    print("Bond averages, Fig. 2b of the paper", *lines, sep="\n")
    return lines


def map_rows(theory):
    """Rows of the four maps without the central site."""
    return [r for r in read("comparison.csv") if (r["panel"], r["theory"]) == ("a", theory) and (r["dx"], r["dy"]) != (0, 0)]


def scored_maps(theory):
    """Rows of every map that Table 1 scores. They leave out the axial neighbours, which set the temperature."""
    return dict(zip(MAPS, (part[theory] for name, part in groups().items() if name.startswith("Map"))))


def statistics():
    """Largest split R-hat, and largest statistical error in units of the experimental one."""
    rows = read("comparison.csv")
    rhat, ratio = max(r["max_rhat"] for r in rows), max(r["mc_se"] / r["err_lo"] for r in rows)
    print(f"Chains: {rows[0]['chains']:.0f} per lattice, largest split R-hat {rhat:.4f}, statistical error at most {ratio:.2f} experimental errors")
    return rhat, ratio


def counts():
    """Values of the maps within the error bars, for both theories and for a theory without any correlation between different sites."""
    rows = {t: sum(scored_maps(t).values(), []) for t in THEORIES}
    for title, part in (("all pairs", {t: map_rows(t) for t in THEORIES}), ("without the axial neighbours", rows)):
        out = {NAMES[t]: sum(r["finding"] == "within" for r in part[t]) for t in THEORIES}
        out["no correlation"] = sum(abs(r["value"]) <= r["err_lo"] for r in part[THEORIES[0]])
        out["values"] = len(part[THEORIES[0]])
        print(f"Within the error bar, {title}:", ", ".join(f"{k} {v}" for k, v in out.items()))
    return out


def signs():
    """Values of the maps larger than two error bars, without the axial neighbours, and how many of them have the right sign in both theories."""
    clear = [[r for rows in scored_maps(t).values() for r in rows if abs(r["value"]) > 2 * r["err_lo"]] for t in THEORIES]
    right = [sum(r["value"] * r["prediction"] > 0 for r in rows) for rows in clear]
    each = [sum(r["tp"] == tp for r in clear[0]) for tp in MAPS]
    print(f"Signs without the axial neighbours: {len(clear[0])} values exceed two error bars", tuple(each),
          "| right sign in", ", ".join(f"{n} ({NAMES[t]})" for t, n in zip(THEORIES, right)))
    return len(clear[0]), *right


def scale():
    """Calculated map without the axial neighbours as a multiple of the measured one: factor of the best fit, correlation coefficient,
    and mean absolute deviation in units of the mean size of the measured values."""
    out = {}
    for tp in MAPS:
        for theory in THEORIES:
            x, y = np.transpose([(r["value"], r["prediction"]) for r in scored_maps(theory)[tp]])
            out[tp, theory] = x @ y / (x @ x), np.corrcoef(x, y)[0, 1], np.mean(abs(y - x)) / np.mean(abs(x))
        print(f"Map {tp} without the axial neighbours, calculated over measured:",
              ", ".join("{} {:.2f} (correlation {:.2f}, deviation over size {:.2f})".format(NAMES[t], *out[tp, t]) for t in THEORIES))
    return out


def crossing(x, y):
    """Zero of the line between the two points where the sign changes, and the position of the first of them."""
    k = np.flatnonzero(np.diff(np.sign(y)))[0]
    return x[k] + (x[k + 1] - x[k]) * y[k] / (y[k] - y[k + 1]), k


def sign_changes():
    """Diagonal hopping at which the correlation vanishes, by linear interpolation, with the statistical error of the experiment."""
    out = {}
    for bond in ((1, 1), (2, 1)):
        rows = {t: bond_averages(t)[bond] for t in THEORIES}
        x, value, error = (np.array([r[k] for r in rows[THEORIES[0]]]) for k in ("tp", "value", "err_lo"))
        zero, k = crossing(x, value)
        slope = (value[k + 1] - value[k]) / (x[k + 1] - x[k])
        weight = (zero - x[k]) / (x[k + 1] - x[k])
        width = np.hypot((1 - weight) * error[k], weight * error[k + 1]) / abs(slope)
        theories = [crossing(x, np.array([r["prediction"] for r in rows[t]])) for t in THEORIES]
        out[bond] = zero, width, *(z for z, _ in theories)
        print(f"Sign change of {bond} between {x[k]} and {x[k + 1]}: measured {zero:.3f}({width:.3f}),",
              ", ".join(f"{NAMES[t]} {z:.3f}" for t, (z, _) in zip(THEORIES, theories)), "| same interval:", all(j == k for _, j in theories))
    return out


def transverse():
    """Correlation of the spin components perpendicular to the axis, (3 averaged - fixed) / 2, for bonds with and without direct hopping."""
    cells = calculated()
    parts = {(tp, x, y): (3 * cells["rotated", tp, x, y]["prediction"] - r["prediction"]) / 2
             for (theory, tp, x, y), r in cells.items() if theory == "longitudinal" and (x, y) != (0, 0)}
    direct = {k: [v for (tp, *d), v in parts.items() if tuple(d) == k] for k in ((1, 0), (1, 1))}
    rest = max(abs(v) for (_, *d), v in parts.items() if tuple(d) not in direct)
    for bond, values in direct.items():
        print(f"Perpendicular part of {bond}:", ", ".join(f"{v:+.4f}" for v in values))
    print(f"Perpendicular part of all other bonds: at most {rest:.4f}")
    return direct, rest


def decay():
    """Strength of the correlation against the distance for the lattice closest to the square one, averaged over equal distances."""
    tp, cells, shells = MAPS[0], calculated(), {}
    for (x, y), measured in measured_map(tp).items():
        if visible(x, y) and (x, y) != (0, 0):
            shells.setdefault(x**2 + y**2, []).append(((-1) ** (x + y), *measured, *(cells[t, tp, *orbit(x, y)]["prediction"] for t in THEORIES)))
    out = {}
    for square, rows in sorted(shells.items()):
        sign, value, error, fixed, averaged = np.transpose(rows)
        # Opposite displacements are the same measurement.
        out[square] = np.mean(sign * value), np.sqrt(2 * np.sum(error**2)) / len(rows), np.mean(sign * fixed), np.mean(sign * averaged)
    print(f"Strength of the correlation at t'/t = {tp} against the distance")
    for square, (value, error, fixed, averaged) in out.items():
        print(f"| {square**0.5:.2f} | {with_error(value, error, '')} | {fixed:.4f} | {averaged:.4f} |")
    return out


def centre():
    """Fraction of singly occupied sites, the value of the central site in the maps."""
    cells, out = calculated(), {}
    for tp in MAPS:
        out[tp] = *measured_map(tp)[0, 0], cells["longitudinal", tp, 0, 0]["prediction"]
        print("Singly occupied sites in map {}: measured {:.3f}({:.3f}), mixture {:.3f}".format(tp, *out[tp]))
    return out


def two_axes():
    """The two axial neighbours in the measured maps, and both theories, which have equal hoppings along the axes."""
    cells, out = calculated(), {}
    for tp in MAPS:
        measured = measured_map(tp)
        out[tp] = measured[1, 0][0], measured[0, 1][0], *(cells[t, tp, 1, 0]["prediction"] for t in THEORIES)
        print("Axial neighbours in map {}: measured {:.4f} and {:.4f}, fixed axis {:.4f}, averaged {:.4f}".format(tp, *out[tp]))
    return out


def two_panels():
    """Largest difference between a bond average (Fig. 2b) and the same bond in the map (Fig. 2a)."""
    out = []
    for bond in BONDS:
        for r in bond_averages(THEORIES[0])[bond]:
            if r["tp"] in MAPS:
                measured = measured_map(r["tp"])
                same = [measured[d][0] for d in {bond, bond[::-1]}]
                out.append((abs(r["value"] - np.mean(same)), bond, r["tp"], r["err_lo"]))
    worst = max(out)
    print("Bond average against map: largest difference {:.4f} for {} at {}, with an error bar of {:.4f}".format(*worst))
    return worst


def structure():
    """Structure factor at Gamma, at M and at its maximum, and again with the 37 displacements of Fig. 2a for experiment and theory alike."""
    cells, whole, common = calculated(), {}, {}
    for tp, ((value, error, low, high), theories) in structure_factors().items():
        places = {**{name: np.argmin(abs(Z - z)) for name, z in POINTS.items()}, "largest": np.argmax(value)}
        for name, k in places.items():
            # At "largest" every curve gives its own maximum, and the error is the one at the maximum of the experiment.
            picked = (curve.max() if name == "largest" else curve[k] for curve in (value, *(theories[t][0] for t in THEORIES), low, high))
            whole[tp, name] = *picked, error[k]
        print(f"Structure factor at {tp}:", *("\n  {} {:.3f}, fixed axis {:.3f}, averaged {:.3f}, simulation {:.3f} to {:.3f}, error bar {:.3f}".format(n, *whole[tp, n])
                                             for n in places), "\n  fixed axis at M {:.2f}({:.2f}), averaged {:.2f}({:.2f})".format(*(v for t in THEORIES for v in theories[t][:, 16])))
    for tp in MAPS:
        measured = np.array([measured_map(tp)[*d][0] for d in HEXAGON])
        maps = (measured, *(np.array([cells[t, tp, *orbit(*d)]["prediction"] for d in HEXAGON]) for t in THEORIES))
        curves = [transform(HEXAGON, m, PATH, periodic=False) for m in maps]
        common[tp] = {name: [c[np.argmin(abs(Z - z))] for c in curves] for name, z in POINTS.items()}
        print(f"Structure factor at {tp} from the same 37 displacements:",
              "; ".join("{} {:.3f}, fixed axis {:.3f}, averaged {:.3f}".format(n, *v) for n, v in common[tp].items()))
    return whole, common


def curves():
    """Mean absolute difference between the published points of Fig. 2d and the centre of the published simulation, and both theories."""
    out = {}
    for tp, ((value, _, low, high), theories) in structure_factors().items():
        out[tp] = {"simulation": np.mean(abs((low + high) / 2 - value)), **{NAMES[t]: np.mean(abs(theories[t][0] - value)) for t in THEORIES}}
        print(f"Mean absolute difference from the published structure factor at {tp}:", ", ".join(f"{k} {v:.3f}" for k, v in out[tp].items()))
    return out


def outside_the_band():
    """Number of published points that lie more than two error bars outside the published simulation, for both lattices."""
    out = {tp: int(sum(np.maximum(low - value, value - high) > 2 * error)) for tp, ((value, error, low, high), _) in structure_factors().items()}
    print("Points more than two error bars outside the published simulation:", ", ".join(f"{n} of {len(Z)} at {tp}" for tp, n in out.items()))
    return out


def calibrated_part():
    """Share of the site itself and of its axial neighbours in the largest published value of the structure factor, for both lattices."""
    out = {}
    for tp, ((value, *_), _) in structure_factors().items():
        near = {d: v for d, (v, _) in measured_map(tp).items() if d in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))}
        peak = np.argmax(value)
        out[tp] = transform(np.array(list(near)), np.array(list(near.values())), PATH[peak], periodic=False).item() / value[peak]
        print(f"Share of the site and its axial neighbours in the peak at {tp}: {out[tp]:.2f}")
    return out


def published_points():
    """Which measured values enter the published structure factor.

    For both lattices: number of values in the window and in the sum, largest difference between the transform of these values and the
    published points, smallest and largest ratio of the published errors and the sum in quadrature, and largest change if no value is left out.
    """
    out = {}
    for tp, ((value, error, *_), _) in structure_factors().items():
        # The window is the whole map on the first lattice and the displacements shorter than 5 on the last one.
        measured = {d: v for d, v in measured_map(tp).items() if tp == CUTS[0] or np.hypot(*d) < 5}
        kept = {d: v for d, v in measured.items() if abs(v[0]) > THRESHOLD * v[1]}
        curve, every = (transform(np.array(list(part)), np.array([v for v, _ in part.values()]), PATH, periodic=False) for part in (kept, measured))
        quadrature = np.sqrt(np.sum([(e * np.cos(PATH @ d)) ** 2 for d, (_, e) in kept.items()], axis=0))
        ratio = error / quadrature
        out[tp] = len(measured), len(kept), abs(curve - value).max(), ratio.min(), ratio.max(), abs(every - value).max()
        print("Published points at {}: {} values in the window, {} kept, largest difference {:.5f}, errors {:.3f} to {:.3f} times the sum in quadrature,"
              " change without the threshold at most {:.3f}".format(tp, *out[tp]))
    return out


def main():
    for check in (statistics, bond_table, counts, signs, scale, sign_changes, transverse, decay, centre, two_axes, two_panels, structure, curves, outside_the_band, calibrated_part, published_points):
        check()


if __name__ == "__main__":
    main()
