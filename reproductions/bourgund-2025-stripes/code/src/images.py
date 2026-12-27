"""Correlations of the holes and spins in the tensor network, from its samples in data/samples.

usage: images.py output-folder [workers=4]          writes tensor_network.csv, evaluation.csv, other_states.csv and network_4x4.csv

A sample gives the occupation of every site. Images:
  perfect        no atom is missing. code/figure-reproduction/compare.py calculates the images of the experiment from these correlations.
  missing atoms  4.2% of the atoms are lost, and the density of empty sites grows by 2.3% through doubly occupied sites, each of which leaves another site empty.
                 For the spins, both sites of such a pair have none. The missing atoms are at random places and have the same share in all images. This tests the
                 calculation in compare.py. The average over the missing atoms is exact, because a site with n atoms looks empty with the n-th power of this share.
Hole correlations: g(d) - 1 = sum <h_i h_j> / sum <h_i><h_j> - 1 - offset, with the sums over all pairs at the distance d in the region and the offset
(Var N - N (1 - n)) / N^2 of its number N and density n of empty sites. The paper has the same offset, but the mean of the ratios <h_i h_j> / <h_i><h_j> over the
pairs, which is less stable for few samples. evaluation.csv compares both. "far 0" to "far 6" are means over the distances of two to six chains, for holes that are
displaced by 0 to 6 sites along the chains. other_states.csv compares states with another bond dimension or contraction with those of the report. Some of these runs have
many images in common, so the same groups of Markov chains are left out in both. Spin correlations: mean of (<S_i S_j> - <S_i><S_j>) / (s_i s_j) with the standard
deviations s. Distances are (along the chains, across them). `margin` sites at every edge of the lattice are left out. Errors: jackknife over 32 groups of independent
Markov chains.
For 4 x 4 sites, "energy across" is the exchange energy J_y sum (3 S^z_i S^z_j - n_i n_j / 4) over the neighbours in two chains, per site. The factor 3 uses that no
direction of the spins is preferred. "doubles" is the number of doubly occupied sites per site.
"""
import csv
import itertools
import json
import re
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

SAMPLES = Path(__file__).resolve().parents[2] / "data/samples"
IMAGES = {"perfect": (0.0, 0.0), "missing atoms": (0.042, 0.023)}
GROUPS = 32
FAR = {f"far {dx}": [f"{dx},{dy}" for dy in range(2, 7)] for dx in range(7)}
WIDE = ["0,1", "0,2", "0,3", "0,4", "0,5", "0,6", "1,0", "2,0", "3,0", "4,0", "5,0", "6,0", "1,1", "1,2", "1,3", "0,2 over low", "0,2 over high", *FAR]
SMALL = ["0,1", "0,2", "0,3", "1,0", "2,0", "3,0", "1,1", "0,2 over low", "0,2 over high"]
TESTED, COPIES = ["0,1", "0,2", "0,3", "0,4", "1,0", "2,0", "3,0", "1,1"], 16


def read(path):
    """Atoms on every site [round, chain, y, x], 0: empty, 1: down, 2: up, 3: both, and the parameters of the state."""
    z = np.load(path)
    about, packed = json.loads(str(z["about"])), z["occupation"]
    return (packed[..., None] >> np.arange(0, 8, 2, dtype=np.uint8) & 3).reshape(*packed.shape[:2], about["L"], about["L"]), about


def pairs(name, L, margin):
    """Both sites of all pairs at a distance inside the region. The even chains have the higher potential."""
    (dx, dy), over = (int(d) for d in name.split()[0].split(",")), name.rpartition("over ")[2] if "over" in name else None
    inside = range(margin, L - margin)
    out = [(L * y + x, L * (y + dy) + x + s * dx) for s in ((1, -1) if dx and dy else (1,)) for y in inside for x in inside
           if x + s * dx in inside and y + dy in inside and (over is None or over == ("high" if (y + 1) % 2 == 0 else "low"))]
    return np.array(out, int).reshape(-1, 2).T


def left_out(estimate, chains):
    """The estimate from all Markov chains, followed by those without one of the groups."""
    group = np.arange(chains) % GROUPS
    return np.array([estimate(group != g) for g in range(-1, GROUPS)])


def with_error(values):
    return values[0], np.sqrt((GROUPS - 1) / GROUPS * ((values[1:] - values[1:].mean(0)) ** 2).sum(0))


def jackknife(estimate, chains):
    return with_error(left_out(estimate, chains))


def missing_atoms(image, atoms):
    """Probability that an atom is missing, for the holes and for the spins. atoms: mean number per site."""
    loss, doubles = IMAGES[image]
    return loss + doubles / atoms, loss + 2 * doubles / atoms


def sites(L, margin):
    return np.array([L * y + x for y in range(margin, L - margin) for x in range(margin, L - margin)])


def empty_sites(n, margin, image="perfect"):
    """Probability that a site [round, chain, site] looks empty."""
    atoms = (n % 2 + n // 2).reshape(*n.shape[:2], -1)
    return missing_atoms(image, atoms[..., sites(n.shape[-1], margin)].mean())[0] ** atoms.astype(float)          # 0^0 = 1


def holes(empty, names, margin, weight=None, result=jackknife):
    """Density of empty sites, offset and the correlations with their errors. weight [round, chain]: use only a part of the samples."""
    L = round(empty.shape[-1] ** 0.5)
    region = sites(L, margin)
    w = np.ones(empty.shape[:2]) if weight is None else weight.astype(float)
    number, square = empty[..., region].sum(-1), (empty[..., region] * (1 - empty[..., region])).sum(-1)
    first, second, total = (w * number).sum(0), (w * (number**2 + square)).sum(0), w.sum(0)
    mean = (w[..., None] * empty).sum(0)
    ij = {k: pairs(k, L, margin) for name in names for k in FAR.get(name, [name])}
    both = {k: (w[..., None] * empty[..., i] * empty[..., j]).sum(0) for k, (i, j) in ij.items()}

    def estimate(use):
        t = total[use].sum()
        d, N, N2 = mean[use].sum(0) / t, first[use].sum() / t, second[use].sum() / t
        offset = (N2 - N**2 - N * (1 - N / len(region))) / N**2
        g = {k: both[k][use].sum() / t / (d[i] * d[j]).sum() - 1 - offset if len(i) else np.nan for k, (i, j) in ij.items()}
        return np.array([N / len(region), offset, *(np.mean([g[k] for k in FAR.get(name, [name])]) for name in names)])
    return result(estimate, empty.shape[1])


def change(path):
    """Share of the images that a state with another bond dimension or contraction has in common with the state of the report, and the changes of the correlations with
    their errors."""
    n, reference = (read(p)[0] for p in (path, path.with_name(re.sub(r"D\d+(_chi\d+)?_", "D16_", path.name))))
    value, error = with_error(np.subtract(*(holes(empty_sites(a, 1), TESTED, 1, result=left_out) for a in (n, reference))))
    return (n == reference).all((2, 3)).mean(), *value[2:], *error[2:]


def sorting(n, rng):
    """Change of the correlations if only images with three neighbouring numbers of empty sites are used, as in the experiment. Atoms are lost at random."""
    chance = empty_sites(n, 1, "missing atoms")
    images = np.concatenate([(rng.random(chance.shape) < chance).astype(np.float32) for _ in range(COPIES)])
    number = images[..., sites(n.shape[-1], 1)].sum(-1)
    some, every = (holes(images, TESTED, 1, w)[0] for w in (abs(number - round(number.mean())) < 1.5, None))
    return [*some[:2], *(some - every)[2:]]


def ratios(n):
    """Change of the correlations in images with missing atoms if the ratio is averaged over the pairs, as in the paper."""
    empty = empty_sites(n, 1, "missing atoms").reshape(-1, n.shape[-1] ** 2)
    mean, out = empty.mean(0), []
    for i, j in (pairs(k, n.shape[-1], 1) for k in TESTED):
        both, apart = (empty[:, i] * empty[:, j]).mean(0), mean[i] * mean[j]
        out.append((both / apart).mean() - both.sum() / apart.sum())
    return out


def atoms(n):
    """Mean number of atoms with spin down and with spin up on the whole lattice, and the standard deviation of the number with one spin."""
    down, up = (a.sum((2, 3)).astype(float) for a in (n % 2, n // 2))
    return down.mean(), up.mean(), np.hypot(down.std(), up.std()) / 2**0.5


def chains(n):
    """Density of the holes in the higher and in the lower chains without the outermost sites, and the share of singlets among an atom of a higher chain and the atom
    beside it, if the next site of the same column is a hole. From there the first atom can hop over the lower chain. No direction of the spins is preferred."""
    n = n[..., 1:-1]          # the sites at both ends of the chains
    hole, spin, L = n == 0, (n == 2) / 2 - (n == 1) / 2, n.shape[2]
    between = np.arange(3, L - 2, 2)          # lower chains with a higher one on both sides, and none of the three at the edge
    number = product = 0
    for start, end in ((between + 1, between - 1), (between - 1, between + 1)):
        number += (hole[:, :, end] & (spin[:, :, between] != 0) & (spin[:, :, start] != 0)).sum()
        product += (hole[:, :, end] * spin[:, :, between] * spin[:, :, start]).sum()
    return hole[:, :, 2:-1:2].mean(), hole[:, :, 1:-1:2].mean(), 1 / 4 - 3 * product / number


def spins(n, names, margin, image="perfect"):
    L, down, up = n.shape[-1], *((a.reshape(*n.shape[:2], -1).astype(float)) for a in (n % 2, n // 2))
    keep = 1 - missing_atoms(image, (down + up).mean())[1]
    S, S2 = keep * (up - down) / 2, (keep * (up + down) - 2 * keep**2 * up * down) / 4
    mean, square = S.mean(0), S2.mean(0)
    ij = [pairs(k, L, margin) for k in names]
    both = [(S[..., i] * S[..., j]).mean(0) for i, j in ij]

    def estimate(use):
        m = mean[use].mean(0)
        s = np.sqrt(square[use].mean(0) - m**2)
        return np.array([((b[use].mean(0) - m[i] * m[j]) / (s[i] * s[j])).mean() for b, (i, j) in zip(both, ij, strict=True)])
    return jackknife(estimate, n.shape[1])


def energy(n, J):
    """Exchange energy and doubly occupied sites per site, with their errors."""
    down, up = (a.astype(float) for a in (n % 2, n // 2))
    atoms, S, size = down + up, (up - down) / 2, n.shape[-1] ** 2
    bonds = 3 * S[:, :, 1:] * S[:, :, :-1] - atoms[:, :, 1:] * atoms[:, :, :-1] / 4
    values = np.array([J * bonds.sum((2, 3)).mean(0), (n == 3).sum((2, 3)).mean(0)]) / size
    return jackknife(lambda use: values[:, use].mean(1), n.shape[1])


def write(path, head, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(head)
        out.writerows([x if isinstance(x, (str, int)) else "" if np.isnan(x) else f"{x:.5f}" for x in row] for row in rows)
    print("wrote", path)


def evaluate(path):
    """The rows of one file of samples for tensor_network, evaluation, other_states and network_4x4."""
    wide, tests, others, small = [], [], [], []
    n, about = read(path)
    point = [about["model"], about["D"], about["chi"], f"{about['beta']:g}", f"{about['mu']:g}"]
    if about["L"] == 4:
        (value, error), (more, more_error) = holes(empty_sites(n, 0), SMALL, 0), energy(n, about["Jy"])
        small.append([*point, *value, *more, *error, *more_error])
        return wide, tests, others, small
    for margin, image in ((1, "perfect"), (2, "perfect"), (3, "perfect"), (1, "missing atoms")):
        value, error = holes(empty_sites(n, margin, image), WIDE, margin)
        spin, spin_error = spins(n, ["1,0", "0,1"], margin, image)
        wide.append([*point, image, margin, *value, *spin, *error, *spin_error])
    tests.append([*point, *sorting(n, np.random.default_rng(zlib.crc32(path.stem.encode()))), *ratios(n), *atoms(n), *chains(n)])
    if (about["D"], about["chi"]) != (16, 32):
        others.append([*point, *change(path)])
    return wide, tests, others, small


def main(folder, workers=4):
    folder.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:          # map keeps the order of the files
        wide, tests, others, small = (list(itertools.chain(*rows)) for rows in zip(*pool.map(evaluate, sorted(SAMPLES.glob("*.npz"))), strict=True))
    columns = ["doping", "offset", *WIDE, "spin 1,0", "spin 0,1"]
    write(folder / "tensor_network.csv", ["model", "D", "chi", "beta", "mu", "image", "margin", *columns, *(f"{c} error" for c in columns)], wide)
    write(folder / "evaluation.csv", ["model", "D", "chi", "beta", "mu", "doping", "offset", *(f"{test} {c}" for test in ("sorted", "ratios") for c in TESTED),
                                    "atoms down", "atoms up", "atoms spread", "holes higher", "holes lower", "singlets"], tests)
    write(folder / "other_states.csv", ["model", "D", "chi", "beta", "mu", "same images", *TESTED, *(f"{c} error" for c in TESTED)], others)
    columns = ["doping", "offset", *SMALL, "energy across", "doubles"]
    write(folder / "network_4x4.csv", ["model", "D", "chi", "beta", "mu", *columns, *(f"{c} error" for c in columns)], small)


if __name__ == "__main__":
    main(Path(sys.argv[1]), *(int(a) for a in sys.argv[2:]))
