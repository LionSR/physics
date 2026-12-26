"""Write data/published_density.csv: the mean number of atoms on each of the 109 sites, from Fig. 4.12b of the dissertation of D. Bourgund (LMU München, 2024).

usage: density_map.py Bourgund_Dominik.pdf output-folder

data/README.md says where the file is. Needs pdfimages from Poppler.

The file contains the map, the mask of its sites and the colour bar as images without losses. Every site has exactly one colour, which belongs to the colour map RdBu_r of
matplotlib with 256 steps from 0 to 2 atoms. The middle of its step is taken as the value, so the resolution is 0.008. The chains run from left to right (x).
"""
import csv
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path

import matplotlib
import matplotlib.image
import numpy as np

CHECKSUM = "7a70e7874aa5f5141b0dafe2b66c6c65bf4f003406fd39187ee44b256745a8bd"
PAGE, IMAGES = 92, (1, 2, 6)          # page of the file, with the printed number 84, and the numbers of the map, the mask and the colour bar on it
SIDE, SITES, ATOMS = 11, 109, 2.0          # positions along each direction, sites, upper end of the scale


def pictures(path):
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run(["pdfimages", "-png", "-f", str(PAGE), "-l", str(PAGE), path, f"{folder}/image"], check=True)
        return [(matplotlib.image.imread(f"{folder}/image-{k:03d}.png") * 255).round().astype(int) for k in IMAGES]


def density(path):
    chart, mask, bar = pictures(path)
    steps = matplotlib.colormaps["RdBu_r"](np.arange(256), bytes=True)[:, :3].astype(int)
    distance = abs(bar[::-1, bar.shape[1] // 2, None, :3] - steps).sum(2)          # from the lower end of the colour bar, whose colours are rounded differently
    nearest = distance.argmin(1)
    assert distance.min(1).max() < 4 and (np.diff(nearest) >= 0).all() and (nearest[0], nearest[-1]) == (0, 255)
    middle = [slice(int((k + 0.15) * len(chart) / SIDE), int((k + 0.85) * len(chart) / SIDE)) for k in range(SIDE)]
    for y in range(-(SIDE // 2), SIDE // 2 + 1):          # the top row has the largest y
        for x in range(-(SIDE // 2), SIDE // 2 + 1):
            part = middle[SIDE // 2 - y], middle[SIDE // 2 + x]
            if mask[part].any():
                step, = np.flatnonzero((steps == chart[part][0, 0, :3]).all(1))
                assert mask[part].all() and (chart[part][..., :3] == steps[step]).all()
                yield x, y, f"{(step + 0.5) / 256 * ATOMS:.4f}"


if __name__ == "__main__":
    source, target = Path(sys.argv[1]), Path(sys.argv[2])
    if sha256(source.read_bytes()).hexdigest() != CHECKSUM:
        raise SystemExit(f"{source.name} is not the version that was used here")
    table = list(density(source))
    assert len(table) == SITES
    target.mkdir(parents=True, exist_ok=True)
    with open(target / "published_density.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows([["x", "y", "atoms"], *table])
    print("wrote", target / "published_density.csv", len(table), "rows")
