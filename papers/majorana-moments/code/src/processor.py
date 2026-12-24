"""Read the published measurements of the processor.

The archive belongs to the authors of arXiv:2605.04025 and is not part of this folder. It is
attached to issue 231 of the Quantum Advantage Tracker. usage: python code/src/processor.py <Archive.zip>
"""

import hashlib
import io
import pickle
import sys
import zipfile

import numpy as np

URL = "https://github.com/user-attachments/files/30198836/Archive.zip"
SHA256 = "9d7734e0387d2b1d987cc8dcc2836b1c5cd2dda869c0d8f1cf1ecb8e7124ea61"
SERIES = {
    "raw": "raw_hw",
    "readout mitigation": "mm",
    "readout mitigation and decay recovery": "mm_and_dr",
    "TDVP, bond dimension 2048": "tdvp",
}


class ArraysOnly(pickle.Unpickler):
    """Load nothing but plain NumPy arrays from the pickled files."""

    def find_class(self, module, name):
        allowed = {
            ("numpy", "dtype"): np.dtype,
            ("numpy", "ndarray"): np.ndarray,
            ("numpy._core.multiarray", "_reconstruct"): np._core.multiarray._reconstruct,
        }
        return allowed[(module, name)]


def read(path, series):
    """Table [t, p, q] of <n_p n_q> with modes ordered up, down at site 0, up, down at site 1, ..."""
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != SHA256:
            raise ValueError("this is not the archive used in the paper")
    with zipfile.ZipFile(path) as z:
        one, two = (ArraysOnly(io.BytesIO(z.read(f"{SERIES[series]}_data_{k}_pt.pkl"))).load() for k in (1, 2))
    assert len(one) == 120 and len(two) == 7140
    mode = lambda site, spin: 2 * int(site) + ("up", "down").index(spin)
    out = np.full((len(one[0, "up"]), 120, 120), np.nan)
    for (i, s), v in one.items():
        out[:, mode(i, s), mode(i, s)] = v
    for (i, s, j, r), v in two.items():
        out[:, mode(i, s), mode(j, r)] = out[:, mode(j, r), mode(i, s)] = v
    assert np.isfinite(out).all()
    return out


if __name__ == "__main__":
    for name in SERIES:
        x = read(sys.argv[1], name)
        print(name, x.shape, "total number after the first and last step", np.einsum("tii->t", x)[[1, -1]])
