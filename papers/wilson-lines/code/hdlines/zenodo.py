"""The published data of the two experiments: download of single files, and readers.

72 qubits: Zenodo record 17881822, one zip archive of 8.8 GB. Single members are read
with HTTP range requests, so the archive is never downloaded as a whole.
56 qubits: Zenodo record 17881394, one zip archive of 112 MB.
The files are untrusted input. Their object columns are Python pickles, which are decoded
with an unpickler that accepts nothing but NumPy arrays.
"""

import http.client
import importlib
import io
import pickle
import re
import urllib.request
import zipfile
from time import sleep

import numpy as np

from .lattice import right_particle_numbers
from .paths import RAW

ARCHIVES = {
    "72_qubits": (
        "https://zenodo.org/api/records/17881822/files/programmable_simulation_fermi_hubbard.zip/content",
        8798281890,
    ),
    "56_qubits": ("https://zenodo.org/api/records/17881394/files/fermionic_dynamics.zip/content", 111888160),
}
SINGLETS, NEEL = "singlets_with_distance_2_hole", "distance_2_hole"
SHOTS_PER_CIRCUIT = 10000  # each time point has 20 compiled circuits with this many consecutive shots


class RemoteFile(io.RawIOBase):
    """Read-only file on a web server that supports range requests, read in blocks of 1 MiB."""

    def __init__(self, url, size):
        self.url, self.size, self.position, self.blocks = url, size, 0, {}

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = offset + (0, self.position, self.size)[whence]
        return self.position

    def block(self, k, length=1 << 20):
        if k not in self.blocks:
            if len(self.blocks) > 64:
                self.blocks.clear()
            self.blocks[k] = self.download(k * length, min((k + 1) * length, self.size))
        return self.blocks[k]

    def download(self, start, stop, attempts=5):
        headers = {"Range": f"bytes={start}-{stop - 1}", "User-Agent": "python-range-reader"}
        for attempt in range(attempts):
            if attempt:
                sleep(2**attempt)
            try:
                with urllib.request.urlopen(urllib.request.Request(self.url, headers=headers), timeout=30) as reply:
                    data = reply.read()
                if len(data) == stop - start:
                    return data
                problem = "the server did not return the requested range"
            except (OSError, http.client.HTTPException) as error:
                problem = error
        # zipfile would report an OSError as a damaged archive.
        raise RuntimeError(f"no data from {self.url} after {attempts} attempts: {problem}")

    def readinto(self, buffer):
        n = min(len(buffer), self.size - self.position)
        done = 0
        while done < n:
            k, offset = divmod(self.position, 1 << 20)
            part = self.block(k)[offset : offset + n - done]
            buffer[done : done + len(part)] = part
            done += len(part)
            self.position += len(part)
        return done


def members(archive):
    """The files of an archive on the server, without downloading them."""
    remote = zipfile.ZipFile(io.BufferedReader(RemoteFile(*ARCHIVES[archive]), 1 << 20))
    return remote, [m for m in remote.infolist() if not m.is_dir() and "__MACOSX" not in m.filename]


def path(archive, *parts):
    file = RAW.joinpath(archive, *parts)
    if not file.exists():
        raise SystemExit(f"{file} is missing. Run: python code/regenerate/download.py --run")
    return file


def folder(state, L, flux, U, steps=3):
    return (
        "programmable_simulation_fermi_hubbard",
        state,
        f"{L}x{L}",
        f"mag_field_{flux}",
        f"U_{U}",
        f"trotter_layers_{steps}",
    )


def read_shots(file, time, site):
    """All shots of one time as an array (shots, 2, sites). `site(x, y)` gives the number of a site."""
    import h5py

    with h5py.File(file, "r") as h5:
        data = h5["data"][str(time)]
        bits = np.unpackbits(data[()], axis=-1)[:, : data.attrs["original_shape"][1]]
        labels = [re.fullmatch(r"\((\d),(\d),(up|down)\)", str(q)) for q in h5["metadata"].attrs["qubit_order"]]
    qubits = {(m[3] == "down", site(int(m[1]), int(m[2]))): k for k, m in enumerate(labels) if m}
    n_sites = len(qubits) // 2
    return np.stack([bits[:, [qubits[spin, i] for i in range(n_sites)]] for spin in (False, True)], 1).astype(np.int8)


def shots(state, L, flux, U, time, steps=3):
    """Shots with the right particle numbers, and the compiled circuit (0 to 19) of each."""
    samples = read_shots(path("72_qubits", *folder(state, L, flux, U, steps), "shots.h5"), time, lambda x, y: x * L + y)
    keep = right_particle_numbers(samples, L)
    return samples[keep], (np.arange(len(samples)) // SHOTS_PER_CIRCUIT)[keep]


class ArraysOnly(pickle.Unpickler):
    """Accepts NumPy arrays. Numbers with uncertainties become inert objects."""

    class Ignored:
        def __new__(cls, *args, **kwargs):
            return object.__new__(cls)

        def __init__(self, *args, **kwargs):
            pass

        def __setstate__(self, state):
            pass

    def find_class(self, module, name):
        if module.startswith("uncertainties."):
            return self.Ignored
        if (module, name) == ("copyreg", "_reconstructor"):
            return lambda cls, base, state: self.Ignored()
        if (module, name) == ("builtins", "object"):
            return object
        module = module.replace("numpy.core", "numpy._core")
        allowed = {
            ("numpy._core.multiarray", "_reconstruct"),
            ("numpy._core.multiarray", "scalar"),
            ("numpy", "ndarray"),
            ("numpy", "dtype"),
            ("_codecs", "encode"),
        }
        if (module, name) not in allowed:
            raise pickle.UnpicklingError(f"refused to load {module}.{name}")
        return getattr(importlib.import_module(module), name)


def table(file, key):
    """One table of an `exp_vals.h5` file as {column: array}."""
    import h5py

    columns = {}
    with h5py.File(file, "r") as h5:
        group = h5[key]
        for block in range(int(group.attrs["nblocks"])):
            names = [n.decode() for n in group[f"block{block}_items"][()]]
            values = group[f"block{block}_values"]
            values = ArraysOnly(io.BytesIO(bytes(values[0]))).load() if values.dtype == object else values[()]
            if values.shape[1] != len(names):
                values = values.T
            columns |= {name: values[:, k] for k, name in enumerate(names)}
    return columns


def local_values(state, L, flux, U, method, bond_dimension=None):
    """Published <Z> and <ZZ> as {time: (Z, ZZ)} with modes 0..N-1 for up and N..2N-1 for down spins.

    `method` is "exact" (U = 0), "mitigated", "raw" or "TDVP".
    """
    c, N, out = table(path("72_qubits", *folder(state, L, flux, U), "exp_vals.h5"), method), L * L, {}
    for k, (time, sites, spins, value) in enumerate(
        zip(c["ev_time"], c["site_coords"], c["spins"], c["obs_val"], strict=True)
    ):
        if bond_dimension is not None and c["max_bond_dimension"][k] != bond_dimension:
            continue
        Z, ZZ = out.setdefault(round(float(time), 2), (np.full(2 * N, np.nan), np.full((2 * N, 2 * N), np.nan)))
        modes = [int(x) * L + int(y) + N * (str(s) == "down") for (x, y), s in zip(sites, spins, strict=True)]
        if len(modes) == 1:
            Z[modes[0]] = value
        elif len(modes) == 2:
            ZZ[modes[0], modes[1]] = ZZ[modes[1], modes[0]] = value
    return out
