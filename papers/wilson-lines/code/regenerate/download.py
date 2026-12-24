"""Download the published files that the other scripts in this folder read, into data/raw/.

    python code/regenerate/download.py            list the files and their sizes
    python code/regenerate/download.py --run      download them (about 0.7 GB)

The data of the 72-qubit experiment are one archive of 8.8 GB on Zenodo (record 17881822,
version 1.0.1, CC BY 4.0). The script reads the archive's table of contents and fetches only
the members it needs with HTTP range requests. The checksum of every member is verified. The
data of the trapped-ion experiment (record 17881394, version 1.0.2, CC BY 4.0) are one
archive of 112 MB, from which four files are read in the same way.
"""

import itertools
import sys
from concurrent.futures import ThreadPoolExecutor

from common import Clock
from hdlines import zenodo
from hdlines.paths import RAW


def wanted():
    """Members of both archives that are used."""
    names = {
        "72_qubits": [],
        "56_qubits": [("fermionic_dynamics", f"U_{U}", f) for U in (0, 4) for f in ("shots.h5", "exp_vals.h5")],
    }
    both = ("shots.h5", "exp_vals.h5")
    for U in (0, 4, 8):
        names["72_qubits"] += [
            (*zenodo.folder(zenodo.SINGLETS, L, flux, U), f) for L in (5, 6) for flux in ("0", "pi") for f in both
        ]
        names["72_qubits"] += [(*zenodo.folder(zenodo.NEEL, 4, "0", U), f) for f in both]
    names["72_qubits"] += [(*zenodo.folder(zenodo.NEEL, L, "0", 0), "shots.h5") for L in (5, 6)]
    names["72_qubits"] += [(*zenodo.folder(zenodo.SINGLETS, 5, "0", 0, steps), "shots.h5") for steps in (1, 2)]
    return {archive: {"/".join(n) for n in found} for archive, found in names.items()}


def fetch(archive, name):
    target = RAW / archive / name
    remote, _ = zenodo.members(archive)
    size = remote.getinfo(name).file_size
    if not target.exists() or target.stat().st_size != size:
        data = remote.read(name)  # verifies the CRC-32 of the member
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    return f"{name}, {size / 1e6:.1f} MB"


def main():
    clock = Clock()
    for archive, names in wanted().items():
        _, found = zenodo.members(archive)
        sizes = {m.filename: m.compress_size for m in found if m.filename in names}
        missing = names - set(sizes)
        if missing:
            sys.exit(f"not in the archive: {sorted(missing)}")
        print(f"{archive}: {len(sizes)} files, {sum(sizes.values()) / 1e6:.0f} MB to download")
        if "--run" in sys.argv:
            with ThreadPoolExecutor(4) as pool:
                for text in pool.map(fetch, itertools.repeat(archive), sorted(sizes)):
                    print(" ", text, flush=True)
        else:
            print("  " + "\n  ".join(sorted(sizes)))
    print(f"done, {clock}")


if __name__ == "__main__":
    main()
