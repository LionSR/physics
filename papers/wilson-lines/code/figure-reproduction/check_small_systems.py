"""Checks of the code on systems that are small enough for exact diagonalization or enumeration.

    .venv/bin/python code/figure-reproduction/check_small_systems.py

Needs the compiled programs (make -C code/cpp) and QuSpin. Takes about a minute.
"""

import sys

import numpy as np

import common  # noqa: F401  (sets the path)
from hdlines import small_systems, state_vector


def main():
    results = []

    def check(text, value, limit):
        results.append(value <= limit)
        print(f"{'pass' if value <= limit else 'FAIL'}  {text}: {value:.2g}, limit {limit:g}", flush=True)

    antiperiodic, periodic = small_systems.ring_line(-1), small_systems.ring_line(1)
    print(
        "Hubbard ring, 10 sites, U = 400, line at M = 3, 4, 5:",
        np.round(antiperiodic, 4),
        "periodic",
        np.round(periodic, 4),
    )
    bonds = np.arange(1, 4)
    for name, line in (("antiperiodic", antiperiodic), ("periodic", periodic)):
        check(
            f"ring, {name}: largest relative deviation from proportionality to M - 2",
            float(np.abs(line / bonds / line[0] - 1).max()),
            0.01,
        )
    check(
        "random model on 2 x 2 sites: largest deviation from full enumeration",
        small_systems.random_model_enumeration(),
        0.01,
    )
    exact, value, error = small_systems.dimer_sampler_3x3()
    check(
        "sampler at U = 0 on 3 x 3 sites: largest deviation from the state vector in standard errors",
        float(np.abs((value - exact) / error).max()),
        4,
    )
    exact, value, error = small_systems.contrast_4x4(state_vector.neel_circuit(4, 0, (0.4,), threads=4)[0.4], 0.4)
    check(
        "string contrast on 4 x 4 sites: Wick's theorem against state-vector samples in standard errors",
        float(np.abs((value - exact) / error).max()),
        4,
    )
    exact, value, error = small_systems.cluster_3x4()
    check("state vector on 3 x 4 sites at U = 4: doublon number against QuSpin", float(abs(value[0] - exact[0])), 0.005)
    check(
        "line on 3 x 4 sites at U = 4: samples of the state vector against QuSpin in standard errors",
        float(abs(value[1] - exact[1]) / error),
        4,
    )
    for name, with_pair in (("with", True), ("without", False)):
        line, doublons = small_systems.step_error_3x4(with_pair)
        text = f"time step 0.1 on 3 x 4 sites at U = 4, {name} the initial pair: largest relative error of"
        check(f"{text} the line", max(abs(line)), 0.01)
        check(f"{text} the number of doublons", max(abs(doublons)), 0.015)
    for flux in ("0", "pi"):
        rms, exact, value, error = small_systems.open_lattice_4x2(flux)
        name = f"state vector on the open 4 x 2 lattice at U = 4, flux {flux}, against QuSpin"
        check(f"{name}: rms deviation of all <Z> and <ZZ> in standard errors", rms, 1.5)
        check(f"{name}: line in standard errors", float(np.abs((value - exact) / error).max()), 4)
        for U in (4, 8):
            text = (
                f"time step 0.05 on the open 4 x 2 lattice at U = {U}, flux {flux}: largest relative error of the line"
            )
            check(text, small_systems.step_error_4x2(flux, U), 0.01 if U == 4 else 0.03)
    triplets, singlets, exchange = small_systems.pairs_4x2()
    check("hopping between the sites of a triplet pair, which the Pauli principle forbids", triplets, 1e-10)
    check("hopping between the sites of a singlet pair: deviation of its norm from 2", abs(singlets - 2), 1e-10)
    check("exchange of holon and doublon on the open 4 x 2 lattice: relative change of the line", exchange, 1e-8)
    print(f"{sum(results)} of {len(results)} checks pass")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
