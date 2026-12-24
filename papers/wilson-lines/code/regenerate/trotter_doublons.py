"""Effect of the Trotter steps of the trapped-ion experiment on the number of doublons. Writes trotter_doublons.csv.

The experiment reaches every time with four second-order Trotter steps. At U = 0 the number of doublons of this
circuit is known on all 28 sites, see trapped_ion_doublons.csv. For U = 4 the circuit is applied here to clusters
with the same initial states of triplets and compared with continuous time: to the 5 x 4 cluster of clusters.py
and to two of the 3 x 4 tori of small_tori.py. The order of the hops in the circuit is defined only without a shift.

The states are exact. On 12 sites, continuous time uses QuSpin and SciPy. In the circuit the hops of a step are a
unitary matrix for a single particle, and its minors give the matrix for all configurations of one spin.
On 20 sites both come from the state-vector program. The circuit has no further error. In continuous time the
steps 0.1 and 0.05 are extrapolated to zero, because the step 0.1 alone gives about 1% too many doublons. These rows
need about 300 GB of memory. The option `--state-vectors` makes them and nothing else.

Without options the script makes the rows for 12 sites and checks the circuit of the state-vector program against them.
"""

import sys

import numpy as np
from scipy.sparse.linalg import expm_multiply

from clusters import cluster
from common import Clock, compare, finish, flat, options, parallel
from hdlines import state_vector
from hdlines.small_systems import hubbard, pair_product
from hdlines.torus import STEPS, Torus
from small_tori import SHAPES

TORI = "3x4", "3x4 i"
TIMES = tuple(round(0.1 * k, 1) for k in range(10, 21))


def rows(shape):
    """Numbers of doublons in continuous time and in the circuit for one torus."""
    tori = {pair: Torus(3, 4, **SHAPES[shape], doublon=(1, 2) if pair else None) for pair in (1, 0)}
    N, h = tori[1].n_sites, tori[1].hopping()
    hops = [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]]
    H, states, basis = {}, None, None
    for U in (4, 0):
        H[U], states, basis = hubbard(N, (N // 2, N // 2), hops, float(U))
    doublons = states.prod(1).sum(1).astype(float)
    start = {
        pair: pair_product(N, torus.dimers, [], basis, [torus.doublon] if pair else [], triplets=True)
        for pair, torus in tori.items()
    }

    # The basis is a product with one index for the up spins and one for the down spins, over the same configurations
    n = round(len(states) ** 0.5)
    table = states.reshape(n, n, 2, N)
    one_spin = table[:, 0, 0]
    assert (table[:, :, 0] == one_spin[:, None]).all() and (table[:, :, 1] == one_spin).all()
    sites = np.nonzero(one_spin)[1].reshape(n, -1)

    def many_particles(u):
        return np.array([np.linalg.det(u[one][:, sites].swapaxes(0, 1)) for one in sites])

    found, psi, before = [], {(U, pair): start[pair] for U in H for pair in tori}, 0.0
    for t in TIMES:
        first, second = map(many_particles, tori[1].experiment_half_steps(t / STEPS))
        for (U, pair), state in psi.items():
            psi[U, pair] = expm_multiply(-1j * (t - before) * H[U], state)
            phase, circuit = np.exp(-1j * t / STEPS * U * doublons).reshape(n, n), start[pair].reshape(n, n)
            for _ in range(STEPS):
                circuit = second @ (phase * (first @ circuit @ first.T)) @ second.T
            found.append(
                dict(U=U, shape=shape, initial_pair=pair, time=t)
                | dict(continuous=np.abs(psi[U, pair]) ** 2 @ doublons, circuit=np.abs(circuit.ravel()) ** 2 @ doublons)
            )
        before = t
    return found


def doublons_of(program, torus, threads):
    """Mean number of doublons at every stop of a state-vector program."""
    return [float(line.split()[-1]) for line in state_vector.run(program, torus.initial_state(), threads)[1]]


def large_rows(pair, threads):
    """The rows of the 5 x 4 cluster at U = 4."""
    torus = cluster("5x4", bool(pair))
    coarse, fine = (
        np.array(doublons_of(torus.program(4.0, TIMES, tau=tau, n_samples=1), torus, threads)) for tau in (0.1, 0.05)
    )
    continuous = (4 * fine - coarse) / 3  # the error is quadratic in the step
    circuit = [doublons_of(torus.experiment_program(4.0, t), torus, threads)[0] for t in TIMES]
    return [
        dict(U=4, shape="5x4", initial_pair=pair, time=t, continuous=a, circuit=b)
        for t, a, b in zip(TIMES, continuous, circuit, strict=True)
    ]


def program_agrees(found):
    """The circuit of the state-vector program on 12 sites against the matrices of this script."""
    r = found[-1]
    torus = Torus(3, 4, **SHAPES[r["shape"]], doublon=(1, 2) if r["initial_pair"] else None)
    (number,) = doublons_of(torus.experiment_program(r["U"], r["time"]), torus, 4)
    print(f"circuit on 12 sites: {number:.6f} doublons in the state-vector program, {r['circuit']:.6f} from matrices")
    return abs(number - r["circuit"]) < 1e-5


def main():
    clock, heavy = Clock(), "--state-vectors" in sys.argv
    if heavy:
        fine, found = True, [r for pair in (1, 0) for r in large_rows(pair, 72)]
    else:
        found = flat(parallel(rows, TORI, options(__doc__).workers))
        found.sort(key=lambda r: (r["U"], TORI.index(r["shape"]), -r["initial_pair"], r["time"]))
        fine = program_agrees(found)
    keys = "U", "shape", "initial_pair", "time"
    limits = dict.fromkeys(("continuous", "circuit"), 1e-4 if heavy else 2e-6)
    finish(fine & compare("trotter_doublons.csv", found, keys, limits, keep=True), clock)


if __name__ == "__main__":
    main()
