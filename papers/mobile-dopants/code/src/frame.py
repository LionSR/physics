"""The transformation S = exp(-i R . P) of Lee, Low and Pines for one hole among spins, Eq. (3).

S takes a hole at r and spins sigma, labelled by their position x relative to the hole, to the state with the spins s(r + x) = sigma(x).
check() applies every hop c^+_{r,s} c_{r+d,s}, with its fermion sign, to all states of a small torus and compares S^+ (hop) S with

    |r> -> |r + d>,    (T_d sigma)(x) = sigma(x + d) for x != -d,    (T_d sigma)(-d) = sigma(d).

A basis state carries the sign (-1)^(index of the hole). The sign of a hop is then -1 for all of them. On a state of the hole with
momentum k the shift by d is the number exp(-i k . d).
"""
from itertools import product


def add(a, b, size):
    return tuple((x + y) % n for x, y, n in zip(a, b, size))


def shift(sigma, d, size):
    """T_d: all spins move by -d, and the spin that the hole passes ends behind it."""
    behind = add((0, 0), (-d[0], -d[1]), size)
    return {x: sigma[d] if x == behind else sigma[add(x, d, size)] for x in sigma}


def hop(hole, spins, d, index, size):
    """c^+ c for the particle at hole + d, on the ordered product of one creation operator per spin. Returns the new state and its sign."""
    source = add(hole, d, size)
    order = [index[hole] if site == source else index[site] for site in sorted(spins, key=index.get)]
    swaps = sum(a > b for k, b in enumerate(order) for a in order[:k])
    moved = {site: s for site, s in spins.items() if site != source}
    moved[hole] = spins[source]
    return source, moved, (-1) ** (swaps + index[hole] + index[source])


def check(size=(3, 2)):
    """Number of hops compared, number of differences, and the set of signs."""
    sites = list(product(*map(range, size)))
    index, relative = {r: k for k, r in enumerate(sites)}, sites[1:]
    count, different, signs = 0, 0, set()
    for d, r, values in product(relative, sites, product((0, 1), repeat=len(relative))):
        sigma = dict(zip(relative, values))
        hole, spins, sign = hop(r, {add(r, x, size): s for x, s in sigma.items()}, d, index, size)
        seen = {x: spins[add(hole, x, size)] for x in relative}
        count, different = count + 1, different + (seen != shift(sigma, d, size))
        signs.add(sign)
    return count, different, signs


if __name__ == "__main__":
    print("hops, differences, signs:", *check())
