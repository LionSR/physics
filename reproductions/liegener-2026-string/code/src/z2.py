"""The Z2 model in the appendix of arXiv:2612.15713v1, with its couplings adjusted to an SU(2) model as in the paper."""
import numpy as np
from model import kron, spin
from scipy.optimize import root


class Z2:
    """Hopping, electric energy, plaquette and difference of the fermion numbers on the six states of the model."""

    def __init__(self):
        shift, flux = np.array([[0.0, 1], [1, 0]]), np.diag([0.0, 1])
        parity, lower, one, species = np.diag([1.0, -1]), np.array([[0.0, 1], [0, 0]]), np.eye(2), range(2)
        # Order of the factors: upper link, lower link, two species on site 0, two species on site 1
        links = lambda a, b: kron(a, b, np.eye(16)).toarray()
        f = [kron(np.eye(4), *[parity] * k, lower, *[one] * (3 - k)).toarray() for k in range(4)]
        number = [sum(f[2 * x + a].T @ f[2 * x + a] for a in species) for x in range(2)]
        fluxes = links(flux, one) + links(one, flux)
        hop = sum(f[a].T @ (links(shift, one) - links(one, shift)) @ f[2 + a] for a in species)
        rotations = [sum(S[a, b] * f[2 * x + a].T @ f[2 * x + b] for x in range(2) for a in species for b in species) for S in spin(2)]
        even_charge = [np.diag(np.round(np.diag(fluxes + n)) % 2 == 0) for n in number]  # Gauss's law needs odd ones
        two = number[0] + number[1] - 2 * np.eye(64)
        values, states = np.linalg.eigh(sum(R @ R for R in rotations) + sum(even_charge) + two @ two)
        states = states[:, values < 1e-9]
        project = lambda A: states.conj().T @ A @ states
        self.hopping, self.electric = project((hop + hop.T) / 2), project(3 / 4 * fluxes)
        self.plaquette, self.difference = project(links(shift, shift)), project(number[0] - number[1])
        self.size = states.shape[1]
        # The even sector has the symmetric strings: no fermion pair on the two sites, and plaquette one.
        values, states = np.linalg.eigh(self.difference @ self.difference @ (np.eye(self.size) + self.plaquette) / 8)
        self.sectors = {"even": states[:, values > 0.5], "odd": states[:, values < 0.5]}

    def lowest(self, factors, g, m, sector):
        """Lowest state of a sector, with the factors of the electric, hopping and magnetic energy."""
        electric, hopping, magnetic = factors
        hopping, plaquette = hopping * self.hopping, -4 * magnetic / g**2 * self.plaquette
        P = self.sectors[sector]
        values, states = np.linalg.eigh(P.conj().T @ (hopping + plaquette + electric * g**2 / 2 * self.electric + m * self.difference) @ P)
        state = P @ states[:, 0]
        mean = lambda A: float((state.conj() @ A @ state).real)
        return {"energy": float(values[0]), "hopping": mean(hopping), "magnetic": mean(plaquette), "density": 1 + mean(self.difference) / 2}

    def tune(self, model, g):
        """Factors that give the level crossing of `model`, and its hopping and magnetic energy at half the mass of the crossing."""
        crossing = model.crossing(g)
        target = model.lowest(g, crossing / 2, "odd")

        def error(factors):
            even, odd = (self.lowest(factors, g, crossing, s)["energy"] for s in ("even", "odd"))
            state = self.lowest(factors, g, crossing / 2, "odd")
            return even - odd, state["hopping"] - target["hopping"], state["magnetic"] - target["magnetic"]

        found = root(error, (1.0, 1.0, 0.5), tol=1e-12).x
        if max(map(abs, error(found))) > 1e-9 or min(found) < 0:
            raise RuntimeError(f"no positive factors at g={g}: {found}")
        return found


def compare(models, couplings):
    """Both sides of the level crossing in SU(2) and in the Z2 model that is tuned to it."""
    z2, rows = Z2(), []
    for largest, model in models.items():
        for g in couplings:
            factors, crossing = z2.tune(model, g), model.crossing(g)
            row = {"twice_largest_spin": largest, "g": g, "crossing_mass": crossing} | dict(zip(("electric_factor", "hopping_factor", "magnetic_factor"), map(float, factors)))
            for side in ("odd", "even"):
                for name, state in (("su2", model.lowest(g, crossing, side)), ("z2", z2.lowest(factors, g, crossing, side))):
                    row |= {f"{name}_{key}_{side}": state[key] for key in ("density", "magnetic")}
            rows.append(row)
    return rows
