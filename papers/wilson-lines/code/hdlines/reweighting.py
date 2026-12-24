"""Maximum-entropy reweighting of measured samples, Eq. (3).

The weights are p(x) ~ exp(sum_k lambda_k O_k(x)). The parameters minimize the
convex function log <exp(lambda . (O - target))> + penalty/2 |lambda|^2.
"""

import numpy as np
from scipy.optimize import minimize


def normalized(exponent, counts=1.0):
    w = counts * np.exp(exponent - exponent.max())
    return w / w.sum()


def quality(weights, deviation):
    """Largest deviation of a constraint, and the effective number of samples."""
    return float(np.abs(deviation.T @ weights).max()), float(1 / (weights**2).sum())


def newton(features, target, penalty=1e-3, steps=60):
    """Weights from Newton steps with backtracking."""
    A = features - target
    parameters = np.zeros(A.shape[1])

    def value(p):
        s = A @ p
        top = s.max()
        return top + np.log(np.exp(s - top).mean()) + 0.5 * penalty * (p @ p)

    current = value(parameters)
    for _ in range(steps):
        w = normalized(A @ parameters)
        gradient = A.T @ w + penalty * parameters
        centered = A - A.T @ w
        hessian = (centered * w[:, None]).T @ centered + penalty * np.eye(len(parameters))
        direction = np.linalg.solve(hessian, gradient)
        length = 1.0
        while (
            value(parameters - length * direction) > current - 1e-4 * length * (gradient @ direction) and length > 1e-6
        ):
            length /= 2
        parameters = parameters - length * direction
        current = value(parameters)
        if np.abs(gradient).max() < 1e-6:
            break
    return normalized(A @ parameters)


def lbfgs(features, target, penalties=(1.0, 0.1, 0.01, 1e-3), counts=1.0, start=None, tolerance=2e-6):
    """Weights and parameters from L-BFGS with a penalty that is lowered in steps.

    `counts` gives the multiplicity of every sample in a bootstrap data set.
    """
    A = features - target
    parameters = np.zeros(A.shape[1]) if start is None else start
    options = dict(maxiter=4000, maxfun=8000, gtol=tolerance, ftol=1e-14, maxcor=30)
    for penalty in penalties:

        def value_and_gradient(p, penalty=penalty):
            s = A @ p
            top = s.max()
            w = counts * np.exp(s - top)
            total = w.sum()
            return top + np.log(total) + 0.5 * penalty * (p @ p), A.T @ (w / total) + penalty * p

        parameters = minimize(value_and_gradient, parameters, jac=True, method="L-BFGS-B", options=options).x
    return normalized(A @ parameters, counts), parameters
