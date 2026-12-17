"""Finite-amplitude incremental input search using forward and adjoint Jacobians.

The scalar example follows the forward/backward Jacobian reference in the
local research archive. It is an experiment on one nominal trajectory, not
a global incremental-passivity certificate.
"""

import numpy as np
from scipy.integrate import solve_ivp


HORIZON = 4.0
INITIAL_STATE = -1.0


def basis(t, size):
    return np.cos(np.arange(size) * np.pi * t / HORIZON)


def nominal_input(t):
    return 0.8 * np.sin(1.2 * t)


def pair_solution(coefficients):
    coefficients = np.asarray(coefficients, dtype=float)
    if coefficients.ndim != 1 or coefficients.size == 0:
        raise ValueError("coefficients must be a nonempty one-dimensional vector")
    if not np.all(np.isfinite(coefficients)):
        raise ValueError("coefficients must be finite")

    def rhs(t, state):
        x0, x1 = state[:2]
        du = coefficients @ basis(t, coefficients.size)
        u = nominal_input(t)
        dy = x1 - x0
        return [x0 - x0**3 + u, x1 - x1**3 + u + du,
                du * dy, dy * dy]

    sol = solve_ivp(rhs, (0, HORIZON), [INITIAL_STATE, INITIAL_STATE, 0, 0],
                    dense_output=True, rtol=2e-10, atol=1e-12)
    if not sol.success:
        raise ArithmeticError("Paired simulation failed: " + sol.message)
    energy = sol.y[3, -1]
    if not np.isfinite(energy) or energy <= 1e-12:
        raise ValueError("output difference energy must exceed 1e-12")
    return sol, sol.y[2, -1] / energy


def objective_and_gradient(coefficients):
    """Return r=integral(du*dy)/integral(dy^2) and its adjoint gradient."""
    coefficients = np.asarray(coefficients, dtype=float)
    sol, ratio = pair_solution(coefficients)
    energy = sol.y[3, -1]
    size = coefficients.size

    def adjoint_rhs(t, state):
        x0, x1 = sol.sol(t)[:2]
        dy = x1 - x0
        phi = basis(t, size)
        du = coefficients @ phi
        a = 1 - 3 * x1**2
        p = state[0]
        forcing = du - 2 * ratio * dy
        return np.concatenate(([-a * p - forcing], -phi * (dy + p) / energy))

    adj = solve_ivp(adjoint_rhs, (HORIZON, 0), np.zeros(size + 1),
                    rtol=2e-10, atol=1e-12)
    if not adj.success:
        raise ArithmeticError("Backward adjoint integration failed: " + adj.message)
    return ratio, adj.y[1:, -1]


def forward_reverse_variation(coefficients, direction):
    """Transport a variation forward and back along the perturbed trajectory."""
    coefficients = np.asarray(coefficients, dtype=float)
    direction = np.asarray(direction, dtype=float)
    if direction.shape != coefficients.shape or not np.all(np.isfinite(direction)):
        raise ValueError("direction must be finite and match coefficients")
    sol, _ = pair_solution(coefficients)

    def forward(t, value):
        x1 = sol.sol(t)[1]
        return [(1 - 3 * x1**2) * value[0] + direction @ basis(t, direction.size)]

    variation = solve_ivp(forward, (0, HORIZON), [0.0], dense_output=True,
                          rtol=2e-10, atol=1e-12)
    if not variation.success:
        raise ArithmeticError("Forward Jacobian integration failed: " + variation.message)

    def reverse(s, value):
        t = HORIZON - s
        x1 = sol.sol(t)[1]
        return [-(1 - 3 * x1**2) * value[0] - direction @ basis(t, direction.size)]

    backward = solve_ivp(reverse, (0, HORIZON), [variation.y[0, -1]],
                         rtol=2e-10, atol=1e-12)
    if not backward.success:
        raise ArithmeticError("Reverse Jacobian integration failed: " + backward.message)
    return variation, backward.y[0, -1]


def gradient_descent(initial, iterations=80):
    """Projected gradient descent on a fixed coefficient-norm sphere."""
    coefficients = np.asarray(initial, dtype=float).copy()
    radius = np.linalg.norm(coefficients)
    if not np.isfinite(radius) or radius <= 1e-8:
        raise ValueError("initial coefficients must have nonzero finite norm")
    history = []
    reason = "iteration limit"
    for _ in range(iterations):
        ratio, gradient = objective_and_gradient(coefficients)
        history.append(ratio)
        tangent = gradient - coefficients * (coefficients @ gradient) / radius**2
        norm2 = tangent @ tangent
        if norm2 < 1e-12:
            reason = "projected gradient tolerance"
            break
        step = 1.0
        for _ in range(24):
            trial = coefficients - step * tangent
            trial *= radius / np.linalg.norm(trial)
            _, trial_ratio = pair_solution(trial)
            if trial_ratio <= ratio - 1e-4 * step * norm2:
                coefficients = trial
                break
            step *= 0.5
        else:
            reason = "line search could not find further decrease"
            break
    final_ratio, _ = objective_and_gradient(coefficients)
    if not history or final_ratio != history[-1]:
        history.append(final_ratio)
    return coefficients, np.array(history), reason


def main():
    initial = np.array([0.8, 0.0, 0.0, 0.0])
    initial_ratio, _ = objective_and_gradient(initial)
    final, history, reason = gradient_descent(initial)
    _, reverse_error = forward_reverse_variation(final, [0.3, -0.2, 0.1, 0.4])
    print("Paired incremental search; x(0)=-1, T=4, epsilon=0")
    print("initial rho bound={:.6f}; final rho bound={:.6f}".format(
        2 * initial_ratio, 2 * history[-1]))
    print("coefficients={}, iterations={}, stop={}".format(final, len(history) - 1, reason))
    print("reverse Jacobian initial-state error={:.3g}".format(abs(reverse_error)))
    print("Bound applies to these matched-start trials; it is not a certificate.")


if __name__ == "__main__":
    main()
