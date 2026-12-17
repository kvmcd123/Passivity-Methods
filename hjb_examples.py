"""Reproduce the discounted LQR and finite-horizon Riccati examples.

These are numerical checks of the models in the supplied HJB/Lyapunov
reference, not general nonlinear HJB or passivity solvers.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_are


def nonlinear_hjb(x, u):
    """Exact nonlinear HJB identity for xdot=x-x^3+u."""
    dynamics = x - x**3 + u
    value = 2 * x**2
    stage_cost = 4 * x**4 + u**2
    hamiltonian = stage_cost + 4 * x * dynamics
    return dynamics, value, stage_cost, hamiltonian


def discounted_lqr(gamma):
    a = np.array([[0.0, 1.0], [2.0, -1.0]])
    b = np.array([[0.0], [1.0]])
    q = np.eye(2)
    r = np.eye(1)
    p = solve_continuous_are(a - gamma * np.eye(2) / 2, b, q, r)
    k = np.linalg.solve(r, b.T @ p)
    acl = a - b @ k
    m = q + k.T @ r @ k - gamma * p
    residual = a.T @ p + p @ a - gamma * p + q - p @ b @ k
    if np.linalg.norm(residual, ord=np.inf) > 1e-8:
        raise ArithmeticError("Discounted Riccati residual exceeds tolerance")
    if np.min(np.linalg.eigvalsh(p)) <= 0:
        raise ArithmeticError("Discounted value function is not positive definite")
    return a, b, p, k, acl, m


def trajectory_riccati(rho, epsilon=0.1, horizon=3.0, points=1201):
    """Solve the reference's regularized finite-horizon Riccati equation."""
    if epsilon <= 0:
        raise ValueError("epsilon must be positive for this Riccati example")
    b = np.array([[0.0], [1.0]])
    c = np.array([[1.0, 0.5]])
    s = c.T / 2
    q = rho * c.T @ c

    def a(t):
        return np.array([[0.0, 1.0], [-1.0 - 0.5 * np.sin(t),
                                      0.3 * np.cos(t)]])

    def rhs(t, flat):
        p = flat.reshape(2, 2)
        k = p @ b + s
        return (-(a(t).T @ p + p @ a(t) + q) + k @ k.T / epsilon).ravel()

    t = np.linspace(horizon, 0.0, points)
    sol = solve_ivp(rhs, (horizon, 0), np.zeros(4), t_eval=t,
                    rtol=1e-10, atol=1e-12)
    if not sol.success or sol.t.size != points:
        raise ArithmeticError("Backward Riccati integration failed: " + sol.message)

    def ham(t, flat):
        z = flat.reshape(4, 2)
        x, y = z[:2], z[2:]
        ah = a(t) - b @ s.T / epsilon
        qh = q - s @ s.T / epsilon
        return np.vstack((ah @ x - b @ b.T @ y / epsilon,
                          -qh @ x - ah.T @ y)).ravel()

    terminal = np.vstack((np.eye(2), np.zeros((2, 2))))
    hsol = solve_ivp(ham, (horizon, 0), terminal.ravel(), t_eval=t,
                     rtol=1e-10, atol=1e-12)
    if not hsol.success or hsol.t.size != points:
        raise ArithmeticError("Hamiltonian integration failed: " + hsol.message)
    matrices = sol.y.T.reshape(-1, 2, 2)
    zs = hsol.y.T.reshape(-1, 4, 2)
    min_singular = min(np.linalg.svd(z[:2], compute_uv=False)[-1] for z in zs)
    if min_singular < 1e-7:
        raise ArithmeticError("Hamiltonian block is nearly singular")
    equivalent = np.array([np.linalg.solve(z[:2].T, z[2:].T).T for z in zs])
    error = np.max(np.abs(matrices - equivalent))
    if error > 1e-7:
        raise ArithmeticError("Hamiltonian and Riccati solutions disagree")
    return t[::-1], matrices[::-1], min_singular, error


def main():
    x, u = 1.5, -3.0
    _, value, _, hamiltonian = nonlinear_hjb(x, u)
    if abs(hamiltonian) > 1e-12:
        raise ArithmeticError("Nonlinear HJB residual exceeds tolerance")
    print("Nonlinear HJB: x={}, optimal u={}, V={}, H={}".format(
        x, u, value, hamiltonian))
    for gamma in (1.0, 3.0):
        _, _, _, k, acl, m = discounted_lqr(gamma)
        print("gamma={}: K={}, spectral abscissa={:.6f}, min eig(M)={:.6f}".format(
            gamma, k.ravel(), max(np.linalg.eigvals(acl).real),
            min(np.linalg.eigvalsh(m))))
    t, _, sigma, error = trajectory_riccati(rho=0.8)
    print("Finite-horizon Riccati: t in [{:.1f}, {:.1f}], min sigma(X)={:.6g}, "
          "max |Pi-Y X^-1|={:.3g}".format(t[0], t[-1], sigma, error))


if __name__ == "__main__":
    main()
