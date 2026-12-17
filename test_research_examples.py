"""Focused numerical regression checks for the reference-based examples."""

import unittest

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.signal import lsim

from hjb_examples import discounted_lqr, nonlinear_hjb, trajectory_riccati
from incremental_gradient_examples import (
    forward_reverse_variation, gradient_descent, objective_and_gradient, pair_solution,
)
from plot_examples import exact_front, sampled_front


class ResearchExampleTests(unittest.TestCase):
    def test_incremental_adjoint_gradient_and_reverse_flow(self):
        coefficients = np.array([0.5, -0.35, 0.2, 0.1])
        direction = np.array([0.4, 0.1, -0.3, 0.25])
        step = 1e-5
        _, gradient = objective_and_gradient(coefficients)
        finite_gradient = np.array([
            (pair_solution(coefficients + step * axis)[1] -
             pair_solution(coefficients - step * axis)[1]) / (2 * step)
            for axis in np.eye(coefficients.size)
        ])
        np.testing.assert_allclose(gradient, finite_gradient, atol=1e-7, rtol=1e-6)
        plus, plus_ratio = pair_solution(coefficients + step * direction)
        minus, minus_ratio = pair_solution(coefficients - step * direction)
        self.assertAlmostEqual(gradient @ direction,
                               (plus_ratio - minus_ratio) / (2 * step), places=7)
        variation, reversed_initial = forward_reverse_variation(coefficients, direction)
        self.assertAlmostEqual(variation.y[0, -1],
                               (plus.y[1, -1] - minus.y[1, -1]) / (2 * step), places=7)
        self.assertAlmostEqual(reversed_initial, 0.0, places=7)
        with self.assertRaises(ValueError):
            pair_solution(np.zeros(4))

    def test_incremental_descent_improves_valid_trial(self):
        initial = np.array([0.8, 0.0, 0.0, 0.0])
        final, history, reason = gradient_descent(initial, iterations=20)
        self.assertAlmostEqual(np.linalg.norm(final), np.linalg.norm(initial), places=12)
        self.assertTrue(np.all(np.diff(history) <= 1e-10))
        self.assertLess(history[-1], history[0] - 0.1)
        self.assertTrue(reason)

    def test_nonlinear_hjb_identity_and_lyapunov_decrease(self):
        x = np.linspace(-3, 3, 61)
        for u in (-2.0, 0.0, 1.0, -2 * x):
            _, _, _, h = nonlinear_hjb(x, u)
            np.testing.assert_allclose(h, (u + 2 * x) ** 2, atol=1e-12)
        dynamics, value, cost, h = nonlinear_hjb(x, -2 * x)
        np.testing.assert_allclose(h, 0, atol=1e-12)
        np.testing.assert_allclose(4 * x * dynamics, -cost, atol=1e-12)
        self.assertTrue(np.all(value >= 0))

    def test_discounted_lqr_stability_and_lyapunov_identity(self):
        for gamma, stable in ((1.0, True), (3.0, False)):
            _, _, p, _, acl, m = discounted_lqr(gamma)
            self.assertLess(np.linalg.norm(acl.T @ p + p @ acl + m), 1e-8)
            self.assertEqual(max(np.linalg.eigvals(acl).real) < 0, stable)
        self.assertGreater(np.linalg.eigvalsh(discounted_lqr(1.0)[-1]).min(), 0)
        self.assertLess(np.linalg.eigvalsh(discounted_lqr(3.0)[-1]).min(), 0)

    def test_trajectory_riccati_completion_of_squares(self):
        t, matrices, sigma, error = trajectory_riccati(0.8, points=3001)
        self.assertGreater(sigma, 1e-7)
        self.assertLess(error, 1e-7)
        a = lambda time: np.array([[0.0, 1.0], [-1.0 - 0.5 * np.sin(time),
                                                 0.3 * np.cos(time)]])
        b = np.array([0.0, 1.0])
        c = np.array([1.0, 0.5])
        sol = solve_ivp(lambda time, x: a(time) @ x + b * np.sin(2 * time),
                        (t[0], t[-1]), np.zeros(2), t_eval=t,
                        rtol=1e-10, atol=1e-12)
        self.assertTrue(sol.success)
        x = sol.y.T
        u = np.sin(2 * t)
        y = x @ c
        supply = u * y + 0.1 * u * u + 0.8 * y * y
        feedback = np.einsum("i,tij,tj->t", b, matrices, x) + x @ (c / 2)
        square = 0.1 * (u + feedback / 0.1) ** 2
        self.assertAlmostEqual(trapezoid(supply, t), trapezoid(square, t), places=5)

    def test_foh_sampled_front_matches_direct_simulation(self):
        samples, dt = 40, 0.01
        t = np.arange(samples) * dt
        a = np.array([[0.0, 1.0], [-2.0, -3.0]])
        b = np.array([[0.0], [1.0]])
        c = np.array([[1.0, 0.0]])
        for d in (0.0, 0.5):
            columns = []
            for k in range(1, samples):
                u = np.zeros(samples)
                u[k] = 1
                _, y, _ = lsim((a, b, c, [[d]]), U=u, T=t, interp=True)
                columns.append(y[1:])
            g = np.column_stack(columns)
            for rho in (-2.0, 1.0):
                matrix = g + g.T - rho * g.T @ g
                expected = np.linalg.eigvalsh(matrix)[0]
                actual = sampled_front(d, [rho], samples=samples, dt=dt)[0]
                self.assertAlmostEqual(actual, expected, places=7)

    def test_sampled_boundary_is_close_to_continuous_reference(self):
        for d in (0.0, 0.5):
            for rho, sampled in zip((-2.0, 0.0, 2.0),
                                    sampled_front(d, [-2.0, 0.0, 2.0])):
                self.assertLess(abs(sampled - exact_front(rho, d)), 0.015)


if __name__ == "__main__":
    unittest.main()
