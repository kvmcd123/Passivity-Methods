"""Reproduce the passivity, sampled-boundary, and HJB figures.

Run: python plot_examples.py
Requires numpy, scipy and matplotlib. Outputs are relative to this file.

For G(s)=D+1/((s+1)(s+2)), write z=omega**2 and
Q=z**2+5*z+4. The frequency bound is
    f(z) = 2*D-rho*D**2 + (b-a*z)/Q,
    a=2-2*rho*D, b=2*a-rho.
Its finite stationary points are nonnegative real roots of
    a*z**2 - 2*b*z - 5*b - 4*a = 0.
Checking those roots, z=0 and z=infinity gives the exact infimum.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.signal import cont2discrete, fftconvolve
from scipy.sparse.linalg import LinearOperator, eigsh

from hjb_examples import discounted_lqr, nonlinear_hjb, trajectory_riccati
from incremental_gradient_examples import (
    HORIZON, basis, gradient_descent, nominal_input, pair_solution,
)


OUT = Path(__file__).resolve().parent / "plots"


def frequency_bound(z, rho, d):
    a = 2.0 - 2.0 * rho * d
    b = 2.0 * a - rho
    return 2.0 * d - rho * d * d + (b - a * z) / (z * z + 5.0 * z + 4.0)


def exact_front(rho, d):
    a = 2.0 - 2.0 * rho * d
    b = 2.0 * a - rho
    coefficients = np.trim_zeros([a, -2.0 * b, -5.0 * b - 4.0 * a], "f")
    candidates = [2.0 * d - rho * d * d, frequency_bound(0.0, rho, d)]
    if len(coefficients) > 1:
        for root in np.roots(coefficients):
            if abs(root.imag) < 1e-9 and root.real >= 0:
                candidates.append(frequency_bound(root.real, rho, d))
    return min(candidates)


def check_formula():
    # Independent compactified numerical minimization, including both endpoints.
    for d in (0.0, 0.5):
        for rho in (-8.0, -2.0, 0.0, 1.0, 2.0, 4.0, 8.0):
            def compact_bound(t):
                return frequency_bound(t / (1.0 - t), rho, d)

            result = minimize_scalar(compact_bound, bounds=(0, 1), method="bounded",
                                     options={"xatol": 1e-12})
            assert result.success
            numerical = min(result.fun, frequency_bound(0, rho, d),
                            2 * d - rho * d * d)
            assert abs(numerical - exact_front(rho, d)) < 1e-7


def plot_linear():
    rhos = np.linspace(-8, 8, 801)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5), constrained_layout=True)
    ax = axes[0]
    for d, color, label in ((0.5, "#0072B2", "(61): D=0.5"),
                            (0.0, "#D55E00", "(62): D=0")):
        front = np.array([exact_front(rho, d) for rho in rhos])
        ax.plot(rhos, front, color=color, lw=2.3, label=label)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set(xlabel=r"Output index $\rho$", ylabel=r"Maximum input index $\epsilon$",
           title="Linear SISO: Pareto boundary")
    ax.text(0.03, 0.05, "Feasible frequency region: below each curve\n"
            r"$D=0$: $\omega\to\infty$ forces $\epsilon\leq 0$;"
            "\n" r"$\epsilon=0$ is infeasible for any finite $\rho$.",
            transform=ax.transAxes, fontsize=9, va="bottom",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9))
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right")

    ax = axes[1]
    sizes = 2 ** np.arange(5, 16) + 1
    for d, rho, color, label in ((0.5, 1.0, "#0072B2", "D=0.5, rho=1"),
                                  (0.0, -2.0, "#D55E00", "D=0, rho=-2")):
        exact = exact_front(rho, d)
        errors = []
        for n in sizes:
            omega = np.linspace(0, 20, n)
            estimate = min(np.min(frequency_bound(omega**2, rho, d)),
                           2 * d - rho * d * d)
            errors.append(abs(estimate - exact))
        ax.loglog(sizes, errors, "o-", color=color, ms=4, label=label)
    ax.set(xlabel="Number of grid points on [0, 20]",
           ylabel="Absolute error vs exact infimum",
           title="Frequency-grid estimate, not proof")
    ax.text(0.03, 0.04, "Nested grids; also tests the exact infinity limit.\n"
            "Fixed cutoff: convergence alone does not exclude omitted frequencies.",
            transform=ax.transAxes, fontsize=9, va="bottom",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9))
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.suptitle(r"$G(s)=D+1/(s^2+3s+2)$;  "
                 r"$\epsilon\leq\inf_{\omega\in\mathbb{R}}"
                 r"[2\mathrm{Re}\,G(j\omega)-\rho|G(j\omega)|^2]$", fontsize=12)
    fig.savefig(OUT / "linear_frequency.png", dpi=160)
    plt.close(fig)


def plot_vanderpol():
    def dynamics(_t, x):
        return [x[1], (1 - x[0] ** 2) * x[1] - x[0]]

    t = np.linspace(0, 8, 4001)
    solution = solve_ivp(dynamics, (t[0], t[-1]), [0, 1], t_eval=t,
                         rtol=1e-10, atol=1e-12)
    if not solution.success:
        raise RuntimeError(solution.message)
    x, y = solution.y
    dv = (x * x + y * y - 1) / 2
    integrals = {rho: cumulative_trapezoid(-rho * y * y / 2, t, initial=0)
                 for rho in (-2, 0)}
    residual = x * x * y * y
    assert np.max(np.abs(integrals[-2] - dv -
                         cumulative_trapezoid(residual, t, initial=0))) < 1e-4

    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    rhos = np.linspace(-4, 2, 301)
    ax = axes[0, 0]
    ax.plot(rhos, -1 - rhos / 2, lw=2, color="#D55E00",
            label=r"$x_1=0,\ y=1,\ u=0$")
    ax.plot(rhos, -rhos / 2, lw=2, color="#0072B2",
            label=r"$x_1=1,\ y=1,\ u=0$")
    ax.axhline(0, color="0.4", lw=0.9)
    ax.axvline(-2, color="0.4", lw=0.9, ls="--")
    ax.set(xlabel=r"$\rho$ (with $\epsilon=0$)",
           ylabel=r"Residual $w-\dot V$", title="Storage residual sweep")
    ax.grid(alpha=0.25)
    ax.legend()

    ax = axes[0, 1]
    ax.plot(t, dv, color="#000000", lw=2, label=r"$V(t)-V(0)$")
    ax.plot(t, integrals[-2], color="#0072B2", lw=2,
            label=r"$\int_0^t w\,dt$, $\rho=-2$")
    ax.plot(t, integrals[0], color="#D55E00", ls="--", lw=2,
            label=r"$\int_0^t w\,dt$, $\rho=0$")
    ax.set(xlabel="Time", ylabel="Energy / accumulated supply",
           title="Unforced trajectory: x(0)=(0,1), u=0")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)

    ax = axes[1, 0]
    ax.fill_between([-4, -2], -3, 0, color="#CCECF2",
                    label="Certified region for this storage")
    ax.plot(-2, 0, "o", color="#D55E00", ms=8, label="Maximal pair (0, -2)")
    ax.set(xlim=(-4, 1), ylim=(-3, 1), xlabel=r"$\rho$",
           ylabel=r"$\epsilon$", title="Global certificate (not a tradeoff curve)")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", fontsize=9)

    ax = axes[1, 1]
    ax.axis("off")
    ax.text(0.02, 0.95,
            "Forced Van der Pol, μ=1\n"
            "ẋ₁=x₂,  ẋ₂=(1−x₁²)x₂−x₁+u,  y=x₂\n"
            "V=(x₁²+x₂²)/2\n\n"
            "w = uy − εu²/2 − ρy²/2\n"
            "w − V̇ = −εu²/2 + (x₁²−1−ρ/2)y²\n\n"
            "For this V: ε ≤ 0 and ρ ≤ −2, globally.\n"
            "The shaded region extends left and downward.\n"
            "A trajectory illustrates the inequality; it is not proof.",
            va="top", fontsize=11, linespacing=1.5)
    fig.suptitle("Van der Pol: analytical storage certificate and trajectory", fontsize=13)
    fig.savefig(OUT / "vanderpol_storage.png", dpi=160)
    plt.close(fig)


def plot_pinn():
    # Exactly the update in advanced_examples.py. The factor 1/2 makes the
    # squared hinge loss's gradient equal to the gradient accumulated there.
    inputs = np.array([-2.0, 0.0])
    theta = np.zeros(101)
    loss = np.zeros_like(theta)
    for k in range(len(theta)):
        residual = (1 - theta[k]) * (inputs + 1)
        violations = np.minimum(residual, 0)
        loss[k] = 0.5 * np.sum(violations**2)
        if k < len(theta) - 1:
            gradient = np.sum(-violations * (inputs + 1))
            theta[k + 1] = max(0.0, theta[k] - 0.2 * gradient)
    assert np.isclose(theta[-1], 1 - 0.8**100, atol=1e-14)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5), constrained_layout=True)
    iterations = np.arange(len(theta))
    axes[0].plot(iterations, theta, color="#0072B2", lw=2)
    axes[0].axhline(1, color="0.4", ls="--", label=r"Analytic $\theta=1$")
    axes[0].set(xlabel="Gradient-descent iteration", ylabel=r"$\theta$",
                ylim=(-0.05, 1.08), title="Candidate parameter")
    axes[0].legend()
    axes[1].semilogy(iterations, loss, color="#D55E00", lw=2)
    axes[1].set(xlabel="Gradient-descent iteration",
                ylabel="Sampled half-squared hinge loss",
                title="Actual sampled residual loss")
    for ax in axes:
        ax.grid(True, which="both", alpha=0.25)
    fig.suptitle("PINN-style candidate: sampled loss is not a certificate\n"
                 r"$V_\theta=\theta(x_1^2+x_2^2)/2$, "
                 r"$x_1=0,\ y=1,\ \rho=-2,\ \epsilon=0$; "
                 r"$u\in\{-2,0\}$; step size 0.2", fontsize=11)
    fig.savefig(OUT / "pinn_convergence.png", dpi=160)
    plt.close(fig)


def sampled_front(d, rhos, samples=2500, dt=0.01):
    """Optimize the sampled input quotient over first-order-hold inputs."""
    a = np.array([[0.0, 1.0], [-2.0, -3.0]])
    b = np.array([[0.0], [1.0]])
    c = np.array([[1.0, 0.0]])
    ad, bd, cd, dd, _ = cont2discrete((a, b, c, [[d]]), dt, method="foh")
    impulse = np.empty(samples)
    impulse[0] = dd[0, 0]
    state = bd[:, 0].copy()
    for k in range(1, samples):
        impulse[k] = (cd @ state)[0]
        state = ad @ state

    def forward(u):
        return fftconvolve(impulse, u, mode="full")[:samples]

    def adjoint(y):
        return fftconvolve(impulse, y[::-1], mode="full")[:samples][::-1]

    rng = np.random.default_rng(42)
    u = rng.normal(size=samples - 1)
    values = []
    for rho in rhos:
        def action(v):
            # u(0)=0 makes the FOH discretization's initial state physical.
            full = np.concatenate(([0.0], v))
            y = forward(full)
            return (forward(full) + adjoint(full) - rho * adjoint(y))[1:]

        op = LinearOperator((samples - 1, samples - 1), matvec=action, dtype=float)
        eig, vec = eigsh(op, k=1, which="SA", v0=u, tol=1e-8, maxiter=10000)
        u = vec[:, 0]
        residual = np.linalg.norm(action(u) - eig[0] * u)
        if residual > 1e-6:
            raise ArithmeticError("Sampled input eigenproblem did not converge")
        values.append(eig[0])
    return np.array(values)


def plot_sampled_front():
    rhos = np.linspace(-6, 4, 21)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for ax, d in zip(axes, (0.5, 0.0)):
        sampled = sampled_front(d, rhos)
        exact = np.array([exact_front(rho, d) for rho in rhos])
        ax.plot(rhos, exact, color="#0072B2", lw=2, label="Continuous-frequency boundary")
        ax.plot(rhos, sampled, "o--", color="#D55E00", ms=4,
                label="Sampled-input optimization")
        ax.axhline(0, color="0.5", lw=0.7)
        ax.set(xlabel=r"Output index $\rho$", ylabel=r"Input index $\epsilon$",
               title=f"System ({61 if d else 62}), D={d:g}")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=9)
    fig.suptitle("Continuous boundary versus finite sampled-input estimate\n"
                 "2,500 samples at 0.01 s, first-order hold; zero initial state")
    fig.savefig(OUT / "sampled_pareto.png", dpi=160)
    plt.close(fig)


def plot_time_results():
    t = np.linspace(0, 10, 2001)
    a = np.array([[0.0, 1.0], [-2.0, -3.0]])
    b = np.array([0.0, 1.0])
    p = np.array([[3.0, 1.0], [1.0, 1.0]])
    u = np.sin(t)
    sol = solve_ivp(lambda time, x: a @ x + b * np.sin(time),
                    (t[0], t[-1]), np.zeros(2), t_eval=t,
                    rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y[0] + 0.5 * u
    storage = np.einsum("it,ij,jt->t", sol.y, p, sol.y) / 2
    supply = cumulative_trapezoid(u * y - y * y, t, initial=0)
    if np.min(supply - storage) < -2e-5:
        raise ArithmeticError("Time-domain KYP inequality failed")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    axes[0].plot(t, u, label=r"input $u(t)$")
    axes[0].plot(t, y, label=r"output $y(t)$")
    axes[0].set(xlabel="Time (s)", title="Input and output: system (61)")
    axes[1].plot(t, storage, label=r"$V(x(t))-V(x(0))$")
    axes[1].plot(t, supply, label=r"$\int_0^t (uy-y^2)\,d\tau$")
    axes[1].set(xlabel="Time (s)", title=r"Storage and supply: $\epsilon=0,\ \rho=2$")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "linear_time.png", dpi=160)
    plt.close(fig)


def plot_nonlinear_time():
    t = np.linspace(0, 12, 4001)
    def rhs(time, state):
        x1, x2 = state
        return [x2, -x1 + (1 - x1 * x1) * x2 + 0.2 * np.sin(time)]

    sol = solve_ivp(rhs, (t[0], t[-1]), [0, 1], t_eval=t,
                    rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    x1, y = sol.y
    u = 0.2 * np.sin(t)
    delta_v = (x1 * x1 + y * y - 1) / 2
    supply = cumulative_trapezoid(u * y + y * y, t, initial=0)
    residual = cumulative_trapezoid(x1 * x1 * y * y, t, initial=0)
    if np.max(np.abs(supply - delta_v - residual)) > 1e-4:
        raise ArithmeticError("Forced Van der Pol energy balance failed")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    axes[0].plot(t, u, label=r"input $u(t)$")
    axes[0].plot(t, y, label=r"output $y(t)=x_2(t)$")
    axes[0].set(xlabel="Time (s)", title="Forced Van der Pol signals")
    axes[1].plot(t, delta_v, label=r"$V(x(t))-V(x(0))$")
    axes[1].plot(t, supply, label=r"$\int_0^t (uy+y^2)\,d\tau$")
    axes[1].set(xlabel="Time (s)", title=r"Storage and supply: $\epsilon=0,\ \rho=-2$")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "nonlinear_time.png", dpi=160)
    plt.close(fig)


def plot_hjb_results():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    t = np.linspace(0, 12, 1201)
    for gamma in (1.0, 3.0):
        _, _, p, _, acl, m = discounted_lqr(gamma)
        state = np.array([expm(acl * time) @ np.ones(2) for time in t])
        value = np.einsum("ti,ij,tj->t", state, p, state)
        axes[0].semilogy(t, value, label=rf"$\gamma={gamma:g}$")
        derivative = -np.einsum("ti,ij,tj->t", state, m, state)
        if gamma == 1 and np.max(derivative) > 1e-9:
            raise ArithmeticError("Lyapunov derivative should be nonpositive")
    axes[0].set(xlabel="Time (s)", ylabel=r"$V_\gamma(x(t))$",
                title="Discounted HJB: stable versus unstable feedback")
    axes[0].legend()
    times, matrices, _, _ = trajectory_riccati(0.8)
    axes[1].plot(times, matrices[:, 0, 0], label=r"$\Pi_{11}$")
    axes[1].plot(times, matrices[:, 0, 1], label=r"$\Pi_{12}$")
    axes[1].plot(times, matrices[:, 1, 1], label=r"$\Pi_{22}$")
    axes[1].set(xlabel="Time (s)", ylabel=r"Riccati matrix $\Pi(t)$",
                title=r"Finite-horizon shortage: $\epsilon_s=0.1,\ \rho_s=0.8$")
    axes[1].legend()
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(OUT / "hjb_time.png", dpi=160)
    plt.close(fig)


def plot_nonlinear_hjb():
    t = np.linspace(0, 8, 8001)
    sol = solve_ivp(lambda time, state: [nonlinear_hjb(state[0], -2 * state[0])[0]],
                    (t[0], t[-1]), [1.5], t_eval=t, rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    x = sol.y[0]
    u = -2 * x
    _, value, cost, hamiltonian = nonlinear_hjb(x, u)
    integral = cumulative_trapezoid(cost, t, initial=0)
    if np.max(np.abs(hamiltonian)) > 1e-10 or np.max(np.abs(value + integral - value[0])) > 1e-4:
        raise ArithmeticError("Nonlinear HJB time-domain identity failed")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    axes[0].plot(t, x, label=r"state $x(t)$")
    axes[0].plot(t, u, label=r"optimal control $u(t)$")
    axes[0].set(xlabel="Time (s)", title="Nonlinear HJB feedback")
    axes[1].plot(t, value, label=r"$V(x(t))$")
    axes[1].plot(t, integral, label="Accumulated cost")
    axes[1].axhline(value[0], color="0.5", ls="--", label=r"$V(x(0))$")
    axes[1].set(xlabel="Time (s)", title="Value decreases as cost accumulates")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.savefig(OUT / "nonlinear_hjb_time.png", dpi=160)
    plt.close(fig)


def plot_incremental_gradient():
    initial = np.array([0.8, 0.0, 0.0, 0.0])
    final, history, reason = gradient_descent(initial)
    if history[-1] >= history[0]:
        raise ArithmeticError("Incremental gradient search did not improve the trial")
    sol, ratio = pair_solution(final)
    if abs(ratio - history[-1]) > 1e-8:
        raise ArithmeticError("Final incremental trial does not match the search history")
    t = np.linspace(0, HORIZON, 1001)
    x0, x1 = sol.sol(t)[:2]
    du = np.array([final @ basis(time, final.size) for time in t])
    u0 = nominal_input(t)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    axes[0].plot(np.arange(len(history)), 2 * history, color="#0072B2")
    axes[0].set(xlabel="Gradient step", ylabel=r"Trial bound on $\rho$",
                title="Matched-start incremental input search")
    axes[0].text(0.03, 0.05, f"Stop: {reason}", transform=axes[0].transAxes)
    axes[1].plot(t, u0, label=r"nominal input $u^a$")
    axes[1].plot(t, u0 + du, label=r"perturbed input $u^b$")
    axes[1].plot(t, x0, "--", label=r"nominal output $y^a$")
    axes[1].plot(t, x1, "--", label=r"perturbed output $y^b$")
    axes[1].set(xlabel="Time (s)", title="Final nonlinear trajectory pair")
    axes[1].legend(fontsize=9)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(OUT / "incremental_gradient.png", dpi=160)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    check_formula()
    plot_linear()
    plot_vanderpol()
    plot_pinn()
    plot_sampled_front()
    plot_time_results()
    plot_nonlinear_time()
    plot_hjb_results()
    plot_nonlinear_hjb()
    plot_incremental_gradient()
    print(f"Saved plots in {OUT}")


if __name__ == "__main__":
    main()
