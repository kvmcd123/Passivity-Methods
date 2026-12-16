"""Reproduce the linear frequency and Van der Pol storage figures.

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
from scipy.optimize import minimize_scalar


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


def main():
    OUT.mkdir(exist_ok=True)
    check_formula()
    plot_linear()
    plot_vanderpol()
    plot_pinn()
    print(f"Saved plots in {OUT}")


if __name__ == "__main__":
    main()
