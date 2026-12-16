"""Small SOS, PINN and Zubov illustrations; not general-purpose solvers.

Run with the ccrl environment: python advanced_examples.py
"""

import math


def dynamics(x, mu):
    return (x[1], -x[0] + mu * (1 - x[0] ** 2) * x[1])


def quadratic(x):
    p = ((1.5, 0.5), (0.5, 1.0))
    px = (p[0][0] * x[0] + p[0][1] * x[1],
          p[1][0] * x[0] + p[1][1] * x[1])
    return (sum(x[i] * px[i] for i in range(2)) / 2, px)


def main():
    print("Explicit SOS certificate, mu=1, epsilon=0:")
    x1, y = 0.5, 2.0
    for rho in (-2.5, -2.0, 0.0):
        residual = (x1 * x1 - 1 - rho / 2) * y * y
        print("  rho={:4.1f}: residual at (0.5,2) = {:.6f}".format(rho, residual))
    print("  Globally at rho=-2, residual=(x1*y)^2 >= 0.")

    # One linear neuron on quadratic features, trained on two residual samples.
    theta, learning_rate = 0.0, 0.2
    for _ in range(100):
        gradient = 0.0
        for u in (-2.0, 0.0):
            residual = (1 - theta) * (u + 1)
            if residual < 0:
                gradient += -residual * (u + 1)
        theta = max(0.0, theta - learning_rate * gradient)
    print("\nOne-neuron PINN-style candidate V=theta*(x1^2+x2^2)/2:")
    print("  two-sample hinge-loss training gives theta={:.9f}".format(theta))
    print("  Exact theta=1 gives residual=(x1*y)^2 for all states and inputs.")
    print("  This identity, not finite-sample training, proves the certificate.")

    # The same quadratic parameterization on pairs fails at the displayed point.
    xa, xb = (2.0, 1.0), (1.0, 2.0)
    delta = (xa[0] - xb[0], xa[1] - xb[1])
    fa, fb = dynamics(xa, 1), dynamics(xb, 1)
    wdot = sum(delta[i] * (fa[i] - fb[i]) for i in range(2))
    residual = delta[1] ** 2 - wdot  # rho=-2, delta u=0
    print("\nPaired candidate at xa=(2,1), xb=(1,2), rho=-2:")
    print("  Wdot={:.1f}, supply-Wdot={:.1f}, hinge loss={:.1f}".format(
        wdot, residual, max(0, -residual) ** 2))
    print("  This rejects this candidate at this sample, not all learned W.")

    # Transform an analytically verified local Lyapunov function into Z.
    x = (0.25, 0.25)
    s, px = quadratic(x)
    f = dynamics(x, -1)
    q = -sum(px[i] * f[i] for i in range(2))
    z = 1 - math.exp(-s)
    zdot = -math.exp(-s) * q
    print("\nLocal Zubov identity, mu=-1, u=0, x=(0.25,0.25):")
    print("  S={:.6f}, q=-Sdot={:.6f}, Z={:.6f}".format(s, q, z))
    print("  Zdot={:.6f}, -(1-Z)q={:.6f}".format(zdot, -(1 - z) * q))
    print("  This local analytic example is not a full basin PDE solver.")

    xa, xb = (0.1, 0.1), (-0.1, 0.05)
    delta = (xa[0] - xb[0], xa[1] - xb[1])
    w, pd = quadratic(delta)
    fa, fb = dynamics(xa, -1), dynamics(xb, -1)
    qp = -sum(pd[i] * (fa[i] - fb[i]) for i in range(2))
    print("\nPaired local Zubov identity, common input u=0:")
    print("  W={:.6f}, q=-Wdot={:.6f}, Z=1-exp(-W)={:.6f}".format(
        w, qp, 1 - math.exp(-w)))
    print("  Zdot=-(1-Z)q={:.6f}; this is not an incremental passivity result.".format(
        -math.exp(-w) * qp))


if __name__ == "__main__":
    main()
