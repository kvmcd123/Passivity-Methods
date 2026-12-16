#!/usr/bin/env python3
"""Self-contained passivity examples for the two linear systems (61)/(62).

Run with: python linear_examples.py
Uses only the Python standard library. Numerical experiments are illustrations;
only the explicitly checked KYP matrix is a certificate for this model.
"""

import math
import random


A = ((0.0, 1.0), (-2.0, -3.0))
B = (0.0, 1.0)
C = (1.0, 0.0)
P_CERT = ((3.0, 1.0), (1.0, 1.0))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mat_vec(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(len(matrix))) for i in range(len(matrix[0])))


def mat_mul(left, right):
    right_t = transpose(right)
    return tuple(tuple(dot(row, col) for col in right_t) for row in left)


def add_matrix(left, right):
    return tuple(tuple(a + b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def scale_matrix(matrix, scalar):
    return tuple(tuple(scalar * value for value in row) for row in matrix)


def output(x, u, d):
    return dot(C, x) + d * u


def dynamics(x, u):
    return tuple(value + gain * u for value, gain in zip(mat_vec(A, x), B))


def rk4_step(x, u, dt):
    k1 = dynamics(x, u)
    k2 = dynamics(tuple(x[i] + 0.5 * dt * k1[i] for i in range(2)), u)
    k3 = dynamics(tuple(x[i] + 0.5 * dt * k2[i] for i in range(2)), u)
    k4 = dynamics(tuple(x[i] + dt * k3[i] for i in range(2)), u)
    return tuple(x[i] + dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0
                 for i in range(2))


def simulate(d, input_function, duration=5.0, dt=0.005, initial=(0.0, 0.0)):
    count = int(round(duration / dt))
    states = [tuple(initial)]
    inputs = []
    outputs = []
    x = tuple(initial)
    for k in range(count + 1):
        t = k * dt
        u = input_function(t)
        inputs.append(u)
        outputs.append(output(x, u, d))
        if k < count:
            x = rk4_step(x, u, dt)
            states.append(x)
    return dt, states, inputs, outputs


def storage(p, x):
    return 0.5 * dot(x, mat_vec(p, x))


def integrated_margin(d, rho, epsilon, dt, states, inputs, outputs):
    supply = 0.0
    for k in range(len(inputs) - 1):
        def rate(index):
            u, y = inputs[index], outputs[index]
            return u * y - 0.5 * epsilon * u * u - 0.5 * rho * y * y
        supply += 0.5 * dt * (rate(k) + rate(k + 1))
    return supply - (storage(P_CERT, states[-1]) - storage(P_CERT, states[0]))


def supply_matrix(d, rho, epsilon):
    # Quadratic-form matrix for u*y - epsilon*u^2/2 - rho*y^2/2.
    return (
        (-0.5 * rho * C[0] * C[0], -0.5 * rho * C[0] * C[1],
         0.5 * C[0] - 0.5 * rho * C[0] * d),
        (-0.5 * rho * C[1] * C[0], -0.5 * rho * C[1] * C[1],
         0.5 * C[1] - 0.5 * rho * C[1] * d),
        (0.5 * C[0] - 0.5 * rho * C[0] * d,
         0.5 * C[1] - 0.5 * rho * C[1] * d,
         d - 0.5 * rho * d * d - 0.5 * epsilon),
    )


def kyp_matrix(d, rho, epsilon, p):
    """Matrix of supply minus dV/dt; PSD certifies the dissipation inequality."""
    atp_pa = add_matrix(mat_mul(transpose(A), p), mat_mul(p, A))
    pb = mat_vec(p, B)
    q = supply_matrix(d, rho, epsilon)
    return tuple(
        tuple(q[i][j] - (0.5 * atp_pa[i][j] if i < 2 and j < 2 else 0.0)
              - (0.5 * pb[i] if i < 2 and j == 2 else 0.0)
              - (0.5 * pb[j] if j < 2 and i == 2 else 0.0)
              for j in range(3))
        for i in range(3)
    )


class LinearPassivityModel:
    """Small method-based wrapper for either direct-feedthrough case."""

    def __init__(self, d):
        self.d = float(d)

    def output(self, x, u):
        return output(x, u, self.d)

    def dynamics(self, x, u):
        return dynamics(x, u)

    def transfer(self, w):
        return transfer(w, self.d)

    def simulate(self, input_function, duration=5.0, dt=0.005, initial=(0.0, 0.0)):
        return simulate(self.d, input_function, duration, dt, initial)

    def kyp_matrix(self, rho, epsilon, p):
        return kyp_matrix(self.d, rho, epsilon, p)


def is_psd(matrix, tol=1e-9):
    """PSD test by all principal minors (sufficient and necessary for symmetry)."""
    n = len(matrix)
    for mask in range(1, 1 << n):
        indices = [i for i in range(n) if mask & (1 << i)]
        sub = [[matrix[i][j] for j in indices] for i in indices]
        if determinant(sub) < -tol:
            return False
    return True


def determinant(matrix):
    n = len(matrix)
    if n == 1:
        return matrix[0][0]
    if n == 2:
        return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    return sum((1.0 if j % 2 == 0 else -1.0) * matrix[0][j] *
               determinant([row[:j] + row[j + 1:] for row in matrix[1:]])
               for j in range(n))


def principal_minors(matrix):
    n = len(matrix)
    return tuple(
        determinant([[matrix[i][j] for j in range(n) if mask & (1 << j)]
                     for i in range(n) if mask & (1 << i)])
        for mask in range(1, 1 << n)
    )


def transfer(w, d):
    # G(jw) = D + 1 / ((jw)^2 + 3jw + 2).
    den_real = 2.0 - w * w
    den_imag = 3.0 * w
    den_abs2 = den_real * den_real + den_imag * den_imag
    return (d + den_real / den_abs2, -den_imag / den_abs2)


def rho_frequency_limit(w, d):
    gr, gi = transfer(w, d)
    mag2 = gr * gr + gi * gi
    return 2.0 * gr / mag2 if mag2 > 0.0 else float("inf")


def solve_linear(matrix, rhs):
    """Small dense Gaussian elimination with partial pivoting."""
    a = [list(row) + [value] for row, value in zip(matrix, rhs)]
    n = len(rhs)
    for col in range(n):
        pivot = max(range(col, n), key=lambda row: abs(a[row][col]))
        if abs(a[pivot][col]) < 1e-12:
            raise ValueError("singular least-squares normal matrix")
        a[col], a[pivot] = a[pivot], a[col]
        scale = a[col][col]
        a[col] = [value / scale for value in a[col]]
        for row in range(n):
            if row != col:
                factor = a[row][col]
                a[row] = [a[row][j] - factor * a[col][j] for j in range(n + 1)]
    return [a[i][n] for i in range(n)]


def least_squares(features, targets):
    width = len(features[0])
    normal = [[sum(row[i] * row[j] for row in features) for j in range(width)]
              for i in range(width)]
    rhs = [sum(row[i] * value for row, value in zip(features, targets))
           for i in range(width)]
    return solve_linear(normal, rhs)


def random_piecewise_signal(seed, interval=0.05, amplitude=1.0):
    generator = random.Random(seed)
    values = [generator.uniform(-amplitude, amplitude) for _ in range(2000)]
    def signal(t):
        index = min(int(t / interval), len(values) - 1)
        return values[index]
    return signal


def identify_model():
    dt = 0.002
    signal = random_piecewise_signal(731, interval=0.2, amplitude=1.2)
    _, states, inputs, outputs = simulate(0.5, signal, duration=8.0, dt=dt)
    # Finite differences estimate xdot, then regress xdot = A*x + B*u.
    features = []
    dx1, dx2 = [], []
    for k in range(1, len(states) - 1):
        x = states[k]
        features.append([x[0], x[1], inputs[k]])
        dx1.append((states[k + 1][0] - states[k - 1][0]) / (2.0 * dt))
        dx2.append((states[k + 1][1] - states[k - 1][1]) / (2.0 * dt))
    row1 = least_squares(features, dx1)
    row2 = least_squares(features, dx2)
    output_features = [[x[0], x[1], u] for x, u in zip(states, inputs)]
    fitted_output = least_squares(output_features, outputs)
    return row1, row2, fitted_output


def fit_storage_from_energy_samples():
    # Synthetic labeled-energy data demonstrate fitting; independent KYP
    # verification, not the fit itself, determines whether the result certifies.
    samples = [(math.sin(0.73 * k), math.cos(1.11 * k) + 0.2 * math.sin(0.19 * k))
               for k in range(1, 25)]
    features = [[0.5 * x[0] ** 2, x[0] * x[1], 0.5 * x[1] ** 2] for x in samples]
    energies = [storage(P_CERT, x) for x in samples]
    fitted = least_squares(features, energies)
    p = ((fitted[0], fitted[1]), (fitted[1], fitted[2]))
    return p


def main():
    model61 = LinearPassivityModel(0.5)
    model62 = LinearPassivityModel(0.0)
    print("Linear passivity route examples (standard library only)")
    print("A=[[0,1],[-2,-3]], B=[0,1]^T, C=[1,0], supply=uy-epsilon*u^2/2-rho*y^2/2")
    print("Two cases: (61) D=0.5; (62) D=0.  State integration: RK4.")
    print("D=0.5 model methods at x=(0,0), u=1: y={:.1f}, f(x,u)={}".format(
        model61.output((0.0, 0.0), 1.0), model61.dynamics((0.0, 0.0), 1.0)))
    print("\n1) Frequency test / rho limit with epsilon=0")
    samples = [(rho_frequency_limit(100.0 * k / 20000.0, 0.5), 100.0 * k / 20000.0)
               for k in range(20001)]
    best_rho, best_w = min(samples)
    print("D=0.5: sampled inf_w 2 Re(G)/|G|^2 = {:.6f} at w={:.4f};".format(best_rho, best_w))
    print("        rho <= 2 is the exact frequency-domain threshold (infimum at w=0).")
    print("D=0:   Re(G(j*2))={:.6f} < 0; no rho >= 0 makes the zero-epsilon supply passive.".format(
        transfer(2.0, 0.0)[0]))
    print("D=0 rho ceiling: omega=1 -> {:.1f}; omega=2 -> {:.1f}; tends to -infinity as omega grows.".format(
        rho_frequency_limit(1.0, 0.0), rho_frequency_limit(2.0, 0.0)))
    print("        Frequency analysis is exact for this LTI input/output model; the sweep is only a numerical illustration.")
    g61 = model61.transfer(1.0)
    g62 = model62.transfer(2.0)
    print("\nPeriodic steady-state cycle trials (analytic frequency response)")
    print("Matched beginning/end state over one period, so delta V=0; transient startup is excluded.")
    print("System (61), omega=1: G={:.1f}{:+.1f}j; cycle supply requires rho <= {:.6f} (=8/3).".format(
        g61[0], g61[1], rho_frequency_limit(1.0, model61.d)))
    print("System (62), omega=2: G={:.2f}{:+.2f}j; cycle supply requires rho <= {:.1f}.".format(
        g62[0], g62[1], rho_frequency_limit(2.0, model62.d)))
    print("These sinusoidal cycle-integral bounds are exact for the periodic steady state.")

    print("\n2) KYP / storage certificate")
    print("P=[[3,1],[1,1]] is positive definite:", is_psd(P_CERT))
    kyp_certificate = model61.kyp_matrix(2.0, 0.0, P_CERT)
    print("D=0.5, epsilon=0, rho=2 KYP residual matrix:",
          tuple(tuple(round(value, 6) for value in row) for row in kyp_certificate))
    print("Principal minors:", tuple(round(value, 9) for value in principal_minors(kyp_certificate)))
    print("KYP residual PSD:", is_psd(kyp_certificate))
    print("Thus V=x'Px/2 certifies rho=2, and all rho in [0,2] by weakening the supply.")
    print("D=0, epsilon=0, rho=0 KYP test with this P:",
          is_psd(model62.kyp_matrix(0.0, 0.0, P_CERT)))

    print("\n3) Simulated I/O and difference-system tests (empirical, not proofs)")
    signals = [
        ("sine mixture", lambda t: 0.8 * math.sin(1.3 * t) + 0.35 * math.sin(4.1 * t)),
        ("piecewise random", random_piecewise_signal(42, interval=0.05)),
    ]
    for name, signal in signals:
        dt, states, inputs, outputs = model61.simulate(signal)
        margin = integrated_margin(0.5, 1.5, 0.0, dt, states, inputs, outputs)
        print("D=0.5 {:>16s}: candidate-storage residual = {:+.6e}".format(name, margin))

    # Difference dynamics are the same LTI system driven by delta-u.
    dt, dx, du, dy = simulate(
        0.5, lambda t: 0.4 * math.sin(2.0 * t) + 0.2 * math.cos(5.0 * t),
        initial=(0.3, -0.1))
    difference_margin = integrated_margin(0.5, 1.5, 0.0, dt, dx, du, dy)
    print("Difference test with candidate P: supply(delta u,delta y) - delta V = {:+.6e}".format(
        difference_margin))
    _, states0, inputs0, outputs0 = simulate(
        0.0, random_piecewise_signal(91, interval=0.01), duration=5.0, dt=0.002)
    margin0 = integrated_margin(0.0, 0.0, 0.0, 0.002, states0, inputs0, outputs0)
    print("D=0 random I/O test at rho=0 with candidate P: residual = {:+.6e} (finite test only)".format(
        margin0))
    print("A negative residual rejects only this storage candidate on that test, not passivity itself.")

    print("\n4) Random search over inputs (counts are empirical)")
    for d, rho, label in ((0.5, 1.5, "D=0.5, rho=1.5"), (0.0, 0.0, "D=0, rho=0")):
        violations = 0
        trials = 40
        for seed in range(trials):
            dt, states, inputs, outputs = simulate(
                d, random_piecewise_signal(seed + 100, interval=0.02),
                duration=3.0, dt=0.005)
            if integrated_margin(d, rho, 0.0, dt, states, inputs, outputs) < -1e-7:
                violations += 1
        print("{}: candidate P had negative sampled residual on {} / {} inputs".format(
            label, violations, trials))
    print("A negative candidate-storage residual rejects that P, not passivity; random trials are not proofs.")

    print("\n5) Frequency-bound optimization and storage fitting")
    # Grid search is deliberately transparent and standard-library-only.
    step_count = 50000
    values = [(rho_frequency_limit(100.0 * k / step_count, 0.5), 100.0 * k / step_count)
              for k in range(step_count + 1)]
    optimum, frequency = min(values)
    print("Grid minimization for D=0.5: rho ceiling about {:.6f} near w={:.5f}; exact boundary is 2.".format(
        optimum, frequency))
    fitted_p = fit_storage_from_energy_samples()
    fitted_kyp = kyp_matrix(0.5, 1.5, 0.0, fitted_p)
    print("P fitted from synthetic quadratic-energy samples: {}".format(
        tuple(tuple(round(value, 6) for value in row) for row in fitted_p)))
    print("Fitted P positive definite:", is_psd(fitted_p),
          "; KYP check at rho=1.5:", is_psd(fitted_kyp))
    print("The energy labels here are synthetic; a fit alone is not a certificate.")

    print("\n6) System identification and local Jacobians")
    row1, row2, fitted_output = identify_model()
    print("Identified dx1/dt coefficients [x1,x2,u]:", [round(v, 5) for v in row1])
    print("Identified dx2/dt coefficients [x1,x2,u]:", [round(v, 5) for v in row2])
    print("Identified y coefficients [x1,x2,u]:   ", [round(v, 5) for v in fitted_output])
    point, u0, h = (0.2, -0.4), 0.3, 1e-6
    jacobian = []
    for j in range(2):
        plus, minus = list(point), list(point)
        plus[j] += h
        minus[j] -= h
        fp, fm = dynamics(tuple(plus), u0), dynamics(tuple(minus), u0)
        jacobian.append(tuple((fp[i] - fm[i]) / (2.0 * h) for i in range(2)))
    jacobian = transpose(jacobian)
    output_gradient = tuple(
        (output(tuple(point[i] + (h if i == j else 0.0) for i in range(2)), u0, 0.5)
         - output(tuple(point[i] - (h if i == j else 0.0) for i in range(2)), u0, 0.5)) / (2.0 * h)
        for j in range(2))
    print("Finite-difference local df/dx:", tuple(tuple(round(v, 6) for v in row) for row in jacobian),
          "(equals A for this linear model)")
    print("Finite-difference local dh/dx:", tuple(round(v, 6) for v in output_gradient),
          "(equals C)")
    print("\nScope: simulations, random search, identification, and fitting are demonstrations.")
    print("The stated KYP matrix and exact frequency calculation are model-wide certificates/results.")


if __name__ == "__main__":
    main()
