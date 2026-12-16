"""Simple nonlinear passivity-index examples (Python standard library).

System: x1_dot=x2, x2_dot=-x1+mu*(1-x1*x1)*x2+u, y=x2.
Supply: u*y-epsilon*u*u/2-rho*y*y/2, with mu=1 and epsilon=0.
This is a transparent numerical/analytic illustration, not a proof.
"""

import math


MU = 1.0
EPSILON = 0.0
RHOS = (-2.5, -2.0, 0.0)


class VanDerPol:
    """Model and candidate-storage methods for the simple nonlinear example."""

    def __init__(self, mu=MU, epsilon=EPSILON):
        self.mu = mu
        self.epsilon = epsilon

    def dynamics(self, state, u):
        x1, x2 = state
        return (x2, -x1 + self.mu * (1.0 - x1 * x1) * x2 + u)

    def rk4(self, state, u, dt, t=None):
        if callable(u):
            u_func = u
            if t is None:
                raise ValueError("Time t is required when u is callable")
            u1 = u_func(t)
            u2 = u_func(t + 0.5 * dt)
            u3 = u_func(t + 0.5 * dt)
            u4 = u_func(t + dt)
        else:
            u1 = u2 = u3 = u4 = u

        k1 = self.dynamics(state, u1)
        k2 = self.dynamics((state[0] + 0.5 * dt * k1[0],
                            state[1] + 0.5 * dt * k1[1]), u2)
        k3 = self.dynamics((state[0] + 0.5 * dt * k2[0],
                            state[1] + 0.5 * dt * k2[1]), u3)
        k4 = self.dynamics((state[0] + dt * k3[0],
                            state[1] + dt * k3[1]), u4)
        return (state[0] + dt * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0,
                state[1] + dt * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0)

    def storage(self, state):
        return 0.5 * (state[0] * state[0] + state[1] * state[1])

    def supply(self, u, y, rho):
        return u * y - self.epsilon * u * u / 2.0 - rho * y * y / 2.0

    def storage_residual(self, state, u, rho):
        x1, y = state
        return -self.epsilon * u * u / 2.0 - (
            rho / 2.0 + self.mu * (1.0 - x1 * x1)
        ) * y * y

    def simulate(self, initial, rho, t_final=20.0, dt=0.002, input_mode="sin"):
        n = int(t_final / dt)
        state = initial
        supply_integral = 0.0
        residual_integral = 0.0
        v0 = self.storage(initial)

        for i in range(n):
            t = i * dt
            if input_mode == "zero":
                u_func = lambda time: 0.0
            else:
                u_func = lambda time: 0.2 * math.sin(time)
            u = u_func(t)
            y = state[1]
            s = self.supply(u, y, rho)
            r = self.storage_residual(state, u, rho)
            state = self.rk4(state, u_func, dt, t)
            next_t = (i + 1) * dt
            u_next = 0.0 if input_mode == "zero" else 0.2 * math.sin(next_t)
            y_next = state[1]
            s_next = self.supply(u_next, y_next, rho)
            r_next = self.storage_residual(state, u_next, rho)
            supply_integral += 0.5 * dt * (s + s_next)
            residual_integral += 0.5 * dt * (r + r_next)

        return supply_integral, self.storage(state) - v0, residual_integral, self.storage(state), state

    def paired_incremental(self, initial_a, initial_b, u_a, u_b, rho):
        dx1 = initial_a[0] - initial_b[0]
        dx2 = initial_a[1] - initial_b[1]
        du = u_a - u_b
        dy = dx2
        fa = self.dynamics(initial_a, u_a)
        fb = self.dynamics(initial_b, u_b)
        ddx1 = fa[0] - fb[0]
        ddx2 = fa[1] - fb[1]
        wdot = dx1 * ddx1 + dx2 * ddx2
        sinc = du * dy - self.epsilon * du * du / 2.0 - rho * dy * dy / 2.0
        return sinc, wdot, sinc - wdot

    def linearization(self):
        re = self.mu / 2.0
        im = math.sqrt(max(0.0, 1.0 - re * re))
        return re, im

    def differential_mixed_term(self, x, delta, rho):
        x1, x2 = x
        dx1, dx2 = delta
        jacobian = (
            (0.0, 1.0),
            (-1.0 - 2.0 * self.mu * x1 * x2,
             self.mu * (1.0 - x1 * x1)),
        )
        ddx1 = jacobian[0][0] * dx1 + jacobian[0][1] * dx2
        ddx2 = jacobian[1][0] * dx1 + jacobian[1][1] * dx2
        wdot = dx1 * ddx1 + dx2 * ddx2
        dy = dx2
        sinc = -rho * dy * dy / 2.0
        return sinc, wdot, sinc - wdot


def main():
    model = VanDerPol(MU, EPSILON)
    print("Van der Pol passivity example")
    print("mu=%.8g  epsilon=%.8g  y=x2  V=0.5*(x1^2+x2^2)" % (MU, EPSILON))
    print()

    print("Analytic storage residual:")
    print("  w(x,u,rho) = s-dotV = -epsilon*u^2/2 - [rho/2 + mu*(1-x1^2)]*y^2")
    print("  PASS means w>=0; FAIL means w<0.")
    print("  with epsilon=0, mu=1: w=(x1^2-rho/2-1)*y^2")
    for rho in RHOS:
        c = -rho / 2.0 - 1.0
        if c > 1e-14:
            formula = "(x1^2+%.8g)*y^2" % c
        elif c < -1e-14:
            formula = "(x1^2-%.8g)*y^2" % (-c)
        else:
            formula = "x1^2*y^2"
        print("  rho=%-4.1f: w=%s" % (rho, formula))
    print()

    print("Pointwise residual samples (u=0, y=1, x1=0):")
    for rho in RHOS:
        w = model.storage_residual((0.0, 1.0), 0.0, rho)
        result = "PASS residual>=0" if w >= -1e-14 else "FAIL residual<0"
        print("  rho=%-4.1f: w=%.8g  %s" % (rho, w, result))
    print()

    print("Finite-horizon ordinary trajectory integral")
    print("  RK4; sinusoidal u=0.2*sin(t), evaluated at step start/midpoints/end; x(0)=(0.2,0.1); dt=0.002; T=20")
    for rho in RHOS:
        integral_s, delta_v, integral_w, v_final, final_state = model.simulate(
            (0.2, 0.1), rho)
        identity_error = integral_w - (integral_s - delta_v)
        print("  rho=%-4.1f  int(s)=% .10g  V(T)-V0=% .10g  "
              "int(w)=% .10g  |identity error|=%.3g" %
              (rho, integral_s, delta_v, integral_w, abs(identity_error)))
        print("             V0=%.10g  VT=%.10g  x(T)=(%.8g,%.8g)" %
              (model.storage((0.2, 0.1)), v_final, final_state[0], final_state[1]))
    print("  Identity: int(w)=int(s)-[V(T)-V(0)].")
    print()

    print("Paired/incremental mixed-term sample")
    a = (2.0, 1.0)
    b = (1.0, 2.0)
    ua = 0.0
    ub = 0.0
    print("  initial pair a=(2,1), b=(1,2); u_a=u_b=0")
    print("  dx=(1,-1), du=0, dy=-1")
    sinc, wdot, residual = model.paired_incremental(a, b, ua, ub, -2.0)
    print("  rho=-2.0  incremental supply=%.8g  paired Wdot=%.8g  "
          "mixed residual=%.8g %s" %
          (sinc, wdot, residual,
           "PASS residual>=0" if residual >= -1e-14 else "FAIL residual<0"))
    print("  This paired result tests one choice W=1/2*||dx||^2;")
    print("  it is not a claim about all paired states or all storage functions.")
    print()

    print("Differential mixed-term sample")
    sinc, wdot, residual = model.differential_mixed_term((1.0, 1.0),
                                                          (1.0, -1.0),
                                                          -2.0)
    print("  x=(1,1), delta=(1,-1), rho=-2")
    print("  differential supply=%.8g  differential Wdot=%.8g  "
          "mixed residual=%.8g %s" %
          (sinc, wdot, residual,
           "PASS residual>=0" if residual >= -1e-14 else "FAIL residual<0"))
    print()

    re, im = model.linearization()
    print("Local linearization at origin:")
    print("  x_dot=A*x+B*u, A=[[0,1],[-1,1]], B=[0,1]^T, C=[0,1]")
    print("  eigenvalues = %.8g +/- %.8gi" % (re, im))
    print("  G(s)=C(sI-A)^(-1)B=s/(s^2-s+1)")
    print("  The linearization is unstable; this time-domain sign/residual")
    print("  example does not prove neighborhood safety or passivity.")


if __name__ == "__main__":
    main()
