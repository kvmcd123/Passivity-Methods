% Simple nonlinear passivity-index examples (MATLAB, basic no toolbox).
%
% System: x1_dot=x2, x2_dot=-x1+mu*(1-x1*x1)*x2+u, y=x2.
% Supply: u*y-epsilon*u*u/2-rho*y*y/2, with mu=1 and epsilon=0.
% This is a transparent numerical/analytic illustration, not a proof.

mu = 1;
epsilon = 0;
rhos = [-2.5, -2, 0];

fprintf('Van der Pol passivity example\n');
fprintf('mu=%.8g  epsilon=%.8g  y=x2  V=0.5*(x1^2+x2^2)\n', mu, epsilon);
fprintf('\n');

fprintf('Analytic storage residual:\n');
fprintf('  w(x,u,rho) = s-u_dotV = -epsilon*u^2/2 - [rho/2 + mu*(1-x1^2)]*y^2\n');
fprintf('  PASS means w>=0; FAIL means w<0.\n');
fprintf('  with epsilon=0, mu=1: w=(x1^2-rho/2-1)*y^2\n');
for k = 1:numel(rhos)
    rho = rhos(k);
    c = -rho/2-1;
    if c > 1e-14
        fprintf('  rho=%-4.1f: w=(x1^2+%.8g)*y^2\n', rho, c);
    elseif c < -1e-14
        fprintf('  rho=%-4.1f: w=(x1^2-%.8g)*y^2\n', rho, -c);
    else
        fprintf('  rho=%-4.1f: w=x1^2*y^2\n', rho);
    end
end
fprintf('\n');

fprintf('Pointwise residual samples (u=0, y=1, x1=0):\n');
for k = 1:numel(rhos)
    rho = rhos(k);
    w = storageResidual([0,1], 0, rho, mu, epsilon);
    if w >= -1e-14
        result = 'PASS residual>=0';
    else
        result = 'FAIL residual<0';
    end
    fprintf('  rho=%-4.1f: w=%.8g  %s\n', rho, w, result);
end
fprintf('\n');

fprintf('Finite-horizon ordinary trajectory integral\n');
fprintf('  RK4; sinusoidal u=0.2*sin(t), evaluated at step start/midpoints/end; x(0)=(0.2,0.1); dt=0.002; T=20\n');
initial = [0.2,0.1];
v0 = 0.5*(initial(1)^2+initial(2)^2);
for k = 1:numel(rhos)
    rho = rhos(k);
    [integralS, deltaV, integralW, vFinal, finalState] = simulateTrajectory(initial, rho, mu, epsilon);
    identityError = abs(integralW-(integralS-deltaV));
    fprintf(['  rho=%-4.1f  int(s)= % .10g  V(T)-V0= % .10g  ' ...
             'int(w)= % .10g  |identity error|=%.3g\n'], ...
             rho, integralS, deltaV, integralW, identityError);
    fprintf('             V0=%.10g  VT=%.10g  x(T)=(%.8g,%.8g)\n', ...
            v0, vFinal, finalState(1), finalState(2));
end
fprintf('  Identity: int(w)=int(s)-[V(T)-V(0)].\n');
fprintf('\n');

fprintf('Paired/incremental mixed-term sample\n');
a = [2,1];
b = [1,2];
ua = 0;
ub = 0;
fprintf('  initial pair a=(2,1), b=(1,2); u_a=u_b=0\n');
fprintf('  dx=(1,-1), du=0, dy=-1\n');
rho = -2;
[sinc, wdot, residual] = pairedIncremental(a,b,ua,ub,rho,mu,epsilon);
if residual >= -1e-14
    result = 'PASS residual>=0';
else
    result = 'FAIL residual<0';
end
fprintf(['  rho=-2.0  incremental supply=%.8g  paired Wdot=%.8g  ' ...
         'mixed residual=%.8g %s\n'], sinc, wdot, residual, result);
fprintf('  This paired result tests one choice W=1/2*||dx||^2;\n');
fprintf('  it is not a claim about all paired states or all storage functions.\n');
fprintf('\n');

fprintf('Differential mixed-term sample\n');
[sinc, wdot, residual] = differentialMixedTerm([1,1],[1,-1],-2,mu);
if residual >= -1e-14
    result = 'PASS residual>=0';
else
    result = 'FAIL residual<0';
end
fprintf('  x=(1,1), delta=(1,-1), rho=-2\n');
fprintf(['  differential supply=%.8g  differential Wdot=%.8g  ' ...
         'mixed residual=%.8g %s\n'], sinc, wdot, residual, result);
fprintf('\n');

A = [0,1;-1,1];
B = [0;1];
C = [0,1];
ev = eig(A);
fprintf('Local linearization at origin:\n');
fprintf('  x_dot=A*x+B*u, A=[[0,1],[-1,1]], B=[0,1]^T, C=[0,1]\n');
fprintf('  eigenvalues = %.8g+%.8gi, %.8g+%.8gi\n', ...
        real(ev(1)),imag(ev(1)),real(ev(2)),imag(ev(2)));
fprintf('  G(s)=C(sI-A)^(-1)B=s/(s^2-s+1)\n');
fprintf('  The linearization is unstable; this time-domain sign/residual\n');
fprintf('  example does not prove neighborhood safety or passivity.\n');

function dx = dynamics(state,u,mu)
    x1 = state(1);
    x2 = state(2);
    dx = [x2, -x1+mu*(1-x1^2)*x2+u];
end

function nextState = rk4(state,u,dt,mu,t)
    if nargin < 5
        t = 0;
    end
    if isa(u,'function_handle')
        u1 = u(t);
        u2 = u(t+0.5*dt);
        u3 = u(t+0.5*dt);
        u4 = u(t+dt);
    else
        u1 = u;
        u2 = u;
        u3 = u;
        u4 = u;
    end
    k1 = dynamics(state,u1,mu);
    k2 = dynamics(state+0.5*dt*k1,u2,mu);
    k3 = dynamics(state+0.5*dt*k2,u3,mu);
    k4 = dynamics(state+dt*k3,u4,mu);
    nextState = state+dt*(k1+2*k2+2*k3+k4)/6;
end

function s = supply(u,y,rho,epsilon)
    s = u*y-epsilon*u*u/2-rho*y*y/2;
end

function v = storage(state)
    v = 0.5*(state(1)^2+state(2)^2);
end

function w = storageResidual(state,u,rho,mu,epsilon)
    x1 = state(1);
    y = state(2);
    w = -epsilon*u*u/2-(rho/2+mu*(1-x1^2))*y^2;
end

function [integralS,deltaV,integralW,vFinal,finalState] = simulateTrajectory(initial,rho,mu,epsilon)
    dt = 0.002;
    tFinal = 20;
    n = round(tFinal/dt);
    state = initial;
    v0 = storage(initial);
    integralS = 0;
    integralW = 0;
    for i = 0:n-1
        t = i*dt;
        uFunc = @(time) 0.2*sin(time);
        u = uFunc(t);
        y = state(2);
        s = supply(u,y,rho,epsilon);
        r = storageResidual(state,u,rho,mu,epsilon);
        stateNext = rk4(state,uFunc,dt,mu,t);
        tNext = (i+1)*dt;
        uNext = 0.2*sin(tNext);
        yNext = stateNext(2);
        sNext = supply(uNext,yNext,rho,epsilon);
        rNext = storageResidual(stateNext,uNext,rho,mu,epsilon);
        integralS = integralS+0.5*dt*(s+sNext);
        integralW = integralW+0.5*dt*(r+rNext);
        state = stateNext;
    end
    vFinal = storage(state);
    deltaV = vFinal-v0;
    finalState = state;
end

function [sinc,wdot,residual] = pairedIncremental(a,b,ua,ub,rho,mu,epsilon)
    dx = a-b;
    du = ua-ub;
    dy = dx(2);
    fa = dynamics(a,ua,mu);
    fb = dynamics(b,ub,mu);
    ddx = fa-fb;
    wdot = dx(1)*ddx(1)+dx(2)*ddx(2);
    sinc = du*dy-epsilon*du*du/2-rho*dy*dy/2;
    residual = sinc-wdot;
end

function [sinc,wdot,residual] = differentialMixedTerm(x,delta,rho,mu)
    x1 = x(1);
    dx1 = delta(1);
    dx2 = delta(2);
    J = [0,1;-1-2*mu*x1*x(2),mu*(1-x1^2)];
    ddx = J*delta';
    wdot = dx1*ddx(1)+dx2*ddx(2);
    dy = dx2;
    sinc = -rho*dy*dy/2;
    residual = sinc-wdot;
end
