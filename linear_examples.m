% Self-contained passivity examples for the two linear systems (61)/(62).
% Run this script in MATLAB; it uses only basic built-in matrix operations.
% Numerical experiments illustrate behavior; only a checked KYP matrix is a
% certificate for the specified model.

clear; clc;
A = [0 1; -2 -3];
B = [0; 1];
C = [1 0];
Pcert = [3 1; 1 1];
model61 = makeModel(A, B, C, 0.5);
model62 = makeModel(A, B, C, 0);

fprintf('Linear passivity route examples (no toolboxes required)\n');
fprintf('A=[0,1;-2,-3], B=[0;1], C=[1,0]\n');
fprintf('Supply: u*y - epsilon*u^2/2 - rho*y^2/2; RK4 integration.\n');
fprintf('D=0.5 model methods at x=[0;0], u=1: y=%.1f, f(x,u)=[%.1f;%.1f]\n', ...
    model61.output([0; 0], 1), model61.dynamics([0; 0], 1));

fprintf('\n1) Frequency test / rho limit with epsilon=0\n');
wgrid = linspace(0, 100, 20001);
rhoGrid = zeros(size(wgrid));
for k = 1:numel(wgrid)
    rhoGrid(k) = frequencyRho(wgrid(k), 0.5);
end
[rhoSample, index] = min(rhoGrid);
fprintf('D=0.5: sampled inf_w 2*Re(G)/|G|^2 = %.6f at w=%.4f\n', ...
    rhoSample, wgrid(index));
fprintf('        rho <= 2 is the exact frequency-domain threshold (infimum at w=0).\n');
fprintf('D=0:   Re(G(j*2))=%.6f < 0; no rho >= 0 makes the zero-epsilon supply passive.\n', ...
    real(transferValue(2, 0)));
fprintf('D=0 rho ceiling: omega=1 -> %.1f; omega=2 -> %.1f; tends to -infinity as omega grows.\n', ...
    frequencyRho(1, 0), frequencyRho(2, 0));
fprintf('        Frequency analysis is exact for this LTI input/output model; the sweep is illustrative.\n');
g61 = model61.transfer(1);
g62 = model62.transfer(2);
fprintf('\nPeriodic steady-state cycle trials (analytic frequency response)\n');
fprintf('Matched beginning/end state over one period, so delta V=0; transient startup is excluded.\n');
fprintf('System (61), omega=1: G=%.1f%+.1fj; cycle supply requires rho <= %.6f (=8/3).\n', ...
    real(g61), imag(g61), frequencyRho(1, 0.5));
fprintf('System (62), omega=2: G=%.2f%+.2fj; cycle supply requires rho <= %.1f.\n', ...
    real(g62), imag(g62), frequencyRho(2, 0));
fprintf('These sinusoidal cycle-integral bounds are exact for the periodic steady state.\n');

fprintf('\n2) KYP / storage certificate\n');
fprintf('P=[[3,1],[1,1]] positive definite: %d\n', isPSD(Pcert));
Kcert = model61.kyp(2, 0, Pcert);
fprintf('D=0.5, epsilon=0, rho=2 KYP residual matrix:\n');
disp(Kcert);
fprintf('KYP residual minimum eigenvalue: %.3e; PSD: %d\n', ...
    min(eig(Kcert)), isPSD(Kcert));
fprintf('Thus V=x''Px/2 certifies rho=2, and all rho in [0,2] by weakening the supply.\n');
fprintf('D=0, epsilon=0, rho=0 KYP test with this P: %d\n', ...
    isPSD(model62.kyp(0, 0, Pcert)));

fprintf('\n3) Simulated I/O and difference-system tests (empirical, not proofs)\n');
signals = {@(t) 0.8*sin(1.3*t) + 0.35*sin(4.1*t), ...
    randomSignal(42, 0.05, 1.0)};
signalNames = {'sine mixture', 'piecewise random'};
for k = 1:numel(signals)
    [dt, X, U, Y] = model61.simulate(signals{k}, 5.0, 0.005, [0; 0]);
    margin = integratedMargin(Pcert, dt, X, U, Y, 1.5, 0);
    fprintf('D=0.5 %16s: candidate-storage residual = %+.6e\n', ...
        signalNames{k}, margin);
end

% Difference trajectories satisfy the same LTI model driven by delta-u.
signal = @(t) 0.4*sin(2*t) + 0.2*cos(5*t);
[dt, dX, dU, dY] = model61.simulate(signal, 5.0, 0.005, [0.3; -0.1]);
differenceMargin = integratedMargin(Pcert, dt, dX, dU, dY, 1.5, 0);
fprintf('Difference test with candidate P: supply(delta u,delta y) - delta V = %+.6e\n', ...
    differenceMargin);
[dt0, X0, U0, Y0] = simulate(A, B, C, 0, randomSignal(91, 0.01, 1.0), ...
    5.0, 0.002, [0; 0]);
margin0 = integratedMargin(Pcert, dt0, X0, U0, Y0, 0, 0);
fprintf('D=0 random I/O test at rho=0 with candidate P: residual = %+.6e (finite test only)\n', ...
    margin0);
fprintf('A negative residual rejects only this storage candidate on that test, not passivity itself.\n');

fprintf('\n4) Random search over inputs (counts are empirical)\n');
cases = [0.5 1.5; 0 0];
caseNames = {'D=0.5, rho=1.5', 'D=0, rho=0'};
for caseIndex = 1:size(cases, 1)
    d = cases(caseIndex, 1);
    rho = cases(caseIndex, 2);
    violations = 0;
    trials = 40;
    for seed = 1:trials
        [dt, X, U, Y] = simulate(A, B, C, d, ...
            randomSignal(seed + 100, 0.02, 1.0), 3.0, 0.005, [0; 0]);
        if integratedMargin(Pcert, dt, X, U, Y, rho, 0) < -1e-7
            violations = violations + 1;
        end
    end
    fprintf('%s: candidate P had negative sampled residual on %d / %d inputs\n', ...
        caseNames{caseIndex}, violations, trials);
end
fprintf('A negative candidate-storage residual rejects that P, not passivity; random trials are not proofs.\n');

fprintf('\n5) Frequency-bound optimization and storage fitting\n');
wgrid = linspace(0, 100, 50001);
rhoGrid = zeros(size(wgrid));
for k = 1:numel(wgrid)
    rhoGrid(k) = frequencyRho(wgrid(k), 0.5);
end
[rhoOpt, index] = min(rhoGrid);
fprintf('Grid minimization for D=0.5: rho ceiling about %.6f near w=%.5f; exact boundary is 2.\n', ...
    rhoOpt, wgrid(index));
sampleIndex = (1:24)';
statesForFit = [sin(0.73*sampleIndex), cos(1.11*sampleIndex) + ...
    0.2*sin(0.19*sampleIndex)];
energyLabels = zeros(size(sampleIndex));
for k = 1:numel(sampleIndex)
    x = statesForFit(k, :)';
    energyLabels(k) = 0.5*x'*Pcert*x;
end
features = [0.5*statesForFit(:,1).^2, ...
    statesForFit(:,1).*statesForFit(:,2), 0.5*statesForFit(:,2).^2];
pfit = features \ energyLabels;
Pfit = [pfit(1) pfit(2); pfit(2) pfit(3)];
fprintf('P fitted from synthetic quadratic-energy samples: [[%.6f, %.6f]; [%.6f, %.6f]]\n', ...
    Pfit(1,1), Pfit(1,2), Pfit(2,1), Pfit(2,2));
fprintf('Fitted P positive definite: %d; KYP check at rho=1.5: %d\n', ...
    isPSD(Pfit), isPSD(kypMatrix(A, B, C, 0.5, 1.5, 0, Pfit)));
fprintf('The energy labels here are synthetic; a fit alone is not a certificate.\n');

fprintf('\n6) System identification and local Jacobians\n');
dt = 0.002;
[~, X, U, Y] = simulate(A, B, C, 0.5, randomSignal(731, 0.2, 1.2), ...
    8.0, dt, [0; 0]);
features = [X(2:end-1, :) U(2:end-1)'];
xdot = (X(3:end, :) - X(1:end-2, :))/(2*dt);
identifiedAandB = features \ xdot;
outputFeatures = [X U'];
identifiedCAndD = outputFeatures \ Y';
fprintf('Identified dx1/dt coefficients [x1,x2,u]: [%+.5f %+.5f %+.5f]\n', ...
    identifiedAandB(:,1));
fprintf('Identified dx2/dt coefficients [x1,x2,u]: [%+.5f %+.5f %+.5f]\n', ...
    identifiedAandB(:,2));
fprintf('Identified y coefficients [x1,x2,u]:     [%+.5f %+.5f %+.5f]\n', ...
    identifiedCAndD);
x0 = [0.2; -0.4];
u0 = 0.3;
h = 1e-6;
jacobian = zeros(2, 2);
for j = 1:2
    perturb = zeros(2,1);
    perturb(j) = h;
    fp = A*(x0 + perturb) + B*u0;
    fm = A*(x0 - perturb) + B*u0;
    jacobian(:,j) = (fp - fm)/(2*h);
end
outputGradient = zeros(1,2);
for j = 1:2
    perturb = zeros(2,1);
    perturb(j) = h;
    yp = C*(x0 + perturb) + 0.5*u0;
    ym = C*(x0 - perturb) + 0.5*u0;
    outputGradient(j) = (yp - ym)/(2*h);
end
fprintf('Finite-difference local df/dx: [[%.6f, %.6f]; [%.6f, %.6f]] (equals A)\n', ...
    jacobian(1,1), jacobian(1,2), jacobian(2,1), jacobian(2,2));
fprintf('Finite-difference local dh/dx: [%.6f, %.6f] (equals C)\n', outputGradient);
fprintf('\nScope: simulations, random search, identification, and fitting are demonstrations.\n');
fprintf('The stated KYP matrix and exact frequency calculation are model-wide results.\n');

function value = transferValue(w, d)
denominator = (2 - w^2) + 1i*3*w;
value = d + 1/denominator;
end

function model = makeModel(A, B, C, d)
% Struct with model-bound methods keeps this single-file example runnable.
model.D = d;
model.output = @(x,u) C*x + d*u;
model.dynamics = @(x,u) A*x + B*u;
model.transfer = @(w) transferValue(w, d);
model.simulate = @(inputFunction,duration,dt,x0) ...
    simulate(A, B, C, d, inputFunction, duration, dt, x0);
model.kyp = @(rho,epsilon,P) kypMatrix(A, B, C, d, rho, epsilon, P);
end

function value = frequencyRho(w, d)
g = transferValue(w, d);
value = 2*real(g)/(abs(g)^2);
end

function K = kypMatrix(A, B, C, d, rho, epsilon, P)
S = [-0.5*rho*(C'*C), 0.5*C' - 0.5*rho*d*C'; ...
    0.5*C - 0.5*rho*d*C, d - 0.5*rho*d^2 - 0.5*epsilon];
% For V=x'*P*x/2, dV/dt has blocks (A'*P+P*A)/2 and P*B/2.
derivativeMatrix = [0.5*(A'*P + P*A), 0.5*P*B; 0.5*B'*P, 0];
K = (S - derivativeMatrix + (S - derivativeMatrix)')/2;
end

function answer = isPSD(M)
answer = min(eig((M + M')/2)) >= -1e-9;
end

function [dt, X, U, Y] = simulate(A, B, C, d, inputFunction, duration, dt, x0)
count = round(duration/dt);
X = zeros(count + 1, 2);
U = zeros(1, count + 1);
Y = zeros(1, count + 1);
X(1,:) = x0(:)';
x = x0(:);
for k = 1:count + 1
    t = (k - 1)*dt;
    u = inputFunction(t);
    U(k) = u;
    Y(k) = C*x + d*u;
    if k <= count
        k1 = A*x + B*u;
        k2 = A*(x + 0.5*dt*k1) + B*u;
        k3 = A*(x + 0.5*dt*k2) + B*u;
        k4 = A*(x + dt*k3) + B*u;
        x = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
        X(k + 1,:) = x';
    end
end
end

function margin = integratedMargin(P, dt, X, U, Y, rho, epsilon)
rate = U.*Y - 0.5*epsilon*U.^2 - 0.5*rho*Y.^2;
supply = sum(0.5*dt*(rate(1:end-1) + rate(2:end)));
x0 = X(1,:)';
xf = X(end,:)';
deltaV = 0.5*xf'*P*xf - 0.5*x0'*P*x0;
margin = supply - deltaV;
end

function inputFunction = randomSignal(seed, interval, amplitude)
rng(seed, 'twister');
values = amplitude*(2*rand(1, 2000) - 1);
inputFunction = @(t) values(min(floor(t/interval) + 1, numel(values)));
end
