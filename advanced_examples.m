% Small SOS, PINN and Zubov illustrations; not general-purpose solvers.
fprintf('Explicit SOS certificate, mu=1, epsilon=0:\n');
x1 = 0.5; y = 2;
for rho = [-2.5 -2 0]
    residual = (x1^2 - 1 - rho/2)*y^2;
    fprintf('  rho=%4.1f: residual at (0.5,2) = %.6f\n',rho,residual);
end
fprintf('  Globally at rho=-2, residual=(x1*y)^2 >= 0.\n');

% One linear neuron on quadratic features, trained on two residual samples.
theta = 0; learningRate = 0.2;
for k = 1:100
    gradient = 0;
    for u = [-2 0]
        residual = (1-theta)*(u+1);
        if residual < 0
            gradient = gradient-residual*(u+1);
        end
    end
    theta = max(0,theta-learningRate*gradient);
end
fprintf('\nOne-neuron PINN-style candidate V=theta*(x1^2+x2^2)/2:\n');
fprintf('  two-sample hinge-loss training gives theta=%.9f\n',theta);
fprintf('  Exact theta=1 gives residual=(x1*y)^2 for all states and inputs.\n');
fprintf('  This identity, not finite-sample training, proves the certificate.\n');

xa = [2;1]; xb = [1;2]; delta = xa-xb;
wdot = delta'*(dynamics(xa,1)-dynamics(xb,1));
residual = delta(2)^2-wdot;
fprintf('\nPaired candidate at xa=(2,1), xb=(1,2), rho=-2:\n');
fprintf('  Wdot=%.1f, supply-Wdot=%.1f, hinge loss=%.1f\n', ...
    wdot,residual,max(0,-residual)^2);
fprintf('  This rejects this candidate at this sample, not all learned W.\n');

P = [1.5 0.5; 0.5 1]; x = [0.25;0.25];
S = x'*P*x/2; q = -x'*P*dynamics(x,-1); Z = 1-exp(-S);
fprintf('\nLocal Zubov identity, mu=-1, u=0, x=(0.25,0.25):\n');
fprintf('  S=%.6f, q=-Sdot=%.6f, Z=%.6f\n',S,q,Z);
fprintf('  Zdot=%.6f, -(1-Z)q=%.6f\n',-exp(-S)*q,-(1-Z)*q);
fprintf('  This local analytic example is not a full basin PDE solver.\n');

xa = [0.1;0.1]; xb = [-0.1;0.05]; delta = xa-xb;
W = delta'*P*delta/2;
q = -delta'*P*(dynamics(xa,-1)-dynamics(xb,-1));
fprintf('\nPaired local Zubov identity, common input u=0:\n');
fprintf('  W=%.6f, q=-Wdot=%.6f, Z=1-exp(-W)=%.6f\n',W,q,1-exp(-W));
fprintf('  Zdot=-(1-Z)q=%.6f; this is not an incremental passivity result.\n', ...
    -exp(-W)*q);

function f = dynamics(x,mu)
f = [x(2); -x(1)+mu*(1-x(1)^2)*x(2)];
end
