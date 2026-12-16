% Reproduce linear frequency and Van der Pol storage plots without toolboxes.
% Run: run('C:\path\to\passivity_research\plot_examples.m')
% The figures are saved in plots next to this file (also used by Python).
%
% For G(s)=D+1/((s+1)(s+2)), z=omega^2, Q=z^2+5z+4,
% f(z)=2D-rho*D^2+(b-a*z)/Q, a=2-2*rho*D, b=2*a-rho.
% Its finite stationary points solve a*z^2-2*b*z-5*b-4*a=0.
% Evaluate all nonnegative real roots, z=0 and the z=infinity limit.

rootDir = fileparts(mfilename('fullpath'));
outDir = fullfile(rootDir, 'plots');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
blue = [0 0.447 0.698];
orange = [0.835 0.369 0];

% Check the exact formula independently by numerical minimization on z/(1+z).
for d = [0 0.5]
    for rho = [-8 -2 0 1 2 4 8]
        opts = optimset('TolX', 1e-12, 'Display', 'off');
        [~, value] = fminbnd(@(t) frequencyBound(t/(1-t), rho, d), 0, 1, opts);
        numerical = min([value, frequencyBound(0, rho, d), 2*d-rho*d^2]);
        assert(abs(numerical-exactFront(rho,d)) < 1e-7);
    end
end

fig = figure('Visible','off','Color','w','Position',[100 100 1350 550], ...
    'PaperPositionMode','auto');
subplot(1,2,1);
rhos = linspace(-8,8,801);
front61 = arrayfun(@(r) exactFront(r,0.5), rhos);
front62 = arrayfun(@(r) exactFront(r,0), rhos);
plot(rhos, front61, 'Color',blue,'LineWidth',2.2); hold on;
plot(rhos, front62, 'Color',orange,'LineWidth',2.2);
yline(0,'Color',[0.5 0.5 0.5],'HandleVisibility','off');
grid on; xlabel('Output index \rho'); ylabel('Maximum input index \epsilon');
title('Linear SISO: Pareto boundary');
legend('(61): D=0.5','(62): D=0','Location','northeast');
text(0.03,0.04,{'Feasible frequency region: below each curve', ...
    'D=0: \omega \rightarrow \infty forces \epsilon \leq 0;', ...
    '\epsilon=0 is infeasible for any finite \rho.'}, ...
    'Units','normalized','VerticalAlignment','bottom','FontSize',9, ...
    'BackgroundColor','w');

subplot(1,2,2);
sizes = 2.^(5:15)+1;
params = [0.5 1; 0 -2];
colors = [blue; orange];
for k = 1:2
    d = params(k,1); rho = params(k,2);
    exact = exactFront(rho,d);
    errors = zeros(size(sizes));
    for j = 1:numel(sizes)
        omega = linspace(0,20,sizes(j));
        estimate = min([frequencyBound(omega.^2,rho,d), 2*d-rho*d^2]);
        errors(j) = abs(estimate-exact);
    end
    loglog(sizes,errors,'o-','Color',colors(k,:),'LineWidth',1.5, ...
        'MarkerSize',4); hold on;
end
grid on; xlabel('Number of grid points on [0, 20]');
ylabel('Absolute error vs exact infimum');
title('Frequency-grid estimate, not proof');
legend('D=0.5, rho=1','D=0, rho=-2','Location','northeast');
text(0.03,0.04,{'Nested grids; also tests exact infinity limit.', ...
    'Fixed cutoff does not exclude omitted frequencies.'}, ...
    'Units','normalized','VerticalAlignment','bottom','FontSize',9, ...
    'BackgroundColor','w');
sgtitle({'G(s)=D+1/(s^2+3s+2)', ...
    '\epsilon \leq inf_{\omega \in R} [2 Re G(j\omega) - \rho |G(j\omega)|^2]'}, ...
    'FontSize',12);
print(fig,fullfile(outDir,'linear_frequency.png'),'-dpng','-r160');
close(fig);

% Unforced trajectory, integrated with ode45; supply uses epsilon=0.
t = linspace(0,8,4001);
options = odeset('RelTol',1e-10,'AbsTol',1e-12);
[t, states] = ode45(@(~,x) [x(2); (1-x(1)^2)*x(2)-x(1)],t,[0;1],options);
x = states(:,1); y = states(:,2);
deltaV = (x.^2+y.^2-1)/2;
integralMinus2 = cumtrapz(t,y.^2);
integralZero = zeros(size(t));
residualIntegral = cumtrapz(t,x.^2.*y.^2);
assert(max(abs(integralMinus2-deltaV-residualIntegral)) < 1e-4);

fig = figure('Visible','off','Color','w','Position',[100 100 1200 900], ...
    'PaperPositionMode','auto');
subplot(2,2,1);
rhos = linspace(-4,2,301);
plot(rhos,-1-rhos/2,'Color',orange,'LineWidth',2); hold on;
plot(rhos,-rhos/2,'Color',blue,'LineWidth',2);
yline(0,'Color',[0.5 0.5 0.5],'HandleVisibility','off');
xline(-2,'--','Color',[0.5 0.5 0.5],'HandleVisibility','off');
xlabel('\rho (with \epsilon=0)'); ylabel('Residual w - dV/dt');
title('Storage residual sweep'); grid on;
legend('x_1=0, y=1, u=0','x_1=1, y=1, u=0','Location','northeast');

subplot(2,2,2);
plot(t,deltaV,'k','LineWidth',2); hold on;
plot(t,integralMinus2,'Color',blue,'LineWidth',2);
plot(t,integralZero,'--','Color',orange,'LineWidth',2);
xlabel('Time'); ylabel('Energy / accumulated supply');
title('Unforced trajectory: x(0)=(0,1), u=0'); grid on;
legend('V(t)-V(0)','Integral of w, \rho=-2','Integral of w, \rho=0', ...
    'Location','northwest','FontSize',9);

subplot(2,2,3);
patch([-4 -2 -2 -4],[-3 -3 0 0],[0.8 0.925 0.95], ...
    'EdgeColor','none'); hold on;
plot(-2,0,'o','MarkerFaceColor',orange,'Color',orange,'MarkerSize',8);
xlim([-4 1]); ylim([-3 1]); xlabel('\rho'); ylabel('\epsilon'); grid on;
title('Global certificate (not a tradeoff curve)');
legend('Certified region for this storage','Maximal pair (0, -2)', ...
    'Location','southeast','FontSize',9);

subplot(2,2,4); axis off;
text(0.02,0.95,{'Forced Van der Pol, \mu=1', ...
    'dx_1/dt=x_2,  dx_2/dt=(1-x_1^2)x_2-x_1+u,  y=x_2', ...
    'V=(x_1^2+x_2^2)/2', '', ...
    'w = uy - \epsilon u^2/2 - \rho y^2/2', ...
    'w - dV/dt = -\epsilon u^2/2 + (x_1^2-1-\rho/2)y^2', '', ...
    'For this V: \epsilon \leq 0 and \rho \leq -2, globally.', ...
    'The shaded region extends left and downward.', ...
    'A trajectory illustrates the inequality; it is not proof.'}, ...
    'Units','normalized','VerticalAlignment','top','FontSize',11);
sgtitle('Van der Pol: analytical storage certificate and trajectory');
print(fig,fullfile(outDir,'vanderpol_storage.png'),'-dpng','-r160');
close(fig);

% Same projected gradient updates as advanced_examples.py. Loss is one half
% the sum of squared negative residuals, matching its accumulated gradient.
inputs = [-2 0];
theta = zeros(1,101);
loss = zeros(1,101);
for k = 1:numel(theta)
    residual = (1-theta(k))*(inputs+1);
    violations = min(residual,0);
    loss(k) = 0.5*sum(violations.^2);
    if k < numel(theta)
        gradient = sum(-violations.*(inputs+1));
        theta(k+1) = max(0,theta(k)-0.2*gradient);
    end
end
assert(abs(theta(end)-(1-0.8^100)) < 1e-14);
fig = figure('Visible','off','Color','w','Position',[100 100 1250 500], ...
    'PaperPositionMode','auto');
iterations = 0:100;
subplot(1,2,1);
plot(iterations,theta,'Color',blue,'LineWidth',2); hold on;
yline(1,'--','Color',[0.4 0.4 0.4]);
xlabel('Gradient-descent iteration'); ylabel('\theta'); ylim([-0.05 1.08]);
title('Candidate parameter'); legend('\theta','Analytic \theta=1','Location','southeast');
grid on;
subplot(1,2,2);
semilogy(iterations,loss,'Color',orange,'LineWidth',2);
xlabel('Gradient-descent iteration'); ylabel('Sampled half-squared hinge loss');
title('Actual sampled residual loss'); grid on;
sgtitle({'PINN-style candidate: sampled loss is not a certificate', ...
    'V_\theta=\theta(x_1^2+x_2^2)/2; x_1=0, y=1, \rho=-2, \epsilon=0; u \in {-2,0}; step size 0.2'}, ...
    'FontSize',11);
print(fig,fullfile(outDir,'pinn_convergence.png'),'-dpng','-r160');
close(fig);
fprintf('Saved plots in %s\n',outDir);

function value = frequencyBound(z,rho,d)
    a = 2-2*rho*d;
    b = 2*a-rho;
    value = 2*d-rho*d^2+(b-a*z)./(z.^2+5*z+4);
end

function value = exactFront(rho,d)
    a = 2-2*rho*d;
    b = 2*a-rho;
    candidates = [2*d-rho*d^2, frequencyBound(0,rho,d)];
    polynomial = [a, -2*b, -5*b-4*a];
    if any(polynomial)
        stationary = roots(polynomial);
        for k = 1:numel(stationary)
            z = stationary(k);
            if abs(imag(z)) < 1e-9 && real(z) >= 0
                candidates(end+1) = frequencyBound(real(z),rho,d); %#ok<AGROW>
            end
        end
    end
    value = min(candidates);
end
