muValues = [-1, 0, 1];
u = 0;
fx = @(x,u,mu) [x(2); -x(1) + mu*(1 - x(1)^2)*x(2) + u];
hx = @(x) x(2);
d = @(x1,mu) mu*(x1.^2 - 1);

V = @(x) 0.5*(x'*x);
Vdot = @(x,u,mu) u*hx(x) - d(x(1),mu)*hx(x)^2;

plotRange = linspace(-3, 3, 19);
[X1, X2] = meshgrid(plotRange, plotRange);
contourLevels = [0.5, 2, 4.5];
initialStates = [0.8, 0; 0, 0.8; -0.8, 0; 0, -0.8];
trajectoryColors = [0.78, 0.30, 0.20];

fig = figure('Color', 'w', 'Units', 'pixels', ...
    'Position', [100, 100, 1500, 570]);
layout = tiledlayout(fig, 1, numel(muValues), ...
    'TileSpacing', 'compact', 'Padding', 'compact');
axesHandles = gobjects(1, numel(muValues));

for i = 1:numel(muValues)
    mu = muValues(i);
    ax = nexttile(layout, i);
    axesHandles(i) = ax;
    hold(ax, 'on');

    DX1 = X2;
    DX2 = -X1 + mu*(1 - X1.^2).*X2 + u;
    [C, levelHandle] = contour(ax, X1, X2, 0.5*(X1.^2 + X2.^2), ...
        contourLevels, 'LineWidth', 1.4, 'LineColor', [0.12, 0.38, 0.62]);
    clabel(C, levelHandle, 'FontSize', 8, 'Color', [0.12, 0.38, 0.62], ...
        'LabelSpacing', 360);

    fieldHandle = quiver(ax, X1, X2, DX1, DX2, 0.85, ...
        'Color', [0.55, 0.58, 0.62], 'LineWidth', 0.7, 'MaxHeadSize', 0.7);

    trajectoryHandles = gobjects(size(initialStates, 1), 1);
    for k = 1:size(initialStates, 1)
        [~, trajectory] = ode45(@(t, x) fx(x, u, mu), ...
            [0, 24], initialStates(k, :).');
        trajectoryHandles(k) = plot(ax, trajectory(:, 1), trajectory(:, 2), ...
            'Color', trajectoryColors, 'LineWidth', 1.5);
    end
    startHandle = plot(ax, initialStates(:, 1), initialStates(:, 2), 'o', ...
        'MarkerSize', 4.5, 'MarkerFaceColor', trajectoryColors, ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.7);

    axis(ax, 'equal');
    xlim(ax, [-3, 3]);
    ylim(ax, [-3, 3]);
    xticks(ax, -3:1:3);
    yticks(ax, -3:1:3);
    grid(ax, 'on');
    ax.Box = 'on';
    ax.LineWidth = 0.8;
    ax.FontName = 'Arial';
    ax.FontSize = 10;
    ax.GridAlpha = 0.16;
    xlabel(ax, 'Displacement, $x_1$', 'Interpreter', 'latex', 'FontSize', 11);
    if i == 1
        ylabel(ax, 'Velocity / output, $x_2 = y$', ...
            'Interpreter', 'latex', 'FontSize', 11);
    end
    title(ax, sprintf('$\\mu = %g$', mu), ...
        'Interpreter', 'latex', 'FontSize', 13, 'FontWeight', 'normal');

    if i == 1
        legendHandles = [levelHandle, fieldHandle, trajectoryHandles(1), startHandle];
    end
    hold(ax, 'off');
end

sgtitle(layout, {'Unforced Van der Pol phase portraits', ...
    '$V(x)=\frac{1}{2}(x_1^2+x_2^2),\qquad u=0$'}, ...
    'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'normal');
lgd = legend(axesHandles(1), legendHandles, ...
    {'Storage level sets $V(x)=c$', 'State vector field', ...
    'Trajectories', 'Initial states'}, ...
    'Interpreter', 'latex', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', 9);
lgd.Layout.Tile = 'south';

outputDirectory = fileparts(mfilename('fullpath'));
exportgraphics(fig, fullfile(outputDirectory, 'vanderpol_phase_portrait.png'), ...
    'Resolution', 300);
exportgraphics(fig, fullfile(outputDirectory, 'vanderpol_phase_portrait.pdf'), ...
    'ContentType', 'vector');
