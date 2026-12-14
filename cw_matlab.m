% T1_SOLVER  CHEN40451/60451 Group Project - Task T1
% Transient solute transport in a 2D channel with Poiseuille flow.
%
% Dimensionless model
%     dC/dt + u(y) dC/dx = d2C/dx2 + d2C/dy2
%     u(y) = 1.5 Pe (1 - 4 y^2)
%     0 <= x <= 5, -0.5 <= y <= 0.5, 0 <= t <= 1
%
% Numerics:
%   * Fully implicit backward Euler in time.
%   * Second-order central differences for spatial derivatives.
%   * Inlet x = 0: Dirichlet C = 0.
%   * Outlet x = 5 and walls y = +/-0.5: zero-gradient Neumann.
%   * Linear system solved using point Gauss-Seidel (SOR if omega differs from 1).
%   * No built-in linear-system or PDE solvers are used.
%
% Indexing:
%   C(i,j), i = 1..Nx+1 along x.
%   j = 1..Ny+1 along y.
%   The centreline y = 0 is row j = Ny/2 + 1.

clear; clc; close all;

%% Settings ---------------------------------------------------------------------

p.Pe = 1.0;                         % Peclet number
p.Nx = 50;                          % intervals in x (Nx+1 nodes)
p.Ny = 10;                          % intervals in y (Ny+1 nodes)
p.Lx = 5.0;                         % dimensionless channel length
p.dt = 0.001;                       % dimensionless time step
p.t_end = 1.0;                      % final dimensionless time
p.omega = 1.0;                      % relaxation factor
p.tol = 1e-6;                       % Gauss-Seidel tolerance
p.max_iter = 100000;                % maximum GS iterations per time step
p.xc = 0.9;                         % initial cloud centre
p.yc = 0.0;
p.R = 0.2;                          % initial cloud radius
p.snapshot_times = [0 0.25 0.5 0.75 1.0];

check_residual = true;              % verification of linear-system solution
verbose = true;                     % progress printout every 10% of the run
save_figure = 'snapshots_Pe1.png';  % '' to skip saving

%% Run ---------------------------------------------------------------------------

res = run_solver(p, check_residual, verbose);

fprintf('\nPe = %g, dt = %g: %d steps, %d GS sweeps, %.2f s\n', ...
        p.Pe, p.dt, numel(res.iters), sum(res.iters), res.runtime_s);

if check_residual
    fprintf('max linear-system residual = %.2e\n', res.max_residual);
end

fprintf('discrete initial mass = %.5f (exact 0.03737)\n', res.mass(1));

plot_snapshots(res, save_figure);

% Examples of using the output:
%   C025 = res.snapshots(:, :, res.snap_times == 0.25);
%   centreline = C025(:, p.Ny/2 + 1);
%   plot(res.x, centreline)


%% ===============================================================================
%  T2: Spatial grid convergence
%  Pe = 1 and dt* = 0.005 on four grids, each halving h*.
%  Compares the centreline profiles at t* = 0.25 (eq. 14) and records the
%  run time needed to reach t* = 1.
%  ===============================================================================

T2grids = [50 10; 100 20; 200 40; 400 80];   % [Nx Ny] intervals
T2tol   = 2.0;                               % [%] accept the coarsest grid whose E to the next finer grid is below this
nG      = size(T2grids, 1);

pT2 = p;                                     % start from the T1 settings
pT2.Pe    = 1.0;
pT2.dt    = 0.005;
pT2.omega = 1.0;
pT2.snapshot_times = [0.25 1.0];

fprintf('\n===== T2: grid convergence (Pe = 1, dt* = 0.005) =====\n');
T2res = cell(nG, 1);
for g = 1:nG
    pT2.Nx = T2grids(g, 1);
    pT2.Ny = T2grids(g, 2);
    fprintf('Running %d x %d ...\n', pT2.Nx, pT2.Ny);
    % residual check and printout switched off so the timing only covers the solver
    T2res{g} = run_solver(pT2, false, false);
    fprintf('   %3d x %-3d  %8.2f s   %7d GS sweeps (%.1f per step)\n', pT2.Nx, pT2.Ny, ...
            T2res{g}.runtime_s, sum(T2res{g}.iters), mean(T2res{g}.iters));
end

% Centreline profiles C*(x*, 0, 0.25)
cl = cell(nG, 1);
for g = 1:nG
    S = T2res{g}.snapshots(:, :, T2res{g}.snap_times == 0.25);
    cl{g} = S(:, T2grids(g, 2)/2 + 1);
end

% Relative difference E for each successive pair, evaluated at the
% centreline nodes of the coarser grid (every second fine node, eq. 14)
E     = zeros(nG - 1, 1);
hFine = zeros(nG - 1, 1);
for g = 1:nG - 1
    coarse   = cl{g};
    fine     = cl{g + 1}(1:2:end);
    E(g)     = 100 * sum(abs(fine - coarse)) / sum(abs(fine));
    hFine(g) = T2res{g + 1}.h;
end
hAll = cellfun(@(r) r.h, T2res);
tAll = cellfun(@(r) r.runtime_s, T2res);

fprintf('\n  Grid pair            h*_fine     E [%%]\n');
for g = 1:nG - 1
    fprintf('  %3dx%-3d -> %3dx%-3d    %.5f   %7.3f\n', T2grids(g, :), T2grids(g + 1, :), hFine(g), E(g));
end
fprintf('  Observed order of accuracy: ');
fprintf('%.2f  ', log(E(1:end-1) ./ E(2:end)) / log(2));
fprintf('\n');

% Grid selection for T3-T6
gSel = find(E < T2tol, 1, 'first');
if isempty(gSel), gSel = nG; end
NxSel = T2grids(gSel, 1);
NySel = T2grids(gSel, 2);
fprintf('  Selected grid: %d x %d (E to the next finer grid below %.1f %%)\n', NxSel, NySel, T2tol);

% ---- Figure: contours at t* = 0.25, common colour scale -------------------------
vmax = max(cellfun(@(c) max(c), cl));
for g = 1:nG
    S = T2res{g}.snapshots(:, :, T2res{g}.snap_times == 0.25);
    vmax = max(vmax, max(S(:)));
end
levels = linspace(0, vmax, 21);
figT2a = figure('Units', 'centimeters', 'Position', [2 2 20 4.2 * nG + 1]);
for g = 1:nG
    S = T2res{g}.snapshots(:, :, T2res{g}.snap_times == 0.25);
    subplot(nG, 1, g);
    contourf(T2res{g}.x, T2res{g}.y, S.', levels, 'LineStyle', 'none');
    axis equal
    axis([0 5 -0.5 0.5]);
    caxis([0 vmax]);
    colorbar;
    ylabel('y^*');
    title(sprintf('%d x %d intervals, t^* = 0.25', T2grids(g, 1), T2grids(g, 2)), 'FontWeight', 'normal');
    if g == nG
        xlabel('x^*');
    else
        set(gca, 'XTickLabel', []);
    end
end
print(figT2a, 'T2_contours_t025.png', '-dpng', '-r200');

% ---- Figure: centreline profiles at t* = 0.25 ----------------------------------
figT2b = figure;
hold on
for g = 1:nG
    plot(T2res{g}.x, cl{g}, 'LineWidth', 1.3);
end
hold off
grid on
xlabel('x^*');
ylabel('C^*(x^*, 0, 0.25)');
legend(arrayfun(@(g) sprintf('%d x %d', T2grids(g, 1), T2grids(g, 2)), 1:nG, 'UniformOutput', false));
title('Centreline concentration at t^* = 0.25 (Pe = 1)', 'FontWeight', 'normal');
print(figT2b, 'T2_centreline_t025.png', '-dpng', '-r200');

% ---- Figure: E against h*_fine, and run time against h* -----------------------
figT2c = figure('Units', 'centimeters', 'Position', [2 2 24 9]);
subplot(1, 2, 1);
loglog(hFine, E, 'o-', 'LineWidth', 1.3, 'MarkerFaceColor', 'auto');
hold on
loglog(hFine, E(end) * (hFine / hFine(end)),    'k--');
loglog(hFine, E(end) * (hFine / hFine(end)).^2, 'k:');
hold off
grid on
xlabel('h^* of the finer grid');
ylabel('E [%]');
legend('E (eq. 14)', 'slope 1', 'slope 2', 'Location', 'northwest');
title('Difference between successive grids', 'FontWeight', 'normal');
subplot(1, 2, 2);
loglog(hAll, tAll, 's-', 'LineWidth', 1.3, 'MarkerFaceColor', 'auto');
grid on
xlabel('h^*');
ylabel('Run time to t^* = 1 [s]');
title('Computational cost', 'FontWeight', 'normal');
print(figT2c, 'T2_error_and_runtime.png', '-dpng', '-r200');


%% ===============================================================================
%  Local functions
%  ===============================================================================

function res = run_solver(p, check_residual, verbose)

% Time loop and diagnostics.

h = p.Lx / p.Nx;

if abs(h - 1 / p.Ny) > 1e-12
    error('Cells must be square: hx = %g, hy = %g.', h, 1 / p.Ny);
end

nsteps = round(p.t_end / p.dt);

if abs(nsteps * p.dt - p.t_end) > 1e-12
    error('t_end must be an integer multiple of dt.');
end

snap_steps = round(p.snapshot_times / p.dt);

if any(abs(snap_steps * p.dt - p.snapshot_times) > 1e-9)
    error('Snapshot times must be integer multiples of dt.');
end

x = linspace(0, p.Lx, p.Nx + 1).';
y = linspace(-0.5, 0.5, p.Ny + 1);
u = 1.5 * p.Pe * (1 - 4 * y.^2);

[aCenter, aRight, aLeft, aUpper, aLower] = ...
    build_coefficients(p.Nx, p.Ny, h, p.dt, u);

C = initial_condition(x, y, p);

X = repmat(x, 1, p.Ny + 1);
U = repmat(u, p.Nx + 1, 1);

res.params = p;
res.x = x;
res.y = y;
res.h = h;
res.t = linspace(0, p.t_end, nsteps + 1).';
res.iters = zeros(nsteps, 1);
res.mass = zeros(nsteps + 1, 1);
res.xbar = zeros(nsteps + 1, 1);
res.ubar = zeros(nsteps + 1, 1);
res.cmax = zeros(nsteps + 1, 1);
res.cmin = zeros(nsteps + 1, 1);
res.snap_times = p.snapshot_times;
res.snapshots = zeros(p.Nx + 1, p.Ny + 1, numel(p.snapshot_times));
res.max_residual = 0;

res = record(res, 1, C, X, U, h);
res = store_snapshot(res, 0, snap_steps, C);

t0 = tic;

for n = 1:nsteps

    Cold = C;

    [C, k, err] = gauss_seidel(C, Cold, ...
        aCenter, aRight, aLeft, aUpper, aLower, ...
        p.omega, p.tol, p.max_iter);

    if k >= p.max_iter && err >= p.tol
        warning('Gauss-Seidel hit max_iter at step %d (err = %.2e).', n, err);
    end

    res.iters(n) = k;

    if check_residual
        res.max_residual = max(res.max_residual, ...
            linear_residual(C, Cold, ...
            aCenter, aRight, aLeft, aUpper, aLower));
    end

    res = record(res, n + 1, C, X, U, h);
    res = store_snapshot(res, n, snap_steps, C);

    if verbose && mod(n, max(1, floor(nsteps / 10))) == 0
        fprintf('t = %6.3f  GS sweeps = %4d  Cmax = %.4f  mass = %.5f\n', ...
            n * p.dt, k, max(C(:)), res.mass(n + 1));
    end

end

res.runtime_s = toc(t0);
res.C_final = C;

end


function [aCenter, aRight, aLeft, aUpper, aLower] = ...
    build_coefficients(Nx, Ny, h, dt, u)

% Coefficients of:
% aCenter*C_P = aRight*C_E + aLeft*C_W ...
%               + aUpper*C_N + aLower*C_S + C_P^n
%
% r = dt/h^2 (diffusion number)
% c_j = u_j*dt/(2h) (half Courant number)

nI = Nx + 1;
nJ = Ny + 1;

r = dt / h^2;
c = reshape(u, 1, []) * dt / (2 * h);

aCenter = (1 + 4 * r) * ones(nI, nJ);
aRight = repmat(r - c, nI, 1);
aLeft = repmat(r + c, nI, 1);
aUpper = r * ones(nI, nJ);
aLower = r * ones(nI, nJ);

% Outlet: zero-gradient Neumann boundary condition
aCenter(nI, :) = aCenter(nI, :) - aRight(nI, :);
aRight(nI, :) = 0;

% Lower wall: zero-gradient Neumann boundary condition
aCenter(:, 1) = aCenter(:, 1) - aLower(:, 1);
aLower(:, 1) = 0;

% Upper wall: zero-gradient Neumann boundary condition
aCenter(:, nJ) = aCenter(:, nJ) - aUpper(:, nJ);
aUpper(:, nJ) = 0;

end


function C = initial_condition(x, y, p)

% Raised-cosine initial concentration cloud.

[X, Y] = ndgrid(x, y);

r = sqrt((X - p.xc).^2 + (Y - p.yc).^2);

C = zeros(size(X));

inside = r <= p.R;

C(inside) = 0.5 * (1 + cos(pi * r(inside) / p.R));

C(1, :) = 0;                 % inlet, Dirichlet C = 0

end


function [C, k, err] = gauss_seidel(C, Cold, ...
    aCenter, aRight, aLeft, aUpper, aLower, omega, tol, max_iter)

% Point Gauss-Seidel (SOR if omega ~= 1) for one implicit time step.
% C enters holding the initial guess (C^n) and leaves holding C^(n+1).
%
% Convergence:
% max|C^k - C^(k-1)| / max|C^k| < tol.

[nI, nJ] = size(C);

err = 1;

for k = 1:max_iter

    max_diff = 0;
    max_val = 0;

    for j = 1:nJ

        for i = 2:nI

            s = Cold(i, j) + aLeft(i, j) * C(i - 1, j);

            if i < nI
                s = s + aRight(i, j) * C(i + 1, j);
            end

            if j > 1
                s = s + aLower(i, j) * C(i, j - 1);
            end

            if j < nJ
                s = s + aUpper(i, j) * C(i, j + 1);
            end

            c_new = (1 - omega) * C(i, j) ...
                + omega * s / aCenter(i, j);

            d = abs(c_new - C(i, j));

            if d > max_diff
                max_diff = d;
            end

            C(i, j) = c_new;

            a = abs(c_new);

            if a > max_val
                max_val = a;
            end

        end
    end

    if max_val > 0
        err = max_diff / max_val;
    else
        err = 0;
    end

    if err < tol
        return
    end

end

end


function res = linear_residual(C, Cold, ...
    aCenter, aRight, aLeft, aUpper, aLower)

% Maximum residual of the linear system.

[nI, nJ] = size(C);

res = 0;

for j = 1:nJ

    for i = 2:nI

        rhs = Cold(i, j) + aLeft(i, j) * C(i - 1, j);

        if i < nI
            rhs = rhs + aRight(i, j) * C(i + 1, j);
        end

        if j > 1
            rhs = rhs + aLower(i, j) * C(i, j - 1);
        end

        if j < nJ
            rhs = rhs + aUpper(i, j) * C(i, j + 1);
        end

        d = abs(aCenter(i, j) * C(i, j) - rhs);

        if d > res
            res = d;
        end

    end
end

end


function res = record(res, idx, C, X, U, h)

% Diagnostics at each time level.

m = sum(C(:));

res.mass(idx) = h^2 * m;

if m > 0
    res.xbar(idx) = sum(X(:) .* C(:)) / m;
    res.ubar(idx) = sum(U(:) .* C(:)) / m;
else
    res.xbar(idx) = NaN;
    res.ubar(idx) = NaN;
end

res.cmax(idx) = max(C(:));
res.cmin(idx) = min(C(:));

end


function res = store_snapshot(res, n, snap_steps, C)

% Store the concentration field at requested snapshot times.

k = find(snap_steps == n);

for q = reshape(k, 1, [])
    res.snapshots(:, :, q) = C;
end

end


function fig = plot_snapshots(res, fname)

% Contour plots of the stored concentration fields.

ns = numel(res.snap_times);

fig = figure('Units', 'centimeters', ...
    'Position', [2 2 20 3.6 * ns]);

for k = 1:ns

    S = res.snapshots(:, :, k);

    subplot(ns, 1, k);

    vmax = max(S(:));

    if vmax <= 0
        vmax = 1;
    end

    contourf(res.x, res.y, S.', linspace(0, vmax, 21), ...
        'LineStyle', 'none');

    hold on
    plot([res.x(1) res.x(end)], [0 0], 'w--', 'LineWidth', 0.6);
    hold off

    axis equal
    axis([res.x(1) res.x(end) -0.5 0.5]);

    caxis([0 vmax]);
    colorbar;

    ylabel('y^*');

    title(sprintf('t^* = %g   (C^*_{max} = %.3g)', ...
        res.snap_times(k), vmax), 'FontWeight', 'normal');

    if k == ns
        xlabel('x^*');
    else
        set(gca, 'XTickLabel', []);
    end

end

if nargin > 1 && ~isempty(fname)
    print(fig, fname, '-dpng', '-r200');
end

end