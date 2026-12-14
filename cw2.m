
clear; clc; close all;

%% ---------------------------- Run control -------------------------------
runT1 = true;      % formulation checks, initial condition, velocity profile
runT2 = true;      % spatial grid convergence
runT3 = true;      % time step sensitivity
runT4 = true;      % influence of the Peclet number
runT5 = true;      % influence of the relaxation factor
runT6 = true;      % treatment of the Neumann wall conditions
runPe10Check = true;   % extra: repeats the T3 time-step study at Pe = 10

saveFigs = true;
figDir   = 'figures';
if saveFigs && ~exist(figDir, 'dir'), mkdir(figDir); end

set(0, 'DefaultLineLineWidth', 1.4, 'DefaultAxesFontSize', 11, ...
       'DefaultAxesBox', 'on', 'DefaultFigureColor', 'w');

%% ----------------------- Problem parameters ----------------------------
P.L       = 5;            % channel length  (x* range)
P.W       = 1;            % channel width   (y* range)
P.xc      = 0.9;          % cloud centre x*  (eq. 5)
P.yc      = 0.0;          % cloud centre y*
P.R       = 0.2;          % cloud radius R*
P.tEnd    = 1.0;          % final time t*
P.tSave   = [0.25 0.50 1.00];   % snapshot times stored in every run
P.tolGS   = 1e-6;         % Gauss-Seidel tolerance (eq. 13)
P.maxIter = 100000;       % safety cap on GS iterations per time step
iT025 = 1; iT050 = 2; iT100 = 3;   % indices of the snapshot times

% Task settings
gridsT2   = [50 10; 100 20; 200 40; 400 80];   % [Nx Ny] intervals
dtT2      = 0.005;
dtsT3     = [0.005 0.0025 0.00125 0.000625];   % last one = reference
PeList    = [1 5 10];
omegaList = [1.0 0.9 0.8];

% Selection criteria (justified in the report)
tolGrid = 2.0;   % [%] accept the coarsest grid whose E to the next finer grid < tolGrid
tolTime = 0.2;   % [%] accept the largest dt whose Etime < tolTime. Kept tight because
                 %     the backward-Euler error grows roughly with Pe^2 (numerical
                 %     diffusion u^2*dt/2), so the Pe = 1 tolerance must leave margin
                 %     for Pe = 10 (see runPe10Check)

% Defaults, overwritten by T2/T3 when those sections are run
NxSel = 200; NySel = 40; dtSel = 0.00125;

RES = struct();    % collects all results for saving

%% JIT warm-up: a short throwaway run so the first timed run is not penalised
runChannel(50, 10, 1, 0.05, 1.0, 1, P);

%% =========================================================================
%  T1: Mathematical formulation and numerical implementation
%  The derivation is in the report; the implementation is in the local
%  functions at the end of this file (runChannel, gsTimeStep). Here the
%  set-up is checked and visualised.
%% =========================================================================
if runT1
    fprintf('\n================ T1: set-up checks ================\n');

    % Exact mass of the cosine cloud: M0 = R^2 (pi/2 - 2/pi)
    M0exact = P.R^2*(pi/2 - 2/pi);
    fprintf('Exact initial mass M*(0) = %.6f\n', M0exact);
    for g = 1:size(gridsT2, 1)
        Nx = gridsT2(g,1); Ny = gridsT2(g,2); h = P.L/Nx;
        [X, Y] = meshgrid(linspace(0, P.L, Nx+1), linspace(-P.W/2, P.W/2, Ny+1));
        M0 = trapzMass(initialCondition(X, Y, P), h);
        fprintf('  %3d x %-3d  h* = %.5f  trapezoidal M*(0) = %.6f  (error %+6.2f %%)\n', ...
                Nx, Ny, h, M0, 100*(M0/M0exact - 1));
    end

    % Grid Peclet number u*_max h*: central differencing gives non-negative
    % neighbour coefficients (no wiggles) when it is below 2
    fprintf('Grid Peclet number u*_max h* (< 2 required):\n');
    for g = 1:size(gridsT2, 1)
        h = P.L/gridsT2(g,1);
        fprintf('  %3d x %-3d :', gridsT2(g,1), gridsT2(g,2));
        fprintf('  Pe=%-2d -> %.3f', [PeList; 1.5*PeList*h]);
        fprintf('\n');
    end

    % Figure T1a: velocity profiles
    fig = figure('Name', 'T1 velocity profile', 'Position', [60 60 520 420]);
    yy = linspace(-0.5, 0.5, 201);
    hold on;
    for p = 1:numel(PeList)
        plot(1.5*PeList(p)*(1 - 4*yy.^2), yy);
    end
    hold off; grid on;
    xlabel('u^*(y^*)'); ylabel('y^*');
    legend(arrayfun(@(p) sprintf('Pe = %d', p), PeList, 'UniformOutput', false), ...
           'Location', 'southeast');
    title('Dimensionless Poiseuille velocity profile');
    saveFig(fig, 'T1_velocity_profile', figDir, saveFigs);

    % Figure T1b: initial condition on the coarsest and finest grids
    F = cell(2,1); ttl = cell(2,1); xs = cell(2,1); ys = cell(2,1);
    gIC = [1 size(gridsT2,1)];
    for k = 1:2
        Nx = gridsT2(gIC(k),1); Ny = gridsT2(gIC(k),2);
        xs{k} = linspace(0, P.L, Nx+1); ys{k} = linspace(-P.W/2, P.W/2, Ny+1);
        [X, Y] = meshgrid(xs{k}, ys{k});
        F{k} = initialCondition(X, Y, P);
        ttl{k} = sprintf('Initial condition, %d x %d intervals', Nx, Ny);
    end
    fig = contourPanels(xs, ys, F, ttl, 1.0, 'T1 initial condition', 1);
    saveFig(fig, 'T1_initial_condition', figDir, saveFigs);

    RES.T1.M0exact = M0exact;
end