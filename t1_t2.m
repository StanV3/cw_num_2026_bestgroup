clear;clc;close all;

% Group members: [Full name 1], [Full name 2], [Full name 3]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The indexing of each node is as following:

% (y direction)

%  j=ny   ______________________________________________   upper wall
%  j=ny-1 |_______|_______|_______|_______|_______|_______|
%    .    |_______|_______|_______|_______|_______|_______|
%  j=mid  |- - - -|- - - -|- - - -|- - - -|- - - -|- - - -|   centreline
%    .    |_______|_______|_______|_______|_______|_______|
%  j=2    |_______|_______|_______|_______|_______|_______|
%  j=1    |_______|_______|_______|_______|_______|_______|   lower wall
%       i=1      i=2     i=3   .......  i=nx-2  i=nx-1   i=nx
%     (inlet)                                          (outlet)
%                                                    (x direction)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Test run: Pe = 1, 50 x 10 grid, dt = 0.005, omega = 1
res = run_sim(50, 0.005, 1, 1.0);

fprintf('Run time        = %.3f s\n', res.run_time);
fprintf('Mass remaining  = %.4f\n', res.M_frac(end));
fprintf('Peak at t=0.25  = %.4f\n', max(res.C_025(:)));


%% ===================== T2: Spatial grid convergence =====================
% Run the solver on four grids. Each grid has half the spacing of the one
% before it. Pe = 1, dt* = 0.005 and omega = 1 stay fixed, so the only
% thing that changes is the grid. Then:
%   1) compare the centreline concentration at t* = 0.25 on each pair of
%      grids using equation (14)
%   2) record how long each run takes to reach t* = 1
% The T1 test run above has already called run_sim once, so MATLAB's
% first-call start-up time does not affect the timings below.

% Specify the grids (number of intervals in x; run_sim sets Ny = Nx/5)
Nx_list = [50 100 200 400];
n_grids = length(Nx_list);

% Specify the settings that stay fixed in this task
dt_T2    = 0.005;
Pe_T2    = 1;
omega_T2 = 1.0;

% Preallocate arrays to store the results from each grid
h_T2      = zeros(n_grids, 1);   % grid spacing h*
time_T2   = zeros(n_grids, 1);   % run time to t* = 1 (s)
iter_T2   = zeros(n_grids, 1);   % total Gauss-Seidel iterations
x_T2      = cell(n_grids, 1);    % x* of each node
y_T2      = cell(n_grids, 1);    % y* of each node
C025_T2   = cell(n_grids, 1);    % whole concentration field at t* = 0.25
centre_T2 = cell(n_grids, 1);    % centreline concentration at t* = 0.25

%% Run the solver on each grid

for g = 1:n_grids

    fprintf('\nT2: running the %d x %d grid ...\n', Nx_list(g), Nx_list(g)/5);
    %% results for the current grid space
    res_g = run_sim(Nx_list(g), dt_T2, Pe_T2, omega_T2);

    % Store what is needed from this run
    h_T2(g)      = res_g.h;
    time_T2(g)   = res_g.run_time;
    iter_T2(g)   = res_g.total_iter;
    x_T2{g}      = res_g.x;
    y_T2{g}      = res_g.y;
    C025_T2{g}   = res_g.C_025;
    centre_T2{g} = res_g.C_025(res_g.j_mid, :);   % row j_mid is the centreline y* = 0

    fprintf('    finished in %.2f s (%d Gauss-Seidel iterations)\n', time_T2(g), iter_T2(g));
end

%% Relative difference between successive grids, equation (14)
% The finer grid has twice as many intervals, so every second fine node
% sits exactly on top of a coarse node. E is calculated at those shared
% nodes only, so no interpolation is needed.

E_T2      = zeros(n_grids-1, 1);
h_fine_T2 = zeros(n_grids-1, 1);

for g = 1:n_grids-1
    coarse = centre_T2{g};               % coarser grid: every node
    fine   = centre_T2{g+1}(1:2:end);    % finer grid: only the shared nodes

    E_T2(g)      = sum(abs(fine - coarse)) / sum(abs(fine)) * 100;
    h_fine_T2(g) = h_T2(g+1);
end

%% Print the results

fprintf('\n------------------- T2 results -------------------\n');
fprintf(' Grid        h*       Run time (s)   GS iterations\n');
for g = 1:n_grids
    fprintf(' %3d x %-3d   %.4f   %10.2f    %12d\n', ...
            Nx_list(g), Nx_list(g)/5, h_T2(g), time_T2(g), iter_T2(g));
end

fprintf('\n Grid pair                E (%%)\n');
for g = 1:n_grids-1
    fprintf(' %3d x %-3d -> %3d x %-3d    %6.3f\n', ...
            Nx_list(g), Nx_list(g)/5, Nx_list(g+1), Nx_list(g+1)/5, E_T2(g));
end

% Observed order of accuracy: halving h divides E by 2^p
fprintf('\n Observed order p = log2(E_coarse/E_fine):');
for g = 1:n_grids-2
    fprintf('  %.2f', log2(E_T2(g)/E_T2(g+1)));
end
fprintf('\n');

%% Choose the grid for T3 to T6
% Rule: use the coarsest grid whose E against the next finer grid is below 2 %

E_limit  = 2;
g_chosen = find(E_T2 < E_limit, 1);
if isempty(g_chosen)
    g_chosen = n_grids;          % no grid passes the rule: use the finest
end
Nx_chosen = Nx_list(g_chosen);

fprintf('\n Chosen grid for T3-T6: %d x %d (E below %g %%)\n', Nx_chosen, Nx_chosen/5, E_limit);

%% Figure 1: contour plots at t* = 0.25 on every grid (same colour scale)

% Find the highest concentration on any grid so all plots share one scale
C_max = 0;
for g = 1:n_grids
    C_max = max(C_max, max(C025_T2{g}(:)));
end
levels = linspace(0, C_max, 21);

figure('Name', 'T2 contours', 'Position', [100 100 800 750]);
for g = 1:n_grids
    subplot(n_grids, 1, g);
    contourf(x_T2{g}, y_T2{g}, C025_T2{g}, levels, 'LineStyle', 'none');
    axis equal
    axis([0 5 -0.5 0.5]);
    caxis([0 C_max]);
    colorbar;
    ylabel('y^*');
    title(sprintf('%d x %d grid, t^* = 0.25', Nx_list(g), Nx_list(g)/5));
end
xlabel('x^*');
print('T2_contours.png', '-dpng', '-r200');

%% Figure 2: centreline concentration at t* = 0.25 on every grid

figure('Name', 'T2 centreline');
hold on
labels = cell(n_grids, 1);
for g = 1:n_grids
    plot(x_T2{g}, centre_T2{g}, 'LineWidth', 1.5);
    labels{g} = sprintf('%d x %d', Nx_list(g), Nx_list(g)/5);
end
hold off
grid on
xlabel('x^*');
ylabel('C^*(x^*, 0, 0.25)');
legend(labels);
title('Centreline concentration at t^* = 0.25 (Pe = 1)');
print('T2_centreline.png', '-dpng', '-r200');

%% Figure 3: E against the grid spacing of the finer grid (log-log)
% The reference lines show what first-order (slope 1) and second-order
% (slope 2) convergence would look like.

figure('Name', 'T2 E against h');
loglog(h_fine_T2, E_T2, 'o-', 'LineWidth', 1.5);
hold on
loglog(h_fine_T2, E_T2(end)*(h_fine_T2/h_fine_T2(end)),    'k--');
loglog(h_fine_T2, E_T2(end)*(h_fine_T2/h_fine_T2(end)).^2, 'k:');
hold off
grid on
xlabel('h^* of the finer grid');
ylabel('E (%)');
legend('E, equation (14)', 'slope 1', 'slope 2', 'Location', 'northwest');
title('Difference between successive grids');
print('T2_E_vs_h.png', '-dpng', '-r200');

%% Figure 4: run time against grid spacing (log-log)

figure('Name', 'T2 run time');
loglog(h_T2, time_T2, 's-', 'LineWidth', 1.5);
grid on
xlabel('h^*');
ylabel('Run time to t^* = 1 (s)');
title('Computational time');
print('T2_run_time.png', '-dpng', '-r200');


%% ===================== Local functions =====================

function res = run_sim(Nx, dt, Pe, omega)
% RUN_SIM  Solves the 2D transient advection-diffusion equation
%          using fully implicit backward Euler and Gauss-Seidel.
%
% Inputs:  Nx    - number of intervals in x (Ny = Nx/5)
%          dt    - dimensionless time step
%          Pe    - Peclet number
%          omega - relaxation factor
%
% Output:  res   - structure containing the results

    %% Specify necessary parameters

    % Specify the dimensionless length and width of the channel
    Lx = 5;
    Ly = 1;

    % Number of intervals in y chosen so the cells are square
    Ny = Nx/5;

    % Compute the number of nodes in x and y directions
    nx = Nx + 1;
    ny = Ny + 1;

    % Compute the grid spacing (square cells, dx = dy = h)
    h = Lx/Nx;

    % Specify the final time and compute the number of time steps
    t_end = 1.0;
    nt = round(t_end/dt);

    % Specify the convergence tolerance
    tol = 1e-6;

    %% Construct the grid and the velocity profile

    % Calculate the position of each node in the x and y directions
    x = linspace(0, Lx, nx)';
    y = linspace(-Ly/2, Ly/2, ny)';

    % Find the index of the centreline (y = 0)
    j_mid = Ny/2 + 1;

    % Calculate the dimensionless Poiseuille velocity at each row j
    % u*(y*) = 1.5 * Pe * (1 - 4 y*^2)
    u = 1.5*Pe*(1 - 4*y.^2);

    %% Specify the initial condition

    % Specify the centre and radius of the solute cloud
    xc = 0.9;
    yc = 0;
    R  = 0.2;

    % Initialise the concentration array (rows = y, columns = x)
    C = zeros(ny, nx);

    % Loop through every node and apply the circular cosine distribution
    for j = 1:ny
        for i = 1:nx
            % Radial distance from the centre of the cloud
            r = sqrt((x(i) - xc)^2 + (y(j) - yc)^2);

            if r <= R
                C(j,i) = 0.5*(1 + cos(pi*r/R));
            else
                C(j,i) = 0;
            end
        end
    end

    %% Compute the initial mass of solute (2D trapezoidal rule)

    % Specify the trapezoidal weights: 1/2 at the end points, 1 elsewhere
    wx = ones(nx,1);  wx(1) = 0.5;  wx(nx) = 0.5;
    wy = ones(ny,1);  wy(1) = 0.5;  wy(ny) = 0.5;

    % Sum the weighted concentrations over all nodes
    M0 = 0;
    for j = 1:ny
        for i = 1:nx
            M0 = M0 + wx(i)*wy(j)*C(j,i);
        end
    end
    M0 = M0*h*h;

    %% Compute the coefficients of the finite difference equation

    % Coefficients that are the same at every node
    aP = 1/dt + 4/h^2;
    aN = 1/h^2;
    aS = 1/h^2;

    % Coefficients that depend on the velocity in row j
    aE = 1/h^2 - u/(2*h);
    aW = 1/h^2 + u/(2*h);

    %% Preallocate arrays to store results

    % Time at each step (including t = 0)
    t = (0:nt)'*dt;

    % Fraction of solute remaining at each step
    M_frac = zeros(nt+1, 1);
    M_frac(1) = 1;

    % Number of Gauss-Seidel iterations at each time step
    iter_count = zeros(nt, 1);

    % Step numbers at which to save snapshots
    n_025 = round(0.25/dt);
    n_050 = round(0.50/dt);
    n_100 = round(1.00/dt);

    %% Time loop

    tic;   % start the timer

    for n = 1:nt

        % Store the concentration at the old time level
        C_old = C;

        % ---------------- Gauss-Seidel iteration ----------------
        error = 100;
        iterations = 0;

        while error > tol

            iterations = iterations + 1;

            % Store the values from the previous sweep for the convergence check
            C_prev = C;

            % Sweep through every node (skip i = 1: inlet stays at 0)
            for j = 1:ny
                for i = 2:nx

                    % Source term from the old time level
                    b = C_old(j,i)/dt;

                    % Choose the equation based on the node position
                    if i == nx && j == ny
                        % Top-right corner (ghosts east and north)
                        C_GS = (aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aE(j) - aN);

                    elseif i == nx && j == 1
                        % Bottom-right corner (ghosts east and south)
                        C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aE(j) - aS);

                    elseif i == nx
                        % Outlet (ghost east)
                        C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / (aP - aE(j));

                    elseif j == ny
                        % Top wall (ghost north)
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aN);

                    elseif j == 1
                        % Bottom wall (ghost south)
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aS);

                    else
                        % Interior node
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / aP;
                    end

                    % Apply the relaxation factor and update in place
                    C(j,i) = (1 - omega)*C(j,i) + omega*C_GS;

                end
            end

            % Relative convergence criterion, equation (13)
            error = max(abs(C(:) - C_prev(:))) / max(abs(C(:)));

        end
        % --------------------------------------------------------

        % Record the number of iterations for this time step
        iter_count(n) = iterations;

        % Compute the mass at this time step (trapezoidal rule)
        M = 0;
        for j = 1:ny
            for i = 1:nx
                M = M + wx(i)*wy(j)*C(j,i);
            end
        end
        M = M*h*h;
        M_frac(n+1) = M/M0;

        % Save snapshots of the concentration field at the required times
        if n == n_025
            C_025 = C;
        elseif n == n_050
            C_050 = C;
        elseif n == n_100
            C_100 = C;
        end

    end

    run_time = toc;   % stop the timer

    %% Pack the results into a structure
    res.x          = x;
    res.y          = y;
    res.h          = h;
    res.j_mid      = j_mid;
    res.t          = t;
    res.C_025      = C_025;
    res.C_050      = C_050;
    res.C_100      = C_100;
    res.M_frac     = M_frac;
    res.iter_count = iter_count;
    res.total_iter = sum(iter_count);
    res.run_time   = run_time;

end