clear
clc
close all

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

%% Choose which tasks to run
run_T1 = false;
run_T2 = false;
run_T3 = false;
run_T4 = true;
run_T5 = false;

% Choices from T2 and T3 (set these by hand once decided)
Nx_chosen = 200;
dt_chosen = 0.005;   % fill in after T3

% Save every figure as a PNG for the report (true/false)
save_figs = false;

%=============================T1==============================
if run_T1
    %% T1: Test run: Pe = 1, 50 x 10 grid, dt = 0.005, omega = 1
    res = run_sim(50, 0.005, 1, 1.0);
    
    fprintf('Run time        = %.3f s\n', res.run_time);
    fprintf('Mass remaining  = %.4f\n', res.M_frac(end));
    fprintf('Peak at t=0.25  = %.4f\n', max(res.C_025(:)));
    
    %% T1: Figures
    
    % Figure: initial condition at t* = 0 (compare with Figure 1 of the brief)
    figure('Name', 'T1 initial condition');
    contour_panel(res.x, res.y, res.C_000, 1);
    cb = colorbar;  cb.Label.String = 'C^*';
    title('Initial concentration, t^* = 0 (50 \times 10 grid)');
    save_fig(save_figs, 'T1_initial_condition');
    
    % Snapshot names and times for the base case
    snap_names  = {'C_025', 'C_050', 'C_100'};
    snap_times  = [0.25, 0.50, 1.00];
    line_styles = {'-', '--', '-.'};
    
    % Common colour scale for the three later snapshots
    cmax = 0;
    for s = 1:3
        cmax = max(cmax, max(res.(snap_names{s})(:)));
    end
    
    % Figure: base case contours at t* = 0.25, 0.50 and 1.00
    figure('Name', 'T1 base case contours');
    tiledlayout(3, 1, 'TileSpacing', 'compact');
    for s = 1:3
        nexttile;
        contour_panel(res.x, res.y, res.(snap_names{s}), cmax);
        title(sprintf('Pe = 1, t^* = %.2f', snap_times(s)));
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    save_fig(save_figs, 'T1_base_case_contours');
    
    % Figure: centreline profiles at the three times
    figure('Name', 'T1 centreline profiles');
    hold on
    for s = 1:3
        plot(res.x, res.(snap_names{s})(res.j_mid, :), line_styles{s}, 'LineWidth', 1.2);
    end
    hold off
    xlabel('x^*');  ylabel('C^*(x^*, 0)');
    legend('t^* = 0.25', 't^* = 0.50', 't^* = 1.00', 'Location', 'northeast');
    grid on
    save_fig(save_figs, 'T1_centreline');
end


%=============================T2==============================
if run_T2
    %% T2 Part 1 (A): Run the three smaller grids
    T2{1} = run_sim(50,  0.005, 1, 1.0);   % grid 50 x 10,  h = 0.1
    T2{2} = run_sim(100, 0.005, 1, 1.0);   % grid 100 x 20, h = 0.05
    T2{3} = run_sim(200, 0.005, 1, 1.0);   % grid 200 x 40, h = 0.025
    
    %% T2 Part 1 (B): Run the finest grid (slow)
    T2{4} = run_sim(400, 0.005, 1, 1.0);   % grid 400 x 80, h = 0.0125
    
    %% T2 Part 2: Relative difference between successive grids (equation 14)
    E_grid = zeros(3,1);   % relative difference (%) for each grid pair
    h_pair = zeros(3,1);   % grid spacing of the FINER grid in each pair
    
    for k = 1:3
        
        % Centreline profile at t* = 0.25 on the coarser grid
        C_coarse = T2{k}.C_025(T2{k}.j_mid, :);
        
        % Centreline profile on the finer grid, taking every second node
        % so it lines up with the coarse grid's x positions
        C_fine = T2{k+1}.C_025(T2{k+1}.j_mid, 1:2:end);
        
        % Equation (14)
        E_grid(k) = sum(abs(C_fine - C_coarse)) / sum(abs(C_fine)) * 100;
        
        % The brief asks to plot E against the finer grid's spacing
        h_pair(k) = T2{k+1}.h;
        
    end
    
    %% T2 Part 3: Grid spacing and computational time for all four grids
    
    h_grid    = zeros(4,1);   % grid spacing of each grid
    time_grid = zeros(4,1);   % run time to reach t* = 1 (seconds)
    
    for k = 1:4
        h_grid(k)    = T2{k}.h;
        time_grid(k) = T2{k}.run_time;
    end
    
    %% T2 Part 4: Display results for discussion
    disp('T2: Relative difference between successive grids')
    disp(table(h_pair, E_grid, 'VariableNames', {'h_finer', 'E_percent'}))
    
    disp('T2: Computational time for each grid')
    disp(table(h_grid, time_grid, 'VariableNames', {'h', 'run_time_s'}))
    
    %% T2 Part 5: Figures
    
    % Labels for the legends and titles
    grid_labels = {'50 \times 10', '100 \times 20', '200 \times 40', '400 \times 80'};
    line_styles = {'o-', '--', '-.', ':'};
    
    % Common colour scale for all four contour plots
    cmax = 0;
    for k = 1:4
        cmax = max(cmax, max(T2{k}.C_025(:)));
    end
    
    % Figure: concentration contours at t* = 0.25 for each grid
    figure('Name', 'T2 contours');
    tiledlayout(4, 1, 'TileSpacing', 'compact');
    for k = 1:4
        nexttile;
        contour_panel(T2{k}.x, T2{k}.y, T2{k}.C_025, cmax);
        title(sprintf('Grid %s (h^* = %g), t^* = 0.25', grid_labels{k}, T2{k}.h));
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    save_fig(save_figs, 'T2_contours');
    
    % Figure: the four centreline profiles C*(x*, 0, 0.25) on one graph
    figure('Name', 'T2 centreline profiles');
    hold on
    for k = 1:4
        plot(T2{k}.x, T2{k}.C_025(T2{k}.j_mid, :), line_styles{k}, ...
            'LineWidth', 1.2, 'MarkerSize', 4);
    end
    hold off
    xlabel('x^*');  ylabel('C^*(x^*, 0, 0.25)');
    legend(grid_labels, 'Location', 'northeast');
    grid on
    save_fig(save_figs, 'T2_centreline');
    
    % Figure: relative difference E against the finer grid spacing
    % (dashed line = first-order reference slope, for comparison)
    figure('Name', 'T2 relative difference');
    loglog(h_pair, E_grid, 'o-', 'LineWidth', 1.2);
    hold on
    loglog(h_pair, E_grid(end)*(h_pair/h_pair(end)), 'k--');
    hold off
    xlabel('h^* of the finer grid');  ylabel('E (%)');
    legend('E between successive grids', 'First-order slope', 'Location', 'northwest');
    grid on
    save_fig(save_figs, 'T2_E_vs_h');
    
    % Observed order of convergence between successive pairs
    p_obs = log(E_grid(1:2)./E_grid(2:3)) / log(2);
    fprintf('T2: observed order of convergence = %.2f, %.2f\n', p_obs);
    
    % Figure: computational time against grid spacing
    figure('Name', 'T2 computational time');
    loglog(h_grid, time_grid, 's-', 'LineWidth', 1.2);
    xlabel('h^*');  ylabel('Computational time to t^* = 1 (s)');
    grid on
    save_fig(save_figs, 'T2_time_vs_h');
end


%============================T3================================
%% T3: Time step sensitivity
if run_T3
    
    %% T3 Part 1: Run the simulation with four time steps
    % Only dt changes; the grid is the one chosen in T2.
    
    T3{1} = run_sim(Nx_chosen, 0.005,    1, 1.0);   % dt = 0.005    (200 steps)
    T3{2} = run_sim(Nx_chosen, 0.0025,   1, 1.0);   % dt = 0.0025   (400 steps)
    T3{3} = run_sim(Nx_chosen, 0.00125,  1, 1.0);   % dt = 0.00125  (800 steps)
    T3{4} = run_sim(Nx_chosen, 0.000625, 1, 1.0);   % dt = 0.000625 (1600 steps) - reference
    
    %% T3 Part 2: Relative difference against the reference time step (equation 15)
    
    dt_list = [0.005; 0.0025; 0.00125; 0.000625];
    
    % Reference centreline profile at t* = 0.25 (smallest time step)
    C_ref = T3{4}.C_025(T3{4}.j_mid, :);
    
    E_time = zeros(3,1);   % relative difference (%) for the three larger time steps
    
    for k = 1:3
        
        % Centreline profile at t* = 0.25 for this time step
        C_k = T3{k}.C_025(T3{k}.j_mid, :);
        
        % Equation (15)
        E_time(k) = sum(abs(C_k - C_ref)) / sum(abs(C_ref)) * 100;
        
    end
    
    %% T3 Part 3: Computational time for all four time steps
    
    time_dt = zeros(4,1);   % run time to reach t* = 1 (seconds)
    
    for k = 1:4
        time_dt(k) = T3{k}.run_time;
    end
    
    %% T3 Part 4: Display results for discussion
    
    disp('T3: Relative difference against the reference time step')
    disp(table(dt_list(1:3), E_time, 'VariableNames', {'dt', 'E_time_percent'}))
    
    disp('T3: Computational time for each time step')
    disp(table(dt_list, time_dt, 'VariableNames', {'dt', 'run_time_s'}))
    
    
    %% T3 Part 5: Figures
    dt_labels   = {'\Deltat^* = 0.005', '\Deltat^* = 0.0025', '\Deltat^* = 0.00125', '\Deltat^* = 0.000625'};
    line_styles = {'o-', '--', '-.', ':'};
    
    % Common colour scale for all four contour plots
    cmax = 0;
    for k = 1:4
        cmax = max(cmax, max(T3{k}.C_025(:)));
    end
    
    % Figure: concentration contours at t* = 0.25 for each time step
    figure('Name', 'T3 contours');
    tiledlayout(4, 1, 'TileSpacing', 'compact');
    for k = 1:4
        nexttile;
        contour_panel(T3{k}.x, T3{k}.y, T3{k}.C_025, cmax);
        title(sprintf('%s, t^* = 0.25', dt_labels{k}));
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    save_fig(save_figs, 'T3_contours');
    
    % Figure: the four centreline profiles on one graph
    figure('Name', 'T3 centreline profiles');
    hold on
    for k = 1:4
        plot(T3{k}.x, T3{k}.C_025(T3{k}.j_mid, :), line_styles{k}, ...
            'LineWidth', 1.2, 'MarkerSize', 3);
    end
    hold off
    xlabel('x^*');  ylabel('C^*(x^*, 0, 0.25)');
    legend(dt_labels, 'Location', 'northeast');
    grid on
    save_fig(save_figs, 'T3_centreline');
    
    % Figure: E_time against dt for the three coarser time steps
    figure('Name', 'T3 relative difference');
    loglog(dt_list(1:3), E_time, 'o-', 'LineWidth', 1.2);
    xlabel('\Deltat^*');  ylabel('E_{time} (%)');
    grid on
    save_fig(save_figs, 'T3_Etime_vs_dt');
    
    % Figure: computational time against dt for all four runs
    figure('Name', 'T3 computational time');
    loglog(dt_list, time_dt, 's-', 'LineWidth', 1.2);
    xlabel('\Deltat^*');  ylabel('Computational time to t^* = 1 (s)');
    grid on
    save_fig(save_figs, 'T3_time_vs_dt');
end


%% T4: Influence of the Peclet number
if run_T4
    %% T4 Part 1: Run Pe = 1, 5 and 10 with the grid and time step from T2 and T3
    Pe_list = [1, 5, 10];
    for k = 1:3
        T4{k} = run_sim(Nx_chosen, dt_chosen, Pe_list(k), 1.0);
    end
    
    % Snapshot names and times
    snap_names  = {'C_025', 'C_050', 'C_100'};
    snap_times  = [0.25, 0.50, 1.00];
    Pe_labels   = {'Pe = 1', 'Pe = 5', 'Pe = 10'};
    line_styles = {'-', '--', '-.'};
    
    %% T4 Part 2: Quantitative measures of the cloud for the discussion
    % peak C* on the centreline, its x* position, centroid x_c, spread sigma_x, M*/M*(0)
    
    % 2D trapezoidal weights (the grid is the same for every Pe)
    nx_T4 = numel(T4{1}.x);
    ny_T4 = numel(T4{1}.y);
    wx_T4 = ones(1, nx_T4);  wx_T4([1 nx_T4]) = 0.5;
    wy_T4 = ones(ny_T4, 1);  wy_T4([1 ny_T4]) = 0.5;
    W = wy_T4*wx_T4;                        % weight at every node, same size as C
    X = repmat(T4{1}.x(:)', ny_T4, 1);      % x* at every node
    
    n_rows = 9;
    Pe_col = zeros(n_rows,1);  t_col = zeros(n_rows,1);  C_peak = zeros(n_rows,1);
    x_peak = zeros(n_rows,1);  x_cent = zeros(n_rows,1);  sig_x  = zeros(n_rows,1);
    M_rem  = zeros(n_rows,1);
    row = 0;
    for k = 1:3
        for s = 1:3
            row = row + 1;
            C_snap = T4{k}.(snap_names{s});
            
            % Peak on the centreline and its position
            [C_peak(row), i_peak] = max(C_snap(T4{k}.j_mid, :));
            x_peak(row) = T4{k}.x(i_peak);
            
            % Centroid and streamwise spread of the cloud (2D trapezoidal rule)
            M_snap      = sum(sum(W.*C_snap));
            x_cent(row) = sum(sum(W.*C_snap.*X)) / M_snap;
            sig_x(row)  = sqrt(sum(sum(W.*C_snap.*(X - x_cent(row)).^2)) / M_snap);
            
            Pe_col(row) = Pe_list(k);
            t_col(row)  = snap_times(s);
            M_rem(row)  = T4{k}.M_frac(round(snap_times(s)/dt_chosen) + 1);
        end
    end
    disp('T4: Cloud measures (centroid and spread from the 2D trapezoidal rule)')
    disp(table(Pe_col, t_col, C_peak, x_peak, x_cent, sig_x, M_rem, ...
        'VariableNames', {'Pe', 't', 'C_peak_centreline', 'x_peak', 'x_centroid', 'sigma_x', 'M_over_M0'}))
    
    %% T4 Part 3: Figures
    
    % Common colour scale for all nine contour plots
    cmax = 0;
    for k = 1:3
        for s = 1:3
            cmax = max(cmax, max(T4{k}.(snap_names{s})(:)));
        end
    end
    
    % Figure: contours, rows = Pe, columns = time
    figure('Name', 'T4 contours');
    tiledlayout(3, 3, 'TileSpacing', 'compact');
    for k = 1:3
        for s = 1:3
            nexttile;
            contourf(T4{k}.x, T4{k}.y, T4{k}.(snap_names{s}), 30, 'LineStyle', 'none');
            caxis([0 cmax]);          % common colour scale for every panel
            axis equal tight
            xlabel('x^*');  ylabel('y^*');
            title(sprintf('%s, t^* = %.2f', Pe_labels{k}, snap_times(s)));
        end
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    
    % Figure: centreline profiles, one panel per time, three Pe on each
    figure('Name', 'T4 centreline profiles');
    tiledlayout(1, 3, 'TileSpacing', 'compact');
    for s = 1:3
        nexttile;
        hold on
        for k = 1:3
            plot(T4{k}.x, T4{k}.(snap_names{s})(T4{k}.j_mid, :), line_styles{k}, 'LineWidth', 1.2);
        end
        hold off
        xlabel('x^*');  ylabel('C^*(x^*, 0)');
        title(sprintf('t^* = %.2f', snap_times(s)));
        legend(Pe_labels, 'Location', 'northeast');
        grid on
    end
    
    % Figure: fraction of solute remaining against time
    figure('Name', 'T4 solute remaining');
    hold on
    for k = 1:3
        plot(T4{k}.t, T4{k}.M_frac, line_styles{k}, 'LineWidth', 1.5);
    end
    hold off
    xlabel('t^*');  ylabel('M^*(t^*) / M^*(0)');
    legend(Pe_labels, 'Location', 'southwest');
    ylim([0 1.05]);
    grid on
end


if run_T5
    %% T5 Part 1: Run omega = 1.0, 0.9 and 0.8 (Pe = 1, chosen grid and time step)
    omega_list = [1.0, 0.9, 0.8];
    for k = 1:3
        T5{k} = run_sim(Nx_chosen, dt_chosen, 1, omega_list(k));
    end
    
    %% T5 Part 2: Total iterations and computational time
    total_iter = zeros(3,1);
    time_omega = zeros(3,1);
    for k = 1:3
        total_iter(k) = T5{k}.total_iter;
        time_omega(k) = T5{k}.run_time;
    end
    disp('T5: Cost of each relaxation factor')
    disp(table(omega_list', total_iter, time_omega, ...
        'VariableNames', {'omega', 'total_GS_iterations', 'run_time_s'}))
    
    % Largest difference in the centreline profile compared with omega = 1
    for k = 2:3
        dC = max(abs(T5{k}.C_025(T5{k}.j_mid, :) - T5{1}.C_025(T5{1}.j_mid, :)));
        fprintf('T5: max |C*(omega = %.1f) - C*(omega = 1.0)| on the centreline = %.2e\n', omega_list(k), dC);
    end
    
    %% T5 Part 3: Figures
    omega_labels = {'\omega = 1.0', '\omega = 0.9', '\omega = 0.8'};
    line_styles  = {'-', '--', '-.'};
    
    % Common colour scale for the three contour plots
    cmax = 0;
    for k = 1:3
        cmax = max(cmax, max(T5{k}.C_025(:)));
    end
    
    % Figure: contours at t* = 0.25 for each relaxation factor
    figure('Name', 'T5 contours');
    tiledlayout(3, 1, 'TileSpacing', 'compact');
    for k = 1:3
        nexttile;
        contour_panel(T5{k}.x, T5{k}.y, T5{k}.C_025, cmax);
        title(sprintf('%s, t^* = 0.25', omega_labels{k}));
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    save_fig(save_figs, 'T5_contours');
    
    % Figure: the three centreline profiles on one graph
    figure('Name', 'T5 centreline profiles');
    hold on
    for k = 1:3
        plot(T5{k}.x, T5{k}.C_025(T5{k}.j_mid, :), line_styles{k}, 'LineWidth', 1.2);
    end
    hold off
    xlabel('x^*');  ylabel('C^*(x^*, 0, 0.25)');
    legend(omega_labels, 'Location', 'northeast');
    grid on
    save_fig(save_figs, 'T5_centreline');
    
    % Figure: Gauss-Seidel iterations per time step against time
    figure('Name', 'T5 iterations per step');
    hold on
    for k = 1:3
        plot(T5{k}.t(2:end), T5{k}.iter_count, line_styles{k}, 'LineWidth', 1.2);
    end
    hold off
    xlabel('t^*');  ylabel('Gauss-Seidel iterations per time step');
    legend(omega_labels, 'Location', 'northeast');
    grid on
    save_fig(save_figs, 'T5_iterations');
end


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

% Keep a copy of the initial condition for plotting
C_000 = C;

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
    
    % Print progress every 10% of the run
    if mod(n, max(1, round(nt/10))) == 0
        fprintf('  Nx = %d, dt = %g, Pe = %g, omega = %g: %3.0f%% done\n', ...
            Nx, dt, Pe, omega, 100*n/nt);
    end
    
end

run_time = toc;   % stop the timer

%% Pack the results into a structure
res.x          = x;
res.y          = y;
res.h          = h;
res.j_mid      = j_mid;
res.t          = t;
res.C_000      = C_000;
res.C_025      = C_025;
res.C_050      = C_050;
res.C_100      = C_100;
res.M_frac     = M_frac;
res.iter_count = iter_count;
res.total_iter = sum(iter_count);
res.run_time   = run_time;
end


function contour_panel(x, y, C, cmax)
% CONTOUR_PANEL  Filled contour of one concentration field on a fixed colour scale
contourf(x, y, C, 30, 'LineStyle', 'none');
axis equal tight
caxis([0 cmax]);          % common colour scale for every panel in a figure
xlabel('x^*');  ylabel('y^*');
end

function [x_c, sigma_x] = cloud_stats(x, y, C)
% CLOUD_STATS  Centroid and streamwise spread of the cloud (2D trapezoidal rule)
nx = numel(x);  ny = numel(y);
wx = ones(1,nx);  wx([1 nx]) = 0.5;
wy = ones(ny,1);  wy([1 ny]) = 0.5;
W  = wy*wx;                           % 2D trapezoidal weights, same size as C
X  = repmat(x(:)', ny, 1);            % x* at every node
M  = sum(sum(W.*C));
x_c     = sum(sum(W.*C.*X)) / M;
sigma_x = sqrt(sum(sum(W.*C.*(X - x_c).^2)) / M);
end

function save_fig(save_figs, name)
% SAVE_FIG  Save the current figure as a PNG for the report when save_figs is true
if save_figs
    exportgraphics(gcf, [name '.png'], 'Resolution', 300);
end
end
