clear;clc;close all;
set(groot, 'DefaultFigureColormap', turbo(256), 'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 18, 'DefaultTextFontName', 'Times New Roman', 'DefaultLegendFontName', 'Times New Roman', 'DefaultColorbarFontName', 'Times New Roman')
% CHEN40451 Courseowkr
% Group members in Group 2:
% Elias Rice - 11409169
% Miram Mohammed - 11364502
% Stanislav Valev - 11307044
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The indexing of each node is as following:
% y direction - North and South of the centerline
% x direction: axis parallel to the flow, From the West to the East
%  j=ny    _______________________________________________ upper wall
%  j=ny-1 |_______|_______|_______|_______|_______|_______|
%    .    |_______|_______|_______|_______|_______|_______|
%  j=mid  |- - - -|- - - -|- - - -|- - - -|- - - -|- - - -|centreline
%    .    |_______|_______|_______|_______|_______|_______|
%  j=2    |_______|_______|_______|_______|_______|_______|
%  j=1    |_______|_______|_______|_______|_______|_______|lower wall
%       i=1      i=2     i=3   .......  i=nx-2  i=nx-1   i=nx
%     (inlet)                                          (outlet)
% ghost nodes are on the boundaries of the North, East and South Walls
%
% main function - run_sim(Nx, dt, Pe, omega, wall)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Choose which tasks to run, set the task to 'true' or 'false'
run_T1 = false;
run_T2 = false;
run_T3 = false;
run_T4 = false;
run_T5 = true;
run_T6 = false;

% Choices from T2 and T3 (set these by hand once decided)
Nx_chosen = 200; % filled in after T2
dt_chosen = 0.00125; % filled in after T3

%=============================T1==============================
if run_T1
    %% T1: Pe = 1, 50 x 10 grid, dt = 0.005, omega = 1
    %getting data to visualise the evolution of the cloud
    
    res = run_sim(50, 0.005, 1, 1.0);
    
    fprintf('Run time = %.3f s\n', res.run_time);
    fprintf('Mass remaining = %.4f\n', res.M_frac(end));
    fprintf('Peak at t=0.25 = %.4f\n', max(res.C_025(:)));
    
    % Snapshot names and times
    snap_names  = {'C_000', 'C_005','C_025', 'C_050', 'C_100'};
    snap_times  = [0, 0.05, 0.25, 0.50, 1.00];
    line_styles = {'-','-', '-', '-', '-'};
    n_snap = numel(snap_names);
    
    %% Figure 0: full evolution
    
    %fig1 = figure('Name', 'T1 cloud evolution', 'Position', [50 50 900 1100]);
    fig1 = figure('Name', 'T1 cloud evolution', 'Units', 'centimeters', 'Position', [2 2 16 20]);
    tl = tiledlayout(n_snap, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for s = 1:n_snap
        C_s  = res.(snap_names{s});
        C_pk = max(C_s(:)); % peak at this time
        nexttile;
        contourf(res.x, res.y, C_s/C_pk, linspace(0, 1, 21), 'LineStyle', 'none');
        caxis([0 1]);
        axis equal;  axis([0 5 -0.5 0.5]);
        title(sprintf('t^* = %.2f,  peak C^* = %.3g', snap_times(s), C_pk));
    end
    xlabel(tl, 'x^*');  ylabel(tl, 'y^*');
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^* / C^*_{max}(t^*)';
    exportgraphics(fig1, 'T1_cloud_evolution.png', 'Resolution', 200);
    
    %% T1 Figure 1: initial condition at t* = 0 (compare with Figure 1 of the brief)
    figure('Name', 'T1 initial condition', 'Position', [100 100 800 250]);
    contourf(res.x, res.y, res.C_000, linspace(0, 1, 21), 'LineStyle', 'none');
    axis equal
    axis([0 5 -0.5 0.5]);
    caxis([0 1]);
    cb = colorbar;  cb.Label.String = 'C^*';
    xlabel('x^*');  ylabel('y^*');
    title('Initial concentration, t^* = 0 (50 x 10 grid)');
    print('T1_initial_condition.png', '-dpng', '-r200');
    
    %% T1 Figure 2: contours at t* = 0.25, 0.50 and 1.00 (same colour scale)
    C_max = 0;
    for s = 2:4
        C_max = max(C_max, max(res.(snap_names{s})(:)));
    end
    levels = linspace(0, C_max, 21);
    
    figure('Name', 'T1 base case contours', 'Position', [100 100 800 600]);
    for s = 2:4
        subplot(3, 1, s-1);
        contourf(res.x, res.y, res.(snap_names{s}), levels, 'LineStyle', 'none');
        axis equal
        axis([0 5 -0.5 0.5]);
        caxis([0 C_max]);
        cb = colorbar;  cb.Label.String = 'C^*';
        ylabel('y^*');
        title(sprintf('Pe = 1, t^* = %.2f', snap_times(s)));
    end
    xlabel('x^*');
    print('T1_base_case_contours.png', '-dpng', '-r200');
    
    %% T1 Figure 3: centreline profiles at t* = 0, 0.05, 0.25, 0.50 and 1.00
    fig3 = figure('Name', 'T1 centreline profiles');
    labels = cell(n_snap, 1)
    hold on
    %labels = cell(4, 1);
    for s = 1:n_snap
        % semilogy(res.x, res.(snap_names{s})(res.j_mid, :), 'LineWidth', 1.5);
        % hold on
        % labels{s} = sprintf('t^* = %.2f', snap_times(s));
        plot(res.x, res.(snap_names{s})(res.j_mid, :), line_styles{s}, 'LineWidth', 1.5);
        labels{s} = sprintf('t^* = %.2f', snap_times(s));
    end
    hold off
    grid on
    ylim([0 1]);
    xlabel('x^*');
    ylabel('C^*(x^*, 0)');
    legend(labels, 'Location', 'northeast');
    legend boxoff
    %title('Centreline concentration (Pe = 1, 50 x 10)');
    exportgraphics(fig3, 'T1_centreline.png', 'Resolution', 200);
    
    %% T1 Figure 4: fraction of solute remaining against time
    figure('Name', 'T1 solute remaining');
    plot(res.t, res.M_frac, 'LineWidth', 1.5);
    grid on
    xlabel('t^*');  ylabel('M^*(t^*) / M^*(0)');
    ylim([0 1.05]);
    title('Fraction of solute remaining (Pe = 1, 50 x 10)');
    print('T1_mass.png', '-dpng', '-r200');
end

%=============================T2==============================
%% T2: Spatial grid convergence
if run_T2
    % Run the solver on four grids. Each grid has half the spacing of the one before it. Pe = 1, dt* = 0.005 and omega = 1 stay fixed, so the only thing that changes is the grid.
    % Then:
    % 1) compare the centreline concentration at t* = 0.25 on each pair of grids using equation (14)
    % 2) record how long each run takes to reach t* = 1
    
    % Specify the grids (number of intervals in x; run_sim sets Ny = Nx/5)
    Nx_list = [50 100 200 400];
    n_grids = length(Nx_list);
    
    % Specify the settings that stay fixed in this task
    dt_T2    = 0.005;
    Pe_T2    = 1;
    omega_T2 = 1.0;
    
    % MATLAB compiles run_sim the first time it is called, which makes the first run look slower than it is. If T1 has not already called run_sim, do one short warm-up call so the timings below are fair.
    if ~run_T1
        fprintf('\nT2: warm-up call (not timed) ...\n');
        run_sim(50, dt_T2, Pe_T2, omega_T2);
    end
    
    % Preallocate arrays to store the results from each grid
    h_T2 = zeros(n_grids, 1);% grid spacing h*
    time_T2 = zeros(n_grids, 1); % run time to t* = 1 (s)
    iter_T2 = zeros(n_grids, 1); % total Gauss-Seidel iterations
    x_T2 = cell(n_grids, 1); % x* of each node
    y_T2 = cell(n_grids, 1); % y* of each node
    C025_T2 = cell(n_grids, 1); % whole concentration field at t* = 0.25
    centre_T2 = cell(n_grids, 1); % centreline concentration at t* = 0.25
    
    %% T2 Part 1: Run the solver on each grid
    for g = 1:n_grids
        fprintf('\nT2: running the %d x %d grid ...\n', Nx_list(g), Nx_list(g)/5);
        res_g = run_sim(Nx_list(g), dt_T2, Pe_T2, omega_T2);
        % Store what is needed from this run
        h_T2(g) = res_g.h;
        time_T2(g) = res_g.run_time;
        iter_T2(g) = res_g.total_iter;
        x_T2{g} = res_g.x;
        y_T2{g} = res_g.y;
        C025_T2{g} = res_g.C_025;
        centre_T2{g} = res_g.C_025(res_g.j_mid, :); % row j_mid is the centreline y* = 0
        fprintf('run finished in %.2f s (%d Gauss-Seidel iterations)\n', time_T2(g), iter_T2(g));
    end
    
    %% T2 Part 2: Relative difference between successive grids, equation (14)
    % The finer grid has twice as many intervals, so every second fine node sits exactly on top of a coarse node. E is calculated at those shared nodes only, so no interpolation is needed.
    E_T2 = zeros(n_grids-1, 1);
    h_fine_T2 = zeros(n_grids-1, 1);
    
    for g = 1:n_grids-1
        coarse = centre_T2{g}; % coarser grid: every node
        fine = centre_T2{g+1}(1:2:end); % finer grid: only the shared nodes
        E_T2(g) = sum(abs(fine - coarse)) / sum(abs(fine)) * 100;
        h_fine_T2(g) = h_T2(g+1);
    end
    
    %% T2 Part 3: Print the results
    fprintf('\n------------------- T2 results -------------------\n');
    fprintf(' Grid        h*       Run time (s)   GS iterations\n');
    for g = 1:n_grids
        fprintf(' %3d x %-3d   %.4f   %10.2f    %12d\n', Nx_list(g), Nx_list(g)/5, h_T2(g), time_T2(g), iter_T2(g));
    end
    
    fprintf('\n Grid pair                E (%%)\n');
    for g = 1:n_grids-1
        fprintf(' %3d x %-3d -> %3d x %-3d    %6.3f\n', Nx_list(g), Nx_list(g)/5, Nx_list(g+1), Nx_list(g+1)/5, E_T2(g));
    end
    
    % Observed order of accuracy: halving h divides E by 2^p
    fprintf('\n Observed order p = log2(E_coarse/E_fine):');
    for g = 1:n_grids-2
        fprintf('  %.2f', log2(E_T2(g)/E_T2(g+1)));
    end
    fprintf('\n');
    
    %% T2 Part 4: Suggested grid for T3 to T6
    % Rule: the coarsest grid whose E against the next finer grid is below 2 %. This only prints a suggestion. Nx_chosen at the top of the file is still set by hand, so T3 to T6 do not change without you knowing.
    E_limit    = 2;
    g_suggest  = find(E_T2 < E_limit, 1);
    if isempty(g_suggest)
        g_suggest = n_grids; % no grid passes the rule: use the finest
    end
    Nx_suggest = Nx_list(g_suggest);
    
    fprintf('\n Suggested grid for T3-T6: %d x %d (E below %g %%)\n', Nx_suggest, Nx_suggest/5, E_limit);
    if Nx_suggest ~= Nx_chosen
        fprintf(' NOTE: Nx_chosen at the top of the file is %d. Update it if you agree with the suggestion.\n', Nx_chosen);
    end
    
    %% T2 Figure 1: contour plots at t* = 0.25 on every grid (same colour scale)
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
    
    %% T2 Figure 2: centreline concentration at t* = 0.25 on every grid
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
    
    %% T2 Figure 3: E against the grid spacing of the finer grid (log-log)
    % The reference lines show first-order (slope 1) and second-order (slope 2)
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
    
    %% T2 Figure 4: run time against grid spacing (log-log)
    figure('Name', 'T2 run time');
    loglog(h_T2, time_T2, 's-', 'LineWidth', 1.5);
    grid on
    xlabel('h^*');
    ylabel('Run time to t^* = 1 (s)');
    title('Computational time');
    print('T2_run_time.png', '-dpng', '-r200');
end


%============================T3================================

%% T3: Time step sensitivity
if run_T3
    
    %% T3 Part 1: Run the simulation with four time steps
    % Only dt changes; the grid is the one chosen in T2.
    T3{1} = run_sim(Nx_chosen, 0.005, 1, 1.0); % dt = 0.005    (200 steps)
    T3{2} = run_sim(Nx_chosen, 0.0025, 1, 1.0); % dt = 0.0025   (400 steps)
    T3{3} = run_sim(Nx_chosen, 0.00125, 1, 1.0); % dt = 0.00125  (800 steps)
    T3{4} = run_sim(Nx_chosen, 0.000625, 1, 1.0); % dt = 0.000625 (1600 steps) - reference
    
    %% T3 Part 2: Relative difference against the reference time step (equation 15)
    dt_list = [0.005; 0.0025; 0.00125; 0.000625];
    
    % Reference centreline profile at t* = 0.25 (smallest time step)
    C_ref = T3{4}.C_025(T3{4}.j_mid, :);
    E_time = zeros(3,1); % relative difference (%) for the three larger time steps
    
    for k = 1:3
        % Centreline profile at t* = 0.25 for this time step
        C_k = T3{k}.C_025(T3{k}.j_mid, :);
        % Equation (15)
        E_time(k) = sum(abs(C_k - C_ref)) / sum(abs(C_ref)) * 100;
    end
    
    %% T3 Part 3: Computational time for all four time steps
    time_dt = zeros(4,1); % run time to reach t* = 1 (seconds)
    
    for k = 1:4
        time_dt(k) = T3{k}.run_time;
    end
    
    %% T3 Part 4: Display results for discussion
    disp('T3: Relative difference against the reference time step')
    disp(table(dt_list(1:3), E_time, 'VariableNames', {'dt', 'E_time_percent'}))
    disp('T3: Computational time for each time step')
    disp(table(dt_list, time_dt, 'VariableNames', {'dt', 'run_time_s'}))
    
    
    %% T3 Figure 1: contour plots at t* = 0.25 for every time step (same colour scale)
    C_max = 0;
    for k = 1:4
        C_max = max(C_max, max(T3{k}.C_025(:)));
    end
    levels = linspace(0, C_max, 21);
    
    fig1 = figure('Name', 'T3 contours', 'Position', [100 100 800 750]);
    for k = 1:4
        subplot(4, 1, k);
        contourf(T3{k}.x, T3{k}.y, T3{k}.C_025, levels, 'LineStyle', 'none');
        axis equal
        axis([0 5 -0.5 0.5]);
        caxis([0 C_max]);
        colorbar;
        ylabel('y^*');
        title(sprintf('\\Deltat^* = %g, t^* = 0.25', dt_list(k)));
    end
    xlabel('x^*');
    % print('T3_contours.png', '-dpng', '-r200');
    exportgraphics(fig1, 'T3_contours.png','Resolution', 200);
    
    %% T3 Figure 2: centreline concentration at t* = 0.25 for every time step
    
    fig2 = figure('Name', 'T3 centreline');
    hold on
    labels = cell(4, 1);
    for k = 1:4
        plot(T3{k}.x, T3{k}.C_025(T3{k}.j_mid, :), 'LineWidth', 1.5);
        labels{k} = sprintf('\\Deltat^* = %g', dt_list(k));
    end
    hold off
    grid on
    xlabel('x^*');
    ylabel('C^*(x^*, 0, 0.25)');
    legend(labels);
    title(sprintf('Centreline concentration at t^* = 0.25 (Pe = 1, %d x %d)', Nx_chosen, Nx_chosen/5));
    % print('T3_centreline.png', '-dpng', '-r200');
    exportgraphics(fig2, 'T3_centreline.png','Resolution', 200);
    
    %% T3 Figure 3: E_time against dt* (log-log)
    % The dashed line has slope 1 - for comapring the log log plot:
    fig3 = figure('Name', 'T3 E_time against dt');
    loglog(dt_list(1:3), E_time, 'o-', 'LineWidth', 1.5);
    hold on
    loglog(dt_list(1:3), E_time(1)*dt_list(1:3)/dt_list(1), 'k--');
    hold off
    grid on
    xlabel('\Deltat^*');
    ylabel('E_{time} (%)');
    legend('E_{time}', 'slope 1', 'Location', 'northwest');
    title('Difference from \Deltat^*_{ref} = 0.000625');
    % print('T3_Etime_vs_dt.png', '-dpng', '-r200');
    exportgraphics(fig3, 'T3_Etime_vs_dt.png','Resolution', 200);
    
    %% T3 Figure 3.1: E_time against dt*
    fig = figure('Name', 'T3 E_time against dt', 'Position', [100 100 700 450]);
    plot(dt_list(1:3), E_time, 'o-', 'LineWidth', 1.5, 'MarkerSize', 7);
    grid on
    xticks(sort(dt_list(1:3)));          % ticks only at 0.00125, 0.0025, 0.005
    ax = gca;  ax.XAxis.Exponent = 0;    % show 0.0025, not 2.5 x 10^-3
    xlabel('\Deltat^*');
    ylabel('E_{time} (%)');
    ylim([0 0.8]);
    
    % Write the value next to each point
    for k = 1:3
        text(dt_list(k), E_time(k) + 0.04, sprintf('%.2f %%', E_time(k)), ...
            'HorizontalAlignment', 'center');
    end
    
    exportgraphics(fig, 'T3_Etime_vs_dt.png', 'Resolution', 200);
    
    %% T3 Figure 4: run time against dt* (log-log)
    
    fig4 = figure('Name', 'T3 run time');
    plot(dt_list, time_dt, 's-', 'LineWidth', 1.5);
    grid on
    xlabel('\Deltat^*');
    ylabel('Run time to t^* = 1 (s)');
    ylim([0 3.8]);
    title('Computational time');
    exportgraphics(fig4, 'T3_run_time.png', 'Resolution', 200);
    
end


%=============================T4==============================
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
    
    % ---------- Figure: contours, rows = Pe, columns = time ----------
    % Common colour scale for all nine contour plots
    cmax = 0;
    for k = 1:3
        for s = 1:3
            cmax = max(cmax, max(T4{k}.(snap_names{s})(:)));
        end
    end
    levels = linspace(0, cmax, 21);   % identical contour levels in every panel
    
    % Panel letters run down each column: (a)-(c) t* = 0.25, (d)-(f) t* = 0.5,
    % (g)-(i) t* = 1.0. Layout unchanged: rows = Pe, columns = time.
    panel_letters = 'abcdefghi';
    fs = 14;                         % font size for axes and titles
    
    figure('Name', 'T4 contours', 'Position', [100 100 1600 800]);
    tiledlayout(3, 3, 'TileSpacing', 'compact');
    for k = 1:3
        for s = 1:3
            nexttile;
            contourf(T4{k}.x, T4{k}.y, T4{k}.(snap_names{s}), levels, 'LineStyle', 'none');
            caxis([0 cmax]);          % common colour scale for every panel
            axis equal tight
            xlabel('x^*');  ylabel('y^*');
            letter = panel_letters((s-1)*3 + k);
            title(sprintf('(%s) %s, t^* = %.2f', letter, Pe_labels{k}, snap_times(s)));
            set(gca, 'FontSize', fs);
        end
    end
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'C^*';
    cb.FontSize = fs;  cb.Label.FontSize = fs + 2;
    print('T4_contours.png', '-dpng', '-r200');
    
    
    % ---------- Figure: centreline profiles (stacked, shared axes) ----------
    % Common y-axis limit: the largest centreline value in any panel
    y_top = 0;
    for k = 1:3
        for s = 1:3
            y_top = max(y_top, max(T4{k}.(snap_names{s})(T4{k}.j_mid, :)));
        end
    end
    y_top = 1.1*y_top;   % 10% headroom above the highest peak
    
    figure('Name', 'T4 centreline profiles', 'Position', [100 100 1000 850]);
    tiledlayout(3, 1, 'TileSpacing', 'compact');
    for s = 1:3
        nexttile;
        hold on
        for k = 1:3
            plot(T4{k}.x, T4{k}.(snap_names{s})(T4{k}.j_mid, :), line_styles{k}, 'LineWidth', 2);
        end
        hold off
        grid on
        xlim([0 5]);
        ylim([0 y_top]);
        ylabel('C^*(x^*, 0)');
        title(sprintf('(%s) t^* = %.2f', panel_letters(s), snap_times(s)));
        set(gca, 'FontSize', fs);
    end
    xlabel('x^*');
    lgd = legend(Pe_labels);
    lgd.Layout.Tile = 'east';            % one legend, outside the plots
    lgd.FontSize = fs;
    print('T4_centreline.png', '-dpng', '-r200');
    
    
    % ---------- Figure: fraction of solute remaining against time ----------
    figure('Name', 'T4 solute remaining');
    hold on
    for k = 1:3
        plot(T4{k}.t, T4{k}.M_frac, line_styles{k}, 'LineWidth', 2);
    end
    hold off
    xlabel('t^*');  ylabel('M^*(t^*) / M^*(0)');
    legend(Pe_labels, 'Location', 'southwest');
    ylim([0 1.05]);
    grid on
    set(gca, 'FontSize', fs);
    print('T4_mass.png', '-dpng', '-r200');
end


%% T5
%=============================T5==============================
if run_T5
    %% T5: Influence of the relaxation factor
    % Pe = 1, chosen grid and time step. Only omega changes.
    omega_list = [1.0, 0.9, 0.8];
    n_omega    = length(omega_list);
    
    %% T5 Part 1: Run omega = 1.0, 0.9 and 0.8
    T5 = cell(n_omega, 1);
    for k = 1:n_omega
        fprintf('\nT5: running omega = %.1f ...\n', omega_list(k));
        T5{k} = run_sim(Nx_chosen, dt_chosen, 1, omega_list(k));
    end
    
    %% T5 Part 2: Total iterations and computational time
    total_iter = zeros(n_omega, 1);
    time_omega = zeros(n_omega, 1);
    for k = 1:n_omega
        total_iter(k) = T5{k}.total_iter;
        time_omega(k) = T5{k}.run_time;
    end
    disp('T5: Cost of each relaxation factor')
    disp(table(omega_list', total_iter, time_omega, 'VariableNames', {'omega', 'total_GS_iterations', 'run_time_s'}))
    
    %% T5 Part 3: Does omega change the answer? Compare with omega = 1
    % Largest difference and equation (15)-style relative difference on the centreline at t* = 0.25
    C_ref_T5 = T5{1}.C_025(T5{1}.j_mid, :);
    for k = 2:n_omega
        C_k = T5{k}.C_025(T5{k}.j_mid, :);
        dC = max(abs(C_k - C_ref_T5));
        E_w = sum(abs(C_k - C_ref_T5)) / sum(abs(C_ref_T5)) * 100;
        fprintf('T5: omega = %.1f vs 1.0: max |dC*| = %.2e, relative difference = %.2e %%\n', omega_list(k), dC, E_w);
    end
    
    %% T5 Figures
    omega_labels = cell(n_omega, 1);
    for k = 1:n_omega
        omega_labels{k} = sprintf('\\omega = %.1f', omega_list(k));
    end
    line_styles = {'-', '--', '-.'};
    
    %% T5 Figure 1: contours at t* = 0.25 for each omega (same colour scale)
    C_max = 0;
    for k = 1:n_omega
        C_max = max(C_max, max(T5{k}.C_025(:)));
    end
    levels = linspace(0, C_max, 21);
    
    figure('Name', 'T5 contours', 'Position', [100 100 800 600]);
    for k = 1:n_omega
        subplot(n_omega, 1, k);
        contourf(T5{k}.x, T5{k}.y, T5{k}.C_025, levels, 'LineStyle', 'none');
        axis equal
        axis([0 5 -0.5 0.5]);
        caxis([0 C_max]);
        cb = colorbar;  cb.Label.String = 'C^*';
        ylabel('y^*');
        title(sprintf('%s, t^* = 0.25', omega_labels{k}));
    end
    xlabel('x^*');
    print('T5_contours.png', '-dpng', '-r200');
    
    %% T5 Figure 2: centreline profiles at t* = 0.25
    figure('Name', 'T5 centreline profiles');
    hold on
    for k = 1:n_omega
        plot(T5{k}.x, T5{k}.C_025(T5{k}.j_mid, :), line_styles{k}, 'LineWidth', 1.5);
    end
    hold off
    grid on
    xlabel('x^*');  ylabel('C^*(x^*, 0, 0.25)');
    legend(omega_labels, 'Location', 'northeast');
    title(sprintf('Centreline concentration at t^* = 0.25 (Pe = 1, %d x %d)', Nx_chosen, Nx_chosen/5));
    print('T5_centreline.png', '-dpng', '-r200');
    
    %% T5 Figure 3: Gauss-Seidel iterations per time step against time
    figure('Name', 'T5 iterations per step');
    hold on
    for k = 1:n_omega
        plot(T5{k}.t(2:end), T5{k}.iter_count, line_styles{k}, 'LineWidth', 1.5);
    end
    hold off
    grid on
    xlabel('t^*');  ylabel('Gauss-Seidel iterations per time step');
    legend(omega_labels, 'Location', 'northeast');
    title('Iterations needed to converge each time step');
    print('T5_iterations.png', '-dpng', '-r200');
    
    %% T5 Figure 4: total iterations and run time against omega
    figure('Name', 'T5 cost');
    yyaxis left
    plot(omega_list, total_iter, 'o-', 'LineWidth', 1.5);
    ylabel('Total Gauss-Seidel iterations');
    yyaxis right
    plot(omega_list, time_omega, 's--', 'LineWidth', 1.5);
    ylabel('Run time to t^* = 1 (s)');
    grid on
    xlabel('\omega');
    title('Cost of each relaxation factor');
    print('T5_cost.png', '-dpng', '-r200');
end


%==============================T6==============================
%% T6: Treatment of Neumann boundary conditions
if run_T6
    
    % Two grids x three wall treatments. Only the grid and wall method change.
    % Rows: grid (1 = 50 x 10, 2 = chosen grid)
    % Columns: wall method (1 = wall1, 2 = wall2, 3 = wall3)
    
    T6{1,1} = run_sim(50,        dt_chosen, 1, 1.0, 'wall1');
    T6{1,2} = run_sim(50,        dt_chosen, 1, 1.0, 'wall2');
    T6{1,3} = run_sim(50,        dt_chosen, 1, 1.0, 'wall3');
    
    T6{2,1} = run_sim(Nx_chosen, dt_chosen, 1, 1.0, 'wall1');
    T6{2,2} = run_sim(Nx_chosen, dt_chosen, 1, 1.0, 'wall2');
    T6{2,3} = run_sim(Nx_chosen, dt_chosen, 1, 1.0, 'wall3');
    
    % ---------- Display results ----------
    grid_name = {'50 x 10', 'chosen grid'};
    
    for g = 1:2
        fprintf('\nT6: %s\n', grid_name{g});
        fprintf('method   run time (s)   M/M0 at t = 1\n');
        for w = 1:3
            fprintf('wall%d   %12.3f   %13.4f\n', ...
                w, T6{g,w}.run_time, T6{g,w}.M_frac(end));
        end
    end
    % ==================== T6 PLOTS ====================
    
    method_name = {'Ghost node, 1st order, C_G = C_P (T1)', ...
        'Ghost node, 2nd order, C_G = C_S (Alt. 1)', ...
        'Direct, 1st order, C_P = C_S (Alt. 2)'};
    panel_letters = 'abcdefgh';
    line_style  = {'-', '--', ':'};
    grid_label  = {'50 \times 10', sprintf('%d \\times %d', Nx_chosen, Nx_chosen/5)};
    
    
    % ---------- Figure A: centreline and wall profiles ----------
    % Rows: grid (50 x 10, chosen grid)
    % Columns: centreline t=0.25, centreline t=1.0, wall t=0.25, wall t=1.0
    
    figure('Name', 'T6 profiles', 'Position', [100 100 1400 680]);
    
    col_title = {'Centreline, t^* = 0.25', 'Centreline, t^* = 1.0', ...
        'Wall, t^* = 0.25',       'Wall, t^* = 1.0'};
    
    for g = 1:2              % loop over grids
        for c = 1:4          % loop over the four panels in this row
            
            subplot(2, 4, (g-1)*4 + c);
            hold on;
            
            for w = 1:3      % one curve per wall method
                
                r = T6{g,w};
                
                % Pick the profile for this panel
                if c == 1
                    profile = r.C_025(r.j_mid, :);   % centreline, t = 0.25
                elseif c == 2
                    profile = r.C_100(r.j_mid, :);   % centreline, t = 1.0
                elseif c == 3
                    profile = r.C_025(1, :);         % bottom wall, t = 0.25
                else
                    profile = r.C_100(1, :);         % bottom wall, t = 1.0
                end
                
                plot(r.x, profile, line_style{w}, 'LineWidth', 1.5);
                
            end
            
            hold off;
            grid on;
            xlim([0 5]);
            xlabel('x^*');
            ylabel('C^*');
            title(sprintf('(%s) %s: %s', panel_letters((g-1)*4 + c), grid_label{g}, col_title{c}));
            
            if g == 2 && c == 1
                lgdA = legend(method_name, 'Orientation', 'horizontal');
                lgdA.Position(1:2) = [0.18 0.005];   % below the panels
            end
            
        end
    end
    
    % Use the same y-axis limits in each column so the two grids compare directly
    for c = 1:4
        ax1 = subplot(2, 4, c);
        ax2 = subplot(2, 4, 4 + c);
        y_top = max([ax1.YLim(2), ax2.YLim(2)]);
        ylim(ax1, [0 y_top]);
        ylim(ax2, [0 y_top]);
    end
    
    print('T6_profiles.png', '-dpng', '-r200');
    
    % ---------- Figure B: fraction of solute remaining ----------
    % The y-axis top is set from the data so any rise above 1 (mass created
    % by wall3) is visible. The dotted line marks M/M0 = 1.
    
    figure('Name', 'T6 mass', 'Position', [100 100 1000 420]);
    tiledlayout(1, 2, 'TileSpacing', 'compact');
    
    for g = 1:2
        nexttile;
        hold on;
        for w = 1:3
            plot(T6{g,w}.t, T6{g,w}.M_frac, line_style{w}, 'LineWidth', 1.5);
        end
        yline(1, 'k:', 'HandleVisibility', 'off');   % reference line at M/M0 = 1
        hold off;
        grid on;
        
        % Top of the y-axis from the data, so any peak above 1 is shown
        M_top = 1;
        for w = 1:3
            M_top = max(M_top, max(T6{g,w}.M_frac));
        end
        ylim([0.5 M_top + 0.02]);
        xlim([0 1]);
        
        xlabel('t^*');
        ylabel('M^*(t^*) / M^*(0)');
        title(sprintf('(%s) %s', panel_letters(g), grid_label{g}));
        set(gca, 'FontSize', 11);
    end
    
    lgd = legend(method_name);
    lgd.Layout.Tile = 'south';           % one legend underneath both panels
    lgd.Orientation = 'horizontal';
    
    print('T6_mass.png', '-dpng', '-r200');
    
    
    % ---------- Table: cost and mass for each run ----------
    
    fprintf('\nT6 summary\n');
    fprintf('%-12s %-44s %12s %16s %14s\n', 'Grid', 'Method', 'Run time (s)', 'GS iterations', 'M/M0 at t=1');
    
    grid_text = {'50 x 10', sprintf('%d x %d', Nx_chosen, Nx_chosen/5)};
    
    for g = 1:2
        for w = 1:3
            fprintf('%-12s %-44s %12.3f %16d %14.4f\n', ...
                grid_text{g}, method_name{w}, ...
                T6{g,w}.run_time, T6{g,w}.total_iter, T6{g,w}.M_frac(end));
        end
    end
    
    
    % Peak of M/M0 for each run (values above 1 mean mass was created)
    fprintf('\nT6: Peak M/M0 reached during each run\n');
    for g = 1:2
        for w = 1:3
            fprintf('%-10s wall%d: max M/M0 = %.4f\n', grid_text{g}, w, max(T6{g,w}.M_frac));
        end
    end
end

%% ===================== Local functions =====================
function res = run_sim(Nx, dt, Pe, omega, wall)
% RUN_SIM  Solves the 2D transient advection-diffusion equation using fully implicit backward Euler and Gauss-Seidel.
% Inputs:
% Nx - number of intervals in x (Ny = Nx/5)
% dt - dimensionless time step
% Pe - Peclet number
% omega - relaxation factor
% wall - wall treatment (optional, default 'wall1')
% Output:
% res - structure containing the results
% Wall treatment:
% 'wall1' = T1 ghost (default)
% 'wall2' = second-order central ghost (Alternative 1)
% 'wall3' = direct zero gradient (Alternative 2)

if nargin < 5
    wall = 'wall1';
end

% Convert the wall option to a number once (faster than strcmp in the loop)
% 'wall1' -> 1, 'wall2' -> 2, 'wall3' -> 3
wall_id = str2double(wall(end));

%% necessary parameters
% Specify the dimensionless length and width of the channel
Lx = 5;
Ly = 1;
% Number of intervals in y chosen so the cells are square
Ny = Nx/5;
% Compute the number of nodes in x and y directions
nx = Nx + 1;
ny = Ny + 1;
%  grid spacing (square cells, dx = dy = h)
h = Lx/Nx;
% Specify the final time and compute the number of time steps
t_end = 1.0;
nt = round(t_end/dt);
% Specify the convergence tolerance
tol = 1e-6;

%% grid and the velocity profile
% Calculate the position of each node in the x and y directions
x = linspace(0, Lx, nx)';
y = linspace(-Ly/2, Ly/2, ny)';

% Find the index of the centreline (y = 0)
j_mid = Ny/2 + 1;

% Calculate the dimensionless Poiseuille velocity at each row j
% u*(y*) = 1.5 * Pe * (1 - 4 y*^2)
u = 1.5*Pe*(1 - 4*y.^2);

%% initial condition

% centre and radius of the solute cloud
xc = 0.9;
yc = 0;
R  = 0.2;

% concentration array (rows = y, columns = x)
C = zeros(ny, nx);

% loop through every node and apply the circular cosine distribution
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

%% initial mass of solute (2D trapezoidal rule)

% trapezoidal weights: 1/2 at the end points, 1 elsewhere
wx = ones(nx,1); wx(1) = 0.5; wx(nx) = 0.5;
wy = ones(ny,1); wy(1) = 0.5; wy(ny) = 0.5;

% sum the weighted concentrations over all nodes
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
n_005 = round(0.05/dt); % early snapshot for task 1
n_025 = round(0.25/dt);
n_050 = round(0.50/dt);
n_100 = round(1.00/dt);

% Save the initial field for plotting
C_000 = C;

%% Time loop

tic;% start the timer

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
                    % ---------- Top-right corner ----------
                    if wall_id == 1
                        % ghost north = C_P
                        C_GS = (aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aE(j) - aN);
                    elseif wall_id == 2
                        % ghost north = C_S
                        C_GS = (aW(j)*C(j,i-1) + (aN + aS)*C(j-1,i) + b) / (aP - aE(j));
                    elseif wall_id == 3
                        % C_P = C_S
                        C_GS = C(j-1,i);
                    end
                    
                elseif i == nx && j == 1
                    % ---------- Bottom-right corner ----------
                    if wall_id == 1
                        % ghost south = C_P
                        C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aE(j) - aS);
                    elseif wall_id == 2
                        % ghost south = C_N
                        C_GS = (aW(j)*C(j,i-1) + (aN + aS)*C(j+1,i) + b) / (aP - aE(j));
                    elseif wall_id == 3
                        % C_P = C_N
                        C_GS = C(j+1,i);
                    end
                    
                elseif i == nx
                    % ---------- Outlet (T1 treatment for all cases) ----------
                    C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / (aP - aE(j));
                    
                elseif j == ny
                    % ---------- Top wall ----------
                    if wall_id == 1
                        % ghost north = C_P
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aN);
                    elseif wall_id == 2
                        % ghost north = C_S
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + (aN + aS)*C(j-1,i) + b) / aP;
                    elseif wall_id == 3
                        % C_P = C_S
                        C_GS = C(j-1,i);
                    end
                    
                elseif j == 1
                    % ---------- Bottom wall ----------
                    if wall_id == 1
                        % ghost south = C_P
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aS);
                    elseif wall_id == 2
                        % ghost south = C_N
                        C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + (aN + aS)*C(j+1,i) + b) / aP;
                    elseif wall_id == 3
                        % C_P = C_N
                        C_GS = C(j+1,i);
                    end
                    
                else
                    % ---------- Interior node (unchanged) ----------
                    C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / aP;
                end
                
                % Apply the relaxation factor and update in place
                C(j,i) = (1 - omega)*C(j,i) + omega*C_GS;
                
            end
        end
        
        % Relative convergence criterion, equation (13 - brief)
        error = max(abs(C(:) - C_prev(:))) / max(abs(C(:)));
        
    end
    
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
    
    if n == n_005, C_005 = C; end %T1
    
    % Print progress every 10% of the run
    if mod(n, round(nt/10)) == 0
        fprintf('  Nx = %d, dt = %g, Pe = %g, omega = %g, %s: %3.0f%% done\n', Nx, dt, Pe, omega, wall, 100*n/nt);
    end
    
end

run_time = toc;   % stop the timer

%% Pack the results into a structure
res.x = x;
res.y = y;
res.h = h;
res.j_mid = j_mid;
res.t = t;
res.C_000 = C_000;
res.C_005 = C_005; %T1
res.C_025 = C_025;
res.C_050 = C_050;
res.C_100 = C_100;
res.M_frac = M_frac;
res.iter_count = iter_count;
res.total_iter = sum(iter_count);
res.run_time = run_time;
res.wall = wall;

end
