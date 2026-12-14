%% ===================== T3: Time step sensitivity =====================
% Run the solver on the grid chosen in T2 with four time steps. Each time
% step is half the one before. Pe = 1 and omega = 1 stay fixed, so the
% only thing that changes is dt*. The smallest time step (0.000625) is
% the reference. Then:
%   1) compare the centreline concentration at t* = 0.25 for each time
%      step with the reference using equation (15)
%   2) record how long each run takes to reach t* = 1
%
% Why the grid, Pe and omega are fixed:
%   T3 measures the error caused by the time step alone, so dt* must be
%   the only thing that changes. The grid is the one chosen in T2, so
%   every run carries the same spatial error, which cancels in E_time.
%   Pe = 1 is the case the brief asks for, and omega = 1 keeps the run
%   times a fair comparison.
%
% Extra check (not asked for by the brief): the same four time steps are
% repeated at Pe = 10. The time-stepping error grows with the flow speed,
% so a dt* that is accurate at Pe = 1 may not be at Pe = 10, which T4
% uses. Set check_Pe10 = false to skip it and save run time.

% Use the grid chosen in T2 (200 x 40 if T2 was skipped)
if ~exist('Nx_chosen', 'var')
    Nx_chosen = 200;
end
Nx_T3 = Nx_chosen;

% Specify the time steps; the last (smallest) one is the reference
dt_list = [0.005 0.0025 0.00125 0.000625];
n_dt    = length(dt_list);

% Specify the settings that stay fixed in this task
Pe_T3      = 1;
omega_T3   = 1.0;
check_Pe10 = true;

% Preallocate arrays to store the results from each time step
time_T3   = zeros(n_dt, 1);   % run time to t* = 1 (s)
iter_T3   = zeros(n_dt, 1);   % total Gauss-Seidel iterations
C025_T3   = cell(n_dt, 1);    % whole concentration field at t* = 0.25
centre_T3 = cell(n_dt, 1);    % centreline concentration at t* = 0.25

%% Run the solver with each time step

for d = 1:n_dt

    fprintf('\nT3: running dt* = %g on the %d x %d grid ...\n', dt_list(d), Nx_T3, Nx_T3/5);

    res_d = run_sim(Nx_T3, dt_list(d), Pe_T3, omega_T3);

    % Store what is needed from this run
    time_T3(d)   = res_d.run_time;
    iter_T3(d)   = res_d.total_iter;
    C025_T3{d}   = res_d.C_025;
    centre_T3{d} = res_d.C_025(res_d.j_mid, :);   % row j_mid is the centreline y* = 0

    fprintf('    finished in %.2f s (%d Gauss-Seidel iterations)\n', time_T3(d), iter_T3(d));
end

% The grid is the same in every run, so x* and y* are taken from the last run
x_T3 = res_d.x;
y_T3 = res_d.y;

%% Relative difference from the reference time step, equation (15)
% All runs use the same grid, so the profiles are compared node by node.

C_ref  = centre_T3{n_dt};
E_time = zeros(n_dt-1, 1);

for d = 1:n_dt-1
    E_time(d) = sum(abs(centre_T3{d} - C_ref)) / sum(abs(C_ref)) * 100;
end

%% Print the results

fprintf('\n------------------- T3 results -------------------\n');
fprintf(' dt*         Steps   E_time (%%)   Run time (s)   GS iterations   Iterations/step\n');
for d = 1:n_dt
    n_steps = round(1/dt_list(d));
    if d < n_dt
        E_text = sprintf('%8.4f', E_time(d));
    else
        E_text = '   (ref)';
    end
    fprintf(' %-9g  %6d   %s    %10.2f    %12d    %10.1f\n', dt_list(d), n_steps, E_text, ...
            time_T3(d), iter_T3(d), iter_T3(d)/n_steps);
end

% Backward Euler is first order, so the error is proportional to dt*.
% The reference has its own error, so E_time is proportional to
% (dt* - dt*_ref), which for 8, 4 and 2 times dt*_ref gives 7 : 3 : 1.
fprintf('\n E_time ratios: ');
for d = 1:n_dt-1
    fprintf('%.2f  ', E_time(d)/E_time(n_dt-1));
end
fprintf('(first order predicts 7 : 3 : 1)\n');

%% Extra check: the same time steps at Pe = 10

E_time_Pe10 = [];
if check_Pe10
    centre_Pe10 = cell(n_dt, 1);
    for d = 1:n_dt
        fprintf('\nT3 check: running dt* = %g at Pe = 10 ...\n', dt_list(d));
        res_d = run_sim(Nx_T3, dt_list(d), 10, omega_T3);
        centre_Pe10{d} = res_d.C_025(res_d.j_mid, :);
    end

    E_time_Pe10 = zeros(n_dt-1, 1);
    for d = 1:n_dt-1
        E_time_Pe10(d) = sum(abs(centre_Pe10{d} - centre_Pe10{n_dt})) / sum(abs(centre_Pe10{n_dt})) * 100;
    end

    fprintf('\n dt*         E_time at Pe = 1 (%%)   E_time at Pe = 10 (%%)\n');
    for d = 1:n_dt-1
        fprintf(' %-9g   %10.4f             %10.4f\n', dt_list(d), E_time(d), E_time_Pe10(d));
    end
end

%% Choose the time step for T4 to T6
% Rule: use the largest dt* whose E_time at Pe = 1 is below 0.2 %. The
% limit is kept tight because the error is much larger at Pe = 10.

E_time_limit = 0.2;
d_chosen = find(E_time < E_time_limit, 1);
if isempty(d_chosen)
    d_chosen = n_dt;             % no time step passes the rule: use the smallest
end
dt_chosen = dt_list(d_chosen);

fprintf('\n Chosen time step for T4-T6: dt* = %g (E_time below %g %%)\n', dt_chosen, E_time_limit);

%% Figure 1: contour plots at t* = 0.25 for every time step (same colour scale)

C_max = 0;
for d = 1:n_dt
    C_max = max(C_max, max(C025_T3{d}(:)));
end
levels = linspace(0, C_max, 21);

figure('Name', 'T3 contours', 'Position', [100 100 800 750]);
for d = 1:n_dt
    subplot(n_dt, 1, d);
    contourf(x_T3, y_T3, C025_T3{d}, levels, 'LineStyle', 'none');
    axis equal
    axis([0 5 -0.5 0.5]);
    caxis([0 C_max]);
    colorbar;
    ylabel('y^*');
    title(sprintf('\\Deltat^* = %g, t^* = 0.25', dt_list(d)));
end
xlabel('x^*');
print('T3_contours.png', '-dpng', '-r200');

%% Figure 2: centreline concentration at t* = 0.25 for every time step

figure('Name', 'T3 centreline');
hold on
labels = cell(n_dt, 1);
for d = 1:n_dt
    plot(x_T3, centre_T3{d}, 'LineWidth', 1.5);
    labels{d} = sprintf('\\Deltat^* = %g', dt_list(d));
end
hold off
grid on
xlabel('x^*');
ylabel('C^*(x^*, 0, 0.25)');
legend(labels);
title(sprintf('Centreline concentration at t^* = 0.25 (Pe = 1, %d x %d)', Nx_T3, Nx_T3/5));
print('T3_centreline.png', '-dpng', '-r200');

%% Figure 3: E_time against dt* (log-log)
% The dashed line has slope 1: first-order behaviour follows it.

dt_compare = dt_list(1:n_dt-1);

figure('Name', 'T3 E_time against dt');
loglog(dt_compare, E_time, 'o-', 'LineWidth', 1.5);
hold on
legend_text = {'E_{time}, Pe = 1'};
if check_Pe10
    loglog(dt_compare, E_time_Pe10, 's-', 'LineWidth', 1.5);
    legend_text{end+1} = 'E_{time}, Pe = 10 (check)';
end
loglog(dt_compare, E_time(1)*dt_compare/dt_compare(1), 'k--');
legend_text{end+1} = 'slope 1';
hold off
grid on
xlabel('\Deltat^*');
ylabel('E_{time} (%)');
legend(legend_text, 'Location', 'northwest');
title('Difference from \Deltat^*_{ref} = 0.000625');
print('T3_Etime_vs_dt.png', '-dpng', '-r200');

%% Figure 4: run time against dt* (log-log)

figure('Name', 'T3 run time');
loglog(dt_list, time_T3, 's-', 'LineWidth', 1.5);
grid on
xlabel('\Deltat^*');
ylabel('Run time to t^* = 1 (s)');
title('Computational time');
print('T3_run_time.png', '-dpng', '-r200');
