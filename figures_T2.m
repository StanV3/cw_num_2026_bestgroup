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
