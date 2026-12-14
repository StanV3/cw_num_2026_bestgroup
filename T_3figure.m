
    %% T3 Figure 1: contour plots at t* = 0.25 for every time step (same colour scale)

    C_max = 0;
    for k = 1:4
        C_max = max(C_max, max(T3{k}.C_025(:)));
    end
    levels = linspace(0, C_max, 21);

    figure('Name', 'T3 contours', 'Position', [100 100 800 750]);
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
    print('T3_contours.png', '-dpng', '-r200');

    %% T3 Figure 2: centreline concentration at t* = 0.25 for every time step

    figure('Name', 'T3 centreline');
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
    print('T3_centreline.png', '-dpng', '-r200');

    %% T3 Figure 3: E_time against dt* (log-log)
    % The dashed line has slope 1: first-order behaviour follows it.

    figure('Name', 'T3 E_time against dt');
    loglog(dt_list(1:3), E_time, 'o-', 'LineWidth', 1.5);
    hold on
    loglog(dt_list(1:3), E_time(1)*dt_list(1:3)/dt_list(1), 'k--');
    hold off
    grid on
    xlabel('\Deltat^*');
    ylabel('E_{time} (%)');
    legend('E_{time}, equation (15)', 'slope 1', 'Location', 'northwest');
    title('Difference from \Deltat^*_{ref} = 0.000625');
    print('T3_Etime_vs_dt.png', '-dpng', '-r200');

    %% T3 Figure 4: run time against dt* (log-log)

    figure('Name', 'T3 run time');
    loglog(dt_list, time_dt, 's-', 'LineWidth', 1.5);
    grid on
    xlabel('\Deltat^*');
    ylabel('Run time to t^* = 1 (s)');
    title('Computational time');
    print('T3_run_time.png', '-dpng', '-r200');
