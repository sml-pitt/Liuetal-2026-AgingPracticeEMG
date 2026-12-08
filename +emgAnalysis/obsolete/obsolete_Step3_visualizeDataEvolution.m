%% ── Sample Data ──────────────────────────────────────────────────────────────
data{1} = rand(101, 30);
data{2} = rand(101, 25);
data{3} = rand(101, 28);

%% ── Parameters ───────────────────────────────────────────────────────────────
n_sessions  = numel(data);
gap_strides = 5;          % NaN-filled gap width between sessions (stride units)

%% ── Build concatenated X / Z matrices with NaN gaps ─────────────────────────
n_samples = size(data{1}, 1);
gait_pct  = linspace(0, 100, n_samples);   % Y-axis: 0–100% gait cycle

Z_all = [];    % muscle activity  (n_samples  x  total_strides_with_gaps)
X_all = [];    % global time axis (1           x  total_strides_with_gaps)

global_stride = 0;

for s = 1:n_sessions
    n_strides = size(data{s}, 2);

    % Append this session's data
    Z_all = [Z_all, data{s}];
    X_all = [X_all, global_stride + (1:n_strides)];
    global_stride = global_stride + n_strides;

    % Append NaN gap (except after last session)
    if s < n_sessions
        Z_all = [Z_all, NaN(n_samples, gap_strides)];
        X_all = [X_all, global_stride + (1:gap_strides)];
        global_stride = global_stride + gap_strides;
    end
end

%% ── Meshgrid for surf ────────────────────────────────────────────────────────
[X, Y] = meshgrid(X_all, gait_pct);   % X: time, Y: gait cycle %
Z      = Z_all;                        % [n_samples x total_cols]

%% ── Figure ───────────────────────────────────────────────────────────────────
figure('Color','w', 'Position', [100 100 1200 500]);

surf(X, Y, Z, Z, ...           % 4th arg: color data = Z (muscle activity)
    'EdgeColor', 'none', ...
    'FaceColor', 'flat');

view(0, 90);                   % Top-down → flattens to heatmap
colormap('hot');
cb = colorbar;
cb.Label.String  = 'Muscle Activity (a.u.)';
cb.Label.FontSize = 12;
clim([min(Z_all(:), [],'omitnan'), max(Z_all(:), [],'omitnan')]);

%% ── Session boundary lines & labels ─────────────────────────────────────────
hold on;
cursor = 0;
for s = 1:n_sessions
    n_strides = size(data{s}, 2);
    session_center = cursor + n_strides / 2;

    % Label each session above the plot
    text(session_center, 105, sprintf('Session %d', s), ...
        'HorizontalAlignment', 'center', ...
        'FontSize', 11, 'FontWeight', 'bold', 'Clipping', 'off');

    % Draw boundary lines around gap
    if s < n_sessions
        x_left  = cursor + n_strides + 0.5;
        x_right = cursor + n_strides + gap_strides + 0.5;
        plot3([x_left  x_left],  [0 100], [1 1], '--w', 'LineWidth', 1.5);
        plot3([x_right x_right], [0 100], [1 1], '--w', 'LineWidth', 1.5);

        % Grey "break" patch in the gap
        patch([x_left x_right x_right x_left], [0 0 100 100], [1 1 1 1], ...
            [0.5 0.5 0.5 0.5], ...
            'FaceColor', [0.4 0.4 0.4], 'FaceAlpha', 0.4, ...
            'EdgeColor', 'none');

        text(mean([x_left x_right]), 50, 'break', ...
            'HorizontalAlignment', 'center', 'FontSize', 9, ...
            'Color', 'w', 'Rotation', 90);
    end

    cursor = cursor + n_strides + gap_strides;
end

%% ── Axes formatting ──────────────────────────────────────────────────────────
xlabel('Session Time (stride index)', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('Gait Cycle (%)',              'FontSize', 13, 'FontWeight', 'bold');
title('Muscle Activity Heatmap Across Sessions', ...
      'FontSize', 14, 'FontWeight', 'bold');

ylim([0 100]);
xlim([1 max(X_all)]);
ax = gca;
ax.YDir    = 'normal';
ax.FontSize = 11;
box on;
hold off;