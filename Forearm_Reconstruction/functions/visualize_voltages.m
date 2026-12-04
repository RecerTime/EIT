function fig = visualize_voltages(vh, vi, varargin)
% VISUALIZE_VOLTAGES Multi-channel EIT voltage signals and sensitivity analysis.
%
% Visualizes:
%   1. Homogeneous (V_h) vs Inhomogeneous (V_i) voltage curves across all 832 channels.
%   2. Differential voltage signal \Delta V = V_i - V_h broken down ring-by-ring.
%   3. Relative signal change (%) and dynamic range analysis.
%   4. 2D U-curve response maps per electrode ring.
%   5. Comprehensive signal-to-noise and sensitivity statistics table.
%
% Syntax:
%   fig = visualize_voltages(vh, vi)
%   fig = visualize_voltages(vh, vi, 'Visible', 'on', 'SavePath', 'figures/voltages.png')

p = inputParser;
addRequired(p, 'vh', @(x) isstruct(x) || isnumeric(x));
addRequired(p, 'vi', @(x) isstruct(x) || isnumeric(x));
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, vh, vi, varargin{:});

vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

% Extract measurement vectors
if isstruct(vh); v_h = vh.meas; else; v_h = vh; end
if isstruct(vi); v_i = vi.meas; else; v_i = vi; end

n_meas = length(v_h);
dv = v_i - v_h;
rel_dv = (dv ./ (abs(v_h) + eps)) * 100;

% Ring channel boundaries (4 rings, 16 stims each, 13 meas per stim = 208 meas per ring)
meas_per_ring = n_meas / 4;
ch_ring = floor((0:n_meas-1)' / meas_per_ring) + 1;

ring_colors = [
    0.0000, 0.4470, 0.7410;  % Ring 1: Blue
    0.1500, 0.6800, 0.2500;  % Ring 2: Green
    0.9290, 0.4900, 0.1200;  % Ring 3: Orange
    0.8500, 0.1500, 0.1500   % Ring 4: Red
];

ring_bg = [
    0.94, 0.97, 1.00;
    0.94, 0.99, 0.94;
    1.00, 0.97, 0.93;
    1.00, 0.94, 0.94
];

% Dynamic range calculation
dr_db = 20 * log10(max(abs(v_h)) / min(abs(v_h) + eps));
max_rel_change = max(abs(rel_dv));
rms_dv = sqrt(mean(dv.^2));

% Create publication-ready figure
fig = figure('Name', 'Forearm EIT Voltage Signal Analysis', ...
             'Color', 'w', ...
             'Position', [60, 60, 1550, 1000], ...
             'Visible', vis_state);

% -------------------------------------------------------------
% SUBPLOT 1: All 832 Channels V_h vs V_i Overlay (Top Full Width)
% -------------------------------------------------------------
ax1 = subplot(3, 2, [1, 2]);
hold(ax1, 'on');

y_bot = min([v_h(:); v_i(:)]) * 1.15;
y_top = max([v_h(:); v_i(:)]) * 1.15;

% Shaded background bands for rings
for r = 1:4
    x_start = (r-1)*meas_per_ring + 0.5;
    x_end   = r*meas_per_ring + 0.5;
    patch(ax1, [x_start, x_end, x_end, x_start], ...
          [y_bot, y_bot, y_top, y_top], ring_bg(r,:), 'EdgeColor', 'none', 'HandleVisibility', 'off');
    text(ax1, (x_start + x_end)/2, y_top * 0.85, sprintf('Ring %d', r), ...
        'Color', ring_colors(r,:)*0.8, 'FontWeight', 'bold', 'FontSize', 10, ...
        'HorizontalAlignment', 'center');
end

% Plot signals
h_vh = plot(ax1, 1:n_meas, v_h, 'b-', 'LineWidth', 1.0, 'DisplayName', 'Homogeneous Baseline (V_h)');
h_vi = plot(ax1, 1:n_meas, v_i, 'r--', 'LineWidth', 1.0, 'DisplayName', 'Inhomogeneous Bone Model (V_i)');

% Dividers
for r = 1:3
    xline(ax1, r*meas_per_ring + 0.5, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

grid(ax1, 'on'); box(ax1, 'on');
xlim(ax1, [1, n_meas]);
ylim(ax1, [y_bot, y_top]);
xlabel(ax1, sprintf('Measurement Channel Index (1 ... %d)', n_meas), 'FontWeight', 'bold');
ylabel(ax1, 'Measured Voltage (V)', 'FontWeight', 'bold');
title(ax1, {'Raw EIT Channel Voltages: Homogeneous (V_h) vs Inhomogeneous (V_i)', ...
           sprintf('Total Channels: %d | Dynamic Range: %.1f dB | RMS \\Delta V: %.2e V', ...
           n_meas, dr_db, rms_dv)}, 'FontSize', 11, 'FontWeight', 'bold');
legend(ax1, [h_vh, h_vi], 'Location', 'northeast', 'FontSize', 9);

% -------------------------------------------------------------
% SUBPLOT 2: Differential Voltage Profile \Delta V (Middle Left)
% -------------------------------------------------------------
ax2 = subplot(3, 2, 3);
hold(ax2, 'on');

for r = 1:4
    idx = find(ch_ring == r);
    stem(ax2, idx, dv(idx), 'filled', 'Color', ring_colors(r,:), ...
         'MarkerSize', 2.5, 'LineWidth', 0.8, 'DisplayName', sprintf('Ring %d \\Delta V', r));
end
yline(ax2, 0, 'k-', 'LineWidth', 1.0, 'HandleVisibility', 'off');

grid(ax2, 'on'); box(ax2, 'on');
xlim(ax2, [1, n_meas]);
xlabel(ax2, 'Channel Index', 'FontWeight', 'bold');
ylabel(ax2, '\Delta V = V_i - V_h (V)', 'FontWeight', 'bold');
title(ax2, {'Differential Voltage Profile \Delta V', ...
           sprintf('RMS \\Delta V: %.3e V | Peak \\Delta V: %.3e V', rms_dv, max(abs(dv)))}, ...
      'FontSize', 10, 'FontWeight', 'bold');
legend(ax2, 'Location', 'southeast', 'FontSize', 8);

% -------------------------------------------------------------
% SUBPLOT 3: Relative Signal Change (%) (Middle Right)
% -------------------------------------------------------------
ax3 = subplot(3, 2, 4);
hold(ax3, 'on');

for r = 1:4
    idx = find(ch_ring == r);
    plot(ax3, idx, rel_dv(idx), '-', 'Color', ring_colors(r,:), 'LineWidth', 1.0, ...
         'DisplayName', sprintf('Ring %d (Max: %.1f%%)', r, max(abs(rel_dv(idx)))));
end
yline(ax3, 0, 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');

grid(ax3, 'on'); box(ax3, 'on');
xlim(ax3, [1, n_meas]);
xlabel(ax3, 'Channel Index', 'FontWeight', 'bold');
ylabel(ax3, 'Relative Change \Delta V / |V_h| (%)', 'FontWeight', 'bold');
title(ax3, {'Relative Signal Sensitivity (%)', ...
           sprintf('Max Relative Change: %.2f%%', max_rel_change)}, ...
      'FontSize', 10, 'FontWeight', 'bold');
legend(ax3, 'Location', 'northeast', 'FontSize', 8);

% -------------------------------------------------------------
% SUBPLOT 4: 2D Differential U-Curve Maps (Bottom Left)
% -------------------------------------------------------------
ax4 = subplot(3, 2, 5);
hold(ax4, 'on');

if n_meas == 832
    dv_matrix = reshape(dv, 13, 64)';
    imagesc(ax4, 1:13, 1:64, dv_matrix);
    xlabel(ax4, 'Measurement Pair Index (1 ... 13)', 'FontWeight', 'bold');
    ylabel(ax4, 'Stimulation Index (1 ... 64)', 'FontWeight', 'bold');
    yticks(ax4, [8, 24, 40, 56]);
    yticklabels(ax4, {'Ring 1', 'Ring 2', 'Ring 3', 'Ring 4'});
    for r = 1:3; yline(ax4, r*16 + 0.5, 'k-', 'LineWidth', 1.5); end
elseif n_meas == 2176
    % In-Plane: 64 stims x 13 meas = 832
    dv_inplane = reshape(dv(1:832), 13, 64)';
    imagesc(ax4, 1:13, 1:64, dv_inplane);
    xlabel(ax4, 'Measurement Pair Index (1 ... 13)', 'FontWeight', 'bold');
    ylabel(ax4, 'In-Plane Stim (1 ... 64)', 'FontWeight', 'bold');
    title(ax4, '2D In-Plane \Delta V Map (+1,344 Cross-Ring Channels)', 'FontSize', 10, 'FontWeight', 'bold');
    yticks(ax4, [8, 24, 40, 56]);
    yticklabels(ax4, {'Ring 1', 'Ring 2', 'Ring 3', 'Ring 4'});
    for r = 1:3; yline(ax4, r*16 + 0.5, 'k-', 'LineWidth', 1.5); end
else
    n_cols = 16;
    n_rows = ceil(n_meas / n_cols);
    pad_dv = [dv; zeros(n_rows*n_cols - n_meas, 1)];
    imagesc(ax4, reshape(pad_dv, n_cols, n_rows)');
    xlabel(ax4, 'Channel Sub-Block Index', 'FontWeight', 'bold');
    ylabel(ax4, 'Stimulation Row Block', 'FontWeight', 'bold');
end
set(ax4, 'YDir', 'normal');
colormap(ax4, redblue);
cb4 = colorbar(ax4);
cb4.Label.String = '\Delta V (V)';
cb4.Label.FontSize = 8;
caxis(ax4, [-max(abs(dv)), max(abs(dv))]);
grid(ax4, 'on'); box(ax4, 'on');
if n_meas == 832
    title(ax4, '2D Differential Voltage Map (Stimulation \times Pair)', ...
          'FontSize', 10, 'FontWeight', 'bold');
end

% -------------------------------------------------------------
% SUBPLOT 5: Quantitative Signal Metrics Summary (Bottom Right)
% -------------------------------------------------------------
ax5 = subplot(3, 2, 6);
axis(ax5, 'off');

% Compute per-ring metrics
ring_stats = zeros(4, 4);
for r = 1:4
    idx = find(ch_ring == r);
    ring_stats(r, 1) = max(abs(v_h(idx)));
    ring_stats(r, 2) = min(abs(v_h(idx)));
    ring_stats(r, 3) = max(abs(dv(idx)));
    ring_stats(r, 4) = max(abs(rel_dv(idx)));
end

summary_text = {
    '\bf === EIT SIGNAL & SENSITIVITY METRICS === \rm'
    ''
    sprintf('  \\bullet \\bfTotal Channels:\\rm %d (4 rings \\times 16 stims \\times 13 pairs)', n_meas)
    sprintf('  \\bullet \\bfVoltage Range |V_h|:\\rm [%.2e, %.2e] V', min(abs(v_h)), max(abs(v_h)))
    sprintf('  \\bullet \\bfDynamic Range:\\rm %.1f dB', dr_db)
    sprintf('  \\bullet \\bfPeak Differential |\\Delta V|_{max}:\\rm %.3e V', max(abs(dv)))
    sprintf('  \\bullet \\bfRoot-Mean-Square \\Delta V_{RMS}:\\rm %.3e V', rms_dv)
    sprintf('  \\bullet \\bfMax Relative Anomaly Impact:\\rm %.1f%%', max_rel_change)
    ''
    '\bf --- Per-Ring Sensitivity Breakdown --- \rm'
    sprintf('  \\bullet \\bfRing 1 (Distal, z\\approx5cm):\\rm     |\\Delta V| = %.2e V | Rel: %.1f%%', ring_stats(1,3), ring_stats(1,4))
    sprintf('  \\bullet \\bfRing 2 (Mid-Dist, z\\approx8cm):\\rm   |\\Delta V| = %.2e V | Rel: %.1f%%', ring_stats(2,3), ring_stats(2,4))
    sprintf('  \\bullet \\bfRing 3 (Mid-Prox, z\\approx12cm):\\rm  |\\Delta V| = %.2e V | Rel: %.1f%%', ring_stats(3,3), ring_stats(3,4))
    sprintf('  \\bullet \\bfRing 4 (Proximal, z\\approx15cm):\\rm  |\\Delta V| = %.2e V | Rel: %.1f%%', ring_stats(4,3), ring_stats(4,4))
    ''
    '\bf Measurement Protocol: \rm Adjacent drive & adjacent receive (1 mA p-p)'
};

text(ax5, 0.05, 0.50, summary_text, 'FontSize', 9.5, 'Interpreter', 'tex', ...
     'VerticalAlignment', 'middle', ...
     'BackgroundColor', [0.97, 0.98, 1.0], 'EdgeColor', [0.3, 0.4, 0.7], ...
     'LineWidth', 1.2, 'Margin', 12);

% Save figure if requested
if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    print(fig, save_path, '-dpng', '-r300');
    fprintf('Saved voltage visualization to %s\n', save_path);
end
end

function cmap = redblue(m)
% Simple divergent red-white-blue colormap
if nargin < 1; m = 128; end
half = floor(m/2);
r = [linspace(0, 1, half), ones(1, m-half)];
g = [linspace(0.2, 1, half), linspace(1, 0.2, m-half)];
b = [ones(1, half), linspace(1, 0, m-half)];
cmap = [r', g', b'];
end
