function fig = visualize_cross_sections(fmdl, imgI, imgr, varargin)
% VISUALIZE_CROSS_SECTIONS Multi-planar axial (Z) cross-section analysis.
%
% Visualizes:
%   1. Multi-planar 2D axial slices at the 4 electrode rings (z=5.05, 8.37, 
%      11.68, 15.00 cm) and mid-forearm (z=10.00 cm).
%   2. Ground Truth conductivity (S/m) with anatomical bone outlines.
%   3. Reconstructed difference conductivity \Delta \sigma.
%   4. Thresholded binary mask & classification (True Positive, False Positive,
%      False Negative) with slice-specific Dice coefficient.
%   5. 1D radial/lateral line profile comparing GT vs Reconstructed anomaly.
%
% Syntax:
%   fig = visualize_cross_sections(fmdl, imgI, imgr)
%   fig = visualize_cross_sections(fmdl, imgI, imgr, 'Visible', 'on', 'SavePath', 'figures/slices.png')

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgI', @isstruct);
addRequired(p, 'imgr', @isstruct);
addParameter(p, 'ZSlices', [15.00, 11.68, 10.00, 8.37, 5.05], @isnumeric);
addParameter(p, 'ThresholdFrac', 0.25, @isnumeric);
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, fmdl, imgI, imgr, varargin{:});

z_slices = p.Results.ZSlices;
th_frac = p.Results.ThresholdFrac;
vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% Setup 3D scattered interpolants
F_gt = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgI.elem_data), 'linear', 'nearest');
F_recon = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgr.elem_data), 'linear', 'nearest');

n_slices = length(z_slices);

fig = figure('Name', 'Forearm EIT Axial Cross-Sections', ...
             'Color', 'w', ...
             'Position', [50, 50, 1600, 1100], ...
             'Visible', vis_state);

% Grid resolution
x_res = 120; y_res = 100;
x_vec = linspace(-5.5, 5.5, x_res);
y_vec = linspace(-4.5, 4.5, y_res);
[X, Y] = meshgrid(x_vec, y_vec);
th_circ = linspace(0, 2*pi, 100);

% Determine global anomaly threshold
all_recon_anomaly = -imgr.elem_data;
all_recon_anomaly(all_recon_anomaly < 0) = 0;
global_th = th_frac * max(all_recon_anomaly);

for i = 1:n_slices
    z_val = z_slices(i);
    
    % Ellipse boundary at this height
    frac = z_val / 20.0;
    a_z = 5.0 + frac * (3.0 - 5.0);
    b_z = 4.25 + frac * (2.25 - 4.25);
    inside_mask = (X./a_z).^2 + (Y./b_z).^2 <= 1.0;
    
    % Evaluate interpolants
    Z_gt = F_gt(X, Y, z_val * ones(size(X)));
    Z_gt(~inside_mask) = NaN;
    
    Z_recon = F_recon(X, Y, z_val * ones(size(X)));
    Z_recon(~inside_mask) = NaN;
    
    % True bone binary mask from GT conductivity (< 0.060 S/m)
    gt_bone = (Z_gt < 0.060) & inside_mask;
    
    % Reconstructed mask
    recon_anom_slice = -Z_recon;
    recon_anom_slice(isnan(recon_anom_slice) | recon_anom_slice < 0) = 0;
    rec_mask = (recon_anom_slice > global_th) & inside_mask;
    
    % Dice score for slice
    dice_slice = 2 * sum(gt_bone(:) & rec_mask(:)) / (sum(gt_bone(:)) + sum(rec_mask(:)) + eps);
    
    % Slice label
    if abs(z_val - 15.0) < 0.2
        loc_str = 'Ring 4 (Proximal)';
    elseif abs(z_val - 11.68) < 0.2
        loc_str = 'Ring 3 (Mid-Proximal)';
    elseif abs(z_val - 10.0) < 0.2
        loc_str = 'Mid-Forearm (Central)';
    elseif abs(z_val - 8.37) < 0.2
        loc_str = 'Ring 2 (Mid-Distal)';
    elseif abs(z_val - 5.05) < 0.2
        loc_str = 'Ring 1 (Distal)';
    else
        loc_str = sprintf('z = %.1f cm', z_val);
    end

    ell_x = a_z * cos(th_circ); ell_y = b_z * sin(th_circ);

    % -------------------------------------------------------------
    % Column 1: Ground Truth Conductivity
    % -------------------------------------------------------------
    ax_gt = subplot(n_slices, 4, (i-1)*4 + 1);
    hold(ax_gt, 'on');
    imagesc(ax_gt, x_vec, y_vec, Z_gt);
    set(ax_gt, 'YDir', 'normal');
    colormap(ax_gt, parula);
    caxis(ax_gt, [0.010, 0.125]);
    % Overlay true bone contours directly from Z_gt
    contour(ax_gt, x_vec, y_vec, Z_gt, [0.06 0.06], 'r--', 'LineWidth', 1.4);
    % Outer boundary
    plot(ax_gt, ell_x, ell_y, 'k-', 'LineWidth', 1.2);
    axis(ax_gt, 'equal'); xlim(ax_gt, [-5.5, 5.5]); ylim(ax_gt, [-4.5, 4.5]);
    grid(ax_gt, 'on');
    ylabel(ax_gt, {sprintf('z = %.2f cm', z_val), loc_str, 'Y (cm)'}, 'FontWeight', 'bold', 'FontSize', 9);
    if i == 1
        title(ax_gt, 'Ground Truth \sigma (S/m)', 'FontWeight', 'bold', 'FontSize', 11);
        cb = colorbar(ax_gt, 'northoutside');
        cb.Label.String = 'Conductivity \sigma [S/m]';
        cb.Label.FontSize = 8;
    end
    if i == n_slices; xlabel(ax_gt, 'X (cm)', 'FontWeight', 'bold'); end

    % -------------------------------------------------------------
    % Column 2: Reconstructed Difference Conductivity
    % -------------------------------------------------------------
    ax_rec = subplot(n_slices, 4, (i-1)*4 + 2);
    hold(ax_rec, 'on');
    imagesc(ax_rec, x_vec, y_vec, Z_recon);
    set(ax_rec, 'YDir', 'normal');
    colormap(ax_rec, jet);
    contour(ax_rec, x_vec, y_vec, Z_gt, [0.06 0.06], 'k--', 'LineWidth', 1.4);
    plot(ax_rec, ell_x, ell_y, 'k-', 'LineWidth', 1.2);
    axis(ax_rec, 'equal'); xlim(ax_rec, [-5.5, 5.5]); ylim(ax_rec, [-4.5, 4.5]);
    grid(ax_rec, 'on');
    if i == 1
        title(ax_rec, 'Reconstructed \Delta\sigma (Difference)', 'FontWeight', 'bold', 'FontSize', 11);
        cb2 = colorbar(ax_rec, 'northoutside');
        cb2.Label.String = 'Recon \Delta\sigma [a.u.]';
        cb2.Label.FontSize = 8;
    end
    if i == n_slices; xlabel(ax_rec, 'X (cm)', 'FontWeight', 'bold'); end

    % -------------------------------------------------------------
    % Column 3: Binary Segmentation & True Bone Overlap
    % -------------------------------------------------------------
    ax_seg = subplot(n_slices, 4, (i-1)*4 + 3);
    hold(ax_seg, 'on');
    
    % Classification map:
    % 0 = Outside limb (White)
    % 1 = True Negative (Light Gray)
    % 2 = True Positive (Green)
    % 3 = False Positive (Orange/Red)
    % 4 = False Negative (Blue)
    class_map = zeros(size(inside_mask));
    class_map(inside_mask) = 1; % TN
    class_map(rec_mask & gt_bone) = 2; % TP
    class_map(rec_mask & ~gt_bone) = 3; % FP
    class_map(~rec_mask & gt_bone) = 4; % FN
    
    class_cmap = [
        1.0, 1.0, 1.0;   % 0: Outside (White)
        0.92, 0.92, 0.92; % 1: TN (Light gray)
        0.18, 0.75, 0.28; % 2: TP (Green)
        0.95, 0.35, 0.20; % 3: FP (Red/Orange)
        0.20, 0.50, 0.90  % 4: FN (Blue)
    ];
    
    imagesc(ax_seg, x_vec, y_vec, class_map);
    set(ax_seg, 'YDir', 'normal');
    colormap(ax_seg, class_cmap);
    caxis(ax_seg, [0, 4]);
    contour(ax_seg, x_vec, y_vec, Z_gt, [0.06 0.06], 'k-', 'LineWidth', 1.2);
    plot(ax_seg, ell_x, ell_y, 'k-', 'LineWidth', 1.2);
    axis(ax_seg, 'equal'); xlim(ax_seg, [-5.5, 5.5]); ylim(ax_seg, [-4.5, 4.5]);
    grid(ax_seg, 'on');
    
    % Add Dice score text badge
    text(ax_seg, -5.0, 3.6, sprintf('Dice: %.2f', dice_slice), ...
        'FontSize', 9, 'FontWeight', 'bold', 'BackgroundColor', [1 1 1 0.8], 'EdgeColor', 'k');
    
    if i == 1
        title(ax_seg, 'Mask Overlap & Segmentation', 'FontWeight', 'bold', 'FontSize', 11);
    end
    if i == n_slices; xlabel(ax_seg, 'X (cm)', 'FontWeight', 'bold'); end

    % -------------------------------------------------------------
    % Column 4: 1D Profile Cut along X-axis passing through bones
    % -------------------------------------------------------------
    ax_prof = subplot(n_slices, 4, (i-1)*4 + 4);
    hold(ax_prof, 'on');
    
    % Sample line along y = 0
    x_prof = linspace(-a_z*0.95, a_z*0.95, 100);
    y_prof = zeros(size(x_prof));
    gt_prof = F_gt(x_prof, y_prof, z_val*ones(size(x_prof)));
    rec_prof = F_recon(x_prof, y_prof, z_val*ones(size(x_prof)));
    
    % Normalize profiles for comparison
    gt_diff_prof = gt_prof - 0.120; % baseline flesh
    gt_norm_p = gt_diff_prof / (min(gt_diff_prof) - eps); % 0 to 1
    rec_norm_p = -rec_prof / (max(-rec_prof) + eps);
    
    plot(ax_prof, x_prof, gt_norm_p, 'k-', 'LineWidth', 1.8, 'DisplayName', 'True Anomaly');
    plot(ax_prof, x_prof, rec_norm_p, 'r--', 'LineWidth', 1.6, 'DisplayName', 'Recon Anomaly');
    yline(ax_prof, th_frac, 'b:', 'LineWidth', 1.2, 'DisplayName', sprintf('Thresh (%.0f%%)', th_frac*100));
    
    grid(ax_prof, 'on'); box(ax_prof, 'on');
    xlim(ax_prof, [-5.5, 5.5]); ylim(ax_prof, [-0.2, 1.25]);
    ylabel(ax_prof, 'Normalized \Delta\sigma', 'FontSize', 8);
    if i == 1
        title(ax_prof, '1D Profile Cut (Y = 0)', 'FontWeight', 'bold', 'FontSize', 11);
        legend(ax_prof, 'Location', 'northeast', 'FontSize', 7);
    end
    if i == n_slices; xlabel(ax_prof, 'X (cm)', 'FontWeight', 'bold'); end
end

% Save figure if requested
if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    print(fig, save_path, '-dpng', '-r300');
    fprintf('Saved cross-sections visualization to %s\n', save_path);
end
end
