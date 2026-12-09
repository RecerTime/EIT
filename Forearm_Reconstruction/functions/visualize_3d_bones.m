function fig = visualize_3d_bones(fmdl, imgI, imgr, varargin)
% VISUALIZE_3D_BONES 3D volumetric iso-surfaces of reconstructed forearm bones.
%
% Visualizes:
%   1. 3D volumetric iso-surface of reconstructed bones (Radius & Ulna) inside
%      the translucent 3D forearm envelope.
%   2. True bone geometry overlaid for direct visual localization verification.
%   3. Multi-angle 3D views: Oblique Perspective, Coronal (A-P), and Axial (Top-down).
%   4. Quantitative localization metrics (Centroid localization error, 3D Dice).
%
% Syntax:
%   fig = visualize_3d_bones(fmdl, imgI, imgr)
%   fig = visualize_3d_bones(fmdl, imgI, imgr, 'IsoFraction', 0.25, 'Visible', 'on')

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgI', @isstruct);
addRequired(p, 'imgr', @isstruct);
addParameter(p, 'IsoFraction', 0.3, @isnumeric);
addParameter(p, 'ConfigCSV', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'NumBoards', 4, @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'ZLimits', [], @(x) isempty(x) || (isnumeric(x) && numel(x) == 2 && x(2) > x(1)));
addParameter(p, 'TitleTag', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, fmdl, imgI, imgr, varargin{:});

iso_frac  = p.Results.IsoFraction;
cfg_csv   = char(p.Results.ConfigCSV);
n_boards  = max(1, round(p.Results.NumBoards));
z_lim     = double(p.Results.ZLimits(:)');
title_tag = char(p.Results.TitleTag);
vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

% Load electrode coordinates & board assignments from ConfigCSV (or fallback to fmdl.electrode_config_file)
if isempty(cfg_csv) && isfield(fmdl, 'electrode_config_file') && ischar(fmdl.electrode_config_file) && exist(fmdl.electrode_config_file, 'file')
    cfg_csv = fmdl.electrode_config_file;
end
elec_pts = [];
elec_boards = [];
if ~isempty(cfg_csv) && exist(cfg_csv, 'file')
    T_elec = readtable(cfg_csv);
    if all(ismember({'x', 'y', 'z'}, T_elec.Properties.VariableNames))
        elec_pts = [double(T_elec.x(:)), double(T_elec.y(:)), double(T_elec.z(:))];
        n_el_cfg = size(elec_pts, 1);
        if ismember('board_id', T_elec.Properties.VariableNames) && max(T_elec.board_id) == n_boards && min(T_elec.board_id) >= 1
            elec_boards = round(double(T_elec.board_id(:)));
        else
            if ismember('electrode_id', T_elec.Properties.VariableNames)
                el_ids = round(double(T_elec.electrode_id(:)));
            else
                el_ids = (1:n_el_cfg)';
            end
            elec_boards = mod(el_ids - 1, n_boards) + 1;
        end
    end
end

% Distinct per-board color palette (avoids clashing with blue bone isosurface)
base_board_cols = [
    0.88, 0.16, 0.16;  % Board 1: Red
    0.13, 0.65, 0.25;  % Board 2: Green
    0.58, 0.20, 0.78;  % Board 3: Purple
    0.95, 0.75, 0.08;  % Board 4: Gold
];
if n_boards <= size(base_board_cols, 1)
    board_cols = base_board_cols(1:n_boards, :);
else
    board_cols = [base_board_cols; hsv(n_boards - size(base_board_cols, 1))];
end

nodes = fmdl.nodes;
elems = fmdl.elems;
bdry  = fmdl.boundary;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% Optional Z-axis ROI clipping
has_zlim = ~isempty(z_lim);
if has_zlim
    z_lo = z_lim(1); z_hi = z_lim(2);
    in_z_roi = (centroids(:,3) >= z_lo) & (centroids(:,3) <= z_hi);
    face_z = mean(reshape(nodes(bdry, 3), size(bdry)), 2);
    bdry_plot = bdry((face_z >= z_lo) & (face_z <= z_hi), :);
    z_plot_lim = [max(0, z_lo - 0.5), min(20, z_hi + 0.5)];
else
    z_lo = 1.0; z_hi = 19.0;
    in_z_roi = true(size(centroids, 1), 1);
    bdry_plot = bdry;
    z_plot_lim = [0, 20];
end

% True bone mask from imgI (clipped to Z ROI if specified)
gt_bone_mask = (imgI.elem_data < 0.060) & in_z_roi;

% 3D Interpolation grid
nx = 55; ny = 45; nz = 60;
gx = linspace(-5.2, 5.2, nx);
gy = linspace(-4.3, 4.3, ny);
gz = linspace(z_lo, z_hi, nz);
[X, Y, Z] = meshgrid(gx, gy, gz);

% Mask out points outside forearm envelope
A_z = 5.0 + (Z./20.0)*(3.0 - 5.0);
B_z = 4.25 + (Z./20.0)*(2.25 - 4.25);
in_arm_grid = (X./A_z).^2 + (Y./B_z).^2 <= 1.0;

% Interpolate GT anomaly and Reconstructed anomaly
F_gt = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgI.elem_data), 'linear', 'nearest');
V_gt = F_gt(X, Y, Z);
V_gt_anom = 0.120 - V_gt;
V_gt_anom(~in_arm_grid | V_gt_anom < 0) = 0;

F_recon = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgr.elem_data), 'linear', 'nearest');
V_recon = F_recon(X, Y, Z);
V_recon(~in_arm_grid) = NaN;

% Reconstructed anomaly field (negative conductivity)
V_anom = -V_recon;
V_anom(isnan(V_anom) | V_anom < 0) = 0;
max_v_anom = max(V_anom(:));
isoval = iso_frac * max_v_anom;

% Calculate 3D Dice and localization metrics on mesh elements within Z ROI
recon_anom_elems = -double(imgr.elem_data(:));
recon_anom_elems(recon_anom_elems < 0 | ~in_z_roi) = 0;
th_elem = iso_frac * max(recon_anom_elems);
if th_elem > 0
    rec_bone_mask = (recon_anom_elems > th_elem) & in_z_roi;
else
    rec_bone_mask = false(size(in_z_roi));
end

dice_3d = 2 * sum(rec_bone_mask & gt_bone_mask) / (sum(rec_bone_mask) + sum(gt_bone_mask) + eps);

% True centroids
ulna_gt_elems = gt_bone_mask & (centroids(:,1) < 0);
rad_gt_elems  = gt_bone_mask & (centroids(:,1) >= 0);
if any(ulna_gt_elems); c_ulna_gt = mean(centroids(ulna_gt_elems, :), 1); else; c_ulna_gt = [-1.45, -0.25, 10.0]; end
if any(rad_gt_elems);  c_rad_gt  = mean(centroids(rad_gt_elems, :), 1);  else; c_rad_gt  = [ 1.35,  0.20, 10.0]; end

% Reconstructed centroids (separated by X = 0 plane)
ulna_rec_elems = rec_bone_mask & (centroids(:,1) < 0);
rad_rec_elems  = rec_bone_mask & (centroids(:,1) >= 0);

if any(ulna_rec_elems)
    c_ulna_rec = mean(centroids(ulna_rec_elems, :), 1);
else
    c_ulna_rec = [NaN, NaN, NaN];
end

if any(rad_rec_elems)
    c_rad_rec = mean(centroids(rad_rec_elems, :), 1);
else
    c_rad_rec = [NaN, NaN, NaN];
end

err_ulna = norm(c_ulna_rec(1:2) - c_ulna_gt(1:2)) * 10; % in mm
err_rad  = norm(c_rad_rec(1:2) - c_rad_gt(1:2)) * 10;   % in mm

% Build Figure
fig = figure('Name', '3D Volumetric Bone Reconstruction & Localization', ...
             'Color', 'w', ...
             'Position', [60, 60, 1500, 950], ...
             'Visible', vis_state);

% Subplot 1: Oblique 3D Perspective View (Large Left)
ax1 = subplot(2, 2, [1, 3]);
hold(ax1, 'on');

% Translucent forearm boundary
patch('Faces', bdry_plot, 'Vertices', nodes, ...
    'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, ...
    'Parent', ax1, 'DisplayName', 'Forearm Skin Envelope');

% True bone 3D isosurface (Amber)
p_gt1 = patch(isosurface(X, Y, Z, V_gt_anom, 0.05), ...
    'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, ...
    'EdgeColor', [0.8, 0.45, 0.1], 'EdgeAlpha', 0.4, ...
    'Parent', ax1, 'DisplayName', 'True Bones (Ground Truth)');
isonormals(X, Y, Z, V_gt_anom, p_gt1);

% Reconstructed 3D bone isosurface (Blue)
if isoval > 0
    p_iso1 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
        'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.75, ...
        'EdgeColor', 'none', 'SpecularStrength', 0.5, ...
        'Parent', ax1, 'DisplayName', sprintf('Reconstructed Bone Isosurface (%.0f%%)', iso_frac*100));
    isonormals(X, Y, Z, V_anom, p_iso1);
end

% Plot reconstructed centroids
if ~isnan(c_ulna_rec(1))
    scatter3(ax1, c_ulna_rec(1), c_ulna_rec(2), c_ulna_rec(3), 90, 'b', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Recon Ulna Centroid');
end
if ~isnan(c_rad_rec(1))
    scatter3(ax1, c_rad_rec(1), c_rad_rec(2), c_rad_rec(3), 90, 'b', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Recon Radius Centroid');
end

% Reference electrode positions colored by measurement board (from ConfigCSV when available)
th_c = linspace(0, 2*pi, 60);
if ~isempty(elec_pts)
    for b = 1:n_boards
        bm = (elec_boards == b);
        if any(bm)
            scatter3(ax1, elec_pts(bm,1), elec_pts(bm,2), elec_pts(bm,3), 28, board_cols(b,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName', sprintf('Board %d (%d)', b, sum(bm)));
        end
    end
    z_rings = unique(round(elec_pts(:,3), 2))';
    if numel(z_rings) <= 10
        for zr = z_rings
            fr = zr / 20.0;
            ar = 5.0 + fr*(3.0 - 5.0);
            br = 4.25 + fr*(2.25 - 4.25);
            plot3(ax1, ar*cos(th_c), br*sin(th_c), zr*ones(size(th_c)), ':', ...
                'Color', [0.4 0.4 0.4 0.45], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        end
    end
else
    z_rings = [5.05, 8.37, 11.68, 15.00];
    for zr = z_rings
        fr = zr / 20.0;
        ar = 5.0 + fr*(3.0 - 5.0);
        br = 4.25 + fr*(2.25 - 4.25);
        plot3(ax1, ar*cos(th_c), br*sin(th_c), zr*ones(size(th_c)), ':', ...
            'Color', [0.4 0.4 0.4 0.6], 'LineWidth', 1.1, 'HandleVisibility', 'off');
    end
end

grid(ax1, 'on'); box(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-6.0, 6.0]); ylim(ax1, [-5.0, 5.0]); zlim(ax1, z_plot_lim);
xlabel(ax1, 'X (cm) [Lateral - Medial]', 'FontWeight', 'bold');
ylabel(ax1, 'Y (cm) [Anterior - Posterior]', 'FontWeight', 'bold');
zlabel(ax1, 'Z (cm) [Longitudinal]', 'FontWeight', 'bold');
if isempty(title_tag)
    ttl_line1 = '3D Volumetric Isosurfaces of Reconstructed Bones';
else
    ttl_line1 = sprintf('3D Volumetric Isosurfaces of Reconstructed Bones — %s', title_tag);
end
title(ax1, {ttl_line1, ...
           'Overlay of True Anatomy (Amber) vs EIT Reconstruction (Blue)'}, ...
      'FontSize', 12, 'FontWeight', 'bold');
view(ax1, [-36, 24]);
camlight(ax1, 'headlight');
lighting(ax1, 'gouraud');
legend(ax1, 'Location', 'northeast', 'FontSize', 8);

% -------------------------------------------------------------
% Subplot 2: Coronal / Longitudinal View (Top Right)
% -------------------------------------------------------------
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');

patch('Faces', bdry_plot, 'Vertices', nodes, ...
    'FaceColor', [0.90, 0.92, 0.96], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, 'Parent', ax2);

p_gt2 = patch(isosurface(X, Y, Z, V_gt_anom, 0.05), ...
    'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'Parent', ax2);
isonormals(X, Y, Z, V_gt_anom, p_gt2);

if isoval > 0
    p_iso2 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
        'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.70, ...
        'EdgeColor', 'none', 'Parent', ax2);
    isonormals(X, Y, Z, V_anom, p_iso2);
end

if ~isempty(elec_pts)
    for b = 1:n_boards
        bm = (elec_boards == b);
        if any(bm)
            scatter3(ax2, elec_pts(bm,1), elec_pts(bm,2), elec_pts(bm,3), 18, board_cols(b,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
        end
    end
else
    for zr = z_rings
        fr = zr / 20.0;
        ar = 5.0 + fr*(3.0 - 5.0);
        plot(ax2, [-ar, ar], [zr, zr], 'k:', 'LineWidth', 1.0);
    end
end

grid(ax2, 'on'); box(ax2, 'on'); axis(ax2, 'equal');
xlim(ax2, [-6.0, 6.0]); zlim(ax2, z_plot_lim);
view(ax2, [0, 0]); % X-Z Coronal plane
xlabel(ax2, 'X (cm) [Lateral - Medial]', 'FontWeight', 'bold');
zlabel(ax2, 'Z (cm) [Longitudinal]', 'FontWeight', 'bold');
title(ax2, 'Coronal View (X - Z Projection)', 'FontSize', 11, 'FontWeight', 'bold');
camlight(ax2, 'headlight');
lighting(ax2, 'gouraud');

% -------------------------------------------------------------
% Subplot 3: Transverse / Axial Projection & Metrics (Bottom Right)
% -------------------------------------------------------------
ax3 = subplot(2, 2, 4);
hold(ax3, 'on');

% Draw mid-forearm skin boundary
th_full = linspace(0, 2*pi, 100);
plot(ax3, 4.0*cos(th_full), 3.25*sin(th_full), 'k-', 'LineWidth', 1.3, 'DisplayName', 'Forearm Boundary (z=10 cm)');
if ~isempty(elec_pts)
    for b = 1:n_boards
        bm = (elec_boards == b);
        if any(bm)
            scatter(ax3, elec_pts(bm,1), elec_pts(bm,2), 16, board_cols(b,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.3, 'MarkerFaceAlpha', 0.8, ...
                'DisplayName', sprintf('Board %d', b));
        end
    end
end

% Ground truth bone elements projection
gt_xy = centroids(gt_bone_mask, :);
if ~isempty(gt_xy)
    scatter(ax3, gt_xy(:,1), gt_xy(:,2), 16, [0.9 0.5 0.1], 'filled', ...
            'MarkerFaceAlpha', 0.35, 'DisplayName', 'True Bone Elements');
end

% True centroids
scatter(ax3, c_ulna_gt(1), c_ulna_gt(2), 85, [0.8 0.3 0], 'p', 'filled', 'DisplayName', 'True Centroids');
scatter(ax3, c_rad_gt(1),  c_rad_gt(2),  85, [0.8 0.3 0], 'p', 'filled', 'HandleVisibility', 'off');

% Reconstructed bone elements projection on X-Y
rec_xy = centroids(rec_bone_mask, :);
if ~isempty(rec_xy)
    scatter(ax3, rec_xy(:,1), rec_xy(:,2), 14, [0.2 0.6 0.9], 'filled', ...
            'MarkerFaceAlpha', 0.35, 'DisplayName', 'Recon Bone Elements');
end

% Reconstructed centroids
if ~isnan(c_ulna_rec(1))
    scatter(ax3, c_ulna_rec(1), c_ulna_rec(2), 90, 'b', 'o', 'filled', ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Recon Centroids');
end
if ~isnan(c_rad_rec(1))
    scatter(ax3, c_rad_rec(1), c_rad_rec(2), 90, 'b', 'o', 'filled', ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

% Draw error vectors connecting True and Recon centroids
if ~isnan(c_ulna_rec(1))
    plot(ax3, [c_ulna_gt(1), c_ulna_rec(1)], [c_ulna_gt(2), c_ulna_rec(2)], 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
if ~isnan(c_rad_rec(1))
    plot(ax3, [c_rad_gt(1), c_rad_rec(1)], [c_rad_gt(2), c_rad_rec(2)], 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end

grid(ax3, 'on'); box(ax3, 'on'); axis(ax3, 'equal');
xlim(ax3, [-5.5, 5.5]); ylim(ax3, [-4.5, 4.5]);
xlabel(ax3, 'X (cm) [Lateral - Medial]', 'FontWeight', 'bold');
ylabel(ax3, 'Y (cm) [Anterior - Posterior]', 'FontWeight', 'bold');
title(ax3, 'Transverse View & Localization Alignment', 'FontSize', 11, 'FontWeight', 'bold');
legend(ax3, 'Location', 'northeast', 'FontSize', 8);

% Add quantitative metrics box
metrics_text = {
    sprintf('\\bf 3D Localization & Quality Metrics: \\rm')
    sprintf('  \\bullet 3D Volumetric Dice: \\bf%.3f\\rm', dice_3d)
    sprintf('  \\bullet Ulna Localization Error: \\bf%.1f mm\\rm', err_ulna)
    sprintf('  \\bullet Radius Localization Error: \\bf%.1f mm\\rm', err_rad)
    sprintf('  \\bullet True Ulna Center: [%+.2f, %+.2f] cm', c_ulna_gt(1), c_ulna_gt(2))
    sprintf('  \\bullet Recon Ulna Center: [%+.2f, %+.2f] cm', c_ulna_rec(1), c_ulna_rec(2))
    sprintf('  \\bullet True Radius Center: [%+.2f, %+.2f] cm', c_rad_gt(1), c_rad_gt(2))
    sprintf('  \\bullet Recon Radius Center: [%+.2f, %+.2f] cm', c_rad_rec(1), c_rad_rec(2))
};
text(ax3, -5.2, -3.2, metrics_text, 'FontSize', 8, ...
    'BackgroundColor', [0.97 0.98 1.0 0.9], 'EdgeColor', [0.4 0.5 0.8], 'LineWidth', 1.0);

% Save figure if requested
if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    print(fig, save_path, '-dpng', '-r300');
    fprintf('Saved 3D bone visualization to %s\n', save_path);
end
end
