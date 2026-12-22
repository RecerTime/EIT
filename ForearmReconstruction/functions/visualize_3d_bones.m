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
addRequired(p, 'imgI', @(x) isempty(x) || isstruct(x));
addRequired(p, 'imgr', @isstruct);
addParameter(p, 'IsoFraction', 0.3, @isnumeric);
addParameter(p, 'ShowReference', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, fmdl, imgI, imgr, varargin{:});

iso_frac  = p.Results.IsoFraction;
show_ref  = logical(p.Results.ShowReference) && ~isempty(imgI) && isfield(imgI, 'elem_data');
vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

nodes = fmdl.nodes;
elems = fmdl.elems;
bdry  = fmdl.boundary;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% True bone mask from imgI (only when ShowReference is enabled)
if show_ref
    gt_bone_mask = (imgI.elem_data < 0.060);
else
    gt_bone_mask = false(size(elems, 1), 1);
end

% 3D Interpolation grid
nx = 55; ny = 45; nz = 60;
gx = linspace(-5.2, 5.2, nx);
gy = linspace(-4.3, 4.3, ny);
gz = linspace(1.0, 19.0, nz);
[X, Y, Z] = meshgrid(gx, gy, gz);

% Mask out points outside forearm envelope
A_z = 5.0 + (Z./20.0)*(3.0 - 5.0);
B_z = 4.25 + (Z./20.0)*(2.25 - 4.25);
in_arm_grid = (X./A_z).^2 + (Y./B_z).^2 <= 1.0;

% Interpolate GT anomaly and Reconstructed anomaly
if show_ref
    F_gt = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
        double(imgI.elem_data), 'linear', 'nearest');
    V_gt = F_gt(X, Y, Z);
    V_gt_anom = 0.120 - V_gt;
    V_gt_anom(~in_arm_grid | V_gt_anom < 0) = 0;
else
    V_gt_anom = [];
end

F_recon = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgr.elem_data), 'linear', 'nearest');
V_recon = F_recon(X, Y, Z);
V_recon(~in_arm_grid) = NaN;

% Reconstructed anomaly field (negative conductivity)
V_anom = -V_recon;
V_anom(isnan(V_anom) | V_anom < 0) = 0;
isoval = iso_frac * max(V_anom(:));

% Calculate 3D Dice and localization metrics on mesh elements
recon_anom_elems = -imgr.elem_data;
recon_anom_elems(recon_anom_elems < 0) = 0;
th_elem = iso_frac * max(recon_anom_elems);
rec_bone_mask = recon_anom_elems > th_elem;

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
patch('Faces', bdry, 'Vertices', nodes, ...
    'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, ...
    'Parent', ax1, 'DisplayName', 'Forearm Skin Envelope');

% True bone 3D isosurface (Amber)
if show_ref
    p_gt1 = patch(isosurface(X, Y, Z, V_gt_anom, 0.05), ...
        'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, ...
        'EdgeColor', [0.8, 0.45, 0.1], 'EdgeAlpha', 0.4, ...
        'Parent', ax1, 'DisplayName', 'True Bones (Ground Truth)');
    isonormals(X, Y, Z, V_gt_anom, p_gt1);
end

% Reconstructed 3D bone isosurface (Blue)
p_iso1 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
    'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.75, ...
    'EdgeColor', 'none', 'SpecularStrength', 0.5, ...
    'Parent', ax1, 'DisplayName', sprintf('Reconstructed Bone Isosurface (%.0f%%)', iso_frac*100));
isonormals(X, Y, Z, V_anom, p_iso1);

% Plot reconstructed centroids
if ~isnan(c_ulna_rec(1))
    scatter3(ax1, c_ulna_rec(1), c_ulna_rec(2), c_ulna_rec(3), 90, 'b', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Recon Ulna Centroid');
end
if ~isnan(c_rad_rec(1))
    scatter3(ax1, c_rad_rec(1), c_rad_rec(2), c_rad_rec(3), 90, 'b', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Recon Radius Centroid');
end

% Reference electrode rings (subtle rings)
z_rings = [5.05, 8.37, 11.68, 15.00];
th_c = linspace(0, 2*pi, 60);
for zr = z_rings
    fr = zr / 20.0;
    ar = 5.0 + fr*(3.0 - 5.0);
    br = 4.25 + fr*(2.25 - 4.25);
    plot3(ax1, ar*cos(th_c), br*sin(th_c), zr*ones(size(th_c)), ':', ...
        'Color', [0.4 0.4 0.4 0.6], 'LineWidth', 1.1, 'HandleVisibility', 'off');
end

grid(ax1, 'on'); box(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-6.0, 6.0]); ylim(ax1, [-5.0, 5.0]); zlim(ax1, [0, 20]);
xlabel(ax1, 'X (cm) [Lateral - Medial]', 'FontWeight', 'bold');
ylabel(ax1, 'Y (cm) [Anterior - Posterior]', 'FontWeight', 'bold');
zlabel(ax1, 'Z (cm) [Longitudinal]', 'FontWeight', 'bold');
if show_ref
    title(ax1, {'3D Volumetric Isosurfaces of Reconstructed Bones', ...
               'Overlay of True Anatomy (Amber) vs EIT Reconstruction (Blue)'}, ...
          'FontSize', 12, 'FontWeight', 'bold');
else
    title(ax1, '3D Volumetric Isosurfaces of Reconstructed Bones', ...
          'FontSize', 12, 'FontWeight', 'bold');
end
view(ax1, [-36, 24]);
camlight(ax1, 'headlight');
lighting(ax1, 'gouraud');
legend(ax1, 'Location', 'northeast', 'FontSize', 8);

% -------------------------------------------------------------
% Subplot 2: Coronal / Longitudinal View (Top Right)
% -------------------------------------------------------------
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');

patch('Faces', bdry, 'Vertices', nodes, ...
    'FaceColor', [0.90, 0.92, 0.96], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, 'Parent', ax2);

if show_ref
    p_gt2 = patch(isosurface(X, Y, Z, V_gt_anom, 0.05), ...
        'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'Parent', ax2);
    isonormals(X, Y, Z, V_gt_anom, p_gt2);
end

p_iso2 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
    'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.70, ...
    'EdgeColor', 'none', 'Parent', ax2);
isonormals(X, Y, Z, V_anom, p_iso2);

for zr = z_rings
    fr = zr / 20.0;
    ar = 5.0 + fr*(3.0 - 5.0);
    plot(ax2, [-ar, ar], [zr, zr], 'k:', 'LineWidth', 1.0);
end

grid(ax2, 'on'); box(ax2, 'on'); axis(ax2, 'equal');
xlim(ax2, [-6.0, 6.0]); zlim(ax2, [0, 20]);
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

% Ground truth bone elements projection
if show_ref
    gt_xy = centroids(gt_bone_mask, :);
    if ~isempty(gt_xy)
        scatter(ax3, gt_xy(:,1), gt_xy(:,2), 16, [0.9 0.5 0.1], 'filled', ...
                'MarkerFaceAlpha', 0.35, 'DisplayName', 'True Bone Elements');
    end
    % True centroids
    scatter(ax3, c_ulna_gt(1), c_ulna_gt(2), 85, [0.8 0.3 0], 'p', 'filled', 'DisplayName', 'True Centroids');
    scatter(ax3, c_rad_gt(1),  c_rad_gt(2),  85, [0.8 0.3 0], 'p', 'filled', 'HandleVisibility', 'off');
end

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
if show_ref
    if ~isnan(c_ulna_rec(1))
        plot(ax3, [c_ulna_gt(1), c_ulna_rec(1)], [c_ulna_gt(2), c_ulna_rec(2)], 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    if ~isnan(c_rad_rec(1))
        plot(ax3, [c_rad_gt(1), c_rad_rec(1)], [c_rad_gt(2), c_rad_rec(2)], 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end

grid(ax3, 'on'); box(ax3, 'on'); axis(ax3, 'equal');
xlim(ax3, [-5.5, 5.5]); ylim(ax3, [-4.5, 4.5]);
xlabel(ax3, 'X (cm) [Lateral - Medial]', 'FontWeight', 'bold');
ylabel(ax3, 'Y (cm) [Anterior - Posterior]', 'FontWeight', 'bold');
title(ax3, 'Transverse View & Localization Alignment', 'FontSize', 11, 'FontWeight', 'bold');
legend(ax3, 'Location', 'northeast', 'FontSize', 8);

% Add quantitative metrics box
if show_ref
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
else
    metrics_text = {
        sprintf('\\bf 3D Reconstruction Summary: \\rm')
        sprintf('  \\bullet Recon Ulna Center:   [%+.2f, %+.2f] cm', c_ulna_rec(1), c_ulna_rec(2))
        sprintf('  \\bullet Recon Radius Center: [%+.2f, %+.2f] cm', c_rad_rec(1), c_rad_rec(2))
        sprintf('  \\bullet Elements: %d (%.1f%%)', sum(rec_bone_mask), 100 * mean(rec_bone_mask))
    };
end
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
