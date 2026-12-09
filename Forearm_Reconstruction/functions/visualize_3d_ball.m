function fig = visualize_3d_ball(fmdl, imgI, imgr, varargin)
% VISUALIZE_3D_BALL 3D volumetric iso-surfaces of reconstructed plastic ball in water tank.
%
% Syntax:
%   fig = visualize_3d_ball(fmdl, imgI, imgr)
%   fig = visualize_3d_ball(fmdl, imgI, imgr, 'BkgSigma', 0.450, 'IsoFraction', 0.30)

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgI', @isstruct);
addRequired(p, 'imgr', @isstruct);
addParameter(p, 'BkgSigma', 0.450, @isnumeric);
addParameter(p, 'IsoFraction', 0.30, @isnumeric);
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, fmdl, imgI, imgr, varargin{:});

bkg_sigma = p.Results.BkgSigma;
iso_frac  = p.Results.IsoFraction;
vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

R_tank = 5.5;
H_tank = 7.0;
z_rings = [5.0, 4.0, 3.0, 2.0];
if isfield(fmdl, 'tank_meta')
    R_tank  = fmdl.tank_meta.radius;
    H_tank  = fmdl.tank_meta.height;
    z_rings = fmdl.tank_meta.z_rings;
end

nodes = fmdl.nodes;
elems = fmdl.elems;
bdry  = fmdl.boundary;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% Ground-truth ball mask
gt_ball_mask = (imgI.elem_data < 0.5 * bkg_sigma);

% 3D Interpolation grid
nx = 55; ny = 55; nz = 45;
gx = linspace(-R_tank, R_tank, nx);
gy = linspace(-R_tank, R_tank, ny);
gz = linspace(0.2, H_tank - 0.2, nz);
[X, Y, Z] = meshgrid(gx, gy, gz);
in_tank_grid = (X.^2 + Y.^2) <= (R_tank^2);

F_gt = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgI.elem_data), 'linear', 'nearest');
V_gt_anom = bkg_sigma - F_gt(X, Y, Z);
V_gt_anom(~in_tank_grid | V_gt_anom < 0) = 0;

F_recon = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(imgr.elem_data), 'linear', 'nearest');
V_recon = F_recon(X, Y, Z);
V_recon(~in_tank_grid) = NaN;

V_anom = -V_recon;
V_anom(isnan(V_anom) | V_anom < 0) = 0;
isoval = iso_frac * max(V_anom(:));

% 3D Dice and centroid localization error
recon_anom_elems = max(0, -imgr.elem_data);
rec_ball_mask = recon_anom_elems > (iso_frac * max(recon_anom_elems));
dice_3d = 2 * sum(rec_ball_mask & gt_ball_mask) / (sum(rec_ball_mask) + sum(gt_ball_mask) + eps);

if any(gt_ball_mask);  c_gt  = mean(centroids(gt_ball_mask, :), 1);  else; c_gt  = [0, 0, H_tank/2]; end
if any(rec_ball_mask); c_rec = mean(centroids(rec_ball_mask, :), 1); else; c_rec = [NaN, NaN, NaN]; end
err_mm = norm(c_rec - c_gt) * 10;

fig = figure('Name', '3D Water Tank Ball Reconstruction & Localization', ...
             'Color', 'w', 'Position', [60, 60, 1500, 900], 'Visible', vis_state);

% Subplot 1: Oblique 3D Perspective
ax1 = subplot(2, 2, [1, 3]);
hold(ax1, 'on');
patch('Faces', bdry, 'Vertices', nodes, 'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, 'Parent', ax1, 'DisplayName', 'Water Tank');
p_gt1 = patch(isosurface(X, Y, Z, V_gt_anom, 0.5 * bkg_sigma), ...
    'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
    'Parent', ax1, 'DisplayName', 'True Ball (Ground Truth)');
isonormals(X, Y, Z, V_gt_anom, p_gt1);
p_iso1 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
    'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.75, 'EdgeColor', 'none', ...
    'Parent', ax1, 'DisplayName', sprintf('Reconstructed Ball (%.0f%%)', iso_frac*100));
isonormals(X, Y, Z, V_anom, p_iso1);

th_c = linspace(0, 2*pi, 60);
for zr = z_rings
    plot3(ax1, R_tank*cos(th_c), R_tank*sin(th_c), zr*ones(size(th_c)), ':', ...
        'Color', [0.4 0.4 0.4 0.6], 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
grid(ax1, 'on'); box(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-R_tank-0.5, R_tank+0.5]); ylim(ax1, [-R_tank-0.5, R_tank+0.5]); zlim(ax1, [0, H_tank]);
xlabel(ax1, 'X (cm)'); ylabel(ax1, 'Y (cm)'); zlabel(ax1, 'Z (cm)');
title(ax1, '3D Volumetric Isosurfaces: True Ball (Amber) vs EIT Recon (Blue)');
view(ax1, [-36, 24]); camlight(ax1, 'headlight'); lighting(ax1, 'gouraud');
legend(ax1, 'Location', 'northeast', 'FontSize', 8);

% Subplot 2: Side (X-Z) View
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');
patch('Faces', bdry, 'Vertices', nodes, 'FaceColor', [0.90, 0.92, 0.96], 'FaceAlpha', 0.12, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.08, 'Parent', ax2);
p_gt2 = patch(isosurface(X, Y, Z, V_gt_anom, 0.5 * bkg_sigma), ...
    'FaceColor', [0.95, 0.60, 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'Parent', ax2);
isonormals(X, Y, Z, V_gt_anom, p_gt2);
p_iso2 = patch(isosurface(X, Y, Z, V_anom, isoval), ...
    'FaceColor', [0.20, 0.60, 0.92], 'FaceAlpha', 0.70, 'EdgeColor', 'none', 'Parent', ax2);
isonormals(X, Y, Z, V_anom, p_iso2);
for zr = z_rings
    plot(ax2, [-R_tank, R_tank], [zr, zr], 'k:', 'LineWidth', 1.0);
end
grid(ax2, 'on'); box(ax2, 'on'); axis(ax2, 'equal');
xlim(ax2, [-R_tank-0.5, R_tank+0.5]); zlim(ax2, [0, H_tank]);
view(ax2, [0, 0]); xlabel(ax2, 'X (cm)'); zlabel(ax2, 'Z (cm)');
title(ax2, 'Side View (X - Z Projection)');
camlight(ax2, 'headlight'); lighting(ax2, 'gouraud');

% Subplot 3: Top-Down (X-Y) Projection & Metrics
ax3 = subplot(2, 2, 4);
hold(ax3, 'on');
plot(ax3, R_tank*cos(th_c), R_tank*sin(th_c), 'k-', 'LineWidth', 1.3, 'DisplayName', 'Tank Boundary');
gt_xy = centroids(gt_ball_mask, :);
if ~isempty(gt_xy)
    scatter(ax3, gt_xy(:,1), gt_xy(:,2), 14, [0.9 0.5 0.1], 'filled', 'MarkerFaceAlpha', 0.35, 'DisplayName', 'True Ball');
end
rec_xy = centroids(rec_ball_mask, :);
if ~isempty(rec_xy)
    scatter(ax3, rec_xy(:,1), rec_xy(:,2), 12, [0.2 0.6 0.9], 'filled', 'MarkerFaceAlpha', 0.35, 'DisplayName', 'Recon Ball');
end
scatter(ax3, c_gt(1), c_gt(2), 85, [0.8 0.3 0], 'p', 'filled', 'DisplayName', 'True Centroid');
if ~isnan(c_rec(1))
    scatter(ax3, c_rec(1), c_rec(2), 90, 'b', 'o', 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', 'Recon Centroid');
    plot(ax3, [c_gt(1), c_rec(1)], [c_gt(2), c_rec(2)], 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
grid(ax3, 'on'); box(ax3, 'on'); axis(ax3, 'equal');
xlim(ax3, [-R_tank-0.5, R_tank+0.5]); ylim(ax3, [-R_tank-0.5, R_tank+0.5]);
xlabel(ax3, 'X (cm)'); ylabel(ax3, 'Y (cm)');
title(ax3, 'Top-Down View & Localization');
legend(ax3, 'Location', 'northeast', 'FontSize', 8);

metrics_text = {
    sprintf('\\bf 3D Ball Metrics: \\rm')
    sprintf('  \\bullet 3D Dice: \\bf%.3f\\rm', dice_3d)
    sprintf('  \\bullet 3D Centroid Error: \\bf%.1f mm\\rm', err_mm)
    sprintf('  \\bullet True:  [%+.2f, %+.2f, %.2f] cm', c_gt(1), c_gt(2), c_gt(3))
    sprintf('  \\bullet Recon: [%+.2f, %+.2f, %.2f] cm', c_rec(1), c_rec(2), c_rec(3))
};
text(ax3, -R_tank+0.2, -R_tank+1.2, metrics_text, 'FontSize', 8, ...
    'BackgroundColor', [0.97 0.98 1.0 0.9], 'EdgeColor', [0.4 0.5 0.8]);

if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir'); mkdir(save_dir); end
    print(fig, save_path, '-dpng', '-r300');
end
end
