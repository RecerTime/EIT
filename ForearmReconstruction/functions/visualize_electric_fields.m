function fig = visualize_electric_fields(fmdl, img, varargin)
% VISUALIZE_ELECTRIC_FIELDS 3D surface and interior electric potentials & currents.
%
% Visualizes:
%   1. 3D surface potential distribution \Phi on forearm envelope for active drive pair.
%   2. Active current injection (Source / Sink) electrode localization and markers.
%   3. Internal 2D equipotential contours on the active axial ring plane.
%   4. Electric current density vectors & streamlines J = -\sigma \nabla \Phi.
%   5. Longitudinal (Coronal) cross-section showing field penetration depth.
%
% Syntax:
%   fig = visualize_electric_fields(fmdl, img)
%   fig = visualize_electric_fields(fmdl, img, 'StimIndex', 21, 'Visible', 'on')

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'img', @isstruct);
addParameter(p, 'StimIndex', 21, @isnumeric);
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
parse(p, fmdl, img, varargin{:});

stim_idx = p.Results.StimIndex;
vis_state = char(p.Results.Visible);
save_path = char(p.Results.SavePath);

nodes = fmdl.nodes;
elems = fmdl.elems;
bdry  = fmdl.boundary;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% Solve for all node voltages
img_sol = img;
img_sol.fwd_solve.get_all_meas = 1;
v_all = fwd_solve(img_sol);
phi_nodes = v_all.volt(:, stim_idx);

% Identify injection pair
sp = full(fmdl.stimulation(stim_idx).stim_pattern);
e_src = find(sp > 0, 1);
e_snk = find(sp < 0, 1);

src_nodes = fmdl.electrode(e_src).nodes;
snk_nodes = fmdl.electrode(e_snk).nodes;
src_pos = mean(nodes(src_nodes, :), 1);
snk_pos = mean(nodes(snk_nodes, :), 1);
z_plane = mean([src_pos(3), snk_pos(3)]);

% Ring index
r_active = floor((stim_idx - 1) / 16) + 1;

% Grid for axial plane
x_vec = linspace(-5.2, 5.2, 100);
y_vec = linspace(-4.2, 4.2, 85);
[X_ax, Y_ax] = meshgrid(x_vec, y_vec);

frac_z = z_plane / 20.0;
a_z = 5.0 + frac_z * (3.0 - 5.0);
b_z = 4.25 + frac_z * (2.25 - 4.25);
in_axial = (X_ax./a_z).^2 + (Y_ax./b_z).^2 <= 1.0;

% Scattered interpolant of potential
F_phi = scatteredInterpolant(nodes(:,1), nodes(:,2), nodes(:,3), ...
    double(phi_nodes), 'natural', 'nearest');
Phi_ax = F_phi(X_ax, Y_ax, z_plane * ones(size(X_ax)));
Phi_ax(~in_axial) = NaN;

% Estimate conductivity on axial plane
F_sig = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
    double(img.elem_data), 'linear', 'nearest');
Sig_ax = F_sig(X_ax, Y_ax, z_plane * ones(size(X_ax)));

% Calculate electric field E = -\nabla \Phi and current J = \sigma E
dx = x_vec(2) - x_vec(1);
dy = y_vec(2) - y_vec(1);
[dPhi_dx, dPhi_dy] = gradient(Phi_ax, dx, dy);
Ex = -dPhi_dx;
Ey = -dPhi_dy;
Jx = Sig_ax .* Ex;
Jy = Sig_ax .* Ey;
J_mag = sqrt(Jx.^2 + Jy.^2);
J_mag(~in_axial) = NaN;

% Longitudinal plane grid (X - Z at Y = 0)
z_vec = linspace(1.0, 19.0, 90);
[X_cor, Z_cor] = meshgrid(x_vec, z_vec);
A_cor = 5.0 + (Z_cor./20.0)*(3.0 - 5.0);
in_cor = abs(X_cor) <= A_cor;

Phi_cor = F_phi(X_cor, zeros(size(X_cor)), Z_cor);
Phi_cor(~in_cor) = NaN;

% Create figure
fig = figure('Name', 'EIT Electric Potential & Current Density Distribution', ...
             'Color', 'w', ...
             'Position', [50, 50, 1550, 950], ...
             'Visible', vis_state);

% -------------------------------------------------------------
% SUBPLOT 1: 3D Surface Potential Field (Left)
% -------------------------------------------------------------
ax1 = subplot(2, 2, [1, 3]);
hold(ax1, 'on');

% Interpolated boundary potential
hp = patch('Faces', bdry, 'Vertices', nodes, ...
    'FaceVertexCData', phi_nodes, ...
    'FaceColor', 'interp', ...
    'EdgeColor', [0.3 0.3 0.3], 'EdgeAlpha', 0.08, ...
    'Parent', ax1, 'DisplayName', 'Forearm Surface \Phi');

colormap(ax1, jet);
cb1 = colorbar(ax1, 'Location', 'southoutside');
cb1.Label.String = 'Electric Potential \Phi (V)';
cb1.Label.FontSize = 10;
% Dynamic symmetric scaling to reveal full dipole gradient
phi_max = prctile(abs(phi_nodes), 98);
caxis(ax1, [-phi_max, phi_max]);

% Plot source and sink markers
scatter3(ax1, src_pos(1), src_pos(2), src_pos(3), 130, 'r', 'filled', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'DisplayName', sprintf('Source e^+ (Elec #%d)', e_src));
scatter3(ax1, snk_pos(1), snk_pos(2), snk_pos(3), 130, 'b', 'filled', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'DisplayName', sprintf('Sink e^- (Elec #%d)', e_snk));

% Draw active axial cut plane outline
th_circ = linspace(0, 2*pi, 100);
plot3(ax1, a_z*cos(th_circ), b_z*sin(th_circ), z_plane*ones(size(th_circ)), ...
    'w-', 'LineWidth', 2.0, 'DisplayName', sprintf('Active Ring Plane (z=%.1f cm)', z_plane));

grid(ax1, 'on'); box(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-6.5, 6.5]); ylim(ax1, [-5.5, 5.5]); zlim(ax1, [0, 20]);
xlabel(ax1, 'X (cm)', 'FontWeight', 'bold');
ylabel(ax1, 'Y (cm)', 'FontWeight', 'bold');
zlabel(ax1, 'Z (cm)', 'FontWeight', 'bold');
title(ax1, {sprintf('3D Forearm Electric Potential \\Phi (Stimulation #%d, Ring %d)', stim_idx, r_active), ...
           sprintf('Injected Current: 1.0 mA Drive between Elec #%d and #%d', e_src, e_snk)}, ...
      'FontSize', 11, 'FontWeight', 'bold');

% Orient camera toward the active injection electrodes
mid_elec = (src_pos + snk_pos) / 2;
az_view = atan2d(mid_elec(2), mid_elec(1)) - 35;
view(ax1, [az_view, 25]);
legend(ax1, 'Location', 'northeast', 'FontSize', 8);

% -------------------------------------------------------------
% SUBPLOT 2: Equipotential Contours on Active Ring Plane (Top Right)
% -------------------------------------------------------------
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');

% Filled equipotentials
[~, hc] = contourf(ax2, x_vec, y_vec, Phi_ax, 28, 'LineColor', [0.2 0.2 0.2], 'LineWidth', 0.5);
colormap(ax2, jet);
cb2 = colorbar(ax2);
cb2.Label.String = '\Phi (V)';
cb2.Label.FontSize = 8;

% True bone contours
plot(ax2, -1.5 + 0.75*cos(th_circ), 0.3 + 0.75*sin(th_circ), 'w--', 'LineWidth', 1.5, 'DisplayName', 'Ulna');
plot(ax2,  1.3 + 0.80*cos(th_circ), -0.2 + 0.80*sin(th_circ), 'w--', 'LineWidth', 1.5, 'DisplayName', 'Radius');
plot(ax2, a_z*cos(th_circ), b_z*sin(th_circ), 'k-', 'LineWidth', 1.5, 'DisplayName', 'Forearm Boundary');

% Drive electrodes
scatter(ax2, src_pos(1), src_pos(2), 100, 'r', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Drive (+)');
scatter(ax2, snk_pos(1), snk_pos(2), 100, 'b', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Sink (-)');

grid(ax2, 'on'); box(ax2, 'on'); axis(ax2, 'equal');
xlim(ax2, [-5.5, 5.5]); ylim(ax2, [-4.5, 4.5]);
xlabel(ax2, 'X (cm)', 'FontWeight', 'bold');
ylabel(ax2, 'Y (cm)', 'FontWeight', 'bold');
title(ax2, sprintf('Equipotential Contours \\Phi on Axial Plane (z = %.2f cm)', z_plane), ...
      'FontSize', 10, 'FontWeight', 'bold');
legend(ax2, 'Location', 'northeast', 'FontSize', 7);

% -------------------------------------------------------------
% SUBPLOT 3: Current Density Streamlines & Magnitude (Bottom Right)
% -------------------------------------------------------------
ax3 = subplot(2, 2, 4);
hold(ax3, 'on');

% Current density magnitude heatmap
imagesc(ax3, x_vec, y_vec, log10(J_mag + eps));
set(ax3, 'YDir', 'normal');
colormap(ax3, hot);
cb3 = colorbar(ax3);
cb3.Label.String = 'log_{10} |J| (A/m^2)';
cb3.Label.FontSize = 8;

% Current streamlines
% Subsample for smooth streamslice
step_s = 2;
sx = X_ax(1:step_s:end, 1:step_s:end);
sy = Y_ax(1:step_s:end, 1:step_s:end);
sjx = Jx(1:step_s:end, 1:step_s:end);
sjy = Jy(1:step_s:end, 1:step_s:end);

h_stream = streamslice(ax3, sx, sy, sjx, sjy, 1.4);
set(h_stream, 'Color', [0.2 0.7 1.0], 'LineWidth', 1.1);

% True bones outline
plot(ax3, -1.5 + 0.75*cos(th_circ), 0.3 + 0.75*sin(th_circ), 'c--', 'LineWidth', 1.5);
plot(ax3,  1.3 + 0.80*cos(th_circ), -0.2 + 0.80*sin(th_circ), 'c--', 'LineWidth', 1.5);
plot(ax3, a_z*cos(th_circ), b_z*sin(th_circ), 'w-', 'LineWidth', 1.4);

% Electrodes
scatter(ax3, src_pos(1), src_pos(2), 85, 'r', 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
scatter(ax3, snk_pos(1), snk_pos(2), 85, 'b', 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);

grid(ax3, 'on'); box(ax3, 'on'); axis(ax3, 'equal');
xlim(ax3, [-5.5, 5.5]); ylim(ax3, [-4.5, 4.5]);
xlabel(ax3, 'X (cm)', 'FontWeight', 'bold');
ylabel(ax3, 'Y (cm)', 'FontWeight', 'bold');
title(ax3, 'Current Density |J| & Streamlines (Deflection around Bones)', ...
      'FontSize', 10, 'FontWeight', 'bold');

% Save figure if requested
if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    print(fig, save_path, '-dpng', '-r300');
    fprintf('Saved electric field visualization to %s\n', save_path);
end
end
