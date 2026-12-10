function fig = visualize_forearm_mesh(fmdl, varargin)
% VISUALIZE_FOREARM_MESH 3D visualization of the forearm mesh & electrodes.
%
% Visualizes:
%   1. 3D tetrahedral forearm geometry with translucent boundary surface.
%   2. All 64 electrodes color-coded by ring (Ring 1..4) with ring labels.
%   3. Zoomed-in view showing local mesh refinement around electrode contacts.
%   4. Axial (X-Y) projection of the 4 electrode rings along the tapered limb.
%
% Syntax:
%   fig = visualize_forearm_mesh(fmdl)
%   fig = visualize_forearm_mesh(fmdl, 'Visible', 'on', 'SavePath', 'figures/mesh.png')
%
% Inputs:
%   fmdl     - EIDORS forward model struct (optional, loaded from file if omitted)
%   varargin - Name-value pairs:
%              'Visible'       - 'on' (default) or 'off'
%              'ZoomElectrode' - Index of electrode for zoomed view (default: 5)
%              'SavePath'      - Path to save high-res figure (optional)

% Parse inputs
p = inputParser;
addOptional(p, 'fmdl', [], @(x) isempty(x) || isstruct(x));
addParameter(p, 'Visible', 'on', @(x) ischar(x) || isstring(x));
addParameter(p, 'ZoomElectrode', 5, @isnumeric);
addParameter(p, 'SavePath', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'ShowBones', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Masks', [], @(x) isempty(x) || isstruct(x));
parse(p, fmdl, varargin{:});

fmdl = p.Results.fmdl;
vis_state = char(p.Results.Visible);
zoom_elec = p.Results.ZoomElectrode;
save_path = char(p.Results.SavePath);
show_bones = logical(p.Results.ShowBones);
masks = p.Results.Masks;

% Load default model if not provided
if isempty(fmdl)
    mat_path = fullfile(fileparts(mfilename('fullpath')), '..', 'forearm_fmdl.mat');
    if exist(mat_path, 'file')
        loaded = load(mat_path, 'fmdl');
        fmdl = loaded.fmdl;
    else
        error('Forearm model file forearm_fmdl.mat not found at %s', mat_path);
    end
end

nodes = fmdl.nodes;
elems = fmdl.elems;
bdry  = fmdl.boundary;
n_elecs = length(fmdl.electrode);

% Ring colors and definitions (4 rings of 16 electrodes)
ring_colors = [
    0.0000, 0.4470, 0.7410;  % Ring 1: Blue
    0.1500, 0.6800, 0.2500;  % Ring 2: Green
    0.9290, 0.4900, 0.1200;  % Ring 3: Orange
    0.8500, 0.1500, 0.1500   % Ring 4: Red
];

elec_pos = zeros(n_elecs, 3);
elec_ring = zeros(n_elecs, 1);
for i = 1:n_elecs
    enodes = fmdl.electrode(i).nodes;
    elec_pos(i, :) = mean(nodes(enodes, :), 1);
    elec_ring(i) = floor((i - 1) / 16) + 1;
end

% Create publication-ready figure
fig = figure('Name', 'Forearm EIT Mesh & Electrode Array', ...
             'Color', 'w', ...
             'Position', [100, 100, 1400, 800], ...
             'Visible', vis_state);

% -------------------------------------------------------------
% SUBPLOT 1: 3D Overview of Forearm Mesh & 4-Ring Array
% -------------------------------------------------------------
ax1 = subplot(1, 2, 1);
hold(ax1, 'on');

% Translucent outer skin surface
hp_surf = patch('Faces', bdry, 'Vertices', nodes, ...
    'FaceColor', [0.88, 0.90, 0.94], ...
    'FaceAlpha', 0.18, ...
    'EdgeColor', [0.45, 0.50, 0.60], ...
    'EdgeAlpha', 0.10, ...
    'DisplayName', 'Forearm Skin Surface');

% 3D Radius and Ulna Anatomical Bone Models
h_bones = [];
if show_bones
    if isempty(masks)
        try
            [~, ~, masks] = forearm_simulate_bones(fmdl);
        catch
            masks = [];
        end
    end
    if ~isempty(masks) && isfield(masks, 'radius') && isfield(masks, 'ulna')
        r_bdy = find_boundary(elems(masks.radius, :));
        u_bdy = find_boundary(elems(masks.ulna, :));
        
        % Radius: lateral bone (warm bone amber)
        h_rad = patch('Faces', r_bdy, 'Vertices', nodes, ...
            'FaceColor', [0.94, 0.68, 0.22], ...
            'FaceAlpha', 0.88, ...
            'EdgeColor', [0.55, 0.35, 0.10], ...
            'EdgeAlpha', 0.30, ...
            'LineWidth', 0.5, ...
            'DisplayName', 'Radius (Lateral bone)', ...
            'Parent', ax1);
            
        % Ulna: medial bone (anatomical terracotta)
        h_ulna = patch('Faces', u_bdy, 'Vertices', nodes, ...
            'FaceColor', [0.82, 0.36, 0.26], ...
            'FaceAlpha', 0.88, ...
            'EdgeColor', [0.45, 0.18, 0.12], ...
            'EdgeAlpha', 0.30, ...
            'LineWidth', 0.5, ...
            'DisplayName', 'Ulna (Medial bone)', ...
            'Parent', ax1);
            
        h_bones = [h_rad; h_ulna];
        
        % 3D Text Callouts
        c_rad = mean(nodes(unique(r_bdy(:)), :), 1);
        c_ulna = mean(nodes(unique(u_bdy(:)), :), 1);
        text(ax1, c_rad(1)+0.3, c_rad(2), c_rad(3)+2.5, '\bf Radius', ...
            'Color', [0.85, 0.45, 0.05], 'FontSize', 10, 'FontWeight', 'bold');
        text(ax1, c_ulna(1)-0.3, c_ulna(2), c_ulna(3)-2.5, '\bf Ulna ', ...
            'Color', [0.75, 0.22, 0.15], 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
    end
end

% Plot electrode patches and centers
h_ring = gobjects(4, 1);
ring_names = {'Ring 1 (z \approx 5.0 cm)', ...
              'Ring 2 (z \approx 8.4 cm)', ...
              'Ring 3 (z \approx 11.7 cm)', ...
              'Ring 4 (z \approx 15.0 cm)'};

for r = 1:4
    idx = find(elec_ring == r);
    % Plot 3D spheres/markers at electrode centers
    h_ring(r) = scatter3(ax1, elec_pos(idx, 1), elec_pos(idx, 2), elec_pos(idx, 3), ...
        65, ring_colors(r, :), 'filled', 'MarkerEdgeColor', [0.1 0.1 0.1], ...
        'LineWidth', 0.8, 'DisplayName', ring_names{r});
    
    % Draw circular ring guideline connecting electrodes in ring
    theta_sort = atan2(elec_pos(idx, 2), elec_pos(idx, 1));
    [~, s_idx] = sort(theta_sort);
    ring_xyz = elec_pos(idx(s_idx), :);
    ring_xyz(end+1, :) = ring_xyz(1, :); % close loop
    plot3(ax1, ring_xyz(:,1), ring_xyz(:,2), ring_xyz(:,3), '--', ...
          'Color', [ring_colors(r,:) 0.5], 'LineWidth', 1.2, 'HandleVisibility', 'off');
      
    % Annotate ring height
    z_mean = mean(elec_pos(idx, 3));
    text(ax1, 5.2, 0, z_mean, sprintf('  R%d: z=%.1f cm', r, z_mean), ...
        'Color', ring_colors(r,:)*0.8, 'FontWeight', 'bold', 'FontSize', 9);
end

% Highlight electrode surface contact nodes
for i = 1:n_elecs
    r = elec_ring(i);
    enodes = fmdl.electrode(i).nodes;
    plot3(ax1, nodes(enodes,1), nodes(enodes,2), nodes(enodes,3), '.', ...
          'Color', ring_colors(r,:), 'MarkerSize', 8, 'HandleVisibility', 'off');
end

% Bounding box and axis properties
grid(ax1, 'on'); box(ax1, 'on');
axis(ax1, 'equal');
xlabel(ax1, 'X (cm) [Lateral]', 'FontWeight', 'bold');
ylabel(ax1, 'Y (cm) [Anterior]', 'FontWeight', 'bold');
zlabel(ax1, 'Z (cm) [Longitudinal]', 'FontWeight', 'bold');
title(ax1, {'3D Forearm FEM Mesh & 64-Electrode Array', ...
           sprintf('Nodes: %d | Elements: %d | Bones: Radius & Ulna', size(nodes,1), size(elems,1))}, ...
      'FontSize', 12, 'FontWeight', 'bold');
view(ax1, [-38, 22]);
camlight(ax1, 'headlight');
lighting(ax1, 'gouraud');
xlim(ax1, [-6.5, 6.5]); ylim(ax1, [-5.5, 5.5]); zlim(ax1, [-0.5, 20.5]);
legend(ax1, [hp_surf; h_bones; h_ring], 'Location', 'northeast', 'FontSize', 8.5);

% -------------------------------------------------------------
% SUBPLOT 2 (Top-Right): Zoomed View Around Selected Electrode
% -------------------------------------------------------------
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');

% Pick zoom center
zoom_pos = elec_pos(zoom_elec, :);
zoom_radius = 2.0; % cm

% Find elements with at least one node within zoom radius
node_dists = sqrt(sum((nodes - zoom_pos).^2, 2));
near_nodes = find(node_dists < zoom_radius);
elem_has_node = any(ismember(elems, near_nodes), 2);
local_elems = elems(elem_has_node, :);

% Extract unique triangular faces from local tetrahedra for wireframe
t_faces = [local_elems(:,[1,2,3]); local_elems(:,[1,2,4]); ...
           local_elems(:,[1,3,4]); local_elems(:,[2,3,4])];
t_faces = sort(t_faces, 2);
[u_faces, ~, ic] = unique(t_faces, 'rows');
% Show boundary and cut faces colored by distance to electrode center
face_centers = (nodes(u_faces(:,1),:) + nodes(u_faces(:,2),:) + nodes(u_faces(:,3),:)) / 3;
d_center = sqrt(sum((face_centers - zoom_pos).^2, 2));

patch('Faces', u_faces, 'Vertices', nodes, ...
    'FaceVertexCData', d_center, ...
    'FaceColor', 'flat', 'FaceAlpha', 0.45, ...
    'EdgeColor', [0.15, 0.25, 0.45], 'EdgeAlpha', 0.55, ...
    'LineWidth', 0.6, 'Parent', ax2);
colormap(ax2, flipud(summer));
clim(ax2, [0, zoom_radius]);

% Draw refinement sphere boundary outline (r = 0.80 cm)
[sx, sy, sz] = sphere(25);
surf(ax2, zoom_pos(1) + 0.80*sx, zoom_pos(2) + 0.80*sy, zoom_pos(3) + 0.80*sz, ...
    'FaceColor', [0.95, 0.85, 0.20], 'FaceAlpha', 0.12, 'EdgeColor', [0.85, 0.55, 0.10], ...
    'EdgeAlpha', 0.35, 'HandleVisibility', 'off');

% Highlight contact nodes of the zoomed electrode
zoom_nodes = fmdl.electrode(zoom_elec).nodes;
r_z = elec_ring(zoom_elec);
plot3(ax2, nodes(zoom_nodes,1), nodes(zoom_nodes,2), nodes(zoom_nodes,3), 'o', ...
      'MarkerFaceColor', ring_colors(r_z,:), 'MarkerEdgeColor', 'k', ...
      'MarkerSize', 6, 'LineWidth', 1.0);
scatter3(ax2, zoom_pos(1), zoom_pos(2), zoom_pos(3), 110, ring_colors(r_z,:), 'p', ...
         'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

grid(ax2, 'on'); box(ax2, 'on');
axis(ax2, 'equal');
xlim(ax2, [zoom_pos(1)-zoom_radius*0.9, zoom_pos(1)+zoom_radius*0.9]);
ylim(ax2, [zoom_pos(2)-zoom_radius*0.9, zoom_pos(2)+zoom_radius*0.9]);
zlim(ax2, [zoom_pos(3)-zoom_radius*0.9, zoom_pos(3)+zoom_radius*0.9]);
xlabel(ax2, 'X (cm)', 'FontWeight', 'bold');
ylabel(ax2, 'Y (cm)', 'FontWeight', 'bold');
zlabel(ax2, 'Z (cm)', 'FontWeight', 'bold');
title(ax2, {sprintf('Local Mesh Refinement at Electrode #%d (Ring %d)', zoom_elec, r_z), ...
            'Local h_{elec} \le 0.16 cm (Dense) vs Global h_{max} = 0.65 cm'}, ...
      'FontSize', 10, 'FontWeight', 'bold');
view(ax2, [25, 20]);

% -------------------------------------------------------------
% SUBPLOT 3 (Bottom-Right): Axial Projection & Electrode Array Sizing
% -------------------------------------------------------------
ax3 = subplot(2, 2, 4);
hold(ax3, 'on');

% Draw outer ellipse envelopes at 4 ring heights
for r = 1:4
    idx = find(elec_ring == r);
    z_m = mean(elec_pos(idx, 3));
    frac = z_m / 20.0;
    a_r = 5.0 + frac*(3.0 - 5.0);
    b_r = 4.25 + frac*(2.25 - 4.25);
    
    th = linspace(0, 2*pi, 200);
    x_ell = a_r * cos(th);
    y_ell = b_r * sin(th);
    plot(ax3, x_ell, y_ell, '-', 'Color', ring_colors(r,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Ring %d (a=%.2f, b=%.2f cm)', r, a_r, b_r));
     
    % Plot electrode positions in 2D
    scatter(ax3, elec_pos(idx, 1), elec_pos(idx, 2), 45, ring_colors(r,:), 'filled', ...
            'MarkerEdgeColor', [0.2 0.2 0.2], 'HandleVisibility', 'off');
end

% Draw bone locations on axial plane with matching 3D colors
th = linspace(0, 2*pi, 100);
fill(ax3,  1.3 + 0.80*cos(th), -0.2 + 0.80*sin(th), [0.94, 0.68, 0.22], ...
    'FaceAlpha', 0.55, 'EdgeColor', [0.55, 0.35, 0.10], 'LineWidth', 1.5, ...
    'DisplayName', 'Radius (Lateral bone)');
fill(ax3, -1.5 + 0.75*cos(th),  0.3 + 0.75*sin(th), [0.82, 0.36, 0.26], ...
    'FaceAlpha', 0.55, 'EdgeColor', [0.45, 0.18, 0.12], 'LineWidth', 1.5, ...
    'DisplayName', 'Ulna (Medial bone)');

grid(ax3, 'on'); box(ax3, 'on');
axis(ax3, 'equal');
xlim(ax3, [-6.0, 6.0]); ylim(ax3, [-5.0, 5.0]);
xlabel(ax3, 'X (Lateral - Medial) [cm]', 'FontWeight', 'bold');
ylabel(ax3, 'Y (Anterior - Posterior) [cm]', 'FontWeight', 'bold');
title(ax3, 'Transverse Cross-Section Geometry (All 4 Rings & Bones)', ...
      'FontSize', 10, 'FontWeight', 'bold');
legend(ax3, 'Location', 'eastoutside', 'FontSize', 8);

% Save figure if requested
if ~isempty(save_path)
    [save_dir, ~, ~] = fileparts(save_path);
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    print(fig, save_path, '-dpng', '-r300');
    fprintf('Saved forearm mesh visualization to %s\n', save_path);
end
end
