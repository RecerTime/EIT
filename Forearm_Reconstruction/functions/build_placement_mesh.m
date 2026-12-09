function fmdl = build_placement_mesh(cfg_csv_path, varargin)
% BUILD_PLACEMENT_MESH Generates or loads a refined 3-tier progressive tetrahedral
% mesh for a given electrode configuration.
%
% Supports both:
%   - 'forearm' : Truncated elliptical cone (a=5->3 cm, b=4.25->2.25 cm, z=0..20 cm)
%   - 'tank'    : Cylindrical water tank (R=5.5 cm, H=7.0 cm, from 3D_EIT_FINAL.pdf)
%
% Auto-detects 'tank' if cfg_csv_path contains 'watertank' or 'tank', or if
% opts.geometry = 'tank' is passed.

root_dir = fileparts(fileparts(mfilename('fullpath')));
[~, base_name, ~] = fileparts(cfg_csv_path);

is_tank_default = contains(lower(base_name), 'tank');

opts.force_rebuild  = false;
opts.geometry       = ternary(is_tank_default, 'tank', 'forearm');
opts.tank_radius    = 5.50;   % cm (3D_EIT_FINAL.pdf)
opts.tank_height    = 7.00;   % cm (3D_EIT_FINAL.pdf)
opts.maxh           = ternary(is_tank_default, 0.45, 0.85);
opts.elec_radius    = ternary(is_tank_default, 0.165, 0.40); % 1.65 mm for tank
opts.z_contact      = 0.01;
opts.mesh_cache_dir = fullfile(root_dir, 'mesh_cache');

if nargin >= 2 && isstruct(varargin{1})
    user_opts = varargin{1};
    fn = fieldnames(user_opts);
    for i = 1:length(fn)
        opts.(fn{i}) = user_opts.(fn{i});
    end
end

is_tank = strcmpi(opts.geometry, 'tank');

if ~exist(opts.mesh_cache_dir, 'dir')
    mkdir(opts.mesh_cache_dir);
end

if isfield(opts, 'cache_tag') && ~isempty(opts.cache_tag)
    cache_file = fullfile(opts.mesh_cache_dir, sprintf('fmdl_%s_%s.mat', base_name, opts.cache_tag));
else
    cache_file = fullfile(opts.mesh_cache_dir, sprintf('fmdl_%s_refined.mat', base_name));
end

if ~opts.force_rebuild && exist(cache_file, 'file')
    fprintf('[build_placement_mesh] Loading cached refined mesh for %s (%s)...\n', base_name, cache_file);
    data = load(cache_file, 'fmdl');
    fmdl = data.fmdl;
    return;
end

% Special fast-path for standard forearm configs
forearm_root = fullfile(fileparts(cfg_csv_path), '..');
master_fmdl_file = fullfile(forearm_root, 'forearm_fmdl.mat');
if ~is_tank && (~isfield(opts, 'cache_tag') || isempty(opts.cache_tag)) && ...
   (strcmp(base_name, 'config_4x16_standard') || strcmp(base_name, 'config_4x16_interleaved')) && exist(master_fmdl_file, 'file')
    fprintf('[build_placement_mesh] Loading master G2_ThreeTierUser mesh for %s...\n', base_name);
    data = load(master_fmdl_file, 'fmdl');
    fmdl = data.fmdl;
    save(cache_file, 'fmdl', '-v7.3');
    return;
end

fprintf('[build_placement_mesh] Generating new Netgen %s mesh for %s (maxh=%.2f)...\n', ...
    opts.geometry, base_name, opts.maxh);
tic_m = tic;

% Read electrode coordinates from CSV
T = readtable(cfg_csv_path);
pos = [T.x, T.y, T.z];
n_elecs = size(pos, 1);

if is_tank
    a_bottom = opts.tank_radius; b_bottom = opts.tank_radius;
    a_top    = opts.tank_radius; b_top    = opts.tank_radius;
    z_top    = opts.tank_height;
    N_contour = 96;
else
    a_bottom = 5.00; b_bottom = 4.25;
    a_top    = 3.00; b_top    = 2.25;
    z_top    = 20.00;
    N_contour = 64;
end

theta_c = (0:N_contour-1)' * 2 * pi / N_contour;
bottom_pts = [a_bottom * cos(theta_c), b_bottom * sin(theta_c), zeros(N_contour, 1)];
top_pts    = [a_top    * cos(theta_c), b_top    * sin(theta_c), z_top * ones(N_contour, 1)];
surface_model.vertices = [bottom_pts; top_pts];
faces = [];
for k = 2:N_contour-1; faces(end+1, :) = [1, k+1, k]; end %#ok<AGROW>
for k = 2:N_contour-1; faces(end+1, :) = [N_contour+1, N_contour+k, N_contour+k+1]; end %#ok<AGROW>
for k = 1:N_contour
    k_next = mod(k, N_contour) + 1;
    faces(end+1, :) = [k, k_next, N_contour + k_next]; %#ok<AGROW>
    faces(end+1, :) = [k, N_contour + k_next, N_contour + k]; %#ok<AGROW>
end
surface_model.faces = faces;

% Progressive refinement shells around each electrode
if ~isfield(opts, 'shells')
    if is_tank
        shells = [
            0.35, 0.10;  % Tier 1: Contact zone around 1.65 mm electrode
            0.70, 0.20;  % Tier 2: Near-field
            1.20, 0.35   % Tier 3: Halo transition
        ];
    else
        shells = [
            0.80, 0.15;  % Tier 1: Contact zone
            1.20, 0.25;  % Tier 2: Near-field
            2.00, 0.50   % Tier 3: Halo transition
        ];
    end
else
    shells = opts.shells;
end

msz_args = {};
if ~isempty(shells)
    for i = 1:n_elecs
        for s = 1:size(shells, 1)
            msz_args{end+1} = 'MSZSPHERE'; %#ok<AGROW>
            msz_args{end+1} = [pos(i, :), shells(s, 1), shells(s, 2)]; %#ok<AGROW>
        end
    end
end

brick_bounds = [-a_bottom, a_bottom, -b_bottom, b_bottom, 0, z_top, opts.maxh];
fmdl = ng_stl2tet(surface_model, 'moderate', 'MSZBRICK', brick_bounds, msz_args{:});

% Assign CEM electrodes
bdry_nodes_idx = unique(fmdl.boundary(:));
bdry_xyz = fmdl.nodes(bdry_nodes_idx, :);

for i = 1:n_elecs
    dists = sqrt(sum((bdry_xyz - pos(i, :)).^2, 2));
    sel = bdry_nodes_idx(dists < opts.elec_radius);
    if isempty(sel)
        [~, min_idx] = min(dists);
        sel = bdry_nodes_idx(min_idx);
    end
    bdy_els = sum(ismember(fmdl.boundary, sel), 2);
    ffb = find(bdy_els == size(fmdl.boundary, 2));
    if ~isempty(ffb)
        fmdl.electrode(i).nodes = unique(fmdl.boundary(ffb, :))';
    else
        fmdl.electrode(i).nodes = sel(:)';
    end
    fmdl.electrode(i).z_contact = opts.z_contact;
end

fmdl.gnd_node = 1;
fmdl.normalize_measurements = 0;

meta = struct();
meta.pos = pos;
meta.boards = T.board_id;
fmdl.electrode_meta = meta;

if is_tank
    fmdl.tank_meta = struct('geometry', 'tank', 'radius', opts.tank_radius, ...
        'height', opts.tank_height, 'z_rings', unique(pos(:,3), 'stable')');
end

save(cache_file, 'fmdl', '-v7.3');
t_gen = toc(tic_m);
fprintf('[build_placement_mesh] Mesh created in %.2f s (%d nodes, %d elems). Saved to: %s\n', ...
    t_gen, size(fmdl.nodes, 1), size(fmdl.elems, 1), cache_file);

end

function out = ternary(cond, a, b)
if cond; out = a; else; out = b; end
end
