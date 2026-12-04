function fmdl = forearm_build_mesh(varargin)
% FOREARM_BUILD_MESH Generate or load the 3D realistic truncated elliptical cone forearm FEM mesh.
%
% Geometry:
%   - Height: z from 0 to 20 cm
%   - Bottom ellipse (z = 0):  semi-axes a = 5.00 cm, b = 4.25 cm
%   - Top ellipse (z = 20 cm): semi-axes a = 3.00 cm, b = 2.25 cm
%   - Linear 1:10 taper: da/dz = db/dz = -0.10 cm/cm
%   - 4 Electrode rings at z = [5.0497, 8.3665, 11.6832, 15.0000] cm
%     (matches Phantom/Electrodes.py and all_electrodes.csv)
%   - 16 electrodes per ring (64 total), equispaced by arc length via even_arc_theta
%   - Electrode capture radius = 0.40 cm, z_contact = 0.01 Ohm
%   - Mesh refined locally around each electrode with MSZSPHERE
%
% Usage:
%   fmdl = forearm_build_mesh()
%   fmdl = forearm_build_mesh(options)
%
% Options struct fields (all optional):
%   force_rebuild - boolean, force meshing even if file exists (default: false)
%   save_path     - path to save/load .mat file (default: Forearm_Reconstruction/forearm_fmdl.mat)
%   maxh          - global max tetrahedron edge length in cm (default: 0.9)
%   elec_maxh     - local max edge length at electrodes in cm (default: 0.25)
%   elec_radius   - electrode capture radius in cm (default: 0.40)
%   z_contact     - electrode contact impedance in Ohm (default: 0.01)
%   pattern_type  - stimulation pattern type (default: 'adjacent')

% Default options
opts.force_rebuild = false;
opts.save_path     = fullfile(fileparts(mfilename('fullpath')), '..', 'forearm_fmdl.mat');
opts.maxh          = 0.90;
opts.elec_maxh     = 0.25;
opts.elec_radius   = 0.40;
opts.z_contact     = 0.01;
opts.pattern_type  = 'adjacent';

if nargin >= 1 && isstruct(varargin{1})
    user_opts = varargin{1};
    fn = fieldnames(user_opts);
    for i = 1:length(fn)
        opts.(fn{i}) = user_opts.(fn{i});
    end
end

% Return cached model if available and rebuild not requested
if ~opts.force_rebuild && exist(opts.save_path, 'file')
    fprintf('[forearm_build_mesh] Loading cached forearm mesh from %s...\n', opts.save_path);
    data = load(opts.save_path, 'fmdl');
    fmdl = data.fmdl;
    fprintf('[forearm_build_mesh] Loaded model: %d nodes, %d elements, %d electrodes.\n', ...
        size(fmdl.nodes,1), size(fmdl.elems,1), length(fmdl.electrode));
    return;
end

fprintf('[forearm_build_mesh] Generating new CAD-matched forearm mesh...\n');
tic_mesh = tic;

% Geometric parameters (all in cm)
a_bottom = 5.00;
b_bottom = 4.25;
a_top    = 3.00;
b_top    = 2.25;
z_top    = 20.00;

% Taper rate: da/dz = (3.0 - 5.0)/20 = -0.10
taper_a = (a_top - a_bottom) / z_top;
taper_b = (b_top - b_bottom) / z_top;

% Electrode ring heights (cm)
z_rings = [5.0497, 8.3665, 11.6832, 15.0000];
n_rings = length(z_rings);
elecs_per_ring = 16;
n_elecs = n_rings * elecs_per_ring;

% Compute electrode 3D centers analytically using even_arc_theta
elec_centers = zeros(n_elecs, 3);
idx = 0;
for r = 1:n_rings
    z_curr = z_rings(r);
    a_curr = a_bottom + taper_a * z_curr;
    b_curr = b_bottom + taper_b * z_curr;
    
    % Half-step offset matches CAD and all_electrodes.csv
    thetas = even_arc_theta(a_curr, b_curr, elecs_per_ring, true);
    
    for th = thetas
        idx = idx + 1;
        elec_centers(idx, :) = [a_curr * cos(th), b_curr * sin(th), z_curr];
    end
end

% Discretize outer surface for STL tetrahedralization
N_contour = 128;
theta_c = (0:N_contour-1)' * 2 * pi / N_contour;
bottom_pts = [a_bottom * cos(theta_c), b_bottom * sin(theta_c), zeros(N_contour, 1)];
top_pts    = [a_top    * cos(theta_c), b_top    * sin(theta_c), z_top * ones(N_contour, 1)];

surface_model.vertices = [bottom_pts; top_pts];
faces = [];

% Bottom cap (z = 0)
for k = 2:N_contour-1
    faces(end+1, :) = [1, k+1, k]; %#ok<AGROW>
end

% Top cap (z = z_top)
for k = 2:N_contour-1
    faces(end+1, :) = [N_contour+1, N_contour+k, N_contour+k+1]; %#ok<AGROW>
end

% Lateral conical side
for k = 1:N_contour
    k_next = mod(k, N_contour) + 1;
    faces(end+1, :) = [k, k_next, N_contour + k_next]; %#ok<AGROW>
    faces(end+1, :) = [k, N_contour + k_next, N_contour + k]; %#ok<AGROW>
end
surface_model.faces = faces;

% Local mesh refinement around electrodes (supports single shell or multi-tier progressive concentric shells)
msz_args = {};
if isfield(opts, 'progressive_shells') && ~isempty(opts.progressive_shells)
    shells = opts.progressive_shells; % S x 2 matrix: [radius, maxh]
else
    elec_sphere_radius = max(0.80, 2.0 * opts.elec_radius);
    shells = [elec_sphere_radius, opts.elec_maxh];
end

for i = 1:n_elecs
    for s = 1:size(shells, 1)
        msz_args{end+1} = 'MSZSPHERE'; %#ok<AGROW>
        msz_args{end+1} = [elec_centers(i, :), shells(s, 1), shells(s, 2)]; %#ok<AGROW>
    end
end

% Tetrahedralize with Netgen via ng_stl2tet
brick_bounds = [-a_bottom, a_bottom, -b_bottom, b_bottom, 0, z_top, opts.maxh];
fmdl = ng_stl2tet(surface_model, 'moderate', 'MSZBRICK', brick_bounds, msz_args{:});

% Assign electrode nodes on refined boundary
bdry_nodes_idx = unique(fmdl.boundary(:));
bdry_xyz = fmdl.nodes(bdry_nodes_idx, :);

for i = 1:n_elecs
    dists = sqrt(sum((bdry_xyz - elec_centers(i, :)).^2, 2));
    sel = bdry_nodes_idx(dists < opts.elec_radius);
    if isempty(sel)
        [~, min_idx] = min(dists);
        sel = bdry_nodes_idx(min_idx);
    end
    % Complete boundary simplex check for CEM
    bdy_els = sum(ismember(fmdl.boundary, sel), 2);
    ffb = find(bdy_els == size(fmdl.boundary, 2));
    if ~isempty(ffb)
        fmdl.electrode(i).nodes = unique(fmdl.boundary(ffb, :))';
    else
        fmdl.electrode(i).nodes = sel(:)';
    end
    fmdl.electrode(i).z_contact = opts.z_contact;
end

% Overlap validation check
overlap_count = 0;
for i = 1:n_elecs
    for j = i+1:n_elecs
        shared = intersect(fmdl.electrode(i).nodes, fmdl.electrode(j).nodes);
        if ~isempty(shared)
            overlap_count = overlap_count + 1;
        end
    end
end
if overlap_count > 0
    warning('Electrode node overlap detected in %d electrode pairs.', overlap_count);
end

% Ground node and normalization setup
fmdl.gnd_node = 1;
fmdl.normalize_measurements = 0;

% Attach stimulation patterns
stim = forearm_generate_patterns(fmdl, opts.pattern_type);
fmdl.stimulation = stim;

% Store metadata
meta = struct();
meta.geometry = struct();
meta.geometry.a_bottom = a_bottom;
meta.geometry.b_bottom = b_bottom;
meta.geometry.a_top = a_top;
meta.geometry.b_top = b_top;
meta.geometry.z_top = z_top;
meta.geometry.z_rings = z_rings;
meta.elec_centers = elec_centers;
fmdl.forearm_meta = meta;

% Save to file
save(opts.save_path, 'fmdl', '-v7.3');
t_total = toc(tic_mesh);
fprintf('[forearm_build_mesh] Completed in %.2f s. Saved to %s (%d nodes, %d elements).\n', ...
    t_total, opts.save_path, size(fmdl.nodes,1), size(fmdl.elems,1));

end

