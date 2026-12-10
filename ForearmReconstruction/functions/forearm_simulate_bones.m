function [imgH, imgI, masks] = forearm_simulate_bones(fmdl, varargin)
% FOREARM_SIMULATE_BONES Create realistic anatomical conductivity distributions of forearm bones.
%
% Uses the physical Phantom/Cast Bone.stl geometry as the base model for the
% Radius and Ulna bones, mapping their 3D surface into the tetrahedral mesh.
% Falls back to anatomical parametric cylinders if STL is not present.
%
% Default Conductivities:
%   - Background (flesh/muscle tissue): 0.120 S/m (120 mS/m)
%   - Bone (cortical bone / plaster):   0.010 S/m (10 mS/m)
%
% Usage:
%   [imgH, imgI, masks] = forearm_simulate_bones(fmdl)
%   [imgH, imgI, masks] = forearm_simulate_bones(fmdl, opts)
%
% Options:
%   sigma_flesh - flesh conductivity in S/m (default: 0.120)
%   sigma_bone  - bone conductivity in S/m (default: 0.010)
%   use_stl     - boolean flag to use Cast Bone.stl (default: true)
%   stl_file    - path to Cast Bone.stl
%   z_range     - [z_min, z_max] longitudinal extent of bones (default: [2.0, 18.0] cm)

% Default options
opts.sigma_flesh = 0.120;
opts.sigma_bone  = 0.010;
opts.use_stl     = true;
opts.z_range     = [2.0, 18.0]; % in cm
opts.radius_pos  = [1.35, 0.20, 0.75, 0.010]; % fallback
opts.ulna_pos    = [-1.45, -0.25, 0.70, -0.010]; % fallback

base_dir = fileparts(mfilename('fullpath'));
opts.stl_file = fullfile(base_dir, '..', '..', 'Phantom', 'Cast Bone.stl');

if nargin >= 2 && isstruct(varargin{1})
    user_opts = varargin{1};
    fn = fieldnames(user_opts);
    for i = 1:length(fn)
        opts.(fn{i}) = user_opts.(fn{i});
    end
end

% Compute element centroids
nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + ...
             nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;
n_elems = size(centroids, 1);

% Longitudinal filter
in_z = (centroids(:,3) >= opts.z_range(1)) & (centroids(:,3) <= opts.z_range(2));

mask_radius = false(n_elems, 1);
mask_ulna   = false(n_elems, 1);
stl_loaded  = false;

if opts.use_stl && exist(opts.stl_file, 'file')
    fprintf('[forearm_simulate_bones] Using Cast Bone.stl from: %s\n', opts.stl_file);
    try
        TR = stlread(opts.stl_file);
        pts = TR.Points;
        % Coordinate transformation: X_cm = X_mm/10, Y_cm = Z_mm/10, Z_cm = (Y_mm + 200)/10
        pts_cm = [pts(:,1)/10, pts(:,3)/10, (pts(:,2) + 200.0)/10];
        cl = TR.ConnectivityList;
        
        % Split into Radius (x > 0) and Ulna (x < 0)
        tc = (pts_cm(cl(:,1),:) + pts_cm(cl(:,2),:) + pts_cm(cl(:,3),:)) / 3;
        rad_tris  = cl(tc(:,1) > 0, :);
        ulna_tris = cl(tc(:,1) < 0, :);
        
        % Ray-cast points inside Radius and Ulna
        cand_z = in_z;
        mask_radius(cand_z) = ray_cast_mesh(centroids(cand_z, :), pts_cm, rad_tris);
        mask_ulna(cand_z)   = ray_cast_mesh(centroids(cand_z, :), pts_cm, ulna_tris);
        
        masks.stl_points       = pts_cm;
        masks.stl_faces        = cl;
        masks.stl_radius_faces = rad_tris;
        masks.stl_ulna_faces   = ulna_tris;
        stl_loaded = true;
    catch ME
        warning('[forearm_simulate_bones] Failed to parse Cast Bone.stl (%s). Falling back to parametric model.', ME.message);
    end
end

if ~stl_loaded
    % Parametric fallback
    rx0 = opts.radius_pos(1); ry0 = opts.radius_pos(2);
    r_rad = opts.radius_pos(3) + opts.radius_pos(4) * (centroids(:,3) - 10.0);
    dist_radius_sq = (centroids(:,1) - rx0).^2 + (centroids(:,2) - ry0).^2;
    mask_radius = in_z & (dist_radius_sq < (r_rad.^2));

    ux0 = opts.ulna_pos(1); uy0 = opts.ulna_pos(2);
    r_ulna = opts.ulna_pos(3) + opts.ulna_pos(4) * (centroids(:,3) - 10.0);
    dist_ulna_sq = (centroids(:,1) - ux0).^2 + (centroids(:,2) - uy0).^2;
    mask_ulna = in_z & (dist_ulna_sq < (r_ulna.^2));
end

% Combined bone mask and flesh mask
mask_bone = mask_radius | mask_ulna;
mask_flesh = ~mask_bone;

% Construct homogeneous image
imgH = mk_image(fmdl, opts.sigma_flesh);

% Construct inhomogeneous image
imgI = imgH;
imgI.elem_data(mask_bone) = opts.sigma_bone;

% Output masks struct
masks.radius    = mask_radius;
masks.ulna      = mask_ulna;
masks.bone      = mask_bone;
masks.flesh     = mask_flesh;
masks.centroids = centroids;
masks.volumes   = get_elem_volume(fmdl);

fprintf('[forearm_simulate_bones] Bones simulated (Cast Bone.stl): Radius=%d elems, Ulna=%d elems, Total bone=%d/%d elems (%.2f%%).\n', ...
    sum(mask_radius), sum(mask_ulna), sum(mask_bone), length(mask_bone), 100 * mean(mask_bone));

end

function in_mask = ray_cast_mesh(points, verts, tris)
% RAY_CAST_MESH Fast vectorized ray-casting test for points in triangular surface mesh.
n_pts = size(points, 1);
in_mask = false(n_pts, 1);
if isempty(tris) || n_pts == 0; return; end

v1 = verts(tris(:,1), :);
v2 = verts(tris(:,2), :);
v3 = verts(tris(:,3), :);
e1 = v2 - v1;
e2 = v3 - v1;
tri_normals = cross(e1, e2, 2);

% Bounding boxes of triangles
tb_min = min(cat(3, v1, v2, v3), [], 3);
tb_max = max(cat(3, v1, v2, v3), [], 3);

% Ray direction slightly off-axis to avoid collinearity with edges
D = [1.0, 0.0012, 0.0034];
D = D / norm(D);

for i = 1:n_pts
    p = points(i, :);
    cand = (p(2) >= tb_min(:,2) - 0.05) & (p(2) <= tb_max(:,2) + 0.05) & ...
           (p(3) >= tb_min(:,3) - 0.05) & (p(3) <= tb_max(:,3) + 0.05);
    if ~any(cand); continue; end
    
    cand_idx = find(cand);
    pv1 = v1(cand_idx, :) - p;
    pe1 = e1(cand_idx, :);
    pe2 = e2(cand_idx, :);
    pn  = tri_normals(cand_idx, :);
    
    det = pn * D';
    valid = abs(det) > 1e-8;
    if ~any(valid); continue; end
    
    cand_idx = cand_idx(valid);
    pv1 = pv1(valid, :);
    pe1 = pe1(valid, :);
    pe2 = pe2(valid, :);
    pn  = pn(valid, :);
    det = det(valid);
    
    t = sum(pv1 .* pn, 2) ./ det;
    pos_t = t > 1e-6;
    if ~any(pos_t); continue; end
    
    t = t(pos_t);
    pv1 = pv1(pos_t, :);
    pe1 = pe1(pos_t, :);
    pe2 = pe2(pos_t, :);
    pn  = pn(pos_t, :);
    
    Q_v1 = t * D - pv1;
    n_sq = sum(pn.^2, 2);
    u = sum(cross(Q_v1, pe2, 2) .* pn, 2) ./ n_sq;
    v = sum(cross(pe1, Q_v1, 2) .* pn, 2) ./ n_sq;
    
    hits = (u >= -1e-5) & (v >= -1e-5) & (u + v <= 1 + 1e-5);
    if mod(sum(hits), 2) == 1
        in_mask(i) = true;
    end
end
end
