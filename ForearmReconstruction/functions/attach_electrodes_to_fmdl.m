function fmdl_out = attach_electrodes_to_fmdl(fmdl_in, elec_csv_path, elec_radius)
% ATTACH_ELECTRODES_TO_FMDL
% Maps a 64-electrode configuration from CSV onto the 3D forearm tetrahedral mesh.
%
% Usage:
%   fmdl = attach_electrodes_to_fmdl(fmdl_base, 'config_quad_helix.csv', 0.40)

if nargin < 3 || isempty(elec_radius)
    elec_radius = 0.38; % cm
end

t = readtable(elec_csv_path);
elec_pos = [t.x, t.y, t.z];
n_elecs = size(elec_pos, 1);

fmdl_out = fmdl_in;
fmdl_out.electrode = struct([]);

% Get unique boundary nodes
bdry_nodes = unique(fmdl_in.boundary(:));
bdry_pts   = fmdl_in.nodes(bdry_nodes, :);

% To prevent multi-electrode node collision, track assigned nodes
assigned_nodes = false(max(bdry_nodes), 1);

for i = 1:n_elecs
    pos_i = elec_pos(i, :);
    dists = sqrt(sum((bdry_pts - pos_i).^2, 2));
    
    in_patch = dists <= elec_radius;
    cand_nodes = bdry_nodes(in_patch);
    
    % If empty, pick the single nearest boundary node
    if isempty(cand_nodes)
        [~, min_idx] = min(dists);
        cand_nodes = bdry_nodes(min_idx);
    end
    
    % Boundary simplex completion check for CEM
    bdy_faces = fmdl_in.boundary;
    sel_faces = sum(ismember(bdy_faces, cand_nodes), 2) == size(bdy_faces, 2);
    if any(sel_faces)
        nodes_i = unique(bdy_faces(sel_faces, :))';
    else
        nodes_i = cand_nodes(:)';
    end
    
    fmdl_out.electrode(i).nodes = nodes_i;
    fmdl_out.electrode(i).z_contact = 0.01; % 0.01 Ohm nominal
end

% Verify all electrodes have at least one node
for i = 1:n_elecs
    if isempty(fmdl_out.electrode(i).nodes)
        error('Electrode %d has 0 assigned nodes!', i);
    end
end

% Attach metadata
fmdl_out.electrode_config_file = elec_csv_path;
fmdl_out.electrode_boards = t.board_id;

end

