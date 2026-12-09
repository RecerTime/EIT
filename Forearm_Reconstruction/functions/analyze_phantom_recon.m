function metrics = analyze_phantom_recon(fmdl, imgr, vh_ref, vi_meas, varargin)
% ANALYZE_PHANTOM_RECON Base-MATLAB quantitative quality metrics for phantom EIT.
%
% Evaluates physical plausibility without ground-truth bone STL (for real phantom data
% containing homogeneous gelatin + cracked cylindrical plaster bone segments):
%   - corr_vh_vi              : Pearson correlation between reference & calibrated measurement
%   - rel_fwd_residual        : ||vi_cal - vh_ref|| / ||vh_ref||
%   - boundary_interior_ratio : Mean |delta_sigma| in outer 5 mm shell vs interior core
%   - cnr_interior            : Contrast of low-conductivity interior inclusions vs gelatin MAD
%   - min_delta_sigma         : Strongest negative conductivity drop in interior [S/m]
%   - max_delta_sigma         : Strongest positive conductivity spike in interior [S/m]
%   - pos_neg_asymmetry       : Ratio of negative-inclusion energy to positive-artifact energy
%   - n_pieces                : Number of 3D connected low-conductivity interior bone segments
%   - pieces                  : Table/struct array with Volume, Centroid [x,y,z], Z-span per piece

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgr', @isstruct);
addRequired(p, 'vh_ref', @isnumeric);
addRequired(p, 'vi_meas', @isnumeric);
addParameter(p, 'Gain', 1.0, @isnumeric);
addParameter(p, 'DistToBdry', [], @isnumeric);
addParameter(p, 'ThresholdFrac', 0.35, @isnumeric);
addParameter(p, 'MinPieceElems', 25, @isnumeric);
parse(p, fmdl, imgr, vh_ref, vi_meas, varargin{:});

gain = p.Results.Gain;
d_bdry = p.Results.DistToBdry;
th_frac = p.Results.ThresholdFrac;
min_elems = p.Results.MinPieceElems;

nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;
vols = get_elem_volume(fmdl);

% Analytical distance to boundary (cylindrical tank vs forearm cone) if not cached
z = centroids(:,3);
is_tank = isfield(fmdl, 'tank_meta') && strcmpi(fmdl.tank_meta.geometry, 'tank');
if isempty(d_bdry)
    if is_tank
        R_tank = fmdl.tank_meta.radius;
        rho = sqrt(centroids(:,1).^2 + centroids(:,2).^2) / R_tank;
        d_bdry = max(0, (1 - rho) * R_tank);
    else
        a_z = 5.0 + (z ./ 20.0) * (3.0 - 5.0);
        b_z = 4.25 + (z ./ 20.0) * (2.25 - 4.25);
        rho = sqrt((centroids(:,1)./a_z).^2 + (centroids(:,2)./b_z).^2);
        r_local = 0.5 * (a_z + b_z);
        d_bdry = max(0, (1 - rho) .* r_local);
    end
end

dx = double(imgr.elem_data(:));
valid_v = isfinite(vh_ref(:)) & isfinite(vi_meas(:));
vh_v = double(vh_ref(valid_v));
vi_v = double(vi_meas(valid_v)) / max(1e-30, gain);

if numel(vh_v) >= 2 && std(vh_v) > 0 && std(vi_v) > 0
    C = corrcoef(vh_v, vi_v);
    corr_val = C(1, 2);
else
    corr_val = NaN;
end
rel_res = norm(vi_v - vh_v) / max(1e-30, norm(vh_v));

% Masks: boundary shell (< 5 mm) vs interior ROI (dist > 6 mm, inside electrode span 3 < z < 17 cm)
bdry_mask = (d_bdry <= 0.5);
if is_tank
    int_mask = (d_bdry >= 0.6) & (z >= 1.0) & (z <= fmdl.tank_meta.height - 1.0);
else
    int_mask = (d_bdry >= 0.6) & (z >= 3.0) & (z <= 17.0);
end

dx_bdry = dx(bdry_mask);
dx_int  = dx(int_mask);
bar_ratio = mean(abs(dx_bdry)) / max(1e-12, mean(abs(dx_int)));

% Interior background dispersion via robust MAD
med_int = median(dx_int);
mad_int = 1.4826 * median(abs(dx_int - med_int));

min_int = min(dx_int);
max_int = max(dx_int);
if min_int < 0
    peak_anom = -min_int;
    neg_core = dx_int(dx_int < 0.35 * min_int);
    cnr_int = abs(mean(neg_core) - med_int) / max(1e-12, mad_int);
else
    peak_anom = 0;
    cnr_int = 0;
end

neg_energy = sum(vols(int_mask & dx < 0) .* (dx(int_mask & dx < 0).^2));
pos_energy = sum(vols(int_mask & dx > 0) .* (dx(int_mask & dx > 0).^2));
pos_neg_ratio = neg_energy / max(1e-18, pos_energy);

% 3D Connected components of low-conductivity bone segments inside interior ROI
n_pieces = 0;
pieces = struct('elems', {}, 'vol_cm3', {}, 'centroid', {}, 'z_min', {}, 'z_max', {}, 'mean_dx', {});
if min_int < -1e-6
    seg_idx = find(int_mask & (dx < th_frac * min_int));
    if numel(seg_idx) >= min_elems
        % Two tetrahedra in seg_idx are connected if they share at least 1 node (fast sparse graph)
        sub_elems = elems(seg_idx, :);
        ns = size(sub_elems, 1);
        S = sparse(repmat((1:ns)', 4, 1), double(sub_elems(:)), 1, ns, size(nodes, 1));
        Adj = (S * S') > 0;
        Adj = Adj - diag(diag(Adj));
        comp = conncomp(graph(Adj));
        uc = unique(comp);
        for k = 1:numel(uc)
            loc = (comp == uc(k));
            if sum(loc) >= min_elems
                e_ids = seg_idx(loc);
                w_v = vols(e_ids);
                c_xyz = sum(centroids(e_ids, :) .* w_v, 1) / sum(w_v);
                entry.elems = sum(loc);
                entry.vol_cm3 = sum(w_v);
                entry.centroid = c_xyz;
                entry.z_min = min(centroids(e_ids, 3));
                entry.z_max = max(centroids(e_ids, 3));
                entry.mean_dx = sum(dx(e_ids) .* w_v) / sum(w_v);
                n_pieces = n_pieces + 1;
                pieces(n_pieces) = entry;
            end
        end
        % Sort pieces by volume descending
        if n_pieces > 1
            [~, ord] = sort([pieces.vol_cm3], 'descend');
            pieces = pieces(ord);
        end
    end
end

metrics = struct();
metrics.corr_vh_vi = corr_val;
metrics.rel_fwd_residual = rel_res;
metrics.boundary_interior_ratio = bar_ratio;
metrics.cnr_interior = cnr_int;
metrics.min_delta_sigma_int = min_int;
metrics.max_delta_sigma_int = max_int;
metrics.median_int = med_int;
metrics.mad_int = mad_int;
metrics.pos_neg_energy_ratio = pos_neg_ratio;
metrics.peak_anom_int = peak_anom;
metrics.n_pieces = n_pieces;
metrics.pieces = pieces;
end
