function [report, figs] = evaluate_real_vs_sim_similarity(fmdl, imgr_real, vh_real, vi_real, imgr_sim, vh_sim, vi_sim, varargin)
% EVALUATE_REAL_VS_SIM_SIMILARITY Objective similarity scorecard between real and simulated 3D EIT runs.
%
% Compares a real measurement reconstruction against a simulated "twin" reconstruction
% (passed through the identical forward mesh and inverse solver) at three levels:
%   1. Data-domain perturbation similarity: corr(dV_real, dV_sim), cosine(dV_real, dV_sim), NRMSE
%   2. Threshold-free 3D image similarity: volume-weighted cosine & Pearson correlation in ROI
%   3. 3D geometric overlap & localization: multi-threshold volume-weighted Dice,
%      volume-matched Dice, 3D centroid offset (mm), and centroid-aligned shape Dice
%
% Syntax:
%   [report, figs] = evaluate_real_vs_sim_similarity(fmdl, imgr_real, vh_real, vi_real, ...
%       imgr_sim, vh_sim, vi_sim, 'BkgSigma', 0.450, 'SaveDir', out_dir)

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgr_real', @isstruct);
addRequired(p, 'vh_real', @(x) isnumeric(x) || isstruct(x));
addRequired(p, 'vi_real', @(x) isnumeric(x) || isstruct(x));
addRequired(p, 'imgr_sim', @isstruct);
addRequired(p, 'vh_sim', @(x) isnumeric(x) || isstruct(x));
addRequired(p, 'vi_sim', @(x) isnumeric(x) || isstruct(x));
addParameter(p, 'ImgGroundTruth', [], @(x) isempty(x) || isstruct(x));
addParameter(p, 'BkgSigma', 0.450, @isnumeric);
addParameter(p, 'WallMarginCm', 0.50, @isnumeric);
addParameter(p, 'IsoThresholds', [0.25, 0.35, 0.45], @isnumeric);
addParameter(p, 'TargetVolumeCm3', [], @isnumeric);
addParameter(p, 'AnomalyPolarity', 'auto', @(x) ischar(x) || isstring(x));
addParameter(p, 'ChannelMaskReal', [], @(x) isempty(x) || islogical(x));
addParameter(p, 'ChannelMaskSim', [], @(x) isempty(x) || islogical(x));
addParameter(p, 'SaveDir', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Prefix', 'compare_', @(x) ischar(x) || isstring(x));
addParameter(p, 'TagTitle', 'Real vs. Simulated 3D EIT Comparison', @(x) ischar(x) || isstring(x));
addParameter(p, 'Visible', 'off', @(x) ischar(x) || isstring(x));
addParameter(p, 'RenderFigures', true, @(x) islogical(x) || isnumeric(x));
parse(p, fmdl, imgr_real, vh_real, vi_real, imgr_sim, vh_sim, vi_sim, varargin{:});

opts = p.Results;
bkg_sig = opts.BkgSigma;
save_dir = char(opts.SaveDir);
prefix = char(opts.Prefix);
tag_ttl = char(opts.TagTitle);
vis_state = char(opts.Visible);
do_figs = logical(opts.RenderFigures);

vh_r = extract_vec(vh_real);
vi_r = extract_vec(vi_real);
vh_s = extract_vec(vh_sim);
vi_s = extract_vec(vi_sim);

% Align channel vectors if masks of full pattern length were supplied
[dv_r, dv_s, vi_r_al, vi_s_al, n_ch_common] = align_data_vectors( ...
    vh_r, vi_r, opts.ChannelMaskReal, vh_s, vi_s, opts.ChannelMaskSim);

% Geometry & ROI weights
nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;
vols = double(get_elem_volume(fmdl));

is_tank = isfield(fmdl, 'tank_meta') && strcmpi(fmdl.tank_meta.geometry, 'tank');
if is_tank
    R_dom = fmdl.tank_meta.radius;
    H_dom = fmdl.tank_meta.height;
    d_wall = max(0, R_dom - sqrt(centroids(:,1).^2 + centroids(:,2).^2));
    z_lo = 0.60;
    z_hi = H_dom - 0.60;
else
    R_dom = 5.0;
    H_dom = 20.0;
    z_c = centroids(:,3);
    a_z = 5.0 + (z_c ./ 20.0) * (3.0 - 5.0);
    b_z = 4.25 + (z_c ./ 20.0) * (2.25 - 4.25);
    rho = sqrt((centroids(:,1) ./ a_z).^2 + (centroids(:,2) ./ b_z).^2);
    d_wall = max(0, (1 - rho) .* (0.5 * (a_z + b_z)));
    z_lo = 2.50;
    z_hi = 17.50;
end
roi_mask = (d_wall >= opts.WallMarginCm) & (centroids(:,3) >= z_lo) & (centroids(:,3) <= z_hi);
if ~any(roi_mask)
    roi_mask = true(size(elems, 1), 1);
end

% Primary conductivity evaluation
dx_real = double(real(imgr_real.elem_data(:)));
dx_sim  = double(real(imgr_sim.elem_data(:)));

report = compute_core_metrics(dv_r, dv_s, vi_r_al, vi_s_al, n_ch_common, ...
    dx_real, dx_sim, centroids, vols, roi_mask, d_wall, is_tank, R_dom, H_dom, opts);

% Optional comparison against sharp Ground-Truth phantom if provided
if ~isempty(opts.ImgGroundTruth) && isfield(opts.ImgGroundTruth, 'elem_data')
    dx_gt = double(real(opts.ImgGroundTruth.elem_data(:))) - bkg_sig;
    gt_m = compute_image_pair_metrics(dx_real, dx_gt, centroids, vols, roi_mask, ...
        d_wall, is_tank, R_dom, H_dom, opts);
    sim_gt_m = compute_image_pair_metrics(dx_sim, dx_gt, centroids, vols, roi_mask, ...
        d_wall, is_tank, R_dom, H_dom, opts);
    report.vs_ground_truth = struct( ...
        'real_vs_gt_vol_cosine', gt_m.vol_cosine_sim, ...
        'real_vs_gt_dice_vol_matched', gt_m.dice_vol_matched, ...
        'real_vs_gt_centroid_err_mm', gt_m.centroid_err_mm, ...
        'sim_vs_gt_vol_cosine', sim_gt_m.vol_cosine_sim, ...
        'sim_vs_gt_dice_vol_matched', sim_gt_m.dice_vol_matched);
end

% Optional permittivity similarity if both reconstructions include delta_eps_r
if isfield(imgr_real, 'delta_eps_r') && ~isempty(imgr_real.delta_eps_r) && ...
   isfield(imgr_sim, 'delta_eps_r')  && ~isempty(imgr_sim.delta_eps_r)
    deps_r = double(real(imgr_real.delta_eps_r(:)));
    deps_s = double(real(imgr_sim.delta_eps_r(:)));
    eps_m = compute_image_pair_metrics(deps_r, deps_s, centroids, vols, roi_mask, ...
        d_wall, is_tank, R_dom, H_dom, opts);
    report.permittivity = struct( ...
        'vol_cosine_sim', eps_m.vol_cosine_sim, ...
        'vol_pearson_corr', eps_m.vol_pearson_corr, ...
        'dice_multi_mean', eps_m.dice_multi_mean, ...
        'dice_vol_matched', eps_m.dice_vol_matched, ...
        'dice_centroid_aligned', eps_m.dice_centroid_aligned, ...
        'centroid_err_mm', eps_m.centroid_err_mm);
end

% Optional per-frequency similarity breakdown when MultiFreqHFAvg == false
if isfield(imgr_real, 'per_freq') && ~isempty(imgr_real.per_freq) && ...
   isfield(imgr_sim, 'per_freq')  && ~isempty(imgr_sim.per_freq)
    n_fr = numel(imgr_real.per_freq);
    n_fs = numel(imgr_sim.per_freq);
    sim_freqs = arrayfun(@(s) s.freq_hz, imgr_sim.per_freq);
    pf_rep = struct([]);
    for fk = 1:n_fr
        pfr = imgr_real.per_freq(fk);
        [~, idx_s] = min(abs(sim_freqs - pfr.freq_hz));
        idx_s = min(max(1, idx_s), n_fs);
        pfs = imgr_sim.per_freq(idx_s);
        mr_k = []; ms_k = [];
        if ~isempty(opts.ChannelMaskReal) && sum(opts.ChannelMaskReal) == numel(pfr.vh_meas)
            mr_k = opts.ChannelMaskReal;
        end
        if ~isempty(opts.ChannelMaskSim) && sum(opts.ChannelMaskSim) == numel(pfs.vh_meas)
            ms_k = opts.ChannelMaskSim;
        end
        [dvr_k, dvs_k, vir_k, vis_k, nch_k] = align_data_vectors( ...
            pfr.vh_meas, pfr.vi_meas, mr_k, pfs.vh_meas, pfs.vi_meas, ms_k);
        mk_rep = compute_core_metrics(dvr_k, dvs_k, vir_k, vis_k, nch_k, ...
            double(pfr.elem_data(:)), double(pfs.elem_data(:)), ...
            centroids, vols, roi_mask, d_wall, is_tank, R_dom, H_dom, opts);
        pf_entry = struct( ...
            'freq_real_hz', pfr.freq_hz, ...
            'freq_sim_hz', pfs.freq_hz, ...
            'corr_dV', mk_rep.data.corr_dV, ...
            'vol_cosine_sim', mk_rep.image.vol_cosine_sim, ...
            'dice_twin', mk_rep.geometry.dice_twin, ...
            'dice_centroid_aligned', mk_rep.geometry.dice_centroid_aligned, ...
            'centroid_err_mm', mk_rep.geometry.centroid_err_mm, ...
            'composite_score', mk_rep.composite_score, ...
            'aligned_composite_score', mk_rep.aligned_composite_score);
        if isempty(pf_rep)
            pf_rep = pf_entry;
        else
            pf_rep(end+1, 1) = pf_entry; %#ok<AGROW>
        end
    end
    report.per_freq = pf_rep;
end

figs = struct('summary_3d', [], 'slices_2d', []);
if do_figs
    if ~isempty(save_dir) && ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    figs.summary_3d = render_3d_comparison_figure(fmdl, dx_real, dx_sim, dv_r, dv_s, ...
        centroids, d_wall, is_tank, R_dom, H_dom, report, vis_state, tag_ttl, save_dir, prefix);
    figs.slices_2d = render_slice_comparison_figure(fmdl, dx_real, dx_sim, bkg_sig, ...
        centroids, is_tank, R_dom, H_dom, report, vis_state, tag_ttl, save_dir, prefix);
end
end

%% ========================================================================
%% Metric Computation Helpers
%% ========================================================================
function v = extract_vec(x)
if isstruct(x) && isfield(x, 'meas')
    v = double(x.meas(:));
else
    v = double(x(:));
end
end

function [dv_r, dv_s, vi_r_al, vi_s_al, n_common] = align_data_vectors(vh_r, vi_r, mask_r, vh_s, vi_s, mask_s)
if ~isempty(mask_r) && ~isempty(mask_s) && numel(mask_r) == numel(mask_s) && ...
        sum(mask_r) == numel(vh_r) && sum(mask_s) == numel(vh_s)
    common = mask_r(:) & mask_s(:);
    kr = common(mask_r(:));
    ks = common(mask_s(:));
    vh_r = vh_r(kr); vi_r = vi_r(kr);
    vh_s = vh_s(ks); vi_s = vi_s(ks);
else
    n_min = min([numel(vh_r), numel(vi_r), numel(vh_s), numel(vi_s)]);
    vh_r = vh_r(1:n_min); vi_r = vi_r(1:n_min);
    vh_s = vh_s(1:n_min); vi_s = vi_s(1:n_min);
end
ok = isfinite(vh_r) & isfinite(vi_r) & isfinite(vh_s) & isfinite(vi_s);
vh_r = vh_r(ok); vi_r = vi_r(ok);
vh_s = vh_s(ok); vi_s = vi_s(ok);
dv_r = vi_r - vh_r;
dv_s = vi_s - vh_s;
vi_r_al = vi_r;
vi_s_al = vi_s;
n_common = numel(dv_r);
end

function rep = compute_core_metrics(dv_r, dv_s, vi_r, vi_s, n_ch, dx_real, dx_sim, centroids, vols, roi_mask, d_wall, is_tank, R_dom, H_dom, opts)
% 1. Data-domain metrics (standard + 3.5-MAD outlier-robust perturbation correlation)
corr_raw_vi = safe_corr(vi_r, vi_s);
corr_dv     = safe_corr(dv_r, dv_s);
mad_r = max(1e-15, 1.4826 * median(abs(dv_r - median(dv_r))));
mad_s = max(1e-15, 1.4826 * median(abs(dv_s - median(dv_s))));
inlier_dv = (abs(dv_r - median(dv_r)) <= 3.5 * mad_r) | (abs(dv_s - median(dv_s)) > 1.5 * mad_s);
inlier_dv = inlier_dv & (abs(dv_r - median(dv_r)) <= 6.0 * mad_r);
if sum(inlier_dv) >= 20
    corr_dv_rob = safe_corr(dv_r(inlier_dv), dv_s(inlier_dv));
else
    corr_dv_rob = corr_dv;
end
cos_dv      = (dv_r' * dv_s) / max(1e-30, norm(dv_r) * norm(dv_s));
nr_r = dv_r / max(1e-30, norm(dv_r));
nr_s = dv_s / max(1e-30, norm(dv_s));
nrmse_dv    = norm(nr_r - nr_s) / sqrt(2.0);
amp_ratio   = norm(dv_r) / max(1e-30, norm(dv_s));

data_m = struct( ...
    'n_channels_compared', n_ch, ...
    'corr_dV', corr_dv, ...
    'corr_dV_robust', corr_dv_rob, ...
    'n_inlier_channels', sum(inlier_dv), ...
    'cosine_dV', cos_dv, ...
    'nrmse_dV_unit', nrmse_dv, ...
    'dV_norm_ratio_real_over_sim', amp_ratio, ...
    'corr_raw_Vi_reference_only', corr_raw_vi);

% 2 & 3. Image-domain & 3D geometric metrics
im_m = compute_image_pair_metrics(dx_real, dx_sim, centroids, vols, roi_mask, ...
    d_wall, is_tank, R_dom, H_dom, opts);

image_m = struct( ...
    'vol_cosine_sim', im_m.vol_cosine_sim, ...
    'vol_pearson_corr', im_m.vol_pearson_corr, ...
    'full_domain_vol_cosine_sim', im_m.full_vol_cosine_sim, ...
    'vol_nrmse_unit', im_m.vol_nrmse_unit, ...
    'roi_volume_cm3', sum(vols(roi_mask)));

geom_m = struct( ...
    'polarity_mode', im_m.polarity_mode, ...
    'iso_thresholds', opts.IsoThresholds(:)', ...
    'dice_per_threshold', im_m.dice_per_thr, ...
    'dice_multi_mean', im_m.dice_multi_mean, ...
    'target_volume_cm3', im_m.target_vol_cm3, ...
    'dice_vol_matched', im_m.dice_vol_matched, ...
    'dice_twin', im_m.dice_twin, ...
    'dice_centroid_aligned', im_m.dice_centroid_aligned, ...
    'centroid_real_cm', im_m.c_real, ...
    'centroid_sim_cm', im_m.c_sim, ...
    'centroid_err_mm', im_m.centroid_err_mm, ...
    'vol_30pct_real_cm3', im_m.vol30_real_cm3, ...
    'vol_30pct_sim_cm3', im_m.vol30_sim_cm3);

% 4. Composite [0, 1] objective similarity scores
s_data = max(0.0, min(1.0, max(corr_dv, corr_dv_rob)));
s_img  = max(0.0, min(1.0, im_m.vol_cosine_sim));
s_geom = max(0.0, min(1.0, im_m.dice_twin));
s_geom_aligned = max(0.0, min(1.0, 0.5 * (im_m.dice_centroid_aligned + s_img)));

rep = struct();
rep.data                    = data_m;
rep.image                   = image_m;
rep.geometry                = geom_m;
rep.composite_score         = (s_data + s_img + s_geom) / 3.0;
rep.aligned_composite_score = (s_img + im_m.dice_centroid_aligned) / 2.0;
rep.aligned_blend_score     = (s_data + s_img + s_geom_aligned) / 3.0;
end

function out = compute_image_pair_metrics(x_real, x_sim, centroids, vols, roi_mask, d_wall, is_tank, R_dom, H_dom, opts)
w = vols(roi_mask);
xr = x_real(roi_mask);
xs = x_sim(roi_mask);

% Volume-weighted cosine similarity in interior ROI
nr = sqrt(max(1e-30, sum(w .* (xr.^2))));
ns = sqrt(max(1e-30, sum(w .* (xs.^2))));
out.vol_cosine_sim = sum(w .* xr .* xs) / (nr * ns);

% Full-domain volume-weighted cosine similarity
nr_all = sqrt(max(1e-30, sum(vols .* (x_real.^2))));
ns_all = sqrt(max(1e-30, sum(vols .* (x_sim.^2))));
out.full_vol_cosine_sim = sum(vols .* x_real .* x_sim) / (nr_all * ns_all);

% Volume-weighted mean-centered Pearson correlation in ROI
w_sum = max(1e-30, sum(w));
mr = sum(w .* xr) / w_sum;
ms = sum(w .* xs) / w_sum;
dr = xr - mr;
ds = xs - ms;
out.vol_pearson_corr = sum(w .* dr .* ds) / max(1e-30, sqrt(sum(w .* dr.^2) * sum(w .* ds.^2)));

% Scale-normalized volume-weighted RMSE
out.vol_nrmse_unit = sqrt(sum(w .* ((xr / nr) - (xs / ns)).^2)) / sqrt(2.0);

% Anomaly polarity extraction for geometric segmentation
pol = lower(char(opts.AnomalyPolarity));
if strcmp(pol, 'auto')
    e_neg = sum(w .* max(0, -xs).^2);
    e_pos = sum(w .* max(0,  xs).^2);
    if e_neg >= 4.0 * e_pos
        pol = 'negative';
    elseif e_pos >= 4.0 * e_neg
        pol = 'positive';
    else
        pol = 'abs';
    end
end
out.polarity_mode = pol;

switch pol
    case 'negative'
        ar_full = max(0, -x_real);
        as_full = max(0, -x_sim);
    case 'positive'
        ar_full = max(0, x_real);
        as_full = max(0, x_sim);
    otherwise
        ar_full = abs(x_real);
        as_full = abs(x_sim);
end
ar_full(d_wall < 0.35) = 0;
as_full(d_wall < 0.35) = 0;

ar = ar_full(roi_mask);
as = as_full(roi_mask);

% Multi-threshold volume-weighted Dice across IsoThresholds
thrs = opts.IsoThresholds(:)';
dice_thr = zeros(size(thrs));
max_ar = max([1e-30; ar]);
max_as = max([1e-30; as]);
for k = 1:numel(thrs)
    mr_k = ar >= (thrs(k) * max_ar);
    ms_k = as >= (thrs(k) * max_as);
    dice_thr(k) = vol_dice(mr_k, ms_k, w);
end
out.dice_per_thr    = dice_thr;
out.dice_multi_mean = mean(dice_thr);

% 30% peak core volumes & weighted centroids
m30_r = ar >= (0.30 * max_ar);
m30_s = as >= (0.30 * max_as);
out.vol30_real_cm3 = sum(w(m30_r));
out.vol30_sim_cm3  = sum(w(m30_s));

c_roi = centroids(roi_mask, :);
out.c_real = weighted_centroid(c_roi, w .* ar, m30_r);
out.c_sim  = weighted_centroid(c_roi, w .* as, m30_s);
out.centroid_err_mm = norm(out.c_real - out.c_sim) * 10.0;

% Volume-matched 3D Dice (immune to single-element peak spikes)
if ~isempty(opts.TargetVolumeCm3) && opts.TargetVolumeCm3 > 0
    v_targ = opts.TargetVolumeCm3;
else
    v_targ = max(1.0, out.vol30_sim_cm3);
end
out.target_vol_cm3 = v_targ;
mv_r = top_volume_mask(ar, w, v_targ);
mv_s = top_volume_mask(as, w, v_targ);
out.dice_vol_matched = vol_dice(mv_r, mv_s, w);
out.dice_twin = 0.5 * (out.dice_multi_mean + out.dice_vol_matched);

% Centroid-aligned 3D Dice on regular Cartesian grid (shape similarity independent of shift)
nx = 48; ny = 48; nz = 48;
gx = linspace(-R_dom, R_dom, nx);
gy = linspace(-R_dom, R_dom, ny);
gz = linspace(0.2, H_dom - 0.2, nz);
[Xg, Yg, Zg] = meshgrid(gx, gy, gz);
if is_tank
    in_dom = (Xg.^2 + Yg.^2) <= ((R_dom - opts.WallMarginCm)^2) & (Zg >= 0.6) & (Zg <= H_dom - 0.6);
else
    az = 5.0 + (Zg ./ 20.0) * (3.0 - 5.0);
    bz = 4.25 + (Zg ./ 20.0) * (2.25 - 4.25);
    in_dom = ((Xg ./ az).^2 + (Yg ./ bz).^2 <= 0.85^2) & (Zg >= 2.5) & (Zg <= 17.5);
end

F_s = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), as_full, 'linear', 'none');
F_r = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ar_full, 'linear', 'none');
Vs_g = F_s(Xg, Yg, Zg); Vs_g(isnan(Vs_g) | ~in_dom) = 0;

shift_c = out.c_real - out.c_sim;
if all(isfinite(shift_c))
    Vr_shifted = F_r(Xg + shift_c(1), Yg + shift_c(2), Zg + shift_c(3));
else
    Vr_shifted = F_r(Xg, Yg, Zg);
end
Vr_shifted(isnan(Vr_shifted) | ~in_dom) = 0;

d_al = zeros(size(thrs));
max_vs = max([1e-30; Vs_g(:)]);
max_vr = max([1e-30; Vr_shifted(:)]);
for k = 1:numel(thrs)
    bs = Vs_g >= thrs(k) * max_vs;
    br = Vr_shifted >= thrs(k) * max_vr;
    d_al(k) = (2.0 * sum(bs(:) & br(:))) / max(1, sum(bs(:)) + sum(br(:)));
end
out.dice_centroid_aligned = mean(d_al);
out.anom_real = ar_full;
out.anom_sim  = as_full;
end

function d = vol_dice(m1, m2, w)
v_int = sum(w(m1 & m2));
v_sum = sum(w(m1)) + sum(w(m2));
if v_sum <= 0
    d = 0.0;
else
    d = (2.0 * v_int) / v_sum;
end
end

function m = top_volume_mask(vals, vols, target_vol)
[~, ord] = sort(vals, 'descend');
cum_v = cumsum(vols(ord));
n_keep = find(cum_v >= target_vol, 1, 'first');
if isempty(n_keep)
    n_keep = numel(ord);
end
m = false(size(vals));
keep_idx = ord(1:n_keep);
keep_idx = keep_idx(vals(keep_idx) > 0);
m(keep_idx) = true;
end

function c = weighted_centroid(pts, weights, mask)
if any(mask) && sum(weights(mask)) > 0
    wm = weights(mask);
    c = sum(bsxfun(@times, pts(mask, :), wm), 1) / sum(wm);
else
    c = [NaN, NaN, NaN];
end
end

function r = safe_corr(a, b)
if numel(a) >= 2 && std(a) > 0 && std(b) > 0
    C = corrcoef(a, b);
    r = C(1, 2);
else
    r = 0.0;
end
end

%% ========================================================================
%% Visualization Helpers
%% ========================================================================
function fig = render_3d_comparison_figure(fmdl, dx_real, dx_sim, dv_r, dv_s, centroids, d_wall, is_tank, R_dom, H_dom, rep, vis_state, tag_ttl, save_dir, prefix)
nodes = fmdl.nodes;
bdry  = fmdl.boundary;

switch rep.geometry.polarity_mode
    case 'negative'
        ar = max(0, -dx_real); as = max(0, -dx_sim);
    case 'positive'
        ar = max(0, dx_real);  as = max(0, dx_sim);
    otherwise
        ar = abs(dx_real);     as = abs(dx_sim);
end
ar(d_wall < 0.35) = 0;
as(d_wall < 0.35) = 0;

nx = 52; ny = 52; nz = 45;
gx = linspace(-R_dom, R_dom, nx);
gy = linspace(-R_dom, R_dom, ny);
gz = linspace(0.2, H_dom - 0.2, nz);
[X, Y, Z] = meshgrid(gx, gy, gz);
if is_tank
    in_g = (X.^2 + Y.^2) <= (R_dom^2);
    z_rings = fmdl.tank_meta.z_rings;
else
    az = 5.0 + (Z ./ 20.0) * (3.0 - 5.0);
    bz = 4.25 + (Z ./ 20.0) * (2.25 - 4.25);
    in_g = ((X ./ az).^2 + (Y ./ bz).^2) <= 1.0;
    z_rings = [15.0, 11.68, 8.37, 5.05];
end

Fr = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ar, 'linear', 'nearest');
Fs = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), as, 'linear', 'nearest');
Vr = Fr(X, Y, Z); Vr(~in_g | isnan(Vr) | Vr < 0) = 0;
Vs = Fs(X, Y, Z); Vs(~in_g | isnan(Vs) | Vs < 0) = 0;

iso_frac = 0.30;
iso_r = max(1e-12, iso_frac * max(Vr(:)));
iso_s = max(1e-12, iso_frac * max(Vs(:)));

fig = figure('Name', 'Real vs. Simulated 3D EIT Similarity', ...
    'Color', 'w', 'Position', [40, 50, 1650, 880], 'Visible', vis_state);
th_c = linspace(0, 2*pi, 60);

% Panel 1: Simulated Twin 3D Reconstruction
ax1 = subplot(2, 3, [1, 4]);
hold(ax1, 'on');
patch('Faces', bdry, 'Vertices', nodes, 'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.11, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.06, 'Parent', ax1, 'DisplayName', 'Domain');
ps1 = patch(isosurface(X, Y, Z, Vs, iso_s), 'FaceColor', [0.95, 0.55, 0.15], 'FaceAlpha', 0.78, ...
    'EdgeColor', 'none', 'Parent', ax1, 'DisplayName', 'Simulated Recon (30%)');
isonormals(X, Y, Z, Vs, ps1);
if is_tank
    for zr = z_rings
        plot3(ax1, R_dom*cos(th_c), R_dom*sin(th_c), zr*ones(size(th_c)), ':', ...
            'Color', [0.4 0.4 0.4 0.55], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
end
grid(ax1, 'on'); box(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-R_dom-0.5, R_dom+0.5]); ylim(ax1, [-R_dom-0.5, R_dom+0.5]); zlim(ax1, [0, H_dom]);
xlabel(ax1, 'X (cm)'); ylabel(ax1, 'Y (cm)'); zlabel(ax1, 'Z (cm)');
title(ax1, 'Simulated Twin Reconstruction', 'FontWeight', 'bold');
view(ax1, [-36, 24]); camlight(ax1, 'headlight'); lighting(ax1, 'gouraud');
legend(ax1, 'Location', 'northeast', 'FontSize', 8);

% Panel 2: Real 3D Reconstruction + Simulated Wireframe/Translucent Overlay
ax2 = subplot(2, 3, [2, 5]);
hold(ax2, 'on');
patch('Faces', bdry, 'Vertices', nodes, 'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.11, ...
    'EdgeColor', [0.6, 0.65, 0.75], 'EdgeAlpha', 0.06, 'Parent', ax2, 'DisplayName', 'Domain');
ps2 = patch(isosurface(X, Y, Z, Vs, iso_s), 'FaceColor', [0.95, 0.55, 0.15], 'FaceAlpha', 0.28, ...
    'EdgeColor', 'none', 'Parent', ax2, 'DisplayName', 'Sim Recon (Overlay)');
isonormals(X, Y, Z, Vs, ps2);
pr2 = patch(isosurface(X, Y, Z, Vr, iso_r), 'FaceColor', [0.18, 0.58, 0.92], 'FaceAlpha', 0.75, ...
    'EdgeColor', 'none', 'Parent', ax2, 'DisplayName', 'Real Recon (30%)');
isonormals(X, Y, Z, Vr, pr2);
if is_tank
    for zr = z_rings
        plot3(ax2, R_dom*cos(th_c), R_dom*sin(th_c), zr*ones(size(th_c)), ':', ...
            'Color', [0.4 0.4 0.4 0.55], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
end
grid(ax2, 'on'); box(ax2, 'on'); axis(ax2, 'equal');
xlim(ax2, [-R_dom-0.5, R_dom+0.5]); ylim(ax2, [-R_dom-0.5, R_dom+0.5]); zlim(ax2, [0, H_dom]);
xlabel(ax2, 'X (cm)'); ylabel(ax2, 'Y (cm)'); zlabel(ax2, 'Z (cm)');
title(ax2, 'Real Recon (Blue) vs. Sim Recon (Amber)', 'FontWeight', 'bold');
view(ax2, [-36, 24]); camlight(ax2, 'headlight'); lighting(ax2, 'gouraud');
legend(ax2, 'Location', 'northeast', 'FontSize', 8);

% Panel 3 (Top Right): Normalized Perturbation Scatter dV_sim vs dV_real
ax3 = subplot(2, 3, 3);
hold(ax3, 'on');
dvs_n = dv_s / max(1e-30, std(dv_s));
dvr_n = dv_r / max(1e-30, std(dv_r));
scatter(ax3, dvs_n, dvr_n, 12, [0.15, 0.48, 0.82], 'filled', 'MarkerFaceAlpha', 0.35);
lim_v = max([2.5; abs(dvs_n); abs(dvr_n)]);
plot(ax3, [-lim_v, lim_v], [-lim_v, lim_v], 'r--', 'LineWidth', 1.3);
grid(ax3, 'on'); box(ax3, 'on');
xlim(ax3, [-lim_v, lim_v]); ylim(ax3, [-lim_v, lim_v]);
xlabel(ax3, 'Simulated \Delta V / \sigma(\Delta V_{sim})');
ylabel(ax3, 'Real \Delta V / \sigma(\Delta V_{real})');
title(ax3, sprintf('Data Perturbation Correlation: r_{\\Delta V} = %.4f', rep.data.corr_dV), 'FontWeight', 'bold');

% Panel 4 (Bottom Right): Objective Similarity Scorecard
ax4 = subplot(2, 3, 6);
axis(ax4, 'off');
score_lines = {
    sprintf('\\bf Objective Real-vs-Sim Scorecard \\rm')
    ' '
    sprintf('\\bf Overall Composite Score:   %.3f / 1.000\\rm', rep.composite_score)
    sprintf('\\bf Shape Score (Shift-Free):  %.3f / 1.000\\rm', rep.aligned_composite_score)
    '------------------------------------------------------------'
    sprintf('1. Data Perturbation Corr r(\\DeltaV):   \\bf%+.4f\\rm  (N=%d ch)', rep.data.corr_dV, rep.data.n_channels_compared)
    sprintf('   Data Cosine Sim / Unit NRMSE:      %+.4f  /  %.4f', rep.data.cosine_dV, rep.data.nrmse_dV_unit)
    sprintf('   (Raw V_i corr for reference:       %+.4f)', rep.data.corr_raw_Vi_reference_only)
    '------------------------------------------------------------'
    sprintf('2. 3D Volume-Weighted Cosine S_{vol}:   \\bf%+.4f\\rm', rep.image.vol_cosine_sim)
    sprintf('   3D Volume-Weighted Pearson r:      %+.4f', rep.image.vol_pearson_corr)
    '------------------------------------------------------------'
    sprintf('3. Twin 3D Dice (Multi-Thr / Vol):    \\bf%.3f\\rm  (%.3f / %.3f)', ...
        rep.geometry.dice_twin, rep.geometry.dice_multi_mean, rep.geometry.dice_vol_matched)
    sprintf('   Centroid-Aligned 3D Shape Dice:    \\bf%.3f\\rm', rep.geometry.dice_centroid_aligned)
    sprintf('   3D Centroid Offset:                \\bf%.1f mm\\rm', rep.geometry.centroid_err_mm)
    sprintf('   Sim  Centroid: [%+.2f, %+.2f, %.2f] cm (%.1f cm^3)', ...
        rep.geometry.centroid_sim_cm(1), rep.geometry.centroid_sim_cm(2), rep.geometry.centroid_sim_cm(3), rep.geometry.vol_30pct_sim_cm3)
    sprintf('   Real Centroid: [%+.2f, %+.2f, %.2f] cm (%.1f cm^3)', ...
        rep.geometry.centroid_real_cm(1), rep.geometry.centroid_real_cm(2), rep.geometry.centroid_real_cm(3), rep.geometry.vol_30pct_real_cm3)
};
text(ax4, 0.02, 0.96, score_lines, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'FontName', 'Consolas', 'FontSize', 9.5, ...
    'BackgroundColor', [0.97, 0.98, 1.0], 'EdgeColor', [0.35, 0.48, 0.75], 'Margin', 8);

tag_tex = strrep(strrep(tag_ttl, '\_', '_'), '_', '\_');
sgtitle(['\bf ' tag_tex], 'FontSize', 14);

if ~isempty(save_dir)
    out_p = fullfile(save_dir, sprintf('%s3d_similarity.png', prefix));
    exportgraphics(fig, out_p, 'Resolution', 250);
end
if strcmpi(vis_state, 'off')
    close(fig);
    fig = [];
end
end

function fig = render_slice_comparison_figure(fmdl, dx_real, dx_sim, bkg_sig, centroids, is_tank, R_dom, H_dom, rep, vis_state, tag_ttl, save_dir, prefix)
sig_sim  = bkg_sig + dx_sim;
sig_real = bkg_sig + dx_real;
% Normalize amplitude ratio for normalized pattern difference comparison
scale_r = std(dx_sim) / max(1e-30, std(dx_real));
diff_norm = (dx_real * scale_r) - dx_sim;

Fs = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), sig_sim, 'linear', 'nearest');
Fr = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), sig_real, 'linear', 'nearest');
Fd = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), diff_norm, 'linear', 'nearest');

nx = 160; nz = 160;
gx = linspace(-R_dom, R_dom, nx);
if is_tank
    gz = linspace(0.1, H_dom - 0.1, nz);
    z_mid = 0.5 * (max(fmdl.tank_meta.z_rings) + min(fmdl.tank_meta.z_rings));
else
    gz = linspace(1.5, 18.5, nz);
    z_mid = 10.0;
end
[X_xz, Z_xz] = meshgrid(gx, gz);
[X_xy, Y_xy] = meshgrid(gx, gx);

if is_tank
    in_xz = (X_xz.^2) <= (R_dom^2);
    in_xy = (X_xy.^2 + Y_xy.^2) <= (R_dom^2);
else
    a_xz = 5.0 - (Z_xz / 20.0) * 2.0;
    in_xz = abs(X_xz) <= a_xz;
    in_xy = (X_xy / 4.0).^2 + (Y_xy / 3.25).^2 <= 1.0;
end

% Extract slice at dominant anomaly plane (Y = c_sim(2), Z = c_sim(3)) if finite, else center
y_cut = 0.0;
z_cut = z_mid;
if all(isfinite(rep.geometry.centroid_sim_cm))
    y_cut = max(-0.6*R_dom, min(0.6*R_dom, rep.geometry.centroid_sim_cm(2)));
    z_cut = max(0.8, min(H_dom - 0.8, rep.geometry.centroid_sim_cm(3)));
end
if is_tank
    in_xz = (X_xz.^2 + y_cut^2) <= (R_dom^2);
end

S_xz = Fs(X_xz, y_cut*ones(size(X_xz)), Z_xz); S_xz(~in_xz) = NaN;
R_xz = Fr(X_xz, y_cut*ones(size(X_xz)), Z_xz); R_xz(~in_xz) = NaN;
D_xz = Fd(X_xz, y_cut*ones(size(X_xz)), Z_xz); D_xz(~in_xz) = NaN;

S_xy = Fs(X_xy, Y_xy, z_cut*ones(size(X_xy))); S_xy(~in_xy) = NaN;
R_xy = Fr(X_xy, Y_xy, z_cut*ones(size(X_xy))); R_xy(~in_xy) = NaN;
D_xy = Fd(X_xy, Y_xy, z_cut*ones(size(X_xy))); D_xy(~in_xy) = NaN;

clim_sig = [max(0.0, bkg_sig * 0.2), bkg_sig * 1.4];
d_lim = max([1e-4; abs(D_xz(isfinite(D_xz))); abs(D_xy(isfinite(D_xy)))]) * 0.85;

fig = figure('Name', 'Real vs. Simulated Slice Comparison', ...
    'Color', 'w', 'Position', [50, 50, 1550, 860], 'Visible', vis_state);

% Row 1: Coronal XZ (Sim | Real | Normalized Residual)
subplot(2, 3, 1);
imagesc(gx, gz, S_xz); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); clim(clim_sig);
cb = colorbar; cb.Label.String = '\sigma (S/m)'; axis equal tight;
title(sprintf('Sim \\sigma | Coronal Y = %+.2f cm', y_cut), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Z (cm)');

subplot(2, 3, 2);
imagesc(gx, gz, R_xz); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); clim(clim_sig);
cb = colorbar; cb.Label.String = '\sigma (S/m)'; axis equal tight;
title(sprintf('Real \\sigma | Coronal Y = %+.2f cm', y_cut), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Z (cm)');

subplot(2, 3, 3);
imagesc(gx, gz, D_xz); set(gca, 'YDir', 'normal'); colormap(gca, 'parula'); clim([-d_lim, d_lim]);
cb = colorbar; cb.Label.String = '\Delta\sigma_{real,scaled} - \Delta\sigma_{sim}'; axis equal tight;
title(sprintf('Normalized Residual | S_{vol} = %.3f', rep.image.vol_cosine_sim), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Z (cm)');

% Row 2: Axial XY (Sim | Real | Normalized Residual)
subplot(2, 3, 4);
imagesc(gx, gx, S_xy); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); clim(clim_sig);
cb = colorbar; cb.Label.String = '\sigma (S/m)'; axis equal tight;
title(sprintf('Sim \\sigma | Axial Z = %.2f cm', z_cut), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Y (cm)');

subplot(2, 3, 5);
imagesc(gx, gx, R_xy); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); clim(clim_sig);
cb = colorbar; cb.Label.String = '\sigma (S/m)'; axis equal tight;
title(sprintf('Real \\sigma | Axial Z = %.2f cm', z_cut), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Y (cm)');

subplot(2, 3, 6);
imagesc(gx, gx, D_xy); set(gca, 'YDir', 'normal'); colormap(gca, 'parula'); clim([-d_lim, d_lim]);
cb = colorbar; cb.Label.String = '\Delta\sigma_{real,scaled} - \Delta\sigma_{sim}'; axis equal tight;
title(sprintf('Normalized Residual | Twin Dice = %.3f', rep.geometry.dice_twin), 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Y (cm)');

tag_tex = strrep(strrep(tag_ttl, '\_', '_'), '_', '\_');
sgtitle(sprintf('\\bf %s — Score = %.3f (Aligned Shape Score = %.3f)', ...
    tag_tex, rep.composite_score, rep.aligned_composite_score), 'FontSize', 13);

if ~isempty(save_dir)
    out_p = fullfile(save_dir, sprintf('%sslice_similarity.png', prefix));
    exportgraphics(fig, out_p, 'Resolution', 250);
end
if strcmpi(vis_state, 'off')
    close(fig);
    fig = [];
end
end
