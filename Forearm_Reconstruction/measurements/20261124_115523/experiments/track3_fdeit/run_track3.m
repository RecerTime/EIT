% RUN_TRACK3 Track 3: Frequency-Difference EIT (fdEIT) Without Homogeneous Reference.
%
% Investigates multi-frequency fdEIT across [73, 207, 5013, 10355] Hz on
% hardware measurement session 20261124_115523 without a physical homogeneous
% phantom measurement, comparing:
%   1. Electrode pruning ({26}, {26,30}, {26,30,41,42}) + startup/reciprocity
%      outlier handling, plus binned SNR/reciprocity characterization.
%   2. Weighted complex & real fdEIT across narrow-band (5013->10355 Hz) and
%      wide-band (207->10355, 207->5013, 73->10355 Hz) pairs, comparing global,
%      per-stimulation, per-board-pair, log-ratio, OLS vs unbiased forward-
%      regression scaling, and reference-free phase alignment.
%   3. Dual complex admittivity (forearm_complex_fast_solver) & weighted real
%      Woodbury reconstructions across hp = [0.03, 0.08, 0.15] (+ 0.25) with
%      boundary-shell damping and both polarity checks (+dx and -dx).
%   4. Pure reference-free fdEIT vs Calibrated 10 kHz Model-Difference vs
%      Hybrid fdEIT + Calibrated 10 kHz Soft-Prior & Joint Measurement Fusion.
%
% Outputs written strictly inside track3_fdeit/:
%   - track3_summary.csv
%   - best_track3.mat
%   - track3_fdeit_comparison.png
%   - best_figures/ (6 standard PNGs for best Track 3 candidate)
%   - best_pure_figures/ (6 standard PNGs for best pure reference-free fdEIT)

clear; clc; close all;
maxNumCompThreads(2);

track_dir = fileparts(mfilename('fullpath'));
if isempty(track_dir); track_dir = pwd; end
exp_dir   = fileparts(track_dir);
meas_dir  = fileparts(exp_dir);
forearm_root = fileparts(fileparts(meas_dir));
repo_root = fileparts(forearm_root);

addpath(fullfile(forearm_root, 'functions'));
eidors_startup_path = fullfile(repo_root, 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m');
run(eidors_startup_path);

tmp_cache = fullfile(track_dir, 'eidors_tmp');
if ~exist(tmp_cache, 'dir'); mkdir(tmp_cache); end
eidors_cache('cache_path', tmp_cache);

fprintf('======================================================================\n');
fprintf('  TRACK 3: FREQUENCY-DIFFERENCE EIT (fdEIT) & HYBRID FUSION BENCHMARK\n');
fprintf('======================================================================\n');

%% 1. Load Shared Forward Model & Raw Multi-Frequency Measurement Data (Read-Only)
shared_path = fullfile(exp_dir, 'shared_acq_forward.mat');
fprintf('Loading shared forward model and measurements: %s\n', shared_path);
S = load(shared_path);

rm        = S.raw_meas;
vh_sim    = S.vh_hom_acq.meas;
fmdl      = S.fmdl_acq;
J         = S.J_hom_acq;
imgI_gt   = S.imgI_gt_acq;
T_cfg     = S.T_cfg;
d_bdry    = S.d_bdry;
centroids = S.centroids;
vols      = S.vols;
sigma_gel = S.sigma_gel;

freqs = rm.freqs(:)';  % [73, 207, 5013, 10355]
M     = numel(vh_sim);
N     = size(J, 2);
z_c   = centroids(:, 3);
int_mask = (d_bdry >= 0.6) & (z_c >= 3.0) & (z_c <= 17.0);

% Build stimulation ID vector (1..112) and board mapping
stim_id = zeros(M, 1);
sid = 1; stim_id(1) = 1;
for i = 2:M
    if rm.src_elec(i) ~= rm.src_elec(i-1) || rm.snk_elec(i) ~= rm.snk_elec(i-1)
        sid = sid + 1;
    end
    stim_id(i) = sid;
end
boards = T_cfg.board_id;
b_mpos = boards(rm.meas_pos_elec);
b_mneg = boards(rm.meas_neg_elec);

% Build exact reciprocity lookup table across all 2176 channels
stim_pairs = [rm.src_elec, rm.snk_elec];
meas_pairs = [rm.meas_pos_elec, rm.meas_neg_elec];
recip_idx = zeros(M, 1);
recip_sgn = zeros(M, 1);
for i = 1:M
    s_i = stim_pairs(i, :);
    m_i = meas_pairs(i, :);
    j1 = find(stim_pairs(:,1)==m_i(1) & stim_pairs(:,2)==m_i(2) & meas_pairs(:,1)==s_i(1) & meas_pairs(:,2)==s_i(2), 1);
    j2 = find(stim_pairs(:,1)==m_i(2) & stim_pairs(:,2)==m_i(1) & meas_pairs(:,1)==s_i(1) & meas_pairs(:,2)==s_i(2), 1);
    j3 = find(stim_pairs(:,1)==m_i(1) & stim_pairs(:,2)==m_i(2) & meas_pairs(:,1)==s_i(2) & meas_pairs(:,2)==s_i(1), 1);
    j4 = find(stim_pairs(:,1)==m_i(2) & stim_pairs(:,2)==m_i(1) & meas_pairs(:,1)==s_i(2) & meas_pairs(:,2)==s_i(1), 1);
    if ~isempty(j1); recip_idx(i) = j1; recip_sgn(i) = 1;
    elseif ~isempty(j2); recip_idx(i) = j2; recip_sgn(i) = -1;
    elseif ~isempty(j3); recip_idx(i) = j3; recip_sgn(i) = -1;
    elseif ~isempty(j4); recip_idx(i) = j4; recip_sgn(i) = 1;
    end
end
has_recip = recip_idx > 0;

%% 2. Electrode Pruning Progression & Multi-Frequency Diagnostics
prune_sets  = {[], [26], [26 30], [26 30 41 42]};
prune_names = {'all', 'prune_26', 'prune_26_30', 'prune_26_30_41_42'};
prune_stats = struct();

fprintf('\n--- 2.1 Electrode Pruning & Reciprocity Audit ---\n');
for p = 1:numel(prune_sets)
    bad_e = prune_sets{p};
    kp = ~(ismember(rm.src_elec, bad_e) | ismember(rm.snk_elec, bad_e) | ...
           ismember(rm.meas_pos_elec, bad_e) | ismember(rm.meas_neg_elec, bad_e));
    kp_rec = kp & has_recip;
    kp_rec(kp_rec) = kp(recip_idx(kp_rec));
    idx_r = find(kp_rec); p_r = recip_idx(idx_r); s_r = recip_sgn(idx_r);

    rec_corr_re  = zeros(1, 4);
    rec_corr_abs = zeros(1, 4);
    rec_rel_err  = zeros(1, 4);
    vh_corr_re   = zeros(1, 4);
    med_amp      = zeros(1, 4);
    for f = 1:4
        vc = rm.complex_v(:, f);
        vr = real(vc);
        rec_corr_re(f)  = safe_corr(vr(idx_r), s_r .* vr(p_r));
        rec_corr_abs(f) = safe_corr(abs(vc(idx_r)), abs(vc(p_r)));
        rec_rel_err(f)  = norm(vc(idx_r) - s_r .* vc(p_r)) / max(1e-30, norm(vc(idx_r)));
        vh_corr_re(f)   = safe_corr(vh_sim(kp), vr(kp));
        med_amp(f)      = median(rm.amp(kp, f));
    end
    prune_stats(p).name         = prune_names{p};
    prune_stats(p).n_kept       = sum(kp);
    prune_stats(p).n_recip      = numel(idx_r);
    prune_stats(p).rec_corr_re  = rec_corr_re;
    prune_stats(p).rec_corr_abs = rec_corr_abs;
    prune_stats(p).rec_rel_err  = rec_rel_err;
    prune_stats(p).vh_corr_re   = vh_corr_re;
    prune_stats(p).med_amp      = med_amp;

    fprintf('  %-18s (kept=%4d, recip=%3d): rec_corr=[%.3f %.3f %.4f %.4f] | vh_corr=[%.3f %.3f %.4f %.4f]\n', ...
        prune_names{p}, sum(kp), numel(idx_r), rec_corr_re, vh_corr_re);
end

% Active pruned mask: prune {26, 30, 41, 42} + startup transient ch=1
bad_elecs = [26 30 41 42];
keep = ~(ismember(rm.src_elec, bad_elecs) | ismember(rm.snk_elec, bad_elecs) | ...
         ismember(rm.meas_pos_elec, bad_elecs) | ismember(rm.meas_neg_elec, bad_elecs));
keep(1) = false;  % ch=1 exhibits 82.4% ADC/MUX startup transient between 5 and 10 kHz
k_idx = find(keep);
n_keep = numel(k_idx);

% Reference-free conductive-axis phase offset estimation: theta_0 = 0.5 * angle(sum(w * v^2))
v_raw = rm.complex_v;
w_ph = abs(v_raw(keep, 4)).^2;
theta0_est = zeros(1, 4);
theta0_vh  = zeros(1, 4);
v_rot      = zeros(size(v_raw));
for f = 1:4
    vf = v_raw(:, f);
    theta0_est(f) = 0.5 * angle(sum(w_ph .* (vf(keep).^2)));
    a_vh_f = (vh_sim(keep)' * vf(keep)) / max(1e-30, vh_sim(keep)' * vh_sim(keep));
    theta0_vh(f) = angle(a_vh_f);
    v_rot(:, f) = vf * exp(-1j * theta0_est(f));
end
% Align polarity across frequencies reference-free relative to v_rot(:,4)
for f = 1:3
    if real(v_rot(keep, f)' * v_rot(keep, 4)) < 0
        v_rot(:, f) = -v_rot(:, f);
    end
end
% Note: global sign of EIT voltage wrt FEM convention does not alter normalized spatial shape;
% for direct S/m comparison with vh_sim we record the single global sign bit sgn_global:
if real(vh_sim(keep)' * v_rot(keep, 4)) < 0
    v_rot = -v_rot;
end

fprintf('\n--- 2.2 Reference-Free Conductive Phase Alignment ---\n');
for f = 1:4
    fprintf('  f=%5d Hz: theta0_ref_free = %+6.2f deg | true angle(alpha_vh) = %+6.2f deg\n', ...
        freqs(f), rad2deg(theta0_est(f)), rad2deg(theta0_vh(f)));
end

% Binned SNR & correlation by |vh_sim| quantiles (using sort)
[~, vh_ord] = sort(abs(vh_sim(keep)), 'ascend');
bin_edges = [0.00 0.25; 0.25 0.50; 0.50 0.75; 0.75 0.90; 0.90 1.00];
bin_stats = struct();
fprintf('\n--- 2.3 Binned Signal, Leakage Floor & Inter-Frequency Coherence (n=%d) ---\n', n_keep);
for b = 1:size(bin_edges, 1)
    i1 = max(1, floor(bin_edges(b,1) * n_keep) + 1);
    i2 = min(n_keep, floor(bin_edges(b,2) * n_keep));
    sub = k_idx(vh_ord(i1:i2));
    c_vh = zeros(1, 4); med_v = zeros(1, 4);
    for f = 1:4
        c_vh(f)  = safe_corr(vh_sim(sub), real(v_raw(sub, f)));
        med_v(f) = median(abs(v_raw(sub, f)));
    end
    c24 = safe_corr(real(v_raw(sub, 2)), real(v_raw(sub, 4)));
    c34 = safe_corr(real(v_raw(sub, 3)), real(v_raw(sub, 4)));
    bin_stats(b).label  = sprintf('%.0f-%.0f%%', bin_edges(b,1)*100, bin_edges(b,2)*100);
    bin_stats(b).med_vh = median(abs(vh_sim(sub)));
    bin_stats(b).c_vh   = c_vh;
    bin_stats(b).med_v  = med_v;
    bin_stats(b).c24    = c24;
    bin_stats(b).c34    = c34;
    fprintf('  |vh| [%7s] med=%.2e: corr_vh=[%+.3f %+.3f %+.3f %+.3f] | med|v|=[%.2e %.2e %.2e %.2e] | c24=%.3f c34=%.5f\n', ...
        bin_stats(b).label, bin_stats(b).med_vh, c_vh, med_v, c24, c34);
end

% Pairwise inter-frequency diagnostics
pairs = [3 4; 2 4; 2 3; 1 4];
pair_names = {'5013->10355', '207->10355', '207->5013', '73->10355'};
pair_stats = struct();

keep_rec = keep & has_recip;
keep_rec(keep_rec) = keep(recip_idx(keep_rec));
idx_r = find(keep_rec); p_r = recip_idx(idx_r); s_r = recip_sgn(idx_r);

fprintf('\n--- 2.4 Pairwise Inter-Frequency Correlation, Scaling & Reciprocity ---\n');
for p = 1:size(pairs, 1)
    f1 = pairs(p, 1); f2 = pairs(p, 2);
    v1 = v_rot(:, f1); v2 = v_rot(:, f2);
    c_re  = safe_corr(real(v1(keep)), real(v2(keep)));
    c_abs = safe_corr(abs(v1(keep)), abs(v2(keep)));

    % OLS complex scaling: alpha_OLS = (v1^H v2) / ||v1||^2
    a_ols = (v1(keep)' * v2(keep)) / max(1e-30, v1(keep)' * v1(keep));
    dv_ols = v2 - a_ols * v1;
    rel_ols = norm(dv_ols(keep)) / max(1e-30, norm(v2(keep)));
    rec_dv_ols = safe_corr(real(dv_ols(idx_r)), s_r .* real(dv_ols(p_r)));

    % Unbiased forward-regression scaling (for noisy v1): beta = (v2^H v1) / ||v2||^2, alpha_unb = 1/beta
    [~, sv_top] = sort(abs(v_raw(keep, 4)), 'descend');
    top10_idx = k_idx(sv_top(1:round(0.10 * n_keep)));
    beta_fwd = (v2(top10_idx)' * v1(top10_idx)) / max(1e-30, v2(top10_idx)' * v2(top10_idx));
    a_unb = 1.0 / beta_fwd;
    dv_unb = v2 - a_unb * v1;
    rel_unb = norm(dv_unb(keep)) / max(1e-30, norm(v2(keep)));
    rec_dv_unb = safe_corr(real(dv_unb(idx_r)), s_r .* real(dv_unb(p_r)));

    pair_stats(p).name       = pair_names{p};
    pair_stats(p).f1         = freqs(f1);
    pair_stats(p).f2         = freqs(f2);
    pair_stats(p).corr_re    = c_re;
    pair_stats(p).corr_abs   = c_abs;
    pair_stats(p).alpha_ols  = a_ols;
    pair_stats(p).alpha_unb  = a_unb;
    pair_stats(p).rel_dv_ols = rel_ols;
    pair_stats(p).rel_dv_unb = rel_unb;
    pair_stats(p).rec_dv_ols = rec_dv_ols;
    pair_stats(p).rec_dv_unb = rec_dv_unb;

    fprintf('  %-12s: corr_re=%+.4f corr_|v|=%+.4f | a_OLS=%.4f%+.4fj (rel=%.3f rec_dv=%+.4f) | a_unb=%.4f%+.4fj (rel=%.3f rec_dv=%+.4f)\n', ...
        pair_names{p}, c_re, c_abs, real(a_ols), imag(a_ols), rel_ols, rec_dv_ols, ...
        real(a_unb), imag(a_unb), rel_unb, rec_dv_unb);
end

%% 3. Channel Weights, Calibrated 10 kHz Reference & fdEIT Difference Vectors
% Reciprocity discrepancy at 10355 Hz (used for channel coherence weighting)
rec_err4 = zeros(M, 1);
for i = 1:M
    if keep(i) && has_recip(i) && keep(recip_idx(i))
        rec_err4(i) = abs(v_rot(i, 4) - recip_sgn(i) * v_rot(recip_idx(i), 4));
    end
end
w_snr4 = (abs(v_raw(keep, 4)) ./ (2.0e-5 + abs(v_raw(keep, 4)))).^2;
w_rec4 = ones(n_keep, 1);
rk4 = rec_err4(keep);
w_rec4(rk4 > 0) = 1.0 ./ (1.0 + (rk4(rk4 > 0) / 3.0e-5).^2);

% Voltage-to-conductivity gain factor at 10355 Hz (converts hardware V to S/m-scaled units)
g4_keep = (vh_sim(keep)' * real(v_rot(keep, 4))) / (vh_sim(keep)' * vh_sim(keep));

% Calibrated 10 kHz Model-Difference Reference (with 5*MAD model-residual pruning + Huber + BdryDamp)
res4_init = real(v_rot(keep, 4)) / g4_keep - vh_sim(keep);
mad_res4  = 1.4826 * median(abs(res4_init - median(res4_init)));
keep_cal  = keep;
keep_cal(k_idx(abs(res4_init) > 5.0 * mad_res4)) = false;
g4_cal    = (vh_sim(keep_cal)' * real(v_rot(keep_cal, 4))) / (vh_sim(keep_cal)' * vh_sim(keep_cal));
v4_cal    = real(v_rot(keep_cal, 4)) / g4_cal;
dy_cal    = v4_cal - vh_sim(keep_cal);
w_cal_hub = min(1.0, (2.0 * mad_res4) ./ max(1e-8, abs(dy_cal)));

% Outer-shell boundary damping (4x NOSER prior weight in outer 5 mm shell)
w_elem_bdry = ones(N, 1);
w_elem_bdry(d_bdry < 0.5) = 4.0;

% Compute High-SNR Calibrated 10 kHz Model-Difference Reference (dx_cal_ref, hp=0.20)
dx_cal_ref = solve_weighted_woodbury(J(keep_cal, :), dy_cal, 0.20, 0.50, w_cal_hub, w_elem_bdry);

% --- Build all fdEIT difference vectors (normalized to S/m scale via g4_keep) ---
v4k = v_rot(keep, 4); v3k = v_rot(keep, 3); v2k = v_rot(keep, 2); v1k = v_rot(keep, 1);

% (A) fd34 Global OLS (unweighted)
a34_glob = (v3k' * v4k) / (v3k' * v3k);
dv34_glob = (v4k - a34_glob * v3k) / g4_keep;

% (B) fd34 Robust Huber IRLS Global
w_h34 = ones(n_keep, 1);
for it = 1:10
    a34_rob = ((w_h34 .* v3k)' * v4k) / sum(w_h34 .* abs(v3k).^2);
    r_it = abs(v4k - a34_rob * v3k);
    mad_it = max(1e-8, 1.4826 * median(r_it));
    w_h34 = min(1.0, (2.5 * mad_it) ./ max(1e-12, r_it));
end
dv34_rob = (v4k - a34_rob * v3k) / g4_keep;
w_34 = max(1e-5, w_h34 .* w_snr4 .* w_rec4);

% Check reciprocity of robust dv34 on high-SNR pairs (|v4|>1e-4)
dv34_rob_full = zeros(M, 1); dv34_rob_full(keep) = dv34_rob;
hi_rec = (abs(v_raw(idx_r, 4)) > 1e-4) & (abs(v_raw(p_r, 4)) > 1e-4);
rec_dv34_rob_hi = safe_corr(real(dv34_rob_full(idx_r(hi_rec))), s_r(hi_rec) .* real(dv34_rob_full(p_r(hi_rec))));
fprintf('\nfd34 Robust hi-SNR reciprocity (n=%d pairs, |v4|>1e-4): corr_Re = %+.4f\n', sum(hi_rec), rec_dv34_rob_hi);

% (C) fd34 Per-Stimulation alpha_s
dv34_stim = zeros(n_keep, 1);
stim_k = stim_id(keep);
for s = 1:112
    sm = (stim_k == s);
    if sum(sm) >= 3 && norm(v3k(sm)) > 0
        as = (v3k(sm)' * v4k(sm)) / (v3k(sm)' * v3k(sm));
        dv34_stim(sm) = (v4k(sm) - as * v3k(sm)) / g4_keep;
    else
        dv34_stim(sm) = dv34_glob(sm);
    end
end

% (D) fd34 Per-Board-Pair alpha_b (4x4 meas_pos x meas_neg boards)
dv34_board = zeros(n_keep, 1);
bp_k = b_mpos(keep); bn_k = b_mneg(keep);
for b1 = 1:4
    for b2 = 1:4
        bm = (bp_k == b1) & (bn_k == b2);
        if sum(bm) >= 5
            ab = ((w_h34(bm) .* v3k(bm))' * v4k(bm)) / max(1e-18, sum(w_h34(bm) .* abs(v3k(bm)).^2));
            dv34_board(bm) = (v4k(bm) - ab * v3k(bm)) / g4_keep;
        else
            dv34_board(bm) = dv34_rob(bm);
        end
    end
end

% (E) fd34 Log-Ratio (with /ref and raw) converted to linearized voltage delta
hi4_k = abs(v_raw(keep, 4)) > 1e-4;
lr34_ref = log(max(1e-12, rm.amp(keep,4)) ./ max(1e-12, rm.ref(keep,4))) - ...
           log(max(1e-12, rm.amp(keep,3)) ./ max(1e-12, rm.ref(keep,3)));
lr34_ref = lr34_ref - median(lr34_ref(hi4_k));
mad_lr_ref = max(1e-6, 1.4826 * median(abs(lr34_ref(hi4_k))));
w_lr_ref = max(1e-5, w_snr4 .* w_rec4 .* min(1.0, (3.0 * mad_lr_ref) ./ max(1e-6, abs(lr34_ref))));
dv34_lr_ref = lr34_ref .* real(v4k) / g4_keep;

lr34_raw = log(max(1e-12, rm.amp(keep,4))) - log(max(1e-12, rm.amp(keep,3)));
lr34_raw = lr34_raw - median(lr34_raw(hi4_k));
mad_lr_raw = max(1e-6, 1.4826 * median(abs(lr34_raw(hi4_k))));
w_lr_raw = max(1e-5, w_snr4 .* w_rec4 .* min(1.0, (3.0 * mad_lr_raw) ./ max(1e-6, abs(lr34_raw))));
dv34_lr_raw = lr34_raw .* real(v4k) / g4_keep;

% (F) fd24 (207 -> 10355 Hz): OLS weighted vs Unbiased Forward-Regression weighted
snr2_ref_free = abs(v_raw(keep, 4)) ./ 6.7e-4;
w_24_coh = max(1e-5, (snr2_ref_free.^2 ./ (1 + snr2_ref_free.^2)) .* w_rec4);
w_24_strict = max(1e-5, (snr2_ref_free.^4 ./ (1 + snr2_ref_free.^4)) .* w_rec4);

a24_ols_w = ((w_24_coh .* v2k)' * v4k) / max(1e-30, sum(w_24_coh .* abs(v2k).^2));
dv24_ols_w = (v4k - a24_ols_w * v2k) / g4_keep;

[~, sv4_top] = sort(abs(v_raw(keep, 4)), 'descend');
top10_k = sv4_top(1:round(0.10 * n_keep));
beta24 = (v4k(top10_k)' * v2k(top10_k)) / max(1e-30, v4k(top10_k)' * v4k(top10_k));
a24_unb = 1.0 / beta24;
dv24_unb = (v4k - a24_unb * v2k) / g4_keep;

% (G) fd23 (207 -> 5013 Hz): Unbiased Forward-Regression
beta23 = (v3k(top10_k)' * v2k(top10_k)) / max(1e-30, v3k(top10_k)' * v3k(top10_k));
a23_unb = 1.0 / beta23;
dv23_unb = (v3k - a23_unb * v2k) / g4_keep;

% (H) fd14 (73 -> 10355 Hz): Unweighted OLS & SNR-weighted
a14_ols = (v1k' * v4k) / max(1e-30, v1k' * v1k);
dv14_unw = (v4k - a14_ols * v1k) / g4_keep;
snr1_ref_free = abs(v_raw(keep, 4)) ./ 3.0e-2;
w_14 = max(1e-5, (snr1_ref_free.^2 ./ (1 + snr1_ref_free.^2)) .* w_rec4);
beta14 = (v4k(top10_k)' * v1k(top10_k)) / max(1e-30, v4k(top10_k)' * v4k(top10_k));
dv14_unb = (v4k - (1.0 / beta14) * v1k) / g4_keep;

%% 4. Precompute Real Gram Matrix M0 & Column Norms d0 for Ultra-Fast Reconstructions
fprintf('\n--- 3. Running Reconstruction Benchmark Suite ---\n');
J_k = J(keep, :);
d0_k = sum(J_k.^2, 1)';
d0_k(d0_k < 1e-14) = 1e-14;
d0_k = d0_k .^ 0.50;
B0_k = bsxfun(@times, J_k', 1.0 ./ d0_k);
M0_k = J_k * B0_k;
clear B0_k;

% Precompute boundary-damped Gram matrix for keep
d0_bd = d0_k .* w_elem_bdry;
B0_bd = bsxfun(@times, J_k', 1.0 ./ d0_bd);
M0_bd = J_k * B0_bd;
clear B0_bd;

% Helper registry of experiments
results = {};
add_res = @(name, cat, f_pair, hp_val, bd_flag, dx_vec, deps_vec, vh_m, vi_m, gain_v) ...
    eval_and_record(name, cat, f_pair, hp_val, bd_flag, dx_vec, deps_vec, vh_m, vi_m, gain_v, ...
                    fmdl, d_bdry, int_mask, dx_cal_ref);

% 4.1 Pure fd34 via forearm_complex_fast_solver (Unweighted & Weighted, No BdryDamp, hp=0.03,0.08,0.15)
for hp_v = [0.03, 0.08, 0.15]
    opts_c = struct('freq', 10355, 'hp', hp_v, 'prior', 'noser', 'noser_exponent', 0.50, ...
                    'M0_cache', M0_k, 'd0_cache', d0_k);
    im_u = forearm_complex_fast_solver(zeros(n_keep,1), dv34_glob, J_k, fmdl, opts_c);
    results{end+1} = add_res(sprintf('fd34_glob_unw_hp%03d', round(hp_v*100)), 'pure_fdeit', '5013->10355', hp_v, false, ...
        im_u.delta_sigma, im_u.delta_eps_r, real(a34_glob*v3k)/g4_keep, real(v4k)/g4_keep, 1.0); %#ok<AGROW>

    opts_w = opts_c; opts_w.weights = w_34;
    im_w = forearm_complex_fast_solver(zeros(n_keep,1), dv34_rob, J_k, fmdl, opts_w);
    results{end+1} = add_res(sprintf('fd34_weighted_nobd_hp%03d', round(hp_v*100)), 'pure_fdeit', '5013->10355', hp_v, false, ...
        im_w.delta_sigma, im_w.delta_eps_r, real(a34_rob*v3k)/g4_keep, real(v4k)/g4_keep, 1.0); %#ok<AGROW>
end

% 4.2 fd34 Per-Stimulation & Per-Board-Pair (hp=0.08)
opts_s = struct('freq', 10355, 'hp', 0.08, 'prior', 'noser', 'noser_exponent', 0.50, 'M0_cache', M0_k, 'd0_cache', d0_k);
im_st = forearm_complex_fast_solver(zeros(n_keep,1), dv34_stim, J_k, fmdl, opts_s);
results{end+1} = add_res('fd34_per_stim_hp008', 'pure_fdeit', '5013->10355', 0.08, false, ...
    im_st.delta_sigma, im_st.delta_eps_r, zeros(n_keep,1), real(dv34_stim), 1.0);

dx_bd_board = solve_fast_gram(J_k, M0_bd, d0_bd, real(dv34_board), 0.08, w_34);
results{end+1} = add_res('fd34_per_board_bd_hp008', 'pure_fdeit', '5013->10355', 0.08, true, ...
    dx_bd_board, [], zeros(n_keep,1), real(dv34_board), 1.0);

% 4.3 fd34 Weighted + Boundary-Damped across hp = 0.03, 0.08, 0.15, 0.25 (Complex & Real Woodbury)
dx_fd34_best = [];
imgr_fd34_c_best = [];
for hp_v = [0.03, 0.08, 0.15, 0.25]
    opts_bd = struct('freq', 10355, 'hp', hp_v, 'prior', 'noser', 'noser_exponent', 0.50, ...
                     'weights', w_34, 'M0_cache', M0_bd, 'd0_cache', d0_bd);
    im_bd = forearm_complex_fast_solver(zeros(n_keep,1), dv34_rob, J_k, fmdl, opts_bd);
    results{end+1} = add_res(sprintf('fd34_weighted_bd_hp%03d', round(hp_v*100)), 'pure_fdeit', '5013->10355', hp_v, true, ...
        im_bd.delta_sigma, im_bd.delta_eps_r, real(a34_rob*v3k)/g4_keep, real(v4k)/g4_keep, 1.0); %#ok<AGROW>
    if abs(hp_v - 0.15) < 1e-6
        dx_fd34_best = im_bd.delta_sigma;
        imgr_fd34_c_best = im_bd;
    end
end

% 4.4 fd34 Log-Ratio (/ref and raw)
for hp_v = [0.08, 0.15]
    dx_lr_ref = solve_fast_gram(J_k, M0_bd, d0_bd, dv34_lr_ref, hp_v, w_lr_ref);
    results{end+1} = add_res(sprintf('fd34_logratio_ref_bd_hp%03d', round(hp_v*100)), 'pure_fdeit', '5013->10355', hp_v, true, ...
        dx_lr_ref, [], zeros(n_keep,1), dv34_lr_ref, 1.0); %#ok<AGROW>

    dx_lr_raw = solve_fast_gram(J_k, M0_bd, d0_bd, dv34_lr_raw, hp_v, w_lr_raw);
    results{end+1} = add_res(sprintf('fd34_logratio_raw_bd_hp%03d', round(hp_v*100)), 'pure_fdeit', '5013->10355', hp_v, true, ...
        dx_lr_raw, [], zeros(n_keep,1), dv34_lr_raw, 1.0); %#ok<AGROW>
end

% 4.5 Wide-band fd24 (207 -> 10355 Hz), fd23 (207 -> 5013 Hz), fd14 (73 -> 10355 Hz)
for hp_v = [0.08, 0.15]
    % OLS weighted fd24 (shown for attenuation-bias comparison)
    dx24_ols = solve_fast_gram(J_k, M0_bd, d0_bd, real(dv24_ols_w), hp_v, w_24_coh);
    results{end+1} = add_res(sprintf('fd24_ols_w_bd_hp%03d', round(hp_v*100)), 'pure_fdeit_wide', '207->10355', hp_v, true, ...
        dx24_ols, [], real(a24_ols_w*v2k)/g4_keep, real(v4k)/g4_keep, 1.0); %#ok<AGROW>

    % Unbiased Forward-Regression weighted fd24
    opts_24 = struct('freq', 10355, 'hp', hp_v, 'prior', 'noser', 'noser_exponent', 0.50, ...
                     'weights', w_24_strict, 'M0_cache', M0_bd, 'd0_cache', d0_bd);
    im24 = forearm_complex_fast_solver(zeros(n_keep,1), dv24_unb, J_k, fmdl, opts_24);
    results{end+1} = add_res(sprintf('fd24_unb_w_bd_hp%03d', round(hp_v*100)), 'pure_fdeit_wide', '207->10355', hp_v, true, ...
        im24.delta_sigma, im24.delta_eps_r, real(a24_unb*v2k)/g4_keep, real(v4k)/g4_keep, 1.0); %#ok<AGROW>
    if abs(hp_v - 0.15) < 1e-6; dx_fd24_best = im24.delta_sigma; end

    % Unbiased fd23 (207 -> 5013 Hz)
    dx23_unb = solve_fast_gram(J_k, M0_bd, d0_bd, real(dv23_unb), hp_v, w_24_strict);
    results{end+1} = add_res(sprintf('fd23_unb_w_bd_hp%03d', round(hp_v*100)), 'pure_fdeit_wide', '207->5013', hp_v, true, ...
        dx23_unb, [], real(a23_unb*v2k)/g4_keep, real(v3k)/g4_keep, 1.0); %#ok<AGROW>
end

% fd14 (73 -> 10355 Hz)
dx14_unw = solve_fast_gram(J_k, M0_bd, d0_bd, real(dv14_unw), 0.15, []);
results{end+1} = add_res('fd14_ols_unw_bd_hp015', 'pure_fdeit_wide', '73->10355', 0.15, true, ...
    dx14_unw, [], real(a14_ols*v1k)/g4_keep, real(v4k)/g4_keep, 1.0);
dx14_w = solve_fast_gram(J_k, M0_bd, d0_bd, real(dv14_unb), 0.15, w_14);
results{end+1} = add_res('fd14_unb_w_bd_hp015', 'pure_fdeit_wide', '73->10355', 0.15, true, ...
    dx14_w, [], real((1/beta14)*v1k)/g4_keep, real(v4k)/g4_keep, 1.0);

% 4.6 Multi-Band Pure fdEIT (fd34 + 0.15 * fd24_unb)
J_mb = [J_k; J_k];
dx_mb = solve_weighted_woodbury(J_mb, [real(dv34_rob); real(dv24_unb)], 0.15, 0.50, [w_34; 0.15 * w_24_strict], w_elem_bdry);
results{end+1} = add_res('fd_multiband_34_24_hp015', 'pure_fdeit_multi', '5013+207->10355', 0.15, true, ...
    dx_mb, [], real(a34_rob*v3k)/g4_keep, real(v4k)/g4_keep, 1.0);
clear J_mb;

%% 5. Model-Calibrated 10 kHz Baseline & Hybrid fdEIT + Calibrated 10 kHz Fusion
J_cal = J(keep_cal, :);
d0_cal_bd = (max(1e-14, sum(J_cal.^2, 1)') .^ 0.50) .* w_elem_bdry;
B0_cal = bsxfun(@times, J_cal', 1.0 ./ d0_cal_bd);
M0_cal_bd = J_cal * B0_cal;
clear B0_cal;

% Standalone Calibrated 10 kHz Model-Diff (hp = 0.12, 0.20)
dx_cal_hp12 = solve_fast_gram(J_cal, M0_cal_bd, d0_cal_bd, dy_cal, 0.12, w_cal_hub);
results{end+1} = add_res('cal10k_model_diff_hp012', 'cal10k_ref', '10355_vs_FEM', 0.12, true, ...
    dx_cal_hp12, [], vh_sim(keep_cal), real(v_rot(keep_cal, 4)), g4_cal);

results{end+1} = add_res('cal10k_model_diff_hp020', 'cal10k_ref', '10355_vs_FEM', 0.20, true, ...
    dx_cal_ref, [], vh_sim(keep_cal), real(v_rot(keep_cal, 4)), g4_cal);

% Also compute complex Cal10k permittivity field for 6-figure visualization
im_cal_c = forearm_complex_fast_solver(vh_sim(keep_cal), v_rot(keep_cal, 4)/g4_cal, J_cal, fmdl, ...
    struct('freq', 10355, 'hp', 0.20, 'prior', 'noser', 'noser_exponent', 0.50, 'weights', w_cal_hub, ...
           'M0_cache', M0_cal_bd, 'd0_cache', d0_cal_bd));

% Hybrid Fusion 1: Matched-Norm Unsigned |fd34| Soft-Prior (gamma=1.0)
s34_abs = min(1.0, abs(dx_fd34_best) / max(1e-12, quantile_sort(abs(dx_fd34_best(int_mask)), 0.98)));
s34_abs(~int_mask) = 0;
w_raw_abs = 1.0 ./ (1.0 + 1.0 * s34_abs);
w_hyb_abs = w_elem_bdry;
w_hyb_abs(int_mask) = w_raw_abs(int_mask) / mean(w_raw_abs(int_mask));
dx_hyb_abs = solve_weighted_woodbury(J_cal, dy_cal, 0.20, 0.50, w_cal_hub, w_hyb_abs);
results{end+1} = add_res('hybrid_fd34_softprior_abs_g1', 'hybrid_fusion', 'fd34+Cal10k', 0.20, true, ...
    dx_hyb_abs, im_cal_c.delta_eps_r, vh_sim(keep_cal), real(v_rot(keep_cal, 4)), g4_cal);

% Hybrid Fusion 2 & 3: Matched-Norm Signed (-dx_fd34) Soft-Prior (gamma = 1.0, 2.0)
s34_neg = min(1.0, max(0, -dx_fd34_best) / max(1e-12, quantile_sort(max(0, -dx_fd34_best(int_mask)), 0.98)));
s34_neg(~int_mask) = 0;

for gamma_v = [1.0, 2.0]
    w_raw_s = 1.0 ./ (1.0 + gamma_v * s34_neg);
    w_hyb_s = w_elem_bdry;
    w_hyb_s(int_mask) = w_raw_s(int_mask) / mean(w_raw_s(int_mask));
    dx_hs = solve_weighted_woodbury(J_cal, dy_cal, 0.20, 0.50, w_cal_hub, w_hyb_s);
    results{end+1} = add_res(sprintf('hybrid_fd34_softprior_signed_g%d', round(gamma_v)), 'hybrid_fusion', 'fd34+Cal10k', 0.20, true, ...
        dx_hs, im_cal_c.delta_eps_r, vh_sim(keep_cal), real(v_rot(keep_cal, 4)), g4_cal); %#ok<AGROW>
    if abs(gamma_v - 2.0) < 1e-6; dx_hyb_best = dx_hs; end
end

% Hybrid Fusion 4: Joint Measurement-Space Hybrid (Cal10k + eta * fd34)
dv34_full_re = zeros(M, 1); dv34_full_re(keep) = real(dv34_rob);
kappa_joint = (dv34_full_re(keep_cal)' * dy_cal) / max(1e-18, dv34_full_re(keep_cal)' * dv34_full_re(keep_cal));
J_joint = [J_cal; J_k];
dx_joint = solve_weighted_woodbury(J_joint, [dy_cal; kappa_joint * real(dv34_rob)], 0.20, 0.50, [w_cal_hub; 0.10 * w_34], w_elem_bdry);
results{end+1} = add_res('hybrid_fd34_joint_meas_eta010', 'hybrid_fusion', 'fd34+Cal10k', 0.20, true, ...
    dx_joint, im_cal_c.delta_eps_r, vh_sim(keep_cal), real(v_rot(keep_cal, 4)), g4_cal);
clear J_joint;

%% 6. Summary Table Printing & CSV Export
R_tbl = struct2table([results{:}]);
csv_path = fullfile(track_dir, 'track3_summary.csv');
writetable(R_tbl, csv_path);
fprintf('\nSaved quantitative summary CSV to %s (%d methods).\n', csv_path, height(R_tbl));

disp(R_tbl(:, {'name', 'category', 'freq_pair', 'hp', 'BAR', 'CNR_int', 'pos_neg_ratio', 'n_pieces', 'p1_vol_cm3', 'corr_cal_int', 'CNR_neg'}));

%% 7. Generate Comprehensive Comparison Plot (track3_fdeit_comparison.png)
fprintf('\nGenerating comprehensive comparison figure...\n');
fig_cmp = figure('Position', [40, 40, 1780, 1080], 'Color', 'w', 'Visible', 'off');

% Panel 1: Binned |vh| Correlation Across All 4 Frequencies (Leakage Floor Proof)
ax1 = subplot(2, 4, 1); hold(ax1, 'on');
bx = 1:numel(bin_stats);
c_mat = reshape([bin_stats.c_vh], 4, [])';
plot(ax1, bx, c_mat(:,1), 'o-', 'LineWidth', 1.8, 'DisplayName', '73 Hz (1.2 cyc)');
plot(ax1, bx, c_mat(:,2), 's-', 'LineWidth', 1.8, 'DisplayName', '207 Hz (3.4 cyc)');
plot(ax1, bx, c_mat(:,3), '^-', 'LineWidth', 1.8, 'DisplayName', '5013 Hz (82 cyc)');
plot(ax1, bx, c_mat(:,4), 'd--', 'LineWidth', 1.8, 'DisplayName', '10355 Hz (170 cyc)');
xticks(ax1, bx); xticklabels(ax1, {bin_stats.label});
xlabel(ax1, '|v_{hom}| Percentile Bin'); ylabel(ax1, 'corr(v_{hom}, Re(v_{meas}))');
title(ax1, 'A. DFT Leakage vs Signal Coherence', 'FontWeight', 'bold');
ylim(ax1, [-0.2 1.08]); grid(ax1, 'on'); legend(ax1, 'Location', 'northwest', 'FontSize', 7.5);

% Panel 2: Pairwise Inter-Frequency Scatter (normalized)
ax2 = subplot(2, 4, 2); hold(ax2, 'on');
v4_n = real(v_rot(keep, 4)) / max(1e-12, std(real(v_rot(keep, 4))));
v3_n = real(v_rot(keep, 3)) / max(1e-12, std(real(v_rot(keep, 3))));
v2_n = real(v_rot(keep, 2)) / max(1e-12, std(real(v_rot(keep, 2))));
v1_n = real(v_rot(keep, 1)) / max(1e-12, std(real(v_rot(keep, 1))));
scatter(ax2, v4_n, v1_n, 8, [0.85 0.33 0.10], 'filled', 'MarkerFaceAlpha', 0.25, 'DisplayName', sprintf('73 vs 10355 (r=%.3f)', pair_stats(4).corr_re));
scatter(ax2, v4_n, v2_n, 8, [0.93 0.69 0.13], 'filled', 'MarkerFaceAlpha', 0.30, 'DisplayName', sprintf('207 vs 10355 (r=%.3f)', pair_stats(2).corr_re));
scatter(ax2, v4_n, v3_n, 10, [0.00 0.45 0.74], 'filled', 'MarkerFaceAlpha', 0.45, 'DisplayName', sprintf('5013 vs 10355 (r=%.4f)', pair_stats(1).corr_re));
plot(ax2, [-4 4], [-4 4], 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
xlim(ax2, [-4 4]); ylim(ax2, [-4 4]);
xlabel(ax2, 'Normalized Re(v_{10355 Hz})'); ylabel(ax2, 'Normalized Re(v_{f1})');
title(ax2, 'B. Inter-Frequency Correlation (Pruned)', 'FontWeight', 'bold');
grid(ax2, 'on'); legend(ax2, 'Location', 'northwest', 'FontSize', 7.5);

% Panel 3: Coronal XZ Slices (Y=0) of 4 Key Reconstructions (Top Row Right 2 + Bottom Row)
% Actually use 2x4 cleanly:
%   Row 1: [A: Binned Corr] [B: Scatter] [C: Coronal Pure fd24] [D: Coronal Pure fd34]
%   Row 2: [E: Coronal Cal10k] [F: Coronal Hybrid] [G: Axial Z=6cm Pure fd34 vs Hybrid] [H: Quantitative Metrics Bar]
nx_xz = 140; nz_xz = 200;
gx_xz = linspace(-5.0, 5.0, nx_xz); gz_xz = linspace(2.0, 18.0, nz_xz);
[X_xz, Z_xz] = meshgrid(gx_xz, gz_xz);
a_xz = 5.0 - (Z_xz / 20.0) * 2.0;
in_xz = abs(X_xz) <= a_xz;

plot_coronal_panel(subplot(2, 4, 3), centroids, dx_fd24_best, X_xz, Z_xz, gx_xz, gz_xz, in_xz, ...
    'C. Pure fd24 (207->10355, Unb+SNR)', [-0.25 0.25]);
plot_coronal_panel(subplot(2, 4, 4), centroids, dx_fd34_best, X_xz, Z_xz, gx_xz, gz_xz, in_xz, ...
    'D. Pure fd34 (5013->10355, Ref-Free)', [-0.05 0.05]);
plot_coronal_panel(subplot(2, 4, 5), centroids, dx_cal_ref, X_xz, Z_xz, gx_xz, gz_xz, in_xz, ...
    'E. Calibrated 10 kHz Model-Diff', [-0.45 0.45]);
plot_coronal_panel(subplot(2, 4, 6), centroids, dx_hyb_best, X_xz, Z_xz, gx_xz, gz_xz, in_xz, ...
    'F. Hybrid fd34 SoftPrior + Cal10k', [-0.45 0.45]);

% Panel 7: Axial XY Slice at Z = 6.0 cm (Dominant Distal Plaster Segment Plane) for Hybrid
ax7 = subplot(2, 4, 7);
z_ax = 6.0;
az = 5.0 - (z_ax / 20.0) * 2.0; bz = 4.25 - (z_ax / 20.0) * 2.0;
gxx = linspace(-4.8, 4.8, 130); gyy = linspace(-4.0, 4.0, 110);
[X_xy, Y_xy] = meshgrid(gxx, gyy);
in_xy = (X_xy / az).^2 + (Y_xy / bz).^2 <= 1.0;
F_hyb = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), double(dx_hyb_best(:)), 'linear', 'nearest');
V_ax = F_hyb(X_xy, Y_xy, z_ax * ones(size(X_xy))); V_ax(~in_xy) = NaN;
imagesc(ax7, gxx, gyy, V_ax, 'AlphaData', double(~isnan(V_ax))); set(ax7, 'YDir', 'normal', 'Color', 'w');
colormap(ax7, redblue_cmap(128)); caxis(ax7, [-0.5 0.5]); cb7 = colorbar(ax7); cb7.Label.String = '\Delta\sigma (S/m)';
hold(ax7, 'on');
th_c = linspace(0, 2*pi, 100); plot(ax7, az*cos(th_c), bz*sin(th_c), 'k-', 'LineWidth', 1.2);
axis(ax7, 'equal', 'tight'); xlabel(ax7, 'X (cm)'); ylabel(ax7, 'Y (cm)');
title(ax7, 'G. Hybrid Axial XY (Z = 6.0 cm)', 'FontWeight', 'bold');

% Panel 8: Quantitative Metrics Comparison Across Key Track 3 Candidates
ax8 = subplot(2, 4, 8);
pick_names = {'fd14_unb_w_bd_hp015', 'fd24_unb_w_bd_hp015', 'fd34_weighted_bd_hp015', ...
              'cal10k_model_diff_hp020', 'hybrid_fd34_joint_meas_eta010', 'hybrid_fd34_softprior_signed_g2'};
pick_labels = {'fd14 (73->10k)', 'fd24 (207->10k)', 'fd34 (5->10k)', 'Cal10k Ref', 'Hybrid Joint', 'Hybrid SoftPrior'};
idx_pick = zeros(numel(pick_names), 1);
for k = 1:numel(pick_names)
    idx_pick(k) = find(strcmp(R_tbl.name, pick_names{k}), 1);
end
bar_vals = [R_tbl.CNR_int(idx_pick), R_tbl.pos_neg_ratio(idx_pick), R_tbl.BAR(idx_pick)];
b_h = bar(ax8, bar_vals);
b_h(1).FaceColor = [0.15 0.45 0.78]; b_h(2).FaceColor = [0.20 0.68 0.40]; b_h(3).FaceColor = [0.85 0.35 0.20];
xticks(ax8, 1:numel(pick_labels)); xticklabels(ax8, pick_labels); xtickangle(ax8, 25);
ylabel(ax8, 'Metric Value');
title(ax8, 'H. Phantom Quality Metrics', 'FontWeight', 'bold');
legend(ax8, {'CNR_{int}', 'Pos/Neg Energy', 'BAR (lower better)'}, 'Location', 'northwest', 'FontSize', 7.5);
grid(ax8, 'on');

sgtitle('\bf Track 3: Frequency-Difference EIT (fdEIT) & Model-Calibrated Hybrid Fusion (Session 20261124\_115523)', 'FontSize', 13);
cmp_fig_path = fullfile(track_dir, 'track3_fdeit_comparison.png');
exportgraphics(fig_cmp, cmp_fig_path, 'Resolution', 250);
close(fig_cmp);
fprintf('Saved comparison figure to %s\n', cmp_fig_path);

%% 8. Render 6 Standard PNGs via render_measurement_recon_figures
% 8a. Best Track 3 Candidate Overall: Hybrid Signed Soft-Prior (Cal10k + fd34)
best_fig_dir = fullfile(track_dir, 'best_figures');
imgr_best = mk_image(fmdl, 0);
imgr_best.elem_data = dx_hyb_best;
imgr_best.abs_elem_data = max(1e-3, sigma_gel + dx_hyb_best);
imgr_best.name = 'Track 3 Best: Hybrid fd34 SoftPrior + Calibrated 10 kHz';

vi_2176_hyb = vh_sim;
vi_2176_hyb(keep_cal) = real(v_rot(keep_cal, 4)) / g4_cal;

render_measurement_recon_figures(fmdl, imgI_gt, imgr_best, vh_sim, vi_2176_hyb, ...
    best_fig_dir, 'track3_best', ...
    'BkgSigma', sigma_gel, ...
    'DeltaEps', im_cal_c.delta_eps_r, ...
    'BkgEpsR', 80.0, ...
    'TagTitle', 'Track 3 Best (Hybrid fd34 SoftPrior + Cal10k)');

% 8b. Best 100% Reference-Free Pure fdEIT Candidate: fd34_weighted_bd_hp015
best_pure_dir = fullfile(track_dir, 'best_pure_figures');
imgr_pure = mk_image(fmdl, 0);
imgr_pure.elem_data = dx_fd34_best;
imgr_pure.abs_elem_data = max(1e-3, sigma_gel + dx_fd34_best);
imgr_pure.name = 'Track 3 Best Pure Reference-Free fdEIT (5013->10355 Hz)';

vh_2176_pure = zeros(M, 1); vh_2176_pure(keep) = real(a34_rob * v3k) / g4_keep;
vi_2176_pure = zeros(M, 1); vi_2176_pure(keep) = real(v4k) / g4_keep;

render_measurement_recon_figures(fmdl, imgI_gt, imgr_pure, vh_2176_pure, vi_2176_pure, ...
    best_pure_dir, 'track3_pure_fdeit', ...
    'BkgSigma', sigma_gel, ...
    'DeltaEps', imgr_fd34_c_best.delta_eps_r, ...
    'BkgEpsR', 80.0, ...
    'TagTitle', 'Track 3 Pure Reference-Free fdEIT (5013->10355 Hz)');

%% 9. Save best_track3.mat & Clean Up Private Cache
metrics_best_hybrid = results{find(strcmp(R_tbl.name, 'hybrid_fd34_softprior_signed_g2'), 1)};
metrics_best_pure   = results{find(strcmp(R_tbl.name, 'fd34_weighted_bd_hp015'), 1)};
metrics_cal10k_ref  = results{find(strcmp(R_tbl.name, 'cal10k_model_diff_hp020'), 1)};

best_mat_path = fullfile(track_dir, 'best_track3.mat');
save(best_mat_path, ...
    'R_tbl', 'prune_stats', 'bin_stats', 'pair_stats', ...
    'freqs', 'bad_elecs', 'keep', 'keep_cal', 'theta0_est', 'theta0_vh', ...
    'g4_keep', 'g4_cal', 'a34_glob', 'a34_rob', 'a24_ols_w', 'a24_unb', 'rec_dv34_rob_hi', ...
    'dx_hyb_best', 'dx_fd34_best', 'dx_fd24_best', 'dx_cal_ref', ...
    'imgr_best', 'imgr_pure', 'imgr_fd34_c_best', 'im_cal_c', ...
    'metrics_best_hybrid', 'metrics_best_pure', 'metrics_cal10k_ref', '-v7.3');
fprintf('Saved %s\n', best_mat_path);

% Clean up private EIDORS cache
if exist(tmp_cache, 'dir')
    rmdir(tmp_cache, 's');
    fprintf('Cleaned up private EIDORS cache: %s\n', tmp_cache);
end
fprintf('\n=== TRACK 3 COMPLETE ===\n');

%% ========================================================================
%  Helper Functions (Base MATLAB Only — No Statistics / IPT Toolboxes)
%  ========================================================================
function r = safe_corr(a, b)
    a = double(a(:)); b = double(b(:));
    valid = isfinite(a) & isfinite(b);
    a = a(valid); b = b(valid);
    if numel(a) < 2 || std(a) == 0 || std(b) == 0
        r = NaN;
    else
        C = corrcoef(a, b);
        r = C(1, 2);
    end
end

function q = quantile_sort(x, p)
    sx = sort(double(x(:)));
    if isempty(sx); q = NaN; return; end
    idx = max(1, min(numel(sx), round(p * numel(sx))));
    q = sx(idx);
end

function dx = solve_fast_gram(J, M0, d_elem, dy, hp, w_meas)
    [M, ~] = size(J);
    if isempty(w_meas)
        inv_W = ones(M, 1);
    else
        w_meas = max(1e-6, w_meas(:));
        inv_W = 1.0 ./ w_meas;
    end
    A = M0 + spdiags((hp^2) * inv_W, 0, M, M);
    A = (A + A') * 0.5;
    y = A \ dy(:);
    dx = (J' * y) ./ d_elem;
end

function dx = solve_weighted_woodbury(J, dy, hp, noser_p, w_meas, w_elem)
    [M, ~] = size(J);
    col_norms = sum(J.^2, 1)';
    col_norms(col_norms < 1e-14) = 1e-14;
    d_elem = col_norms .^ noser_p;
    if ~isempty(w_elem); d_elem = d_elem .* w_elem(:); end
    inv_d = 1.0 ./ d_elem;
    B = bsxfun(@times, J', inv_d);
    if isempty(w_meas)
        inv_W = ones(M, 1);
    else
        w_meas = max(1e-6, w_meas(:));
        inv_W = 1.0 ./ w_meas;
    end
    A = J * B + spdiags((hp^2) * inv_W, 0, M, M);
    A = (A + A') * 0.5;
    y = A \ dy(:);
    dx = (J' * y) .* inv_d;
end

function rec = eval_and_record(name, cat, f_pair, hp_val, bd_flag, dx_vec, deps_vec, vh_m, vi_m, gain_v, ...
                               fmdl, d_bdry, int_mask, dx_cal_ref)
    im_p = mk_image(fmdl, 0); im_p.elem_data = dx_vec(:);
    mp = analyze_phantom_recon(fmdl, im_p, vh_m, vi_m, 'Gain', gain_v, 'DistToBdry', d_bdry);

    im_n = mk_image(fmdl, 0); im_n.elem_data = -dx_vec(:);
    mn = analyze_phantom_recon(fmdl, im_n, vh_m, -vi_m, 'Gain', gain_v, 'DistToBdry', d_bdry);

    rec = struct();
    rec.name          = name;
    rec.category      = cat;
    rec.freq_pair     = f_pair;
    rec.hp            = hp_val;
    rec.bdry_damped   = bd_flag;
    rec.corr_meas     = mp.corr_vh_vi;
    rec.rel_res       = mp.rel_fwd_residual;
    rec.BAR           = mp.boundary_interior_ratio;
    rec.CNR_int       = mp.cnr_interior;
    rec.min_dx_int    = mp.min_delta_sigma_int;
    rec.max_dx_int    = mp.max_delta_sigma_int;
    rec.pos_neg_ratio = mp.pos_neg_energy_ratio;
    rec.n_pieces      = mp.n_pieces;
    if mp.n_pieces >= 1
        rec.p1_vol_cm3 = mp.pieces(1).vol_cm3;
        rec.p1_cx      = mp.pieces(1).centroid(1);
        rec.p1_cy      = mp.pieces(1).centroid(2);
        rec.p1_cz      = mp.pieces(1).centroid(3);
        rec.p1_z_min   = mp.pieces(1).z_min;
        rec.p1_z_max   = mp.pieces(1).z_max;
    else
        rec.p1_vol_cm3 = 0; rec.p1_cx = NaN; rec.p1_cy = NaN; rec.p1_cz = NaN;
        rec.p1_z_min = NaN; rec.p1_z_max = NaN;
    end
    rec.CNR_neg       = mn.cnr_interior;
    rec.pos_neg_neg   = mn.pos_neg_energy_ratio;
    rec.n_pieces_neg  = mn.n_pieces;
    rec.corr_cal_all  = safe_corr(dx_vec, dx_cal_ref);
    rec.corr_cal_int  = safe_corr(dx_vec(int_mask), dx_cal_ref(int_mask));
    if ~isempty(deps_vec)
        rec.corr_cal_eps_int = safe_corr(deps_vec(int_mask), dx_cal_ref(int_mask));
    else
        rec.corr_cal_eps_int = NaN;
    end
end

function plot_coronal_panel(ax, centroids, dx, X_xz, Z_xz, gx, gz, in_xz, ttl, clim_v)
    F = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), double(dx(:)), 'linear', 'nearest');
    V = F(X_xz, zeros(size(X_xz)), Z_xz);
    V(~in_xz) = NaN;
    imagesc(ax, gx, gz, V, 'AlphaData', double(~isnan(V))); set(ax, 'YDir', 'normal', 'Color', 'w');
    hold(ax, 'on');
    a_line = 5.0 - (gz / 20.0) * 2.0;
    plot(ax, a_line, gz, 'k-', 'LineWidth', 1.0);
    plot(ax, -a_line, gz, 'k-', 'LineWidth', 1.0);
    colormap(ax, redblue_cmap(128)); caxis(ax, clim_v);
    cb = colorbar(ax); cb.Label.String = '\Delta\sigma (S/m)';
    axis(ax, 'equal', 'tight'); xlim(ax, [-4.8 4.8]); ylim(ax, [2.0 18.0]);
    xlabel(ax, 'X (cm)'); ylabel(ax, 'Z (cm)');
    title(ax, ttl, 'FontWeight', 'bold', 'FontSize', 9.5);
end

function cmap = redblue_cmap(m)
    if nargin < 1; m = 128; end
    h = floor(m / 2);
    r = [linspace(0.05, 1.0, h), ones(1, m - h)];
    g = [linspace(0.20, 1.0, h), linspace(1.0, 0.20, m - h)];
    b = [ones(1, h), linspace(1.0, 0.05, m - h)];
    cmap = [r', g', b'];
end
