%% RUN_TRACK2
% Track 2: Complex Admittivity (Conductivity sigma & Permittivity eps_r)
% from Phase-Shift and Multi-Frequency Spectral Regression
%
% Implements and benchmarks:
%   1. Calibration & Pruning: {26,30}, {26,30,41,42}, and residual-trimmed
%      clean subsets; complex scalar calibration g_c = (vh'*vc)/(vh'*vh);
%      antisymmetric src-meas phase de-skewing via Maxwell reciprocity.
%   2. Task 1 (Single-Frequency Phase-Shift): 5013 Hz and 10355 Hz complex
%      admittivity solves via forearm_complex_fast_solver across hp in
%      [0.06, 0.10, 0.15, 0.25], priors ('noser' p=0.50/0.25, 'tikhonov'),
%      Huber channel weights, phase-SNR weights, and boundary/electrode shell priors.
%   3. Task 2 (Multi-Frequency Spectral Regression): [73,207,5013,10355],
%      [207,5013,10355], and [5013,10355] Hz with data-driven reciprocity/SNR
%      weights, extracting static real conductivity intercept/mean and
%      frequency-linear imaginary slope d(Im(V))/d(omega).
%   4. Task 3 (Evaluation & Visualization): analyze_phantom_recon on delta_sigma,
%      delta_eps_r (+/-), and complex-fused scores; split-half reciprocity tests;
%      track2_comparison.png; 6 standard PNGs in best_figures/; best_track2.mat;
%      track2_summary.csv; SUMMARY.md.

clear; clc; close all;
maxNumCompThreads(2);

%% 0. Paths & EIDORS Setup (private cache)
track_dir = fileparts(mfilename('fullpath'));
if isempty(track_dir); track_dir = pwd; end
exp_dir   = fileparts(track_dir);
meas_dir  = fileparts(exp_dir);
fr_root   = fileparts(fileparts(meas_dir));
eit_root  = fileparts(fr_root);

addpath(fullfile(fr_root, 'functions'));
run(fullfile(eit_root, 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m'));

cache_dir = fullfile(track_dir, 'eidors_tmp');
if ~exist(cache_dir, 'dir'); mkdir(cache_dir); end
eidors_cache('cache_path', cache_dir);

%% 1. Load Shared Forward Model & Multi-Frequency Measurement Data (Read-Only)
fprintf('Loading shared_acq_forward.mat...\n');
S = load(fullfile(exp_dir, 'shared_acq_forward.mat'), ...
    'J_hom_acq', 'fmdl_acq', 'raw_meas', 'vh_hom_acq', 'imgI_gt_acq', ...
    'd_bdry', 'd_elec', 'vols', 'centroids', 'sigma_gel', 'T_cfg');

J_all      = S.J_hom_acq;
fmdl       = S.fmdl_acq;
raw        = S.raw_meas;
vh         = S.vh_hom_acq.meas(:);
imgI_gt    = S.imgI_gt_acq;
d_bdry     = S.d_bdry(:);
d_elec     = S.d_elec(:);
vols       = S.vols(:);
centroids  = S.centroids;
sigma_gel  = S.sigma_gel;
T_cfg      = S.T_cfg;
clear S;

freqs = raw.freqs(:)';       % [73, 207, 5013, 10355] Hz
omega = 2 * pi * freqs;
n_f   = numel(freqs);
M     = numel(vh);
eps0  = 8.854187817e-12;

e_mat = [raw.src_elec, raw.snk_elec, raw.meas_pos_elec, raw.meas_neg_elec];
int_m = (d_bdry >= 0.6) & (centroids(:,3) >= 3.0) & (centroids(:,3) <= 17.0);

% Current-normalized complex boundary voltages: (amp ./ ref) .* exp(1i * deg2rad(phase_diff))
v_c = (raw.amp ./ max(1e-12, raw.ref)) .* exp(1i * deg2rad(raw.phase_diff));

%% 2. Channel Pruning Masks & Complex Scalar Calibration
m_all    = true(M, 1);
m_26_30  = ~any(ismember(e_mat, [26, 30]), 2);
m_4bad   = ~any(ismember(e_mat, [26, 30, 41, 42]), 2);

% Initial 5013 Hz & 10355 Hz complex scalar calibration on m_4bad to isolate residual outliers
gc3_0 = (vh(m_4bad)' * v_c(m_4bad, 3)) / (vh(m_4bad)' * vh(m_4bad));
gc4_0 = (vh(m_4bad)' * v_c(m_4bad, 4)) / (vh(m_4bad)' * vh(m_4bad));
vc3_0 = v_c(:, 3) / gc3_0;
vc4_0 = v_c(:, 4) / gc4_0;

% Residual-trimmed clean mask: removes {26,30,41,42} + severe real/imag hardware outliers
m_trim = m_4bad & (abs(real(vc3_0) - vh) < 0.25) & (abs(real(vc4_0) - vh) < 0.25) & ...
         (abs(imag(vc3_0)) < 0.15) & (abs(imag(vc4_0)) < 0.15);

fprintf('Channel counts: all=%d, pruned_{26,30}=%d, pruned_{26,30,41,42}=%d, pruned_4bad_resTrim=%d\n', ...
    sum(m_all), sum(m_26_30), sum(m_4bad), sum(m_trim));

% Robust complex scalar calibration across all 4 frequencies on m_trim
% Note: for 5013 & 10355 Hz, direct OLS g_c on m_trim matches IRLS; for 73 & 207 Hz,
% IRLS on high-|vh| prevents extreme outliers in amp/ref from collapsing |g_c|.
Vcal_trim = zeros(M, n_f);
gc_ols    = zeros(1, n_f);
gc_rob    = zeros(1, n_f);
hi_cal    = m_trim & (abs(vh) > 0.10);

for k = 1:n_f
    vk = v_c(:, k);
    gc_ols(k) = (vh(m_trim)' * vk(m_trim)) / (vh(m_trim)' * vh(m_trim));
    if k >= 3
        gc_rob(k) = gc_ols(k);
    else
        rat_k = abs(vk(hi_cal)) ./ abs(vh(hi_cal));
        med_r = median(rat_k);
        in_r  = (rat_k > 0.25 * med_r) & (rat_k < 4.0 * med_r);
        idx_hi = find(hi_cal);
        idx_s  = idx_hi(in_r);
        if isempty(idx_s); idx_s = idx_hi; end
        gc_k = (vh(idx_s)' * vk(idx_s)) / (vh(idx_s)' * vh(idx_s));
        for it = 1:5
            rk  = abs(vk(hi_cal) / gc_k - vh(hi_cal));
            sm  = max(1e-4, 1.4826 * median(rk));
            wir = min(1.0, 2.0 * sm ./ max(rk, 1e-12));
            vw  = vh(hi_cal) .* wir;
            gc_k = (vw' * vk(hi_cal)) / max(1e-12, (vw' * vh(hi_cal)));
        end
        gc_rob(k) = gc_k;
    end
    Vcal_trim(:, k) = vk / gc_rob(k);
end

%% 3. Phase Dispersion, Reciprocity, Quartile SNR & Antisymmetric De-Skewing
disp_stats = struct();
disp_stats.freqs          = freqs;
disp_stats.gc_ols         = gc_ols;
disp_stats.gc_rob         = gc_rob;
disp_stats.gc_angle_deg   = rad2deg(angle(gc_rob));
disp_stats.gc_mag         = abs(gc_rob);
disp_stats.raw_ph_med_hi  = zeros(1, n_f);
disp_stats.raw_ph_mad_hi  = zeros(1, n_f);
disp_stats.cal_ph_med_q4  = zeros(1, n_f);
disp_stats.cal_ph_mad_q4  = zeros(1, n_f);
disp_stats.corr_vh_re     = zeros(1, n_f);
disp_stats.rec_corr_re    = zeros(1, n_f);
disp_stats.rec_corr_im    = zeros(1, n_f);
disp_stats.rec_sigma_re   = zeros(1, n_f);
disp_stats.rec_sigma_im   = zeros(1, n_f);

% Find disjoint reciprocal pairs in m_trim
idx_trim = find(m_trim);
Mc = numel(idx_trim);
s_min = min(raw.src_elec(idx_trim), raw.snk_elec(idx_trim));
s_max = max(raw.src_elec(idx_trim), raw.snk_elec(idx_trim));
s_sgn = sign(raw.src_elec(idx_trim) - raw.snk_elec(idx_trim));
p_min = min(raw.meas_pos_elec(idx_trim), raw.meas_neg_elec(idx_trim));
p_max = max(raw.meas_pos_elec(idx_trim), raw.meas_neg_elec(idx_trim));
p_sgn = sign(raw.meas_pos_elec(idx_trim) - raw.meas_neg_elec(idx_trim));

pairs = [];
used  = false(Mc, 1);
for i = 1:Mc
    if used(i); continue; end
    match = find(s_min == p_min(i) & s_max == p_max(i) & p_min == s_min(i) & p_max == s_max(i));
    for mm = 1:numel(match)
        j = match(mm);
        if j > i && ~used(j)
            rel_sgn = (s_sgn(i) * p_sgn(i)) * (s_sgn(j) * p_sgn(j));
            pairs(end+1, :) = [i, j, rel_sgn]; %#ok<AGROW>
            used(i) = true; used(j) = true;
            break;
        end
    end
end
setA_local = pairs(:, 1);
setB_local = pairs(:, 2);
setA_glob  = idx_trim(setA_local);
setB_glob  = idx_trim(setB_local);
sgn_pair   = pairs(:, 3);
kp_rec     = abs(vh(setA_glob)) > 0.05;

% Quartile edges on m_trim
svh = sort(abs(vh(m_trim)));
nq  = numel(svh);
q_edges = [0, svh(round(0.25*nq)), svh(round(0.50*nq)), svh(round(0.75*nq)), inf];
q4_mask = m_trim & (abs(vh) > q_edges(4));

for k = 1:n_f
    ph_raw_hi = mod(raw.phase_diff(hi_cal, k) - (vh(hi_cal) < 0) * 180 + 180, 360) - 180;
    disp_stats.raw_ph_med_hi(k) = median(ph_raw_hi);
    disp_stats.raw_ph_mad_hi(k) = 1.4826 * median(abs(ph_raw_hi - median(ph_raw_hi)));

    ph_cal_q4 = rad2deg(angle(Vcal_trim(q4_mask, k) ./ vh(q4_mask)));
    disp_stats.cal_ph_med_q4(k) = median(ph_cal_q4);
    disp_stats.cal_ph_mad_q4(k) = 1.4826 * median(abs(ph_cal_q4 - median(ph_cal_q4)));

    disp_stats.corr_vh_re(k) = safe_corr(vh(m_trim), real(Vcal_trim(m_trim, k)));

    re1 = real(Vcal_trim(setA_glob(kp_rec), k));
    re2 = sgn_pair(kp_rec) .* real(Vcal_trim(setB_glob(kp_rec), k));
    im1 = imag(Vcal_trim(setA_glob(kp_rec), k));
    im2 = sgn_pair(kp_rec) .* imag(Vcal_trim(setB_glob(kp_rec), k));
    disp_stats.rec_corr_re(k)  = max(0, safe_corr(re1, re2));
    disp_stats.rec_corr_im(k)  = max(0, safe_corr(im1, im2));
    disp_stats.rec_sigma_re(k) = std(re1 - re2) / sqrt(2);
    disp_stats.rec_sigma_im(k) = std(im1 - im2) / sqrt(2);
end

% Quartile statistics for 5013 and 10355 Hz
disp_stats.q_edges       = q_edges;
disp_stats.q_rms_im3     = zeros(1, 4);
disp_stats.q_rms_im4     = zeros(1, 4);
disp_stats.q_corr_im34   = zeros(1, 4);
disp_stats.q_ph_mad3     = zeros(1, 4);
disp_stats.q_ph_mad4     = zeros(1, 4);
for q = 1:4
    qm = m_trim & (abs(vh) >= q_edges(q)) & (abs(vh) <= q_edges(q+1));
    im3q = imag(Vcal_trim(qm, 3));
    im4q = imag(Vcal_trim(qm, 4));
    disp_stats.q_rms_im3(q)   = sqrt(mean(im3q.^2));
    disp_stats.q_rms_im4(q)   = sqrt(mean(im4q.^2));
    disp_stats.q_corr_im34(q) = safe_corr(im3q, im4q);
    ph3q = rad2deg(angle(Vcal_trim(qm, 3) ./ vh(qm)));
    ph4q = rad2deg(angle(Vcal_trim(qm, 4) ./ vh(qm)));
    disp_stats.q_ph_mad3(q)   = 1.4826 * median(abs(ph3q - median(ph3q)));
    disp_stats.q_ph_mad4(q)   = 1.4826 * median(abs(ph4q - median(ph4q)));
end

% Antisymmetric per-electrode (src - meas) phase de-skewing using ONLY reciprocal discrepancy
% Note: Any true internal 3D permittivity distribution is strictly symmetric under reciprocity,
% so fitting exclusively to phi(A) - phi(B) isolates hardware src/meas mux phase skew without touching tissue signal.
src_c = raw.src_elec(idx_trim); snk_c = raw.snk_elec(idx_trim);
mp_c  = raw.meas_pos_elec(idx_trim); mn_c = raw.meas_neg_elec(idx_trim);

A_skew = zeros(size(pairs, 1), 64);
for p = 1:size(pairs, 1)
    ii = setA_local(p);
    A_skew(p, src_c(ii)) = A_skew(p, src_c(ii)) + 0.5;
    A_skew(p, snk_c(ii)) = A_skew(p, snk_c(ii)) + 0.5;
    A_skew(p, mp_c(ii))  = A_skew(p, mp_c(ii))  - 0.5;
    A_skew(p, mn_c(ii))  = A_skew(p, mn_c(ii))  - 0.5;
end

A_full = zeros(Mc, 64);
for ii = 1:Mc
    A_full(ii, src_c(ii)) = A_full(ii, src_c(ii)) + 0.25;
    A_full(ii, snk_c(ii)) = A_full(ii, snk_c(ii)) + 0.25;
    A_full(ii, mp_c(ii))  = A_full(ii, mp_c(ii))  - 0.25;
    A_full(ii, mn_c(ii))  = A_full(ii, mn_c(ii))  - 0.25;
end

Vcal_deskw = Vcal_trim;
disp_stats.rec_corr_im_deskw = disp_stats.rec_corr_im;
for k = 3:4
    dph_anti = (imag(Vcal_trim(setA_glob(kp_rec), k)) ./ real(Vcal_trim(setA_glob(kp_rec), k))) - ...
               (imag(Vcal_trim(setB_glob(kp_rec), k)) ./ real(Vcal_trim(setB_glob(kp_rec), k)));
    skew_k = (A_skew(kp_rec, :)' * A_skew(kp_rec, :) + 1.0 * eye(64)) \ (A_skew(kp_rec, :)' * dph_anti);
    vc_sub = Vcal_trim(idx_trim, k);
    Vcal_deskw(idx_trim, k) = real(vc_sub) + 1i * (imag(vc_sub) - real(vc_sub) .* (A_full * skew_k));
    im1d = imag(Vcal_deskw(setA_glob(kp_rec), k));
    im2d = sgn_pair(kp_rec) .* imag(Vcal_deskw(setB_glob(kp_rec), k));
    disp_stats.rec_corr_im_deskw(k) = max(0, safe_corr(im1d, im2d));
end

fprintf('\n=== CALIBRATION & RECIPROCITY SUMMARY ===\n');
for k = 1:n_f
    fprintf('  f=%5d Hz: |gc|=%.5f ang=%+7.3f deg | Q4 ph_MAD=%6.2f deg | corr(vh,Re)=%+.4f | rec_Re=%.3f | rec_Im=%.3f (deskw=%.3f)\n', ...
        freqs(k), disp_stats.gc_mag(k), disp_stats.gc_angle_deg(k), disp_stats.cal_ph_mad_q4(k), ...
        disp_stats.corr_vh_re(k), disp_stats.rec_corr_re(k), disp_stats.rec_corr_im(k), disp_stats.rec_corr_im_deskw(k));
end

%% 4. Benchmark Table Setup
results = struct('name', {}, 'stage', {}, 'mask_name', {}, 'n_ch', {}, 'freq_label', {}, ...
    'prior', {}, 'weighting', {}, 'hp', {}, 'corr_vh_vi', {}, 'rel_fwd_res', {}, ...
    'bar_sig', {}, 'cnr_sig', {}, 'pos_neg_sig', {}, 'min_sig', {}, 'max_sig', {}, 'med_sig', {}, 'mad_sig', {}, 'n_pieces_sig', {}, ...
    'piece1_vol', {}, 'piece1_zmin', {}, 'piece1_zmax', {}, 'piece2_vol', {}, 'piece2_zmin', {}, 'piece2_zmax', {}, ...
    'bar_eps', {}, 'cnr_eps_neg', {}, 'cnr_eps_pos', {}, 'min_eps', {}, 'max_eps', {}, 'med_eps', {}, 'mad_eps', {}, ...
    'n_pieces_eps_neg', {}, 'n_pieces_eps_pos', {}, 'r_sig_eps', {}, 'mean_eps_bone_core', {}, ...
    'split_half_sig', {}, 'split_half_eps', {});

run_idx = 0;

%% 5. Stage A: Pruning Comparison (26,30 vs 26,30,41,42 vs 4bad+resTrim)
fprintf('\n=== STAGE A: ELECTRODE PRUNING COMPARISON (5013 & 10355 Hz, hp=0.10) ===\n');
prune_masks = {m_26_30, m_4bad, m_trim};
prune_names = {'pruned_26_30', 'pruned_4bad', 'pruned_4bad_resTrim'};

for mi = 1:numel(prune_masks)
    msk = prune_masks{mi};
    mname = prune_names{mi};
    Jc = J_all(msk, :);
    vhm = vh(msk);
    d0_n50 = sum(Jc.^2, 1)' .^ 0.50; d0_n50(d0_n50 < 1e-14) = 1e-14;
    B0 = bsxfun(@times, Jc', 1.0 ./ d0_n50); M0_n50 = Jc * B0; clear B0;

    for k = [3, 4]
        vk = v_c(msk, k);
        gc = (vhm' * vk) / (vhm' * vhm);
        vcal = vk / gc;
        opts = struct('freq', freqs(k), 'hp', 0.10, 'c_scale', 1.0, 'prior', 'noser', ...
                      'd0_cache', d0_n50, 'M0_cache', M0_n50);
        imgr = forearm_complex_fast_solver(vhm, vcal, Jc, fmdl, opts);
        rec = evaluate_entry(sprintf('%s_f%d_noser_unw', mname, freqs(k)), 'pruning', mname, sum(msk), ...
            sprintf('%d Hz', freqs(k)), 'noser_0.50', 'unweighted', 0.10, fmdl, imgr, vhm, vcal, d_bdry, int_m, NaN, NaN);
        run_idx = run_idx + 1; results(run_idx) = rec;
        print_summary_line(rec);
    end
    clear Jc M0_n50 d0_n50;
end

%% 6. Stage B & C: Clean Subset Full Sweeps (Single-Freq & Multi-Freq Spectral Regression)
Jc  = J_all(m_trim, :);
vhm = vh(m_trim);

% Precompute element priors on m_trim (stay well within RAM)
col_p = sum(Jc.^2, 1)'; col_p(col_p < 1e-14) = 1e-14;
shell_w = 1.0 + 4.0 * exp(-(d_bdry / 0.50).^2) + 2.0 * exp(-(d_elec / 0.65).^2);

d0_n50     = col_p .^ 0.50;
B0 = bsxfun(@times, Jc', 1.0 ./ d0_n50); M0_n50 = Jc * B0; clear B0;

d0_n50_shl = d0_n50 .* shell_w;
B0 = bsxfun(@times, Jc', 1.0 ./ d0_n50_shl); M0_n50_shl = Jc * B0; clear B0;

d0_n25_shl = (col_p .^ 0.25) .* shell_w;
B0 = bsxfun(@times, Jc', 1.0 ./ d0_n25_shl); M0_n25_shl = Jc * B0; clear B0;

d0_tikh    = ones(size(col_p));
B0 = Jc'; M0_tikh = Jc * B0; clear B0;

d0_tshl    = shell_w;
B0 = bsxfun(@times, Jc', 1.0 ./ d0_tshl); M0_tshl = Jc * B0; clear B0;

% Split-half Jacobians & Gram matrices (using tikh_shl for fast exact reciprocity check)
JA = Jc(setA_local, :); JB = Jc(setB_local, :);
B0 = bsxfun(@times, JA', 1.0 ./ d0_tshl); MA_tshl = JA * B0; clear B0;
B0 = bsxfun(@times, JB', 1.0 ./ d0_tshl); MB_tshl = JB * B0; clear B0;
B0 = bsxfun(@times, JA', 1.0 ./ d0_n50_shl); MA_n50 = JA * B0; clear B0;
B0 = bsxfun(@times, JB', 1.0 ./ d0_n50_shl); MB_n50 = JB * B0; clear B0;

% Calibrated complex signals on m_trim
Vc_raw   = Vcal_trim(idx_trim, :);
Vc_deskw = Vcal_deskw(idx_trim, :);

% Compute IRLS Huber weights from 10355 Hz residual (robust to remaining boundary outliers)
imgr_init = forearm_complex_fast_solver(vhm, Vc_raw(:, 4), Jc, fmdl, ...
    struct('freq', freqs(4), 'hp', 0.10, 'd0_cache', d0_tshl, 'M0_cache', M0_tshl));
rf = abs((Vc_raw(:, 4) - vhm) - Jc * imgr_init.delta_gamma);
sm = max(1e-4, 1.4826 * median(rf));
w_huber = min(1.0, (1.5 * sm) ./ max(rf, 1e-12));
w_huber = w_huber / mean(w_huber);

% Complex phase-SNR weights (downweights Q1/Q2 tiny-|vh| phase-jitter channels)
w_im_snr = w_huber .* (abs(vhm).^2 ./ (abs(vhm).^2 + 0.03^2));
w_im_snr = w_im_snr / mean(w_im_snr);

% Data-driven SNR weights across all 4 frequencies for Multi-Frequency Spectral Regression
w_glob_re = (disp_stats.corr_vh_re .^ 2) ./ max(1e-10, disp_stats.rec_sigma_re .^ 2);
w_glob_re = w_glob_re / max(w_glob_re);
w_glob_im = ((0.2 + disp_stats.rec_corr_im) .* disp_stats.corr_vh_re) ./ max(1e-10, disp_stats.rec_sigma_im .^ 2);
w_glob_im = w_glob_im / max(w_glob_im);

W_re = repmat(w_glob_re, Mc, 1);
W_im = repmat(w_glob_im, Mc, 1);
for k = 1:2
    err_k  = abs(real(Vc_raw(:, k)) - vhm);
    tol_k  = 0.4 * max(0.2, abs(vhm));
    gate_k = exp(-(err_k ./ tol_k) .^ 2);
    W_re(:, k) = W_re(:, k) .* gate_k;
    W_im(:, k) = W_im(:, k) .* gate_k;
end

% Spectral Regression Fits:
% 2-point [5013, 10355 Hz]
re_2pt       = 0.5 * (real(Vc_raw(:, 3)) + real(Vc_raw(:, 4)));
[re_2pt_int, ~] = local_chan_wls(real(Vc_raw), omega, ones(Mc, 4), [3, 4]);
s1_2pt_raw   = (imag(Vc_raw(:, 4)) - imag(Vc_raw(:, 3))) / (omega(4) - omega(3));
s1_2pt_deskw = (imag(Vc_deskw(:, 4)) - imag(Vc_deskw(:, 3))) / (omega(4) - omega(3));
s1_2pt_orig  = (omega(3)*imag(Vc_deskw(:, 3)) + omega(4)*imag(Vc_deskw(:, 4))) / (omega(3)^2 + omega(4)^2);

% 3-point [207, 5013, 10355 Hz]
[re_3pt_int, ~] = local_chan_wls(real(Vc_raw), omega, W_re, [2, 3, 4]);
re_3pt_wmean    = sum(real(Vc_raw(:, 2:4)) .* W_re(:, 2:4), 2) ./ sum(W_re(:, 2:4), 2);
[~, s1_3pt_raw] = local_chan_wls(imag(Vc_raw), omega, W_im, [2, 3, 4]);
[~, s1_3pt_dsk] = local_chan_wls(imag(Vc_deskw), omega, W_im, [2, 3, 4]);

% 4-point [73, 207, 5013, 10355 Hz]
[re_4pt_int, ~] = local_chan_wls(real(Vc_raw), omega, W_re, [1, 2, 3, 4]);
re_4pt_wmean    = sum(real(Vc_raw) .* W_re, 2) ./ sum(W_re, 2);
[~, s1_4pt_raw] = local_chan_wls(imag(Vc_raw), omega, W_im, [1, 2, 3, 4]);
[~, s1_4pt_dsk] = local_chan_wls(imag(Vc_deskw), omega, W_im, [1, 2, 3, 4]);

% Helper to store and run unified or decoupled complex solve
% First: Task 1 Single-Frequency hp sweep [0.06, 0.10, 0.15, 0.25] across priors & weights
fprintf('\n=== STAGE B: SINGLE-FREQUENCY HP & PRIOR/WEIGHT SWEEP (m_trim, M=%d) ===\n', Mc);
hp_list = [0.06, 0.10, 0.15, 0.25];

single_specs = {
    'f5k_noser_unw',        freqs(3), Vc_raw(:, 3),   'noser_0.50',  'unweighted',        1,        d0_n50,     M0_n50,     [],     [];
    'f10k_noser_unw',       freqs(4), Vc_raw(:, 4),   'noser_0.50',  'unweighted',        1,        d0_n50,     M0_n50,     [],     [];
    'f10k_noser_hub_shl',   freqs(4), Vc_raw(:, 4),   'noser_0.50',  'huber+shell',       w_huber,  d0_n50_shl, M0_n50_shl, MA_n50, MB_n50;
    'f10k_n25_hub_shl',     freqs(4), Vc_raw(:, 4),   'noser_0.25',  'huber+shell',       w_huber,  d0_n25_shl, M0_n25_shl, [],     [];
    'f5k_tikh_hub_shl',     freqs(3), Vc_raw(:, 3),   'tikhonov',    'huber+shell',       w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'f10k_tikh_unw',        freqs(4), Vc_raw(:, 4),   'tikhonov',    'unweighted',        1,        d0_tikh,    M0_tikh,    [],     [];
    'f10k_tikh_hub_shl',    freqs(4), Vc_raw(:, 4),   'tikhonov',    'huber+shell',       w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'f5k_tikh_dsk_imsnr',   freqs(3), Vc_deskw(:, 3), 'tikhonov',    'deskw+imsnr+shell', w_im_snr, d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'f10k_tikh_dsk_imsnr',  freqs(4), Vc_deskw(:, 4), 'tikhonov',    'deskw+imsnr+shell', w_im_snr, d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
};

% Also save canonical reconstructions for comparison figure and best candidate selection
recon_store = struct();

for si = 1:size(single_specs, 1)
    sname = single_specs{si, 1};
    f_u   = single_specs{si, 2};
    vi_u  = single_specs{si, 3};
    pr_u  = single_specs{si, 4};
    wt_lbl= single_specs{si, 5};
    wk    = single_specs{si, 6};
    d0c   = single_specs{si, 7};
    m0c   = single_specs{si, 8};
    ma_c  = single_specs{si, 9};
    mb_c  = single_specs{si, 10};

    for hp = hp_list
        opts = struct('freq', f_u, 'hp', hp, 'c_scale', 1.0, 'prior', pr_u, ...
                      'weights', wk, 'd0_cache', d0c, 'M0_cache', m0c);
        imgr = forearm_complex_fast_solver(vhm, vi_u, Jc, fmdl, opts);

        r_sig_ab = NaN; r_eps_ab = NaN;
        if ~isempty(ma_c)
            wkA = 1; wkB = 1;
            if numel(wk) > 1; wkA = wk(setA_local); wkB = wk(setB_local); end
            hp_ab = hp * sqrt(numel(setA_local) / Mc);
            imA = forearm_complex_fast_solver(vhm(setA_local), vi_u(setA_local), JA, fmdl, ...
                struct('freq', f_u, 'hp', hp_ab, 'c_scale', 1.0, 'weights', wkA, 'd0_cache', d0c, 'M0_cache', ma_c));
            imB = forearm_complex_fast_solver(vhm(setB_local), vi_u(setB_local), JB, fmdl, ...
                struct('freq', f_u, 'hp', hp_ab, 'c_scale', 1.0, 'weights', wkB, 'd0_cache', d0c, 'M0_cache', mb_c));
            r_sig_ab = safe_corr(imA.delta_sigma(int_m), imB.delta_sigma(int_m));
            r_eps_ab = safe_corr(imA.delta_eps_r(int_m), imB.delta_eps_r(int_m));
        end

        run_tag = sprintf('%s_hp%02d', sname, round(hp*100));
        rec = evaluate_entry(run_tag, 'single_freq', 'pruned_4bad_resTrim', Mc, ...
            sprintf('%g Hz', f_u), pr_u, wt_lbl, hp, fmdl, imgr, vhm, vi_u, d_bdry, int_m, r_sig_ab, r_eps_ab);
        run_idx = run_idx + 1; results(run_idx) = rec;
        print_summary_line(rec);

        if abs(hp - 0.10) < 1e-6
            recon_store.(sname) = imgr;
            recon_store.([sname '_rec']) = rec;
        end
    end
end

%% 7. Stage C: Multi-Frequency Spectral Regression Sweeps
fprintf('\n=== STAGE C: MULTI-FREQUENCY SPECTRAL REGRESSION (m_trim, M=%d) ===\n', Mc);
f_ref = freqs(4);
w_ref = omega(4);

mf_specs = {
    'mf_2pt_diff_raw_noser',      re_2pt       + 1i * w_ref * s1_2pt_raw,   'noser_0.50', 'huber+shell',       w_huber,  d0_n50_shl, M0_n50_shl, MA_n50,  MB_n50;
    'mf_2pt_diff_raw_tikh',       re_2pt       + 1i * w_ref * s1_2pt_raw,   'tikhonov',   'huber+shell',       w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_2pt_diff_dsk_tikh',       re_2pt       + 1i * w_ref * s1_2pt_deskw, 'tikhonov',   'deskw+imsnr+shell', w_im_snr, d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_2pt_intRe_diff_dsk_tikh', re_2pt_int   + 1i * w_ref * s1_2pt_deskw, 'tikhonov',   'deskw+huber+shell', w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_2pt_orig_dsk_tikh',       re_2pt       + 1i * w_ref * s1_2pt_orig,  'tikhonov',   'deskw+imsnr+shell', w_im_snr, d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_3pt_wmean_raw_tikh',      re_3pt_wmean + 1i * w_ref * s1_3pt_raw,   'tikhonov',   'huber+shell',       w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_3pt_intRe_dsk_tikh',      re_3pt_int   + 1i * w_ref * s1_3pt_dsk,   'tikhonov',   'deskw+imsnr+shell', w_im_snr, d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_4pt_wmean_raw_tikh',      re_4pt_wmean + 1i * w_ref * s1_4pt_raw,   'tikhonov',   'huber+shell',       w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_4pt_intRe_hub_tikh',      re_4pt_int   + 1i * w_ref * s1_4pt_dsk,   'tikhonov',   'deskw+huber+shell', w_huber,  d0_tshl,    M0_tshl,    MA_tshl, MB_tshl;
    'mf_4pt_wmean_dsk_n25',       re_4pt_wmean + 1i * w_ref * s1_4pt_dsk,   'noser_0.25', 'deskw+huber+shell', w_huber,  d0_n25_shl, M0_n25_shl, [],      [];
};

for mi = 1:size(mf_specs, 1)
    mname  = mf_specs{mi, 1};
    vi_u   = mf_specs{mi, 2};
    pr_u   = mf_specs{mi, 3};
    wt_lbl = mf_specs{mi, 4};
    wk     = mf_specs{mi, 5};
    d0c    = mf_specs{mi, 6};
    m0c    = mf_specs{mi, 7};
    ma_c   = mf_specs{mi, 8};
    mb_c   = mf_specs{mi, 9};

    for hp = [0.06, 0.10, 0.15, 0.25]
        opts = struct('freq', f_ref, 'hp', hp, 'c_scale', 1.0, 'prior', pr_u, ...
                      'weights', wk, 'd0_cache', d0c, 'M0_cache', m0c);
        imgr = forearm_complex_fast_solver(vhm, vi_u, Jc, fmdl, opts);

        r_sig_ab = NaN; r_eps_ab = NaN;
        if ~isempty(ma_c)
            wkA = wk(setA_local); wkB = wk(setB_local);
            hp_ab = hp * sqrt(numel(setA_local) / Mc);
            imA = forearm_complex_fast_solver(vhm(setA_local), vi_u(setA_local), JA, fmdl, ...
                struct('freq', f_ref, 'hp', hp_ab, 'c_scale', 1.0, 'weights', wkA, 'd0_cache', d0c, 'M0_cache', ma_c));
            imB = forearm_complex_fast_solver(vhm(setB_local), vi_u(setB_local), JB, fmdl, ...
                struct('freq', f_ref, 'hp', hp_ab, 'c_scale', 1.0, 'weights', wkB, 'd0_cache', d0c, 'M0_cache', mb_c));
            r_sig_ab = safe_corr(imA.delta_sigma(int_m), imB.delta_sigma(int_m));
            r_eps_ab = safe_corr(imA.delta_eps_r(int_m), imB.delta_eps_r(int_m));
        end

        run_tag = sprintf('%s_hp%02d', mname, round(hp*100));
        rec = evaluate_entry(run_tag, 'multi_freq', 'pruned_4bad_resTrim', Mc, ...
            'multi-freq', pr_u, wt_lbl, hp, fmdl, imgr, vhm, vi_u, d_bdry, int_m, r_sig_ab, r_eps_ab);
        run_idx = run_idx + 1; results(run_idx) = rec;
        print_summary_line(rec);

        if abs(hp - 0.10) < 1e-6
            recon_store.(mname) = imgr;
            recon_store.([mname '_rec']) = rec;
        end
    end
end

%% 8. Decoupled Hybrid Complex Model & Complex Fusion Test
% Best real conductivity: 4pt SNR-weighted mean (dominated by 5k+10k) with w_huber & tikh_shl (hp=0.10)
% Best reciprocal quadrature permittivity: 10355 Hz de-skewed with w_im_snr & tikh_shl (hp=0.10)
opts_re = struct('freq', freqs(4), 'hp', 0.10, 'c_scale', 1.0, 'weights', w_huber,  'd0_cache', d0_tshl, 'M0_cache', M0_tshl);
opts_im = struct('freq', freqs(4), 'hp', 0.10, 'c_scale', 1.0, 'weights', w_im_snr, 'd0_cache', d0_tshl, 'M0_cache', M0_tshl);

imgr_best_re = forearm_complex_fast_solver(vhm, re_4pt_wmean, Jc, fmdl, opts_re);
imgr_best_im = forearm_complex_fast_solver(vhm, vhm + 1i * imag(Vc_deskw(:, 4)), Jc, fmdl, opts_im);

imgr_hybrid = imgr_best_re;
imgr_hybrid.delta_eps_r = imgr_best_im.delta_eps_r;
imgr_hybrid.delta_eps   = imgr_best_im.delta_eps;
imgr_hybrid.delta_gamma = imgr_best_re.delta_sigma + 1i * omega(4) * imgr_best_im.delta_eps;
imgr_hybrid.img_eps     = imgr_best_im.img_eps;
imgr_hybrid.abs_elem_data = max(1e-4, sigma_gel + imgr_hybrid.delta_sigma);

% Split-half for hybrid
hp_ab = 0.10 * sqrt(numel(setA_local) / Mc);
imA_re = forearm_complex_fast_solver(vhm(setA_local), re_4pt_wmean(setA_local), JA, fmdl, ...
    struct('freq', freqs(4), 'hp', hp_ab, 'weights', w_huber(setA_local), 'd0_cache', d0_tshl, 'M0_cache', MA_tshl));
imB_re = forearm_complex_fast_solver(vhm(setB_local), re_4pt_wmean(setB_local), JB, fmdl, ...
    struct('freq', freqs(4), 'hp', hp_ab, 'weights', w_huber(setB_local), 'd0_cache', d0_tshl, 'M0_cache', MB_tshl));
imA_im = forearm_complex_fast_solver(vhm(setA_local), vhm(setA_local) + 1i*imag(Vc_deskw(setA_local, 4)), JA, fmdl, ...
    struct('freq', freqs(4), 'hp', hp_ab, 'weights', w_im_snr(setA_local), 'd0_cache', d0_tshl, 'M0_cache', MA_tshl));
imB_im = forearm_complex_fast_solver(vhm(setB_local), vhm(setB_local) + 1i*imag(Vc_deskw(setB_local, 4)), JB, fmdl, ...
    struct('freq', freqs(4), 'hp', hp_ab, 'weights', w_im_snr(setB_local), 'd0_cache', d0_tshl, 'M0_cache', MB_tshl));

r_sig_hyb = safe_corr(imA_re.delta_sigma(int_m), imB_re.delta_sigma(int_m));
r_eps_hyb = safe_corr(imA_im.delta_eps_r(int_m), imB_im.delta_eps_r(int_m));

vi_hybrid = re_4pt_wmean + 1i * imag(Vc_deskw(:, 4));
rec_hyb = evaluate_entry('hybrid_4ptRe_10kDeskwIm_tikh_hp10', 'hybrid', 'pruned_4bad_resTrim', Mc, ...
    '4ptRe+10kIm', 'tikhonov', 'decoupled_huber+imsnr+shell', 0.10, fmdl, imgr_hybrid, vhm, vi_hybrid, d_bdry, int_m, r_sig_hyb, r_eps_hyb);
run_idx = run_idx + 1; results(run_idx) = rec_hyb;
fprintf('\n=== HYBRID COMPLEX DECOUPLED RECONSTRUCTION ===\n');
print_summary_line(rec_hyb);

% Test complex-fused scores: delta_sigma + beta * scale * delta_eps_r
fprintf('\n=== COMPLEX-FUSED BONE SCORE TEST (delta_sigma + beta * scale * delta_eps_r) ===\n');
scale_se = max(abs(imgr_hybrid.delta_sigma(int_m))) / max(1e-12, max(abs(imgr_hybrid.delta_eps_r(int_m))));
fusion_rows = [];
for beta = [-0.25, -0.10, 0.00, 0.10, 0.25]
    img_f = imgr_hybrid.img_sigma;
    img_f.elem_data = imgr_hybrid.delta_sigma + beta * scale_se * imgr_hybrid.delta_eps_r;
    mf = analyze_phantom_recon(fmdl, img_f, vhm, re_4pt_wmean, 'DistToBdry', d_bdry);
    fprintf('  beta=%+.2f: BAR=%.2f, CNR=%.2f, pos/neg=%.2f, min=%.4f, max=%.4f, n_pieces=%d\n', ...
        beta, mf.boundary_interior_ratio, mf.cnr_interior, mf.pos_neg_energy_ratio, ...
        mf.min_delta_sigma_int, mf.max_delta_sigma_int, mf.n_pieces);
    fusion_rows(end+1, :) = [beta, mf.boundary_interior_ratio, mf.cnr_interior, mf.pos_neg_energy_ratio, mf.n_pieces]; %#ok<AGROW>
end

%% 9. Save Summary CSV & Best MAT
T_res = struct2table(results);
csv_path = fullfile(track_dir, 'track2_summary.csv');
writetable(T_res, csv_path);
fprintf('\nSaved summary table (%d runs) to %s\n', height(T_res), csv_path);

best_imgr    = imgr_hybrid;
best_metrics = rec_hyb;
best_sig_met = analyze_phantom_recon(fmdl, best_imgr.img_sigma, vhm, re_4pt_wmean, 'DistToBdry', d_bdry);
best_eps_met_neg = analyze_phantom_recon(fmdl, best_imgr.img_eps, vhm, re_4pt_wmean, 'DistToBdry', d_bdry);
img_ep_flip = best_imgr.img_eps; img_ep_flip.elem_data = -best_imgr.delta_eps_r;
best_eps_met_pos = analyze_phantom_recon(fmdl, img_ep_flip, vhm, re_4pt_wmean, 'DistToBdry', d_bdry);

% Print piece tables for best model
fprintf('\n=== BEST TRACK 2 MODEL PIECE DETAILS ===\n');
fprintf('Conductivity (delta_sigma) pieces (%d):\n', best_sig_met.n_pieces);
for p = 1:best_sig_met.n_pieces
    pc = best_sig_met.pieces(p);
    fprintf('  SIG p%d: elems=%d, vol=%.2f cm3, ctr=[%+.2f, %+.2f, %.2f], z=[%.2f, %.2f], mean_ds=%.4f S/m\n', ...
        p, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
end
fprintf('Permittivity (+delta_eps_r) pieces (%d):\n', best_eps_met_pos.n_pieces);
for p = 1:best_eps_met_pos.n_pieces
    pc = best_eps_met_pos.pieces(p);
    fprintf('  EPS(+) p%d: elems=%d, vol=%.2f cm3, ctr=[%+.2f, %+.2f, %.2f], z=[%.2f, %.2f], mean_de=+%.2e\n', ...
        p, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, -pc.mean_dx);
end
fprintf('Permittivity (-delta_eps_r) pieces (%d):\n', best_eps_met_neg.n_pieces);
for p = 1:best_eps_met_neg.n_pieces
    pc = best_eps_met_neg.pieces(p);
    fprintf('  EPS(-) p%d: elems=%d, vol=%.2f cm3, ctr=[%+.2f, %+.2f, %.2f], z=[%.2f, %.2f], mean_de=%.2e\n', ...
        p, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
end

best_mat_path = fullfile(track_dir, 'best_track2.mat');
save(best_mat_path, 'best_imgr', 'best_metrics', 'best_sig_met', 'best_eps_met_pos', 'best_eps_met_neg', ...
    'disp_stats', 'fusion_rows', 'm_trim', 'm_4bad', 'm_26_30', 'w_huber', 'w_im_snr', 'W_re', 'W_im', ...
    'vhm', 're_4pt_wmean', 'Vc_raw', 'Vc_deskw', 'T_res', '-v7.3');
fprintf('Saved %s\n', best_mat_path);

%% 10. Generate track2_comparison.png
% Shows: direct 5 kHz vs 10 kHz vs multi-frequency spectral intercept (sigma)
%        vs frequency-slope (eps_r) in both coronal XZ and mid-axial XY,
%        plus quantitative dispersion plot of measured phase_k vs frequency.
im_5k    = recon_store.f5k_tikh_hub_shl;
im_10k   = recon_store.f10k_tikh_hub_shl;
im_mf_re = recon_store.mf_4pt_intRe_hub_tikh;
im_mf_sl = recon_store.mf_2pt_diff_dsk_tikh;

% Build interpolants on continuous grids
nx = 150; nz = 220;
gx = linspace(-5.2, 5.2, nx);
gz = linspace(1.5, 18.5, nz);
[Xg_xz, Zg_xz] = meshgrid(gx, gz);
a_xz = 5.0 - (Zg_xz / 20.0) * 2.0;
b_xz = 4.25 - (Zg_xz / 20.0) * 2.0;
in_xz = (Xg_xz ./ a_xz).^2 <= 1.0;

gxx = linspace(-4.4, 4.4, 140);
gyy = linspace(-3.6, 3.6, 120);
[X_xy, Y_xy] = meshgrid(gxx, gyy);
in_xy = (X_xy / 4.0).^2 + (Y_xy / 3.25).^2 <= 1.0;

fields_comp = {
    'Direct 5013 Hz (\Delta\sigma)',        im_5k.delta_sigma,       '\Delta\sigma (S/m)',  [-0.16, 0.16], 'turbo';
    'Direct 10355 Hz (\Delta\sigma)',       im_10k.delta_sigma,      '\Delta\sigma (S/m)',  [-0.16, 0.16], 'turbo';
    'Spectral Intercept (\Delta\sigma)',    im_mf_re.delta_sigma,    '\Delta\sigma (S/m)',  [-0.16, 0.16], 'turbo';
    'Spectral Slope dIm/d\omega (\Delta\epsilon_r)', im_mf_sl.delta_eps_r, '\Delta\epsilon_r', [-7e4, 7e4], 'parula';
};

fig_cmp = figure('Position', [40, 40, 1750, 1140], 'Color', 'w', 'Visible', 'off');

for c = 1:4
    ttl  = fields_comp{c, 1};
    vals = double(fields_comp{c, 2}(:));
    clbl = fields_comp{c, 3};
    clim = fields_comp{c, 4};
    cmap = fields_comp{c, 5};

    F = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), vals, 'linear', 'nearest');
    V_xz = F(Xg_xz, zeros(size(Xg_xz)), Zg_xz); V_xz(~in_xz) = NaN;
    V_xy = F(X_xy, Y_xy, 10.0 * ones(size(X_xy))); V_xy(~in_xy) = NaN;

    ax1 = subplot(3, 4, c);
    imagesc(gx, gz, V_xz); set(gca, 'YDir', 'normal');
    colormap(ax1, cmap); caxis(clim);
    cb1 = colorbar; cb1.Label.String = clbl;
    axis equal tight; xlim([-4.8, 4.8]); ylim([1.5, 18.5]);
    title(ttl, 'FontWeight', 'bold', 'FontSize', 10);
    if c == 1; ylabel({'Coronal XZ (Y = 0 cm)', 'Z (cm)'}, 'FontWeight', 'bold'); else; ylabel('Z (cm)'); end
    xlabel('X (cm)');

    ax2 = subplot(3, 4, c + 4);
    imagesc(gxx, gyy, V_xy); set(gca, 'YDir', 'normal');
    colormap(ax2, cmap); caxis(clim);
    cb2 = colorbar; cb2.Label.String = clbl;
    axis equal tight; xlim([-4.3, 4.3]); ylim([-3.5, 3.5]);
    title(['Z = 10 cm | ' ttl], 'FontWeight', 'bold', 'FontSize', 9.5);
    if c == 1; ylabel({'Mid-Axial XY (Z = 10 cm)', 'Y (cm)'}, 'FontWeight', 'bold'); else; ylabel('Y (cm)'); end
    xlabel('X (cm)');
end

% Row 3 Left (subplots 9-10): Quantitative dispersion plot of measured phase_k vs frequency
ax3 = subplot(3, 4, [9, 10]);
hold(ax3, 'on');
yyaxis(ax3, 'left');
errorbar(freqs, disp_stats.cal_ph_med_q4, disp_stats.cal_ph_mad_q4, 'bo-', 'LineWidth', 1.8, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'b', 'DisplayName', 'Calibrated Q4 Phase Residual (Med \pm MAD)');
plot(freqs, disp_stats.gc_angle_deg, 'rs--', 'LineWidth', 1.6, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'r', 'DisplayName', 'Global Calibration Phase \angle g_c');
yline(0, 'k:', 'HandleVisibility', 'off');
ylabel(ax3, 'Phase Angle (degrees)', 'FontWeight', 'bold');
ylim(ax3, [-70, 70]);
text(ax3, 80, 56, sprintf('73 Hz: MAD=%.0f^\\circ, \\angle g_c=+172^\\circ (noise)', disp_stats.cal_ph_mad_q4(1)), ...
    'FontSize', 8, 'Color', [0.3 0.1 0.1], 'BackgroundColor', [1 1 1 0.8]);

yyaxis(ax3, 'right');
plot(freqs, disp_stats.rec_corr_re, 'g^-', 'LineWidth', 1.6, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'g', 'DisplayName', 'Reciprocity r(Re)');
plot(freqs, disp_stats.rec_corr_im, 'mv:', 'LineWidth', 1.6, 'MarkerSize', 7, ...
    'DisplayName', 'Reciprocity r(Im) Raw');
plot(freqs, disp_stats.rec_corr_im_deskw, 'kd-', 'LineWidth', 1.8, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'k', 'DisplayName', 'Reciprocity r(Im) De-skewed');
ylabel(ax3, 'Channel Reciprocity Correlation r', 'FontWeight', 'bold');
ylim(ax3, [-0.05, 1.05]);

set(ax3, 'XScale', 'log');
xticks(ax3, freqs);
xticklabels(ax3, {'73 Hz', '207 Hz', '5013 Hz', '10355 Hz'});
xlim(ax3, [50, 15000]);
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, 'Excitation Frequency (Hz, log scale)', 'FontWeight', 'bold');
title(ax3, 'Measured Phase Dispersion & Reciprocity Coherence vs Frequency', 'FontWeight', 'bold', 'FontSize', 10.5);
legend(ax3, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);

% Row 3 Right (subplots 11-12): Quartile Im RMS & Cross-Frequency Coherence (5 kHz vs 10 kHz)
ax4 = subplot(3, 4, [11, 12]);
hold(ax4, 'on');
yyaxis(ax4, 'left');
b = bar(1:4, [disp_stats.q_rms_im3(:), disp_stats.q_rms_im4(:)], 'grouped');
b(1).FaceColor = [0.20, 0.55, 0.85]; b(1).DisplayName = 'RMS Im(V_{cal}) @ 5013 Hz';
b(2).FaceColor = [0.85, 0.35, 0.20]; b(2).DisplayName = 'RMS Im(V_{cal}) @ 10355 Hz';
ylabel(ax4, 'Quadrature Voltage RMS', 'FontWeight', 'bold');
ylim(ax4, [0, 0.036]);

yyaxis(ax4, 'right');
plot(1:4, disp_stats.q_corr_im34, 'ko-', 'LineWidth', 2.0, 'MarkerSize', 8, ...
    'MarkerFaceColor', [0.95, 0.75, 0.10], 'DisplayName', 'Cross-Freq Corr(Im_{5k}, Im_{10k})');
ylabel(ax4, 'Cross-Frequency Correlation r', 'FontWeight', 'bold');
ylim(ax4, [-0.35, 1.05]);

xticks(ax4, 1:4);
xticklabels(ax4, {'Q1 (Tiny |V_h|)', 'Q2 (Low |V_h|)', 'Q3 (Mid |V_h|)', 'Q4 (High |V_h|)'});
grid(ax4, 'on'); box(ax4, 'on');
title(ax4, 'Quadrature Signal SNR Across |V_h| Quartiles (m_{trim}, N=1586)', 'FontWeight', 'bold', 'FontSize', 10.5);
legend(ax4, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);

sgtitle('\bf Track 2: Complex Admittivity (\Delta\sigma & \Delta\epsilon_r) — Single-Freq Phase vs Multi-Freq Spectral Regression', 'FontSize', 13);
cmp_png = fullfile(track_dir, 'track2_comparison.png');
exportgraphics(fig_cmp, cmp_png, 'Resolution', 250);
close(fig_cmp);
fprintf('Saved %s\n', cmp_png);

%% 11. Render the 6 Standard PNGs into best_figures/
best_fig_dir = fullfile(track_dir, 'best_figures');
if ~exist(best_fig_dir, 'dir'); mkdir(best_fig_dir); end

render_measurement_recon_figures(fmdl, imgI_gt, best_imgr.img_sigma, vhm, re_4pt_wmean, ...
    best_fig_dir, 'track2_best', ...
    'BkgSigma', sigma_gel, ...
    'DeltaEps', best_imgr.delta_eps_r, ...
    'BkgEpsR', 80.0, ...
    'TagTitle', 'Track 2 Best (4-pt Weighted Re + 10.35 kHz De-skewed Im, Tikh Shell+Huber)');
fprintf('Rendered 6 standard figures into %s\n', best_fig_dir);

%% 12. Clean up private EIDORS cache
if exist(cache_dir, 'dir')
    rmdir(cache_dir, 's');
    fprintf('Cleaned up private EIDORS cache %s\n', cache_dir);
end

fprintf('\n=== TRACK 2 BENCHMARK COMPLETE ===\n');

%% Local Helpers (pure base MATLAB, no toolboxes)
function c = safe_corr(a, b)
    a = double(a(:)); b = double(b(:));
    valid = isfinite(a) & isfinite(b);
    a = a(valid); b = b(valid);
    if numel(a) < 2 || std(a) == 0 || std(b) == 0
        c = 0;
    else
        C = corrcoef(a, b);
        c = C(1, 2);
    end
end

function [a, b] = local_chan_wls(Y, w_vec, W_mat, idx)
    Ys = Y(:, idx);
    Ws = W_mat(:, idx);
    ws = w_vec(idx); ws = ws(:)';
    Wsum = max(1e-30, sum(Ws, 2));
    wbar = sum(Ws .* ws, 2) ./ Wsum;
    dw   = bsxfun(@minus, ws, wbar);
    denom = max(1e-30, sum(Ws .* (dw .^ 2), 2));
    ybar = sum(Ws .* Ys, 2) ./ Wsum;
    b = sum(Ws .* bsxfun(@minus, Ys, ybar) .* dw, 2) ./ denom;
    a = ybar - wbar .* b;
end

function rec = evaluate_entry(name, stage, mask_name, n_ch, freq_label, prior, weighting, hp, ...
        fmdl, imgr, vhm, vi_u, d_bdry, int_m, r_sig_ab, r_eps_ab)
    ms = analyze_phantom_recon(fmdl, imgr.img_sigma, vhm, real(vi_u), 'DistToBdry', d_bdry);
    me_neg = analyze_phantom_recon(fmdl, imgr.img_eps, vhm, real(vi_u), 'DistToBdry', d_bdry);
    img_ep_flip = imgr.img_eps; img_ep_flip.elem_data = -imgr.delta_eps_r;
    me_pos = analyze_phantom_recon(fmdl, img_ep_flip, vhm, real(vi_u), 'DistToBdry', d_bdry);

    bone_core = int_m & (imgr.delta_sigma < 0.35 * ms.min_delta_sigma_int);
    if any(bone_core)
        mean_ep_core = mean(imgr.delta_eps_r(bone_core));
    else
        mean_ep_core = NaN;
    end

    rec = struct();
    rec.name          = name;
    rec.stage         = stage;
    rec.mask_name     = mask_name;
    rec.n_ch          = n_ch;
    rec.freq_label    = freq_label;
    rec.prior         = prior;
    rec.weighting     = weighting;
    rec.hp            = hp;
    rec.corr_vh_vi    = ms.corr_vh_vi;
    rec.rel_fwd_res   = ms.rel_fwd_residual;
    rec.bar_sig       = ms.boundary_interior_ratio;
    rec.cnr_sig       = ms.cnr_interior;
    rec.pos_neg_sig   = ms.pos_neg_energy_ratio;
    rec.min_sig       = ms.min_delta_sigma_int;
    rec.max_sig       = ms.max_delta_sigma_int;
    rec.med_sig       = ms.median_int;
    rec.mad_sig       = ms.mad_int;
    rec.n_pieces_sig  = ms.n_pieces;
    if ms.n_pieces >= 1
        rec.piece1_vol  = ms.pieces(1).vol_cm3;
        rec.piece1_zmin = ms.pieces(1).z_min;
        rec.piece1_zmax = ms.pieces(1).z_max;
    else
        rec.piece1_vol = 0; rec.piece1_zmin = NaN; rec.piece1_zmax = NaN;
    end
    if ms.n_pieces >= 2
        rec.piece2_vol  = ms.pieces(2).vol_cm3;
        rec.piece2_zmin = ms.pieces(2).z_min;
        rec.piece2_zmax = ms.pieces(2).z_max;
    else
        rec.piece2_vol = 0; rec.piece2_zmin = NaN; rec.piece2_zmax = NaN;
    end
    rec.bar_eps       = me_neg.boundary_interior_ratio;
    rec.cnr_eps_neg   = me_neg.cnr_interior;
    rec.cnr_eps_pos   = me_pos.cnr_interior;
    rec.min_eps       = me_neg.min_delta_sigma_int;
    rec.max_eps       = me_neg.max_delta_sigma_int;
    rec.med_eps       = me_neg.median_int;
    rec.mad_eps       = me_neg.mad_int;
    rec.n_pieces_eps_neg = me_neg.n_pieces;
    rec.n_pieces_eps_pos = me_pos.n_pieces;
    rec.r_sig_eps     = safe_corr(imgr.delta_sigma(int_m), imgr.delta_eps_r(int_m));
    rec.mean_eps_bone_core = mean_ep_core;
    rec.split_half_sig = r_sig_ab;
    rec.split_half_eps = r_eps_ab;
end

function print_summary_line(r)
    fprintf('  %-34s | hp=%.2f | corr=%.4f BAR=%.2f CNR=%.2f p/n=%.2f p=%d | EPS: CNR(-)=%.2f CNR(+)=%.2f r=%.3f sh_s=%.2f sh_e=%.2f\n', ...
        r.name, r.hp, r.corr_vh_vi, r.bar_sig, r.cnr_sig, r.pos_neg_sig, r.n_pieces_sig, ...
        r.cnr_eps_neg, r.cnr_eps_pos, r.r_sig_eps, r.split_half_sig, r.split_half_eps);
end
