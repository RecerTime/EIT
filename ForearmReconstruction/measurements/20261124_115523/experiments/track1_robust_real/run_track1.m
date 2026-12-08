%% run_track1.m
% Track 1: Hardware Fault Mitigation, Electrode Gain Calibration & Robust Real Inversion
% Self-contained benchmark inside:
%   Forearm_Reconstruction/measurements/20261124_115523/experiments/track1_robust_real/
%
% Uses base MATLAB + EIDORS only (no Statistics or Image Processing Toolbox).

clearvars; clc;
maxNumCompThreads(2);
t_all = tic;

track_dir   = fileparts(mfilename('fullpath'));
exp_dir     = fileparts(track_dir);
forearm_dir = fileparts(fileparts(fileparts(exp_dir)));
repo_dir    = fileparts(forearm_dir);

addpath(fullfile(forearm_dir, 'functions'));
run(fullfile(repo_dir, 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m'));

cache_tmp = fullfile(track_dir, 'eidors_tmp');
if ~exist(cache_tmp, 'dir'); mkdir(cache_tmp); end
eidors_cache('cache_path', cache_tmp);

fprintf('Loading shared_acq_forward.mat (read-only)...\n');
load(fullfile(exp_dir, 'shared_acq_forward.mat'), ...
    'fmdl_acq', 'imgH_acq', 'imgI_gt_acq', 'vh_hom_acq', 'J_hom_acq', ...
    'raw_meas', 'centroids', 'vols', 'd_bdry', 'd_elec', 'T_cfg', 'sigma_gel');

vh  = double(vh_hom_acq.meas(:));
src = double(raw_meas.src_elec(:));
snk = double(raw_meas.snk_elec(:));
mp  = double(raw_meas.meas_pos_elec(:));
mn  = double(raw_meas.meas_neg_elec(:));
M_tot = numel(vh);
N_el  = size(J_hom_acq, 2);

%% 1. Prepare Multi-Frequency Signals (vs vs vns)
freqs = raw_meas.freqs;
vs_all  = raw_meas.amp .* cosd(raw_meas.phase_diff);
vns_all = (raw_meas.amp ./ max(1e-12, raw_meas.ref)) .* cosd(raw_meas.phase_diff);

sig_map = struct();
sig_map.f73_vs     = vs_all(:, 1);
sig_map.f73_vns    = vns_all(:, 1);
sig_map.f207_vs    = vs_all(:, 2);
sig_map.f207_vns   = vns_all(:, 2);
sig_map.f5013_vs   = vs_all(:, 3);
sig_map.f5013_vns  = vns_all(:, 3);
sig_map.f10355_vs  = vs_all(:, 4);
sig_map.f10355_vns = vns_all(:, 4);
sig_map.hf_avg_vs  = 0.5 * (vs_all(:, 3) + vs_all(:, 4));
sig_map.hf_avg_vns = 0.5 * (vns_all(:, 3) + vns_all(:, 4));

%% 2. Automated Hardware Diagnostics (ref, Reciprocity, Per-Electrode Consistency)
ref10 = raw_meas.ref(:, 4);
med_ref10 = median(ref10);
drv_med_ref = zeros(64, 1);
for e = 1:64
    drv_med_ref(e) = median(ref10((src == e) | (snk == e)));
end
bad_ref = find(drv_med_ref > 2.0 * med_ref10)';

% Reciprocity pairing across all 2176 channels
key_fwd = src * 1e6 + snk * 1e4 + mp * 1e2 + mn;
rec_idx = zeros(M_tot, 1);
rec_sgn = zeros(M_tot, 1);
for i = 1:M_tot
    ks = [mp(i)*1e6 + mn(i)*1e4 + src(i)*1e2 + snk(i), ...
          mn(i)*1e6 + mp(i)*1e4 + src(i)*1e2 + snk(i), ...
          mp(i)*1e6 + mn(i)*1e4 + snk(i)*1e2 + src(i), ...
          mn(i)*1e6 + mp(i)*1e4 + snk(i)*1e2 + src(i)];
    sg = [1, -1, -1, 1];
    for q = 1:4
        j = find(key_fwd == ks(q), 1);
        if ~isempty(j); rec_idx(i) = j; rec_sgn(i) = sg(q); break; end
    end
end

m_noref = ~ismember(src, bad_ref) & ~ismember(snk, bad_ref) & ...
          ~ismember(mp, bad_ref)  & ~ismember(mn, bad_ref);
v10 = sig_map.f10355_vns;
med_v10 = median(abs(v10(m_noref)));
g_nr = (v10(m_noref)' * vh(m_noref)) / max(1e-30, vh(m_noref)' * vh(m_noref));
vc_nr = v10 / g_nr;

e_rec_nf = nan(64, 1);
e_corr   = nan(64, 1);
for e = 1:64
    if ismember(e, bad_ref); continue; end
    me = m_noref & ((src == e) | (snk == e) | (mp == e) | (mn == e));
    C_e = corrcoef(vh(me), vc_nr(me));
    e_corr(e) = C_e(1, 2);
    mr = me & (rec_idx > 0);
    if any(mr)
        vf = v10(mr);
        vr = rec_sgn(mr) .* v10(rec_idx(mr));
        e_rec_nf(e) = median(abs(vf - vr) ./ (0.5 * (abs(vf) + abs(vr)) + 0.5 * med_v10));
    end
end

bad_rec  = find(e_rec_nf > 0.42)';
bad_corr = find(e_corr < 0.80)';
bad_auto_rec  = unique([bad_ref, bad_rec]);
bad_auto_corr = unique([bad_ref, bad_corr]);
bad_auto_full = unique([bad_ref, bad_rec, bad_corr]);

fprintf('\n=== Automated Hardware Pruning Diagnostics (10355 Hz) ===\n');
fprintf('  bad_ref  (drv_med_ref > 2.0*med): %s\n', mat2str(bad_ref));
fprintf('  bad_rec  (rec_nf > 0.42):         %s\n', mat2str(bad_rec));
fprintf('  bad_corr (within-elec corr <0.8): %s\n', mat2str(bad_corr));
fprintf('  auto_rec  union: %s\n', mat2str(bad_auto_rec));
fprintf('  auto_corr union: %s\n', mat2str(bad_auto_corr));
fprintf('  auto_full union: %s\n', mat2str(bad_auto_full));

%% Helper: G_base Cache & Experiment Registry
G_cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
records = {};
key_snaps = struct();

%% TASK 1: Frequency & Signal Normalization Sweep
fprintf('\n=== TASK 1: Frequency & Signal Normalization Sweep ===\n');
freq_keys = {'f73_vs', 'f73_vns', 'f207_vs', 'f207_vns', 'f5013_vs', 'f5013_vns', ...
             'f10355_vs', 'f10355_vns', 'hf_avg_vs', 'hf_avg_vns'};
prune_t1 = {{'none', []}, {'26_30_41_42', [26, 30, 41, 42]}};

for pi = 1:numel(prune_t1)
    pname = prune_t1{pi}{1};
    bad_e = prune_t1{pi}{2};
    mask  = build_elec_mask(src, snk, mp, mn, bad_e);
    [G_base, invR, Jk, cn] = get_cached_G(G_cache, J_hom_acq, mask, d_bdry, 0.50, 1.0, pname);
    vh_k = vh(mask);
    for fi = 1:numel(freq_keys)
        fk = freq_keys{fi};
        v_raw = sig_map.(fk);
        [v_cal, g_glob] = fit_global_gain(v_raw, vh, mask);
        vc_k = v_cal(mask);
        [dx, w_ch] = solve_from_G(G_base, Jk, invR, vh_k, vc_k, 0.08, false);
        imgr = mk_image(fmdl_acq, 0); imgr.elem_data = dx;
        met = analyze_phantom_recon(fmdl_acq, imgr, vh_k, vc_k, 'DistToBdry', d_bdry);
        exp_id = sprintf('T1_%s_%s', fk, pname);
        records{end+1} = make_record(exp_id, 'Task1_FreqNorm', fk, pname, bad_e, ...
            'global', 0.08, 0.50, 1.0, false, sum(mask), met, g_glob, []); %#ok<SAGROW>
        if strcmp(exp_id, 'T1_f73_vs_none')
            key_snaps.baseline = pack_snap(exp_id, imgr, met, mask, bad_e, vc_k, vh_k, w_ch, 0.08, 0.50, 1.0, false);
        elseif strcmp(exp_id, 'T1_f10355_vns_none')
            key_snaps.freq10k_none = pack_snap(exp_id, imgr, met, mask, bad_e, vc_k, vh_k, w_ch, 0.08, 0.50, 1.0, false);
        end
    end
end

%% TASK 2: Data-Driven Faulty Electrode & Channel Outlier Pruning
fprintf('\n=== TASK 2: Electrode & Channel Outlier Pruning Sweep ===\n');
prune_sets = {
    'none',              [],            0.0;
    'e26',               [26],          0.0;
    '26_30',             [26, 30],      0.0;
    '26_30_41_42',       [26, 30, 41, 42], 0.0;
    '26_30_41_42_mad35', [26, 30, 41, 42], 3.5;
    'auto_ref_mad35',    bad_ref,       3.5;
    'auto_rec_mad35',    bad_auto_rec,  3.5;
    'auto_corr_mad35',   bad_auto_corr, 3.5;
    'auto_full_mad35',   bad_auto_full, 3.5;
};

for fk_cell = {'f10355_vns', 'hf_avg_vns'}
    fk = fk_cell{1};
    v_raw = sig_map.(fk);
    for pi = 1:size(prune_sets, 1)
        pname = prune_sets{pi, 1};
        bad_e = prune_sets{pi, 2};
        mthr  = prune_sets{pi, 3};
        mask  = build_mask_with_mad(v_raw, vh, src, snk, mp, mn, bad_e, mthr);
        [G_base, invR, Jk, ~] = get_cached_G(G_cache, J_hom_acq, mask, d_bdry, 0.50, 1.0, [fk '_' pname]);
        vh_k = vh(mask);
        [v_cal, g_glob] = fit_global_gain(v_raw, vh, mask);
        vc_k = v_cal(mask);
        [dx, w_ch] = solve_from_G(G_base, Jk, invR, vh_k, vc_k, 0.08, false);
        imgr = mk_image(fmdl_acq, 0); imgr.elem_data = dx;
        met = analyze_phantom_recon(fmdl_acq, imgr, vh_k, vc_k, 'DistToBdry', d_bdry);
        exp_id = sprintf('T2_%s_%s', fk, pname);
        records{end+1} = make_record(exp_id, 'Task2_Prune', fk, pname, bad_e, ...
            'global', 0.08, 0.50, 1.0, false, sum(mask), met, g_glob, []); %#ok<SAGROW>
        if strcmp(exp_id, 'T2_f10355_vns_auto_corr_mad35')
            key_snaps.prune_auto = pack_snap(exp_id, imgr, met, mask, bad_e, vc_k, vh_k, w_ch, 0.08, 0.50, 1.0, false);
        end
    end
end

%% TASK 3: Multiplicative Per-Electrode Gain / Contact-Impedance Calibration
fprintf('\n=== TASK 3: Multiplicative Log-Gain Calibration Sweep ===\n');
t3_masks = {
    '26_30_41_42_mad35', [26, 30, 41, 42], 3.5;
    'auto_rec_mad35',    bad_auto_rec,     3.5;
    'auto_corr_mad35',   bad_auto_corr,    3.5;
};
cal_modes = {'vs_global', 'vns_global', 'vns_lg64', 'vns_lg128'};

for mi = 1:size(t3_masks, 1)
    pname = t3_masks{mi, 1};
    bad_e = t3_masks{mi, 2};
    mthr  = t3_masks{mi, 3};
    % Define channel mask consistently using 10kHz vns MAD filter
    mask = build_mask_with_mad(sig_map.f10355_vns, vh, src, snk, mp, mn, bad_e, mthr);
    vh_k = vh(mask);
    [G_base, invR, Jk, ~] = get_cached_G(G_cache, J_hom_acq, mask, d_bdry, 0.50, 1.0, ['T3_' pname]);
    
    for fk_cell = {'f10355', 'hf_avg'}
        fk = fk_cell{1};
        v_vs  = sig_map.([fk '_vs']);
        v_vns = sig_map.([fk '_vns']);
        for ci = 1:numel(cal_modes)
            cm = cal_modes{ci};
            lg_params = [];
            if strcmp(cm, 'vs_global')
                [v_cal, g_sc] = fit_global_gain(v_vs, vh, mask);
            elseif strcmp(cm, 'vns_global')
                [v_cal, g_sc] = fit_global_gain(v_vns, vh, mask);
            elseif strcmp(cm, 'vns_lg64')
                [v_cal, g_sc, lg_params] = fit_loggain(v_vns, vh, src, snk, mp, mn, mask, false, 2.0);
            else
                [v_cal, g_sc, lg_params] = fit_loggain(v_vns, vh, src, snk, mp, mn, mask, true, 2.0);
            end
            vc_k = v_cal(mask);
            [dx, w_ch] = solve_from_G(G_base, Jk, invR, vh_k, vc_k, 0.08, false);
            imgr = mk_image(fmdl_acq, 0); imgr.elem_data = dx;
            met = analyze_phantom_recon(fmdl_acq, imgr, vh_k, vc_k, 'DistToBdry', d_bdry);
            exp_id = sprintf('T3_%s_%s_%s', fk, pname, cm);
            records{end+1} = make_record(exp_id, 'Task3_Calib', fk, pname, bad_e, ...
                cm, 0.08, 0.50, 1.0, false, sum(mask), met, g_sc, lg_params); %#ok<SAGROW>
            if strcmp(exp_id, 'T3_f10355_auto_corr_mad35_vns_lg64')
                key_snaps.calib_lg64 = pack_snap(exp_id, imgr, met, mask, bad_e, vc_k, vh_k, w_ch, 0.08, 0.50, 1.0, false);
            end
        end
    end
end

%% TASK 4: Robust Dual Woodbury Inversion Sweep (hp, noser_exponent, IRLS, boundary damping)
fprintf('\n=== TASK 4: Robust Dual Woodbury Inversion Sweep ===\n');
t4_datasets = {
    'f10355_26_30_41_42_mad35_lg64',  sig_map.f10355_vns, [26, 30, 41, 42], 3.5, 'vns_lg64';
    'f10355_auto_rec_mad35_lg64',     sig_map.f10355_vns, bad_auto_rec,     3.5, 'vns_lg64';
    'f10355_auto_corr_mad35_glob',    sig_map.f10355_vns, bad_auto_corr,    3.5, 'vns_global';
    'f10355_auto_corr_mad35_lg64',    sig_map.f10355_vns, bad_auto_corr,    3.5, 'vns_lg64';
    'hf_avg_auto_corr_mad35_lg64',    sig_map.hf_avg_vns, bad_auto_corr,    3.5, 'vns_lg64';
    'hf_avg_auto_corr_mad35_lg128',   sig_map.hf_avg_vns, bad_auto_corr,    3.5, 'vns_lg128';
};

hp_grid    = [0.04, 0.06, 0.08, 0.12, 0.18];
noser_grid = [0.35, 0.50];
bw_grid    = [1.0, 3.0];
irls_grid  = [false, true];

% Track all Task 4 candidate structs to pick the global best cleanly
all_cands = struct('exp_id', {}, 'imgr', {}, 'met', {}, 'mask', {}, 'bad_e', {}, ...
    'vc_k', {}, 'vh_k', {}, 'w_ch', {}, 'hp', {}, 'p_exp', {}, 'bw', {}, ...
    'irls', {}, 'cal_mode', {}, 'freq_lbl', {}, 'g_sc', {}, 'lg_params', {});

for di = 1:size(t4_datasets, 1)
    dname = t4_datasets{di, 1};
    v_raw = t4_datasets{di, 2};
    bad_e = t4_datasets{di, 3};
    mthr  = t4_datasets{di, 4};
    cm    = t4_datasets{di, 5};
    
    mask = build_mask_with_mad(v_raw, vh, src, snk, mp, mn, bad_e, mthr);
    vh_k = vh(mask);
    lg_params = [];
    if strcmp(cm, 'vns_global')
        [v_cal, g_sc] = fit_global_gain(v_raw, vh, mask);
    elseif strcmp(cm, 'vns_lg64')
        [v_cal, g_sc, lg_params] = fit_loggain(v_raw, vh, src, snk, mp, mn, mask, false, 2.0);
    else
        [v_cal, g_sc, lg_params] = fit_loggain(v_raw, vh, src, snk, mp, mn, mask, true, 2.0);
    end
    vc_k = v_cal(mask);
    
    % Only build unique G_base per (mask, noser_exp, bw)
    mask_tag = sprintf('M%d_%s', sum(mask), mat2str(bad_e));
    for p_exp = noser_grid
        for bw = bw_grid
            [G_base, invR, Jk, ~] = get_cached_G(G_cache, J_hom_acq, mask, d_bdry, p_exp, bw, mask_tag);
            for irls_flag = irls_grid
                for hp = hp_grid
                    [dx, w_ch] = solve_from_G(G_base, Jk, invR, vh_k, vc_k, hp, irls_flag);
                    imgr = mk_image(fmdl_acq, 0); imgr.elem_data = dx;
                    met = analyze_phantom_recon(fmdl_acq, imgr, vh_k, vc_k, 'DistToBdry', d_bdry);
                    exp_id = sprintf('T4_%s_p%.2f_bw%.0f_hp%.2f_irls%d', dname, p_exp, bw, hp, double(irls_flag));
                    records{end+1} = make_record(exp_id, 'Task4_Inversion', dname, mask_tag, bad_e, ...
                        cm, hp, p_exp, bw, irls_flag, sum(mask), met, g_sc, lg_params); %#ok<SAGROW>
                    
                    c_entry.exp_id    = exp_id;
                    c_entry.imgr      = imgr;
                    c_entry.met       = met;
                    c_entry.mask      = mask;
                    c_entry.bad_e     = bad_e;
                    c_entry.vc_k      = vc_k;
                    c_entry.vh_k      = vh_k;
                    c_entry.w_ch      = w_ch;
                    c_entry.hp        = hp;
                    c_entry.p_exp     = p_exp;
                    c_entry.bw        = bw;
                    c_entry.irls      = irls_flag;
                    c_entry.cal_mode  = cm;
                    c_entry.freq_lbl  = dname;
                    c_entry.g_sc      = g_sc;
                    c_entry.lg_params = lg_params;
                    all_cands(end+1)  = c_entry; %#ok<SAGROW>
                end
            end
        end
    end
end

%% Save Complete Summary CSV
T_sum = vertcat(records{:});
csv_path = fullfile(track_dir, 'track1_summary.csv');
writetable(T_sum, csv_path);
fprintf('\nSaved %d experiment rows to %s\n', height(T_sum), csv_path);

%% Select Best Track 1 Candidate
% Selection criteria among physically plausible, high-correlation, low-BAR reconstructions:
%   - corr_vh_vi >= 0.990
%   - boundary_interior_ratio <= 0.60
%   - pos_neg_energy_ratio >= 2.5
%   - min_delta_sigma_int >= -0.45 && max_delta_sigma_int <= 0.45
%   - n_pieces >= 2
% Score prioritizes interior CNR, P/N asymmetry, low BAR, and data fidelity:
scores = -inf(numel(all_cands), 1);
for i = 1:numel(all_cands)
    m = all_cands(i).met;
    if m.corr_vh_vi >= 0.990 && m.boundary_interior_ratio <= 0.60 && ...
       m.pos_neg_energy_ratio >= 2.5 && m.min_delta_sigma_int >= -0.45 && ...
       m.max_delta_sigma_int <= 0.45 && m.n_pieces >= 2
        scores(i) = m.cnr_interior * (min(m.pos_neg_energy_ratio, 8.0)^0.35) / ...
                    max(0.35, m.boundary_interior_ratio) + 20.0 * (m.corr_vh_vi - 0.99);
    end
end
[best_score, best_idx] = max(scores);
if isinf(best_score)
    % Fallback if strict thresholds missed
    [~, best_idx] = max(arrayfun(@(c) c.met.cnr_interior / max(0.3, c.met.boundary_interior_ratio), all_cands));
end
[~, top_ord] = sort(scores, 'descend');
fprintf('\n=== TOP 10 RANKED TASK 4 CANDIDATES ===\n');
for k = 1:min(10, sum(isfinite(scores)))
    ci = top_ord(k);
    c = all_cands(ci);
    fprintf('#%2d (score=%6.2f) %-42s | corr=%.5f res=%.4f BAR=%.3f CNR=%.2f P/N=%.2f min=%+.3f max=%+.3f pcs=%d\n', ...
        k, scores(ci), c.exp_id, c.met.corr_vh_vi, c.met.rel_fwd_residual, ...
        c.met.boundary_interior_ratio, c.met.cnr_interior, c.met.pos_neg_energy_ratio, ...
        c.met.min_delta_sigma_int, c.met.max_delta_sigma_int, c.met.n_pieces);
end
best = all_cands(best_idx);
fprintf('\n=== BEST TRACK 1 CANDIDATE SELECTED: %s (Score=%.3f) ===\n', best.exp_id, best_score);
print_metrics_detail(best.met, best.imgr, fmdl_acq, d_bdry, best.vh_k, best.vc_k);

%% Build track1_comparison.png (2x6 grid: 5 stages Coronal/Axial + Bar chart of BAR & CNR_int)
fprintf('\nRendering track1_comparison.png...\n');
% Also ensure we have a pure baseline-pruned global-gain snapshot and calib snapshot on same p=0.50/best
stages = {
    '1. Baseline (73Hz vs, None)', key_snaps.baseline;
    '2. 10kHz vns (None)',         key_snaps.freq10k_none;
    '3. 10kHz + Auto Prune',       key_snaps.prune_auto;
    '4. + Log-Gain Calib',         key_snaps.calib_lg64;
    '5. + IRLS & Bdry Weight',     pack_snap(best.exp_id, best.imgr, best.met, best.mask, best.bad_e, best.vc_k, best.vh_k, best.w_ch, best.hp, best.p_exp, best.bw, best.irls);
};

fig_cmp = figure('Position', [30, 30, 1950, 820], 'Color', 'w', 'Visible', 'off');
gx = linspace(-5.0, 5.0, 130); gz = linspace(1.5, 18.5, 160);
[Xg, Zg] = meshgrid(gx, gz);
az_xz = 5.0 - (Zg / 20.0) * 2.0;
in_xz = (Xg ./ az_xz).^2 <= 1.0;

gy = linspace(-4.2, 4.2, 110);
[Xxy, Yxy] = meshgrid(gx, gy);
in_xy = (Xxy / 4.0).^2 + (Yxy / 3.25).^2 <= 1.0;

bar_vals = zeros(5, 1);
cnr_vals = zeros(5, 1);
for s = 1:5
    sname = stages{s, 1};
    snap  = stages{s, 2};
    dx_s  = double(snap.imgr.elem_data(:));
    bar_vals(s) = snap.met.boundary_interior_ratio;
    cnr_vals(s) = snap.met.cnr_interior;
    
    F = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), dx_s, 'linear', 'nearest');
    Vxz = F(Xg, zeros(size(Xg)), Zg); Vxz(~in_xz) = NaN;
    Vxy = F(Xxy, Yxy, 10.0 * ones(size(Xxy))); Vxy(~in_xy) = NaN;
    
    % Adaptive symmetric color scale for badly saturated stages 1-2 vs clean [-0.22, 0.16] for 3-5
    if s == 1
        clim = [-200, 200];
    elseif s == 2
        clim = [-20, 20];
    else
        clim = [-0.22, 0.16];
    end
    
    subplot(2, 6, s);
    imagesc(gx, gz, Vxz); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo');
    caxis(clim); colorbar; axis equal tight;
    title({sname, sprintf('corr=%.3f, res=%.2f', snap.met.corr_vh_vi, snap.met.rel_fwd_residual)}, 'FontSize', 9, 'FontWeight', 'bold');
    xlabel('X (cm)'); if s == 1; ylabel('Coronal Y=0 | Z (cm)', 'FontWeight', 'bold'); end
    
    subplot(2, 6, s + 6);
    imagesc(gx, gy, Vxy); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo');
    caxis(clim); colorbar; axis equal tight;
    title(sprintf('Z=10cm | BAR=%.2f, CNR=%.2f', snap.met.boundary_interior_ratio, snap.met.cnr_interior), 'FontSize', 9);
    xlabel('X (cm)'); if s == 1; ylabel('Axial Z=10 | Y (cm)', 'FontWeight', 'bold'); end
end

stage_short = {'1.Base', '2.10kHz', '3.Prune', '4.LogGain', '5.IRLS+BW'};
subplot(2, 6, 6);
bar(1:5, bar_vals, 0.6, 'FaceColor', [0.85, 0.33, 0.10]);
yline(0.60, 'k--', 'LineWidth', 1.0);
set(gca, 'XTick', 1:5, 'XTickLabel', stage_short, 'XTickLabelRotation', 25);
ylim([0, max(1.08, 1.18 * max(bar_vals))]);
ylabel('BAR (Boundary / Interior)'); title('Boundary-to-Interior Ratio (Lower=Better)', 'FontSize', 9, 'FontWeight', 'bold');
grid on;
for k = 1:5; text(k, bar_vals(k) + 0.03*max(bar_vals), sprintf('%.2f', bar_vals(k)), 'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold'); end

subplot(2, 6, 12);
bar(1:5, cnr_vals, 0.6, 'FaceColor', [0.12, 0.48, 0.78]);
set(gca, 'XTick', 1:5, 'XTickLabel', stage_short, 'XTickLabelRotation', 25);
ylim([0, max(24.5, 1.18 * max(cnr_vals))]);
ylabel('Interior CNR'); title('Interior Bone CNR (*=Unpruned Spike)', 'FontSize', 9, 'FontWeight', 'bold');
grid on;
for k = 1:5
    if k <= 2; lbl_c = sprintf('%.2f*', cnr_vals(k)); else; lbl_c = sprintf('%.2f', cnr_vals(k)); end
    text(k, cnr_vals(k) + 0.03*max(cnr_vals), lbl_c, 'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold');
end

sgtitle('\bf Track 1 Progression: Fault Mitigation, Log-Gain Calibration & Robust Dual Woodbury Inversion', 'FontSize', 12);
exportgraphics(fig_cmp, fullfile(track_dir, 'track1_comparison.png'), 'Resolution', 220);
close(fig_cmp);

%% Render 6 Standard Figures for Best Candidate in best_figures/
fprintf('Rendering 6 standard PNGs in best_figures/...\n');
best_fig_dir = fullfile(track_dir, 'best_figures');
if ~exist(best_fig_dir, 'dir'); mkdir(best_fig_dir); end

best_imgr = best.imgr;
best_imgr.abs_elem_data = max(1e-4, sigma_gel + double(best_imgr.elem_data(:)));
best_imgr.name = sprintf('Track 1 Best (%s)', best.exp_id);

tag_ttl = sprintf('Track 1 Best | %s | p=%.2f, bw=%.0f, hp=%.2f, IRLS=%d', ...
    strrep(best.freq_lbl, '_', ' '), best.p_exp, best.bw, best.hp, double(best.irls));
render_measurement_recon_figures(fmdl_acq, imgI_gt_acq, best_imgr, best.vh_k, best.vc_k, ...
    best_fig_dir, 'track1_best', 'BkgSigma', sigma_gel, 'TagTitle', tag_ttl);

%% Save best_track1.mat
fprintf('Saving best_track1.mat...\n');
best_metrics = best.met;
% Also attach ThresholdFrac=0.25 segmentation to best_metrics for documentation
best_metrics_tf25 = analyze_phantom_recon(fmdl_acq, best_imgr, best.vh_k, best.vc_k, ...
    'DistToBdry', d_bdry, 'ThresholdFrac', 0.25);
best_metrics.pieces_tf25 = best_metrics_tf25.pieces;
best_metrics.n_pieces_tf25 = best_metrics_tf25.n_pieces;

best_cfg = struct();
best_cfg.exp_id         = best.exp_id;
best_cfg.good_mask      = best.mask;
best_cfg.bad_elecs      = best.bad_e;
best_cfg.bad_ref        = bad_ref;
best_cfg.bad_rec        = bad_rec;
best_cfg.bad_corr       = bad_corr;
best_cfg.v_cal          = best.vc_k;
best_cfg.vh_ref         = best.vh_k;
best_cfg.J_clean        = J_hom_acq(best.mask, :);
best_cfg.weights        = best.w_ch;
best_cfg.dx             = double(best_imgr.elem_data(:));
best_cfg.abs_sigma      = double(best_imgr.abs_elem_data(:));
best_cfg.hp             = best.hp;
best_cfg.noser_exponent = best.p_exp;
best_cfg.bdry_weight    = best.bw;
best_cfg.irls           = best.irls;
best_cfg.cal_mode       = best.cal_mode;
best_cfg.freq_label     = best.freq_lbl;
best_cfg.g_global       = best.g_sc;
best_cfg.loggain_params = best.lg_params;
best_cfg.sigma_gel      = sigma_gel;

reg_w_best = ones(N_el, 1);
if best.bw > 1.0; reg_w_best(d_bdry < 0.45) = best.bw; end
best_cfg.reg_weight = reg_w_best;

save(fullfile(track_dir, 'best_track1.mat'), 'best_imgr', 'best_metrics', 'best_cfg', '-v7.3');

%% Clean up private EIDORS cache folder
if exist(cache_tmp, 'dir')
    rmdir(cache_tmp, 's');
    fprintf('Deleted temporary cache folder: %s\n', cache_tmp);
end

fprintf('\n=== Track 1 Completed in %.2f s ===\n', toc(t_all));

%% ========================================================================
%  Local Helper Functions (No Toolbox Dependencies)
% ========================================================================
function mask = build_elec_mask(src, snk, mp, mn, bad_elecs)
    if isempty(bad_elecs)
        mask = true(numel(src), 1);
    else
        mask = ~ismember(src, bad_elecs) & ~ismember(snk, bad_elecs) & ...
               ~ismember(mp, bad_elecs)  & ~ismember(mn, bad_elecs);
    end
end

function mask = build_mask_with_mad(v_raw, vh, src, snk, mp, mn, bad_elecs, mad_thr)
    mask_e = build_elec_mask(src, snk, mp, mn, bad_elecs);
    if mad_thr <= 0
        mask = mask_e;
        return;
    end
    g0 = (v_raw(mask_e)' * vh(mask_e)) / max(1e-30, vh(mask_e)' * vh(mask_e));
    if g0 == 0; g0 = 1.0; end
    v_cal0 = v_raw / g0;
    med_vh = max(1e-12, median(abs(vh(mask_e))));
    res0   = (v_cal0 - vh) / med_vh;
    r_in   = res0(mask_e);
    mad_r  = 1.4826 * median(abs(r_in - median(r_in)));
    mask   = mask_e & (abs(res0) <= mad_thr * max(1e-12, mad_r));
end

function [v_cal, g_sc] = fit_global_gain(v_raw, vh, mask)
    vh_m = vh(mask);
    vr_m = v_raw(mask);
    g_sc = (vr_m' * vh_m) / max(1e-30, vh_m' * vh_m);
    if abs(g_sc) < 1e-30; g_sc = 1.0; end
    v_cal = v_raw / g_sc;
end

function [v_cal, g_sc, params] = fit_loggain(v_raw, vh, src, snk, mp, mn, mask_fit, asym, lam_r)
    med_vh = max(1e-12, median(abs(vh(mask_fit))));
    fm = mask_fit & (abs(vh) > 0.05 * med_vh) & (sign(v_raw) == sign(vh)) & (abs(v_raw) > 1e-15);
    idx = find(fm);
    nf  = numel(idx);
    y   = log(abs(v_raw(idx)) ./ abs(vh(idx)));
    w   = (vh(idx) / med_vh).^2;
    sqw = sqrt(w);
    lam_zm = 200.0;
    if ~asym
        A = zeros(nf, 65);
        A(:, 1) = 1.0;
        for k = 1:nf
            i = idx(k);
            A(k, 1 + src(i)) = A(k, 1 + src(i)) + 1.0;
            A(k, 1 + snk(i)) = A(k, 1 + snk(i)) + 1.0;
            A(k, 1 + mp(i))  = A(k, 1 + mp(i))  + 1.0;
            A(k, 1 + mn(i))  = A(k, 1 + mn(i))  + 1.0;
        end
        Aw = A .* sqw; yw = y .* sqw;
        C  = [0, ones(1, 64)];
        th = (Aw' * Aw + diag([0, lam_r * ones(1, 64)]) + lam_zm * (C' * C)) \ (Aw' * yw);
        g  = th(2:65);
        cl = th(1) + g(src) + g(snk) + g(mp) + g(mn);
        params = struct('asym', false, 'c0', th(1), 'g', g, 'r', g);
    else
        A = zeros(nf, 129);
        A(:, 1) = 1.0;
        for k = 1:nf
            i = idx(k);
            A(k, 1 + src(i)) = A(k, 1 + src(i)) + 1.0;
            A(k, 1 + snk(i)) = A(k, 1 + snk(i)) + 1.0;
            A(k, 65 + mp(i)) = A(k, 65 + mp(i)) + 1.0;
            A(k, 65 + mn(i)) = A(k, 65 + mn(i)) + 1.0;
        end
        Aw = A .* sqw; yw = y .* sqw;
        C  = zeros(2, 129); C(1, 2:65) = 1.0; C(2, 66:129) = 1.0;
        th = (Aw' * Aw + diag([0, lam_r * ones(1, 128)]) + lam_zm * (C' * C)) \ (Aw' * yw);
        gd = th(2:65); rm = th(66:129);
        cl = th(1) + gd(src) + gd(snk) + rm(mp) + rm(mn);
        params = struct('asym', true, 'c0', th(1), 'g', gd, 'r', rm);
    end
    v_tmp = v_raw ./ exp(cl);
    g_sc  = (v_tmp(mask_fit)' * vh(mask_fit)) / max(1e-30, vh(mask_fit)' * vh(mask_fit));
    if abs(g_sc) < 1e-30; g_sc = 1.0; end
    v_cal = v_tmp / g_sc;
end

function [G_base, invR, Jk, cn] = get_cached_G(cache, J_full, mask, d_bdry, p_exp, bw, ~)
    idx_m = find(mask);
    key = sprintf('M%d_S%.0f_p%.2f_bw%.2f', numel(idx_m), sum(idx_m), p_exp, bw);
    if isKey(cache, key)
        pkg = cache(key);
        G_base = pkg.G_base; invR = pkg.invR; Jk = pkg.Jk; cn = pkg.cn;
        return;
    end
    Jk = J_full(mask, :);
    cn = sum(Jk.^2, 1)';
    cn(cn < 1e-12) = 1e-12;
    reg_w = ones(size(d_bdry));
    if bw > 1.0
        reg_w(d_bdry < 0.45) = bw;
    end
    invR = 1.0 ./ (reg_w .* (cn .^ p_exp));
    G_base = Jk * bsxfun(@times, Jk', invR);
    G_base = 0.5 * (G_base + G_base');
    cache(key) = struct('G_base', G_base, 'invR', invR, 'Jk', Jk, 'cn', cn);
end

function [dx, w] = solve_from_G(G_base, Jk, invR, vh_k, vc_k, hp, use_irls)
    dy = vc_k - vh_k;
    M  = numel(vh_k);
    w  = ones(M, 1);
    if ~use_irls
        alpha = (G_base + (hp^2) * eye(M)) \ dy;
        dx = invR .* (Jk' * alpha);
    else
        for it = 1:3
            sw = sqrt(w);
            Gw = bsxfun(@times, sw, bsxfun(@times, G_base, sw'));
            Gw = 0.5 * (Gw + Gw');
            alpha = (Gw + (hp^2) * eye(M)) \ (sw .* dy);
            dx = invR .* (Jk' * (sw .* alpha));
            res_it = Jk * dx - dy;
            s_mad = 1.4826 * median(abs(res_it - median(res_it)));
            delta = 1.5 * max(1e-12, s_mad);
            w = min(1.0, delta ./ max(1e-12, abs(res_it)));
        end
    end
end

function T_row = make_record(exp_id, stage, freq_lbl, prune_lbl, bad_e, cal_mode, ...
        hp, p_exp, bw, irls_flag, M_kept, met, g_sc, lg_params)
    p1_str = ''; p2_str = ''; p3_str = ''; p4_str = '';
    if met.n_pieces >= 1; p1_str = fmt_piece(met.pieces(1)); end
    if met.n_pieces >= 2; p2_str = fmt_piece(met.pieces(2)); end
    if met.n_pieces >= 3; p3_str = fmt_piece(met.pieces(3)); end
    if met.n_pieces >= 4; p4_str = fmt_piece(met.pieces(4)); end
    max_abs_g = 0;
    if ~isempty(lg_params); max_abs_g = max(abs([lg_params.g(:); lg_params.r(:)])); end
    
    T_row = table({exp_id}, {stage}, {freq_lbl}, {prune_lbl}, {mat2str(bad_e)}, {cal_mode}, ...
        hp, p_exp, bw, double(irls_flag), M_kept, ...
        met.corr_vh_vi, met.rel_fwd_residual, met.boundary_interior_ratio, met.cnr_interior, ...
        met.min_delta_sigma_int, met.max_delta_sigma_int, met.pos_neg_energy_ratio, ...
        met.n_pieces, g_sc, max_abs_g, {p1_str}, {p2_str}, {p3_str}, {p4_str}, ...
        'VariableNames', {'exp_id', 'stage', 'freq_or_dataset', 'prune_rule', 'bad_elecs', 'cal_mode', ...
        'hp', 'noser_exp', 'bdry_weight', 'irls', 'M_kept', ...
        'corr_vh_vi', 'rel_fwd_residual', 'BAR', 'cnr_interior', ...
        'min_delta_sigma_int', 'max_delta_sigma_int', 'pos_neg_energy_ratio', ...
        'n_pieces', 'gain_scale', 'max_abs_loggain', 'piece1', 'piece2', 'piece3', 'piece4'});
    
    fprintf('%-44s | M=%4d | corr=%+.4f res=%.4f | BAR=%.3f CNR=%.2f min=%+.3f max=%+.3f P/N=%.2f pcs=%d\n', ...
        exp_id, M_kept, met.corr_vh_vi, met.rel_fwd_residual, met.boundary_interior_ratio, ...
        met.cnr_interior, met.min_delta_sigma_int, met.max_delta_sigma_int, met.pos_neg_energy_ratio, met.n_pieces);
end

function s = fmt_piece(pc)
    s = sprintf('vol=%.2f_cent=[%+.2f,%+.2f,%.2f]_z=[%.2f,%.2f]', ...
        pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max);
end

function snap = pack_snap(exp_id, imgr, met, mask, bad_e, vc_k, vh_k, w_ch, hp, p_exp, bw, irls)
    snap = struct('exp_id', exp_id, 'imgr', imgr, 'met', met, 'mask', mask, ...
        'bad_e', bad_e, 'vc_k', vc_k, 'vh_k', vh_k, 'w_ch', w_ch, ...
        'hp', hp, 'p_exp', p_exp, 'bw', bw, 'irls', irls);
end

function print_metrics_detail(met, imgr, fmdl, d_bdry, vh_k, vc_k)
    fprintf('  corr_vh_vi=%.5f, rel_fwd_residual=%.4f\n', met.corr_vh_vi, met.rel_fwd_residual);
    fprintf('  BAR=%.4f, cnr_interior=%.3f, pos_neg_energy_ratio=%.3f\n', ...
        met.boundary_interior_ratio, met.cnr_interior, met.pos_neg_energy_ratio);
    fprintf('  min_delta_sigma_int=%+.4f, max_delta_sigma_int=%+.4f\n', ...
        met.min_delta_sigma_int, met.max_delta_sigma_int);
    fprintf('  Pieces (ThresholdFrac=0.35): n=%d\n', met.n_pieces);
    for p = 1:met.n_pieces
        pc = met.pieces(p);
        fprintf('    #%d: elems=%4d, vol=%.2f cm3, cent=[%+.2f, %+.2f, %.2f], z=[%.2f, %.2f], mean_dx=%+.4f\n', ...
            p, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
    end
    met25 = analyze_phantom_recon(fmdl, imgr, vh_k, vc_k, 'DistToBdry', d_bdry, 'ThresholdFrac', 0.25);
    fprintf('  Pieces (ThresholdFrac=0.25): n=%d\n', met25.n_pieces);
    for p = 1:met25.n_pieces
        pc = met25.pieces(p);
        fprintf('    #%d: elems=%4d, vol=%.2f cm3, cent=[%+.2f, %+.2f, %.2f], z=[%.2f, %.2f], mean_dx=%+.4f\n', ...
            p, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
    end
end
