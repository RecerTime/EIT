% RUN_CSV_RECONSTRUCTION
% Unified reconstruction script for both real hardware measurement CSVs
% (recorded by HostPC/control.py) and simulated measurement CSVs (written by
% write_measurement_csv.m).
%
% Both files follow the exact same CSV format:
%   Row 1: filepath to the control pattern CSV
%   Rows 2..N+1: rms, freq, amp_m, phase_diff

clear; clc; close all;
maxNumCompThreads(8);

curr_dir = fileparts(mfilename('fullpath'));
if isempty(curr_dir); curr_dir = pwd; end
addpath(fullfile(curr_dir, 'functions'));

if ~exist('eidors_obj', 'file')
    eidors_path = "C:/Users/PingW/OneDrive/Documents/eidors-v3.12-ng/eidors/startup.m";
    run(eidors_path);
end
eidors_cache('off', 'calc_jacobian');

%% Specify Input Measurement CSVs & Electrode Config CSV
% Replace vh_csv / vi_csv with paths to real hardware data.csv files when reconstructing real measurements.
cfg_csv = fullfile(curr_dir, 'configs', 'config_hcp_rhombic_lattice_shifted_renumbered.csv');
pat_csv = fullfile(curr_dir, 'patterns', 'pattern_c9_comb_diag_diam_renumbered.csv');

vh_csv = fullfile(curr_dir, '..', 'MeasurementData', 'Gloop_(in)homo', 'h', '20261221_162658', 'data.csv');
vi_csv = fullfile(curr_dir, '..', 'MeasurementData', 'Gloop_(in)homo', 'i', '20261222_111528', 'data.csv');

% Output & visualization settings
out_fig_dir           = fullfile(curr_dir, 'measurements', 'homogloop_vs_inhomogloop', 'figures');
iso_fraction          = 0.3;   % 3D isosurface threshold fraction of peak anomaly (e.g. 0.25-0.5)
show_reference_object = true;  % Set true to overlay the simulated reference bones in 3D plots
log_color_scale       = true;  % Set true for log/symlog colorbar using actual reconstruction [min, max]

freqs_sim = [473.02, 1022.34, 4974.37, 9979.25];%[73, 207, 5013, 10355];

% Demo HCP simulation CSV option:
% cfg_csv = fullfile(curr_dir, 'configs', 'config_hcp_rhombic_lattice.csv');
% pat_csv = fullfile(curr_dir, 'patterns', 'pattern_c9_comb_diag_diam.csv');
% vh_csv  = fullfile(curr_dir, 'sim_csv', 'demo_hcp_vh.csv');
% vi_csv  = fullfile(curr_dir, 'sim_csv', 'demo_hcp_vi.csv');
%% Check Input File Paths (large yellow warning in MATLAB Command Window if missing)
missing_paths = {};
if isempty(cfg_csv) || ~exist(cfg_csv, 'file'); missing_paths{end+1} = sprintf('Config CSV: %s', cfg_csv); end
if isempty(pat_csv) || ~exist(pat_csv, 'file'); missing_paths{end+1} = sprintf('Pattern CSV: %s', pat_csv); end
if ~isempty(vh_csv) && ~exist(vh_csv, 'file');  missing_paths{end+1} = sprintf('Homogeneous (vh) CSV: %s', vh_csv); end
if isempty(vi_csv)  || ~exist(vi_csv, 'file');  missing_paths{end+1} = sprintf('Inhomogeneous (vi) CSV: %s', vi_csv); end
if ~isempty(missing_paths)
    warning('Reconstruction:MissingInputFile', ...
        '\n################################################################################\n### WARNING: MISSING INPUT FILE(S) — CHECK PATHS BELOW! ###\n%s\n################################################################################\n', ...
        strjoin(cellfun(@(s) ['###   - ', s], missing_paths, 'UniformOutput', false), newline));
end

%% Optional: Generate Demo Simulation CSVs if not already present
need_vi = ~isempty(vi_csv) && ~exist(vi_csv, 'file');
need_vh = ~isempty(vh_csv) && ~exist(vh_csv, 'file');

if need_vi || need_vh
    fprintf('Generating 4-frequency simulated measurement CSV(s) in hardware format...\n');
    fmdl_sim = build_placement_mesh(cfg_csv, struct('maxh', 0.85, 'force_rebuild', false));
    T_cfg = readtable(cfg_csv);
    fmdl_sim.stimulation = load_eidors_pattern_from_csv(pat_csv, height(T_cfg));
    [imgH, imgI, masks] = forearm_simulate_bones(fmdl_sim);
    % Complex Cole-Cole admittivity gamma(f) = sigma(f) + 1j*omega*eps(f)
    p_bg   = forearm_tissue_dispersion(freqs_sim, 'muscle', struct('sigma_dc', 0.140));
    p_bone = forearm_tissue_dispersion(freqs_sim, 'bone',   struct('sigma_dc', 0.010));
    n_meas = size(readtable(pat_csv), 1);
    vi_mat = complex(zeros(n_meas, numel(freqs_sim)));
    vh_mat = complex(zeros(n_meas, numel(freqs_sim)));
    for k = 1:numel(freqs_sim)
        if need_vh
            imgH_k = mk_image(fmdl_sim, p_bg.gamma(k));
            vh_k = fwd_solve(imgH_k);
            vh_mat(:, k) = vh_k.meas;
        end
        if need_vi
            imgI_k = mk_image(fmdl_sim, p_bg.gamma(k));
            imgI_k.elem_data(masks.bone) = p_bone.gamma(k);
            vi_k = fwd_solve(imgI_k);
            vi_mat(:, k) = vi_k.meas;
        end
    end
    if need_vh; write_measurement_csv(vh_csv, pat_csv, vh_mat, freqs_sim); end
    if need_vi; write_measurement_csv(vi_csv, pat_csv, vi_mat, freqs_sim); end
end

%% Reconstruct Directly from the CSV Pair
fprintf('\nReconstructing from CSV files:\n  Config:        %s\n  Pattern:       %s\n  Reference:     %s\n  Inhomogeneous: %s\n', ...
    cfg_csv, pat_csv, vh_csv, vi_csv);
[imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv( ...
    vh_csv, vi_csv, ...
    'ConfigCSV', cfg_csv, ...
    'BackgroundSigma', 0.140, ...
    'MultiFreqHFAvg', true, ...
    'AutoPruneElectrodes', true, ... %false, ...
    'RefMaxThresholdV', 2.0, ...
    'GainCalibration', 'loggain64', ... %'global', ...
    'ReconMethod', 'robust_tv_gn', ...
    'ShellThicknessCm', 0.35, ...
    'ShellRegWeight', 0.35, ... %1.25, ... 
    'TVWeight', 0.12,  ...
    'PositivityWeight', 12.0, ...
    'AbsoluteIterations', 3, ...
    'ReconstructPermittivity', true);

%% Console Diagnostics
if isfield(stats, 'bad_electrodes') && ~isempty(stats.bad_electrodes)
    bad_elec_str = mat2str(stats.bad_electrodes);
    n_bad = numel(stats.bad_electrodes);
else
    bad_elec_str = '[]';
    n_bad = 0;
end
if isfield(stats, 'n_channels_used') && isfield(stats, 'n_channels_total')
    n_used = stats.n_channels_used;
    n_tot  = stats.n_channels_total;
else
    n_used = numel(vi_data.meas);
    n_tot  = numel(vi_data.meas);
end

fprintf('\n=== Reconstruction Diagnostics ===\n');
fprintf('Solve time:   %.3f s (mode: %s)\n', stats.t_total, stats.mode);
if isfield(stats, 'n_pattern_rows') && isfield(stats, 'n_skipped_rows') && stats.n_skipped_rows > 0
    fprintf('Channels:     %d / %d non-blank used (%d / %d pattern rows blank/NaN) | bad_electrodes (%d): %s\n', ...
        n_used, n_tot, stats.n_skipped_rows, stats.n_pattern_rows, n_bad, bad_elec_str);
else
    fprintf('Channels:     %d / %d used | bad_electrodes (%d): %s\n', n_used, n_tot, n_bad, bad_elec_str);
end
if isfield(stats, 'hw_excluded_electrodes') && isfield(stats, 'open_electrodes') && ...
        isfield(stats, 'shorted_electrodes') && isfield(stats, 'corr_pruned_electrodes')
    if isempty(stats.hw_excluded_electrodes); s_hw = '[]'; else; s_hw = mat2str(stats.hw_excluded_electrodes); end
    if isempty(stats.open_electrodes); s_open = '[]'; else; s_open = mat2str(stats.open_electrodes); end
    if isempty(stats.shorted_electrodes); s_short = '[]'; else; s_short = mat2str(stats.shorted_electrodes); end
    if isempty(stats.corr_pruned_electrodes); s_corr = '[]'; else; s_corr = mat2str(stats.corr_pruned_electrodes); end
    fprintf('Prune stages: hw_skipped (%d)=%s | open (%d)=%s | shorted (%d)=%s | low_corr (%d)=%s\n', ...
        numel(stats.hw_excluded_electrodes), s_hw, ...
        numel(stats.open_electrodes), s_open, ...
        numel(stats.shorted_electrodes), s_short, ...
        numel(stats.corr_pruned_electrodes), s_corr);
end
if isfield(stats, 'nl_corr') && isfield(stats, 'nl_rel_res')
    fprintf('Nonlinear GN: nl_corr=%.4f | nl_rel_res=%.4f\n', stats.nl_corr, stats.nl_rel_res);
end
if isfield(stats, 'rec_im_before') && isfield(stats, 'rec_im_after')
    if isfield(stats, 'eps_freq_hz')
        fprintf('Permittivity: freq=%.1f Hz | reciprocity_im: %.4f -> %.4f\n', ...
            stats.eps_freq_hz, stats.rec_im_before, stats.rec_im_after);
    else
        fprintf('Permittivity: reciprocity_im: %.4f -> %.4f\n', ...
            stats.rec_im_before, stats.rec_im_after);
    end
end

%% Render Session Figures & Evaluate Phantom Metrics
if show_reference_object
    [~, imgI_gt, ~] = forearm_simulate_bones(fmdl);
else
    imgI_gt = [];
end
if isfield(stats, 'gain_calibrated'); gain_cal = stats.gain_calibrated; else; gain_cal = 1.0; end
metrics = analyze_phantom_recon(fmdl, imgr, vh_data.meas, vi_data.meas, 'Gain', gain_cal);
fprintf(['Phantom Metrics: corr=%.4f | rel_res=%.4f | BAR=%.2f | CNR_int=%.2f | ' ...
    'pos/neg=%.2f | min_dx=%.4f | max_dx=%.4f | n_pieces=%d\n'], ...
    metrics.corr_vh_vi, metrics.rel_fwd_residual, metrics.boundary_interior_ratio, metrics.cnr_interior, ...
    metrics.pos_neg_energy_ratio, metrics.min_delta_sigma_int, metrics.max_delta_sigma_int, metrics.n_pieces);

if metrics.n_pieces > 0
    fprintf('Connected Low-Conductivity Pieces (%d):\n', metrics.n_pieces);
    for k = 1:metrics.n_pieces
        pc = metrics.pieces(k);
        fprintf('  Piece %d: elems=%d | vol=%.3f cm^3 | centroid=[%.2f, %.2f, %.2f] cm | z=[%.2f, %.2f] cm | mean_dx=%.4f S/m\n', ...
            k, pc.elems, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), ...
            pc.z_min, pc.z_max, pc.mean_dx);
    end
else
    fprintf('Connected Low-Conductivity Pieces: none detected.\n');
end

render_measurement_recon_figures(fmdl, imgI_gt, imgr, vh_data.meas, vi_data.meas / gain_cal, ...
    out_fig_dir, 'recon_', ...
    'BkgSigma', 0.140, ...
    'ShowReference', show_reference_object, ...
    'IsoFraction', iso_fraction, ...
    'LogColorScale', log_color_scale, ...
    'TagTitle', 'Optimized Combined Reconstruction (5+10 kHz, lg64, Shell-TV GN3 + De-skewed Permittivity)');

%%%
eidors_cache('clear_all');