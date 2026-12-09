% RUN_TANK_CSV_RECONSTRUCTION
% Master simulation & reconstruction script for the cylindrical water tank
% (R = 5.5 cm, H = 7.0 cm, 4x16 virtual electrodes) with a plastic ball sample.
%
% Unified pipeline for both real hardware measurement CSVs (recorded by
% hostpc/control.py with use_stepper = True) and simulated measurement CSVs
% (written by write_measurement_csv.m).
%
% Both files follow the exact same CSV format:
%   Row 1: filepath to the control pattern CSV
%   Rows 2..N+1: freq0, rms0, ref0, phase0, ...

clear; clc; close all;
maxNumCompThreads(8);

curr_dir = fileparts(mfilename('fullpath'));
if isempty(curr_dir); curr_dir = pwd; end
addpath(fullfile(curr_dir, 'functions'));

if ~exist('eidors_obj', 'file')
    eidors_path = fullfile(curr_dir, '..', 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m');
    run(eidors_path);
end
eidors_cache('off', 'calc_jacobian');

%% Specify Input Measurement CSVs & Electrode Config CSV
% Replace vh_csv / vi_csv with paths to real hardware data.csv files when reconstructing real measurements.
% Set vh_csv = '' to run single-measurement absolute reconstruction against a synthetic water reference.
cfg_csv = fullfile(curr_dir, 'configs',  'config_watertank_4x16.csv');
pat_csv = fullfile(curr_dir, 'patterns', 'pattern_watertank_4by2_default.csv');

vh_csv = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'data_h.csv');
vi_csv = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'data_i.csv');

freqs_sim = [473.02, 1022.34, 4974.37, 9979.25];

% Water tank & plastic ball parameters (3D_EIT_FINAL.pdf Sec 4.1.1 & 6.1)
sigma_water = 0.450;  % S/m (Uppsala tap water; use 0.001 S/m for 1 mS/m optimum)
sigma_ball  = 1e-12;  % S/m (insulating plastic sphere)
ball_opts   = struct( ...
    'sigma_bg',   sigma_water, ...
    'sigma_ball', sigma_ball, ...
    'x0',         0.0, ...    % cm (use 1.0 cm for experimental radial offset in Sec 6.1)
    'y0',         0.0, ...    % cm
    'z0',         3.5, ...    % cm (vertical center of 7.0 cm tank)
    'r_ball',     2.163);     % cm (sphere radius)

%% Optional: Generate Demo Simulation CSVs if not already present
need_vi = ~isempty(vi_csv) && ~exist(vi_csv, 'file');
need_vh = ~isempty(vh_csv) && ~exist(vh_csv, 'file');

if need_vi || need_vh
    fprintf('Generating 4-frequency simulated water-tank measurement CSV(s) in hardware format...\n');
    fmdl_sim = build_placement_mesh(cfg_csv, struct('geometry', 'tank', 'maxh', 0.45, 'force_rebuild', false));
    T_cfg = readtable(cfg_csv);
    fmdl_sim.stimulation = load_eidors_pattern_from_csv(pat_csv, height(T_cfg));
    [imgH, imgI, ~] = tank_simulate_ball(fmdl_sim, ball_opts);

    if need_vh
        vh_dir = fileparts(vh_csv);
        if ~isempty(vh_dir) && ~exist(vh_dir, 'dir'); mkdir(vh_dir); end
        vh_k = fwd_solve(imgH);
        vh_mat = repmat(complex(vh_k.meas), 1, numel(freqs_sim));
        write_measurement_csv(vh_csv, pat_csv, vh_mat, freqs_sim);
    end
    if need_vi
        vi_dir = fileparts(vi_csv);
        if ~isempty(vi_dir) && ~exist(vi_dir, 'dir'); mkdir(vi_dir); end
        vi_k = fwd_solve(imgI);
        vi_mat = repmat(complex(vi_k.meas), 1, numel(freqs_sim));
        write_measurement_csv(vi_csv, pat_csv, vi_mat, freqs_sim);
    end
end

%% Reconstruct Directly from the CSV Pair
fprintf('\nReconstructing from CSV files:\n  Config:        %s\n  Pattern:       %s\n  Reference:     %s\n  Inhomogeneous: %s\n', ...
    cfg_csv, pat_csv, vh_csv, vi_csv);

t_recon_start = tic;
[imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv( ...
    vh_csv, vi_csv, ...
    'ConfigCSV', cfg_csv, ...
    'BackgroundSigma', sigma_water, ...
    'Hyperparameter', 0.17, ...
    'Prior', 'noser', ...
    'MultiFreqHFAvg', false, ...
    'AutoPruneElectrodes', false, ...
    'GainCalibration', 'global', ...
    'ReconMethod', 'robust_tv_gn', ...
    'ShellThicknessCm', 0.35, ...
    'ShellRegWeight', 0.35, ...
    'TVWeight', 0.12, ...
    'PositivityWeight', 12.0, ...
    'AbsoluteIterations', 3, ...
    'ReconstructPermittivity', false);
elapsed_recon = toc(t_recon_start);

%% Console Diagnostics
if isfield(stats, 'bad_electrodes') && ~isempty(stats.bad_electrodes)
    bad_elec_str = mat2str(stats.bad_electrodes);
else
    bad_elec_str = '[]';
end
if isfield(stats, 'n_channels_used') && isfield(stats, 'n_channels_total')
    n_used = stats.n_channels_used;
    n_tot  = stats.n_channels_total;
else
    n_used = numel(vi_data.meas);
    n_tot  = numel(vi_data.meas);
end
if isfield(stats, 't_total')
    t_solve = stats.t_total;
else
    t_solve = elapsed_recon;
end

fprintf('\n=== Reconstruction Diagnostics ===\n');
fprintf('Solve time:   %.3f s (mode: %s)\n', t_solve, stats.mode);
fprintf('Channels:     %d / %d used | bad_electrodes: %s\n', n_used, n_tot, bad_elec_str);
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

%% Render Session Figures & Evaluate Tank Metrics
out_fig_dir = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'figures');
[~, imgI_gt, ~] = tank_simulate_ball(fmdl, ball_opts);
if isfield(stats, 'gain_calibrated'); gain_cal = stats.gain_calibrated; else; gain_cal = 1.0; end

metrics = analyze_phantom_recon(fmdl, imgr, vh_data.meas, vi_data.meas, 'Gain', gain_cal);
fprintf(['Tank Ball Metrics: corr=%.4f | rel_res=%.4f | BAR=%.2f | CNR_int=%.2f | ' ...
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
    'BkgSigma', sigma_water, ...
    'TagTitle', 'Water Tank 4x16 Ball Reconstruction (4-by-2 Default Pattern)');

%%%
eidors_cache('clear_all');
