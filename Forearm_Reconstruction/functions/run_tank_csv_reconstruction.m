% RUN_TANK_CSV_RECONSTRUCTION
% Unified simulation & reconstruction script for the cylindrical water tank
% (R = 5.5 cm, H = 7.0 cm, 4x16 virtual electrodes) with a plastic ball sample.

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

%% 1. Specify Water Tank Config, Pattern, and Measurement CSVs
cfg_csv = fullfile(curr_dir, 'configs',  'config_watertank_4x16.csv');
pat_csv = fullfile(curr_dir, 'patterns', 'pattern_watertank_4by2_default.csv');

% For Difference EIT, provide both vh_csv (homogeneous water) and vi_csv (water + ball).
% For Single-Measurement Absolute EIT, set vh_csv = ''.
vh_csv = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'data_h.csv');
vi_csv = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'data_i.csv');

freqs_sim  = [473.02, 1022.34, 4974.37, 9979.25];
sigma_water = 0.450;  % S/m (Uppsala tap water, 3D_EIT_FINAL.pdf)
sigma_ball  = 1e-12;  % S/m (plastic ball insulator)
ball_opts   = struct('sigma_bg', sigma_water, 'sigma_ball', sigma_ball, ...
                     'x0', 0.0, 'y0', 0.0, 'z0', 3.5, 'r_ball', 2.163);

%% 2. Generate Simulated Measurement CSVs if Not Present
need_vi = ~isempty(vi_csv) && ~exist(vi_csv, 'file');
need_vh = ~isempty(vh_csv) && ~exist(vh_csv, 'file');

if need_vi || need_vh
    fprintf('Generating simulated water-tank measurement CSV(s)...\n');
    fmdl_sim = build_placement_mesh(cfg_csv, struct('geometry', 'tank', 'maxh', 0.45, 'force_rebuild', false));
    T_cfg = readtable(cfg_csv);
    fmdl_sim.stimulation = load_eidors_pattern_from_csv(pat_csv, height(T_cfg));
    [imgH, imgI, ~] = tank_simulate_ball(fmdl_sim, ball_opts);

    n_meas = height(readtable(pat_csv));
    vh_mat = complex(zeros(n_meas, numel(freqs_sim)));
    vi_mat = complex(zeros(n_meas, numel(freqs_sim)));

    if need_vh
        vh_k = fwd_solve(imgH);
        vh_mat = repmat(complex(vh_k.meas), 1, numel(freqs_sim));
        write_measurement_csv(vh_csv, pat_csv, vh_mat, freqs_sim);
    end
    if need_vi
        vi_k = fwd_solve(imgI);
        vi_mat = repmat(complex(vi_k.meas), 1, numel(freqs_sim));
        write_measurement_csv(vi_csv, pat_csv, vi_mat, freqs_sim);
    end
end

%% 3. Reconstruct from CSV(s)
fprintf('\nReconstructing water tank from CSV:\n  Config:  %s\n  Pattern: %s\n  vh_csv:  %s\n  vi_csv:  %s\n', ...
    cfg_csv, pat_csv, vh_csv, vi_csv);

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

%% 4. Diagnostics & 3D Ball Visualization
out_fig_dir = fullfile(curr_dir, 'measurements', 'sim_tank_ball', 'figures');
[~, imgI_gt, ~] = tank_simulate_ball(fmdl, ball_opts);
if isfield(stats, 'gain_calibrated'); gain_cal = stats.gain_calibrated; else; gain_cal = 1.0; end

metrics = analyze_phantom_recon(fmdl, imgr, vh_data.meas, vi_data.meas, 'Gain', gain_cal);
fprintf(['Tank Metrics: corr=%.4f | rel_res=%.4f | BAR=%.2f | CNR_int=%.2f | ' ...
    'min_dx=%.4f | max_dx=%.4f | n_pieces=%d\n'], ...
    metrics.corr_vh_vi, metrics.rel_fwd_residual, metrics.boundary_interior_ratio, ...
    metrics.cnr_interior, metrics.min_delta_sigma_int, metrics.max_delta_sigma_int, metrics.n_pieces);

visualize_3d_ball(fmdl, imgI_gt, imgr, 'BkgSigma', sigma_water, 'IsoFraction', 0.30, ...
    'SavePath', fullfile(out_fig_dir, 'tank_ball_3d.png'));

eidors_cache('clear_all');
