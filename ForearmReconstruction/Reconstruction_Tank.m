% RUN_TANK_CSV_RECONSTRUCTION
% Master simulation & reconstruction script for the cylindrical water tank
% (R = 5.5 cm, H = 8.0 cm waterline, 6x16 = 96 virtual electrodes) with a plastic ball sample.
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
    eidors_path = "C:/Users/PingW/OneDrive/Documents/eidors-v3.12-ng/eidors/startup.m";
    run(eidors_path);
end
eidors_cache('off', 'calc_jacobian');

%% Specify Input Measurement CSVs & Electrode Config CSV
% Replace vh_csv / vi_csv with paths to real hardware data.csv files when reconstructing real measurements.
% Set vh_csv = '' to run single-measurement absolute reconstruction against a synthetic water reference.
cfg_csv = fullfile(curr_dir, 'configs',  'config_watertank_4pos.csv');
pat_csv = fullfile(curr_dir, 'patterns', 'pattern_watertank_4pos.csv');

%vh_csv = fullfile(curr_dir, '..', 'Measurement Data', 'balltest', '20261210_135624', 'data.csv');
%vi_csv = fullfile(curr_dir, '..', 'Measurement Data', 'balltest', '20261210_131703', 'data.csv');

vh_csv = fullfile(curr_dir, '..', 'MeasurementData', 'balltest', 'empty', '20261215_144952(ny_homo)_4pos', 'data.csv');
vi_csv = fullfile(curr_dir, '..', 'MeasurementData', 'balltest', '20261215_151250(goat)_4pos', 'data.csv');
%vi_csv = fullfile(curr_dir, '..', 'Measurement Data', 'balltest', 'offset', '20261211_155226', 'data.csv');

%vh_csv = fullfile(curr_dir, 'measurements', 'sim_refined_tank', 'data_h.csv');
%vi_csv = fullfile(curr_dir, 'measurements', 'sim_refined_tank', 'data_i.csv');

% Output & visualization settings
out_fig_dir           = fullfile(curr_dir, 'measurements', 'bregman_goat_4pos', 'figures_nonHFAvg');
iso_fraction          = 0.45;   % 3D isosurface threshold fraction of peak anomaly (e.g. 0.3-0.5)
show_reference_object = true;  % Set true to overlay the simulated reference ball in 3D plots
log_color_scale       = true;   % Set true for log/symlog colorbar using actual reconstruction [min, max]

freqs_sim = [61.04, 4974.37, 9979.25];%[30.52, 61.04, 106.81, 473.02]

% Water tank & plastic ball parameters (3D_EIT_FINAL.pdf Sec 4.1.1 & 6.1)
sigma_water = 0.400;  % S/m (Uppsala tap water ~0.4 S/m; use 0.001 S/m for 1 mS/m optimum)
sigma_ball  = 1e-12;  % S/m (insulating plastic sphere)
eps_r_water = 80.0;   % Relative permittivity of water
eps_r_ball  = 2.7;    % Relative permittivity of PLA plastic sphere
ball_opts   = struct( ...
    'sigma_bg',   sigma_water, ...
    'sigma_ball', sigma_ball, ...
    'eps_r_bg',   eps_r_water, ...
    'eps_r_ball', eps_r_ball, ...
    'x0',         0.25, ...    % cm (use 1.0 cm for experimental radial offset in Sec 6.1)
    'y0',         0.0, ...    % cm
    'z0',         5.0, ...    % cm (vertical center of 8.0 cm water column)
    'r_ball',     2);     % cm (sphere radius)

%% Check Input File Paths (large yellow warning in MATLAB Command Window if missing)
missing_paths = {};
if isempty(cfg_csv) || ~exist(cfg_csv, 'file'); missing_paths{end+1} = sprintf('Config CSV: %s', cfg_csv); end
if isempty(pat_csv) || ~exist(pat_csv, 'file'); missing_paths{end+1} = sprintf('Pattern CSV: %s', pat_csv); end
if ~isempty(vh_csv) && ~exist(vh_csv, 'file');  missing_paths{end+1} = sprintf('Homogeneous (vh) CSV: %s', vh_csv); end
if isempty(vi_csv)  || ~exist(vi_csv, 'file');  missing_paths{end+1} = sprintf('Inhomogeneous (vi) CSV: %s', vi_csv); end
if ~isempty(missing_paths)
    warning('Reconstruction_Tank:MissingInputFile', ...
        '\n################################################################################\n### WARNING: MISSING INPUT FILE(S) — CHECK PATHS BELOW! ###\n%s\n################################################################################\n', ...
        strjoin(cellfun(@(s) ['###   - ', s], missing_paths, 'UniformOutput', false), newline));
end

%% Optional: Generate Demo Simulation CSVs if not already present
need_vi = ~isempty(vi_csv) && ~exist(vi_csv, 'file');
need_vh = ~isempty(vh_csv) && ~exist(vh_csv, 'file');

if need_vi || need_vh
    fprintf('Generating 4-frequency complex simulated water-tank measurement CSV(s) in hardware format...\n');
    fmdl_sim = build_placement_mesh(cfg_csv, struct('geometry', 'tank', 'maxh', 0.45, 'force_rebuild', false));
    T_cfg = readtable(cfg_csv);
    fmdl_sim.stimulation = load_eidors_pattern_from_csv(pat_csv, height(T_cfg));
    n_meas = height(readtable(pat_csv));
    vh_mat = complex(zeros(n_meas, numel(freqs_sim)));
    vi_mat = complex(zeros(n_meas, numel(freqs_sim)));

    for k = 1:numel(freqs_sim)
        b_opts_k = ball_opts;
        b_opts_k.freq_hz = freqs_sim(k);
        [imgH_k, imgI_k, ~] = tank_simulate_ball(fmdl_sim, b_opts_k);
        if need_vh
            vh_k = fwd_solve(imgH_k);
            vh_mat(:, k) = vh_k.meas;
        end
        if need_vi
            vi_k = fwd_solve(imgI_k);
            vi_mat(:, k) = vi_k.meas;
        end
    end

    if need_vh
        vh_dir = fileparts(vh_csv);
        if ~isempty(vh_dir) && ~exist(vh_dir, 'dir'); mkdir(vh_dir); end
        write_measurement_csv(vh_csv, pat_csv, vh_mat, freqs_sim);
    end
    if need_vi
        vi_dir = fileparts(vi_csv);
        if ~isempty(vi_dir) && ~exist(vi_dir, 'dir'); mkdir(vi_dir); end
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
    'ControlCSV', pat_csv, ...
    'BackgroundSigma', sigma_water, ...
    'BackgroundEpsR', eps_r_water, ...
    'Hyperparameter', 0.13, ...
    'Prior', 'noser', ...
    'MultiFreqHFAvg', false, ...
    'AutoPruneElectrodes', false, ...
    'GainCalibration', 'global', ...
    'ReconMethod', 'causal_bregman', ...
    'ShellThicknessCm', 0.45, ...
    'ShellRegWeight', 2.5, ...
    'PositivityWeight', 8.0, ...
    'CausalMinSigmaRatio', 0.02, ...
    'BregmanIterations', 2, ...
    'AbsoluteIterations', 1, ...
    'ReconstructPermittivity', true);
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
if isfield(imgr, 'abs_elem_data') && ~isempty(imgr.abs_elem_data)
    fprintf('Conductivity: sigma=[%.4f, %.4f] S/m (bkg=%.3f S/m, min>0 causal=%d)\n', ...
        min(imgr.abs_elem_data), max(imgr.abs_elem_data), sigma_water, all(imgr.abs_elem_data > 0));
end
if isfield(stats, 'nl_corr') && isfield(stats, 'nl_rel_res')
    fprintf('Nonlinear GN: nl_corr=%.4f | nl_rel_res=%.4f\n', stats.nl_corr, stats.nl_rel_res);
end
if isfield(stats, 'phase_skew_deg_before') && isfield(stats, 'phase_skew_deg_after')
    fprintf('Permittivity: freq=%.1f Hz | ref_phase_skew: %.3f deg -> %.3f deg | d_eps_r=[%.2f, %.2f]\n', ...
        stats.eps_freq_hz, stats.phase_skew_deg_before, stats.phase_skew_deg_after, ...
        min(imgr.delta_eps_r), max(imgr.delta_eps_r));
elseif isfield(stats, 'rec_im_before') && isfield(stats, 'rec_im_after')
    if isfield(stats, 'eps_freq_hz')
        fprintf('Permittivity: freq=%.1f Hz | phase_deskew: %.4f -> %.4f | d_eps_r=[%.2f, %.2f]\n', ...
            stats.eps_freq_hz, stats.rec_im_before, stats.rec_im_after, ...
            min(imgr.delta_eps_r), max(imgr.delta_eps_r));
    else
        fprintf('Permittivity: phase_deskew: %.4f -> %.4f\n', ...
            stats.rec_im_before, stats.rec_im_after);
    end
end

if isfield(imgr, 'per_freq') && ~isempty(imgr.per_freq)
    fprintf('Per-Frequency Conductivity (%d freqs):\n', numel(imgr.per_freq));
    for fk = 1:numel(imgr.per_freq)
        pf = imgr.per_freq(fk);
        fprintf('  [f%d = %7.1f Hz] d_sigma=[%+.4f, %+.4f] S/m | sigma=[%.4f, %.4f] S/m\n', ...
            fk, pf.freq_hz, min(pf.elem_data), max(pf.elem_data), ...
            min(pf.abs_elem_data), max(pf.abs_elem_data));
    end
end

%% Render Session Figures & Evaluate Tank Metrics
if show_reference_object
    [~, imgI_gt, ~] = tank_simulate_ball(fmdl, ball_opts);
else
    imgI_gt = [];
end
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
    'BkgEpsR', eps_r_water, ...
    'ShowReference', show_reference_object, ...
    'IsoFraction', iso_fraction, ...
    'LogColorScale', log_color_scale, ...
    'TagTitle', 'Water Tank 3D Reconstruction (Conductivity & Permittivity)');

%%%
eidors_cache('clear_all');
