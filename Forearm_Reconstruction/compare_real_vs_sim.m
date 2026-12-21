% COMPARE_REAL_VS_SIM
% Objective similarity evaluation between a real EIT measurement and a simulated twin.
%
% Workflow:
%   1. Reads the real measurement CSV(s) (vh_real_csv, vi_real_csv) and extracts
%      its exact excitation frequencies.
%   2. Generates (or loads) matching simulated measurement CSV(s) on the same
%      electrode configuration & stimulation pattern ('ball', 'screwdriver',
%      'forearm_bones', or 'csv').
%   3. Reconstructs BOTH the real and simulated CSVs through the identical
%      inverse solver settings ("twin-reconstruction" benchmark).
%   4. Computes the 3-part objective similarity scorecard + per-frequency breakdown
%      and renders side-by-side 3D & 2D slice comparison figures.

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

%% 1. Configure Mesh, Pattern, and Real Measurement CSVs
cfg_csv = fullfile(curr_dir, 'configs',  'config_watertank_4x16.csv');
pat_csv = fullfile(curr_dir, 'patterns', 'pattern_watertank_4by2_default.csv');

% Active real hardware measurement CSVs (set vh_real_csv = '' for single-measurement absolute mode):
vh_real_csv = fullfile(curr_dir, '..', 'Measurement Data', 'balltest', 'Empty', '20261215_144952(ny_homo)', 'data.csv');
vi_real_csv = fullfile(curr_dir, '..', 'Measurement Data', 'balltest', '20261215_151250(goat)', 'data.csv');

% Alternative presets:
% vh_real_csv = fullfile(curr_dir, '..', 'Measurement Data', 'screwdriver', 'screwhomo', 'data.csv');
% vi_real_csv = fullfile(curr_dir, '..', 'Measurement Data', 'screwdriver', 'screwnohomo', 'data.csv');

%% 2. Configure Simulated Target ('ball', 'screwdriver', 'forearm_bones', or 'csv')
sim_mode       = 'ball'; % Options: 'ball' | 'screwdriver' | 'forearm_bones' | 'csv'
force_resim    = true;          % Set true to regenerate simulated CSVs whenever target params change
sigma_bkg      = 0.450;         % S/m (0.450 for Uppsala tap water, 0.140 for forearm)
eps_r_bkg      = 80.0;

% Ball target parameters (used when sim_mode == 'ball')
ball_opts = struct( ...
    'sigma_bg',   sigma_bkg, ...
    'sigma_ball', 1e-12, ...
    'eps_r_bg',   eps_r_bkg, ...
    'eps_r_ball', 2.7, ...
    'x0',         0.0, ...
    'y0',         0.0, ...
    'z0',         4.0, ...
    'r_ball',     2.0);

% Screwdriver target parameters (used when sim_mode == 'screwdriver'):
% Plastic insulating handle (z_split..z_top) + polarizable metal shaft (z_bot..z_split)
screw_opts = struct( ...
    'x0',             0.0, ...   % cm (handle/shaft x center; adjust to match placement)
    'y0',            -1.2, ...   % cm (handle/shaft y center)
    'z_bot',          0.2, ...   % cm (tip near bottom of tank)
    'z_split',        3.2, ...   % cm (junction between metal shaft and plastic handle)
    'z_top',          6.4, ...   % cm (top of submerged plastic handle)
    'r_handle',       1.45, ...  % cm (plastic handle radius)
    'r_shaft',        0.35, ...  % cm (metal shaft radius)
    'sigma_handle',   1e-12, ... % S/m (insulating plastic)
    'eps_r_handle',   2.8, ...
    'sigma_metal_hi', 5.0, ...   % S/m (effective metal conduction above double-layer crossover)
    'f_crossover_hz', 2500.0);   % Hz (electrochemical double-layer crossover frequency)

% Output folder for simulated CSVs, comparison figures, and JSON scorecard
out_dir    = fullfile(curr_dir, 'measurements', 'comparison_test3');
vh_sim_csv = fullfile(out_dir, 'sim_vh.csv');
vi_sim_csv = fullfile(out_dir, 'sim_vi.csv');
fig_dir    = fullfile(out_dir, 'figures');

%% 3. Shared Reconstruction Parameters (Identical for Real & Simulated Twins)
recon_args = { ...
    'ConfigCSV',               cfg_csv, ...
    'ControlCSV',              pat_csv, ...
    'BackgroundSigma',         sigma_bkg, ...
    'BackgroundEpsR',          eps_r_bkg, ...
    'Hyperparameter',          0.17, ...
    'Prior',                   'noser', ...
    'MultiFreqHFAvg',          false, ...
    'AutoPruneElectrodes',     false, ...
    'BadElectrodes',           [], ...
    'GainCalibration',         'global', ...
    'ReconMethod',             'robust_tv_gn', ...
    'ShellThicknessCm',        0.35, ...
    'ShellRegWeight',          0.35, ...
    'TVWeight',                0.12, ...
    'PositivityWeight',        12.0, ...
    'AbsoluteIterations',      3, ...
    'ReconstructPermittivity', true};

%% 4. Generate Matching Multi-Frequency Simulated CSVs (if needed)
T_cfg = readtable(cfg_csv);
vi_header_probe = read_measurement_csv(vi_real_csv, 'ControlCSV', pat_csv, 'NElecs', height(T_cfg));
freqs_eval = double(vi_header_probe.freqs(:)');

is_single_meas = isempty(vh_real_csv) || strlength(string(vh_real_csv)) == 0;
need_sim = ~strcmpi(sim_mode, 'csv') && (force_resim || ~exist(vi_sim_csv, 'file') || ...
    (~is_single_meas && ~exist(vh_sim_csv, 'file')));

fmdl = build_placement_mesh(cfg_csv, struct('force_rebuild', false));
imgI_gt = [];

if need_sim
    fprintf('Simulating "%s" twin across %d frequencies: %s Hz...\n', ...
        sim_mode, numel(freqs_eval), mat2str(round(freqs_eval, 1)));
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end

    fmdl_sim = fmdl;
    fmdl_sim.stimulation = load_eidors_pattern_from_csv(pat_csv, numel(fmdl_sim.electrode));
    n_meas = height(readtable(pat_csv));
    vh_mat = complex(zeros(n_meas, numel(freqs_eval)));
    vi_mat = complex(zeros(n_meas, numel(freqs_eval)));

    for k = 1:numel(freqs_eval)
        fk_hz = freqs_eval(k);
        [imgH_k, imgI_k] = build_simulated_phantom(fmdl_sim, sim_mode, fk_hz, sigma_bkg, eps_r_bkg, ball_opts, screw_opts);
        if k == 1
            imgI_gt = imgI_k;
            imgI_gt.elem_data = real(imgI_k.elem_data);
        end
        if ~is_single_meas
            vh_mat(:, k) = fwd_solve(imgH_k).meas;
        end
        vi_mat(:, k) = fwd_solve(imgI_k).meas;
    end

    if ~is_single_meas
        write_measurement_csv(vh_sim_csv, pat_csv, vh_mat, freqs_eval);
    else
        vh_sim_csv = '';
    end
    write_measurement_csv(vi_sim_csv, pat_csv, vi_mat, freqs_eval);
elseif ~strcmpi(sim_mode, 'csv')
    [~, imgI_gt] = build_simulated_phantom(fmdl, sim_mode, [], sigma_bkg, eps_r_bkg, ball_opts, screw_opts);
end

%% 5. Reconstruct Real & Simulated Twins with Identical Settings
fprintf('\n[1/2] Reconstructing REAL measurement...\n');
[imgr_real, fmdl, vh_real_d, vi_real_d, stats_real] = reconstruct_from_measurement_csv( ...
    vh_real_csv, vi_real_csv, recon_args{:});

fprintf('[2/2] Reconstructing SIMULATED twin...\n');
vh_sim_in = vh_sim_csv;
if is_single_meas; vh_sim_in = ''; end
[imgr_sim, ~, vh_sim_d, vi_sim_d, stats_sim] = reconstruct_from_measurement_csv( ...
    vh_sim_in, vi_sim_csv, recon_args{:});

gain_r = 1.0; if isfield(stats_real, 'gain_calibrated'); gain_r = stats_real.gain_calibrated; end
gain_s = 1.0; if isfield(stats_sim,  'gain_calibrated'); gain_s = stats_sim.gain_calibrated;  end
mask_r = [];  if isfield(stats_real, 'channel_mask');    mask_r = stats_real.channel_mask;    end
mask_s = [];  if isfield(stats_sim,  'channel_mask');    mask_s = stats_sim.channel_mask;     end

%% 6. Compute Objective Similarity Scorecard & Render Comparison Figures
[report, ~] = evaluate_real_vs_sim_similarity( ...
    fmdl, imgr_real, vh_real_d.meas, vi_real_d.meas / gain_r, ...
          imgr_sim,  vh_sim_d.meas,  vi_sim_d.meas  / gain_s, ...
    'ImgGroundTruth',  imgI_gt, ...
    'BkgSigma',        sigma_bkg, ...
    'ChannelMaskReal', mask_r, ...
    'ChannelMaskSim',  mask_s, ...
    'SaveDir',         fig_dir, ...
    'Prefix',          'compare_', ...
    'TagTitle',        sprintf('Real vs. Simulated (%s) 3D EIT Comparison', upper(sim_mode)), ...
    'Visible',         'off');

%% 7. Print Console Scorecard & Save JSON/MAT Report
fprintf('\n============================================================================\n');
fprintf('  OBJECTIVE REAL-VS-SIMULATED SIMILARITY REPORT (%s)\n', upper(sim_mode));
fprintf('============================================================================\n');
fprintf('  OVERALL COMPOSITE SCORE       : %.4f / 1.0000\n', report.composite_score);
fprintf('  SHIFT-INVARIANT SHAPE SCORE   : %.4f / 1.0000\n', report.aligned_composite_score);
fprintf('----------------------------------------------------------------------------\n');
fprintf('  1. Data-Domain Perturbation   : r(dV) = %+.4f | cos(dV) = %+.4f | NRMSE = %.4f (%d ch)\n', ...
    report.data.corr_dV, report.data.cosine_dV, report.data.nrmse_dV_unit, report.data.n_channels_compared);
fprintf('     (Raw Vi corr for reference : %+.4f  | ||dV_real||/||dV_sim|| = %.3f)\n', ...
    report.data.corr_raw_Vi_reference_only, report.data.dV_norm_ratio_real_over_sim);
fprintf('  2. 3D Volume-Weighted Field   : S_vol = %+.4f | Pearson_vol = %+.4f (Full-dom = %+.4f)\n', ...
    report.image.vol_cosine_sim, report.image.vol_pearson_corr, report.image.full_domain_vol_cosine_sim);
fprintf('  3. 3D Twin Overlap & Position : Twin Dice = %.4f (Multi-Thr = %.4f, Vol-Matched = %.4f)\n', ...
    report.geometry.dice_twin, report.geometry.dice_multi_mean, report.geometry.dice_vol_matched);
fprintf('     Centroid-Aligned Shape Dice: %.4f | 3D Centroid Offset = %.1f mm\n', ...
    report.geometry.dice_centroid_aligned, report.geometry.centroid_err_mm);
fprintf('     Sim  Centroid & 30%% Vol    : [%+.2f, %+.2f, %.2f] cm (%.2f cm^3)\n', ...
    report.geometry.centroid_sim_cm(1), report.geometry.centroid_sim_cm(2), report.geometry.centroid_sim_cm(3), report.geometry.vol_30pct_sim_cm3);
fprintf('     Real Centroid & 30%% Vol    : [%+.2f, %+.2f, %.2f] cm (%.2f cm^3)\n', ...
    report.geometry.centroid_real_cm(1), report.geometry.centroid_real_cm(2), report.geometry.centroid_real_cm(3), report.geometry.vol_30pct_real_cm3);

if isfield(report, 'permittivity')
    fprintf('  4. Permittivity (Delta eps_r) : S_vol = %+.4f | Twin Vol-Dice = %.4f | Aligned Dice = %.4f\n', ...
        report.permittivity.vol_cosine_sim, report.permittivity.dice_vol_matched, report.permittivity.dice_centroid_aligned);
end

if isfield(report, 'per_freq') && ~isempty(report.per_freq)
    fprintf('----------------------------------------------------------------------------\n');
    fprintf('  Per-Frequency Breakdown (%d freqs):\n', numel(report.per_freq));
    fprintf('    %-10s %-10s %-10s %-11s %-13s %-11s %-10s\n', ...
        'Freq(Hz)', 'r(dV)', 'S_vol', 'TwinDice', 'AlignedDice', 'Offset(mm)', 'Score');
    for fk = 1:numel(report.per_freq)
        pf = report.per_freq(fk);
        fprintf('    %8.1f   %+8.4f   %+8.4f   %8.4f    %9.4f     %8.1f     %7.4f\n', ...
            pf.freq_real_hz, pf.corr_dV, pf.vol_cosine_sim, pf.dice_twin, ...
            pf.dice_centroid_aligned, pf.centroid_err_mm, pf.composite_score);
    end
end
fprintf('============================================================================\n');

save(fullfile(out_dir, 'similarity_report.mat'), 'report', 'stats_real', 'stats_sim');
fid = fopen(fullfile(out_dir, 'similarity_report.json'), 'w', 'n', 'UTF-8');
if fid ~= -1
    fwrite(fid, jsonencode(report, 'PrettyPrint', true), 'char');
    fclose(fid);
end
fprintf('Saved comparison figures & report to: %s\n', out_dir);

eidors_cache('clear_all');

%% ========================================================================
%% Local Helper: Parametric Phantom Builder
%% ========================================================================
function [imgH, imgI] = build_simulated_phantom(fmdl, sim_mode, freq_hz, sigma_bkg, eps_r_bkg, ball_opts, screw_opts)
switch lower(char(sim_mode))
    case 'ball'
        b = ball_opts;
        b.freq_hz = freq_hz;
        [imgH, imgI, ~] = tank_simulate_ball(fmdl, b);

    case 'screwdriver'
        eps0 = 8.854187817e-12;
        if ~isempty(freq_hz) && freq_hz > 0
            w = 2 * pi * double(freq_hz);
            gamma_bg = sigma_bkg + 1i * w * eps0 * eps_r_bkg;
            gamma_handle = screw_opts.sigma_handle + 1i * w * eps0 * screw_opts.eps_r_handle;
            % Double-layer high-pass admittance model on polarizable metal shaft:
            % blocks current at DC/low-f, transitions to conductive + capacitive near f_crossover_hz
            x_f = double(freq_hz) / max(1.0, screw_opts.f_crossover_hz);
            sig_shaft_eff = 1e-4 + screw_opts.sigma_metal_hi * (x_f^2 / (1.0 + x_f^2));
            imag_shaft_eff = screw_opts.sigma_metal_hi * (x_f / (1.0 + x_f^2));
            gamma_shaft = sig_shaft_eff + 1i * imag_shaft_eff;
        else
            gamma_bg = sigma_bkg;
            gamma_handle = screw_opts.sigma_handle;
            gamma_shaft = 1e-4;
        end
        nodes = fmdl.nodes;
        elems = fmdl.elems;
        c = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;
        r2 = (c(:,1) - screw_opts.x0).^2 + (c(:,2) - screw_opts.y0).^2;
        in_handle = (r2 <= screw_opts.r_handle^2) & (c(:,3) >= screw_opts.z_split) & (c(:,3) <= screw_opts.z_top);
        in_shaft  = (r2 <= screw_opts.r_shaft^2)  & (c(:,3) >= screw_opts.z_bot)   & (c(:,3) <  screw_opts.z_split);
        imgH = mk_image(fmdl, gamma_bg);
        imgI = imgH;
        imgI.elem_data(in_handle) = gamma_handle;
        imgI.elem_data(in_shaft)  = gamma_shaft;

    case 'forearm_bones'
        [imgH, imgI, ~] = forearm_simulate_bones(fmdl);

    otherwise
        error('compare_real_vs_sim:UnknownSimMode', 'Unknown sim_mode: %s', sim_mode);
end
end
