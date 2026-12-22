function [imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv(vh_csv_path, vi_csv_path, varargin)
% RECONSTRUCT_FROM_MEASUREMENT_CSV End-to-end reconstruction from measurement/simulation CSVs.
%
% Supports two modes:
%   1. Difference EIT (two CSVs): provide both vh_csv_path and vi_csv_path.
%   2. Single-Measurement Absolute EIT (one CSV): pass '' or [] for vh_csv_path.
%      Uses the 3D FEM forward model at BackgroundSigma as the synthetic reference,
%      with optional multi-frequency high-frequency averaging, automated bad-electrode
%      & MAD channel pruning, per-electrode log-gain calibration, shell-decoupled
%      anisotropic IRLS-TV + positivity Gauss-Newton inversion ('robust_tv_gn'),
%      and antisymmetric phase de-skewed quadrature permittivity ('ReconstructPermittivity').
%
% Syntax:
%   % Difference EIT (from reference + measurement CSVs):
%   [imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv(vh_csv, vi_csv, 'ConfigCSV', cfg_csv)
%
%   % Optimized Single-Measurement Absolute Complex Reconstruction:
%   [imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv('', vi_csv, ...
%       'ConfigCSV', cfg_csv, 'BackgroundSigma', 0.140, 'MultiFreqHFAvg', true, ...
%       'AutoPruneElectrodes', true, 'GainCalibration', 'loggain64', ...
%       'ReconMethod', 'robust_tv_gn', 'AbsoluteIterations', 3, 'ReconstructPermittivity', true)

p = inputParser;
addRequired(p, 'vh_csv_path', @(x) isempty(x) || ischar(x) || isstring(x));
addRequired(p, 'vi_csv_path', @(x) ischar(x) || isstring(x));
addParameter(p, 'ConfigCSV', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'ForwardModel', [], @(x) isempty(x) || isstruct(x));
addParameter(p, 'ControlCSV', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'FreqIndex', 1, @isnumeric);
addParameter(p, 'FreqHz', [], @isnumeric);
addParameter(p, 'ValueType', 'signed_amp', @(x) ischar(x) || isstring(x));
addParameter(p, 'Hyperparameter', 0.08, @isnumeric);
addParameter(p, 'Prior', 'noser', @(x) ischar(x) || isstring(x));
addParameter(p, 'NoserExponent', 0.50, @isnumeric);
addParameter(p, 'BackgroundSigma', 0.120, @isnumeric);
addParameter(p, 'BackgroundEpsR', 80.0, @isnumeric);
addParameter(p, 'PermittivityFreqHz', [], @isnumeric);
addParameter(p, 'CalibrateGain', true, @islogical);
addParameter(p, 'AbsoluteIterations', 1, @isnumeric);
% Extended robust hardware & complex options
addParameter(p, 'ReconMethod', 'fast_dual', @(x) ischar(x) || isstring(x));
addParameter(p, 'AutoPruneElectrodes', false, @islogical);
addParameter(p, 'ExcludeHardwareSkippedElectrodes', true, @islogical);
addParameter(p, 'RefMaxThresholdV', 2.0, @isnumeric);
addParameter(p, 'BadElectrodes', [], @isnumeric);
addParameter(p, 'MultiFreqHFAvg', false, @islogical);
addParameter(p, 'GainCalibration', 'global', @(x) ischar(x) || isstring(x));
addParameter(p, 'ShellThicknessCm', 0.35, @isnumeric);
addParameter(p, 'ShellRegWeight', 0.35, @isnumeric);
addParameter(p, 'TVWeight', 0.12, @isnumeric);
addParameter(p, 'PositivityWeight', 12.0, @isnumeric);
addParameter(p, 'UseHuber', false, @islogical);
addParameter(p, 'UseFdSoftPrior', false, @islogical);
addParameter(p, 'ReconstructPermittivity', false, @islogical);
addParameter(p, 'CausalMinSigmaRatio', 0.02, @isnumeric);
addParameter(p, 'BregmanIterations', 2, @isnumeric);
parse(p, vh_csv_path, vi_csv_path, varargin{:});

opts = p.Results;
is_single_meas = isempty(opts.vh_csv_path) || strlength(string(opts.vh_csv_path)) == 0;

% 1. Obtain forward model first so NElecs matches the electrode config (e.g. 64 or 96)
fmdl = resolve_forward_model(opts);

% 2. Read measurement CSV(s) using the unified reader
read_args = {'FreqIndex', opts.FreqIndex, 'ValueType', opts.ValueType, 'NElecs', numel(fmdl.electrode)};
if ~isempty(opts.ControlCSV); read_args = [read_args, {'ControlCSV', opts.ControlCSV}]; end
if ~isempty(opts.FreqHz);     read_args = [read_args, {'FreqHz', opts.FreqHz}];         end
vi_data = read_measurement_csv(vi_csv_path, read_args{:});

if ~is_single_meas
    vh_data = read_measurement_csv(vh_csv_path, read_args{:});
    [vh_data, vi_data] = align_difference_pair(vh_data, vi_data, numel(fmdl.electrode));
end

% 3. Attach stimulation pattern parsed from control CSV
fmdl.stimulation = vi_data.stim;
sigma_bkg = opts.BackgroundSigma;
img_bkg = mk_image(fmdl, sigma_bkg);

solver_opts = struct('hp', opts.Hyperparameter, 'prior', char(opts.Prior), ...
    'noser_exponent', opts.NoserExponent);

%% Unified Pipeline (Difference EIT & Single-Measurement Absolute EIT)
t_start = tic;
vh_sim = fwd_solve(img_bkg);
vh_ref = double(vh_sim.meas(:));
n_ch_total = numel(vh_ref);
n_elecs = numel(fmdl.electrode);
elecs = double([vi_data.src_elec(:), vi_data.snk_elec(:), ...
                vi_data.meas_pos_elec(:), vi_data.meas_neg_elec(:)]);

% 4. Build real signal vector(s) (optional high-frequency >= 2 kHz norm_signed_amp averaging)
[vi_raw, vi_mad_ref, hf_freqs_used] = extract_real_measurement(vi_data, opts);
if ~is_single_meas
    [vh_raw, vh_mad_ref, ~] = extract_real_measurement(vh_data, opts);
end

% 5. Automated faulty-electrode (manual + hw-skipped + ref > RefMaxThresholdV + open/shorted + low-corr < 0.50)
%    and 5.0*MAD residual channel pruning
[mask, bad_elecs, prune_info] = detect_and_prune_channels(vi_raw, vi_mad_ref, vi_data, vh_ref, elecs, n_elecs, opts);
if ~is_single_meas
    [mask_h, bad_h, prune_h] = detect_and_prune_channels(vh_raw, vh_mad_ref, vh_data, vh_ref, elecs, n_elecs, opts);
    mask = mask & mask_h;
    bad_elecs = unique([bad_elecs, bad_h]);
    prune_info.hw_excluded_electrodes = unique([prune_info.hw_excluded_electrodes, prune_h.hw_excluded_electrodes]);
    prune_info.open_electrodes        = unique([prune_info.open_electrodes, prune_h.open_electrodes]);
    prune_info.shorted_electrodes     = unique([prune_info.shorted_electrodes, prune_h.shorted_electrodes]);
    prune_info.corr_electrodes        = unique([prune_info.corr_electrodes, prune_h.corr_electrodes]);
    if isempty(bad_elecs);                         bad_elecs                         = []; end
    if isempty(prune_info.hw_excluded_electrodes); prune_info.hw_excluded_electrodes = []; end
    if isempty(prune_info.open_electrodes);        prune_info.open_electrodes        = []; end
    if isempty(prune_info.shorted_electrodes);     prune_info.shorted_electrodes     = []; end
    if isempty(prune_info.corr_electrodes);        prune_info.corr_electrodes        = []; end
    mask = mask & isfinite(vh_raw);
end
if sum(mask) < 4
    error('reconstruct_from_measurement_csv:InsufficientChannels', ...
        ['Only %d / %d valid measurement channels remain after electrode/channel pruning ' ...
         '(bad_electrodes=%s; hw_skipped=%s, open=%s, shorted=%s, low_corr=%s). Cannot reconstruct.'], ...
        sum(mask), n_ch_total, mat2str(bad_elecs), ...
        mat2str(prune_info.hw_excluded_electrodes), mat2str(prune_info.open_electrodes), ...
        mat2str(prune_info.shorted_electrodes), mat2str(prune_info.corr_electrodes));
end

% 6. Polarity alignment & amplitude / electrode-impedance gain calibration
if opts.CalibrateGain
    if ~is_single_meas
        pol_h = sign(vh_raw(mask)' * vh_ref(mask));
        if pol_h == 0; pol_h = 1.0; end
        vh_raw = pol_h * vh_raw;
        vi_raw = pol_h * vi_raw;
    else
        pol_i = sign(vi_raw(mask)' * vh_ref(mask));
        if pol_i == 0; pol_i = 1.0; end
        vi_raw = pol_i * vi_raw;
    end
end
if ~is_single_meas
    [vh_cal, gain_h, lg_params_h] = calibrate_real_voltages(vh_raw, vh_ref, elecs, mask, n_elecs, opts);
    if strcmpi(opts.GainCalibration, 'loggain64') && ~isempty(lg_params_h)
        g = lg_params_h.g;
        cl = lg_params_h.c0 + g(elecs(:,1)) + g(elecs(:,2)) + g(elecs(:,3)) + g(elecs(:,4));
        vi_cal = (vi_raw ./ exp(cl)) / gain_h;
    else
        vi_cal = vi_raw / gain_h;
    end
    gain_i    = gain_h;
    v_eff     = vh_ref + (vi_cal - vh_cal);
    gain      = gain_h;
    lg_params = lg_params_h;
else
    [vi_cal, gain_i, lg_params_i] = calibrate_real_voltages(vi_raw, vh_ref, elecs, mask, n_elecs, opts);
    v_eff     = vi_cal;
    gain      = gain_i;
    lg_params = lg_params_i;
end

% 7. Precompute homogeneous Jacobian & element geometry when needed
recon_method = lower(char(opts.ReconMethod));
is_causal_bregman = any(strcmp(recon_method, {'causal_bregman', 'causal_softplus', 'causal_dual_gn'}));
need_geom = strcmp(recon_method, 'robust_tv_gn') || is_causal_bregman || opts.ReconstructPermittivity || opts.UseFdSoftPrior;
if need_geom
    [centroids, vols, d_bdry, d_elec] = compute_mesh_geometry(fmdl);
end
J_hom = calc_jacobian(img_bkg);

% Optional narrow-band fd34 interior bone support prior
fd_support = [];
if opts.UseFdSoftPrior && isfield(vi_data, 'freqs') && sum(vi_data.freqs >= 2000) >= 2 && isfield(vi_data, 'ref')
    fd_support = compute_fd_support(vi_data, vh_ref, J_hom, fmdl, mask, d_bdry);
end

% 8. Optional complex permittivity
%    - Difference mode: per-channel phase de-rotation using measured vh_c
%    - Single-measurement mode: reciprocal antisymmetric phase de-skewing
eps_out = struct('active', false);
if opts.ReconstructPermittivity
    if ~is_single_meas && isfield(vi_data, 'freqs') && isfield(vh_data, 'freqs') && ...
            isfield(vi_data, 'phase_diff') && isfield(vh_data, 'phase_diff')
        eps_out = reconstruct_difference_permittivity(vh_data, vi_data, vh_ref, J_hom, fmdl, ...
            mask, d_bdry, d_elec, sigma_bkg, opts);
    elseif isfield(vi_data, 'freqs') && isfield(vi_data, 'ref') && ...
            isfield(vi_data, 'phase_diff') && any(vi_data.ref(:) > 0)
        eps_out = reconstruct_deskewed_permittivity(vi_data, vh_ref, J_hom, fmdl, elecs, mask, d_bdry, d_elec, n_elecs, opts);
    end
end

% 9. Conductivity reconstruction ('causal_bregman', 'robust_tv_gn', or 'fast_dual')
n_iter = max(1, round(opts.AbsoluteIterations));
if strcmp(recon_method, 'robust_tv_gn')
    [imgr, gn_hist] = solve_robust_tv_gn(fmdl, img_bkg, vh_ref, J_hom, v_eff, mask, ...
        centroids, vols, d_bdry, sigma_bkg, n_iter, fd_support, opts);
    stats = struct('t_total', toc(t_start), 'nl_corr', gn_hist.fwd_corr(end), ...
        'nl_rel_res', gn_hist.fwd_rel_res(end), 'gn_history', gn_hist);
elseif is_causal_bregman
    [imgr, stats] = solve_causal_bregman_softplus(fmdl, img_bkg, vh_ref, J_hom, v_eff, mask, ...
        centroids, d_bdry, sigma_bkg, n_iter, opts);
    stats.nl_corr = stats.fwd_corr;
    stats.nl_rel_res = stats.fwd_rel_res;
    stats.t_total = toc(t_start);
else
    [imgr, stats] = solve_fast_dual_iter(fmdl, img_bkg, vh_ref, J_hom, v_eff, mask, ...
        sigma_bkg, n_iter, solver_opts);
    stats.nl_corr = stats.fwd_corr;
    stats.nl_rel_res = stats.fwd_rel_res;
    stats.t_total = toc(t_start);
end
imgr.multi_freq_hf_avg = logical(opts.MultiFreqHFAvg);

% Per-frequency conductivity reconstructions whenever MultiFreqHFAvg is false
if ~opts.MultiFreqHFAvg && isfield(vi_data, 'freqs') && ~isempty(vi_data.freqs)
    n_f = numel(vi_data.freqs);
    fk_prim = min(max(1, round(opts.FreqIndex)), n_f);
    if ~isempty(opts.FreqHz)
        [~, fk_prim] = min(abs(vi_data.freqs - opts.FreqHz));
    end
    per_freq = repmat(struct('freq_idx', 0, 'freq_hz', 0, 'elem_data', [], ...
        'abs_elem_data', [], 'vh_meas', [], 'vi_meas', [], 'gain', 1.0), n_f, 1);
    for fk = 1:n_f
        if fk == fk_prim
            per_freq(fk).freq_idx      = fk;
            per_freq(fk).freq_hz       = double(vi_data.freqs(fk));
            per_freq(fk).elem_data     = imgr.elem_data;
            per_freq(fk).abs_elem_data = imgr.abs_elem_data;
            if ~is_single_meas
                per_freq(fk).vh_meas   = vh_cal(mask);
            else
                per_freq(fk).vh_meas   = vh_ref(mask);
            end
            per_freq(fk).vi_meas       = vi_cal(mask);
            per_freq(fk).gain          = gain;
        else
            vi_rk = extract_single_freq_signal(vi_data, fk, opts.ValueType);
            [mk, ~] = detect_and_prune_channels(vi_rk, vi_rk, vi_data, vh_ref, elecs, n_elecs, opts);
            if ~is_single_meas
                if isfield(vh_data, 'freqs') && ~isempty(vh_data.freqs)
                    [~, fk_h] = min(abs(double(vh_data.freqs) - double(vi_data.freqs(fk))));
                else
                    fk_h = min(fk, size(vh_data.amp, 2));
                end
                fk_h = min(max(1, fk_h), size(vh_data.amp, 2));
                vh_rk = extract_single_freq_signal(vh_data, fk_h, opts.ValueType);
                [mk_h, ~] = detect_and_prune_channels(vh_rk, vh_rk, vh_data, vh_ref, elecs, n_elecs, opts);
                mk = mk & mk_h & isfinite(vh_rk);
                if opts.CalibrateGain
                    pol_hk = sign(vh_rk(mk)' * vh_ref(mk));
                    if pol_hk == 0; pol_hk = 1.0; end
                    vh_rk = pol_hk * vh_rk;
                    vi_rk = pol_hk * vi_rk;
                end
                [vh_ck, gk, lg_hk] = calibrate_real_voltages(vh_rk, vh_ref, elecs, mk, n_elecs, opts);
                if strcmpi(opts.GainCalibration, 'loggain64') && ~isempty(lg_hk)
                    g_k = lg_hk.g;
                    cl_k = lg_hk.c0 + g_k(elecs(:,1)) + g_k(elecs(:,2)) + g_k(elecs(:,3)) + g_k(elecs(:,4));
                    vi_ck = (vi_rk ./ exp(cl_k)) / gk;
                else
                    vi_ck = vi_rk / gk;
                end
                v_eff_k = vh_ref + (vi_ck - vh_ck);
                vh_meas_k = vh_ck(mk);
            else
                if opts.CalibrateGain
                    pol_ik = sign(vi_rk(mk)' * vh_ref(mk));
                    if pol_ik == 0; pol_ik = 1.0; end
                    vi_rk = pol_ik * vi_rk;
                end
                [vi_ck, gk, ~] = calibrate_real_voltages(vi_rk, vh_ref, elecs, mk, n_elecs, opts);
                v_eff_k = vi_ck;
                vh_meas_k = vh_ref(mk);
            end
            if strcmp(recon_method, 'robust_tv_gn')
                [imgr_k, ~] = solve_robust_tv_gn(fmdl, img_bkg, vh_ref, J_hom, v_eff_k, mk, ...
                    centroids, vols, d_bdry, sigma_bkg, n_iter, fd_support, opts);
            elseif is_causal_bregman
                [imgr_k, ~] = solve_causal_bregman_softplus(fmdl, img_bkg, vh_ref, J_hom, v_eff_k, mk, ...
                    centroids, d_bdry, sigma_bkg, n_iter, opts);
            else
                [imgr_k, ~] = solve_fast_dual_iter(fmdl, img_bkg, vh_ref, J_hom, v_eff_k, mk, ...
                    sigma_bkg, n_iter, solver_opts);
            end
            per_freq(fk).freq_idx      = fk;
            per_freq(fk).freq_hz       = double(vi_data.freqs(fk));
            per_freq(fk).elem_data     = imgr_k.elem_data;
            per_freq(fk).abs_elem_data = imgr_k.abs_elem_data;
            per_freq(fk).vh_meas       = vh_meas_k;
            per_freq(fk).vi_meas       = vi_ck(mk);
            per_freq(fk).gain          = gk;
        end
    end
    imgr.per_freq = per_freq;
end

% Attach permittivity outputs if reconstructed
if eps_out.active
    omega = 2 * pi * eps_out.freq_hz;
    imgr.delta_eps_r = eps_out.delta_eps_r;
    imgr.delta_eps   = eps_out.delta_eps;
    imgr.delta_gamma = imgr.elem_data + 1i * omega * eps_out.delta_eps;
    imgr.img_eps     = eps_out.img_eps;
    imgr.freq        = eps_out.freq_hz;
    stats.eps_freq_hz = eps_out.freq_hz;
    if isfield(eps_out, 'skew_before_deg')
        stats.phase_skew_deg_before = eps_out.skew_before_deg;
        stats.phase_skew_deg_after  = eps_out.skew_after_deg;
    else
        stats.rec_im_before = eps_out.rec_before;
        stats.rec_im_after  = eps_out.rec_after;
    end
end

% Package return data and stats (avoid double-dividing by Gain when pre-calibrated/pruned)
precal_or_pruned = ~is_single_meas || opts.AutoPruneElectrodes || ~isempty(opts.BadElectrodes) || ...
    ~isempty(bad_elecs) || strcmpi(opts.GainCalibration, 'loggain64') || opts.MultiFreqHFAvg;
if ~is_single_meas
    vh_data.meas = vh_cal(mask);
    vi_data.meas = vi_cal(mask);
    stats.gain_calibrated    = 1.0;
    stats.raw_gain_factor    = gain_h;
    stats.raw_gain_factor_vi = gain_i;
    stats.mode               = 'difference_csv';
elseif precal_or_pruned
    vh_data = struct('meas', vh_ref(mask), 'control_csv', vi_data.control_csv, 'stim', vi_data.stim);
    vi_data.meas = vi_cal(mask);
    stats.gain_calibrated = 1.0;
    stats.raw_gain_factor = gain;
    stats.mode            = 'single_measurement_absolute';
else
    vh_data = struct('meas', vh_ref, 'control_csv', vi_data.control_csv, 'stim', vi_data.stim);
    stats.gain_calibrated = gain;
    stats.raw_gain_factor = gain;
    stats.mode            = 'single_measurement_absolute';
end

stats.recon_method           = recon_method;
stats.gain_method            = lower(char(opts.GainCalibration));
stats.hf_freqs_hz            = hf_freqs_used;
stats.bad_electrodes         = bad_elecs;
stats.hw_excluded_electrodes = prune_info.hw_excluded_electrodes;
stats.open_electrodes        = prune_info.open_electrodes;
stats.shorted_electrodes     = prune_info.shorted_electrodes;
stats.corr_pruned_electrodes = prune_info.corr_electrodes;
stats.channel_mask           = mask;
stats.n_channels_total       = n_ch_total;
stats.n_channels_used        = sum(mask);
if isfield(vi_data, 'n_pattern_rows')
    stats.n_pattern_rows = vi_data.n_pattern_rows;
    stats.n_skipped_rows = vi_data.n_skipped_rows;
end
stats.loggain_params         = lg_params;
end

%% ========================================================================
%% Helper Functions
%% ========================================================================
function fmdl = resolve_forward_model(opts)
% RESOLVE_FORWARD_MODEL Load/build EIDORS forward model from ForwardModel, ConfigCSV, or default cache.
if ~isempty(opts.ForwardModel)
    fmdl = opts.ForwardModel;
    return;
end
fn_dir = fileparts(mfilename('fullpath'));
forearm_root = fileparts(fn_dir);
if ~isempty(opts.ConfigCSV)
    if exist(fn_dir, 'dir'); addpath(fn_dir); end
    if exist(forearm_root, 'dir'); addpath(forearm_root); end
    cfg_path = char(opts.ConfigCSV);
    if ~exist(cfg_path, 'file')
        [~, cfg_name, cfg_ext] = fileparts(cfg_path);
        cfg_candidates = {
            fullfile(forearm_root, 'configs', [cfg_name, cfg_ext]), ...
            fullfile(forearm_root, 'electrode_placements', [cfg_name, cfg_ext])
        };
        for k = 1:numel(cfg_candidates)
            if exist(cfg_candidates{k}, 'file')
                cfg_path = cfg_candidates{k};
                break;
            end
        end
    end
    fmdl = build_placement_mesh(cfg_path, struct('force_rebuild', false));
else
    fmdl_file = fullfile(forearm_root, 'forearm_fmdl.mat');
    if ~exist(fmdl_file, 'file')
        error('reconstruct_from_measurement_csv:NoForwardModel', ...
            'Provide ConfigCSV or ForwardModel, or ensure %s exists.', fmdl_file);
    end
    loaded = load(fmdl_file);
    if isfield(loaded, 'fmdl'); fmdl = loaded.fmdl; else; fmdl = loaded.opt_fmdl; end
end
end

function [vi_raw, vi_mad_ref, hf_freqs_used] = extract_real_measurement(vi_data, opts)
% EXTRACT_REAL_MEASUREMENT Select or average normalized in-phase high-frequency signals.
vi_raw = double(vi_data.meas(:));
vi_mad_ref = vi_raw;
hf_freqs_used = [];

if ~opts.MultiFreqHFAvg
    return;
end
if isfield(vi_data, 'freqs') && isfield(vi_data, 'amp') && isfield(vi_data, 'ref') && ...
        isfield(vi_data, 'phase_diff') && any(vi_data.ref(:) > 0)
    hf_idx = find(vi_data.freqs >= 2000);
    if ~isempty(hf_idx)
        hf_freqs_used = vi_data.freqs(hf_idx);
        vns_hf = (double(vi_data.amp(:, hf_idx)) ./ max(1e-12, double(vi_data.ref(:, hf_idx)))) .* ...
            cosd(double(vi_data.phase_diff(:, hf_idx)));
        vi_raw = mean(vns_hf, 2);
        vi_mad_ref = vns_hf(:, end);
    end
end
end

function [mask, bad_elecs, prune_info] = detect_and_prune_channels(vi_raw, vi_mad_ref, vi_data, vh_ref, elecs, n_elecs, opts)
% DETECT_AND_PRUNE_CHANNELS Retroactively exclude electrodes skipped via blank/NaN rows
% during hardware acquisition, pre-exclude remaining open/shorted electrodes, iteratively
% prune low-correlation (<0.50) electrodes, and clip >5.0*MAD residual outliers.
manual_bad = unique(round(opts.BadElectrodes(:)'));
manual_bad = manual_bad(manual_bad >= 1 & manual_bad <= n_elecs);

hw_excl = [];
if (opts.ExcludeHardwareSkippedElectrodes || opts.AutoPruneElectrodes) && ...
        isfield(vi_data, 'hw_excluded_electrodes') && ~isempty(vi_data.hw_excluded_electrodes)
    hw_excl = unique(round(vi_data.hw_excluded_electrodes(:)'));
    hw_excl = hw_excl(hw_excl >= 1 & hw_excl <= n_elecs);
end

open_elecs  = [];
short_elecs = [];
corr_elecs  = [];
valid_row   = isfinite(vi_raw) & isfinite(vi_mad_ref) & isfinite(vh_ref);

if opts.AutoPruneElectrodes
    % Step 5a (Pre-step): Explicit RefMaxThresholdV open-electrode check + full open/shorted detection
    init_bad = unique([manual_bad, hw_excl]);
    ref_thr = double(opts.RefMaxThresholdV);
    [hi_ref_elecs, ok_ref_row] = find_high_ref_electrodes(vi_data, elecs, n_elecs, ref_thr);
    valid_row = valid_row & ok_ref_row;
    [det_open_elecs, short_elecs, valid_hw_row] = detect_open_and_shorted_electrodes( ...
        vi_raw, vi_data, vh_ref, elecs, n_elecs, unique([init_bad, hi_ref_elecs]), ref_thr);
    open_elecs = unique([hi_ref_elecs, det_open_elecs]);
    if isempty(open_elecs); open_elecs = []; end
    valid_row = valid_row & valid_hw_row;

    % Step 5b: Iterative correlation pruning strictly on channels free of hw_excl/open/shorted electrodes
    cur_bad_init = unique([init_bad, open_elecs, short_elecs]);
    [corr_elecs, bad_elecs] = prune_low_corr_electrodes(vi_raw, vh_ref, elecs, n_elecs, valid_row, cur_bad_init);
else
    bad_elecs = unique([manual_bad, hw_excl]);
end
if isempty(bad_elecs); bad_elecs = []; end
if isempty(hw_excl);   hw_excl   = []; end

prune_info = struct( ...
    'hw_excluded_electrodes', hw_excl, ...
    'open_electrodes', open_elecs, ...
    'shorted_electrodes', short_elecs, ...
    'corr_electrodes', corr_elecs);

mask_e = valid_row & ~any(ismember(elecs, bad_elecs), 2);
if (opts.AutoPruneElectrodes || ~isempty(opts.BadElectrodes)) && any(mask_e)
    gk = (vi_mad_ref(mask_e)' * vh_ref(mask_e)) / max(1e-30, vh_ref(mask_e)' * vh_ref(mask_e));
    if abs(gk) < 1e-30; gk = 1.0; end
    med_vh = max(1e-12, median(abs(vh_ref(mask_e))));
    res_m = (vi_mad_ref / gk - vh_ref) / med_vh;
    r_in = res_m(mask_e);
    mad_r = 1.4826 * median(abs(r_in - median(r_in)));
    mask = mask_e & (abs(res_m) <= 5.0 * max(1e-12, mad_r));
else
    mask = mask_e;
end
end

function [corr_elecs, bad_elecs] = prune_low_corr_electrodes(v_raw, vh_ref, elecs, n_elecs, valid_row, init_bad)
% PRUNE_LOW_CORR_ELECTRODES Iteratively remove electrodes whose channels correlate < 0.50 with vh_ref.
corr_elecs = [];
cur_bad = unique(init_bad(:)');
while true
    m_cur = valid_row & ~any(ismember(elecs, cur_bad), 2);
    if sum(m_cur) < 10
        break;
    end
    med_vh_c = max(1e-12, median(abs(vh_ref(m_cur))));
    sig_c = m_cur & (abs(vh_ref) > 0.20 * med_vh_c);
    if sum(sig_c) >= 10
        g0 = median(v_raw(sig_c) ./ vh_ref(sig_c));
    else
        g0 = (v_raw(m_cur)' * vh_ref(m_cur)) / max(1e-30, vh_ref(m_cur)' * vh_ref(m_cur));
    end
    if ~isfinite(g0) || abs(g0) < 1e-30
        g0 = (v_raw(m_cur)' * vh_ref(m_cur)) / max(1e-30, vh_ref(m_cur)' * vh_ref(m_cur));
    end
    if abs(g0) < 1e-30; g0 = 1.0; end

    res_c = abs(v_raw / g0 - vh_ref) / med_vh_c;
    r_cur = res_c(m_cur);
    mad_c = max(1e-12, 1.4826 * median(abs(r_cur - median(r_cur))));
    is_out = m_cur & (res_c > 5.0 * mad_c);

    worst_e = 0;
    worst_nout = -1;
    worst_corr = 2.0;
    for e = 1:n_elecs
        if ismember(e, cur_bad); continue; end
        em = m_cur & any(elecs == e, 2);
        if sum(em) >= 5
            C = corrcoef(vh_ref(em), v_raw(em) / g0);
            ce = C(1, 2);
            if isnan(ce) || ce < 0.50
                nout = sum(is_out & em);
                ce_cmp = ce;
                if isnan(ce_cmp); ce_cmp = -2.0; end
                if (nout > worst_nout) || (nout == worst_nout && ce_cmp < worst_corr)
                    worst_nout = nout;
                    worst_corr = ce_cmp;
                    worst_e = e;
                end
            end
        end
    end

    if worst_e == 0
        break;
    end
    corr_elecs(end+1) = worst_e; %#ok<AGROW>
    cur_bad = unique([cur_bad, worst_e]);
end
corr_elecs = sort(unique(corr_elecs));
if isempty(corr_elecs); corr_elecs = []; end
bad_elecs = cur_bad;
if isempty(bad_elecs); bad_elecs = []; end
end

function [bad_elecs, valid_row] = find_high_ref_electrodes(mdata, elecs, n_elecs, ref_thr)
% FIND_HIGH_REF_ELECTRODES Flag electrodes whose median drive RMS reference exceeds ref_thr (V),
% and return a logical row mask excluding any individual row with ref > ref_thr.
n_rows = size(elecs, 1);
bad_elecs = [];
valid_row = true(n_rows, 1);

if ~isfield(mdata, 'ref') || isempty(mdata.ref)
    return;
end
ref_mat = double(mdata.ref);
if size(ref_mat, 1) ~= n_rows
    return;
end

if isfield(mdata, 'freqs') && any(mdata.freqs >= 2000)
    fk = min(find(mdata.freqs >= 2000, 1, 'last'), size(ref_mat, 2));
else
    fk = size(ref_mat, 2);
end
ref_vec = ref_mat(:, fk);
if ~any(isfinite(ref_vec) & ref_vec > 0)
    return;
end

bad_flag = false(n_elecs, 1);
for e = 1:n_elecs
    de = ((elecs(:,1) == e) | (elecs(:,2) == e)) & isfinite(ref_vec);
    if any(de) && median(ref_vec(de)) > ref_thr
        bad_flag(e) = true;
    end
end
bad_elecs = find(bad_flag)';
if isempty(bad_elecs); bad_elecs = []; end

valid_row = isfinite(ref_vec) & (ref_vec <= ref_thr);
end

function [open_elecs, short_elecs, valid_hw_row] = detect_open_and_shorted_electrodes(vi_raw, vi_data, vh_ref, elecs, n_elecs, init_bad, ref_thr)
% DETECT_OPEN_AND_SHORTED_ELECTRODES Pre-step to flag obviously open-circuit (railed)
% or shorted/dead electrodes before computing global gain or per-electrode correlations.
n_rows = size(elecs, 1);
bad_open  = false(n_elecs, 1);
bad_short = false(n_elecs, 1);
valid_hw_row = true(n_rows, 1);
if nargin < 6 || isempty(init_bad)
    init_bad = [];
end
if nargin < 7 || isempty(ref_thr) || ~isfinite(ref_thr)
    ref_thr = 2.0;
end

has_ref_field = isfield(vi_data, 'ref') && ~isempty(vi_data.ref);
has_amp_field = isfield(vi_data, 'amp') && ~isempty(vi_data.amp);
n_f = 1;
if has_ref_field
    n_f = size(vi_data.ref, 2);
elseif has_amp_field
    n_f = size(vi_data.amp, 2);
end

if isfield(vi_data, 'freqs') && any(vi_data.freqs >= 2000)
    fk_hi = find(vi_data.freqs >= 2000, 1, 'last');
    fk_hi = min(fk_hi, n_f);
else
    fk_hi = n_f;
end

has_real_ref = false;
if has_ref_field
    ref_vec = double(vi_data.ref(:, min(fk_hi, size(vi_data.ref, 2))));
    fin_ref = ref_vec(isfinite(ref_vec) & ref_vec > 0);
    has_real_ref = ~isempty(fin_ref) && ((max(fin_ref) - min(fin_ref)) > 1e-9);
end

% 1. Drive-reference compliance checks (open-circuit rail vs short-circuit collapse)
if has_real_ref
    has_drv = false(n_elecs, 1);
    drv_min = nan(n_elecs, 1);
    drv_max = nan(n_elecs, 1);
    for e = 1:n_elecs
        if ismember(e, init_bad); continue; end
        de = ((elecs(:,1) == e) | (elecs(:,2) == e)) & isfinite(ref_vec);
        if any(de)
            has_drv(e) = true;
            drv_min(e) = min(ref_vec(de));
            drv_max(e) = max(ref_vec(de));
        end
    end

    valid_dmin = sort(drv_min(has_drv & isfinite(drv_min) & drv_min > 0));
    if ~isempty(valid_dmin)
        non_rail = valid_dmin(valid_dmin < ref_thr);
        if numel(non_rail) >= 4
            ref_base = median(non_rail);
        else
            q25_idx = max(1, round(0.25 * numel(valid_dmin)));
            ref_base = valid_dmin(q25_idx);
        end

        short_thr = 0.15 * ref_base;

        bad_open = bad_open | (has_drv & ((drv_min >= ref_thr) | (drv_min > 10.0 * ref_base)));
        bad_short = bad_short | (has_drv & ((drv_min <= 1e-4) | (drv_max < short_thr)));

        short_pair_rows = isfinite(ref_vec) & (ref_vec >= 0) & (ref_vec < short_thr) & ...
                          ~any(ismember(elecs(:,1:2), init_bad), 2);
        if any(short_pair_rows)
            sp_elecs = unique(elecs(short_pair_rows, 1:2));
            sp_elecs = sp_elecs(sp_elecs >= 1 & sp_elecs <= n_elecs);
            bad_short(sp_elecs) = true;
        end

        valid_hw_row = isfinite(ref_vec) & (ref_vec >= short_thr) & ...
                       (ref_vec < ref_thr | ref_vec <= 10.0 * ref_base);
    end
end

% 2. Measurement-side checks during valid conducting drives (dead/shorted mux vs floating rail)
pre_drv_bad = unique([init_bad(:)', find(bad_open | bad_short)']);
valid_drv = valid_hw_row & ~ismember(elecs(:,1), pre_drv_bad) & ~ismember(elecs(:,2), pre_drv_bad) & ...
            isfinite(vi_raw) & isfinite(vh_ref);

if has_amp_field && sum(valid_drv) >= 10
    amp_vec = double(vi_data.amp(:, min(fk_hi, size(vi_data.amp, 2))));
    med_amp_valid = median(amp_vec(valid_drv & isfinite(amp_vec)));
    for e = 1:n_elecs
        if ismember(e, pre_drv_bad); continue; end
        partner_ok = ((elecs(:,3) == e) & ~ismember(elecs(:,4), pre_drv_bad)) | ...
                     ((elecs(:,4) == e) & ~ismember(elecs(:,3), pre_drv_bad));
        me = valid_drv & partner_ok & isfinite(amp_vec);
        if sum(me) >= 3
            if med_amp_valid > 0 && max(amp_vec(me)) < 1e-3 * med_amp_valid
                bad_short(e) = true;
            elseif has_real_ref && median(amp_vec(me)) >= ref_thr
                bad_open(e) = true;
            end
        end
    end
end

% 3. Direct electrode-to-electrode short across a differential measurement pair (V_a == V_b)
pre_all = unique([init_bad(:)', find(bad_open | bad_short)']);
m_clean_pre = valid_drv & ~ismember(elecs(:,3), pre_all) & ~ismember(elecs(:,4), pre_all);
if sum(m_clean_pre) >= 10
    med_vh0 = max(1e-12, median(abs(vh_ref(m_clean_pre))));
    sig0 = m_clean_pre & (abs(vh_ref) > 0.20 * med_vh0);
    if sum(sig0) >= 5
        g_est = median(abs(vi_raw(sig0)) ./ abs(vh_ref(sig0)));
    else
        g_est = 1.0;
    end
    if isfinite(g_est) && g_est > 1e-12
        pmin = min(elecs(:,3), elecs(:,4));
        pmax = max(elecs(:,3), elecs(:,4));
        meas_pairs = unique([pmin(m_clean_pre), pmax(m_clean_pre)], 'rows');
        for k = 1:size(meas_pairs, 1)
            a = meas_pairs(k, 1);
            b = meas_pairs(k, 2);
            pm = m_clean_pre & (pmin == a) & (pmax == b) & (abs(vh_ref) > 0.50 * med_vh0);
            if sum(pm) >= 3 && all((abs(vi_raw(pm)) / g_est) < (0.02 * abs(vh_ref(pm))))
                if a >= 1 && a <= n_elecs; bad_short(a) = true; end
                if b >= 1 && b <= n_elecs; bad_short(b) = true; end
            end
        end
    end
end

open_elecs  = setdiff(find(bad_open)', init_bad);
short_elecs = setdiff(find(bad_short & ~bad_open)', init_bad);
if isempty(open_elecs);  open_elecs  = []; end
if isempty(short_elecs); short_elecs = []; end
end

function [v_cal, gain, lg_params] = calibrate_real_voltages(v_raw, vh, elecs, mask, n_elecs, opts)
% CALIBRATE_REAL_VOLTAGES Fit scalar gain or symmetric per-electrode log-gain calibration.
lg_params = [];
if ~opts.CalibrateGain
    gain = 1.0;
    v_cal = v_raw;
    return;
end

mode_cal = lower(char(opts.GainCalibration));
if strcmp(mode_cal, 'loggain64')
    med_vh = max(1e-12, median(abs(vh(mask))));
    fm = mask & (abs(vh) > 0.05 * med_vh) & (sign(v_raw) == sign(vh)) & (abs(v_raw) > 1e-15);
    idx = find(fm);
    nf = numel(idx);
    if nf >= 2 * n_elecs
        y = log(abs(v_raw(idx)) ./ abs(vh(idx)));
        sqw = abs(vh(idx)) / med_vh;
        lam_r = 2.0;
        lam_zm = 200.0;
        A = zeros(nf, n_elecs + 1);
        A(:, 1) = 1.0;
        for k = 1:nf
            i = idx(k);
            A(k, 1 + elecs(i,1)) = A(k, 1 + elecs(i,1)) + 1.0;
            A(k, 1 + elecs(i,2)) = A(k, 1 + elecs(i,2)) + 1.0;
            A(k, 1 + elecs(i,3)) = A(k, 1 + elecs(i,3)) + 1.0;
            A(k, 1 + elecs(i,4)) = A(k, 1 + elecs(i,4)) + 1.0;
        end
        Aw = bsxfun(@times, A, sqw);
        yw = y .* sqw;
        C = [0, ones(1, n_elecs)];
        th = (Aw' * Aw + diag([0, lam_r * ones(1, n_elecs)]) + lam_zm * (C' * C)) \ (Aw' * yw);
        g = th(2:end);
        cl = th(1) + g(elecs(:,1)) + g(elecs(:,2)) + g(elecs(:,3)) + g(elecs(:,4));
        v_tmp = v_raw ./ exp(cl);
        gain = fit_robust_scalar_gain(v_tmp, vh, mask);
        v_cal = v_tmp / gain;
        lg_params = struct('c0', th(1), 'g', g, 'post_gain', gain);
        return;
    end
end

gain = fit_robust_scalar_gain(v_raw, vh, mask);
v_cal = v_raw / gain;
end

function gain = fit_robust_scalar_gain(v_vec, vh_ref, mask)
% FIT_ROBUST_SCALAR_GAIN Estimate physical voltage gain on sign-consistent above-noise channels.
% Prevents severe least-squares dot-product cancellation when close/stacked electrode pairs
% exhibit opposite polarity between the idealized point/CEM mesh and real hardware.
med_vh = max(1e-12, median(abs(vh_ref(mask))));
sig_m  = mask & (abs(vh_ref) > 0.20 * med_vh) & isfinite(v_vec) & isfinite(vh_ref);
agr_m  = sig_m & (sign(v_vec) == sign(vh_ref));
n_dis  = sum(sig_m) - sum(agr_m);
if (n_dis > 0) && (sum(agr_m) >= max(10, 0.50 * sum(sig_m)))
    gain = median(v_vec(agr_m) ./ vh_ref(agr_m));
else
    gain = (v_vec(mask)' * vh_ref(mask)) / max(1e-30, vh_ref(mask)' * vh_ref(mask));
end
if ~isfinite(gain) || abs(gain) < 1e-30
    gain = 1.0;
end
end

function [centroids, vols, d_bdry, d_elec] = compute_mesh_geometry(fmdl)
% COMPUTE_MESH_GEOMETRY Compute element centroids, volumes, wall distances, and electrode distances.
nodes = fmdl.nodes;
elems = fmdl.elems;
N = size(elems, 1);
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;
vols = get_elem_volume(fmdl);

z = centroids(:,3);
if isfield(fmdl, 'tank_meta') && strcmpi(fmdl.tank_meta.geometry, 'tank')
    R_tank = fmdl.tank_meta.radius;
    rho = sqrt(centroids(:,1).^2 + centroids(:,2).^2) / R_tank;
    d_bdry = max(0, (1 - rho) * R_tank);
else
    a_z = 5.0 + (z ./ 20.0) * (3.0 - 5.0);
    b_z = 4.25 + (z ./ 20.0) * (2.25 - 4.25);
    rho = sqrt((centroids(:,1) ./ a_z).^2 + (centroids(:,2) ./ b_z).^2);
    d_bdry = max(0, (1 - rho) .* (0.5 * (a_z + b_z)));
end

d_elec = inf(N, 1);
for ei = 1:numel(fmdl.electrode)
    en = fmdl.electrode(ei).nodes;
    ctr = mean(nodes(en(:), :), 1);
    d2 = (centroids(:,1) - ctr(1)).^2 + (centroids(:,2) - ctr(2)).^2 + (centroids(:,3) - ctr(3)).^2;
    d_elec = min(d_elec, sqrt(d2));
end
end

function fd_support = compute_fd_support(vi_data, vh_ref, J_hom, fmdl, mask, d_bdry)
% COMPUTE_FD_SUPPORT Normalized interior low-conductivity score from kHz frequency difference.
hf_idx = find(vi_data.freqs >= 2000);
i_lo = hf_idx(end-1); i_hi = hf_idx(end);
vc_lo = (double(vi_data.amp(:, i_lo)) ./ max(1e-12, double(vi_data.ref(:, i_lo)))) .* exp(1i * deg2rad(double(vi_data.phase_diff(:, i_lo))));
vc_hi = (double(vi_data.amp(:, i_hi)) ./ max(1e-12, double(vi_data.ref(:, i_hi)))) .* exp(1i * deg2rad(double(vi_data.phase_diff(:, i_hi))));
vh_m = vh_ref(mask);
th_lo = 0.5 * angle(sum((abs(vh_m).^2) .* (vc_lo(mask).^2)));
th_hi = 0.5 * angle(sum((abs(vh_m).^2) .* (vc_hi(mask).^2)));
v_lo = real(vc_lo * exp(-1i * th_lo)); C_lo = corrcoef(v_lo(mask), vh_m); if C_lo(1,2) < 0; v_lo = -v_lo; end
v_hi = real(vc_hi * exp(-1i * th_hi)); C_hi = corrcoef(v_hi(mask), vh_m); if C_hi(1,2) < 0; v_hi = -v_hi; end
a_fit = (v_lo(mask)' * v_hi(mask)) / max(1e-30, v_lo(mask)' * v_lo(mask));
dv_fd = v_hi(mask) - a_fit * v_lo(mask);
w_fd = min(1.0, (abs(vh_m) / max(1e-6, median(abs(vh_m)))).^2);
reg_fd = ones(size(J_hom, 2), 1); reg_fd(d_bdry <= 0.45) = 3.5;
Jw = bsxfun(@times, J_hom(mask, :), sqrt(w_fd));
[imgr_fd, ~, ~] = forearm_fast_solver(zeros(sum(mask), 1), sqrt(w_fd) .* dv_fd, Jw, fmdl, ...
    struct('hp', 0.15, 'prior', 'tikhonov', 'reg_weight', reg_fd));
fd_support = max(0, -imgr_fd.elem_data);
fd_support(d_bdry <= 0.45) = 0;
if max(fd_support) > 0; fd_support = fd_support / max(fd_support); end
end

function eps_out = reconstruct_difference_permittivity(vh_data, vi_data, vh_ref, J_hom, fmdl, mask, d_bdry, d_elec, sigma_bkg, opts)
% RECONSTRUCT_DIFFERENCE_PERMITTIVITY Per-channel reference phase de-rotation + complex dual permittivity solve.
kf_i = select_permittivity_freq_index(vi_data, opts);
freq_hz = double(vi_data.freqs(kf_i));
if isfield(vh_data, 'freqs') && ~isempty(vh_data.freqs)
    [~, kf_h] = min(abs(double(vh_data.freqs) - freq_hz));
else
    kf_h = min(max(1, kf_i), size(vh_data.amp, 2));
end
kf_h = min(max(1, kf_h), size(vh_data.amp, 2));

if isfield(vh_data, 'ref') && ~isempty(vh_data.ref) && any(vh_data.ref(:, kf_h) > 0)
    ref_h = max(1e-12, double(vh_data.ref(:, kf_h)));
else
    ref_h = 1.0;
end
if isfield(vi_data, 'ref') && ~isempty(vi_data.ref) && any(vi_data.ref(:, kf_i) > 0)
    ref_i = max(1e-12, double(vi_data.ref(:, kf_i)));
else
    ref_i = 1.0;
end

vh_c = (double(vh_data.amp(:, kf_h)) ./ ref_h) .* exp(1i * deg2rad(double(vh_data.phase_diff(:, kf_h))));
vi_c = (double(vi_data.amp(:, kf_i)) ./ ref_i) .* exp(1i * deg2rad(double(vi_data.phase_diff(:, kf_i))));

pol_g = sign(real(vh_c(mask)' * vh_ref(mask)));
if pol_g == 0; pol_g = 1.0; end
sgn_ref = pol_g * sign(vh_ref);
sgn_ref(sgn_ref == 0) = 1.0;

skew_before_deg = sqrt(mean(rad2deg(angle(vh_c(mask) .* sgn_ref(mask))).^2));

% De-rotate each channel by its measured homogeneous hardware phase transfer function e^{i*psi_m}
u_rot = ones(size(vh_c));
nz = abs(vh_c) > 1e-15;
u_rot(nz) = (vh_c(nz) .* sgn_ref(nz)) ./ abs(vh_c(nz));

vh_derot = vh_c ./ u_rot;
vi_derot = vi_c ./ u_rot;

if opts.CalibrateGain
    gc = fit_robust_scalar_gain(real(vh_c) * pol_g, vh_ref, mask);
    if abs(gc) < 1e-30
        gc = (real(vh_derot(mask))' * vh_ref(mask)) / max(1e-30, vh_ref(mask)' * vh_ref(mask));
    end
    if abs(gc) < 1e-30; gc = 1.0; end
else
    gc = 1.0;
end
vh_cal_c = vh_derot / gc;
vi_cal_c = vi_derot / gc;

sgn_vh = sign(vh_ref(mask)); sgn_vh(sgn_vh == 0) = 1.0;
skew_after_deg = sqrt(mean(rad2deg(angle(vh_cal_c(mask) .* sgn_vh)).^2));

eps0 = 8.854187817e-12;
omega = 2 * pi * freq_hz;
gamma_bkg = sigma_bkg + 1i * omega * eps0 * opts.BackgroundEpsR;
c_scale = sigma_bkg / gamma_bkg;

J_m = J_hom(mask, :);
col_norms = max(sum(J_m.^2, 1)', 1e-14);
if strcmpi(opts.Prior, 'noser')
    d0_base = col_norms .^ opts.NoserExponent;
else
    d0_base = ones(size(J_m, 2), 1);
end
shell_w = 1.0 + 2.5 * exp(-(d_bdry / 0.45).^2) + 1.5 * exp(-(d_elec / 0.55).^2);
d0_eps = d0_base .* shell_w;

imgr_c0 = forearm_complex_fast_solver(vh_cal_c(mask), vi_cal_c(mask), J_m, fmdl, ...
    struct('freq', freq_hz, 'hp', opts.Hyperparameter, 'noser_exponent', opts.NoserExponent, ...
           'c_scale', c_scale, 'd0_cache', d0_eps));

rf_im = abs(imag(vi_cal_c(mask) - vh_cal_c(mask)) - imag(c_scale * (J_m * imgr_c0.delta_gamma)));
med_vh = max(1e-12, median(abs(vh_ref(mask))));
sm = max(1e-6 * med_vh, 1.4826 * median(rf_im));
w_huber = min(1.0, (2.0 * sm) ./ max(rf_im, 1e-15));
w_huber = w_huber / max(1e-12, mean(w_huber));

[imgr_eps, ~, ~] = forearm_complex_fast_solver(vh_cal_c(mask), vi_cal_c(mask), J_m, fmdl, ...
    struct('freq', freq_hz, 'hp', opts.Hyperparameter, 'noser_exponent', opts.NoserExponent, ...
           'c_scale', c_scale, 'd0_cache', d0_eps, 'weights', w_huber));

eps_out = struct('active', true, 'freq_hz', freq_hz, ...
    'delta_eps_r', imgr_eps.delta_eps_r, 'delta_eps', imgr_eps.delta_eps, ...
    'img_eps', imgr_eps.img_eps, 'skew_before_deg', skew_before_deg, ...
    'skew_after_deg', skew_after_deg);
end

function [vh_data, vi_data] = align_difference_pair(vh_data, vi_data, n_elecs)
% ALIGN_DIFFERENCE_PAIR Intersect valid row masks when blank/skipped Vref rows differ between vh and vi.
if isfield(vh_data, 'valid_mask') && isfield(vi_data, 'valid_mask') && ...
        numel(vh_data.valid_mask) == numel(vi_data.valid_mask)
    if ~isequal(vh_data.valid_mask, vi_data.valid_mask)
        common_mask = vh_data.valid_mask & vi_data.valid_mask;
        if ~any(common_mask)
            error('reconstruct_from_measurement_csv:NoCommonValidRows', ...
                'Reference and inhomogeneous CSVs share zero valid measurement rows.');
        end
        keep_h = common_mask(vh_data.valid_mask);
        keep_i = common_mask(vi_data.valid_mask);
        vh_data = subset_meas_struct(vh_data, keep_h, common_mask, n_elecs);
        vi_data = subset_meas_struct(vi_data, keep_i, common_mask, n_elecs);
    end
elseif numel(vh_data.meas) ~= numel(vi_data.meas)
    error('reconstruct_from_measurement_csv:LengthMismatch', ...
        'Reference CSV has %d measurements, inhomogeneous CSV has %d.', ...
        numel(vh_data.meas), numel(vi_data.meas));
end
end

function S = subset_meas_struct(S, keep, common_mask, n_elecs)
S.rms           = S.rms(keep, :);
S.rms_total     = S.rms_total(keep);
S.amp           = S.amp(keep, :);
S.ref           = S.ref(keep, :);
S.phase_diff    = S.phase_diff(keep, :);
S.complex_v     = S.complex_v(keep, :);
S.meas          = S.meas(keep);
S.valid_mask    = common_mask;
S.src_elec      = S.src_elec(keep);
S.snk_elec      = S.snk_elec(keep);
S.meas_pos_elec = S.meas_pos_elec(keep);
S.meas_neg_elec = S.meas_neg_elec(keep);

T_ctrl = readtable(S.control_csv);
if ismember('stim_id', T_ctrl.Properties.VariableNames)
    sids = T_ctrl.stim_id(common_mask);
else
    sids = (1:sum(common_mask))';
end
uniq_s = unique(sids, 'stable');
stim = struct();
for k = 1:numel(uniq_s)
    m = (sids == uniq_s(k));
    sp = zeros(n_elecs, 1);
    sp(S.src_elec(find(m, 1, 'first'))) = 1.0;
    sp(S.snk_elec(find(m, 1, 'first'))) = -1.0;
    stim(k).stim_pattern = sp;
    stim(k).stimulation = 'Amp';
    mps = S.meas_pos_elec(m);
    mns = S.meas_neg_elec(m);
    mp = sparse(numel(mps), n_elecs);
    for r = 1:numel(mps)
        mp(r, mps(r)) = 1.0;
        mp(r, mns(r)) = -1.0;
    end
    stim(k).meas_pattern = mp;
end
S.stim = stim;
end

function [v_re, v_mad_ref, hf_freqs_used] = extract_diff_real_measurement(mdata, opts)
% EXTRACT_DIFF_REAL_MEASUREMENT Reference-normalized in-phase voltage for two-CSV difference EIT.
if opts.MultiFreqHFAvg
    [v_re, v_mad_ref, hf_freqs_used] = extract_real_measurement(mdata, opts);
    return;
end
hf_freqs_used = [];
fk = min(max(1, round(opts.FreqIndex)), size(mdata.amp, 2));
if ~isempty(opts.FreqHz) && isfield(mdata, 'freqs')
    [~, fk] = min(abs(mdata.freqs - opts.FreqHz));
end
if isfield(mdata, 'ref') && ~isempty(mdata.ref) && any(mdata.ref(:, fk) > 0)
    v_re = (double(mdata.amp(:, fk)) ./ max(1e-12, double(mdata.ref(:, fk)))) .* ...
        cosd(double(mdata.phase_diff(:, fk)));
else
    v_re = double(mdata.meas(:));
end
v_mad_ref = v_re;
end

function v_sig = extract_single_freq_signal(mdata, fk, val_type)
% EXTRACT_SINGLE_FREQ_SIGNAL Extract real voltage vector at frequency index fk matching ValueType.
switch lower(char(val_type))
    case 'norm_signed_amp'
        v_sig = (double(mdata.amp(:, fk)) ./ max(1e-12, double(mdata.ref(:, fk)))) .* ...
            cosd(double(mdata.phase_diff(:, fk)));
    case {'amp', 'rms'}
        v_sig = double(mdata.amp(:, fk));
    otherwise
        v_sig = double(mdata.amp(:, fk)) .* cosd(double(mdata.phase_diff(:, fk)));
end
end

function kf = select_permittivity_freq_index(mdata, opts)
kf = size(mdata.amp, 2);
if isfield(mdata, 'freqs') && ~isempty(mdata.freqs)
    if ~isempty(opts.PermittivityFreqHz)
        [~, kf] = min(abs(mdata.freqs - opts.PermittivityFreqHz));
    elseif ~isempty(opts.FreqHz)
        [~, kf] = min(abs(mdata.freqs - opts.FreqHz));
    elseif any(mdata.freqs >= 2000)
        kf = find(mdata.freqs >= 2000, 1, 'last');
    end
end
kf = min(max(1, kf), size(mdata.amp, 2));
end

function eps_out = reconstruct_deskewed_permittivity(vi_data, vh_ref, J_hom, fmdl, elecs, mask, d_bdry, d_elec, n_elecs, opts)
% RECONSTRUCT_DESKEWED_PERMITTIVITY Antisymmetric phase de-skewing + quadrature permittivity.
kf = select_permittivity_freq_index(vi_data, opts);
freq_hz = vi_data.freqs(kf);
vc = (double(vi_data.amp(:, kf)) ./ max(1e-12, double(vi_data.ref(:, kf)))) .* ...
     exp(1i * deg2rad(double(vi_data.phase_diff(:, kf))));
gc = (vh_ref(mask)' * vc(mask)) / max(1e-30, vh_ref(mask)' * vh_ref(mask));
if abs(gc) < 1e-30; gc = 1.0; end
vc_cal = vc / gc;

[im_dsk, rec_before, rec_after] = deskew_antisymmetric_complex(vc_cal, vh_ref, elecs, mask, n_elecs);

vh_m = vh_ref(mask);
J_m = J_hom(mask, :);
col_norms = max(sum(J_m.^2, 1)', 1e-14);
if strcmpi(opts.Prior, 'noser')
    d0_base = col_norms .^ opts.NoserExponent;
else
    d0_base = ones(size(J_m, 2), 1);
end
shell_w = 1.0 + 4.0 * exp(-(d_bdry / 0.50).^2) + 2.0 * exp(-(d_elec / 0.65).^2);
d0_eps = d0_base .* shell_w;

hp_eps = max(0.10, opts.Hyperparameter);
imgr_init = forearm_complex_fast_solver(vh_m, vc_cal(mask), J_m, fmdl, ...
    struct('freq', freq_hz, 'hp', hp_eps, 'noser_exponent', opts.NoserExponent, 'd0_cache', d0_eps));
rf = abs((vc_cal(mask) - vh_m) - J_m * imgr_init.delta_gamma);
sm = max(1e-4 * max(1e-12, median(abs(vh_m))), 1.4826 * median(rf));
w_huber = min(1.0, (1.5 * sm) ./ max(rf, 1e-12));
w_huber = w_huber / mean(w_huber);

snr_thr = 0.05 * max(1e-12, median(abs(vh_m)));
w_im_snr = w_huber .* (abs(vh_m).^2 ./ (abs(vh_m).^2 + snr_thr^2));
w_im_snr = w_im_snr / mean(w_im_snr);

[imgr_eps, ~, ~] = forearm_complex_fast_solver(vh_m, vh_m + 1i * im_dsk(mask), J_m, fmdl, ...
    struct('freq', freq_hz, 'hp', hp_eps, 'noser_exponent', opts.NoserExponent, 'd0_cache', d0_eps, 'weights', w_im_snr));

eps_out = struct('active', true, 'freq_hz', freq_hz, ...
    'delta_eps_r', imgr_eps.delta_eps_r, 'delta_eps', imgr_eps.delta_eps, ...
    'img_eps', imgr_eps.img_eps, 'rec_before', rec_before, 'rec_after', rec_after);
end

function [im_dsk, r_before, r_after] = deskew_antisymmetric_complex(vc_cal, vh, elecs, mask, n_elecs)
% DESKEW_ANTISYMMETRIC_COMPLEX Remove antisymmetric (src - meas) phase skew using reciprocal pairs.
idx_m = find(mask);
Mc = numel(idx_m);
s_min = min(elecs(idx_m,1), elecs(idx_m,2)); s_max = max(elecs(idx_m,1), elecs(idx_m,2));
s_sgn = sign(elecs(idx_m,1) - elecs(idx_m,2));
p_min = min(elecs(idx_m,3), elecs(idx_m,4)); p_max = max(elecs(idx_m,3), elecs(idx_m,4));
p_sgn = sign(elecs(idx_m,3) - elecs(idx_m,4));

pairs = [];
used = false(Mc, 1);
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

if size(pairs, 1) < 20
    % Fallback for non-reciprocal patterns (e.g. 45 / 337.5 tank pattern):
    % Fit global + antisymmetric (drive - sense) per-electrode hardware phase skew
    med_vh = max(1e-12, median(abs(vh(idx_m))));
    kp_m = idx_m(abs(vh(idx_m)) > 0.05 * med_vh & abs(real(vc_cal(idx_m))) > 1e-15);
    if numel(kp_m) < 10
        im_dsk = imag(vc_cal); r_before = NaN; r_after = NaN;
        return;
    end
    A_full = zeros(numel(vc_cal), n_elecs + 1);
    A_full(:, 1) = 1.0;
    for ii = 1:numel(vc_cal)
        A_full(ii, 1 + elecs(ii,1)) = A_full(ii, 1 + elecs(ii,1)) + 0.5;
        A_full(ii, 1 + elecs(ii,2)) = A_full(ii, 1 + elecs(ii,2)) + 0.5;
        A_full(ii, 1 + elecs(ii,3)) = A_full(ii, 1 + elecs(ii,3)) - 0.5;
        A_full(ii, 1 + elecs(ii,4)) = A_full(ii, 1 + elecs(ii,4)) - 0.5;
    end
    dph = imag(vc_cal(kp_m)) ./ real(vc_cal(kp_m));
    Ak = A_full(kp_m, :);
    reg_d = diag([0, 2.0 * ones(1, n_elecs)]);
    skew_k = (Ak' * Ak + reg_d) \ (Ak' * dph);
    im_dsk = imag(vc_cal) - real(vc_cal) .* (A_full * skew_k);
    r_before = sqrt(mean(rad2deg(atan(dph)).^2));
    r_after  = sqrt(mean(rad2deg(atan(im_dsk(kp_m) ./ real(vc_cal(kp_m)))).^2));
    return;
end

setA = idx_m(pairs(:,1));
setB = idx_m(pairs(:,2));
sgn  = pairs(:,3);
kp   = abs(vh(setA)) > 0.05;
if sum(kp) < 10
    kp = abs(vh(setA)) > 0;
end

C0 = corrcoef(imag(vc_cal(setA(kp))), sgn(kp) .* imag(vc_cal(setB(kp))));
r_before = C0(1,2);

A_skew = zeros(size(pairs,1), n_elecs);
for p = 1:size(pairs,1)
    ii = setA(p);
    A_skew(p, elecs(ii,1)) = A_skew(p, elecs(ii,1)) + 0.5;
    A_skew(p, elecs(ii,2)) = A_skew(p, elecs(ii,2)) + 0.5;
    A_skew(p, elecs(ii,3)) = A_skew(p, elecs(ii,3)) - 0.5;
    A_skew(p, elecs(ii,4)) = A_skew(p, elecs(ii,4)) - 0.5;
end

A_full = zeros(numel(vc_cal), n_elecs);
for ii = 1:numel(vc_cal)
    A_full(ii, elecs(ii,1)) = A_full(ii, elecs(ii,1)) + 0.25;
    A_full(ii, elecs(ii,2)) = A_full(ii, elecs(ii,2)) + 0.25;
    A_full(ii, elecs(ii,3)) = A_full(ii, elecs(ii,3)) - 0.25;
    A_full(ii, elecs(ii,4)) = A_full(ii, elecs(ii,4)) - 0.25;
end

dph_anti = (imag(vc_cal(setA(kp))) ./ real(vc_cal(setA(kp)))) - ...
           (imag(vc_cal(setB(kp))) ./ real(vc_cal(setB(kp))));
skew_k = (A_skew(kp,:)' * A_skew(kp,:) + 1.0 * eye(n_elecs)) \ (A_skew(kp,:)' * dph_anti);
im_dsk = imag(vc_cal) - real(vc_cal) .* (A_full * skew_k);

C1 = corrcoef(im_dsk(setA(kp)), sgn(kp) .* im_dsk(setB(kp)));
r_after = C1(1,2);
end

function [imgr, gn_hist] = solve_robust_tv_gn(fmdl, img_bkg, vh_ref, J_hom, vi_cal, mask, centroids, vols, d_bdry, sigma_bkg, n_gn, fd_support, opts)
% SOLVE_ROBUST_TV_GN Shell-decoupled anisotropic IRLS-TV + positivity + damped Gauss-Newton solver.
N = size(fmdl.elems, 1);
idx = find(mask);
M_cur = numel(idx);
vh_m = vh_ref(idx);
vi_m = vi_cal(idx);

bshell   = (d_bdry <= opts.ShellThicknessCm);
int_core = (d_bdry > 0.55);

% Face-neighbor gradient operator
elems = double(fmdl.elems);
f1 = sort(elems(:,[1 2 3]), 2); f2 = sort(elems(:,[1 2 4]), 2);
f3 = sort(elems(:,[1 3 4]), 2); f4 = sort(elems(:,[2 3 4]), 2);
[fs, si] = sortrows([f1; f2; f3; f4]);
es = repmat((1:N)', 4, 1); es = es(si);
same_f = all(fs(1:end-1,:) == fs(2:end,:), 2);
eA = es(same_f); eB = es([false; same_f]);
ne = numel(eA);
L_grad = sparse([(1:ne)'; (1:ne)'], [eA; eB], [ones(ne,1); -ones(ne,1)], ne, N);

dz_e  = abs(centroids(eA,3) - centroids(eB,3));
dxy_e = sqrt((centroids(eA,1) - centroids(eB,1)).^2 + (centroids(eA,2) - centroids(eB,2)).^2);
dist_e = max(1e-3, sqrt(dz_e.^2 + dxy_e.^2));
c_xy = dxy_e ./ dist_e;
c_z  = dz_e ./ dist_e;
int_edge = ~bshell(eA) & ~bshell(eB);

hpm  = 0.35;
etv  = 0.005;
ltv  = opts.TVWeight;
lpos = opts.PositivityWeight;
bxy  = 1.0; bz = 0.30;
step_size = 0.65;

gn_hist.fwd_corr = zeros(n_gn, 1);
gn_hist.fwd_rel_res = zeros(n_gn, 1);

J_cur = J_hom(idx, :);
clear J_hom;
dx = zeros(N, 1);
v_cur = vh_m;
img_gn = img_bkg;

for gn_it = 1:n_gn
    res_cur = vi_m - v_cur;
    w_ch = ones(M_cur, 1);
    if opts.UseHuber
        mad_r = 1.4826 * median(abs(res_cur - median(res_cur)));
        thr = 1.5 * max(mad_r, 1e-4);
        w_ch = min(1.0, thr ./ max(abs(res_cur), 1e-12));
        w_ch = w_ch / mean(w_ch);
    end
    Jw = bsxfun(@times, J_cur, sqrt(w_ch));

    col_norms = max(sum(Jw.^2, 1)', 1e-12);
    s_dens = sqrt(col_norms) ./ vols;
    if isfield(fmdl, 'tank_meta') && strcmpi(fmdl.tank_meta.geometry, 'tank')
        z_lo = min(fmdl.tank_meta.z_rings); z_hi = max(fmdl.tank_meta.z_rings);
        s_med = median(s_dens(d_bdry >= 0.6 & centroids(:,3)>=z_lo & centroids(:,3)<=z_hi));
    else
        s_med = median(s_dens(d_bdry >= 0.6 & centroids(:,3)>=5 & centroids(:,3)<=15));
    end
    Rb = vols .* (max(s_dens, 0.35 * s_med) .^ 0.50);
    Rb(bshell) = opts.ShellRegWeight * Rb(bshell);
    if ~isempty(fd_support)
        Rb(int_core) = Rb(int_core) .* max(0.35, 1.0 - 0.35 * fd_support(int_core));
    end

    invR = 1.0 ./ Rb;
    A_diag = sum(Jw .* bsxfun(@times, Jw, invR'), 2);
    hp_k = hpm * sqrt(median(A_diag));

    s_e = 0.5 * (Rb(eA) + Rb(eB));
    geom_w = s_e .* (bxy * c_xy + bz * c_z);
    geom_w(~int_edge) = 0;

    sig_floor = min(0.008, 0.05 * sigma_bkg);
    dx_ceil   = max(0.160, 0.80 * sigma_bkg);
    sig_ceil  = max(0.350, 2.50 * sigma_bkg);

    J_cur_s = single(J_cur);
    if gn_it == 1
        B0 = bsxfun(@times, Jw', invR);
        A0 = Jw * B0; A0 = 0.5 * (A0 + A0');
        dx = B0 * ((A0 + (hp_k^2) * eye(M_cur)) \ (sqrt(w_ch) .* res_cur));
        clear B0 A0 Jw;
        rhs = J_cur' * (w_ch .* res_cur);
        for irls = 1:4
            diff_e = (L_grad * dx) ./ dist_e;
            w_tv = geom_w .* (etv ./ sqrt(diff_e.^2 + etv^2));
            w_pos = zeros(N, 1);
            pos_int = int_core & (dx > 0.001);
            w_pos(pos_int) = lpos * Rb(pos_int) .* min(25.0, (dx(pos_int) - 0.001) / 0.010);
            R_mat = spdiags((hp_k^2)*(Rb + w_pos), 0, N, N) + (hp_k^2)*ltv*(L_grad' * spdiags(w_tv, 0, ne, ne) * L_grad);
            L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
            afun = @(x) R_mat * x + double(J_cur_s' * (w_ch .* (J_cur_s * single(x))));
            [dx, ~] = pcg(afun, rhs, 8e-4, 45, L_ich, L_ich', dx);
        end
        dx(bshell)  = max(-(sigma_bkg - sig_floor), min(dx_ceil, dx(bshell)));
        dx(~bshell) = max(-(sigma_bkg - sig_floor), dx(~bshell));
    else
        clear Jw;
        ddx = zeros(N, 1);
        dx_trial = dx;
        for irls = 1:4
            diff_e = (L_grad * dx_trial) ./ dist_e;
            w_tv = geom_w .* (etv ./ sqrt(diff_e.^2 + etv^2));
            w_pos = zeros(N, 1);
            pos_int = int_core & (dx_trial > 0.001);
            w_pos(pos_int) = lpos * Rb(pos_int) .* min(25.0, (dx_trial(pos_int) - 0.001) / 0.010);
            R_mat = spdiags((hp_k^2)*(Rb + w_pos), 0, N, N) + (hp_k^2)*ltv*(L_grad' * spdiags(w_tv, 0, ne, ne) * L_grad);
            L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
            rhs_gn = J_cur' * (w_ch .* res_cur) - R_mat * dx;
            afun_gn = @(x) R_mat * x + double(J_cur_s' * (w_ch .* (J_cur_s * single(x))));
            [ddx, ~] = pcg(afun_gn, rhs_gn, 1e-3, 40, L_ich, L_ich', ddx);
            dx_trial = max(-(sigma_bkg - sig_floor), min(dx_ceil, dx + step_size * ddx));
        end
        dx = dx_trial;
    end

    clear J_cur J_cur_s;
    eidors_cache('clear_all');
    img_gn = mk_image(fmdl, max(sig_floor, min(sig_ceil, sigma_bkg + dx)));
    v_next = fwd_solve(img_gn).meas;
    v_cur = v_next(idx);
    C_gn = corrcoef(v_cur, vi_m);
    gn_hist.fwd_corr(gn_it) = C_gn(1,2);
    gn_hist.fwd_rel_res(gn_it) = norm(vi_m - v_cur) / norm(vh_m);

    if gn_it < n_gn
        J_full = calc_jacobian(img_gn);
        J_cur = J_full(idx, :);
        clear J_full;
        eidors_cache('clear_all');
    end
end

imgr = mk_image(fmdl, 0);
imgr.elem_data = dx;
imgr.abs_elem_data = max(0.008, sigma_bkg + dx);
imgr.name = sprintf('Robust Shell-TV Gauss-Newton (%d iter)', n_gn);
end

function [imgr, stats] = solve_fast_dual_iter(fmdl, img_bkg, vh_ref, J_hom, vi_cal, mask, sigma_bkg, n_iter, solver_opts)
% SOLVE_FAST_DUAL_ITER Original linearized / iterative dual Woodbury solver over active channel mask.
img_cur = img_bkg;
v_cur = vh_ref;
vi_m = vi_cal(mask);
J = J_hom;

for it = 1:n_iter
    if it > 1
        J = calc_jacobian(img_cur);
    end
    [imgr_step, ~, stats] = forearm_fast_solver(v_cur(mask), vi_m, J(mask, :), fmdl, solver_opts);
    if it == 1 && n_iter == 1
        imgr = imgr_step;
        imgr.abs_elem_data = sigma_bkg + imgr_step.elem_data;
        C_f = corrcoef(v_cur(mask), vi_m);
        stats.fwd_corr = C_f(1,2);
        stats.fwd_rel_res = norm(vi_m - v_cur(mask)) / max(1e-30, norm(vh_ref(mask)));
        return;
    else
        step_size = 0.7;
        img_cur.elem_data = max(1e-4, img_cur.elem_data + step_size * imgr_step.elem_data);
        if it < n_iter
            v_sim_next = fwd_solve(img_cur);
            v_cur = v_sim_next.meas;
        end
    end
end

imgr = mk_image(fmdl, 0);
imgr.elem_data = img_cur.elem_data - sigma_bkg;
imgr.abs_elem_data = img_cur.elem_data;
imgr.name = sprintf('Single-Measurement Absolute Reconstruction (%d iter)', n_iter);
C_f = corrcoef(v_cur(mask), vi_m);
stats.fwd_corr = C_f(1,2);
stats.fwd_rel_res = norm(vi_m - v_cur(mask)) / max(1e-30, norm(vh_ref(mask)));
end

function [imgr, stats] = solve_causal_bregman_softplus(fmdl, img_bkg, vh_ref, J_hom, v_eff, mask, centroids, d_bdry, sigma_bkg, n_iter, opts)
% SOLVE_CAUSAL_BREGMAN_SOFTPLUS Strictly causal (sigma > 0) Dual-Woodbury Bregman-debiased
% solver with C^inf softplus positivity barrier, boundary shell stiffening, asymmetric
% positive-halo suppression, and optional multi-step nonlinear FEM Gauss-Newton refinement.
N = size(fmdl.elems, 1);
idx = find(mask);
M = numel(idx);
dv = v_eff(idx) - vh_ref(idx);

hp       = opts.Hyperparameter;
nos_exp  = opts.NoserExponent;
use_nos  = strcmpi(opts.Prior, 'noser');
sh_thick = opts.ShellThicknessCm;
sh_w     = max(1.0, opts.ShellRegWeight);
pos_w    = max(0.0, opts.PositivityWeight);
n_breg   = max(1, round(opts.BregmanIterations));

min_rat = max(1e-4, min(0.50, double(opts.CausalMinSigmaRatio)));
sig_min = min_rat * sigma_bkg;
tau     = max(1e-4, 0.075 * sigma_bkg);

softplus_fn = @(x) max(x, 0) + log1p(exp(-abs(x)));
link_sig    = @(th) sig_min + tau * softplus_fn((sigma_bkg + th - sig_min) / tau);
link_der    = @(th) 1.0 ./ (1.0 + exp(-(sigma_bkg + th - sig_min) / tau));

is_tank = isfield(fmdl, 'tank_meta') && strcmpi(fmdl.tank_meta.geometry, 'tank');
bshell = (d_bdry <= sh_thick);
if is_tank && sh_thick > 0
    H_tank = fmdl.tank_meta.height;
    bshell = bshell | (centroids(:,3) <= sh_thick) | (centroids(:,3) >= H_tank - sh_thick);
end

J_m0 = J_hom(idx, :);
if use_nos
    d_base0 = max(sum(J_m0.^2, 1)', 1e-12) .^ nos_exp;
else
    d_base0 = ones(N, 1);
end
Rb0 = d_base0;
Rb0(bshell) = sh_w * Rb0(bshell);

% Pass 1: Baseline Dual-Woodbury solve
B0 = bsxfun(@times, J_m0', 1.0 ./ Rb0);
A0 = J_m0 * B0;
A0 = 0.5 * (A0 + A0');
theta = B0 * ((A0 + (hp^2) * eye(M)) \ dv);
clear B0 A0;

% Pass 2..n_breg: Iterated Tikhonov / Bregman amplitude debiasing + positive-halo suppression
theta0_neg = min(0, theta);
for b_it = 2:n_breg
    R_eff = Rb0;
    if pos_w > 0
        over_m = theta > 1e-3 * sigma_bkg;
        R_eff(over_m) = R_eff(over_m) * (1.0 + pos_w);
    end
    B1 = bsxfun(@times, J_m0', 1.0 ./ R_eff);
    A1 = J_m0 * B1;
    A1 = 0.5 * (A1 + A1');
    rhs_b = dv + J_m0 * theta0_neg;
    theta = B1 * ((A1 + (hp^2) * eye(M)) \ rhs_b);
    clear B1 A1;

    if pos_w > 0
        over_m2 = theta > 1e-3 * sigma_bkg;
        if any(over_m2 & ~over_m)
            R_eff2 = Rb0;
            R_eff2(over_m2) = R_eff2(over_m2) * (1.0 + pos_w);
            B2 = bsxfun(@times, J_m0', 1.0 ./ R_eff2);
            A2 = J_m0 * B2;
            A2 = 0.5 * (A2 + A2');
            theta = B2 * ((A2 + (hp^2) * eye(M)) \ rhs_b);
            clear B2 A2;
        end
    end
end
if n_breg == 1 && pos_w > 0
    over_m = theta > 1e-3 * sigma_bkg;
    if any(over_m)
        R_eff = Rb0;
        R_eff(over_m) = R_eff(over_m) * (1.0 + pos_w);
        B1 = bsxfun(@times, J_m0', 1.0 ./ R_eff);
        A1 = J_m0 * B1;
        A1 = 0.5 * (A1 + A1');
        theta = B1 * ((A1 + (hp^2) * eye(M)) \ dv);
        clear B1 A1;
    end
end
clear J_m0;

sig_cur = link_sig(theta);

% Optional multi-step Full-FEM Nonlinear Damped Gauss-Newton updates (when AbsoluteIterations >= 2)
v_sim_m = vh_ref(idx);
for gn_it = 2:n_iter
    img_cur = mk_image(fmdl, sig_cur);
    v_sim_full = double(fwd_solve(img_cur).meas(:));
    v_sim_m = v_sim_full(idx);
    J_full = calc_jacobian(img_cur);
    J_sig = J_full(idx, :);
    clear J_full;
    eidors_cache('clear_all');

    res_v = dv - (v_sim_m - vh_ref(idx));
    dsig  = link_der(theta);
    J_th  = bsxfun(@times, J_sig, dsig');
    if use_nos
        d_nos = max(sum(J_sig.^2, 1)', 1e-12) .^ nos_exp;
    else
        d_nos = ones(N, 1);
    end
    R_gn = d_nos;
    R_gn(bshell) = sh_w * R_gn(bshell);
    if pos_w > 0
        over_gn = theta > 1e-3 * sigma_bkg;
        R_gn(over_gn) = R_gn(over_gn) * (1.0 + pos_w);
    end

    B_inc = bsxfun(@times, J_th', 1.0 ./ R_gn);
    A_inc = J_th * B_inc;
    A_inc = 0.5 * (A_inc + A_inc');
    hp_inc = 1.25 * hp;
    dth = B_inc * ((A_inc + (hp_inc^2) * eye(M)) \ res_v);
    clear B_inc A_inc J_sig J_th;

    theta   = theta + 0.75 * dth;
    sig_cur = link_sig(theta);
end

if n_iter >= 2
    img_fin = mk_image(fmdl, sig_cur);
    v_fin = double(fwd_solve(img_fin).meas(:));
    v_sim_m = v_fin(idx);
end

imgr = mk_image(fmdl, 0);
imgr.elem_data     = sig_cur - sigma_bkg;
imgr.abs_elem_data = sig_cur;
imgr.name          = sprintf('Causal Bregman-Softplus 3D Reconstruction (%d iter)', n_iter);

C_f = corrcoef(v_sim_m, v_eff(idx));
stats = struct();
stats.num_meas    = M;
stats.num_elems   = N;
stats.min_sigma   = min(sig_cur);
stats.max_sigma   = max(sig_cur);
stats.fwd_corr    = C_f(1, 2);
stats.fwd_rel_res = norm(v_eff(idx) - v_sim_m) / max(1e-30, norm(vh_ref(idx)));
end
