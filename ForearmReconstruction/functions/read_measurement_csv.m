function meas_data = read_measurement_csv(data_csv_path, varargin)
% READ_MEASUREMENT_CSV Read EIT measurement or simulation data from hardware-format CSV.
%
% Format (matching HostPC/control.py + Qlog.py + AD.py):
%   Row 1: filepath to the control pattern CSV (stim_id,src_elec,snk_elec,meas_pos_elec,meas_neg_elec)
%   Rows 2..N+1: one row per row in the control CSV:
%     - Preferred flat format (4*F columns):
%         freq0, rms0, ref0, phase0, freq1, rms1, ref1, phase1, ...
%     - Legacy 4-column format (supported for backward compatibility):
%         rms_total, "[freq0 ...]", "[amp0 ...]", "[phase0 ...]"
%     NaN-filled rows (freq0,NaN,NaN,NaN,...) or empty rows ("") indicate skipped/excluded measurements.
%
% Syntax:
%   meas_data = read_measurement_csv(data_csv_path)
%   meas_data = read_measurement_csv(data_csv_path, 'ControlCSV', ctrl_path, ...
%       'FreqIndex', 1, 'ValueType', 'signed_amp', 'NElecs', 64)
%
% ValueType options:
%   'signed_amp' (default) : amp_m(:, f) .* cosd(phase_diff(:, f))  [preserves +/- polarity]
%   'amp'                  : amp_m(:, f)  (per-frequency RMS voltage)
%   'rms'                  : amp_m(:, f)  (per-frequency RMS voltage)
%   'norm_signed_amp'      : (amp_m(:, f) ./ ref_m(:, f)) .* cosd(phase_diff(:, f))
%   'complex'              : amp_m(:, f) .* exp(1i * deg2rad(phase_diff(:, f)))

p = inputParser;
addRequired(p, 'data_csv_path', @(x) ischar(x) || isstring(x));
addParameter(p, 'ControlCSV', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'FreqIndex', 1, @isnumeric);
addParameter(p, 'FreqHz', [], @isnumeric);
addParameter(p, 'ValueType', 'signed_amp', @(x) ischar(x) || isstring(x));
addParameter(p, 'NElecs', 64, @isnumeric);
parse(p, data_csv_path, varargin{:});

data_csv_path = char(p.Results.data_csv_path);
ctrl_override = char(p.Results.ControlCSV);
freq_idx      = p.Results.FreqIndex;
freq_hz       = p.Results.FreqHz;
val_type      = lower(char(p.Results.ValueType));
n_elecs       = p.Results.NElecs;

if ~exist(data_csv_path, 'file')
    error('read_measurement_csv:FileNotFound', 'Measurement CSV not found: %s', data_csv_path);
end

% Parse RFC-4180 CSV records (handles multi-line quoted cells from numpy str())
raw_text = fileread(data_csv_path);
records = parse_csv_records(raw_text);

if isempty(records)
    error('read_measurement_csv:EmptyFile', 'Measurement CSV is empty: %s', data_csv_path);
end

% Row 1: filepath to control CSV (unless overridden)
row1 = records{1};
raw_ctrl_path = '';
if ~isempty(row1)
    raw_ctrl_path = strtrim(row1{1});
end

if ~isempty(ctrl_override)
    ctrl_path = ctrl_override;
else
    ctrl_path = resolve_control_csv_path(raw_ctrl_path, data_csv_path);
end

if isempty(ctrl_path) || ~exist(ctrl_path, 'file')
    error('read_measurement_csv:ControlCSVNotFound', ...
        'Could not locate control pattern CSV "%s" referenced in row 1 of %s.', ...
        raw_ctrl_path, data_csv_path);
end

% Load control CSV
T_ctrl = readtable(ctrl_path);
n_ctrl = height(T_ctrl);

% Normalize control CSV column names
if ismember('stim_pos', T_ctrl.Properties.VariableNames)
    src_all  = T_ctrl.stim_pos;
    snk_all  = T_ctrl.stim_neg;
    mpos_all = T_ctrl.meas_pos;
    mneg_all = T_ctrl.meas_neg;
else
    src_all  = T_ctrl.src_elec;
    snk_all  = T_ctrl.snk_elec;
    mpos_all = T_ctrl.meas_pos_elec;
    mneg_all = T_ctrl.meas_neg_elec;
end

if ismember('stim_id', T_ctrl.Properties.VariableNames)
    stim_id_all = T_ctrl.stim_id;
else
    % Synthesize stim_id from contiguous (src, snk) pairs
    stim_id_all = zeros(n_ctrl, 1);
    sid = 1;
    stim_id_all(1) = 1;
    for k = 2:n_ctrl
        if src_all(k) ~= src_all(k-1) || snk_all(k) ~= snk_all(k-1)
            sid = sid + 1;
        end
        stim_id_all(k) = sid;
    end
end

% Extract data rows (skip optional "Position ...", column header rows, and stepper 5-row block gaps)
data_records = records(2:end);
is_pos_hdr = false(numel(data_records), 1);
is_empty_rec = false(numel(data_records), 1);
keep_rec = true(numel(data_records), 1);
for i = 1:numel(data_records)
    rec = data_records{i};
    if isempty(rec) || (numel(rec) == 1 && isempty(strtrim(rec{1})))
        is_empty_rec(i) = true;
    else
        first_cell = strtrim(rec{1});
        if (numel(rec) == 1 && startsWith(first_cell, 'Position ', 'IgnoreCase', true))
            is_pos_hdr(i) = true;
            keep_rec(i) = false;
        elseif startsWith(first_cell, 'freq', 'IgnoreCase', true)
            keep_rec(i) = false;
        end
    end
end
% Remove blank block-gap rows written by control.py (writeBlockGap) immediately before each Position header
for i = find(is_pos_hdr)'
    j = i - 1;
    while j >= 1 && is_empty_rec(j)
        keep_rec(j) = false;
        j = j - 1;
    end
end
data_records = data_records(keep_rec);

% Trim trailing blank lines if extra block gaps exist beyond n_ctrl
if numel(data_records) > n_ctrl
    % Check if trailing records are empty
    if all(cellfun(@(r) isempty(r) || (numel(r) == 1 && isempty(strtrim(r{1}))), data_records(n_ctrl+1:end)))
        data_records = data_records(1:n_ctrl);
    end
end

if numel(data_records) ~= n_ctrl
    warning('read_measurement_csv:RowCountMismatch', ...
        'Data rows (%d) do not match control CSV rows (%d). Using min count.', ...
        numel(data_records), n_ctrl);
end

n_rows = min(numel(data_records), n_ctrl);
valid_mask = false(n_ctrl, 1);
rms_cell   = cell(n_rows, 1);
freq_cell  = cell(n_rows, 1);
amp_cell   = cell(n_rows, 1);
ref_cell   = cell(n_rows, 1);
phase_cell = cell(n_rows, 1);

n_freqs = 0;
for i = 1:n_rows
    rec = data_records{i};
    if isempty(rec) || (numel(rec) == 1 && isempty(strtrim(rec{1})))
        continue;
    end
    if numel(rec) < 4
        warning('read_measurement_csv:MalformedRow', 'Row %d has %d columns (< 4); skipping.', i + 1, numel(rec));
        continue;
    end

    % Detect legacy bracketed format vs flat [freq0, rms0, ref0, phase0, ...] format
    is_legacy = (numel(rec) == 4) && (contains(rec{2}, '[') || contains(rec{3}, '[') || contains(rec{4}, '['));
    if is_legacy
        rms_v   = str2double(strtrim(rec{1}));
        freq_v  = parse_num_array(rec{2});
        amp_v   = parse_num_array(rec{3});
        ref_v   = ones(size(amp_v));
        phase_v = parse_num_array(rec{4});
    else
        if mod(numel(rec), 4) ~= 0
            warning('read_measurement_csv:MalformedRow', ...
                'Row %d has %d columns (not a multiple of 4); skipping.', i + 1, numel(rec));
            continue;
        end
        vals = cellfun(@(c) str2double(strtrim(c)), rec);
        if any(isnan(vals))
            continue;
        end
        freq_v  = vals(1:4:end);
        amp_v   = vals(2:4:end);
        ref_v   = vals(3:4:end);
        phase_v = vals(4:4:end);
        rms_v   = sqrt(sum(amp_v.^2));
    end

    if isnan(rms_v) || isempty(freq_v) || isempty(amp_v) || isempty(phase_v)
        continue;
    end

    valid_mask(i) = true;
    rms_cell{i}   = rms_v;
    freq_cell{i}  = freq_v(:)';
    amp_cell{i}   = amp_v(:)';
    ref_cell{i}   = ref_v(:)';
    phase_cell{i} = phase_v(:)';
    if n_freqs == 0
        n_freqs = numel(freq_v);
    end
end

valid_idx = find(valid_mask);
M_valid = numel(valid_idx);
if M_valid == 0
    error('read_measurement_csv:NoValidRows', 'No valid measurement rows found in %s.', data_csv_path);
end

rms_vec    = zeros(M_valid, 1);
freqs_vec  = freq_cell{valid_idx(1)};
amp_mat    = zeros(M_valid, n_freqs);
ref_mat    = zeros(M_valid, n_freqs);
phase_mat  = zeros(M_valid, n_freqs);

for k = 1:M_valid
    idx = valid_idx(k);
    rms_vec(k)      = rms_cell{idx};
    amp_mat(k, :)   = amp_cell{idx}(1:n_freqs);
    ref_mat(k, :)   = ref_cell{idx}(1:n_freqs);
    phase_mat(k, :) = phase_cell{idx}(1:n_freqs);
end

complex_mat = amp_mat .* exp(1i * deg2rad(phase_mat));

% Select frequency index if FreqHz was specified
if ~isempty(freq_hz)
    [~, freq_idx] = min(abs(freqs_vec - freq_hz));
end
if freq_idx < 1 || freq_idx > n_freqs
    error('read_measurement_csv:InvalidFreqIndex', 'FreqIndex %d out of range [1, %d].', freq_idx, n_freqs);
end

switch val_type
    case 'signed_amp'
        meas_vec = amp_mat(:, freq_idx) .* cosd(phase_mat(:, freq_idx));
    case {'amp', 'rms'}
        meas_vec = amp_mat(:, freq_idx);
    case 'norm_signed_amp'
        meas_vec = (amp_mat(:, freq_idx) ./ max(1e-12, ref_mat(:, freq_idx))) .* cosd(phase_mat(:, freq_idx));
    case 'complex'
        meas_vec = complex_mat(:, freq_idx);
    otherwise
        error('read_measurement_csv:UnknownValueType', 'Unknown ValueType: %s', val_type);
end

% Build EIDORS stimulation struct from valid control rows
n_elecs = max([n_elecs; double(src_all(:)); double(snk_all(:)); double(mpos_all(:)); double(mneg_all(:))]);
stim = build_eidors_stim(stim_id_all(valid_idx), src_all(valid_idx), ...
                         snk_all(valid_idx), mpos_all(valid_idx), mneg_all(valid_idx), n_elecs);

% Infer electrodes excluded mid-scan by hardware limits (which write blank or NaN rows
% from the violation point onward, leaving earlier sense rows of those electrodes unblanked)
hw_excl = infer_hardware_excluded_electrodes(src_all, snk_all, mpos_all, mneg_all, valid_mask, n_elecs);

meas_data = struct();
meas_data.data_csv               = data_csv_path;
meas_data.control_csv            = ctrl_path;
meas_data.stim                   = stim;
meas_data.rms                    = amp_mat;
meas_data.rms_total              = rms_vec;
meas_data.freqs                  = freqs_vec;
meas_data.amp                    = amp_mat;
meas_data.ref                    = ref_mat;
meas_data.phase_diff             = phase_mat;
meas_data.complex_v              = complex_mat;
meas_data.meas                   = meas_vec;
meas_data.valid_mask             = valid_mask;
meas_data.n_pattern_rows         = n_ctrl;
meas_data.n_skipped_rows         = n_ctrl - M_valid;
meas_data.hw_excluded_electrodes = hw_excl;
meas_data.src_elec               = src_all(valid_idx);
meas_data.snk_elec               = snk_all(valid_idx);
meas_data.meas_pos_elec          = mpos_all(valid_idx);
meas_data.meas_neg_elec          = mneg_all(valid_idx);
end

%% ------------------------------------------------------------------------
function ctrl_path = resolve_control_csv_path(raw_path, data_csv_path)
ctrl_path = '';
if ~isempty(raw_path) && exist(raw_path, 'file')
    ctrl_path = raw_path;
    return;
end
if isempty(raw_path)
    return;
end

% Normalize slashes and extract filename
norm_path = strrep(raw_path, '\', '/');
[~, fname, ext] = fileparts(norm_path);
base_file = [fname, ext];

% Candidate search directories
fn_dir = fileparts(mfilename('fullpath'));
forearm_root = fileparts(fn_dir);
data_dir = fileparts(data_csv_path);

candidates = {
    fullfile(data_dir, base_file), ...
    fullfile(forearm_root, 'patterns', base_file), ...
    fullfile(forearm_root, 'configs', base_file), ...
    fullfile(forearm_root, 'electrode_placements', 'patterns', base_file), ...
    fullfile(forearm_root, 'electrode_placements', base_file), ...
    fullfile(forearm_root, base_file)
};

for k = 1:numel(candidates)
    if exist(candidates{k}, 'file')
        ctrl_path = candidates{k};
        return;
    end
end
end

%% ------------------------------------------------------------------------
function stim = build_eidors_stim(stim_ids, src_col, snk_col, mpos_col, mneg_col, n_elecs)
uniq_sids = unique(stim_ids, 'stable');
n_stims = numel(uniq_sids);
stim = struct();
for s = 1:n_stims
    sid = uniq_sids(s);
    mask = (stim_ids == sid);
    sp = src_col(find(mask, 1, 'first'));
    sn = snk_col(find(mask, 1, 'first'));

    stim_pat = zeros(n_elecs, 1);
    stim_pat(sp) = 1.0;
    stim_pat(sn) = -1.0;
    stim(s).stim_pattern = stim_pat;
    stim(s).stimulation = 'Amp';

    mps = mpos_col(mask);
    mns = mneg_col(mask);
    n_m = numel(mps);
    mp = sparse(n_m, n_elecs);
    for m = 1:n_m
        mp(m, mps(m)) = 1.0;
        mp(m, mns(m)) = -1.0;
    end
    stim(s).meas_pattern = mp;
end
end

%% ------------------------------------------------------------------------
function hw_excl = infer_hardware_excluded_electrodes(src_all, snk_all, mpos_all, mneg_all, valid_mask, n_elecs)
% INFER_HARDWARE_EXCLUDED_ELECTRODES Recover electrodes excluded live during hardware acquisition
% from blank or NaN rows in data.csv so earlier measurement rows touching them can also be pruned.
hw_excl = [];
n_ctrl = numel(valid_mask);
if n_ctrl == 0 || all(valid_mask)
    return;
end

elecs_all = double([src_all(:), snk_all(:), mpos_all(:), mneg_all(:)]);
col_skip = (elecs_all(:,1) == elecs_all(:,3)) | (elecs_all(:,2) == elecs_all(:,4));
if ~any(~valid_mask & ~col_skip)
    return;
end

last_val = zeros(n_elecs, 1);
for e = 1:n_elecs
    idx = find(valid_mask & any(elecs_all == e, 2), 1, 'last');
    if ~isempty(idx)
        last_val(e) = idx;
    end
end

healthy_drv = false(n_elecs, 1);
excluded    = false(n_elecs, 1);

i = 1;
while i <= n_ctrl
    s = elecs_all(i, 1);
    k = elecs_all(i, 2);
    j = i;
    while j <= n_ctrl && elecs_all(j, 1) == s && elecs_all(j, 2) == k
        j = j + 1;
    end

    for r = i:(j - 1)
        if col_skip(r)
            continue;
        end
        mp = elecs_all(r, 3);
        mn = elecs_all(r, 4);
        if valid_mask(r)
            if s >= 1 && s <= n_elecs; healthy_drv(s) = true; end
            if k >= 1 && k <= n_elecs; healthy_drv(k) = true; end
        else
            row_e = [s, k, mp, mn];
            row_e = row_e(row_e >= 1 & row_e <= n_elecs);
            if any(excluded(row_e))
                continue;
            end
            rest_idx = r:(j - 1);
            rest_non_col = rest_idx(~col_skip(rest_idx));
            if numel(rest_non_col) >= 2 && all(~valid_mask(rest_non_col))
                % Drive-side limit violation on (s, k)
                pair_drv = unique([s, k], 'stable');
                pair_drv = pair_drv(pair_drv >= 1 & pair_drv <= n_elecs);
                unv = pair_drv(~healthy_drv(pair_drv));
                if numel(unv) == 1
                    culprits = unv;
                else
                    culprits = pair_drv(last_val(pair_drv) < r);
                    if isempty(culprits)
                        culprits = pair_drv;
                    end
                end
            else
                % Measurement-pair limit violation on (mp, mn)
                pair_mea = unique([mp, mn], 'stable');
                pair_mea = pair_mea(pair_mea >= 1 & pair_mea <= n_elecs);
                culprits = pair_mea(last_val(pair_mea) < r);
            end
            if ~isempty(culprits)
                excluded(culprits) = true;
                healthy_drv(culprits) = false;
            end
        end
    end
    i = j;
end

hw_excl = find(excluded)';
if isempty(hw_excl); hw_excl = []; end
end

%% ------------------------------------------------------------------------
function vals = parse_num_array(str_in)
s = char(str_in);
s = strrep(s, '[', ' ');
s = strrep(s, ']', ' ');
s = strrep(s, ',', ' ');
s = strrep(s, newline, ' ');
s = strrep(s, sprintf('\r'), ' ');
vals = sscanf(s, '%f');
end

%% ------------------------------------------------------------------------
function records = parse_csv_records(txt)
% RFC-4180 compliant CSV parser supporting multi-line quoted fields.
records = {};
n = length(txt);
if n == 0; return; end

cur_rec = {};
cur_field = '';
in_quotes = false;
i = 1;
while i <= n
    ch = txt(i);
    if in_quotes
        if ch == '"'
            if i < n && txt(i+1) == '"'
                cur_field(end+1) = '"'; %#ok<AGROW>
                i = i + 2;
                continue;
            else
                in_quotes = false;
            end
        else
            cur_field(end+1) = ch; %#ok<AGROW>
        end
    else
        if ch == '"'
            in_quotes = true;
        elseif ch == ','
            cur_rec{end+1} = cur_field; %#ok<AGROW>
            cur_field = '';
        elseif ch == sprintf('\r')
            if i < n && txt(i+1) == newline
                i = i + 1;
            end
            cur_rec{end+1} = cur_field; %#ok<AGROW>
            records{end+1} = cur_rec; %#ok<AGROW>
            cur_rec = {};
            cur_field = '';
        elseif ch == newline
            cur_rec{end+1} = cur_field; %#ok<AGROW>
            records{end+1} = cur_rec; %#ok<AGROW>
            cur_rec = {};
            cur_field = '';
        else
            cur_field(end+1) = ch; %#ok<AGROW>
        end
    end
    i = i + 1;
end

% Handle final record if file does not end with newline
if ~isempty(cur_field) || ~isempty(cur_rec)
    cur_rec{end+1} = cur_field;
    records{end+1} = cur_rec;
end
end

