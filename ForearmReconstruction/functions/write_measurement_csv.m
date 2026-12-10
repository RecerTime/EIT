function write_measurement_csv(out_csv_path, control_csv_path, v_data, freqs, varargin)
% WRITE_MEASUREMENT_CSV Store simulated EIT measurements in the hardware CSV format.
%
% Format (identical to HostPC/control.py + Qlog.py + AD.py):
%   Row 1: filepath to the control pattern CSV
%   Rows 2..N+1: one row per row in the control CSV (4*F flat numeric columns):
%       freq0,rms0,ref0,phase0,freq1,rms1,ref1,phase1,...
%
% Syntax:
%   write_measurement_csv(out_csv_path, control_csv_path, v_data)
%   write_measurement_csv(out_csv_path, control_csv_path, v_data, freqs)
%   write_measurement_csv(out_csv_path, control_csv_path, v_data, freqs, 'ValidMask', mask)
%
% Inputs:
%   out_csv_path     - Output CSV file path
%   control_csv_path - Control pattern CSV file path (written on row 1)
%   v_data           - [M x F] real or complex voltage measurements (or EIDORS struct with .meas)
%   freqs            - [1 x F] excitation frequencies in Hz (default: 1000)

p = inputParser;
addRequired(p, 'out_csv_path', @(x) ischar(x) || isstring(x));
addRequired(p, 'control_csv_path', @(x) ischar(x) || isstring(x));
addRequired(p, 'v_data');
addOptional(p, 'freqs', 1000, @isnumeric);
addParameter(p, 'ValidMask', [], @(x) isempty(x) || islogical(x));
parse(p, out_csv_path, control_csv_path, v_data, freqs, varargin{:});

out_csv_path     = char(p.Results.out_csv_path);
control_csv_path = char(p.Results.control_csv_path);
v_raw            = p.Results.v_data;
freqs            = p.Results.freqs(:)';
valid_mask       = p.Results.ValidMask;

if isstruct(v_raw) && isfield(v_raw, 'meas')
    v_mat = v_raw.meas;
else
    v_mat = v_raw;
end
if isvector(v_mat) && numel(freqs) == 1
    v_mat = v_mat(:);
end

[M, F] = size(v_mat);
if numel(freqs) ~= F
    error('write_measurement_csv:FreqMismatch', ...
        'Number of frequencies (%d) must match columns of v_data (%d).', numel(freqs), F);
end

T_ctrl = readtable(control_csv_path);
n_ctrl = height(T_ctrl);

if isempty(valid_mask)
    if M ~= n_ctrl
        error('write_measurement_csv:RowCountMismatch', ...
            'v_data has %d rows, but control CSV %s has %d rows.', M, control_csv_path, n_ctrl);
    end
    v_full = v_mat;
else
    if numel(valid_mask) ~= n_ctrl || sum(valid_mask) ~= M
        error('write_measurement_csv:MaskMismatch', ...
            'ValidMask length (%d) / true count (%d) mismatch with control (%d) / v_data (%d).', ...
            numel(valid_mask), sum(valid_mask), n_ctrl, M);
    end
    v_full = complex(nan(n_ctrl, F), nan(n_ctrl, F));
    v_full(valid_mask, :) = v_mat;
end

out_dir = fileparts(out_csv_path);
if ~isempty(out_dir) && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

fid = fopen(out_csv_path, 'w', 'n', 'UTF-8');
if fid == -1
    error('write_measurement_csv:OpenFailed', 'Cannot open output file for writing: %s', out_csv_path);
end
cleanup_obj = onCleanup(@() fclose(fid));

% Row 1: filepath to the control CSV
fprintf(fid, '%s\n', format_csv_cell(control_csv_path));

% Row 2: Column headers (freq0,rms0,ref0,phase0,...)
hdr_parts = cell(1, 4 * F);
for f_idx = 1:F
    k = f_idx - 1;
    hdr_parts{4*k + 1} = sprintf('freq%d', k);
    hdr_parts{4*k + 2} = sprintf('rms%d', k);
    hdr_parts{4*k + 3} = sprintf('ref%d', k);
    hdr_parts{4*k + 4} = sprintf('phase%d', k);
end
fprintf(fid, '%s\n', strjoin(hdr_parts, ','));

% Rows 3..N+2: freq0, rms0, ref0, phase0, freq1, rms1, ref1, phase1, ...
for i = 1:n_ctrl
    vi_row = v_full(i, :);
    if any(isnan(real(vi_row))) || any(isnan(imag(vi_row)))
        nan_vals = nan(1, 4 * F);
        nan_vals(1:4:end) = freqs;
        parts = arrayfun(@(x) sprintf('%.10g', x), nan_vals, 'UniformOutput', false);
        fprintf(fid, '%s\n', strjoin(parts, ','));
        continue;
    end

    rms_row = abs(vi_row);
    ref_row = ones(1, F);
    if isreal(v_full)
        phase_row = zeros(1, F);
        phase_row(vi_row < 0) = 180.0;
    else
        phase_row = rad2deg(angle(vi_row));
    end

    row_vals = zeros(1, 4 * F);
    row_vals(1:4:end) = freqs;
    row_vals(2:4:end) = rms_row;
    row_vals(3:4:end) = ref_row;
    row_vals(4:4:end) = phase_row;

    parts = arrayfun(@(x) sprintf('%.10g', x), row_vals, 'UniformOutput', false);
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
end

%% ------------------------------------------------------------------------
function s = format_csv_cell(txt)
if contains(txt, ',') || contains(txt, '"') || contains(txt, newline)
    s = ['"', strrep(txt, '"', '""'), '"'];
else
    s = txt;
end
end

