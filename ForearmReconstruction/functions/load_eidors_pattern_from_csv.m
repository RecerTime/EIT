function stim = load_eidors_pattern_from_csv(csv_path, n_elecs)
% LOAD_EIDORS_PATTERN_FROM_CSV
% Reads an injection & measurement pattern CSV file:
%   stim_id, stim_pos, stim_neg, meas_pos, meas_neg
% and converts it into the standard EIDORS stimulation struct array.

t = readtable(csv_path);
if ismember('stim_pos', t.Properties.VariableNames)
    max_e = max([t.stim_pos; t.stim_neg; t.meas_pos; t.meas_neg]);
else
    max_e = max([t.src_elec; t.snk_elec; t.meas_pos_elec; t.meas_neg_elec]);
end
if nargin < 2 || isempty(n_elecs)
    n_elecs = max(64, max_e);
else
    n_elecs = max(n_elecs, max_e);
end
stim_ids = unique(t.stim_id);
n_stims = length(stim_ids);

stim = struct();
for s = 1:n_stims
    sid = stim_ids(s);
    rows = (t.stim_id == sid);
    sub_t = t(rows, :);
    
    % Source and sink electrodes (supports both stim_pos and src_elec headers)
    if ismember('stim_pos', sub_t.Properties.VariableNames)
        sp = sub_t.stim_pos(1);
        sn = sub_t.stim_neg(1);
        mp_col = sub_t.meas_pos;
        mn_col = sub_t.meas_neg;
    else
        sp = sub_t.src_elec(1);
        sn = sub_t.snk_elec(1);
        mp_col = sub_t.meas_pos_elec;
        mn_col = sub_t.meas_neg_elec;
    end
    
    stim_pat = zeros(n_elecs, 1);
    stim_pat(sp) = 1.0;
    stim_pat(sn) = -1.0;
    stim(s).stim_pattern = stim_pat;
    stim(s).stimulation = 'Amp';
    
    % Measurement matrix for this stimulation
    n_meas = height(sub_t);
    meas_pat = sparse(n_meas, n_elecs);
    for m = 1:n_meas
        mp = mp_col(m);
        mn = mn_col(m);
        meas_pat(m, mp) = 1.0;
        meas_pat(m, mn) = -1.0;
    end
    stim(s).meas_pattern = meas_pat;
end

end

