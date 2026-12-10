function export_stim_to_control_csv(stim, control_csv_path)
% EXPORT_STIM_TO_CONTROL_CSV Export an EIDORS stimulation struct to control CSV format.
% Columns: stim_id,src_elec,snk_elec,meas_pos_elec,meas_neg_elec

out_dir = fileparts(control_csv_path);
if ~isempty(out_dir) && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

fid = fopen(control_csv_path, 'w', 'n', 'UTF-8');
if fid == -1
    error('export_stim_to_control_csv:OpenFailed', 'Cannot open %s for writing.', control_csv_path);
end
cleanup_obj = onCleanup(@() fclose(fid));

fprintf(fid, 'stim_id,src_elec,snk_elec,meas_pos_elec,meas_neg_elec\n');

for s = 1:numel(stim)
    sp = find(stim(s).stim_pattern > 0, 1, 'first');
    sn = find(stim(s).stim_pattern < 0, 1, 'first');
    mp_mat = stim(s).meas_pattern;
    for m = 1:size(mp_mat, 1)
        mp = find(mp_mat(m, :) > 0, 1, 'first');
        mn = find(mp_mat(m, :) < 0, 1, 'first');
        fprintf(fid, '%d,%d,%d,%d,%d\n', s, sp, sn, mp, mn);
    end
end
end

