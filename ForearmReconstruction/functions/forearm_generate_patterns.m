function stim = forearm_generate_patterns(varargin)
% FOREARM_GENERATE_PATTERNS Generate stimulation and measurement patterns for 3D forearm EIT.
%
% Usage:
%   stim = forearm_generate_patterns(fmdl, pattern_type)
%   [stim, fmdl] = forearm_generate_patterns(fmdl, pattern_type)
%   stim = forearm_generate_patterns(n_rings, elecs_per_ring, pattern_type)
%
% Supported pattern_type options:
%   In-Plane Patterns:
%     'adjacent' or 'within_ring': Adjacent stimulation and measurement within each ring.
%     'skip1': Skip-1 within ring (e to e+2).
%     'skip2': Skip-2 within ring (e to e+3).
%     'skip3': Skip-3 within ring (e to e+4).
%     'opposite' or 'polar': Opposite / diametric drive within ring (e to e+8).
%     'all_rings_meas': Adjacent drive on each ring, measuring adjacent on ALL rings.
%
%   Cross-Layer / 3D Longitudinal Patterns:
%     'cross_ring' or 'vertical': Within-ring adjacent + vertical adjacent inter-ring (r to r+1).
%     'vertical_only': Pure vertical inter-ring drive between adjacent rings (r to r+1, e to e).
%     'diagonal' or 'cross_ring_diagonal': Oblique drive (r to r+1, e to e+1).
%     'cross_layer_skip1': Cross-layer with 1-layer skip (e.g. Ring 1 to Ring 3, Ring 2 to Ring 4).
%     'cross_layer_top_bottom': Extreme longitudinal drive (Ring 1 to Ring 4 directly).
%     'cross_layer_opposite': Cross-layer diametric (Ring r, e to Ring r+1, e+8).
%     'cross_layer_helical': Spiral/helical drive (Ring r, e to Ring r+1, e+2).
%     'combination_2layer': Pairwise adjacent combinations on layer pairs [1 2; 2 3; 3 4; 1 3].
%
% Returns:
%   stim     - EIDORS stimulation structure array.

% Parse inputs
pattern_type = 'adjacent';
fmdl_input = [];

if nargin >= 1 && isstruct(varargin{1})
    fmdl_input = varargin{1};
    n_elecs = length(fmdl_input.electrode);
    n_rings = 4;
    elecs_per_ring = round(n_elecs / n_rings);
    if nargin >= 2 && ~isempty(varargin{2})
        pattern_type = lower(varargin{2});
    end
elseif nargin >= 2 && isnumeric(varargin{1}) && isnumeric(varargin{2})
    n_rings = varargin{1};
    elecs_per_ring = varargin{2};
    n_elecs = n_rings * elecs_per_ring;
    if nargin >= 3 && ~isempty(varargin{3})
        pattern_type = lower(varargin{3});
    end
else
    n_rings = 4;
    elecs_per_ring = 16;
    n_elecs = n_rings * elecs_per_ring;
    if nargin >= 1 && ischar(varargin{1})
        pattern_type = lower(varargin{1});
    end
end

stim = struct();
k = 0;

switch pattern_type
    case {'adjacent', 'within_ring'}
        % Standard 3D adjacent within ring
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'all_rings_meas'
        % Adjacent drive on each ring, measuring adjacent on all rings
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for mr = 1:n_rings
                    mr_offset = (mr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = mr_offset + m;
                        m2 = mr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'opposite', 'polar'}
        % Opposite / diametric drive within ring (e to e+8)
        opp_step = round(elecs_per_ring / 2);
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e + opp_step - 1, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'wide_skip1', 'skip1'}
        % Skip-1 drive within ring: e to e+2
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e + 1, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'wide_skip2', 'skip2'}
        % Skip-2 drive within ring: e to e+3
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e + 2, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'wide_skip3', 'skip3'}
        % Skip-3 drive within ring: e to e+4
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e + 3, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'cross_ring', 'vertical'}
        % 1. Within-ring adjacent patterns
        for r = 1:n_rings
            r_offset = (r - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r_offset + e;
                idx2 = r_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r_offset + m;
                    m2 = r_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

        % 2. Inter-ring vertical drive between ring r and r+1
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + e;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                % Measure adjacent on both rings involved
                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'vertical_only'
        % Pure vertical inter-ring drive between adjacent rings (r to r+1, e to e)
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + e;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case {'diagonal', 'cross_ring_diagonal'}
        % Inter-ring drive with diagonal shift: (r, e) to (r+1, mod(e, 16)+1)
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'cross_layer_skip1'
        % Cross-layer drive skipping 1 ring (Ring 1 to 3, Ring 2 to 4)
        ring_pairs = [1 3; 2 4];
        for rp = 1:size(ring_pairs, 1)
            r1 = ring_pairs(rp, 1);
            r2 = ring_pairs(rp, 2);
            r1_offset = (r1 - 1) * elecs_per_ring;
            r2_offset = (r2 - 1) * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + e;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                % Measure adjacent on the drive rings
                mp = [];
                for cr = [r1, r2]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'cross_layer_top_bottom'
        % Extreme vertical longitudinal drive: Ring 1 to Ring 4 directly
        r1_offset = 0;
        r4_offset = (4 - 1) * elecs_per_ring;
        for e = 1:elecs_per_ring
            k = k + 1;
            idx1 = r1_offset + e;
            idx2 = r4_offset + e;

            sp = zeros(n_elecs, 1);
            sp(idx1) = 1;
            sp(idx2) = -1;
            stim(k).stim_pattern = sp;
            stim(k).stimulation = 'Amp';

            % Measure adjacent on middle rings (Rings 2 and 3)
            mp = [];
            for cr = [2, 3]
                cr_offset = (cr - 1) * elecs_per_ring;
                for m = 1:elecs_per_ring
                    m1 = cr_offset + m;
                    m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
            end
            stim(k).meas_pattern = sparse(mp);
        end

    case 'cross_layer_opposite'
        % Cross-layer diametric drive: Ring r, e to Ring r+1, e+8
        opp_step = round(elecs_per_ring / 2);
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + mod(e + opp_step - 1, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'cross_layer_helical'
        % Spiral / helical drive: Ring r, e to Ring r+1, e+2
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + mod(e + 1, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'combination_2layer'
        % Layer-pair combinations: [1 2], [2 3], [3 4], [1 3]
        layer_pairs = [1 2; 2 3; 3 4; 1 3];
        for lp = 1:size(layer_pairs, 1)
            r_pair = layer_pairs(lp, :);
            for r_idx = 1:2
                r = r_pair(r_idx);
                r_offset = (r - 1) * elecs_per_ring;
                for e = 1:elecs_per_ring
                    k = k + 1;
                    idx1 = r_offset + e;
                    idx2 = r_offset + mod(e, elecs_per_ring) + 1;

                    sp = zeros(n_elecs, 1);
                    sp(idx1) = 1;
                    sp(idx2) = -1;
                    stim(k).stim_pattern = sp;
                    stim(k).stimulation = 'Amp';

                    % Measure on both rings in the pair
                    mp = [];
                    for active_r = r_pair
                        act_offset = (active_r - 1) * elecs_per_ring;
                        for m = 1:elecs_per_ring
                            m1 = act_offset + m;
                            m2 = act_offset + mod(m, elecs_per_ring) + 1;
                            if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                                row = zeros(1, n_elecs);
                                row(m1) = 1;
                                row(m2) = -1;
                                mp = [mp; row];
                            end
                        end
                    end
                    stim(k).meas_pattern = sparse(mp);
                end
            end
        end

    case 'straight_plus_diagonal'
        % Inter-ring drive ONLY: Straight down (r to r+1, e to e)
        % TOGETHER with Adjacent into the other ring (r to r+1, e to e+1)
        % 96 stimulations (48 straight + 48 diagonal), 2,688 measurements
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;

            % 1. Straight down
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + e;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end

            % 2. Adjacent into the other ring (diagonal)
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for cr = [r, r + 1]
                    cr_offset = (cr - 1) * elecs_per_ring;
                    for m = 1:elecs_per_ring
                        m1 = cr_offset + m;
                        m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                        if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                            row = zeros(1, n_elecs);
                            row(m1) = 1;
                            row(m2) = -1;
                            mp = [mp; row];
                        end
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    case 'triad_cross'
        % Inter-ring drive ONLY: Straight down + Diagonal (+1) + Diagonal (-1)
        % 144 stimulations, 4,032 measurements
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;

            for delta_e = [0, 1, -1]
                for e = 1:elecs_per_ring
                    k = k + 1;
                    idx1 = r1_offset + e;
                    e2 = mod(e + delta_e - 1, elecs_per_ring) + 1;
                    idx2 = r2_offset + e2;

                    sp = zeros(n_elecs, 1);
                    sp(idx1) = 1;
                    sp(idx2) = -1;
                    stim(k).stim_pattern = sp;
                    stim(k).stimulation = 'Amp';

                    mp = [];
                    for cr = [r, r + 1]
                        cr_offset = (cr - 1) * elecs_per_ring;
                        for m = 1:elecs_per_ring
                            m1 = cr_offset + m;
                            m2 = cr_offset + mod(m, elecs_per_ring) + 1;
                            if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                                row = zeros(1, n_elecs);
                                row(m1) = 1;
                                row(m2) = -1;
                                mp = [mp; row];
                            end
                        end
                    end
                    stim(k).meas_pattern = sparse(mp);
                end
            end
        end

    case 'strictly_cross_layer_meas'
        % BOTH injection and measurement pairs are strictly cross-layer!
        % No two paired electrodes on the same ring ever!
        for r = 1:(n_rings - 1)
            r1_offset = (r - 1) * elecs_per_ring;
            r2_offset = r * elecs_per_ring;

            % 1. Straight down
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + e;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                % Measure vertical pairs between ring r and r+1
                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r1_offset + m;
                    m2 = r2_offset + m;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end

            % 2. Diagonal into other ring
            for e = 1:elecs_per_ring
                k = k + 1;
                idx1 = r1_offset + e;
                idx2 = r2_offset + mod(e, elecs_per_ring) + 1;

                sp = zeros(n_elecs, 1);
                sp(idx1) = 1;
                sp(idx2) = -1;
                stim(k).stim_pattern = sp;
                stim(k).stimulation = 'Amp';

                mp = [];
                for m = 1:elecs_per_ring
                    m1 = r1_offset + m;
                    m2 = r2_offset + m;
                    if m1 ~= idx1 && m2 ~= idx1 && m1 ~= idx2 && m2 ~= idx2
                        row = zeros(1, n_elecs);
                        row(m1) = 1;
                        row(m2) = -1;
                        mp = [mp; row];
                    end
                end
                stim(k).meas_pattern = sparse(mp);
            end
        end

    otherwise
        error('Unknown pattern_type: %s', pattern_type);
end

if nargout >= 2 || ~isempty(fmdl_input)
    fmdl_out = fmdl_input;
    if ~isempty(fmdl_out)
        fmdl_out.stimulation = stim;
    end
end

end
