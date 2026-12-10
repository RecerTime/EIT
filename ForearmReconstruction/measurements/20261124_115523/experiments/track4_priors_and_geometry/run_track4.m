% RUN_TRACK4 Track 4: Boundary/Geometry Nuisance Projection, Elliptical Fitting & Structural Priors
%
% Implements and benchmarks on clean 5013 Hz / 10355 Hz norm_signed_amp data:
%   1. Bad-electrode (e=26,30,41,42) + MAD residual + reciprocity outlier pruning
%   2. Task 2: Elliptical Boundary Compression / Radial Tolerance Check (Study 04)
%   3. Task 1: Boundary Nuisance Shell Absorption / Decoupling sweep (shells & w_bdry)
%   4. Task 3: Edge-Preserving Anisotropic IRLS-TV + Asymmetric Positivity Penalty
%   5. Task 4: Damped Nonlinear Gauss-Newton Check (n_iter = 1..3)
%   6. Task 5: Connected-piece analysis, comparison figure, 6 standard PNGs, MAT/CSV outputs

clear; clc; close all;
maxNumCompThreads(2);
t_script = tic;

track_dir = fileparts(mfilename('fullpath'));
if isempty(track_dir); track_dir = pwd; end
repo_root = fileparts(fileparts(fileparts(fileparts(fileparts(track_dir)))));

addpath(fullfile(repo_root, 'Forearm_Reconstruction', 'functions'));
run(fullfile(repo_root, 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m'));

tmp_cache = fullfile(track_dir, 'eidors_tmp');
if ~exist(tmp_cache, 'dir'); mkdir(tmp_cache); end
eidors_cache('cache_path', tmp_cache);
eidors_cache('cache_size', 4 * 1024^3);

shared_path = fullfile(repo_root, 'Forearm_Reconstruction', 'measurements', '20261124_115523', 'experiments', 'shared_acq_forward.mat');
fprintf('[Track 4] Loading shared_acq_forward.mat...\n');
load(shared_path, 'J_hom_acq', 'raw_meas', 'vh_hom_acq', 'fmdl_acq', 'd_bdry', 'd_elec', 'centroids', 'vols', 'sigma_gel', 'imgI_gt_acq');

vh_full = double(vh_hom_acq.meas(:));
N = size(fmdl_acq.elems, 1);
bad_elecs = [26, 30, 41, 42];
bad_ch = ismember(raw_meas.src_elec, bad_elecs) | ismember(raw_meas.snk_elec, bad_elecs) | ...
         ismember(raw_meas.meas_pos_elec, bad_elecs) | ismember(raw_meas.meas_neg_elec, bad_elecs);

%% 0. Build Reciprocity Map & Clean Channel Masks for 5013 Hz (fi=3) and 10355 Hz (fi=4)
pairs_inj  = sort([raw_meas.src_elec, raw_meas.snk_elec], 2);
pairs_meas = sort([raw_meas.meas_pos_elec, raw_meas.meas_neg_elec], 2);
sgn_inj    = sign(raw_meas.src_elec - raw_meas.snk_elec);
sgn_meas   = sign(raw_meas.meas_pos_elec - raw_meas.meas_neg_elec);
pair_map   = nan(numel(vh_full), 1);
pair_sgn   = ones(numel(vh_full), 1);
for i = 1:numel(vh_full)
    j = find(pairs_inj(:,1)==pairs_meas(i,1) & pairs_inj(:,2)==pairs_meas(i,2) & ...
             pairs_meas(:,1)==pairs_inj(i,1) & pairs_meas(:,2)==pairs_inj(i,2), 1);
    if ~isempty(j)
        pair_map(i) = j;
        pair_sgn(i) = (sgn_inj(i)*sgn_meas(i)) * (sgn_inj(j)*sgn_meas(j));
    end
end

freq_data = struct();
for idx_f = 1:2
    if idx_f == 1; fi = 3; else; fi = 4; end
    fhz = raw_meas.freqs(fi);
    nsa = (raw_meas.amp(:,fi) ./ max(1e-12, raw_meas.ref(:,fi))) .* cosd(raw_meas.phase_diff(:,fi));
    m0 = ~bad_ch & isfinite(nsa) & isfinite(vh_full);

    % Iterative 3.5*MAD residual pruning
    mk = m0;
    for it = 1:3
        gk = (nsa(mk)' * vh_full(mk)) / (vh_full(mk)' * vh_full(mk));
        rk = nsa / gk - vh_full;
        med_r = median(rk(mk));
        mad_r = 1.4826 * median(abs(rk(mk) - med_r));
        mk = m0 & (abs(rk - med_r) <= 3.5 * mad_r);
    end
    gk = (nsa(mk)' * vh_full(mk)) / (vh_full(mk)' * vh_full(mk));
    v_cal = nsa / gk;

    % Reciprocity pruning (> max(0.05, 4*MAD_rec))
    rec_abs = nan(numel(vh_full), 1);
    for i = 1:numel(vh_full)
        j = pair_map(i);
        if ~isnan(j) && mk(i) && mk(j)
            rec_abs(i) = abs(v_cal(i) - pair_sgn(i)*v_cal(j));
        end
    end
    mad_rec = 1.4826 * median(rec_abs(mk & ~isnan(rec_abs)));
    mk_rec = mk & (isnan(rec_abs) | rec_abs <= max(0.05, 4.0 * mad_rec));

    g_clean = (nsa(mk_rec)' * vh_full(mk_rec)) / (vh_full(mk_rec)' * vh_full(mk_rec));
    C_raw = corrcoef(vh_full, nsa);
    C_cln = corrcoef(vh_full(mk_rec), nsa(mk_rec));
    rel_res_cln = norm(nsa(mk_rec)/g_clean - vh_full(mk_rec)) / norm(vh_full(mk_rec));

    freq_data(idx_f).fi = fi;
    freq_data(idx_f).freq_hz = fhz;
    freq_data(idx_f).nsa = nsa;
    freq_data(idx_f).mask_mad = mk;
    freq_data(idx_f).mask_clean = mk_rec;
    freq_data(idx_f).gain = g_clean;
    freq_data(idx_f).corr_raw = C_raw(1,2);
    freq_data(idx_f).corr_clean = C_cln(1,2);
    freq_data(idx_f).rel_res_clean = rel_res_cln;
    fprintf('[Data %5.0f Hz] Raw corr=%.4f | BadElec+MAD=%d -> +Recip=%d | Clean corr=%.5f | rel_res=%.5f | gain=%.5f\n', ...
        fhz, C_raw(1,2), sum(mk), sum(mk_rec), C_cln(1,2), rel_res_cln, g_clean);
end

% Cross-frequency dy consistency on shared clean channels
m_both = freq_data(1).mask_clean & freq_data(2).mask_clean;
dy_5k  = freq_data(1).nsa(m_both)/freq_data(1).gain - vh_full(m_both);
dy_10k = freq_data(2).nsa(m_both)/freq_data(2).gain - vh_full(m_both);
C_5_10 = corrcoef(dy_5k, dy_10k);
fprintf('[Cross-Freq] Shared clean=%d | corr(dy_5013Hz, dy_10355Hz) = %.5f\n', sum(m_both), C_5_10(1,2));

% Primary working dataset: 10355 Hz clean
mk10 = freq_data(2).mask_clean;
nsa10 = freq_data(2).nsa;
mk5  = freq_data(1).mask_clean;
nsa5  = freq_data(1).nsa;

%% 1. Task 2: Elliptical Boundary Compression / Radial Tolerance Check (Study 04)
fprintf('\n=== Task 2: Elliptical Boundary Compression Check (Study 04) ===\n');
deltas = [-0.04, -0.02, 0.00, 0.02, 0.04];
geom_sweep = struct('delta', {}, 'scale_x', {}, 'scale_y', {}, ...
    'corr_10k', {}, 'rel_res_10k', {}, 'gain_10k', {}, ...
    'corr_5k', {}, 'rel_res_5k', {}, 'gain_5k', {});

for di = 1:numel(deltas)
    d = deltas(di);
    sx = 1.0 + d;
    sy = 1.0 / sx;
    fm = fmdl_acq;
    fm.nodes(:,1) = fmdl_acq.nodes(:,1) * sx;
    fm.nodes(:,2) = fmdl_acq.nodes(:,2) * sy;
    vh_d = fwd_solve(mk_image(fm, sigma_gel)).meas;

    C10 = corrcoef(vh_d(mk10), nsa10(mk10));
    g10 = (nsa10(mk10)' * vh_d(mk10)) / (vh_d(mk10)' * vh_d(mk10));
    r10 = norm(nsa10(mk10)/g10 - vh_d(mk10)) / norm(vh_d(mk10));

    C5  = corrcoef(vh_d(mk5), nsa5(mk5));
    g5  = (nsa5(mk5)' * vh_d(mk5)) / (vh_d(mk5)' * vh_d(mk5));
    r5  = norm(nsa5(mk5)/g5 - vh_d(mk5)) / norm(vh_d(mk5));

    geom_sweep(di).delta = d;
    geom_sweep(di).scale_x = sx;
    geom_sweep(di).scale_y = sy;
    geom_sweep(di).corr_10k = C10(1,2);
    geom_sweep(di).rel_res_10k = r10;
    geom_sweep(di).gain_10k = g10;
    geom_sweep(di).corr_5k = C5(1,2);
    geom_sweep(di).rel_res_5k = r5;
    geom_sweep(di).gain_5k = g5;
    fprintf('  delta=%+.2f (sx=%.4f, sy=%.4f): 10kHz corr=%.6f rel_res=%.6f | 5kHz corr=%.6f rel_res=%.6f\n', ...
        d, sx, sy, C10(1,2), r10, C5(1,2), r5);
end

[~, best_di] = min([geom_sweep.rel_res_10k]);
best_delta = geom_sweep(best_di).delta;
fprintf('Best radial perturbation: delta = %+.2f (rel_res_10k=%.6f, corr_10k=%.6f)\n', ...
    best_delta, geom_sweep(best_di).rel_res_10k, geom_sweep(best_di).corr_10k);

% Use deformed model only if it measurably improves fit over nominal delta=0
if abs(best_delta) > 1e-6 && geom_sweep(best_di).rel_res_10k < geom_sweep(3).rel_res_10k - 1e-4
    fmdl_use = fmdl_acq;
    fmdl_use.nodes(:,1) = fmdl_acq.nodes(:,1) * geom_sweep(best_di).scale_x;
    fmdl_use.nodes(:,2) = fmdl_acq.nodes(:,2) * geom_sweep(best_di).scale_y;
    vh_use = fwd_solve(mk_image(fmdl_use, sigma_gel)).meas;
    J_use_10 = calc_jacobian(mk_image(fmdl_use, sigma_gel));
    J_use_10 = J_use_10(mk10, :);
    J_use_5  = []; % computed if needed
else
    fmdl_use = fmdl_acq;
    vh_use = vh_full;
    J_use_10 = J_hom_acq(mk10, :);
    J_use_5  = J_hom_acq(mk5, :);
end
clear J_hom_acq;

M10 = size(J_use_10, 1);
g10 = (nsa10(mk10)' * vh_use(mk10)) / (vh_use(mk10)' * vh_use(mk10));
dy10 = nsa10(mk10) / g10 - vh_use(mk10);
vh10 = vh_use(mk10);
vi10 = nsa10(mk10);

%% 2. Build Sparse Face-Neighbor Gradient Matrix L_grad on Mesh
fprintf('\n=== Building Sparse Tetrahedral Face-Neighbor L_grad ===\n');
t_lg = tic;
elems = double(fmdl_use.elems);
f1 = sort(elems(:,[1 2 3]), 2);
f2 = sort(elems(:,[1 2 4]), 2);
f3 = sort(elems(:,[1 3 4]), 2);
f4 = sort(elems(:,[2 3 4]), 2);
[fs, si] = sortrows([f1; f2; f3; f4]);
es = repmat((1:N)', 4, 1);
es = es(si);
same_f = all(fs(1:end-1,:) == fs(2:end,:), 2);
eA = es(same_f);
eB = es([false; same_f]);
ne = numel(eA);
L_grad = sparse([(1:ne)'; (1:ne)'], [eA; eB], [ones(ne,1); -ones(ne,1)], ne, N);

dz_e   = abs(centroids(eA,3) - centroids(eB,3));
dxy_e  = sqrt((centroids(eA,1) - centroids(eB,1)).^2 + (centroids(eA,2) - centroids(eB,2)).^2);
dist_e = max(1e-3, sqrt(dz_e.^2 + dxy_e.^2));
c_xy   = dxy_e ./ dist_e;
c_z    = dz_e ./ dist_e;
fprintf('L_grad built: %d interior edges x %d elems (%.2f s).\n', ne, N, toc(t_lg));

%% 3. Compute Diagonal Priors (Standard NOSER vs Volume-Consistent Sensitivity-Floored NOSER)
col_norms_10 = max(sum(J_use_10.^2, 1)', 1e-12);
R_noser_10   = col_norms_10 .^ 0.50;
s_dens_10    = sqrt(col_norms_10) ./ vols;
s_med_10     = median(s_dens_10(d_bdry >= 0.6 & centroids(:,3) >= 5.0 & centroids(:,3) <= 15.0));
R_floor_10   = vols .* (max(s_dens_10, 0.35 * s_med_10) .^ 0.50);

%% 4. Task 1: Boundary Nuisance Shell Absorption / Orthogonalization Sweep
fprintf('\n=== Task 1: Boundary Nuisance Shell Absorption Sweep (10355 Hz) ===\n');
shells_cfg = {
    'db50_de80', (d_bdry <= 0.50) | (d_elec <= 0.80);
    'db50',      (d_bdry <= 0.50);
    'db35',      (d_bdry <= 0.35);
    'de45',      (d_elec <= 0.45);
};
wb_vals = [0.10, 0.20, 0.35, 0.50, 1.00, 2.00];

shell_sweep = struct('prior', {}, 'shell', {}, 'bdry_frac', {}, 'w_bdry', {}, 'hp', {}, ...
    'BAR', {}, 'CNR_int', {}, 'min_dx', {}, 'max_dx', {}, 'pos_neg', {}, 'n_pieces', {});
ss_idx = 0;

for p_mode = 1:2
    if p_mode == 1
        pname = 'NOSER'; R_base = R_noser_10; hp_mult = 0.85;
    else
        pname = 'Floor0.35'; R_base = R_floor_10; hp_mult = 0.45;
    end
    for s = 1:size(shells_cfg, 1)
        sname = shells_cfg{s, 1};
        bshell = shells_cfg{s, 2};
        Bi = J_use_10(:, ~bshell)' ./ R_base(~bshell);
        Bb = J_use_10(:,  bshell)' ./ R_base( bshell);
        Mi = J_use_10(:, ~bshell) * Bi; Mi = 0.5 * (Mi + Mi');
        Mb = J_use_10(:,  bshell) * Bb; Mb = 0.5 * (Mb + Mb');
        for wb = wb_vals
            A_raw = Mi + (1.0 / wb) * Mb;
            hp = hp_mult * sqrt(median(diag(A_raw)));
            alpha = (A_raw + (hp^2) * eye(M10)) \ dy10;
            dx = zeros(N, 1);
            dx(~bshell) = Bi * alpha;
            dx( bshell) = (1.0 / wb) * (Bb * alpha);
            imgr_tmp = mk_image(fmdl_use, 0); imgr_tmp.elem_data = dx;
            met = analyze_phantom_recon(fmdl_use, imgr_tmp, vh10, vi10, 'Gain', g10, 'DistToBdry', d_bdry);

            ss_idx = ss_idx + 1;
            shell_sweep(ss_idx).prior = pname;
            shell_sweep(ss_idx).shell = sname;
            shell_sweep(ss_idx).bdry_frac = mean(bshell);
            shell_sweep(ss_idx).w_bdry = wb;
            shell_sweep(ss_idx).hp = hp;
            shell_sweep(ss_idx).BAR = met.boundary_interior_ratio;
            shell_sweep(ss_idx).CNR_int = met.cnr_interior;
            shell_sweep(ss_idx).min_dx = met.min_delta_sigma_int;
            shell_sweep(ss_idx).max_dx = met.max_delta_sigma_int;
            shell_sweep(ss_idx).pos_neg = met.pos_neg_energy_ratio;
            shell_sweep(ss_idx).n_pieces = met.n_pieces;
            fprintf('  %-9s %-9s (%.0f%%) wb=%4.2f | BAR=%5.3f CNR=%5.2f min=%+.4f max=%+.4f p/n=%5.1f pcs=%d\n', ...
                pname, sname, 100*mean(bshell), wb, met.boundary_interior_ratio, met.cnr_interior, ...
                met.min_delta_sigma_int, met.max_delta_sigma_int, met.pos_neg_energy_ratio, met.n_pieces);
        end
    end
end

%% 5. Task 3: Comprehensive Benchmark of Priors on 10355 Hz & 5013 Hz
fprintf('\n=== Task 3: Priors Benchmark (NOSER vs BdryAbs vs Aniso IRLS-TV + Positivity) ===\n');
J10_s = single(J_use_10);
rhs10 = J_use_10' * dy10;
int_core = (d_bdry > 0.55);

% Candidate definitions:
%   name, freq, prior_type, shell_mask, wb, hp_mult, ltv, eps_tv, bxy, bz, lpos, n_irls
method_specs = {
    '1_NOSER_10k_default_hp08', 10355, 'noser', 'none', 1.00, 0.00, 0.00, 0.005, 1.0, 1.00,  0.0, 0; % fixed hp=0.08
    '2_NOSER_10k_tuned',        10355, 'noser', 'none', 1.00, 0.85, 0.00, 0.005, 1.0, 1.00,  0.0, 0;
    '3_BdryAbs_NOSER_db50',     10355, 'noser', 'db50', 0.25, 0.85, 0.00, 0.005, 1.0, 1.00,  0.0, 0;
    '4_BdryAbs_Floor_db35',     10355, 'floor', 'db35', 0.35, 0.40, 0.00, 0.005, 1.0, 1.00,  0.0, 0;
    '5_BdryAbs_TV_zcut_noPos',  10355, 'floor', 'db35', 0.35, 0.35, 0.12, 0.005, 1.0, 0.30,  0.0, 4;
    '6_BdryAbs_TV_zcyl_Pos',    10355, 'floor', 'db35', 0.35, 0.35, 0.12, 0.005, 0.7, 1.10, 12.0, 4;
    '7_BdryAbs_db35_TV_Pos',    10355, 'floor', 'db35', 0.35, 0.35, 0.12, 0.005, 1.0, 0.30, 12.0, 4;
    '8_BdryAbs_db50_TV_Pos',    10355, 'floor', 'db50', 0.25, 0.35, 0.12, 0.005, 1.0, 0.30, 12.0, 4;
    '9_BdryAbs_de45_TV_Pos',    10355, 'floor', 'de45', 0.25, 0.35, 0.12, 0.005, 1.0, 0.30, 12.0, 4;
    '10_BdryAbs_db35_TV_Pos_5k', 5013, 'floor', 'db35', 0.35, 0.35, 0.12, 0.005, 1.0, 0.30, 12.0, 4;
};

results = struct('name', {}, 'freq_hz', {}, 'n_ch', {}, 'corr_vh_vi', {}, 'rel_fwd_res', {}, ...
    'BAR', {}, 'CNR_int', {}, 'min_dx_int', {}, 'max_dx_int', {}, 'mad_int', {}, ...
    'pos_neg', {}, 'n_pieces', {}, 'pieces', {}, 'dx', {}, 'hp', {}, 'solve_sec', {});

for mi = 1:size(method_specs, 1)
    t_m = tic;
    mname = method_specs{mi, 1};
    fhz   = method_specs{mi, 2};
    ptype = method_specs{mi, 3};
    smode = method_specs{mi, 4};
    wb    = method_specs{mi, 5};
    hpm   = method_specs{mi, 6};
    ltv   = method_specs{mi, 7};
    etv   = method_specs{mi, 8};
    bxy   = method_specs{mi, 9};
    bz    = method_specs{mi,10};
    lpos  = method_specs{mi,11};
    nirls = method_specs{mi,12};

    if fhz == 10355
        Jm = J_use_10; Jm_s = J10_s; rhs = rhs10;
        dy_m = dy10; vh_m = vh10; vi_m = vi10; g_m = g10;
        R_n = R_noser_10; R_f = R_floor_10;
    else
        Jm = J_use_5; Jm_s = single(Jm); rhs = Jm' * (nsa5(mk5)/((nsa5(mk5)'*vh_use(mk5))/(vh_use(mk5)'*vh_use(mk5))) - vh_use(mk5));
        g_m = (nsa5(mk5)' * vh_use(mk5)) / (vh_use(mk5)' * vh_use(mk5));
        dy_m = nsa5(mk5)/g_m - vh_use(mk5); vh_m = vh_use(mk5); vi_m = nsa5(mk5);
        cn5 = max(sum(Jm.^2, 1)', 1e-12);
        R_n = cn5 .^ 0.50;
        sd5 = sqrt(cn5) ./ vols;
        R_f = vols .* (max(sd5, 0.35 * median(sd5(d_bdry >= 0.6 & centroids(:,3)>=5 & centroids(:,3)<=15))) .^ 0.50);
    end
    M_cur = size(Jm, 1);

    if strcmp(ptype, 'noser'); Rb = R_n; else; Rb = R_f; end
    if strcmp(smode, 'db50')
        bshell = (d_bdry <= 0.50);
    elseif strcmp(smode, 'db35')
        bshell = (d_bdry <= 0.35);
    elseif strcmp(smode, 'de45')
        bshell = (d_elec <= 0.45);
    else
        bshell = false(N, 1);
    end
    Rb(bshell) = wb * Rb(bshell);

    % Dual initialization
    invR0 = 1.0 ./ Rb;
    B0 = Jm' .* invR0;
    A0 = Jm * B0; A0 = 0.5 * (A0 + A0');
    if hpm == 0
        hp = 0.08;
    else
        hp = hpm * sqrt(median(diag(A0)));
    end
    dx = B0 * ((A0 + (hp^2) * eye(M_cur)) \ dy_m);

    if nirls > 0
        int_edge = ~bshell(eA) & ~bshell(eB);
        s_e = 0.5 * (Rb(eA) + Rb(eB));
        geom_w = s_e .* (bxy * c_xy + bz * c_z);
        geom_w(~int_edge) = 0;
        for irls = 1:nirls
            diff_e = (L_grad * dx) ./ dist_e;
            w_tv = geom_w .* (etv ./ sqrt(diff_e.^2 + etv^2));
            w_pos = zeros(N, 1);
            if lpos > 0
                pos_int = int_core & (dx > 0.001);
                w_pos(pos_int) = lpos * Rb(pos_int) .* min(25.0, (dx(pos_int) - 0.001) / 0.010);
            end
            R_mat = spdiags((hp^2)*(Rb + w_pos), 0, N, N) + (hp^2)*ltv*(L_grad' * spdiags(w_tv, 0, ne, ne) * L_grad);
            L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
            afun = @(x) R_mat * x + double(Jm_s' * (Jm_s * single(x)));
            [dx, ~] = pcg(afun, rhs, 8e-4, 45, L_ich, L_ich', dx);
        end
        % Enforce physical conductivity bounds sigma in [0.008, 0.300] S/m
        dx(bshell)  = max(-(sigma_gel - 0.008), min(0.160, dx(bshell)));
        dx(~bshell) = max(-(sigma_gel - 0.008), dx(~bshell));
    end

    imgr_cur = mk_image(fmdl_use, 0); imgr_cur.elem_data = dx;
    met = analyze_phantom_recon(fmdl_use, imgr_cur, vh_m, vi_m, 'Gain', g_m, 'DistToBdry', d_bdry);
    t_el = toc(t_m);

    results(mi).name = mname;
    results(mi).freq_hz = fhz;
    results(mi).n_ch = M_cur;
    results(mi).corr_vh_vi = met.corr_vh_vi;
    results(mi).rel_fwd_res = met.rel_fwd_residual;
    results(mi).BAR = met.boundary_interior_ratio;
    results(mi).CNR_int = met.cnr_interior;
    results(mi).min_dx_int = met.min_delta_sigma_int;
    results(mi).max_dx_int = met.max_delta_sigma_int;
    results(mi).mad_int = met.mad_int;
    results(mi).pos_neg = met.pos_neg_energy_ratio;
    results(mi).n_pieces = met.n_pieces;
    results(mi).pieces = met.pieces;
    results(mi).dx = dx;
    results(mi).hp = hp;
    results(mi).solve_sec = t_el;

    fprintf('\n[%-25s | %.1fs] BAR=%5.3f CNR=%5.2f min=%+.4f max=%+.4f glob=[%+.3f,%+.3f] p/n=%5.1f pcs=%d\n', ...
        mname, t_el, met.boundary_interior_ratio, met.cnr_interior, met.min_delta_sigma_int, ...
        met.max_delta_sigma_int, min(dx), max(dx), met.pos_neg_energy_ratio, met.n_pieces);
    for p = 1:min(6, met.n_pieces)
        pc = met.pieces(p);
        fprintf('   piece %d: vol=%5.2f cm3 | c=(%+.2f,%+.2f,%5.2f) | z=[%5.2f,%5.2f] | dx=%+.4f\n', ...
            p, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
    end
end

%% 6. Task 4: Damped Nonlinear Gauss-Newton Check (n_iter = 2..3) on #7 (db35_TV_Pos)
fprintf('\n=== Task 4: Damped Nonlinear Gauss-Newton Check (n_iter = 1..3) ===\n');
dx_gn = results(7).dx; % iter 1 result (#7: db35, wb=0.35, hp_mult=0.35, TV zcut, Pos)
bshell_gn = (d_bdry <= 0.35);
int_edge_gn = ~bshell_gn(eA) & ~bshell_gn(eB);
step_size = 0.65;

gn_history = struct('iter', {}, 'fwd_rel_res', {}, 'fwd_corr', {}, ...
    'BAR', {}, 'CNR_int', {}, 'min_dx_int', {}, 'max_dx_int', {}, 'pos_neg', {}, 'n_pieces', {}, 'pieces', {}, 'dx', {});

% Iter 1 forward verification
img_gn = mk_image(fmdl_use, max(0.008, min(0.35, sigma_gel + dx_gn)));
v_gn1 = fwd_solve(img_gn).meas;
C_gn1 = corrcoef(v_gn1(mk10), vi10/g10);
res_gn1 = norm(vi10/g10 - v_gn1(mk10)) / norm(vh10);
imgr_gn1 = mk_image(fmdl_use, 0); imgr_gn1.elem_data = dx_gn;
met_gn1 = analyze_phantom_recon(fmdl_use, imgr_gn1, vh10, vi10, 'Gain', g10, 'DistToBdry', d_bdry);
gn_history(1) = struct('iter', 1, 'fwd_rel_res', res_gn1, 'fwd_corr', C_gn1(1,2), ...
    'BAR', met_gn1.boundary_interior_ratio, 'CNR_int', met_gn1.cnr_interior, ...
    'min_dx_int', met_gn1.min_delta_sigma_int, 'max_dx_int', met_gn1.max_delta_sigma_int, ...
    'pos_neg', met_gn1.pos_neg_energy_ratio, 'n_pieces', met_gn1.n_pieces, 'pieces', met_gn1.pieces, 'dx', dx_gn);
fprintf('  GN Iter 1 (linear): fwd_rel_res=%.5f corr=%.5f | BAR=%5.3f CNR=%5.2f min=%+.4f p/n=%4.1f pcs=%d\n', ...
    res_gn1, C_gn1(1,2), met_gn1.boundary_interior_ratio, met_gn1.cnr_interior, met_gn1.min_delta_sigma_int, met_gn1.pos_neg_energy_ratio, met_gn1.n_pieces);

v_cur = v_gn1(mk10);
eidors_cache('clear_all');
for gn_it = 2:3
    t_gn = tic;
    J_cur_full = calc_jacobian(img_gn);
    J_cur = J_cur_full(mk10, :);
    clear J_cur_full;
    eidors_cache('clear_all');
    J_cur_s = single(J_cur);
    res_cur = vi10 / g10 - v_cur;

    cn_c = max(sum(J_cur.^2, 1)', 1e-12);
    sd_c = sqrt(cn_c) ./ vols;
    sm_c = median(sd_c(d_bdry >= 0.6 & centroids(:,3)>=5 & centroids(:,3)<=15));
    Rb_c = vols .* (max(sd_c, 0.35 * sm_c) .^ 0.50);
    Rb_c(bshell_gn) = 0.35 * Rb_c(bshell_gn);

    invR_c = 1.0 ./ Rb_c;
    A_c_diag = sum(J_cur .* (J_cur .* invR_c'), 2);
    hp_c = 0.35 * sqrt(median(A_c_diag));

    s_ec = 0.5 * (Rb_c(eA) + Rb_c(eB));
    gw_c = s_ec .* (1.0*c_xy + 0.30*c_z); gw_c(~int_edge_gn) = 0;

    ddx = zeros(N, 1);
    dx_trial = dx_gn;
    for irls = 1:4
        diff_e = (L_grad * dx_trial) ./ dist_e;
        w_tv = gw_c .* (0.005 ./ sqrt(diff_e.^2 + 0.005^2));
        w_pos = zeros(N, 1);
        pos_int = int_core & (dx_trial > 0.001);
        w_pos(pos_int) = 12.0 * Rb_c(pos_int) .* min(25.0, (dx_trial(pos_int) - 0.001) / 0.010);
        R_mat = spdiags((hp_c^2)*(Rb_c + w_pos), 0, N, N) + (hp_c^2)*0.12*(L_grad' * spdiags(w_tv, 0, ne, ne) * L_grad);
        L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
        rhs_gn = J_cur' * res_cur - R_mat * dx_gn;
        afun_gn = @(x) R_mat * x + double(J_cur_s' * (J_cur_s * single(x)));
        [ddx, ~] = pcg(afun_gn, rhs_gn, 1e-3, 40, L_ich, L_ich', ddx);
        dx_trial = max(-(sigma_gel - 0.008), min(0.16, dx_gn + step_size * ddx));
    end
    dx_gn = dx_trial;
    img_gn = mk_image(fmdl_use, max(0.008, min(0.35, sigma_gel + dx_gn)));
    v_next = fwd_solve(img_gn).meas;
    v_cur = v_next(mk10);
    C_gn = corrcoef(v_cur, vi10/g10);
    res_gn = norm(vi10/g10 - v_cur) / norm(vh10);

    imgr_gn = mk_image(fmdl_use, 0); imgr_gn.elem_data = dx_gn;
    met_gn = analyze_phantom_recon(fmdl_use, imgr_gn, vh10, vi10, 'Gain', g10, 'DistToBdry', d_bdry);
    gn_history(gn_it) = struct('iter', gn_it, 'fwd_rel_res', res_gn, 'fwd_corr', C_gn(1,2), ...
        'BAR', met_gn.boundary_interior_ratio, 'CNR_int', met_gn.cnr_interior, ...
        'min_dx_int', met_gn.min_delta_sigma_int, 'max_dx_int', met_gn.max_delta_sigma_int, ...
        'pos_neg', met_gn.pos_neg_energy_ratio, 'n_pieces', met_gn.n_pieces, 'pieces', met_gn.pieces, 'dx', dx_gn);
    fprintf('  GN Iter %d (%.1fs): fwd_rel_res=%.5f corr=%.5f | BAR=%5.3f CNR=%5.2f min=%+.4f max=%+.4f p/n=%4.1f pcs=%d\n', ...
        gn_it, toc(t_gn), res_gn, C_gn(1,2), met_gn.boundary_interior_ratio, met_gn.cnr_interior, ...
        met_gn.min_delta_sigma_int, met_gn.max_delta_sigma_int, met_gn.pos_neg_energy_ratio, met_gn.n_pieces);
    for p = 1:min(6, met_gn.n_pieces)
        pc = met_gn.pieces(p);
        fprintf('     piece %d: vol=%5.2f | c=(%+.2f,%+.2f,%5.2f) | z=[%5.2f,%5.2f] | dx=%+.4f\n', ...
            p, pc.vol_cm3, pc.centroid(1), pc.centroid(2), pc.centroid(3), pc.z_min, pc.z_max, pc.mean_dx);
    end
end

% Add GN2/GN3 to results table
for gi = 2:numel(gn_history)
    mi = numel(results) + 1;
    gh = gn_history(gi);
    results(mi).name = sprintf('11_GN%d_db35_TV_Pos', gh.iter);
    results(mi).freq_hz = 10355;
    results(mi).n_ch = M10;
    results(mi).corr_vh_vi = gh.fwd_corr;
    results(mi).rel_fwd_res = gh.fwd_rel_res;
    results(mi).BAR = gh.BAR;
    results(mi).CNR_int = gh.CNR_int;
    results(mi).min_dx_int = gh.min_dx_int;
    results(mi).max_dx_int = gh.max_dx_int;
    results(mi).mad_int = NaN;
    results(mi).pos_neg = gh.pos_neg;
    results(mi).n_pieces = gh.n_pieces;
    results(mi).pieces = gh.pieces;
    results(mi).dx = gh.dx;
    results(mi).hp = NaN;
    results(mi).solve_sec = NaN;
end

%% 7. Select Best Track 4 Candidate (Balance CNR_int, pos_neg, BAR, and distinct bone pieces >= 3)
% Prefer candidate with n_pieces >= 3, strong CNR_int, high p/n, reasonable BAR, and physical min_dx
cand_ids = [7, 8, 9, numel(results)-1, numel(results)];
best_score = -inf;
best_idx = 7;
for cid = cand_ids
    r = results(cid);
    piece_bonus = min(r.n_pieces, 5) * 1.5;
    if r.n_pieces < 3; piece_bonus = -50; end
    bar_pen = 0.35 * max(0, r.BAR - 2.0);
    sc = r.CNR_int + 0.15 * min(r.pos_neg, 60) + piece_bonus - bar_pen;
    fprintf('  Selection Score [%-25s]: score=%.2f (CNR=%.2f, p/n=%.1f, BAR=%.2f, pcs=%d)\n', ...
        r.name, sc, r.CNR_int, r.pos_neg, r.BAR, r.n_pieces);
    if sc > best_score
        best_score = sc;
        best_idx = cid;
    end
end
best_res = results(best_idx);
fprintf('\n>>> SELECTED BEST TRACK 4: %s (CNR=%.2f, BAR=%.3f, p/n=%.1f, n_pieces=%d) <<<\n', ...
    best_res.name, best_res.CNR_int, best_res.BAR, best_res.pos_neg, best_res.n_pieces);

imgr_best = mk_image(fmdl_use, 0);
imgr_best.elem_data = best_res.dx;
imgr_best.abs_elem_data = max(0.005, sigma_gel + best_res.dx);
metrics_best = analyze_phantom_recon(fmdl_use, imgr_best, vh10, vi10, 'Gain', g10, 'DistToBdry', d_bdry);

%% 8. Save track4_summary.csv & best_track4.mat
csv_path = fullfile(track_dir, 'track4_summary.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'method,freq_hz,n_ch,corr_vh_vi,rel_fwd_res,BAR,CNR_int,min_dx_int,max_dx_int,pos_neg_ratio,n_pieces,solve_sec\n');
for i = 1:numel(results)
    r = results(i);
    fprintf(fid, '%s,%.0f,%d,%.5f,%.5f,%.4f,%.3f,%.5f,%.5f,%.2f,%d,%.2f\n', ...
        r.name, r.freq_hz, r.n_ch, r.corr_vh_vi, r.rel_fwd_res, r.BAR, r.CNR_int, ...
        r.min_dx_int, r.max_dx_int, r.pos_neg, r.n_pieces, r.solve_sec);
end
fclose(fid);

shell_csv_path = fullfile(track_dir, 'track4_shell_sweep.csv');
fid_s = fopen(shell_csv_path, 'w');
fprintf(fid_s, 'prior,shell,bdry_frac,w_bdry,hp,BAR,CNR_int,min_dx,max_dx,pos_neg_ratio,n_pieces\n');
for i = 1:numel(shell_sweep)
    s = shell_sweep(i);
    fprintf(fid_s, '%s,%s,%.4f,%.2f,%.5f,%.4f,%.3f,%.5f,%.5f,%.2f,%d\n', ...
        s.prior, s.shell, s.bdry_frac, s.w_bdry, s.hp, s.BAR, s.CNR_int, ...
        s.min_dx, s.max_dx, s.pos_neg, s.n_pieces);
end
fclose(fid_s);

%% 9. Plot track4_priors_comparison.png (Y = -0.5, 0, +0.5 cm Coronal XZ + Connected Piece 3D Map)
fprintf('[Track 4] Generating track4_priors_comparison.png...\n');
gx = linspace(-4.8, 4.8, 140);
gz = linspace(2.0, 18.0, 180);
[Xg, Zg] = meshgrid(gx, gz);
a_xz = 5.0 - (Zg / 20.0) * 2.0;
b_xz = 4.25 - (Zg / 20.0) * 2.0;

comp_dxs   = {results(2).dx, results(4).dx, best_res.dx};
comp_names = {'(a) Standard NOSER (10.4 kHz)', '(b) Boundary-Absorbed (db<=0.35)', ['(c) Best Track 4: ' strrep(best_res.name, '_', ' ')]};
y_slices   = [-0.5, 0.0, 0.5];

fig_comp = figure('Position', [40, 40, 1750, 960], 'Color', 'w', 'Visible', 'off');
for row = 1:3
    F_s = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), sigma_gel + comp_dxs{row}, 'linear', 'nearest');
    for col = 1:3
        yv = y_slices(col);
        in_arm = (Xg ./ a_xz).^2 + (yv ./ b_xz).^2 <= 1.0;
        Vs = F_s(Xg, yv * ones(size(Xg)), Zg);
        Vs(~in_arm) = NaN;
        subplot(3, 4, (row-1)*4 + col);
        imagesc(gx, gz, Vs); set(gca, 'YDir', 'normal');
        colormap(gca, 'turbo'); caxis([0.03, 0.19]);
        axis equal tight; xlim([-4.6, 4.6]); ylim([2.0, 18.0]);
        if row == 1
            title(sprintf('Coronal Y = %+.1f cm', yv), 'FontWeight', 'bold', 'FontSize', 10);
        end
        if col == 1
            ylabel({comp_names{row}, 'Z (cm)'}, 'FontWeight', 'bold', 'FontSize', 9);
        end
        if row == 3; xlabel('X (cm)'); end
        if col == 3; cb = colorbar; cb.Label.String = '\sigma (S/m)'; end
    end
end

% Column 4 (spanning rows 1..3): Connected Piece 3D Map for Best Track 4
ax3d = subplot(3, 4, [4, 8, 12]);
hold(ax3d, 'on');
patch('Faces', fmdl_use.boundary, 'Vertices', fmdl_use.nodes, ...
    'FaceColor', [0.88, 0.90, 0.95], 'FaceAlpha', 0.10, ...
    'EdgeColor', [0.65, 0.70, 0.78], 'EdgeAlpha', 0.05, 'Parent', ax3d);

dx_b = best_res.dx;
int_mask = (d_bdry >= 0.6) & (centroids(:,3) >= 3.0) & (centroids(:,3) <= 17.0);
min_int = min(dx_b(int_mask));
seg_idx = find(int_mask & (dx_b < 0.35 * min_int));
sub_elems = double(fmdl_use.elems(seg_idx, :));
ns = size(sub_elems, 1);
S_adj = sparse(repmat((1:ns)', 4, 1), sub_elems(:), 1, ns, size(fmdl_use.nodes, 1));
Adj = (S_adj * S_adj') > 0;
Adj = Adj - diag(diag(Adj));
comp = conncomp(graph(Adj));
uc = unique(comp);

% Sort valid pieces (>= 25 elems) by volume descending
piece_cols = lines(max(6, numel(uc)));
valid_k = []; valid_vol = [];
for k = 1:numel(uc)
    loc = (comp == uc(k));
    if sum(loc) >= 25
        valid_k(end+1) = uc(k); %#ok<AGROW>
        valid_vol(end+1) = sum(vols(seg_idx(loc))); %#ok<AGROW>
    end
end
[~, p_ord] = sort(valid_vol, 'descend');
valid_k = valid_k(p_ord);

for pk = 1:numel(valid_k)
    e_ids = seg_idx(comp == valid_k(pk));
    col_p = piece_cols(mod(pk-1, size(piece_cols,1))+1, :);
    pts_p = centroids(e_ids, :);
    scatter3(ax3d, pts_p(:,1), pts_p(:,2), pts_p(:,3), 10, col_p, 'filled', ...
        'MarkerFaceAlpha', 0.65, 'DisplayName', sprintf('Piece %d (%.1f cm^3)', pk, valid_vol(p_ord(pk))));
    pc = metrics_best.pieces(pk);
    text(ax3d, pc.centroid(1), pc.centroid(2), pc.z_max + 0.5, sprintf('P%d', pk), ...
        'FontWeight', 'bold', 'FontSize', 9, 'Color', col_p*0.7);
end
z_rings = [5.05, 8.37, 11.68, 15.00]; th_c = linspace(0, 2*pi, 60);
for zr = z_rings
    ar = 5.0 - (zr/20)*2.0; br = 4.25 - (zr/20)*2.0;
    plot3(ax3d, ar*cos(th_c), br*sin(th_c), zr*ones(size(th_c)), 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
end
grid(ax3d, 'on'); box(ax3d, 'on'); axis(ax3d, 'equal');
xlim(ax3d, [-5.5, 5.5]); ylim(ax3d, [-4.5, 4.5]); zlim(ax3d, [0, 20]);
xlabel(ax3d, 'X (cm)'); ylabel(ax3d, 'Y (cm)'); zlabel(ax3d, 'Z (cm)');
title(ax3d, {sprintf('3D Connected Bone Pieces (N = %d)', metrics_best.n_pieces), ...
    sprintf('CNR=%.1f | p/n=%.1f | BAR=%.2f', metrics_best.cnr_interior, metrics_best.pos_neg_energy_ratio, metrics_best.boundary_interior_ratio)}, ...
    'FontWeight', 'bold', 'FontSize', 10);
view(ax3d, [-32, 22]);
legend(ax3d, 'Location', 'southoutside', 'FontSize', 8);

sgtitle('\bf Track 4: Boundary Decoupling & Edge-Preserving Anisotropic IRLS-TV Comparison', 'FontSize', 13);
exportgraphics(fig_comp, fullfile(track_dir, 'track4_priors_comparison.png'), 'Resolution', 250);
close(fig_comp);

%% 10. Render 6 Standard PNGs into best_figures/
best_fig_dir = fullfile(track_dir, 'best_figures');
if ~exist(best_fig_dir, 'dir'); mkdir(best_fig_dir); end
fprintf('[Track 4] Rendering 6 standard figures to %s...\n', best_fig_dir);
render_measurement_recon_figures(fmdl_use, imgI_gt_acq, imgr_best, vh10, vi10 / g10, ...
    best_fig_dir, 'track4_best', ...
    'BkgSigma', sigma_gel, ...
    'TagTitle', sprintf('Track 4 (%s, 10355 Hz)', strrep(best_res.name, '_', ' ')));

%% 11. Save best_track4.mat (compact, without J_hom_acq)
results_lite = rmfield(results, 'dx');
save(fullfile(track_dir, 'best_track4.mat'), ...
    'imgr_best', 'metrics_best', 'best_res', 'best_delta', 'geom_sweep', ...
    'shell_sweep', 'results_lite', 'gn_history', 'freq_data', ...
    'sigma_gel', 'mk10', 'mk5', 'g10', '-v7.3');

fprintf('\n[Track 4] Completed successfully in %.1f s!\n', toc(t_script));
