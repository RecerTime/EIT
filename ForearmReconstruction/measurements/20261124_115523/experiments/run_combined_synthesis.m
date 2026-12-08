% RUN_COMBINED_SYNTHESIS Evaluate synergies of Tracks 1, 2, 3, and 4 on 20261124_115523
% Combining:
%   - Track 1: hf_avg (5013+10355 Hz), auto_corr bad-electrode detection + 3.5*MAD pruning, global vs fit_loggain
%   - Track 2: Antisymmetric phase de-skewing & SNR-weighted complex permittivity (delta_eps_r)
%   - Track 3: Narrow-band fd34 (5013 -> 10355 Hz) interior bone support soft-prior
%   - Track 4: Volume-consistent sensitivity-floored NOSER + boundary shell decoupling
%              + anisotropic IRLS-TV + positivity penalty + damped nonlinear Gauss-Newton (GN3)

clear; clc; close all;
maxNumCompThreads(4);

exp_dir = fileparts(mfilename('fullpath'));
forearm_root = fileparts(fileparts(fileparts(exp_dir)));
repo_root = fileparts(forearm_root);
addpath(fullfile(forearm_root, 'functions'));
run(fullfile(repo_root, 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m'));

load(fullfile(exp_dir, 'shared_acq_forward.mat'), ...
    'fmdl_acq', 'imgH_acq', 'imgI_gt_acq', 'vh_hom_acq', 'J_hom_acq', ...
    'raw_meas', 'centroids', 'vols', 'd_bdry', 'd_elec', 'sigma_gel');

out_dir = fullfile(exp_dir, '05_combined_synthesis');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

vh_all  = vh_hom_acq.meas;
M_all   = numel(vh_all);
N_elems = size(fmdl_acq.elems, 1);
src = raw_meas.src_elec; snk = raw_meas.snk_elec;
mp  = raw_meas.meas_pos_elec; mn = raw_meas.meas_neg_elec;
elecs = [src, snk, mp, mn];

%% 1. Track 1 Preprocessing: hf_avg + Auto (bad_ref | bad_corr) + 3.5*MAD + global/lg64
vns_3 = (raw_meas.amp(:,3) ./ raw_meas.ref(:,3)) .* cosd(raw_meas.phase_diff(:,3));
vns_4 = (raw_meas.amp(:,4) ./ raw_meas.ref(:,4)) .* cosd(raw_meas.phase_diff(:,4));
vns_hf = 0.5 * (vns_3 + vns_4);

% Drive ref outliers (use 10355 Hz ref)
drv_med_ref = zeros(64, 1);
for e = 1:64
    de_mask = (src == e) | (snk == e);
    drv_med_ref(e) = median(raw_meas.ref(de_mask, 4));
end
bad_ref = drv_med_ref > (2.0 * median(drv_med_ref));

good_ref_mask = ~any(ismember(elecs, find(bad_ref)), 2);
g0 = (vns_hf(good_ref_mask)' * vh_all(good_ref_mask)) / max(1e-30, vh_all(good_ref_mask)' * vh_all(good_ref_mask));
corr_e = ones(64, 1);
for e = 1:64
    if bad_ref(e); corr_e(e) = 0; continue; end
    em = good_ref_mask & any(elecs == e, 2);
    if sum(em) >= 5
        C = corrcoef(vh_all(em), vns_hf(em) / g0);
        corr_e(e) = C(1, 2);
    end
end
bad_elecs_t1 = find(bad_ref | (corr_e < 0.80));
fprintf('Track 1 Auto bad_elecs (%d): [%s]\n', numel(bad_elecs_t1), num2str(bad_elecs_t1(:)'));

% Match Track 1 mask construction (single 3.5*MAD pass from 10kHz vns residual)
m_t1_e = ~any(ismember(elecs, bad_elecs_t1), 2);
gk1 = (vns_4(m_t1_e)' * vh_all(m_t1_e)) / max(1e-30, vh_all(m_t1_e)' * vh_all(m_t1_e));
res1 = (vns_4 / gk1 - vh_all) / max(1e-12, median(abs(vh_all(m_t1_e))));
mad1 = 1.4826 * median(abs(res1(m_t1_e) - median(res1(m_t1_e))));
m_t1 = m_t1_e & (abs(res1) <= 3.5 * max(1e-12, mad1));

g_t1 = (vns_hf(m_t1)' * vh_all(m_t1)) / max(1e-30, vh_all(m_t1)' * vh_all(m_t1));
v_t1_glob = vns_hf / g_t1;
[v_t1_lg64, ~, ~] = fit_loggain(vns_hf, vh_all, src, snk, mp, mn, m_t1, false, 2.0);

C1g = corrcoef(vh_all(m_t1), v_t1_glob(m_t1));
C1l = corrcoef(vh_all(m_t1), v_t1_lg64(m_t1));
fprintf('T1 Mask M=%d | glob corr=%.5f, res=%.4f | lg64 corr=%.5f, res=%.4f\n', ...
    sum(m_t1), C1g(1,2), norm(v_t1_glob(m_t1)-vh_all(m_t1))/norm(vh_all(m_t1)), ...
    C1l(1,2), norm(v_t1_lg64(m_t1)-vh_all(m_t1))/norm(vh_all(m_t1)));

% Also Track 4 mask: [26, 30, 41, 42] + residual-trimmed MAD + complex outlier trim (M~1406)
vc3 = (raw_meas.amp(:,3) ./ raw_meas.ref(:,3)) .* exp(1i * deg2rad(raw_meas.phase_diff(:,3)));
vc4 = (raw_meas.amp(:,4) ./ raw_meas.ref(:,4)) .* exp(1i * deg2rad(raw_meas.phase_diff(:,4)));
m_4bad = ~any(ismember(elecs, [26, 30, 41, 42]), 2);
g3_0 = (vh_all(m_4bad)' * vc3(m_4bad)) / max(1e-30, vh_all(m_4bad)' * vh_all(m_4bad));
g4_0 = (vh_all(m_4bad)' * vc4(m_4bad)) / max(1e-30, vh_all(m_4bad)' * vh_all(m_4bad));
vc3_0 = vc3 / g3_0; vc4_0 = vc4 / g4_0;
m_t4 = m_4bad & (abs(real(vc3_0) - vh_all) < 0.25) & (abs(real(vc4_0) - vh_all) < 0.25) & ...
       (abs(imag(vc3_0)) < 0.15) & (abs(imag(vc4_0)) < 0.15);
g_t4 = (vns_hf(m_t4)' * vh_all(m_t4)) / max(1e-30, vh_all(m_t4)' * vh_all(m_t4));
v_t4_glob = vns_hf / g_t4;
C4g = corrcoef(vh_all(m_t4), v_t4_glob(m_t4));
fprintf('T4 Mask M=%d | glob corr=%.5f, res=%.4f\n', ...
    sum(m_t4), C4g(1,2), norm(v_t4_glob(m_t4)-vh_all(m_t4))/norm(vh_all(m_t4)));

%% 2. Track 2 Permittivity (10.355 kHz De-skewed Complex Im + Track 2 shell_w + w_im_snr)
gc4_t1 = (vh_all(m_t1)' * vc4(m_t1)) / max(1e-30, vh_all(m_t1)' * vh_all(m_t1));
vc4_cal = vc4 / gc4_t1;
[im_dsk4, vc4_dsk, rec_before, rec_after] = deskew_antisymmetric_complex(vc4_cal, vh_all, elecs, m_t1);
fprintf('Track 2 Im(10355 Hz) reciprocity on T1 mask: before=%.3f -> after=%.3f\n', rec_before, rec_after);

vh_m1 = vh_all(m_t1);
J_m1  = J_hom_acq(m_t1, :);
shell_w = 1.0 + 4.0 * exp(-(d_bdry / 0.50).^2) + 2.0 * exp(-(d_elec / 0.65).^2);

% Huber & SNR weights (matching Track 2)
opts_init = struct('freq', raw_meas.freqs(4), 'hp', 0.10, 'd0_cache', shell_w);
imgr_init = forearm_complex_fast_solver(vh_m1, vc4_cal(m_t1), J_m1, fmdl_acq, opts_init);
rf = abs((vc4_cal(m_t1) - vh_m1) - J_m1 * imgr_init.delta_gamma);
sm = max(1e-4, 1.4826 * median(rf));
w_huber_t1 = min(1.0, (1.5 * sm) ./ max(rf, 1e-12));
w_huber_t1 = w_huber_t1 / mean(w_huber_t1);

w_im_snr = w_huber_t1 .* (abs(vh_m1).^2 ./ (abs(vh_m1).^2 + 0.03^2));
w_im_snr = w_im_snr / mean(w_im_snr);

opts_eps = struct('freq', raw_meas.freqs(4), 'hp', 0.10, 'd0_cache', shell_w, 'weights', w_im_snr);
[imgr_c_eps, ~, ~] = forearm_complex_fast_solver(vh_m1, vh_m1 + 1i * im_dsk4(m_t1), J_m1, fmdl_acq, opts_eps);
delta_eps_best = imgr_c_eps.delta_eps_r;
fprintf('Track 2 delta_eps_r interior range: [%.2f, %.2f]\n', ...
    min(delta_eps_best(d_bdry >= 0.6)), max(delta_eps_best(d_bdry >= 0.6)));
clear imgr_init J_m1;

%% 3. Build Track 4 Face-Neighbor Gradient Operator & Edge Geometry
fprintf('Building sparse face-neighbor gradient operator L_grad...\n');
t_lg = tic;
elems = double(fmdl_acq.elems);
f1 = sort(elems(:,[1 2 3]), 2);
f2 = sort(elems(:,[1 2 4]), 2);
f3 = sort(elems(:,[1 3 4]), 2);
f4 = sort(elems(:,[2 3 4]), 2);
[fs, si] = sortrows([f1; f2; f3; f4]);
es = repmat((1:N_elems)', 4, 1);
es = es(si);
same_f = all(fs(1:end-1,:) == fs(2:end,:), 2);
eA = es(same_f);
eB = es([false; same_f]);
ne = numel(eA);
L_grad = sparse([(1:ne)'; (1:ne)'], [eA; eB], [ones(ne,1); -ones(ne,1)], ne, N_elems);

dz_e   = abs(centroids(eA,3) - centroids(eB,3));
dxy_e  = sqrt((centroids(eA,1) - centroids(eB,1)).^2 + (centroids(eA,2) - centroids(eB,2)).^2);
dist_e = max(1e-3, sqrt(dz_e.^2 + dxy_e.^2));
c_xy   = dxy_e ./ dist_e;
c_z    = dz_e ./ dist_e;
fprintf('  Built L_grad (%d edges x %d elems) in %.2f s\n', ne, N_elems, toc(t_lg));

%% 4. Precompute Track 3 Narrow-Band fd34 Support Vector on m_t1
th3 = 0.5 * angle(sum((abs(vh_m1).^2) .* (vc3(m_t1).^2)));
th4 = 0.5 * angle(sum((abs(vh_m1).^2) .* (vc4(m_t1).^2)));
v3a = real(vc3 * exp(-1i*th3)); C3 = corrcoef(v3a(m_t1), vh_m1); if C3(1,2) < 0; v3a = -v3a; end
v4a = real(vc4 * exp(-1i*th4)); C4 = corrcoef(v4a(m_t1), vh_m1); if C4(1,2) < 0; v4a = -v4a; end
a34 = (v3a(m_t1)' * v4a(m_t1)) / max(1e-30, (v3a(m_t1)' * v3a(m_t1)));
dv_fd34 = v4a(m_t1) - a34 * v3a(m_t1);
w_fd = min(1.0, (abs(vh_m1) / max(1e-6, median(abs(vh_m1)))).^2);
reg_fd = ones(N_elems, 1); reg_fd(d_bdry <= 0.45) = 3.5;
J_fd = J_hom_acq(m_t1, :);
Jw_fd = bsxfun(@times, J_fd, sqrt(w_fd));
[imgr_fd34, ~, ~] = forearm_fast_solver(zeros(sum(m_t1),1), sqrt(w_fd) .* dv_fd34, Jw_fd, fmdl_acq, ...
    struct('hp', 0.15, 'prior', 'tikhonov', 'reg_weight', reg_fd));
fd_support = max(0, -imgr_fd34.elem_data);
fd_support(d_bdry <= 0.45) = 0;
if max(fd_support) > 0; fd_support = fd_support / max(fd_support); end
clear J_fd Jw_fd;

%% 5. Benchmark 6 Combined Candidates (Track 1/2/3/4 Synergies)
edge_geom = struct('L_grad', L_grad, 'eA', eA, 'eB', eB, 'ne', ne, ...
    'dist_e', dist_e, 'c_xy', c_xy, 'c_z', c_z);

configs_to_test = {
    struct('name', 'C1_T1_glob_db35_GN3',      'mask', m_t1, 'v_cal', v_t1_glob, 'db', 0.35, 'wb', 0.35, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 3, 'fd_w', 0.00, 'huber', false), ...
    struct('name', 'C2_T1_lg64_db35_GN3',      'mask', m_t1, 'v_cal', v_t1_lg64, 'db', 0.35, 'wb', 0.35, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 3, 'fd_w', 0.00, 'huber', false), ...
    struct('name', 'C3_T4_glob_db35_GN3',      'mask', m_t4, 'v_cal', v_t4_glob, 'db', 0.35, 'wb', 0.35, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 3, 'fd_w', 0.00, 'huber', false), ...
    struct('name', 'C4_T1_glob_db50_Lin',      'mask', m_t1, 'v_cal', v_t1_glob, 'db', 0.50, 'wb', 0.25, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 1, 'fd_w', 0.00, 'huber', false), ...
    struct('name', 'C5_T1_glob_db35_fd34_GN3', 'mask', m_t1, 'v_cal', v_t1_glob, 'db', 0.35, 'wb', 0.35, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 3, 'fd_w', 0.35, 'huber', false), ...
    struct('name', 'C6_T1_glob_Huber_GN3',     'mask', m_t1, 'v_cal', v_t1_glob, 'db', 0.35, 'wb', 0.35, 'hpm', 0.35, 'ltv', 0.12, 'etv', 0.005, 'bxy', 1.0, 'bz', 0.30, 'lpos', 12.0, 'n_gn', 3, 'fd_w', 0.00, 'huber', true), ...
};

fprintf('\n%-24s | %5s | %7s | %7s | %6s | %7s | %7s | %7s | %7s | %6s\n', ...
    'Candidate', 'M', 'corr', 'rel_res', 'BAR', 'CNR_int', 'pos/neg', 'min_dx', 'max_dx', 'pieces');
fprintf('%s\n', repmat('-', 1, 108));

cand_names = cell(1, numel(configs_to_test));
cand_res   = struct();

for ci = 1:numel(configs_to_test)
    cfg = configs_to_test{ci};
    [imgr_out, gn_hist] = solve_track4_combined( ...
        fmdl_acq, vh_all, J_hom_acq, cfg.v_cal, cfg.mask, ...
        edge_geom, centroids, vols, d_bdry, sigma_gel, cfg, fd_support);

    met = analyze_phantom_recon(fmdl_acq, imgr_out, vh_all(cfg.mask), cfg.v_cal(cfg.mask), 'DistToBdry', d_bdry);
    met.nl_corr = gn_hist.fwd_corr(end);
    met.nl_res  = gn_hist.fwd_rel_res(end);

    fprintf('%-24s | %5d | %7.5f | %7.4f | %6.3f | %7.2f | %7.2f | %+7.4f | %+7.4f | %6d\n', ...
        cfg.name, sum(cfg.mask), met.nl_corr, met.nl_res, met.boundary_interior_ratio, ...
        met.cnr_interior, met.pos_neg_energy_ratio, met.min_delta_sigma_int, met.max_delta_sigma_int, met.n_pieces);
    for pi = 1:min(6, met.n_pieces)
        p = met.pieces(pi);
        fprintf('    Piece #%d: %4d elems, %6.2f cm3, cent=(%+.2f,%+.2f,%5.2f), z=[%4.2f,%5.2f], mean=%+.4f\n', ...
            pi, p.elems, p.vol_cm3, p.centroid(1), p.centroid(2), p.centroid(3), p.z_min, p.z_max, p.mean_dx);
    end
    cand_names{ci} = cfg.name;
    cand_res.(cfg.name) = struct('imgr', imgr_out, 'metrics', met, 'gn_hist', gn_hist, 'cfg', cfg);
end

save(fullfile(out_dir, 'combined_candidates.mat'), 'cand_res', 'cand_names', 'delta_eps_best', 'm_t1', 'm_t4', 'v_t1_glob', 'v_t1_lg64', 'v_t4_glob', '-v7.3');

%% 6. Write CSV Summary
csv_out = fullfile(out_dir, 'combined_summary.csv');
fid = fopen(csv_out, 'w');
fprintf(fid, 'candidate,M,nl_corr,nl_rel_res,BAR,CNR_int,pos_neg_ratio,min_dx_int,max_dx_int,n_pieces\n');
for ci = 1:numel(cand_names)
    cn = cand_names{ci};
    m = cand_res.(cn).metrics;
    fprintf(fid, '%s,%d,%.5f,%.5f,%.4f,%.3f,%.2f,%.5f,%.5f,%d\n', ...
        cn, sum(cand_res.(cn).cfg.mask), m.nl_corr, m.nl_res, m.boundary_interior_ratio, ...
        m.cnr_interior, m.pos_neg_energy_ratio, m.min_delta_sigma_int, m.max_delta_sigma_int, m.n_pieces);
end
fclose(fid);

%% 7. Plot Comparison Figure Across All 6 Candidates
fig = figure('Position', [30, 30, 1850, 920], 'Color', 'w', 'Visible', 'off');
gx = linspace(-5.0, 5.0, 150); gz = linspace(1.5, 18.5, 210);
[Xg, Zg] = meshgrid(gx, gz);
a_g = 5.0 - (Zg/20.0)*2.0; b_g = 4.25 - (Zg/20.0)*2.0;
in_xz = (Xg ./ a_g).^2 <= 1.0;

gxx = linspace(-5.0, 5.0, 120); gyy = linspace(-4.2, 4.2, 100);
[Xxy, Yxy] = meshgrid(gxx, gyy);
in_xy = (Xxy / 4.0).^2 + (Yxy / 3.25).^2 <= 1.0;

for ci = 1:numel(cand_names)
    cname = cand_names{ci};
    cr = cand_res.(cname);
    abs_sig = sigma_gel + cr.imgr.elem_data;
    F = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), abs_sig, 'linear', 'nearest');

    % Row 1: Coronal Y = 0
    V0 = F(Xg, zeros(size(Xg)), Zg); V0(~in_xz) = NaN;
    subplot(3, numel(cand_names), ci);
    imagesc(gx, gz, V0); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); caxis([0.02, 0.17]);
    axis equal tight; title(strrep(cname, '_', ' '), 'FontSize', 9, 'FontWeight', 'bold');
    if ci == 1; ylabel('Coronal Y=0 | Z (cm)', 'FontWeight', 'bold'); end

    % Row 2: Axial Z = 10
    Vxy = F(Xxy, Yxy, 10.0 * ones(size(Xxy))); Vxy(~in_xy) = NaN;
    subplot(3, numel(cand_names), ci + numel(cand_names));
    imagesc(gxx, gyy, Vxy); set(gca, 'YDir', 'normal'); colormap(gca, 'turbo'); caxis([0.02, 0.17]);
    axis equal tight;
    title(sprintf('CNR=%.2f | BAR=%.2f | p/n=%.1f | N=%d', ...
        cr.metrics.cnr_interior, cr.metrics.boundary_interior_ratio, cr.metrics.pos_neg_energy_ratio, cr.metrics.n_pieces), 'FontSize', 8.5);
    if ci == 1; ylabel('Axial Z=10 | Y (cm)', 'FontWeight', 'bold'); end

    % Row 3: 3D Connected Pieces
    ax3 = subplot(3, numel(cand_names), ci + 2*numel(cand_names));
    hold(ax3, 'on');
    patch('Faces', fmdl_acq.boundary, 'Vertices', fmdl_acq.nodes, ...
        'FaceColor', [0.88 0.90 0.95], 'FaceAlpha', 0.10, 'EdgeColor', 'none', 'Parent', ax3);
    dx_b = cr.imgr.elem_data;
    int_m = (d_bdry >= 0.6) & (centroids(:,3) >= 3.0) & (centroids(:,3) <= 17.0);
    seg_idx = find(int_m & (dx_b < 0.35 * min(dx_b(int_m))));
    if numel(seg_idx) >= 25
        sub_e = double(fmdl_acq.elems(seg_idx, :)); ns = size(sub_e, 1);
        S_adj = sparse(repmat((1:ns)',4,1), sub_e(:), 1, ns, size(fmdl_acq.nodes,1));
        Adj = (S_adj * S_adj') > 0; Adj = Adj - diag(diag(Adj));
        comp = conncomp(graph(Adj)); uc = unique(comp);
        pcols = lines(max(6, numel(uc))); pk_c = 0;
        for u = 1:numel(uc)
            loc = (comp == uc(u));
            if sum(loc) >= 25
                pk_c = pk_c + 1;
                pts = centroids(seg_idx(loc), :);
                scatter3(ax3, pts(:,1), pts(:,2), pts(:,3), 6, pcols(mod(pk_c-1, size(pcols,1))+1, :), 'filled', 'MarkerFaceAlpha', 0.65);
            end
        end
    end
    axis(ax3, 'equal'); xlim(ax3, [-5.2 5.2]); ylim(ax3, [-4.5 4.5]); zlim(ax3, [0 20]);
    view(ax3, [-30, 22]); grid(ax3, 'on');
    title(sprintf('corr=%.4f | res=%.3f', cr.metrics.nl_corr, cr.metrics.nl_res), 'FontSize', 8.5);
    if ci == 1; zlabel(ax3, '3D Pieces Z (cm)', 'FontWeight', 'bold'); end
end
sgtitle('Step 4 Combined Track 1+2+3+4 Synthesis Candidates (20261124 115523)', 'FontSize', 13, 'FontWeight', 'bold', 'Interpreter', 'none');
exportgraphics(fig, fullfile(out_dir, 'combined_comparison.png'), 'Resolution', 240);
close(fig);
fprintf('Saved combined_comparison.png and combined_summary.csv\n');

%% Helper Functions
function [v_cal, g_sc, params] = fit_loggain(v_raw, vh, src, snk, mp, mn, mask_fit, asym, lam_r)
    med_vh = max(1e-12, median(abs(vh(mask_fit))));
    fm = mask_fit & (abs(vh) > 0.05 * med_vh) & (sign(v_raw) == sign(vh)) & (abs(v_raw) > 1e-15);
    idx = find(fm);
    nf  = numel(idx);
    y   = log(abs(v_raw(idx)) ./ abs(vh(idx)));
    w   = (vh(idx) / med_vh).^2;
    sqw = sqrt(w);
    lam_zm = 200.0;
    if ~asym
        A = zeros(nf, 65);
        A(:, 1) = 1.0;
        for k = 1:nf
            i = idx(k);
            A(k, 1 + src(i)) = A(k, 1 + src(i)) + 1.0;
            A(k, 1 + snk(i)) = A(k, 1 + snk(i)) + 1.0;
            A(k, 1 + mp(i))  = A(k, 1 + mp(i))  + 1.0;
            A(k, 1 + mn(i))  = A(k, 1 + mn(i))  + 1.0;
        end
        Aw = bsxfun(@times, A, sqw); yw = y .* sqw;
        C  = [0, ones(1, 64)];
        th = (Aw' * Aw + diag([0, lam_r * ones(1, 64)]) + lam_zm * (C' * C)) \ (Aw' * yw);
        g  = th(2:65);
        cl = th(1) + g(src) + g(snk) + g(mp) + g(mn);
        params = struct('asym', false, 'c0', th(1), 'g', g, 'r', g);
    else
        A = zeros(nf, 129);
        A(:, 1) = 1.0;
        for k = 1:nf
            i = idx(k);
            A(k, 1 + src(i)) = A(k, 1 + src(i)) + 1.0;
            A(k, 1 + snk(i)) = A(k, 1 + snk(i)) + 1.0;
            A(k, 65 + mp(i)) = A(k, 65 + mp(i)) + 1.0;
            A(k, 65 + mn(i)) = A(k, 65 + mn(i)) + 1.0;
        end
        Aw = bsxfun(@times, A, sqw); yw = y .* sqw;
        C  = zeros(2, 129); C(1, 2:65) = 1.0; C(2, 66:129) = 1.0;
        th = (Aw' * Aw + diag([0, lam_r * ones(1, 128)]) + lam_zm * (C' * C)) \ (Aw' * yw);
        gd = th(2:65); rm = th(66:129);
        cl = th(1) + gd(src) + gd(snk) + rm(mp) + rm(mn);
        params = struct('asym', true, 'c0', th(1), 'g', gd, 'r', rm);
    end
    v_tmp = v_raw ./ exp(cl);
    g_sc  = (v_tmp(mask_fit)' * vh(mask_fit)) / max(1e-30, vh(mask_fit)' * vh(mask_fit));
    if abs(g_sc) < 1e-30; g_sc = 1.0; end
    v_cal = v_tmp / g_sc;
end

function [im_dsk, vc_dsk, r_before, r_after] = deskew_antisymmetric_complex(vc_cal, vh, elecs, mask)
    idx_m = find(mask);
    Mc = numel(idx_m);
    s_min = min(elecs(idx_m,1), elecs(idx_m,2));
    s_max = max(elecs(idx_m,1), elecs(idx_m,2));
    s_sgn = sign(elecs(idx_m,1) - elecs(idx_m,2));
    p_min = min(elecs(idx_m,3), elecs(idx_m,4));
    p_max = max(elecs(idx_m,3), elecs(idx_m,4));
    p_sgn = sign(elecs(idx_m,3) - elecs(idx_m,4));

    pairs = [];
    used  = false(Mc, 1);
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
    setA = idx_m(pairs(:,1));
    setB = idx_m(pairs(:,2));
    sgn  = pairs(:,3);
    kp   = abs(vh(setA)) > 0.05;

    C0 = corrcoef(imag(vc_cal(setA(kp))), sgn(kp) .* imag(vc_cal(setB(kp))));
    r_before = C0(1,2);

    A_skew = zeros(size(pairs,1), 64);
    for p = 1:size(pairs,1)
        ii = setA(p);
        A_skew(p, elecs(ii,1)) = A_skew(p, elecs(ii,1)) + 0.5;
        A_skew(p, elecs(ii,2)) = A_skew(p, elecs(ii,2)) + 0.5;
        A_skew(p, elecs(ii,3)) = A_skew(p, elecs(ii,3)) - 0.5;
        A_skew(p, elecs(ii,4)) = A_skew(p, elecs(ii,4)) - 0.5;
    end
    A_full = zeros(numel(vc_cal), 64);
    for ii = 1:numel(vc_cal)
        A_full(ii, elecs(ii,1)) = A_full(ii, elecs(ii,1)) + 0.25;
        A_full(ii, elecs(ii,2)) = A_full(ii, elecs(ii,2)) + 0.25;
        A_full(ii, elecs(ii,3)) = A_full(ii, elecs(ii,3)) - 0.25;
        A_full(ii, elecs(ii,4)) = A_full(ii, elecs(ii,4)) - 0.25;
    end

    dph_anti = (imag(vc_cal(setA(kp))) ./ real(vc_cal(setA(kp)))) - ...
               (imag(vc_cal(setB(kp))) ./ real(vc_cal(setB(kp))));
    skew_k = (A_skew(kp,:)' * A_skew(kp,:) + 1.0 * eye(64)) \ (A_skew(kp,:)' * dph_anti);
    vc_dsk = real(vc_cal) + 1i * (imag(vc_cal) - real(vc_cal) .* (A_full * skew_k));
    im_dsk = imag(vc_dsk);

    C1 = corrcoef(im_dsk(setA(kp)), sgn(kp) .* im_dsk(setB(kp)));
    r_after = C1(1,2);
end

function [imgr, gn_hist] = solve_track4_combined(fmdl, vh_nom, J_nom, v_cal, mask, eg, centroids, vols, d_bdry, sigma_gel, cfg, fd_support)
    N = size(J_nom, 2);
    idx = find(mask);
    M_cur = numel(idx);
    vh_m = vh_nom(idx);
    vi_m = v_cal(idx);

    bshell = (d_bdry <= cfg.db);
    int_core = (d_bdry > 0.55);
    int_edge = ~bshell(eg.eA) & ~bshell(eg.eB);

    n_gn = cfg.n_gn;
    gn_hist.fwd_corr = zeros(n_gn, 1);
    gn_hist.fwd_rel_res = zeros(n_gn, 1);

    % Iteration 1 (Linearized around homogeneous sigma_gel)
    J_cur = J_nom(idx, :);
    Jm_s = single(J_cur);
    dy_1 = vi_m - vh_m;

    % Huber weights on residuals (normalized to unit mean)
    w_ch = ones(M_cur, 1);
    if cfg.huber
        mad_r = 1.4826 * median(abs(dy_1 - median(dy_1)));
        thr = 1.5 * max(mad_r, 1e-4);
        w_ch = min(1.0, thr ./ max(abs(dy_1), 1e-12));
        w_ch = w_ch / mean(w_ch);
    end
    sqw = sqrt(w_ch);
    Jw = bsxfun(@times, J_cur, sqw);

    col_norms = max(sum(Jw.^2, 1)', 1e-12);
    s_dens = sqrt(col_norms) ./ vols;
    s_med = median(s_dens(d_bdry >= 0.6 & centroids(:,3)>=5 & centroids(:,3)<=15));
    Rb = vols .* (max(s_dens, 0.35 * s_med) .^ 0.50);
    Rb(bshell) = cfg.wb * Rb(bshell);
    if cfg.fd_w > 0
        Rb(int_core) = Rb(int_core) .* max(0.35, 1.0 - cfg.fd_w * fd_support(int_core));
    end

    invR0 = 1.0 ./ Rb;
    B0 = bsxfun(@times, Jw', invR0);
    A0 = Jw * B0; A0 = 0.5 * (A0 + A0');
    hp = cfg.hpm * sqrt(median(diag(A0)));
    dx = B0 * ((A0 + (hp^2) * eye(M_cur)) \ (sqw .* dy_1));
    rhs = J_cur' * (w_ch .* dy_1);

    s_e = 0.5 * (Rb(eg.eA) + Rb(eg.eB));
    geom_w = s_e .* (cfg.bxy * eg.c_xy + cfg.bz * eg.c_z);
    geom_w(~int_edge) = 0;

    for irls = 1:4
        diff_e = (eg.L_grad * dx) ./ eg.dist_e;
        w_tv = geom_w .* (cfg.etv ./ sqrt(diff_e.^2 + cfg.etv^2));
        w_pos = zeros(N, 1);
        pos_int = int_core & (dx > 0.001);
        w_pos(pos_int) = cfg.lpos * Rb(pos_int) .* min(25.0, (dx(pos_int) - 0.001) / 0.010);
        R_mat = spdiags((hp^2)*(Rb + w_pos), 0, N, N) + (hp^2)*cfg.ltv*(eg.L_grad' * spdiags(w_tv, 0, eg.ne, eg.ne) * eg.L_grad);
        L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
        afun = @(x) R_mat * x + double(Jm_s' * (w_ch .* (Jm_s * single(x))));
        [dx, ~] = pcg(afun, rhs, 8e-4, 45, L_ich, L_ich', dx);
    end
    dx(bshell)  = max(-(sigma_gel - 0.008), min(0.160, dx(bshell)));
    dx(~bshell) = max(-(sigma_gel - 0.008), dx(~bshell));

    img_gn = mk_image(fmdl, max(0.008, min(0.35, sigma_gel + dx)));
    v_gn1 = fwd_solve(img_gn).meas;
    v_cur = v_gn1(idx);
    C_1 = corrcoef(v_cur, vi_m);
    gn_hist.fwd_corr(1) = C_1(1,2);
    gn_hist.fwd_rel_res(1) = norm(vi_m - v_cur) / norm(vh_m);

    clear J_cur Jm_s B0 A0;

    % Damped Nonlinear Gauss-Newton Iterations (2..n_gn)
    step_size = 0.65;
    for gn_it = 2:n_gn
        J_full = calc_jacobian(img_gn);
        J_cur = J_full(idx, :);
        clear J_full;
        eidors_cache('clear_all');
        J_cur_s = single(J_cur);
        res_cur = vi_m - v_cur;

        if cfg.huber
            mad_r = 1.4826 * median(abs(res_cur - median(res_cur)));
            thr = 1.5 * max(mad_r, 1e-4);
            w_ch = min(1.0, thr ./ max(abs(res_cur), 1e-12));
            w_ch = w_ch / mean(w_ch);
        end
        Jw = bsxfun(@times, J_cur, sqrt(w_ch));

        cn_c = max(sum(Jw.^2, 1)', 1e-12);
        sd_c = sqrt(cn_c) ./ vols;
        sm_c = median(sd_c(d_bdry >= 0.6 & centroids(:,3)>=5 & centroids(:,3)<=15));
        Rb_c = vols .* (max(sd_c, 0.35 * sm_c) .^ 0.50);
        Rb_c(bshell) = cfg.wb * Rb_c(bshell);
        if cfg.fd_w > 0
            Rb_c(int_core) = Rb_c(int_core) .* max(0.35, 1.0 - cfg.fd_w * fd_support(int_core));
        end

        invR_c = 1.0 ./ Rb_c;
        A_c_diag = sum(Jw .* bsxfun(@times, Jw, invR_c'), 2);
        hp_c = cfg.hpm * sqrt(median(A_c_diag));

        s_ec = 0.5 * (Rb_c(eg.eA) + Rb_c(eg.eB));
        gw_c = s_ec .* (cfg.bxy * eg.c_xy + cfg.bz * eg.c_z);
        gw_c(~int_edge) = 0;

        ddx = zeros(N, 1);
        dx_trial = dx;
        for irls = 1:4
            diff_e = (eg.L_grad * dx_trial) ./ eg.dist_e;
            w_tv = gw_c .* (cfg.etv ./ sqrt(diff_e.^2 + cfg.etv^2));
            w_pos = zeros(N, 1);
            pos_int = int_core & (dx_trial > 0.001);
            w_pos(pos_int) = cfg.lpos * Rb_c(pos_int) .* min(25.0, (dx_trial(pos_int) - 0.001) / 0.010);
            R_mat = spdiags((hp_c^2)*(Rb_c + w_pos), 0, N, N) + (hp_c^2)*cfg.ltv*(eg.L_grad' * spdiags(w_tv, 0, eg.ne, eg.ne) * eg.L_grad);
            L_ich = ichol(R_mat, struct('type','ict','droptol',3e-3,'diagcomp',1e-4));
            rhs_gn = J_cur' * (w_ch .* res_cur) - R_mat * dx;
            afun_gn = @(x) R_mat * x + double(J_cur_s' * (w_ch .* (J_cur_s * single(x))));
            [ddx, ~] = pcg(afun_gn, rhs_gn, 1e-3, 40, L_ich, L_ich', ddx);
            dx_trial = max(-(sigma_gel - 0.008), min(0.160, dx + step_size * ddx));
        end
        dx = dx_trial;
        img_gn = mk_image(fmdl, max(0.008, min(0.35, sigma_gel + dx)));
        v_next = fwd_solve(img_gn).meas;
        v_cur = v_next(idx);
        C_gn = corrcoef(v_cur, vi_m);
        gn_hist.fwd_corr(gn_it) = C_gn(1,2);
        gn_hist.fwd_rel_res(gn_it) = norm(vi_m - v_cur) / norm(vh_m);
        clear J_cur J_cur_s Jw;
    end

    imgr = mk_image(fmdl, 0);
    imgr.elem_data = dx;
    imgr.abs_elem_data = max(0.008, sigma_gel + dx);
end
