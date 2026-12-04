% RENDER_FINAL_COMPARISON Render 3x6 comparison of Baseline vs Tracks 1-4 vs Final Combined
% Generates:
%   Forearm_Reconstruction/measurements/20261124_115523/figures/baseline_vs_optimized_comparison.png
%
% Uses only base MATLAB (no Statistics or Image Processing Toolbox required).

clear; clc; close all;
maxNumCompThreads(4);

%% 1. Resolve Paths Relative to Script Location
script_dir   = fileparts(mfilename('fullpath'));
if isempty(script_dir); script_dir = pwd; end
exp_dir      = fileparts(script_dir);
meas_dir     = fileparts(exp_dir);
forearm_root = fileparts(fileparts(meas_dir));

fig_dir = fullfile(meas_dir, 'figures');
if ~exist(fig_dir, 'dir'); mkdir(fig_dir); end
out_png = fullfile(fig_dir, 'baseline_vs_optimized_comparison.png');

%% 2. Load Exact MAT Files and Variables
fprintf('Loading shared forward model and experiment results...\n');
S_shared = load(fullfile(exp_dir, 'shared_acq_forward.mat'), ...
    'fmdl_acq', 'centroids', 'd_bdry', 'sigma_gel');
fmdl_acq  = S_shared.fmdl_acq;
centroids = double(S_shared.centroids);
d_bdry    = double(S_shared.d_bdry(:));
sigma_gel = double(S_shared.sigma_gel);

% (a) Baseline (73 Hz)
S_base = load(fullfile(exp_dir, '00_baseline_default', 'baseline_metrics.mat'), ...
    'baseline_dx', 'baseline_metrics');
baseline_dx      = double(S_base.baseline_dx(:));
baseline_metrics = S_base.baseline_metrics;

if numel(baseline_dx) ~= size(centroids, 1)
    mesh_cache_file = fullfile(forearm_root, 'mesh_cache', ...
        'fmdl_config_4x16_interleaved_renumbered_refined.mat');
    S_mesh = load(mesh_cache_file, 'fmdl');
    fmdl_base = S_mesh.fmdl;
    base_nodes = double(fmdl_base.nodes);
    base_elems = double(fmdl_base.elems);
    base_centroids = (base_nodes(base_elems(:,1),:) + base_nodes(base_elems(:,2),:) + ...
                      base_nodes(base_elems(:,3),:) + base_nodes(base_elems(:,4),:)) / 4.0;
    zb = base_centroids(:,3);
    ab = 5.0 - (zb ./ 20.0) * 2.0;
    bb = 4.25 - (zb ./ 20.0) * 2.0;
    rho_b = sqrt((base_centroids(:,1) ./ ab).^2 + (base_centroids(:,2) ./ bb).^2);
    base_d_bdry = max(0, (1.0 - rho_b) .* (0.5 * (ab + bb)));
else
    fmdl_base      = fmdl_acq;
    base_centroids = centroids;
    base_d_bdry    = d_bdry;
end

% (b) Track 1: Robust Real + lg64
S_t1 = load(fullfile(exp_dir, 'track1_robust_real', 'best_track1.mat'), ...
    'best_imgr', 'best_metrics');
dx_t1  = double(S_t1.best_imgr.elem_data(:));
met_t1 = S_t1.best_metrics;

% (c) Track 2: Complex Hybrid
S_t2 = load(fullfile(exp_dir, 'track2_complex_admittivity', 'best_track2.mat'), ...
    'best_imgr', 'best_sig_met');
dx_t2  = double(S_t2.best_imgr.delta_sigma(:));
met_t2 = S_t2.best_sig_met;

% (d) Track 3: Pure fdEIT (5->10 kHz)
S_t3 = load(fullfile(exp_dir, 'track3_fdeit', 'best_track3.mat'), ...
    'imgr_pure', 'metrics_best_pure');
dx_t3  = double(S_t3.imgr_pure.elem_data(:));
met_t3 = S_t3.metrics_best_pure;

% Normalize Track 3 relative change inside d_bdry >= 0.6 so its negative anomaly
% maps clearly onto [0.02, 0.17] around sigma_gel = 0.140 S/m.
int_t3 = (d_bdry >= 0.6) & (centroids(:,3) >= 3.0) & (centroids(:,3) <= 17.0);
min_t3_int = min(dx_t3(int_t3));
if min_t3_int < -1e-9
    scale_t3 = (sigma_gel - 0.025) / abs(min_t3_int);
else
    scale_t3 = 1.0;
end
dx_t3_vis = dx_t3 * scale_t3;

% (e) Track 4: Shell-TV-Pos GN3
S_t4 = load(fullfile(exp_dir, 'track4_priors_and_geometry', 'best_track4.mat'), ...
    'imgr_best', 'metrics_best');
dx_t4  = double(S_t4.imgr_best.elem_data(:));
met_t4 = S_t4.metrics_best;

% (f) Final Combined (C2 + lg64)
S_comb = load(fullfile(exp_dir, '05_combined_synthesis', 'combined_candidates.mat'), ...
    'cand_res');
c2     = S_comb.cand_res.C2_T1_lg64_db35_GN3;
dx_c2  = double(c2.imgr.elem_data(:));
met_c2 = c2.metrics;

%% 3. Assemble Column Definitions
cols = {
    struct( ...
        'title',     {{'(a) Default Baseline', '(73 Hz)'}}, ...
        'dx_vol',    baseline_dx, ...
        'dx_seg',    baseline_dx, ...
        'fmdl',      fmdl_base, ...
        'centroids', base_centroids, ...
        'd_bdry',    base_d_bdry, ...
        'cnr',       baseline_metrics.cnr_interior, ...
        'pn',        baseline_metrics.pos_neg_energy_ratio, ...
        'bar',       baseline_metrics.boundary_interior_ratio, ...
        'corr_lbl',  'corr', ...
        'corr_val',  baseline_metrics.corr_vh_vi), ...
    struct( ...
        'title',     {{'(b) Track 1:', 'Robust Real + lg64'}}, ...
        'dx_vol',    dx_t1, ...
        'dx_seg',    dx_t1, ...
        'fmdl',      fmdl_acq, ...
        'centroids', centroids, ...
        'd_bdry',    d_bdry, ...
        'cnr',       met_t1.cnr_interior, ...
        'pn',        met_t1.pos_neg_energy_ratio, ...
        'bar',       met_t1.boundary_interior_ratio, ...
        'corr_lbl',  'corr', ...
        'corr_val',  met_t1.corr_vh_vi), ...
    struct( ...
        'title',     {{'(c) Track 2:', 'Complex Hybrid'}}, ...
        'dx_vol',    dx_t2, ...
        'dx_seg',    dx_t2, ...
        'fmdl',      fmdl_acq, ...
        'centroids', centroids, ...
        'd_bdry',    d_bdry, ...
        'cnr',       met_t2.cnr_interior, ...
        'pn',        met_t2.pos_neg_energy_ratio, ...
        'bar',       met_t2.boundary_interior_ratio, ...
        'corr_lbl',  'corr', ...
        'corr_val',  met_t2.corr_vh_vi), ...
    struct( ...
        'title',     {{'(d) Track 3: Pure fdEIT', '(5->10 kHz) [rel.]'}}, ...
        'dx_vol',    dx_t3_vis, ...
        'dx_seg',    dx_t3, ...
        'fmdl',      fmdl_acq, ...
        'centroids', centroids, ...
        'd_bdry',    d_bdry, ...
        'cnr',       met_t3.CNR_int, ...
        'pn',        met_t3.pos_neg_ratio, ...
        'bar',       met_t3.BAR, ...
        'corr_lbl',  'fd\_corr', ...
        'corr_val',  met_t3.corr_meas), ...
    struct( ...
        'title',     {{'(e) Track 4:', 'Shell-TV-Pos GN3'}}, ...
        'dx_vol',    dx_t4, ...
        'dx_seg',    dx_t4, ...
        'fmdl',      fmdl_acq, ...
        'centroids', centroids, ...
        'd_bdry',    d_bdry, ...
        'cnr',       met_t4.cnr_interior, ...
        'pn',        met_t4.pos_neg_energy_ratio, ...
        'bar',       met_t4.boundary_interior_ratio, ...
        'corr_lbl',  'corr', ...
        'corr_val',  met_t4.corr_vh_vi), ...
    struct( ...
        'title',     {{'(f) Final Combined', '(C2 + lg64)'}}, ...
        'dx_vol',    dx_c2, ...
        'dx_seg',    dx_c2, ...
        'fmdl',      fmdl_acq, ...
        'centroids', centroids, ...
        'd_bdry',    d_bdry, ...
        'cnr',       met_c2.cnr_interior, ...
        'pn',        met_c2.pos_neg_energy_ratio, ...
        'bar',       met_c2.boundary_interior_ratio, ...
        'corr_lbl',  'nl\_corr', ...
        'corr_val',  met_c2.nl_corr)
};

%% 4. Precompute Slice Sampling Grids
% Row 1: Coronal Y = 0 cm
gx = linspace(-5.0, 5.0, 180);
gz = linspace(0.8, 19.2, 220);
[Xg, Zg] = meshgrid(gx, gz);
a_cor = 5.0 - (Zg ./ 20.0) * 2.0;
in_cor = (abs(Xg) <= a_cor);

% Row 2: Axial Z = 5.5 cm (distal broken cylindrical bone segment)
z_ax = 5.5;
a_ax = 5.0  - (z_ax / 20.0) * 2.0; % 4.45 cm
b_ax = 4.25 - (z_ax / 20.0) * 2.0; % 3.70 cm
gxx = linspace(-4.7, 4.7, 170);
gyy = linspace(-4.0, 4.0, 150);
[Xxy, Yxy] = meshgrid(gxx, gyy);
in_ax = ((Xxy ./ a_ax).^2 + (Yxy ./ b_ax).^2) <= 1.0;

%% 5. Render 3 x 6 Figure
fig = figure('Position', [20, 20, 1920, 980], 'Color', 'w', 'Visible', 'off');
tl = tiledlayout(fig, 3, 6, 'TileSpacing', 'compact', 'Padding', 'compact');

n_cols = numel(cols);
ax_row1 = gobjects(1, n_cols);
ax_row2 = gobjects(1, n_cols);

for ci = 1:n_cols
    c = cols{ci};
    abs_sig = sigma_gel + c.dx_vol;
    F = scatteredInterpolant(c.centroids(:,1), c.centroids(:,2), c.centroids(:,3), ...
        abs_sig, 'linear', 'nearest');

    % ---- Row 1: Coronal Y = 0 cm ----
    ax1 = nexttile(tl, ci);
    ax_row1(ci) = ax1;
    V_cor = F(Xg, zeros(size(Xg)), Zg);
    V_cor(~in_cor) = NaN;
    imagesc(ax1, gx, gz, V_cor, 'AlphaData', ~isnan(V_cor));
    set(ax1, 'YDir', 'normal', 'Color', 'w', 'Box', 'on', 'FontSize', 8.5);
    colormap(ax1, 'turbo');
    caxis(ax1, [0.02, 0.17]);
    axis(ax1, 'equal');
    xlim(ax1, [-5.1, 5.1]);
    ylim(ax1, [0.5, 19.5]);
    xlabel(ax1, 'X (cm)', 'FontSize', 8);
    if ci == 1
        ylabel(ax1, {'Coronal Y = 0 cm', 'Z (cm)'}, 'FontSize', 9, 'FontWeight', 'bold');
    else
        set(ax1, 'YTickLabel', []);
    end
    title(ax1, c.title, 'FontSize', 10, 'FontWeight', 'bold', 'Interpreter', 'none');

    % ---- Row 2: Axial Z = 5.5 cm ----
    ax2 = nexttile(tl, ci + n_cols);
    ax_row2(ci) = ax2;
    V_ax = F(Xxy, Yxy, z_ax * ones(size(Xxy)));
    V_ax(~in_ax) = NaN;
    imagesc(ax2, gxx, gyy, V_ax, 'AlphaData', ~isnan(V_ax));
    set(ax2, 'YDir', 'normal', 'Color', 'w', 'Box', 'on', 'FontSize', 8.5);
    colormap(ax2, 'turbo');
    caxis(ax2, [0.02, 0.17]);
    axis(ax2, 'equal');
    xlim(ax2, [-4.8, 4.8]);
    ylim(ax2, [-4.1, 4.1]);
    xlabel(ax2, 'X (cm)', 'FontSize', 8);
    if ci == 1
        ylabel(ax2, {'Axial Z = 5.5 cm', 'Y (cm)'}, 'FontSize', 9, 'FontWeight', 'bold');
    else
        set(ax2, 'YTickLabel', []);
    end
    if c.pn < 0.05 && c.pn > 0
        pn_str = sprintf('%.1e', c.pn);
    else
        pn_str = sprintf('%.1f', c.pn);
    end
    row2_title = { ...
        sprintf('CNR=%.2f | p/n=%s | BAR=%.2f', c.cnr, pn_str, c.bar), ...
        sprintf('%s=%.4f', c.corr_lbl, c.corr_val) ...
    };
    title(ax2, row2_title, 'FontSize', 8.5, 'FontWeight', 'normal', 'Interpreter', 'tex');

    % ---- Row 3: 3D Connected Bone Pieces ----
    ax3 = nexttile(tl, ci + 2 * n_cols);
    hold(ax3, 'on');
    patch('Faces', c.fmdl.boundary, 'Vertices', c.fmdl.nodes, ...
        'FaceColor', [0.85, 0.88, 0.94], 'FaceAlpha', 0.12, ...
        'EdgeColor', 'none', 'Parent', ax3);

    int_m = (c.d_bdry >= 0.6) & (c.centroids(:,3) >= 3.0) & (c.centroids(:,3) <= 17.0);
    dx_seg = c.dx_seg;
    min_int = min(dx_seg(int_m));
    n_pieces = 0;
    if min_int < -1e-6
        seg_idx = find(int_m & (dx_seg < 0.35 * min_int));
        if numel(seg_idx) >= 25
            sub_e = double(c.fmdl.elems(seg_idx, :));
            ns = size(sub_e, 1);
            S_adj = sparse(repmat((1:ns)', 4, 1), sub_e(:), 1, ns, size(c.fmdl.nodes, 1));
            Adj = (S_adj * S_adj') > 0;
            Adj = Adj - diag(diag(Adj));
            comp = conncomp(graph(Adj));
            uc = unique(comp);

            % Sort kept components by size descending for consistent coloring
            kept_masks = {};
            kept_sizes = [];
            for u = 1:numel(uc)
                loc = (comp == uc(u));
                if sum(loc) >= 25
                    kept_masks{end+1} = loc; %#ok<AGROW>
                    kept_sizes(end+1) = sum(loc); %#ok<AGROW>
                end
            end
            n_pieces = numel(kept_masks);
            if n_pieces > 0
                [~, ord] = sort(kept_sizes, 'descend');
                pcols = [ ...
                    0.00, 0.45, 0.74; ...
                    0.85, 0.33, 0.10; ...
                    0.93, 0.69, 0.13; ...
                    0.49, 0.18, 0.56; ...
                    0.47, 0.67, 0.19; ...
                    0.30, 0.75, 0.93; ...
                    0.64, 0.08, 0.18; ...
                    0.20, 0.20, 0.20  ...
                ];
                for k = 1:n_pieces
                    loc = kept_masks{ord(k)};
                    pts = c.centroids(seg_idx(loc), :);
                    col_k = pcols(mod(k - 1, size(pcols, 1)) + 1, :);
                    scatter3(ax3, pts(:,1), pts(:,2), pts(:,3), 6, col_k, ...
                        'filled', 'MarkerFaceAlpha', 0.65);
                end
            end
        end
    end

    axis(ax3, 'equal');
    xlim(ax3, [-5.2, 5.2]);
    ylim(ax3, [-4.5, 4.5]);
    zlim(ax3, [0, 20]);
    view(ax3, [-30, 22]);
    grid(ax3, 'on');
    set(ax3, 'FontSize', 8, 'Box', 'on');
    xlabel(ax3, 'X', 'FontSize', 8);
    ylabel(ax3, 'Y', 'FontSize', 8);
    if ci == 1
        zlabel(ax3, '3D Pieces Z (cm)', 'FontSize', 9, 'FontWeight', 'bold');
    end
    title(ax3, sprintf('3D Connected Pieces: n_{pieces} = %d', n_pieces), ...
        'FontSize', 9, 'FontWeight', 'bold', 'Interpreter', 'tex');
end

% Shared colorbar on the right spanning Rows 1 and 2
cb = colorbar(ax_row1(end));
cb.Layout.Tile = 'east';
cb.Label.String = '\sigma (S/m)';
cb.Label.FontSize = 10;
cb.Label.FontWeight = 'bold';
cb.Ticks = [0.02, 0.05, 0.08, 0.11, 0.14, 0.17];

title(tl, 'Forearm Phantom EIT Progression: Default Baseline vs. Optimized Pipeline (20261124_115523)', ...
    'FontSize', 13, 'FontWeight', 'bold', 'Interpreter', 'none');

exportgraphics(fig, out_png, 'Resolution', 240);
close(fig);
fprintf('Successfully rendered: %s\n', out_png);
