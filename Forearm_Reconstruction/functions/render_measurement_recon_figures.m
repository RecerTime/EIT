function render_measurement_recon_figures(fmdl, imgI_gt, imgr, vh_in, vi_in, out_dir, prefix, varargin)
% RENDER_MEASUREMENT_RECON_FIGURES Render the 6 standard measurement-session visualizations.
%
% Generates in out_dir:
%   1. <prefix>_3d_bones.png
%   2. <prefix>_cross_sections.png
%   3. <prefix>_abs_sigma_eps_coronal_xz.png
%   4. <prefix>_abs_sigma_eps_axial_xy.png
%   5. <prefix>_abs_sigma_eps_5levels_xy.png
%   6. <prefix>_voltages.png
%   7. <prefix>_3d_bones_permittivity.png         (when 'Render3DPermittivity', true)
%   8. <prefix>_3d_bones_sigma_eps_config_z.png   (when 'Render3DConfigROI', true & ConfigCSV available)
%
% Handles optional complex/permittivity fields via 'DeltaEps' parameter and 'BkgSigma',
% electrode overlays via 'ConfigCSV' & 'NumBoards', 3D permittivity bones via
% 'Render3DPermittivity', and Z-clipped dual conductivity/permittivity 3D via 'Render3DConfigROI'.

p = inputParser;
addRequired(p, 'fmdl', @isstruct);
addRequired(p, 'imgI_gt', @(x) isempty(x) || isstruct(x));
addRequired(p, 'imgr', @isstruct);
addRequired(p, 'vh_in', @(x) isstruct(x) || isnumeric(x));
addRequired(p, 'vi_in', @(x) isstruct(x) || isnumeric(x));
addRequired(p, 'out_dir', @(x) ischar(x) || isstring(x));
addRequired(p, 'prefix', @(x) ischar(x) || isstring(x));
addParameter(p, 'BkgSigma', 0.140, @isnumeric);
addParameter(p, 'DeltaEps', [], @isnumeric);
addParameter(p, 'BkgEpsR', 80.0, @isnumeric);
addParameter(p, 'TagTitle', 'Real Measurement Reconstruction', @(x) ischar(x) || isstring(x));
addParameter(p, 'ConfigCSV', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'NumBoards', 4, @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'Render3DPermittivity', false, @islogical);
addParameter(p, 'Render3DConfigROI', true, @islogical);
addParameter(p, 'IsoFraction', 0.30, @isnumeric);
addParameter(p, 'EpsShellMaskCm', 0.50, @isnumeric);
parse(p, fmdl, imgI_gt, imgr, vh_in, vi_in, out_dir, prefix, varargin{:});

out_dir = char(p.Results.out_dir);
prefix  = char(p.Results.prefix);
bkg_sig = p.Results.BkgSigma;
d_eps   = p.Results.DeltaEps;
if isempty(d_eps) && isfield(imgr, 'delta_eps_r') && ~isempty(imgr.delta_eps_r)
    d_eps = imgr.delta_eps_r;
end
bkg_eps      = p.Results.BkgEpsR;
tag_ttl      = char(p.Results.TagTitle);
tag_ttl_tex  = strrep(strrep(tag_ttl, '\_', '_'), '_', '\_');
cfg_csv      = char(p.Results.ConfigCSV);
if isempty(cfg_csv) && isfield(fmdl, 'electrode_config_file') && ischar(fmdl.electrode_config_file) && exist(fmdl.electrode_config_file, 'file')
    cfg_csv = fmdl.electrode_config_file;
end
n_boards     = max(1, round(p.Results.NumBoards));
render_3d_ep = p.Results.Render3DPermittivity;
render_z_roi = p.Results.Render3DConfigROI;
iso_frac     = p.Results.IsoFraction;
eps_shell_cm = p.Results.EpsShellMaskCm;

if ~exist(out_dir, 'dir'); mkdir(out_dir); end

if isempty(imgI_gt)
    [~, imgI_gt, ~] = forearm_simulate_bones(fmdl);
end

% 1 & 2 & 6: Standard EIDORS visualizations
f3d = fullfile(out_dir, sprintf('%s_3d_bones.png', prefix));
fig1 = visualize_3d_bones(fmdl, imgI_gt, imgr, 'IsoFraction', iso_frac, ...
    'ConfigCSV', cfg_csv, 'NumBoards', n_boards, 'Visible', 'off', 'SavePath', f3d);
close(fig1);

fcs = fullfile(out_dir, sprintf('%s_cross_sections.png', prefix));
fig2 = visualize_cross_sections(fmdl, imgI_gt, imgr, 'ThresholdFrac', iso_frac, ...
    'Visible', 'off', 'SavePath', fcs);
close(fig2);

fv = fullfile(out_dir, sprintf('%s_voltages.png', prefix));
fig6 = visualize_voltages(vh_in, vi_in, 'Visible', 'off', 'SavePath', fv);
close(fig6);

% Setup continuous 3D interpolants for absolute sigma & permittivity
nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

% Prepare optional masked 3D permittivity image
imgr_eps_3d = [];
if ~isempty(d_eps)
    imgr_eps_3d = mk_image(fmdl, 0);
    imgr_eps_3d.elem_data = double(d_eps(:));
    if eps_shell_cm > 0
        zc_m = centroids(:,3);
        ac_m = 5.0 + (zc_m ./ 20.0) * (3.0 - 5.0);
        bc_m = 4.25 + (zc_m ./ 20.0) * (2.25 - 4.25);
        d_surf_m = max(0, (1 - sqrt((centroids(:,1) ./ ac_m).^2 + (centroids(:,2) ./ bc_m).^2)) .* (0.5 * (ac_m + bc_m)));
        imgr_eps_3d.elem_data(d_surf_m < eps_shell_cm) = 0;
    end
end

% Optional 7: Full-domain 3D Volumetric Permittivity Bone Reconstruction
if render_3d_ep && ~isempty(imgr_eps_3d)
    f3d_eps = fullfile(out_dir, sprintf('%s_3d_bones_permittivity.png', prefix));
    fig_eps = visualize_3d_bones(fmdl, imgI_gt, imgr_eps_3d, 'IsoFraction', iso_frac, ...
        'ConfigCSV', cfg_csv, 'NumBoards', n_boards, 'TitleTag', 'Permittivity (\Delta\epsilon_r)', ...
        'Visible', 'off', 'SavePath', f3d_eps);
    close(fig_eps);
end

% Optional 8: Combined 3D Conductivity & Permittivity limited to ConfigCSV Z-span
if render_z_roi && ~isempty(cfg_csv) && exist(cfg_csv, 'file')
    f3d_zroi = fullfile(out_dir, sprintf('%s_3d_bones_sigma_eps_config_z.png', prefix));
    render_3d_sigma_eps_config_z(fmdl, imgI_gt, imgr, imgr_eps_3d, centroids, cfg_csv, n_boards, iso_frac, tag_ttl_tex, f3d_zroi);
end

if isfield(imgr, 'abs_elem_data') && ~isempty(imgr.abs_elem_data)
    abs_sig = double(imgr.abs_elem_data(:));
else
    abs_sig = bkg_sig + double(imgr.elem_data(:));
end
F_sig = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), abs_sig, 'linear', 'nearest');

has_eps = ~isempty(d_eps);
is_delta_eps_mode = has_eps && (max(abs(double(d_eps(:)))) > 500) && (bkg_eps <= 500);
if has_eps
    if is_delta_eps_mode
        abs_eps = double(d_eps(:));
        eps_cbar_lbl = '\Delta\epsilon_r';
    else
        abs_eps = bkg_eps + double(d_eps(:));
        eps_cbar_lbl = '\epsilon_r';
    end
else
    abs_eps = bkg_eps * ones(size(abs_sig));
    eps_cbar_lbl = '\epsilon_r';
end
F_eps = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), abs_eps, 'linear', 'nearest');

% Interior permittivity color limits (ignore electrode/boundary spikes via sorted quantiles)
clim_eps = [];
if has_eps
    zc_el = centroids(:,3);
    ac_el = 5.0 + (zc_el ./ 20.0) * (3.0 - 5.0);
    bc_el = 4.25 + (zc_el ./ 20.0) * (2.25 - 4.25);
    rho_el = sqrt((centroids(:,1) ./ ac_el).^2 + (centroids(:,2) ./ bc_el).^2);
    d_surf = max(0, (1 - rho_el) .* (0.5 * (ac_el + bc_el)));
    int_el = (d_surf >= 0.55) & (zc_el >= 2.0) & (zc_el <= 18.0) & isfinite(abs_eps);
    vals_int = sort(abs_eps(int_el));
    if numel(vals_int) >= 50
        q02 = vals_int(max(1, round(0.02 * numel(vals_int))));
        q98 = vals_int(min(numel(vals_int), round(0.98 * numel(vals_int))));
        if q98 > q02
            clim_eps = [q02, q98];
        end
    end
end

c_min_sig = max(0.0, min(bkg_sig*0.2, min(abs_sig)));
c_max_sig = max(bkg_sig*1.35, max(abs_sig));
if c_max_sig <= c_min_sig + 1e-4
    c_min_sig = 0.01; c_max_sig = 0.20;
end

% 3. Coronal XZ slices (Sigma top row, Eps bottom row)
y_slices = [-1.0, 0.0, 1.0];
nx = 180; nz = 260;
gx = linspace(-5.2, 5.2, nx);
gz = linspace(1.0, 19.0, nz);
[Xg_xz, Zg_xz] = meshgrid(gx, gz);
a_xz = 5.0 - (Zg_xz / 20.0) * 2.0;
b_xz = 4.25 - (Zg_xz / 20.0) * 2.0;

fig3 = figure('Position', [50, 50, 1500, 820], 'Color', 'w', 'Visible', 'off');
for s = 1:3
    yv = y_slices(s);
    in_arm = (Xg_xz ./ a_xz).^2 + (yv ./ b_xz).^2 <= 1.0;
    Vs = F_sig(Xg_xz, yv * ones(size(Xg_xz)), Zg_xz); Vs(~in_arm) = NaN;
    subplot(2, 3, s);
    imagesc(gx, gz, Vs); set(gca, 'YDir', 'normal');
    colormap(gca, 'turbo'); caxis([max(0.0, bkg_sig*0.2), bkg_sig*1.4]);
    cb = colorbar; cb.Label.String = '\sigma (S/m)';
    axis equal tight; xlim([-4.8, 4.8]); ylim([1.5, 18.5]);
    title(sprintf('\\sigma (S/m) | Coronal Y = %+.1f cm', yv), 'FontWeight', 'bold');
    xlabel('X (cm)'); ylabel('Z (cm)');

    Ve = F_eps(Xg_xz, yv * ones(size(Xg_xz)), Zg_xz); Ve(~in_arm) = NaN;
    subplot(2, 3, s + 3);
    imagesc(gx, gz, Ve); set(gca, 'YDir', 'normal');
    colormap(gca, 'parula');
    if ~isempty(clim_eps); caxis(clim_eps); end
    cb2 = colorbar; cb2.Label.String = eps_cbar_lbl;
    axis equal tight; xlim([-4.8, 4.8]); ylim([1.5, 18.5]);
    if has_eps
        title(sprintf('%s | Coronal Y = %+.1f cm', eps_cbar_lbl, yv), 'FontWeight', 'bold');
    else
        title(sprintf('\\epsilon_r (Real-only placeholder) | Y = %+.1f cm', yv), 'FontWeight', 'bold');
    end
    xlabel('X (cm)'); ylabel('Z (cm)');
end
sgtitle(['\bf Absolute \sigma & ' eps_cbar_lbl ' Coronal Slices — ' tag_ttl_tex], 'FontSize', 13);
exportgraphics(fig3, fullfile(out_dir, sprintf('%s_abs_sigma_eps_coronal_xz.png', prefix)), 'Resolution', 250);
close(fig3);

% 4. Central Axial XY (z = 10 cm)
nx_xy = 160; ny_xy = 130;
gxx = linspace(-5.2, 5.2, nx_xy);
gyy = linspace(-4.4, 4.4, ny_xy);
[X_xy, Y_xy] = meshgrid(gxx, gyy);
in_mid = (X_xy / 4.0).^2 + (Y_xy / 3.25).^2 <= 1.0;

Vs_m = F_sig(X_xy, Y_xy, 10.0 * ones(size(X_xy))); Vs_m(~in_mid) = NaN;
Ve_m = F_eps(X_xy, Y_xy, 10.0 * ones(size(X_xy))); Ve_m(~in_mid) = NaN;

fig4 = figure('Position', [80, 80, 1150, 480], 'Color', 'w', 'Visible', 'off');
subplot(1, 2, 1);
imagesc(gxx, gyy, Vs_m); set(gca, 'YDir', 'normal');
colormap(gca, 'turbo'); caxis([max(0.0, bkg_sig*0.2), bkg_sig*1.4]);
cb = colorbar; cb.Label.String = '\sigma (S/m)';
axis equal tight; title('\sigma (S/m) at Z = 10.0 cm', 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Y (cm)');

subplot(1, 2, 2);
imagesc(gxx, gyy, Ve_m); set(gca, 'YDir', 'normal');
colormap(gca, 'parula'); if ~isempty(clim_eps); caxis(clim_eps); end
cb2 = colorbar; cb2.Label.String = eps_cbar_lbl;
axis equal tight; title([eps_cbar_lbl ' at Z = 10.0 cm'], 'FontWeight', 'bold');
xlabel('X (cm)'); ylabel('Y (cm)');
sgtitle(['\bf Mid-Forearm Axial \sigma & ' eps_cbar_lbl ' — ' tag_ttl_tex], 'FontSize', 12);
exportgraphics(fig4, fullfile(out_dir, sprintf('%s_abs_sigma_eps_axial_xy.png', prefix)), 'Resolution', 250);
close(fig4);

% 5. 5-level Axial XY Slices
z_levels = [15.00, 11.68, 10.00, 8.37, 5.05];
fig5 = figure('Position', [40, 40, 1750, 680], 'Color', 'w', 'Visible', 'off');
for k = 1:5
    zv = z_levels(k);
    az = 5.0 - (zv / 20.0) * 2.0;
    bz = 4.25 - (zv / 20.0) * 2.0;
    in_z = (X_xy ./ az).^2 + (Y_xy ./ bz).^2 <= 1.0;

    Vsz = F_sig(X_xy, Y_xy, zv * ones(size(X_xy))); Vsz(~in_z) = NaN;
    subplot(2, 5, k);
    imagesc(gxx, gyy, Vsz); set(gca, 'YDir', 'normal');
    colormap(gca, 'turbo'); caxis([max(0.0, bkg_sig*0.2), bkg_sig*1.4]);
    axis equal tight; xlim([-5, 5]); ylim([-4.3, 4.3]);
    title(sprintf('\\sigma | z=%.2f cm', zv), 'FontWeight', 'bold', 'FontSize', 10);
    if k == 1; ylabel('Y (cm)'); end
    if k == 5; colorbar; end

    Vez = F_eps(X_xy, Y_xy, zv * ones(size(X_xy))); Vez(~in_z) = NaN;
    subplot(2, 5, k + 5);
    imagesc(gxx, gyy, Vez); set(gca, 'YDir', 'normal');
    colormap(gca, 'parula'); if ~isempty(clim_eps); caxis(clim_eps); end
    axis equal tight; xlim([-5, 5]); ylim([-4.3, 4.3]);
    title(sprintf('%s | z=%.2f cm', eps_cbar_lbl, zv), 'FontWeight', 'bold', 'FontSize', 10);
    xlabel('X (cm)');
    if k == 1; ylabel('Y (cm)'); end
    if k == 5; colorbar; end
end
sgtitle(['\bf 5-Level Axial \sigma & ' eps_cbar_lbl ' Slices — ' tag_ttl_tex], 'FontSize', 13);
exportgraphics(fig5, fullfile(out_dir, sprintf('%s_abs_sigma_eps_5levels_xy.png', prefix)), 'Resolution', 250);
close(fig5);
end

%% ========================================================================
function render_3d_sigma_eps_config_z(fmdl, imgI_gt, imgr_sig, imgr_eps, centroids, cfg_csv, n_boards, iso_frac, tag_ttl_tex, save_path)
% RENDER_3D_SIGMA_EPS_CONFIG_Z Side-by-side 3D Conductivity & Permittivity limited to ConfigCSV Z-span.
T_elec = readtable(cfg_csv);
if ~all(ismember({'x', 'y', 'z'}, T_elec.Properties.VariableNames))
    return;
end
elec_pts = [double(T_elec.x(:)), double(T_elec.y(:)), double(T_elec.z(:))];
z_lo = min(elec_pts(:,3));
z_hi = max(elec_pts(:,3));
if z_hi <= z_lo + 1e-4
    return;
end

n_el = size(elec_pts, 1);
if ismember('board_id', T_elec.Properties.VariableNames) && max(T_elec.board_id) == n_boards && min(T_elec.board_id) >= 1
    elec_boards = round(double(T_elec.board_id(:)));
else
    if ismember('electrode_id', T_elec.Properties.VariableNames)
        el_ids = round(double(T_elec.electrode_id(:)));
    else
        el_ids = (1:n_el)';
    end
    elec_boards = mod(el_ids - 1, n_boards) + 1;
end

base_cols = [0.88 0.16 0.16; 0.13 0.65 0.25; 0.58 0.20 0.78; 0.95 0.75 0.08];
if n_boards <= size(base_cols, 1)
    board_cols = base_cols(1:n_boards, :);
else
    board_cols = [base_cols; hsv(n_boards - size(base_cols, 1))];
end

nodes = fmdl.nodes;
bdry  = fmdl.boundary;
face_z = mean(reshape(nodes(bdry, 3), size(bdry)), 2);
bdry_roi = bdry((face_z >= z_lo) & (face_z <= z_hi), :);
in_z_roi = (centroids(:,3) >= z_lo) & (centroids(:,3) <= z_hi);
gt_mask  = (imgI_gt.elem_data < 0.060) & in_z_roi;

gx = linspace(-5.2, 5.2, 55);
gy = linspace(-4.3, 4.3, 45);
gz = linspace(z_lo, z_hi, 55);
[X, Y, Z] = meshgrid(gx, gy, gz);
A_z = 5.0 - 0.10 * Z;
B_z = 4.25 - 0.10 * Z;
in_arm = (X ./ A_z).^2 + (Y ./ B_z).^2 <= 1.0;

F_gt = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), double(imgI_gt.elem_data), 'linear', 'nearest');
V_gt_anom = 0.120 - F_gt(X, Y, Z);
V_gt_anom(~in_arm | V_gt_anom < 0) = 0;

z_pad = max(0.35, 0.08 * (z_hi - z_lo));
z_lims = [max(0, z_lo - z_pad), min(20, z_hi + z_pad)];
z_rings = unique(round(elec_pts(:,3), 2))';
th_c = linspace(0, 2*pi, 60);

panels = {
    struct('img', imgr_sig, 'label', 'Conductivity (\Delta\sigma)', 'iso_col', [0.20 0.60 0.92]), ...
    struct('img', imgr_eps, 'label', 'Permittivity (\Delta\epsilon_r)', 'iso_col', [0.12 0.68 0.62])
};

fig = figure('Position', [50, 40, 1520, 1020], 'Color', 'w', 'Visible', 'off');

for col = 1:2
    P = panels{col};
    ax_ob = subplot(2, 2, col);
    ax_co = subplot(2, 2, col + 2);

    if isempty(P.img) || ~isfield(P.img, 'elem_data') || isempty(P.img.elem_data)
        axis(ax_ob, 'off'); axis(ax_co, 'off');
        text(ax_ob, 0.5, 0.5, [P.label ' — Not Available'], 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
        continue;
    end

    elem_d = double(P.img.elem_data(:));
    F_rec = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), elem_d, 'linear', 'nearest');
    V_anom = -F_rec(X, Y, Z);
    V_anom(~in_arm | isnan(V_anom) | V_anom < 0) = 0;
    isoval = iso_frac * max(V_anom(:));

    rec_el = -elem_d;
    rec_el(rec_el < 0 | ~in_z_roi) = 0;
    th_el = iso_frac * max(rec_el);
    rec_mask = (th_el > 0) & (rec_el > th_el) & in_z_roi;
    dice_roi = 2 * sum(rec_mask & gt_mask) / (sum(rec_mask) + sum(gt_mask) + eps);

    u_gt = gt_mask & (centroids(:,1) < 0); r_gt = gt_mask & (centroids(:,1) >= 0);
    u_rc = rec_mask & (centroids(:,1) < 0); r_rc = rec_mask & (centroids(:,1) >= 0);
    if any(u_gt) && any(u_rc); err_u = norm(mean(centroids(u_rc,1:2),1) - mean(centroids(u_gt,1:2),1))*10; else; err_u = NaN; end
    if any(r_gt) && any(r_rc); err_r = norm(mean(centroids(r_rc,1:2),1) - mean(centroids(r_gt,1:2),1))*10; else; err_r = NaN; end

    for v_idx = 1:2
        if v_idx == 1; ax = ax_ob; else; ax = ax_co; end
        hold(ax, 'on');
        patch('Faces', bdry_roi, 'Vertices', nodes, ...
            'FaceColor', [0.88 0.90 0.95], 'FaceAlpha', 0.12, ...
            'EdgeColor', [0.60 0.65 0.75], 'EdgeAlpha', 0.08, ...
            'Parent', ax, 'DisplayName', 'Skin Envelope (Config Z)');

        p_gt = patch(isosurface(X, Y, Z, V_gt_anom, 0.05), ...
            'FaceColor', [0.95 0.60 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
            'Parent', ax, 'DisplayName', 'True Bones (GT)');
        isonormals(X, Y, Z, V_gt_anom, p_gt);

        if isoval > 0
            p_iso = patch(isosurface(X, Y, Z, V_anom, isoval), ...
                'FaceColor', P.iso_col, 'FaceAlpha', 0.75, 'EdgeColor', 'none', 'SpecularStrength', 0.5, ...
                'Parent', ax, 'DisplayName', sprintf('Recon Isosurface (%.0f%%)', iso_frac*100));
            isonormals(X, Y, Z, V_anom, p_iso);
        end

        for b = 1:n_boards
            bm = (elec_boards == b);
            if any(bm)
                scatter3(ax, elec_pts(bm,1), elec_pts(bm,2), elec_pts(bm,3), 26 - 8*(v_idx-1), ...
                    board_cols(b,:), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.45, ...
                    'DisplayName', sprintf('Board %d (%d)', b, sum(bm)));
            end
        end

        if v_idx == 1 && numel(z_rings) <= 10
            for zr = z_rings
                ar = 5.0 - 0.10*zr; br = 4.25 - 0.10*zr;
                plot3(ax, ar*cos(th_c), br*sin(th_c), zr*ones(size(th_c)), ':', ...
                    'Color', [0.4 0.4 0.4 0.45], 'LineWidth', 0.8, 'HandleVisibility', 'off');
            end
        end

        grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        xlim(ax, [-5.5, 5.5]); ylim(ax, [-4.6, 4.6]); zlim(ax, z_lims);
        xlabel(ax, 'X (cm)', 'FontWeight', 'bold');
        zlabel(ax, 'Z (cm)', 'FontWeight', 'bold');
        if v_idx == 1
            ylabel(ax, 'Y (cm)', 'FontWeight', 'bold');
            view(ax, [-36, 24]);
            title(ax, {sprintf('%s | Oblique 3D (z = [%.2f, %.2f] cm)', P.label, z_lo, z_hi), ...
                sprintf('In-ROI Dice = %.3f | Ulna err = %.1f mm | Radius err = %.1f mm', dice_roi, err_u, err_r)}, ...
                'FontSize', 10.5, 'FontWeight', 'bold');
            legend(ax, 'Location', 'northeast', 'FontSize', 7.5);
        else
            view(ax, [0, 0]);
            title(ax, sprintf('%s | Coronal X-Z (z = [%.2f, %.2f] cm)', P.label, z_lo, z_hi), ...
                'FontSize', 10, 'FontWeight', 'bold');
        end
        camlight(ax, 'headlight');
        lighting(ax, 'gouraud');
    end
end

sgtitle(sprintf('\\bf Config-Domain 3D Bones (z \\in [%.2f, %.2f] cm) — %s', z_lo, z_hi, tag_ttl_tex), 'FontSize', 13);
exportgraphics(fig, save_path, 'Resolution', 250);
close(fig);
fprintf('Saved config-Z 3D conductivity & permittivity figure to %s\n', save_path);
end
