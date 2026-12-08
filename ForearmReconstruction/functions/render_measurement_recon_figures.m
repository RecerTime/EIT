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
%
% Handles optional complex/permittivity fields via 'DeltaEps' parameter and 'BkgSigma'.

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
parse(p, fmdl, imgI_gt, imgr, vh_in, vi_in, out_dir, prefix, varargin{:});

out_dir = char(p.Results.out_dir);
prefix  = char(p.Results.prefix);
bkg_sig = p.Results.BkgSigma;
d_eps   = p.Results.DeltaEps;
if isempty(d_eps) && isfield(imgr, 'delta_eps_r') && ~isempty(imgr.delta_eps_r)
    d_eps = imgr.delta_eps_r;
end
bkg_eps = p.Results.BkgEpsR;
tag_ttl = char(p.Results.TagTitle);
tag_ttl_tex = strrep(strrep(tag_ttl, '\_', '_'), '_', '\_');

if ~exist(out_dir, 'dir'); mkdir(out_dir); end

if isempty(imgI_gt)
    [~, imgI_gt, ~] = forearm_simulate_bones(fmdl);
end

% 1 & 2 & 6: Standard EIDORS visualizations
f3d = fullfile(out_dir, sprintf('%s_3d_bones.png', prefix));
fig1 = visualize_3d_bones(fmdl, imgI_gt, imgr, 'Visible', 'off', 'SavePath', f3d);
close(fig1);

fcs = fullfile(out_dir, sprintf('%s_cross_sections.png', prefix));
fig2 = visualize_cross_sections(fmdl, imgI_gt, imgr, 'Visible', 'off', 'SavePath', fcs);
close(fig2);

fv = fullfile(out_dir, sprintf('%s_voltages.png', prefix));
fig6 = visualize_voltages(vh_in, vi_in, 'Visible', 'off', 'SavePath', fv);
close(fig6);

% Setup continuous 3D interpolants for absolute sigma & permittivity
nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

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
