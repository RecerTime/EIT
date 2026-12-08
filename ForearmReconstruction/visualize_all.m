% VISUALIZE_ALL Master visualization suite for Forearm EIT.
%
% This script executes the complete simulation and reconstruction pipeline,
% generates publication-quality figures for all aspects of the model, and
% exports both high-resolution PNGs (300 DPI) and interactive MATLAB .fig
% files into 'Forearm_Reconstruction/figures/'.
%
% Figures generated:
%   1. 3D Forearm FEM Mesh & 64-Electrode Array (with local refinement)
%   2. Multi-Planar Axial Cross-Sections (5 Z-levels, GT vs Recon vs Mask vs Profile)
%   3. 3D Volumetric Bone Reconstruction & Localization (Radius & Ulna Isosurfaces)
%   4. Voltage Waveform & Sensitivity Analysis (832 channels, Delta V, U-curves)
%   5. Electric Potential & Current Density Distribution (Surface & Interior)
%   6. Pure Coronal (XZ) Absolute Conductivity Slices & Midplane Profiles (Figs 12-13)
%
% Constraints:
%   - Limits computational threads to 4: maxNumCompThreads(4)
%   - High memory efficiency and automated figure cleanup/export.

clear; close all; clc;

% Limit computational threads to 4 for stability and resource compliance
maxNumCompThreads(4);

fprintf('========================================================================\n');
fprintf('         FOREARM EIT COMPREHENSIVE VISUALIZATION SUITE                  \n');
fprintf('========================================================================\n');

% Set paths
curr_dir = fileparts(mfilename('fullpath'));
if isempty(curr_dir); curr_dir = pwd; end

addpath(fullfile(curr_dir, 'functions'));
eidors_path = fullfile(curr_dir, '..', 'eidors-v3.12-ng', 'eidors-v3.12-ng', 'eidors', 'eidors_startup.m');
if exist(eidors_path, 'file')
    run(eidors_path);
else
    error('EIDORS startup file not found at %s', eidors_path);
end

fig_dir = fullfile(curr_dir, 'studies', '01_baseline_and_pattern_optimization', 'figures');
if ~exist(fig_dir, 'dir'); mkdir(fig_dir); end

%% 1. Load Forward Mesh Model
fprintf('\n[Step 1/6] Loading 3D Forearm Forward Model...\n');
fmdl_file = fullfile(curr_dir, 'forearm_fmdl.mat');
if ~exist(fmdl_file, 'file')
    error('forearm_fmdl.mat not found at %s.', fmdl_file);
end
loaded = load(fmdl_file);
if isfield(loaded, 'fmdl')
    fmdl = loaded.fmdl;
elseif isfield(loaded, 'opt_fmdl')
    fmdl = loaded.opt_fmdl;
    save(fmdl_file, 'fmdl', '-v7.3'); % standardize variable name
else
    error('Could not find fmdl in %s', fmdl_file);
end

% Configure optimal hardware pattern: diagonal ((r,e) <-> (r+1, e+1), 1344 meas)
best_pattern = 'diagonal';
fprintf('  Configuring forward model with optimal cross-layer pattern: %s...\n', best_pattern);
fmdl.stimulation = forearm_generate_patterns(fmdl, best_pattern);

fprintf('  Model: %d nodes, %d tetrahedral elements, %d electrodes, %d stimulations.\n', ...
    size(fmdl.nodes,1), size(fmdl.elems,1), length(fmdl.electrode), length(fmdl.stimulation));

%% 2. Setup Conductivity Distributions (Flesh & Anatomical Bones)
fprintf('\n[Step 2/6] Setting Up Conductivity Distributions...\n');
[imgH, imgI, masks] = forearm_simulate_bones(fmdl);
bone_mask = masks.bone;

%% 3. Forward Simulation (Stored & Read via Unified Measurement CSV Format)
fprintf('\n[Step 3/6] Setting Up Forward PDE Solves & Sensitivity...\n');
sim_csv_dir = fullfile(curr_dir, 'sim_csv');
if ~exist(sim_csv_dir, 'dir'); mkdir(sim_csv_dir); end
ctrl_csv = fullfile(sim_csv_dir, [best_pattern '_control.csv']);
vh_csv   = fullfile(sim_csv_dir, [best_pattern '_vh.csv']);
vi_csv   = fullfile(sim_csv_dir, [best_pattern '_vi.csv']);

if exist(vh_csv, 'file') && exist(vi_csv, 'file') && exist(ctrl_csv, 'file')
    fprintf('  Loading forward solutions from CSV: sim_csv/%s_v[h,i].csv...\n', best_pattern);
    vh = read_measurement_csv(vh_csv);
    vi = read_measurement_csv(vi_csv);
    fmdl.stimulation = vi.stim;
    J  = calc_jacobian(imgH);
else
    fprintf('  Computing fresh forward solves & Jacobian on 3-tier optimal mesh (%d elems)...\n', size(fmdl.elems, 1));
    tic; vh_sim = fwd_solve(imgH); t_vh = toc;
    tic; vi_sim = fwd_solve(imgI); t_vi = toc;
    tic; J  = calc_jacobian(imgH); t_J = toc;
    fprintf('  Forward solves completed: V_h (%.2fs), V_i (%.2fs), J (%.2fs).\n', t_vh, t_vi, t_J);
    export_stim_to_control_csv(fmdl.stimulation, ctrl_csv);
    write_measurement_csv(vh_csv, ctrl_csv, vh_sim.meas, 1000);
    write_measurement_csv(vi_csv, ctrl_csv, vi_sim.meas, 1000);
    vh = read_measurement_csv(vh_csv);
    vi = read_measurement_csv(vi_csv);
end
fprintf('  Total channels: %d | Max relative \\Delta V: %.2f%%\n', ...
    length(vh.meas), 100*max(abs(vi.meas - vh.meas)) / max(abs(vh.meas)));

%% 4. Fast Inverse 3D Reconstruction
fprintf('\n[Step 4/6] Reconstructing 3D Conductivity Distribution (Fast Dual-Formulation)...\n');
solver_opts.hp = 0.08;
solver_opts.prior = 'noser';
solver_opts.noser_exponent = 0.5;

tic;
[imgr, RM, solver_stats] = forearm_fast_solver(vh, vi, J, fmdl, solver_opts);
t_inv = toc;
fprintf('  Dual-formulation inverse solve completed in %.3f s\n', t_inv);

% Compute global performance metrics
recon_diff = imgr.elem_data;
recon_anom = -recon_diff;
recon_anom(recon_anom < 0) = 0;
th_val = 0.25 * max(recon_anom);
recon_mask = recon_anom > th_val;

dice_global = 2 * sum(recon_mask & bone_mask) / (sum(recon_mask) + sum(bone_mask));
true_norm = normalize(imgI.elem_data - imgH.elem_data, 'range');
recon_norm = normalize(recon_diff, 'range');
mae_global = mean(abs(true_norm - recon_norm));

fprintf('  Reconstruction Performance: Global Dice = %.4f | MAE = %.4f\n', dice_global, mae_global);

%% 5. Generate and Export Visualizations
fprintf('\n[Step 5/6] Generating and Saving Publication-Quality Figures...\n');

% Set interactive visibility preference ('off' for headless batch rendering)
use_visible = 'off';

% -------------------------------------------------------------
% Figure 1: 3D Forearm Mesh & Electrode Verification
% -------------------------------------------------------------
fprintf('  -> Generating Figure 1: 3D Forearm Mesh & Electrodes (with Radius & Ulna)...\n');
fig1 = visualize_forearm_mesh(fmdl, 'Visible', use_visible, 'Masks', masks);
savefig(fig1, fullfile(fig_dir, '1_forearm_mesh.fig'));
print(fig1, fullfile(fig_dir, '1_forearm_mesh.png'), '-dpng', '-r300');
close(fig1);

% -------------------------------------------------------------
% Figure 2: Multi-Planar Axial Cross-Sections
% -------------------------------------------------------------
fprintf('  -> Generating Figure 2: Multi-Planar Axial Cross-Sections (5 levels)...\n');
fig2 = visualize_cross_sections(fmdl, imgI, imgr, 'Visible', use_visible);
savefig(fig2, fullfile(fig_dir, '2_cross_sections.fig'));
print(fig2, fullfile(fig_dir, '2_cross_sections.png'), '-dpng', '-r300');
close(fig2);

% -------------------------------------------------------------
% Figure 3: 3D Volumetric Bone Reconstruction
% -------------------------------------------------------------
fprintf('  -> Generating Figure 3: 3D Volumetric Bone Reconstruction...\n');
fig3 = visualize_3d_bones(fmdl, imgI, imgr, 'Visible', use_visible);
savefig(fig3, fullfile(fig_dir, '3_3d_bones.fig'));
print(fig3, fullfile(fig_dir, '3_3d_bones.png'), '-dpng', '-r300');
close(fig3);

% -------------------------------------------------------------
% Figure 4: Voltage Waveforms & Sensitivity Analysis
% -------------------------------------------------------------
fprintf('  -> Generating Figure 4: Voltage Waveforms & Sensitivity Analysis...\n');
fig4 = visualize_voltages(vh, vi, 'Visible', use_visible);
savefig(fig4, fullfile(fig_dir, '4_voltages.fig'));
print(fig4, fullfile(fig_dir, '4_voltages.png'), '-dpng', '-r300');
close(fig4);

% -------------------------------------------------------------
% Figure 5: Electric Potential & Current Density Distribution
% -------------------------------------------------------------
fprintf('  -> Generating Figure 5: Electric Potential & Current Density...\n');
fig5 = visualize_electric_fields(fmdl, imgI, 'StimIndex', 21, 'Visible', use_visible);
savefig(fig5, fullfile(fig_dir, '5_electric_fields.fig'));
print(fig5, fullfile(fig_dir, '5_electric_fields.png'), '-dpng', '-r300');
close(fig5);

%% 6. Pure Coronal (XZ) Absolute Conductivity Slices & Profiles (Figures 12-13)
fprintf('\n[Step 6/6] Rendering Pure Coronal (XZ) Absolute Conductivity Figures...\n');

sigma_flesh = 0.120; % S/m
raw_abs_sigma = sigma_flesh + imgr.elem_data;

nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + ...
             nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

F_abs = scatteredInterpolant(centroids(:,1), centroids(:,2), centroids(:,3), ...
            double(raw_abs_sigma), 'linear', 'nearest');

y_slices = [-1.20, -0.72, -0.24, +0.24, +0.72, +1.20]; % 6 slices (cm)
n_slices = length(y_slices);

nx = 220; nz = 320;
gx = linspace(-5.2, 5.2, nx);
gz = linspace(0.5, 19.5, nz);
[X_grid, Z_grid] = meshgrid(gx, gz);

a_z = 5.0 - (Z_grid / 20.0) * (5.0 - 3.0);
b_z = 4.25 - (Z_grid / 20.0) * (4.25 - 2.25);

c_min = 0.035; % S/m
c_max = 0.125; % S/m

% -------------------------------------------------------------
% Figure 12: Multi-Slice Coronal (XZ) Montage (6 Y-planes)
% -------------------------------------------------------------
fprintf('  -> Generating Figure 12: Pure Coronal (XZ) Absolute Conductivity Montage...\n');
fig12 = figure('Name', 'Reconstructed Absolute Conductivity (Coronal Slices)', ...
               'Position', [50, 50, 1600, 1000], 'Color', 'w', 'Visible', use_visible);

for s = 1:n_slices
    y_val = y_slices(s);
    Y_grid = y_val * ones(size(X_grid));
    in_arm = (X_grid ./ a_z).^2 + (y_val ./ b_z).^2 <= 1.0;

    V_abs = F_abs(X_grid, Y_grid, Z_grid);
    V_abs(~in_arm) = NaN;

    subplot(2, 3, s);
    imagesc(gx, gz, V_abs);
    set(gca, 'YDir', 'normal');
    colormap(gca, 'turbo');
    caxis([c_min, c_max]);
    cb = colorbar;
    cb.Label.String = '\sigma_{recon} (S/m)';
    cb.Label.FontSize = 9;

    axis equal tight;
    xlim([-4.8, 4.8]); ylim([1, 19]);
    ylabel('Z - Longitudinal Axis (cm)', 'FontWeight', 'bold');
    xlabel('X - Lateral Axis (cm)', 'FontWeight', 'bold');
    title(sprintf('Coronal Slice (XZ) at Y = %+.2f cm', y_val), ...
        'FontSize', 11, 'FontWeight', 'bold');
    set(gca, 'Box', 'on', 'FontSize', 9);
end

sgtitle('Reconstructed Absolute Conductivity \sigma (S/m) Across Coronal (XZ) Planes', ...
    'FontSize', 14, 'FontWeight', 'bold');

fig12_file = fullfile(fig_dir, '12_raw_conductivity_xz_slices.png');
exportgraphics(fig12, fig12_file, 'Resolution', 300);
close(fig12);

% -------------------------------------------------------------
% Figure 13: Detailed Central Coronal Slice & 1D Line Cuts
% -------------------------------------------------------------
fprintf('  -> Generating Figure 13: Central Coronal Midplane & Quantitative Profiles...\n');
fig13 = figure('Name', 'Central Coronal Absolute Conductivity & Profiles', ...
               'Position', [60, 60, 1600, 950], 'Color', 'w', 'Visible', use_visible);

y_mid = 0.0;
Y_mid_grid = y_mid * ones(size(X_grid));
in_arm_mid = (X_grid ./ a_z).^2 <= 1.0;

V_abs_mid = F_abs(X_grid, Y_mid_grid, Z_grid);
V_abs_mid(~in_arm_mid) = NaN;

subplot(1, 2, 1);
imagesc(gx, gz, V_abs_mid);
set(gca, 'YDir', 'normal');
colormap(gca, 'turbo');
caxis([c_min, c_max]);
cb_mid = colorbar('Location', 'SouthOutside');
cb_mid.Label.String = 'Reconstructed Absolute Conductivity \sigma_{recon} (S/m)';
cb_mid.Label.FontWeight = 'bold';
cb_mid.Label.FontSize = 10;

axis equal tight;
xlim([-4.8, 4.8]); ylim([1, 19]);
xlabel('X - Lateral Position (cm)', 'FontWeight', 'bold', 'FontSize', 11);
ylabel('Z - Longitudinal Axis (cm)', 'FontWeight', 'bold', 'FontSize', 11);
title({'(a) Central Coronal (XZ) Slice (Y = 0.0 cm)', ...
       'Pure Reconstructed Absolute Conductivity \sigma (S/m)'}, ...
       'FontSize', 12, 'FontWeight', 'bold');
set(gca, 'Box', 'on', 'FontSize', 10);

subplot(2, 2, 2);
hold on;
z_cuts = [5.05, 7.50, 10.00, 12.50, 15.00];
cut_colors = lines(length(z_cuts));
x_line = linspace(-4.0, 4.0, 300);

for k = 1:length(z_cuts)
    zc = z_cuts(k);
    recon_line = F_abs(x_line, zeros(size(x_line)), zc * ones(size(x_line)));
    a_zc = 5.0 - (zc/20.0)*2.0;
    recon_line(abs(x_line) > a_zc) = NaN;

    plot(x_line, recon_line, '-', 'Color', cut_colors(k,:), 'LineWidth', 2.0, ...
        'DisplayName', sprintf('Z = %.2f cm', zc));
end
yline(sigma_flesh, 'k:', 'Reference Baseline (0.12 S/m)', 'LineWidth', 1.0);
hold off;
grid on; set(gca, 'Box', 'on', 'FontSize', 10);
xlabel('Lateral Position X (cm)', 'FontWeight', 'bold');
ylabel('Absolute Conductivity \sigma (S/m)', 'FontWeight', 'bold');
title('(b) Lateral Conductivity Profiles \sigma(X) Across Different Heights', ...
    'FontSize', 11, 'FontWeight', 'bold');
legend('Location', 'SouthWest', 'FontSize', 9);
xlim([-4.0, 4.0]); ylim([0.02, 0.14]);

subplot(2, 2, 4);
hold on;
z_long = linspace(1.5, 18.5, 300);
prof_medial  = F_abs(-1.5 * ones(size(z_long)), zeros(size(z_long)), z_long);
prof_lateral = F_abs(1.5 * ones(size(z_long)), zeros(size(z_long)), z_long);
prof_center  = F_abs(zeros(size(z_long)), zeros(size(z_long)), z_long);

plot(z_long, prof_medial, 'b-', 'LineWidth', 2.0, 'DisplayName', 'Medial Shaft (X = -1.5 cm)');
plot(z_long, prof_lateral, 'r-', 'LineWidth', 2.0, 'DisplayName', 'Lateral Shaft (X = +1.5 cm)');
plot(z_long, prof_center, 'g--', 'LineWidth', 1.5, 'DisplayName', 'Center Corridor (X = 0.0 cm)');

yline(sigma_flesh, 'k:', 'Reference Baseline (0.12 S/m)', 'LineWidth', 1.0);
hold off;
grid on; set(gca, 'Box', 'on', 'FontSize', 10);
xlabel('Longitudinal Axis Z (cm)', 'FontWeight', 'bold');
ylabel('Absolute Conductivity \sigma (S/m)', 'FontWeight', 'bold');
title('(c) Longitudinal Profiles \sigma(Z) Down Forearm Axis', ...
    'FontSize', 11, 'FontWeight', 'bold');
legend('Location', 'SouthEast', 'FontSize', 9);
xlim([1.5, 18.5]); ylim([0.02, 0.14]);

fig13_file = fullfile(fig_dir, '13_coronal_midplane_quantitative.png');
exportgraphics(fig13, fig13_file, 'Resolution', 300);
close(fig13);

fprintf('\nAll visualizations generated and saved successfully!\n');
fprintf('Figures exported to: %s\n', fig_dir);
fprintf('  1. 1_forearm_mesh.png / .fig\n');
fprintf('  2. 2_cross_sections.png / .fig\n');
fprintf('  3. 3_3d_bones.png / .fig\n');
fprintf('  4. 4_voltages.png / .fig\n');
fprintf('  5. 5_electric_fields.png / .fig\n');
fprintf(' 12. 12_raw_conductivity_xz_slices.png\n');
fprintf(' 13. 13_coronal_midplane_quantitative.png\n');

% Copy to brain artifacts directory
artifact_dir = 'C:\Users\hugo\.gemini\antigravity\brain\140743ea-0c91-4618-878c-486806034d28';
if exist(artifact_dir, 'dir')
    f_names = {'1_forearm_mesh.png', '2_cross_sections.png', '3_3d_bones.png', ...
               '4_voltages.png', '5_electric_fields.png', ...
               '12_raw_conductivity_xz_slices.png', '13_coronal_midplane_quantitative.png'};
    for f_idx = 1:length(f_names)
        src_f = fullfile(fig_dir, f_names{f_idx});
        dst_f = fullfile(artifact_dir, f_names{f_idx});
        if exist(src_f, 'file')
            copyfile(src_f, dst_f);
        end
    end
    fprintf('Copied generated PNG figures directly to Brain Artifacts directory.\n');
end
fprintf('========================================================================\n');
