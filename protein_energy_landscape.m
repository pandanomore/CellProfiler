% Protein energy landscape under different tensions (3D heatmap)
% X-axis: extension length; Y-axis: force (pN); Z-axis: free energy

clear; clc;

% Parameters
length_min = 0;   % nm
length_max = 30;  % nm
force_min = 0;    % pN
force_max = 20;   % pN

n_length = 200;
n_force = 60;

x = linspace(length_min, length_max, n_length);
F = linspace(force_min, force_max, n_force);

[X, FF] = meshgrid(x, F);

% State definitions (no fixed well positions)

% FJC parameters for folded elastic energy (rigid 5 nm chain)
L_fjc = 5; % nm (freely-jointed chain contour length)
b_fjc = 1.0; % nm (Kuhn length)

% FJC parameters for folded dimer elastic energy (rigid 10 nm chain)
L_fjc_dimer = 10; % nm (freely-jointed chain contour length)
b_fjc_dimer = 1.0; % nm (Kuhn length)

% WLC parameters for unfolded elastic energy
L_c = 100; % contour length (nm)
L_p = 0.6; % persistence length (nm)

% Free-energy baselines at zero force
E_fold_0 = -20;   % kBT (deep folded basin)
E_fold_0_dimer = -40; % kBT (deep folded dimer basin)

% Force coupling: work term uses reaction coordinate (length)

% Folded-state penalty beyond rigid length to avoid extra well
folded_penalty_strength = 5; % kBT/nm^2
folded_penalty_strength_dimer = 5; % kBT/nm^2

% FJC elastic energy for folded state (force integrated over extension)
z_fjc = x ./ L_fjc;
z_fjc = min(max(z_fjc, 0), 0.99);
f_fjc = (1 / b_fjc) * (z_fjc .* (3 - z_fjc.^2) ./ (1 - z_fjc.^2));
E_fjc_1d = cumtrapz(x, f_fjc);
E_fjc = repmat(E_fjc_1d, numel(F), 1);

% FJC elastic energy for folded dimer state (force integrated over extension)
z_fjc_dimer = x ./ L_fjc_dimer;
z_fjc_dimer = min(max(z_fjc_dimer, 0), 0.99);
f_fjc_dimer = (1 / b_fjc_dimer) * (z_fjc_dimer .* (3 - z_fjc_dimer.^2) ./ (1 - z_fjc_dimer.^2));
E_fjc_dimer_1d = cumtrapz(x, f_fjc_dimer);
E_fjc_dimer = repmat(E_fjc_dimer_1d, numel(F), 1);

% WLC elastic energy for unfolded state (force integrated over extension)
z = x ./ L_c;
z = min(max(z, 0), 0.95); % avoid divergence near Lc
f_wlc = (1 / L_p) * (1 ./ (4 * (1 - z).^2) - 1 / 4 + z);
E_wlc_1d = cumtrapz(x, f_wlc);
E_wlc = repmat(E_wlc_1d, numel(F), 1);

% Compute energy landscape (force-dependent FJC/WLC energies)
kBT = 4.1; % pN*nm
folded_penalty = folded_penalty_strength * max(0, X - L_fjc) .^ 2;
folded_penalty_dimer = folded_penalty_strength_dimer * max(0, X - L_fjc_dimer) .^ 2;
E_fjc_force = E_fjc - (FF .* X) / kBT;
E_fjc_force_dimer = E_fjc_dimer - (FF .* X) / kBT;
E_wlc_force = E_wlc - (FF .* X) / kBT;
E_fold = E_fold_0 + E_fjc_force + folded_penalty;
E_fold_dimer = E_fold_0_dimer + E_fjc_force_dimer + folded_penalty_dimer;
E_unfold = E_wlc_force;

% Smoothly merge wells (soft-min with stronger smoothing for Gaussian-like cusp)
merge_smoothness = 0.15;
E_merge = -(1 / merge_smoothness) * log(exp(-merge_smoothness * E_fold) + exp(-merge_smoothness * E_unfold));
E_merge_dimer = -(1 / merge_smoothness) * log(exp(-merge_smoothness * E_fold_dimer) + exp(-merge_smoothness * E_unfold));
E_total = E_merge;
E_total_dimer = E_merge_dimer;

% Plot 3D heatmap
figure('Color', 'w');
tiledlayout(1, 2, 'TileSpacing', 'compact');

nexttile;
surf(X, FF, E_total, 'EdgeColor', 'none', 'FaceAlpha', 0.8);
hold on;
surf(X, FF, E_total_dimer, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
view(45, 30);
colormap(parula);
colorbar;
set(gca, 'Color', 'w');

xlabel('Extension length (nm)');
ylabel('Force (pN)');
zlabel('Free energy (k_B T)');

% Add a reference line at 10 pN
hold on;
[~, idx10] = min(abs(F - 10));
plot3(x, F(idx10) * ones(size(x)), E_total(idx10, :), 'k-', 'LineWidth', 1.2);
plot3(x, F(idx10) * ones(size(x)), E_total_dimer(idx10, :), 'k--', 'LineWidth', 1.2);
text(length_min + 1, 10, max([E_total(:); E_total_dimer(:)]) * 0.8, '10 pN slice', 'Color', 'k');

% 1D energy landscape slices like the schematic
nexttile;
hold on;
set(gca, 'Color', 'w');
force_slices = [0, 5, 10, 15];
colors = [0.2 0.2 0.8; 0.6 0.2 0.8; 0.2 0.6 0.8; 0.1 0.1 0.1];
for i = 1:numel(force_slices)
    [~, idx] = min(abs(F - force_slices(i)));
    plot(x, E_total(idx, :), 'LineWidth', 1.5, 'Color', colors(i, :));
    plot(x, E_total_dimer(idx, :), '--', 'LineWidth', 1.5, 'Color', colors(i, :));
    [~, fold_min_idx] = min(E_fold(idx, :));
    [~, unfold_min_idx] = min(E_unfold(idx, :));
    [~, fold_dimer_min_idx] = min(E_fold_dimer(idx, :));
    scatter(x(fold_min_idx), E_fold(idx, fold_min_idx), 24, colors(i, :), 'v', 'filled');
    scatter(x(unfold_min_idx), E_unfold(idx, unfold_min_idx), 24, colors(i, :), '^', 'filled');
    scatter(x(fold_dimer_min_idx), E_fold_dimer(idx, fold_dimer_min_idx), 24, colors(i, :), 'o', 'filled');
end
xlabel('Extension length (nm)');
ylabel('Free energy (k_B T)');
legend({'Zero Force', 'Zero Force (dimer)', 'Small Force', 'Small Force (dimer)', ...
    'Critical Force', 'Critical Force (dimer)', 'Big Force', 'Big Force (dimer)'}, ...
    'Location', 'northwest');
title('一维能量面切片示意');

% Title (Chinese)
sgtitle('蛋白质在不同张力下的自由能面 (三维热图示意)');

% Save figure for quick inspection
saveas(gcf, 'protein_energy_landscape.png');

% Notes:
% - Elastic energies are obtained by integrating force over extension.
% - Folded basin uses a 5 nm FJC; unfolded basin uses a 100 nm WLC.
% - Folded dimer basin uses a 10 nm FJC with a -40 kBT baseline.
% - Folded basins are confined near their contour lengths by penalties.
% - Force contributes via -F * x / kBT inside the FJC/WLC energies.
