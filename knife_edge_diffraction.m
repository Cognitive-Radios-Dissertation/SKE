% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
%
% This script calculates path loss using Free Space Path Loss (FSPL) combined
% with Single Knife Edge diffraction over a terrain profile.
% It incorporates:
% - Effective Earth Radius correction (k = 4/3).
% - Exact Fresnel Integral calculations for diffraction loss.
% - Support for negative path loss (gain) in the lit region.

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;       % Frequency in Hz
c_mps = 3e8;              % Speed of light (m/s)
lambda_m = c_mps / f_Hz;  % Wavelength (m)

h_tx_agl_m = 52.0;        % Transmitter height above ground (m)
h_rx_agl_m = 2.4;         % Receiver height above ground (m)

max_dist_m = 10000;       % Simulation distance (m)
step_dist_m = 100;        % Step size for receiver position (m)

% Physical constants for Earth curvature
R_earth_m = 6371000;      % Earth radius (m)
k_factor = 4/3;           % Standard atmospheric refraction
R_eff_m = k_factor * R_earth_m;

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_z_m = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances_m = 100:step_dist_m:max_dist_m;
path_losses_dB = zeros(size(rx_distances_m));
diffraction_losses_dB = zeros(size(rx_distances_m));
fspl_losses_dB = zeros(size(rx_distances_m));

tx_x_m = 0;
tx_z_ground_m = get_terrain_z_m(tx_x_m);
tx_z_total_m = tx_z_ground_m + h_tx_agl_m;

fprintf('Starting simulation for f = %g MHz...\n', f_MHz);

for i = 1:length(rx_distances_m)
    d_m = rx_distances_m(i);

    rx_x_m = d_m;
    rx_z_ground_m = get_terrain_z_m(rx_x_m);
    rx_z_total_m = rx_z_ground_m + h_rx_agl_m;

    % 1. Free Space Path Loss (FSPL)
    dist_3d_m = sqrt((rx_x_m - tx_x_m)^2 + (rx_z_total_m - tx_z_total_m)^2);
    L_fs_dB = 20 * log10(dist_3d_m) + 20 * log10(f_Hz) - 147.55;

    % 2. Diffraction Loss with Earth Curvature

    % We need to find the point with maximum diffraction parameter v (nu)
    % Check terrain points between Tx and Rx
    num_check_points = 200; % Sufficient resolution
    x_vec_m = linspace(tx_x_m, rx_x_m, num_check_points);

    if length(x_vec_m) > 2
        x_vec_m = x_vec_m(2:end-1); % Exclude Tx and Rx

        % Calculate Earth Bulge for this specific link distance d_m
        % The bulge is relative to the straight chord connecting Tx and Rx x-coordinates
        h_bulge_m = (x_vec_m .* (d_m - x_vec_m)) ./ (2 * R_eff_m);

        z_terrain_m = get_terrain_z_m(x_vec_m);
        z_eff_obstacle_m = z_terrain_m + h_bulge_m;

        % Line of Sight (LOS) calculation
        % Straight line between Tx and Rx total heights
        slope = (rx_z_total_m - tx_z_total_m) / (rx_x_m - tx_x_m);
        z_los_m = tx_z_total_m + slope .* (x_vec_m - tx_x_m);

        % Calculate clearance h of effective obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec_m = z_eff_obstacle_m - z_los_m;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        d1_m = x_vec_m - tx_x_m;
        d2_m = rx_x_m - x_vec_m;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        term_geom = (2/lambda_m) .* ((1./d1_m) + (1./d2_m));
        nu_vec = h_vec_m .* sqrt(term_geom);

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        % C(v) = integral of cos(pi*t^2/2) from 0 to v
        % S(v) = integral of sin(pi*t^2/2) from 0 to v

        % Using MATLAB's integral function
        fun_c = @(t) cos(pi .* t.^2 ./ 2);
        fun_s = @(t) sin(pi .* t.^2 ./ 2);

        try
            C_val = integral(fun_c, 0, nu_max);
            S_val = integral(fun_s, 0, nu_max);

            % Complex Fresnel Integral F(v) calculation
            % The field strength relative to free space is given by:
            % E/E0 = F(v) = ((1+j)/2) * [ (0.5 - C(v)) - j(0.5 - S(v)) ]
            % This is derived from the integration from v to infinity.

            real_part = 0.5 - C_val;
            imag_part = 0.5 - S_val;

            factor = (1 + 1i) / 2;
            term = real_part - 1i * imag_part;

            field_ratio = abs(factor * term);

            % Path Loss (Diffraction)
            % L_d = -20 * log10( |E/E0| )
            % If field_ratio > 1 (constructive interference), L_d is negative (gain).
            % If field_ratio < 1 (blocking), L_d is positive (loss).

            if field_ratio < 1e-10
                field_ratio = 1e-10; % Avoid log(0)
            end

            L_d_dB = -20 * log10(field_ratio);

        catch
            L_d_dB = 0; % Fallback
        end
    else
        L_d_dB = 0;
    end

    path_losses_dB(i) = L_fs_dB + L_d_dB;
    diffraction_losses_dB(i) = L_d_dB;
    fspl_losses_dB(i) = L_fs_dB;
end

% --- Plotting ---
% Figure setup
figure('Position', [100, 100, 1000, 800], 'Name', 'Knife Edge Diffraction');

% Subplot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances_m/1000, path_losses_dB, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances_m/1000, fspl_losses_dB, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS (Effective Earth)
subplot(2, 1, 2);

% Recompute geometry for the full plot (max distance)
x_full_m = linspace(0, max_dist_m, 1000);
h_bulge_full_m = (x_full_m .* (max_dist_m - x_full_m)) ./ (2 * R_eff_m);
z_terrain_full_m = get_terrain_z_m(x_full_m);
z_eff_full_m = z_terrain_full_m + h_bulge_full_m;

% Area plot for effective terrain
area(x_full_m/1000, z_eff_full_m, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full_m/1000, z_terrain_full_m, 'g--', 'LineWidth', 1); % Actual terrain

% Plot Tx
plot(tx_x_m/1000, tx_z_total_m, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x_m/1000, tx_z_total_m + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo_m = max_dist_m;
rx_z_demo_m = get_terrain_z_m(rx_x_demo_m) + h_rx_agl_m; % Note: bulge is 0 at endpoints
plot(rx_x_demo_m/1000, rx_z_demo_m, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo_m/1000, rx_z_demo_m + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS Line
line([tx_x_m/1000, rx_x_demo_m/1000], [tx_z_total_m, rx_z_demo_m], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Earth Profile (k=4/3) at Max Distance');
legend('Effective Terrain', 'Actual Terrain', 'Tx', 'Rx', 'LOS', 'Location', 'SouthOutside');

% Adjust Y limits to show curvature
max_h = max([max(z_eff_full_m), tx_z_total_m, rx_z_demo_m]);
ylim([-50, max_h + 100]);

disp('Simulation Complete.');
