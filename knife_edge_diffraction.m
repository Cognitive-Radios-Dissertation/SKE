% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;                  % Speed of light (m/s)
lambda_m = c / f_Hz;      % Wavelength (m)

h_tx_agl_m = 52.0;        % Transmitter height above ground (m)
h_rx_agl_m = 2.4;         % Receiver height above ground (m)

k_factor = 4/3;           % Standard atmosphere refraction
R_e_m = 6371000;          % Earth Radius (m)
R_eff_m = k_factor * R_e_m; % Effective Earth Radius

max_dist_m = 10000;       % Simulation distance (m)
step_dist_m = 100;        % Step size for receiver position (m)

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances_m = 100:step_dist_m:max_dist_m;
path_losses_dB = zeros(size(rx_distances_m));
diffraction_losses_dB = zeros(size(rx_distances_m));
fspl_losses_dB = zeros(size(rx_distances_m));

tx_x_m = 0;
tx_y_terrain_m = get_terrain_height(tx_x_m);
tx_y_abs_m = tx_y_terrain_m + h_tx_agl_m;

% Define Fresnel Integrals using MATLAB's integral function
% C(x) = integral cos(pi*t^2/2) dt from 0 to x
fresnelC = @(x) integral(@(t) cos(pi*t.^2/2), 0, x);
% S(x) = integral sin(pi*t^2/2) dt from 0 to x
fresnelS = @(x) integral(@(t) sin(pi*t.^2/2), 0, x);

disp('Starting simulation...');

for i = 1:length(rx_distances_m)
    d_m = rx_distances_m(i);

    rx_x_m = d_m;
    rx_y_terrain_m = get_terrain_height(rx_x_m);
    rx_y_abs_m = rx_y_terrain_m + h_rx_agl_m;

    % 1. Free Space Path Loss (FSPL)
    dist_3d_m = sqrt((rx_x_m - tx_x_m)^2 + (rx_y_abs_m - tx_y_abs_m)^2);
    L_fs_dB = 32.44 + 20 * log10(dist_3d_m / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d_m / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check_m = linspace(tx_x_m, rx_x_m, num_check_points);

    % Exclude endpoints to avoid division by zero or checking Tx/Rx themselves
    if length(x_check_m) > 2
        x_check_m = x_check_m(2:end-1);
        y_terrain_check_m = get_terrain_height(x_check_m);

        % Calculate Earth Bulge for effective earth model
        % d1 = distance from Tx (horizontal approx)
        d1_m = x_check_m - tx_x_m;
        % d2 = distance to Rx (horizontal approx)
        d2_m = rx_x_m - x_check_m;

        h_bulge_m = (d1_m .* d2_m) / (2 * R_eff_m);

        % Effective Terrain Height (Terrain + Bulge)
        y_effective_m = y_terrain_check_m + h_bulge_m;

        % Line of Sight (LOS) Line (straight line on effective earth model)
        % Connects Tx and Rx
        slope = (rx_y_abs_m - tx_y_abs_m) / (rx_x_m - tx_x_m);
        y_los_check_m = tx_y_abs_m + slope .* (x_check_m - tx_x_m);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec_m = y_effective_m - y_los_check_m;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec_m .* sqrt((2/lambda_m) .* ((1./d1_m) + (1./d2_m)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        C_val = fresnelC(nu_max);
        S_val = fresnelS(nu_max);

        % Complex field strength relative to free space E/E0
        % E/E0 = ((1+j)/2) * [ (0.5 - C) - j*(0.5 - S) ]
        real_part = 0.5 - C_val;
        imag_part = 0.5 - S_val;

        E_rel = ((1 + 1i) / 2) * (real_part - 1i * imag_part);

        % Loss in dB is -20 * log10(|E/E0|)
        % Note: If field is stronger (constructive interference), loss is negative (gain).
        L_d_dB = -20 * log10(abs(E_rel));

    else
        L_d_dB = 0;
    end

    path_losses_dB(i) = L_fs_dB + L_d_dB;
    diffraction_losses_dB(i) = L_d_dB;
    fspl_losses_dB(i) = L_fs_dB;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 800]);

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

% Subplot 2: Terrain Profile with LOS
subplot(2, 1, 2);
% For the demo, show the longest path geometry
x_full_m = linspace(0, max_dist_m, 1000);
y_terrain_full_m = get_terrain_height(x_full_m);

% Calculate Effective Terrain for the full path (Tx at 0, Rx at max_dist)
d1_full = x_full_m;
d2_full = max_dist_m - x_full_m;
h_bulge_full = (d1_full .* d2_full) / (2 * R_eff_m);
y_effective_full = y_terrain_full_m + h_bulge_full;

% Area plot for physical terrain
area(x_full_m/1000, y_terrain_full_m, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2], 'DisplayName', 'Physical Terrain');
hold on;

% Plot Effective Terrain
plot(x_full_m/1000, y_effective_full, 'm--', 'LineWidth', 1.5, 'DisplayName', 'Effective Terrain (k=4/3)');

% Plot Tx
plot(tx_x_m/1000, tx_y_abs_m, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');

% Plot Rx at max distance for visualization
rx_x_demo_m = max_dist_m;
rx_y_demo_terrain = get_terrain_height(rx_x_demo_m);
rx_y_demo_abs = rx_y_demo_terrain + h_rx_agl_m;
plot(rx_x_demo_m/1000, rx_y_demo_abs, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

% Draw LOS (straight line in effective earth model)
line([tx_x_m/1000, rx_x_demo_m/1000], [tx_y_abs_m, rx_y_demo_abs], 'Color', 'r', 'LineStyle', '--', 'DisplayName', 'LOS');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile and Setup (Effective Earth Model)');
ylim([-10, max(y_effective_full) + 100]);
legend('Location', 'best');

disp('Simulation Complete.');
