% Single Knife Edge Diffraction Simulation over Terrain
%
% This script simulates the path loss of a radio signal over a synthetic terrain
% using the Single Knife Edge (SKE) diffraction model.
%
% Physics & Math:
% 1. Free Space Path Loss (FSPL): Baseline loss without obstacles.
%    FSPL(dB) = 32.44 + 20*log10(f_MHz) + 20*log10(d_km)
%
% 2. Fresnel-Kirchhoff Diffraction Parameter (v or nu):
%    Determines the level of obstruction by the terrain.
%    v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
%    where:
%      h  = height of the obstacle above the Line of Sight (LOS)
%      d1 = distance from Tx to obstacle
%      d2 = distance from obstacle to Rx
%      lambda = wavelength
%
% 3. Diffraction Loss (L_d):
%    Calculated using Lee's Approximation for the Fresnel integral.
%    L_d(dB) = 0 for v < -0.78 (clearance > 0.6 Fresnel zones)
%    L_d(dB) = 6.9 + 20*log10(sqrt((v-0.1)^2 + 1) + v - 0.1) otherwise.
%
% Total Path Loss = FSPL + L_d

clear; clc; close all;

% --- Configuration Parameters ---
f_MHz = 970;           % Frequency in MHz
h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

% Simulation settings
max_dist = 10000;      % Total simulation distance (m)
step_dist = 100;       % Step size for receiver positioning (m)

% Constants
c = 3e8;               % Speed of light (m/s)
f = f_MHz * 1e6;       % Frequency in Hz
lambda = c / f;        % Wavelength (m)

fprintf('Simulation Parameters:\n');
fprintf('  Frequency: %.1f MHz (Lambda = %.3f m)\n', f_MHz, lambda);
fprintf('  Tx Height: %.1f m\n', h_tx_agl);
fprintf('  Rx Height: %.1f m\n', h_rx_agl);

% --- Terrain Definition ---
% Synthetic Gaussian hill centered at 5 km
% Height: 100 m, Standard Deviation (width param): 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation Loop ---
rx_distances = 100:step_dist:max_dist; % Avoid 0 distance
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Transmitter position (fixed)
tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

for i = 1:length(rx_distances)
    d = rx_distances(i);

    % Receiver position (moving)
    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Calculate Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Calculate Knife Edge Diffraction Loss
    % We scan the terrain between Tx and Rx to find the dominant obstacle.
    % The point with the maximum Fresnel parameter 'v' is the dominant knife edge.

    % Define points to check between Tx and Rx
    % Resolution: check approximately every 10m
    num_check_points = ceil(d / 10);
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude start (Tx) and end (Rx) points
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Calculate LOS height at each check point
        % Line equation: y - y1 = m * (x - x1)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate obstruction height 'h' relative to LOS
        % h > 0 implies the terrain is above the LOS (blockage)
        h_vec = y_terrain_check - y_los_check;

        % Distances from obstacle to endpoints
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter 'v'
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % The dominant obstacle corresponds to the maximum v
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss J(v) using Lee's Approximation
        if nu_max <= -0.78
            % Sufficient clearance (approx 0.6 * First Fresnel Zone radius)
            % Diffraction loss is negligible.
            L_d = 0;
        else
            v_val = nu_max;
            L_d = 6.9 + 20 * log10(sqrt((v_val - 0.1)^2 + 1) + v_val - 0.1);
        end
    else
        % No intermediate points (very short distance)
        L_d = 0;
    end

    % Total Path Loss
    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Visualization ---
figure('Name', 'Single Knife Edge Diffraction Analysis', 'Color', 'w');

% Subplot 1: Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)', 'FontSize', 12);
ylabel('Path Loss (dB)', 'FontSize', 12);
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)'], 'FontSize', 14);
legend({'Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss (FSPL)'}, 'Location', 'best');
xlim([0, max_dist/1000]);

% Subplot 2: Terrain Profile and Geometry
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Plot Terrain Area
area(x_full/1000, y_terrain_full, 'FaceColor', [0.8 0.9 0.8], 'EdgeColor', [0.4 0.6 0.4]);
hold on;

% Plot Transmitter
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 30, 'Tx (52m)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');

% Plot a Receiver at the far end (Example)
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 30, 'Rx (2.4m)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');

% Draw LOS for the demo receiver
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);

grid on;
xlabel('Distance (km)', 'FontSize', 12);
ylabel('Elevation (m)', 'FontSize', 12);
title('Terrain Profile and Link Geometry', 'FontSize', 14);
ylim([-10, max(y_terrain_full) + 150]);
xlim([0, max_dist/1000]);

fprintf('Simulation Complete.\n');
