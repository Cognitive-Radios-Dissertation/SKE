% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Knife Edge Diffraction with Fresnel Integrals and Effective Earth Radius

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

k_factor = 4/3;        % Effective Earth Radius Factor
R_e_true = 6371e3;     % True Earth Radius (m)
R_e = k_factor * R_e_true; % Effective Earth Radius

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_ground_elev = get_terrain_height(tx_x);
tx_h_msl = tx_ground_elev + h_tx_agl; % MSL: Mean Sea Level (or reference plane)

fprintf('Simulating Path Loss...\n');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_ground_elev = get_terrain_height(rx_x);
    rx_h_msl = rx_ground_elev + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_h_msl - tx_h_msl)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % We check points between Tx and Rx to find the dominant obstacle
    % We need enough resolution to capture the hill peak
    num_check_points = 1000;
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Distances
        d1 = x_check - tx_x;    % Distance from Tx
        d2 = rx_x - x_check;    % Distance from Rx (to obstacle)

        % Calculate Earth Curvature "Bulge" at each point
        % h_bulge = (d1 * d2) / (2 * R_e)
        h_bulge = (d1 .* d2) / (2 * R_e);

        % Effective Obstacle Height (MSL + Bulge)
        h_obs_eff = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Height at x
        % Linear interpolation between Tx and Rx heights
        h_los = tx_h_msl + (rx_h_msl - tx_h_msl) .* (d1 ./ d);

        % Clearance h (vertical distance from LOS to Obstacle)
        % Positive h means obstruction (obstacle above LOS)
        h_clearance = h_obs_eff - h_los;

        % Fresnel-Kirchhoff diffraction parameter v (nu)
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_clearance .* sqrt((2/lambda) .* ((1./d1) + (1./d2)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        L_d = calculate_diffraction_loss(nu_max);
    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 800], 'Name', 'Knife Edge Diffraction Analysis');

% Subplot 1: Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, h_{tx}=' num2str(h_tx_agl) 'm, h_{rx}=' num2str(h_rx_agl) 'm)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with Earth Curvature Visualization (for max distance)
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the max distance link to visualize the effective geometry
% Note: Visually representing curvature on a flat plot is tricky.
% Standard approach: Plot flat earth, curve the LOS?
% Or Plot curved earth (via bulge) and straight LOS?
% We will plot Effective Terrain = Terrain + Bulge for the MAX distance link context.
% This shows what the wave "sees" relative to a straight line chord.

d_demo = max_dist;
h_bulge_demo = (x_full .* (d_demo - x_full)) ./ (2 * R_e);
y_effective_terrain = y_terrain_full + h_bulge_demo;

% Plot Effective Terrain
area(x_full/1000, y_effective_terrain, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2], 'DisplayName', 'Effective Terrain (w/ Earth Curvature)');
hold on;
% Plot Original Terrain (dashed)
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1, 'DisplayName', 'Physical Terrain (Flat Earth Ref)');

% Plot Tx
plot(tx_x/1000, tx_h_msl, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');
text(tx_x/1000, tx_h_msl + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_ground_demo = get_terrain_height(rx_x_demo);
rx_h_demo = rx_ground_demo + h_rx_agl;
plot(rx_x_demo/1000, rx_h_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');
text(rx_x_demo/1000, rx_h_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_h_msl, rx_h_demo], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Line of Sight');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Geometry for 10km Link (Curved Earth transformed to Flat LOS)');
legend('Location', 'best');
ylim([-50, max(y_effective_terrain) + 100]);

disp('Simulation Complete.');

% --- Local Functions ---

function L_d = calculate_diffraction_loss(nu)
    % Calculate diffraction loss using Fresnel integrals
    % L_d = -20 * log10( |F(nu)| )

    [C, S] = fresnel_integrals(nu);

    % F(nu) = (1+i)/2 * [ (0.5 - C) - i(0.5 - S) ]
    % Magnitude |F(nu)| = 1/sqrt(2) * sqrt((0.5-C)^2 + (0.5-S)^2)

    real_part = 0.5 - C;
    imag_part = 0.5 - S; % Note: (0.5 - S) or (S - 0.5) squared is same.

    mag_F = (1 / sqrt(2)) * sqrt(real_part.^2 + imag_part.^2);

    % Convert to dB
    % Avoid log(0)
    if mag_F < 1e-10
        L_d = 100; % High loss cap
    else
        L_d = -20 * log10(mag_F);
    end
end

function [C, S] = fresnel_integrals(nu)
    % Calculates Fresnel integrals C(nu) and S(nu)
    % Uses arrayfun to handle vector inputs with integral function

    C = zeros(size(nu));
    S = zeros(size(nu));

    % Define integrand functions
    fun_C = @(t) cos(pi * t.^2 / 2);
    fun_S = @(t) sin(pi * t.^2 / 2);

    for i = 1:numel(nu)
        val = nu(i);
        C(i) = integral(fun_C, 0, val);
        S(i) = integral(fun_S, 0, val);
    end
end
