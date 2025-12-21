% Single Knife Edge Diffraction Simulation over Terrain
% "Good Physical and Mathematical" Implementation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

clear; clc; close all;

% --- 1. System Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 299792458;         % Speed of light (m/s) (Exact)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

% Earth Parameters for "Good Physical" Model
% Using Effective Earth Radius to account for atmospheric refraction
R_earth = 6371e3;      % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
Re = k_factor * R_earth; % Effective Earth Radius

% Simulation Settings
max_dist = 10000;      % Simulation distance (m) (10 km)
step_dist = 50;        % Resolution for Rx positions

% --- 2. Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
terrain_func = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- 3. Simulation Loop ---
rx_distances = 100:step_dist:max_dist;

% Pre-allocate arrays
path_loss_total = zeros(size(rx_distances));
path_loss_fspl = zeros(size(rx_distances));
path_loss_diff = zeros(size(rx_distances));
nu_values = zeros(size(rx_distances));

% Transmitter position (fixed)
tx_x = 0;
tx_y_ground = terrain_func(tx_x);
tx_y_abs = tx_y_ground + h_tx_agl; % Absolute altitude

fprintf('Running simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d_total = rx_distances(i);

    % Receiver position (moving)
    rx_x = d_total;
    rx_y_ground = terrain_func(rx_x);
    rx_y_abs = rx_y_ground + h_rx_agl;

    % Free Space Path Loss (FSPL)
    % L_fspl = 20*log10(d) + 20*log10(f) + 20*log10(4*pi/c)
    dist_3d = sqrt(d_total^2 + (rx_y_abs - tx_y_abs)^2);
    L_fspl = 20*log10(dist_3d) + 20*log10(f) - 147.55;

    % Knife Edge Diffraction Calculation
    % We search for the obstruction with the maximum Fresnel parameter v (nu)

    % Check terrain points between Tx and Rx
    % Resolution of terrain check: every 10 meters
    x_test = 10:10:(d_total - 10);

    if isempty(x_test)
        L_diff = 0;
        nu_max = -99;
    else
        % Terrain height at test points
        y_test_ground = terrain_func(x_test);

        % 1. Calculate the LOS line height at each test point (Flat Earth Geometry for line)
        slope = (rx_y_abs - tx_y_abs) / d_total;
        y_los = tx_y_abs + slope * x_test;

        % 2. Calculate Earth Curvature correction (Bulge)
        % For a flat earth coordinate system where x is distance along surface,
        % the earth curvature appears as a bulge upwards relative to the chord.
        % h_bulge = x * (d - x) / (2 * Re)
        earth_bulge = (x_test .* (d_total - x_test)) / (2 * Re);

        % 3. Effective obstacle height relative to LOS
        % The physical obstacle height is y_test_ground
        % The effective obstruction height h includes the earth bulge
        % h = (Obstacle_Height + Earth_Bulge) - LOS_Height
        h_eff = (y_test_ground + earth_bulge) - y_los;

        % 4. Fresnel Parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        % d1 = x_test, d2 = d_total - x_test
        nu_vec = h_eff .* sqrt( (2/lambda) .* (1./x_test + 1./(d_total - x_test)) );

        % Find the dominant obstacle (max v)
        [nu_max, idx_max] = max(nu_vec);

        % 5. Calculate Diffraction Loss using exact Fresnel Integrals
        L_diff = compute_diffraction_loss_fresnel(nu_max);
    end

    path_loss_diff(i) = L_diff;
    path_loss_fspl(i) = L_fspl;
    path_loss_total(i) = L_fspl + L_diff;
    nu_values(i) = nu_max;
end

% --- 4. Plotting ---
figure('Name', 'Knife Edge Diffraction Analysis', 'NumberTitle', 'off');

% Plot 1: Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_loss_total, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, path_loss_fspl, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Re_{eff} \approx ' num2str(Re/1000, '%.0f') ' km)']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'Best');

% Plot 2: Terrain Profile with Earth Curvature Visualization (for max distance)
subplot(2, 1, 2);
% To properly visualize the "Physical" scenario with Earth curvature,
% we can plot the heights relative to the curved earth surface,
% or plot on a flat x-axis and show the LOS as curved.
% Here, we plot on a flat x-axis (distance) and show the terrain + earth bulge.
% This represents the geometry "unrolled" but preserving relative heights.

x_terrain = 0:10:max_dist;
y_terrain_flat = terrain_func(x_terrain);
% Add bulge for the FULL link distance (Tx to max_dist) to show the "Horizon" effect relative to a flat line?
% No, the bulge depends on the specific Tx-Rx link.
% We will visualize the scenario for the FARTHEST Rx position.
d_final = max_dist;
bulge_final = (x_terrain .* (d_final - x_terrain)) / (2 * Re);

y_terrain_effective = y_terrain_flat + bulge_final;

area(x_terrain/1000, y_terrain_effective, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Terrain + Earth Bulge');
hold on;
plot(x_terrain/1000, y_terrain_effective, 'k-', 'LineWidth', 1);

% Plot Tx
plot(0, tx_y_abs, 'b^', 'MarkerFaceColor', 'b', 'MarkerSize', 8, 'DisplayName', 'Tx');

% Plot Rx (at max distance)
rx_x_final = max_dist;
% The Rx is at terrain height + h_rx, but in this "effective" view, terrain is shifted by bulge.
% At endpoints (0 and d_final), bulge is 0. So Rx height is just y_ground + h_rx
rx_y_final = terrain_func(rx_x_final) + h_rx_agl;
plot(rx_x_final/1000, rx_y_final, 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8, 'DisplayName', 'Rx');

% Plot Straight LOS Line (Tx to Rx)
line([0, rx_x_final/1000], [tx_y_abs, rx_y_final], 'Color', 'g', 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Line of Sight');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Terrain Profile (Curved Earth Transformed)');
legend('show', 'Location', 'SouthWest');
ylim([min(y_terrain_effective)-20, max([tx_y_abs, rx_y_final, max(y_terrain_effective)]) + 50]);


% --- Helper Functions ---

function L_dB = compute_diffraction_loss_fresnel(v)
    % Computes diffraction loss in dB using exact Fresnel integrals
    % Based on ITU-R P.526-15 formula for single knife-edge
    % J(v) = -20 * log10( sqrt( (1-C-S)^2 + (C-S)^2 ) / 2 )

    % C(v) = integral_0^v cos(pi*t^2/2) dt
    % S(v) = integral_0^v sin(pi*t^2/2) dt

    % Using anonymous functions for integral
    fun_c = @(t) cos(pi*t.^2/2);
    fun_s = @(t) sin(pi*t.^2/2);

    % Compute integrals
    C = integral(fun_c, 0, v);
    S = integral(fun_s, 0, v);

    % Calculate magnitude factor
    % The formula comes from the magnitude of the complex Fresnel integral
    mag = 0.5 * sqrt( (1 - C - S).^2 + (C - S).^2 );

    % Convert to dB
    L_dB = -20 * log10(mag);

    % Physical Constraint:
    % In the illuminated region (v < -0.7), the field strength can oscillate
    % and be greater than free space (diffraction gain).
    % However, for path loss budgets, we often clamp the loss to 0 if we only care about attenuation.
    % But the user asked for "good physical", so we keep the oscillations
    % which represent constructive/destructive interference.

    % Note: If the user specifically wants "Loss" not to be negative (Gain), uncomment below:
    % if L_dB < 0, L_dB = 0; end
end
