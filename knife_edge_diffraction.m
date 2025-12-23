% Single Knife Edge Diffraction Simulation over Terrain
% Physics:
% - Uses Fresnel-Kirchhoff diffraction parameter v.
% - Calculates diffraction loss using exact Fresnel integrals C(v) and S(v).
% - Includes Earth curvature effect (Effective Earth Radius, k=4/3).
% - Includes Free Space Path Loss (FSPL).

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 299792458;         % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)
k_factor = 4/3;        % Effective Earth Radius factor (Standard Atmosphere)
Re = 6371e3;           % Earth Radius (m)
R_eff = k_factor * Re; % Effective Earth Radius

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m.
% This function returns the terrain elevation above sea level (or flat reference).
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
total_losses = zeros(size(rx_distances));
diff_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

fprintf('Starting simulation...\n');

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    % Define Tx and Rx positions (Horizontal)
    x_tx = 0;
    x_rx = d;

    % Define terrain check points along the path
    % We use a fine resolution to catch the peak of the obstacle
    num_points = 1000;
    x_vec = linspace(x_tx, x_rx, num_points);

    % 1. Terrain Height
    y_terrain = get_terrain_height(x_vec);

    % 2. Earth Curvature Correction (The Bulge)
    % The earth bulges up in the middle relative to the chord connecting Tx and Rx.
    % h_bulge = (d1 * d2) / (2 * R_eff)
    % Here d1 = x_vec, d2 = d - x_vec
    y_bulge = (x_vec .* (d - x_vec)) / (2 * R_eff);

    % Effective Terrain Height (Terrain + Earth Curvature)
    y_effective = y_terrain + y_bulge;

    % 3. Line of Sight (LOS)
    % Tx and Rx are at their AGL heights above the ground (at x=0 and x=d).
    % Note: At x=0 and x=d, y_bulge is 0.
    y_tx_abs = get_terrain_height(0) + h_tx_agl;
    y_rx_abs = get_terrain_height(d) + h_rx_agl;

    % Line equation connecting Tx and Rx
    slope = (y_rx_abs - y_tx_abs) / d;
    y_los = y_tx_abs + slope * x_vec;

    % 4. Clearance and Diffraction Parameter v
    % Height of obstacle above LOS
    h_obs = y_effective - y_los;

    % Distance from Tx (d1) and Rx (d2)
    d1 = x_vec;
    d2 = d - x_vec;

    % Avoid division by zero at endpoints
    valid_indices = (d1 > 1) & (d2 > 1);

    if any(valid_indices)
        h_check = h_obs(valid_indices);
        d1_check = d1(valid_indices);
        d2_check = d2(valid_indices);

        % Fresnel-Kirchhoff diffraction parameter v
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        % Sign convention: h > 0 (blocked) -> v > 0.
        v_vec = h_check .* sqrt( (2/lambda) .* (1./d1_check + 1./d2_check) );

        % Single Knife Edge: Find the maximum v (dominant obstacle)
        v_max = max(v_vec);

        % Calculate Diffraction Loss
        L_d = calculate_fresnel_loss(v_max);
    else
        L_d = 0;
    end

    % 5. Free Space Path Loss (FSPL)
    % 3D distance
    dist_3d = sqrt(d^2 + (y_rx_abs - y_tx_abs)^2);
    L_fs = 20*log10(dist_3d) + 20*log10(f) - 147.55;

    % Total Loss
    total_losses(i) = L_fs + L_d;
    diff_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Name', 'Path Loss Analysis', 'NumberTitle', 'off');

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, total_losses, 'b-', 'LineWidth', 1.5);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = 4/3)']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'SouthEast');

% 2. Geometry Visualization (for the longest path)
subplot(2, 1, 2);
d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
y_terr_plot = get_terrain_height(x_plot);
y_bulge_plot = (x_plot .* (d_plot - x_plot)) / (2 * R_eff);
y_eff_plot = y_terr_plot + y_bulge_plot;

area(x_plot/1000, y_eff_plot, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none', 'DisplayName', 'Effective Earth Profile');
hold on;
plot(x_plot/1000, y_terr_plot, 'g--', 'LineWidth', 1, 'DisplayName', 'Actual Terrain');

% Plot Tx and Rx
tx_h = get_terrain_height(0) + h_tx_agl;
rx_h = get_terrain_height(d_plot) + h_rx_agl;
plot(0, tx_h, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');
plot(d_plot/1000, rx_h, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

% LOS
line([0, d_plot/1000], [tx_h, rx_h], 'Color', 'r', 'LineStyle', '-.', 'DisplayName', 'LOS');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title(['Effective Geometry at ' num2str(d_plot/1000) ' km']);
legend('Location', 'Best');

fprintf('Simulation Complete.\n');

% --- Local Functions ---

function L_dB = calculate_fresnel_loss(v)
    % Calculates diffraction loss using exact Fresnel integrals.
    % v: Fresnel-Kirchhoff diffraction parameter.

    % Define Fresnel Integrals:
    % C(v) = integral from 0 to v of cos(pi*t^2/2) dt
    % S(v) = integral from 0 to v of sin(pi*t^2/2) dt

    % Using MATLAB's integral function for accuracy
    fun_c = @(t) cos(pi*t.^2/2);
    fun_s = @(t) sin(pi*t.^2/2);

    % Calculate integrals
    C = integral(fun_c, 0, v);
    S = integral(fun_s, 0, v);

    % Complex Diffraction Coefficient Fd
    % Fd = ((1+j)/2) * [ (0.5 - C) - j(0.5 - S) ]
    % Magnitude |Fd| = (1/sqrt(2)) * sqrt( (0.5 - C)^2 + (0.5 - S)^2 )

    mag_Fd = (1/sqrt(2)) * sqrt( (0.5 - C).^2 + (0.5 - S).^2 );

    % Path Loss in dB = -20 * log10(|Fd|)
    L_dB = -20 * log10(mag_Fd);
end
