% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Method: Fresnel Integrals with Effective Earth Radius Correction

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

k_factor = 4/3;        % Effective Earth Radius factor
R_earth = 6371e3;      % Earth Radius (m)
R_e = k_factor * R_earth; % Effective Earth Radius

max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_h_abs = tx_y_terrain + h_tx_agl; % Absolute height of Tx (relative to flat datum at x=0, roughly)
% Note: With curvature, defining "absolute height" is tricky.
% We will use the standard method: calculate geometry relative to the chord.

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    % rx_h_abs = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Using straight line distance approximation for FSPL (d >> h differences)
    % L_fs = 20*log10(d) + 20*log10(f) - 147.55; % Standard formula with d in m, f in Hz
    % Or the one from previous file:
    L_fs = 32.44 + 20 * log10(d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % We need to check points between Tx and Rx to find the dominant obstacle
    num_check_points = 1000; % Higher resolution for accuracy
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        d1 = x_check;       % Distance from Tx
        d2 = d - x_check;   % Distance to Rx

        y_terrain = get_terrain_height(x_check);

        % Calculate Effective Earth Bulge
        % h_bulge = (d1 * d2) / (2 * k * Re)
        h_bulge = (d1 .* d2) ./ (2 * R_e);

        % Height of the line connecting Tx and Rx (flat earth reference)
        % This is the reference line. We calculate obstacle height relative to this.
        % h_tx_eff = h_tx_agl + terrain_tx (assuming tx is at x=0, terrain=0 or whatever)
        % But terrain changes.
        % Correct approach:
        % h = (h_terrain + h_bulge) - h_line_flat
        % where h_line_flat is the line between (0, h_tx_agl + h_terr(0)) and (d, h_rx_agl + h_terr(d))

        h_tx_tot = get_terrain_height(tx_x) + h_tx_agl;
        h_rx_tot = get_terrain_height(rx_x) + h_rx_agl;

        h_line_flat = h_tx_tot + (h_rx_tot - h_tx_tot) .* (d1 ./ d);

        % Clearance h (positive if obstacle blocks LOS)
        h_clearance = (y_terrain + h_bulge) - h_line_flat;

        % Calculate Diffraction Parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_clearance .* sqrt((2/lambda) .* ((1./d1) + (1./d2)));

        % Find the maximum nu (dominant obstacle)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Fresnel Integrals for the dominant edge
        % C(v) = integral from 0 to v of cos(pi*t^2/2) dt
        % S(v) = integral from 0 to v of sin(pi*t^2/2) dt

        % Using MATLAB's integral function for precision
        fun_c = @(t) cos(pi * t.^2 / 2);
        fun_s = @(t) sin(pi * t.^2 / 2);

        C_v = integral(fun_c, 0, nu_max);
        S_v = integral(fun_s, 0, nu_max);

        % Diffraction Loss (dB) relative to free space
        % F_dB = -20 * log10( |E/E0| )
        % |E/E0| = (1/sqrt(2)) * sqrt( (0.5 - C_v)^2 + (0.5 - S_v)^2 )

        field_strength_ratio = (1/sqrt(2)) * sqrt((0.5 - C_v)^2 + (0.5 - S_v)^2);
        L_d = -20 * log10(field_strength_ratio);

        % If L_d is negative (gain), it means we are in the constructive interference region.
        % However, standard knife edge usually implies loss.
        % The Fresnel formula covers both obstruction (nu > 0) and clearance (nu < 0).
        % When nu is very negative (clear LOS), L_d oscillates around 0.

    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 800]);

% Subplot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss (with Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile for Maximum Distance Link
% We will show the geometry for the full path (Tx to max_dist)
d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
y_terrain_plot = get_terrain_height(x_plot);

% Calculate Earth Bulge for visualization (relative to Chord between 0 and max_dist)
% This helps visualize why LOS might be blocked even if terrain looks flat
d1_p = x_plot;
d2_p = d_plot - x_plot;
h_bulge_plot = (d1_p .* d2_p) ./ (2 * R_e);

% Effective profile (Terrain + Earth Bulge)
y_effective_plot = y_terrain_plot + h_bulge_plot;

subplot(2, 1, 2);
% Plot Terrain
area(x_plot/1000, y_terrain_plot, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Terrain');
hold on;
% Plot Effective Terrain (with Earth Curvature)
plot(x_plot/1000, y_effective_plot, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Effective Terrain (w/ Earth Bulge)');

% Tx
tx_y_plot = get_terrain_height(0) + h_tx_agl;
plot(0, tx_y_plot, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');

% Rx at max distance
rx_y_plot = get_terrain_height(max_dist) + h_rx_agl;
plot(max_dist/1000, rx_y_plot, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx (at max dist)');

% LOS Chord (Straight line between Tx and Rx)
line([0, max_dist/1000], [tx_y_plot, rx_y_plot], 'Color', 'r', 'LineStyle', '--', 'DisplayName', 'LOS Chord');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Path Geometry (showing Effective Earth Curvature)');
legend('Location', 'best');
ylim([-50, max(y_effective_plot) + 100]);

disp('Simulation Complete.');
