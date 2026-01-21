% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Uses Exact Fresnel Integrals and Effective Earth Radius (k=4/3)

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;    % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f_Hz;     % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

R_earth = 6371e3;      % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
Re = k_factor * R_earth; % Effective Earth Radius

% --- Terrain Definition ---
% Gaussian hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height_flat = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Function ---
% Computes diffraction loss J(v) using exact Fresnel integrals
% J(v) = -20 * log10( |F(v)| )
% F(v) = (1+j)/2 * integral(exp(-j*pi*t^2/2), v, inf)
calc_diffraction_loss = @(v) -20 * log10(abs( ...
    ((1 + 1i) / 2) * integral(@(t) exp(-1i * pi * t.^2 / 2), v, Inf) ...
    ));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Transmitter is at x = 0
tx_x = 0;
% Terrain height at Tx location (flat earth coordinates)
tx_y_terrain_flat = get_terrain_height_flat(tx_x);

disp('Starting simulation...');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;

    % Check terrain points between Tx and Rx to find the dominant obstacle
    % We need enough resolution to find the peak
    num_check_points = 1000;
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Terrain height (flat)
    y_flat = get_terrain_height_flat(x_check);

    % Earth Bulge for this specific link (0 to d)
    % Parabolic approximation: h = x*(d-x)/(2*Re)
    y_bulge = (x_check .* (d - x_check)) / (2 * Re);

    % Effective Terrain Height
    y_eff = y_flat + y_bulge;

    % Tx and Rx positions in this effective geometry
    % Tx is at x=0. y_bulge(0)=0. y_eff(0) = y_flat(0).
    % So Tx effective y = y_flat(0) + h_tx_agl
    tx_y_eff = y_flat(1) + h_tx_agl;

    % Rx is at x=d. y_bulge(d)=0. y_eff(d) = y_flat(d).
    rx_y_eff = y_flat(end) + h_rx_agl;

    % Line of Sight (LOS) Equation
    slope = (rx_y_eff - tx_y_eff) / (rx_x - tx_x);
    y_los = tx_y_eff + slope .* (x_check - tx_x);

    % Calculate Clearance h (vertical distance from LOS to obstacle)
    % h is defined as positive if the obstacle is ABOVE the LOS (blocking)
    % In many texts: h = y_obstacle - y_los
    h_vec = y_eff - y_los;

    % Find the dominant obstacle (maximum v)
    % We need to compute v for all points and take the max
    % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
    % d1 = x, d2 = d - x
    d1_vec = x_check;
    d2_vec = d - x_check;

    % Avoid division by zero at endpoints
    valid_indices = (d1_vec > 1e-3) & (d2_vec > 1e-3);

    if any(valid_indices)
        h_valid = h_vec(valid_indices);
        d1_valid = d1_vec(valid_indices);
        d2_valid = d2_vec(valid_indices);

        v_vec = h_valid .* sqrt( (2/lambda) .* ( (1./d1_valid) + (1./d2_valid) ) );

        % The dominant knife edge is the one with the maximum v parameter
        v_max = max(v_vec);

        % Compute Diffraction Loss
        L_d = calc_diffraction_loss(v_max);
    else
        L_d = 0;
    end

    % Free Space Path Loss
    % FSPL = 20*log10(d) + 20*log10(f) - 147.55
    % Using straight line distance 3D
    dist_3d = sqrt(d^2 + (rx_y_eff - tx_y_eff)^2);
    L_fs = 20 * log10(dist_3d) + 20 * log10(f_Hz) - 147.55;

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Name', 'Knife Edge Diffraction Simulation', 'NumberTitle', 'off');

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');
xlim([0, max_dist/1000]);

% 2. Visualization of the link at max distance
subplot(2, 1, 2);
d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
y_flat_plot = get_terrain_height_flat(x_plot);
y_bulge_plot = (x_plot .* (d_plot - x_plot)) / (2 * Re);
y_eff_plot = y_flat_plot + y_bulge_plot;

plot(x_plot/1000, y_eff_plot, 'g-', 'LineWidth', 1.5); hold on;
plot(x_plot/1000, y_flat_plot, 'g--', 'LineWidth', 0.5); % Original terrain
area(x_plot/1000, y_eff_plot, 'FaceColor', [0.8 0.9 0.8], 'EdgeColor', 'none');

% Tx and Rx
tx_y_plot = y_flat_plot(1) + h_tx_agl; % at x=0, bulge=0
rx_y_plot = y_flat_plot(end) + h_rx_agl; % at x=d, bulge=0

plot(0, tx_y_plot, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(d_plot/1000, rx_y_plot, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
line([0, d_plot/1000], [tx_y_plot, rx_y_plot], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title(['Effective Terrain Profile (Curved Earth) at ' num2str(max_dist/1000) ' km']);
legend('Effective Terrain', 'Flat Terrain', 'Earth Bulge', 'Tx', 'Rx', 'LOS');
ylim([min(y_flat_plot)-50, max(y_eff_plot)+100]);

disp('Done.');
